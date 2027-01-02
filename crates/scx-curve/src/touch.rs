// Written for solidcorex. Apache-2.0.
//! Where a planar curve touches a line or a circle ([`Curve2::nearest_touch`],
//! [`Curve2::touches`]), for a sketch's Tangent between a free-form curve and a line, an arc or a
//! circle.
//!
//! **The gap** of a point is its signed distance from the partner: from a line positive on its
//! left, from a circle positive outside it. Where a smooth curve is tangent to the partner its gap
//! is zero and stops changing. Off the partner the places where the gap stops changing (the curve
//! runs the partner's way there, or square to the circle's radius) are where a tangency comes from
//! as the two are moved: a solver holds a Tangent by bringing the gap at one of them to zero. A
//! nearest point of the two is no such place once they cross: its distance is zero whatever the
//! angle.
//!
//! **What is found.** Every place over the range where the gap turns, or stops changing without
//! turning (an inflection along the partner). Between the curve's knots they are the zeros of
//! [`Property::Across`] for a line and [`Property::Foot`] about a circle's centre, a search that
//! leaves no zero out ([`Curve::property_zeros`]), but for one thing: within a quarter of the length
//! tolerance, along the curve, of a place where the curve may stop (a cusp), its direction has no
//! enclosure. A turn that near a stop is not listed for itself; the stop is, where the curve comes
//! to it or leaves it the partner's way. A tolerance so small that the curve runs more than an eighth
//! of it from one double of its parameter to the next is refused, as there places could be missed or
//! misplaced ([`NoTouch::Tolerance`]). At the knots, where two pieces meet with
//! tangents a little apart, the gap's rate is read on both sides, and so it is at the seam of a
//! closed curve. A corner, where the two tangents are more than the caller's `kink` apart, is no
//! touch although the gap may turn there; nor is an end of the curve that does not run the
//! partner's way, nor a place at the circle's centre. Where the curve stops, as at a cusp, it touches
//! only what it comes along or leaves along.
//!
//! **How well a place is known.** The search runs on the curve less a point near it, and that is
//! chosen so that no control point, nor the circle's centre, is rounded by it: every sign it proves
//! is one of the curve as it is stored. Where the rate goes through zero slowly its sign shows only
//! some way off, however exact the points are. So each turn comes with the piece it is proved to
//! lie in ([`Touch::within`]), out to where the rate has its sign. A piece longer than the length
//! tolerance is no plain place: what of it is proved to run the partner's way is a stretch, and the
//! rest is left open ([`Touches::open`]).
//!
//! **Stretches.** All of a stretch is proved to run the partner's way, by enclosures of its direction
//! or, where it stops, by control points exactly on one straight line. Wherever that is not proved the
//! stretch ends, however short the part and wherever the two lie: a step across the partner parts two
//! runs, and so may a stop. Each is then given for itself, and nothing between them is an answer.

use core::cmp::Ordering;
use core::fmt;
use std::collections::{BinaryHeap, VecDeque};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::eft::{less_product, two_sum};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, hypot};
use scx_num::frame::{Frame, Frame2};
use scx_num::interval::Ivl;
use scx_num::predicates::{orient2d, orient3d};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use crate::property::{PropertyError, charge_units, enclosure_units, pieces};
use crate::proximity::MAX_PIECES;
use crate::{Circle, Curve, Curve2, Ellipse, Hyperbola, Line, Parabola, Property, Zero};

/// What a curve is to touch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Partner {
    /// The whole line through `at` along `along`. A place on it is given as its length along the
    /// line from `at`.
    Line {
        /// A point of the line.
        at: Point2,
        /// The way it runs.
        along: UnitVec2,
    },
    /// The whole circle. A place on it is given as its angle, in radians in `(-pi, pi]` from the x
    /// axis, counter-clockwise.
    Circle {
        /// Its centre.
        centre: Point2,
        /// Its radius.
        radius: f64,
    },
}

/// Which of a curve's touches is asked for ([`Curve2::nearest_touch`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TouchPick {
    /// The one whose place on the curve is nearest to `guess`, to within the length tolerance, and
    /// no farther from it than `reach`.
    Near {
        /// The start guess, a point of the plane.
        guess: Point2,
        /// The farthest a place may lie from it (`f64::INFINITY` for any), taken as it is: nothing is
        /// added for the rounding of the curve's points ([`NoTouch::Unsettled`]).
        reach: f64,
    },
    /// The one where the gap is smallest in size.
    LeastGap,
}

/// How a curve's touches are read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TouchTolerance {
    /// Two lengths this near count as one: a gap no larger is a tangency, plain places no farther
    /// apart along the curve are one place, and the curve runs along the partner over a stretch
    /// where its gap would drift by no more over the whole curve, and leans by no more than a
    /// hundredth of a radian. At least [`MIN_TOLERANCE_ROUNDINGS`] roundings of the largest
    /// coordinate, and eight times what the curve runs over one rounding of its parameter.
    pub length: f64,
    /// The largest angle, in radians, between the tangents of two pieces that still join smoothly.
    pub kink: f64,
}

/// The smallest [`TouchTolerance::length`], in roundings (`f64::EPSILON`) of the largest coordinate
/// of the curve and its partner: `1.5e-8` a million out. More is asked of a curve that runs far
/// over one rounding of its parameter.
pub const MIN_TOLERANCE_ROUNDINGS: f64 = 64.0;

/// A place where a curve touches its partner, or would if the two were moved together by the gap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Touch {
    /// Its parameter on the curve.
    pub at: f64,
    /// The stretch of the curve over which it runs along the partner to within the tolerance, all of
    /// it proved to (module docs): `[at, at]` for a plain touch. Where that is not proved the stretch
    /// ends, so one that looks like a single run may be given in parts, about a place where the curve
    /// stops.
    pub over: [f64; 2],
    /// Where the place is proved to lie: `at` is one parameter in it. For a stretch it is `over`. For
    /// a plain place the curve is no longer over it than the length tolerance; it holds all the
    /// places taken as this one, each out to where the gap is proved to change the one way and the
    /// other. Over the seam of a closed curve its start is after its end.
    pub within: [f64; 2],
    /// The point of the curve there.
    pub point: Point2,
    /// Its place on the partner ([`Partner`]).
    pub on_partner: f64,
    /// The signed gap there: from a line positive on its left, from a circle positive outside.
    pub gap: f64,
    /// Whether the two are tangent there as they stand: the gap no larger than the tolerance.
    pub tangent: bool,
    /// Whether the gap is proved to turn once in all of [`Touch::within`]. Where it is not, the curve
    /// runs the partner's way there to within the tolerance, and the gap may only pause (an
    /// inflection), or stay as it is along a stretch. False also includes a genuine flat turn, or
    /// several turns that the search cannot certify as a single one.
    pub turns: bool,
}

/// All touches of a curve ([`Curve2::touches`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Touches {
    /// Those found, along the curve.
    pub found: Vec<Touch>,
    /// The parts where the curve is neither proved to run the partner's way nor proved not to:
    /// about a place where it may stop, or a piece so small or so nearly straight that rounding hides
    /// its way. A touch in one of them is not in `found`, but for one at the stop itself.
    pub open: Vec<[f64; 2]>,
}

/// The touch asked for ([`Curve2::nearest_touch`]).
#[derive(Debug, Clone, PartialEq)]
pub struct NearestTouch {
    /// The touch. Of several equally good to within the tolerance, the first along the curve.
    pub touch: Touch,
    /// The others within reach and as good as it to within the tolerance, along the curve. Where there is one, the
    /// question has more than one answer, and the caller chooses.
    pub tied: Vec<Touch>,
}

/// Why there is no touch.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NoTouch {
    /// The curve runs the partner's way nowhere over the range, but perhaps on a part left open
    /// ([`Touches::open`]) that is out of the reach given.
    NeverTurns,
    /// Every place is farther from the guess than the reach given.
    OutOfReach {
        /// The nearest of them.
        nearest: Touch,
        /// How far it is from the guess.
        distance: f64,
    },
    /// Whether a place is within the reach, or as good as the best found, is not settled: points
    /// not read on a stretch may be in reach by the rounding of the curve's points, and a larger
    /// reach, by some roundings of the largest coordinate, has an answer; or the place itself is
    /// known only to within a piece that comes into reach ([`Touch::within`]); or a part where the
    /// curve's way is not proved ([`Touches::open`]) comes as near, or its gap as low.
    Unsettled {
        /// The best found, if there is one.
        nearest: Option<Touch>,
        /// How far it is from the guess, or the size of its gap; infinite where there is none.
        distance: f64,
    },
    /// The partner's numbers are not finite, or its radius is not above the tolerance.
    Partner,
    /// The guess is not finite, or the reach is negative or not a number.
    Guess,
    /// The length tolerance is not finite, or below the rounding of the coordinates or of the curve's
    /// parameter; or the kink is not between 0 and a right angle.
    /// The length may have to go up again after `least` is taken: where the curve may stop at places
    /// next to each other it is an estimate from the stretch looked at.
    Tolerance {
        /// The smallest length tolerance for this curve and partner, as far as it was looked at.
        least: f64,
    },
    /// A curve kind that is no curve of a sketch's plane (a pcurve's own kinds).
    Kind,
    /// The search has no answer: the range is not the curve's, or the budget or the caller ended it.
    Search(PropertyError),
}

impl NoTouch {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Kind => ErrorKind::Unsupported,
            Self::Search(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NeverTurns => "touch_never_turns",
            Self::OutOfReach { .. } => "touch_out_of_reach",
            Self::Unsettled { .. } => "touch_unsettled",
            Self::Partner => "touch_partner",
            Self::Guess => "touch_guess",
            Self::Tolerance { .. } => "touch_tolerance",
            Self::Kind => "touch_curve_kind",
            Self::Search(e) => e.name(),
        }
    }
}

impl fmt::Display for NoTouch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NeverTurns => f.write_str("the curve runs its partner's way nowhere"),
            Self::OutOfReach { distance, .. } => {
                write!(
                    f,
                    "the nearest touch is {distance} from the guess, out of reach"
                )
            }
            Self::Unsettled { distance, .. } => write!(
                f,
                "whether a touch is in reach, or as good as the best at {distance}, is not settled"
            ),
            Self::Partner => f.write_str("the line or circle to touch has no size or place"),
            Self::Guess => f.write_str("the start guess or its reach is not a number"),
            Self::Tolerance { least } => {
                write!(f, "the tolerances are out of range (a length from {least})")
            }
            Self::Kind => f.write_str("this kind of curve is not one of a sketch"),
            Self::Search(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for NoTouch {}

impl From<PropertyError> for NoTouch {
    fn from(e: PropertyError) -> Self {
        Self::Search(e)
    }
}

type Result<T> = core::result::Result<T, NoTouch>;

impl Partner {
    /// The signed gap of `p`.
    fn gap(&self, p: Point2) -> f64 {
        match *self {
            Self::Line { at, along } => along.cross(p - at),
            Self::Circle { centre, radius } => (p - centre).length() - radius,
        }
    }

    /// The place on the partner nearest to `p`.
    fn place(&self, p: Point2) -> f64 {
        match *self {
            Self::Line { at, along } => along.dot(p - at),
            Self::Circle { centre, .. } => (p - centre).angle(),
        }
    }

    /// The gap's rate at `p` for a curve running along `u`, over the length of the curve: the sine of
    /// the angle between `u` and the partner's way there. 0 at a circle's centre, where it has none.
    fn rate(&self, p: Point2, u: UnitVec2) -> f64 {
        match *self {
            Self::Line { along, .. } => along.cross(*u),
            Self::Circle { centre, .. } => {
                let arm = p - centre;
                let away = arm.length();
                if away > 0.0 { u.dot(arm) / away } else { 0.0 }
            }
        }
    }

    /// The property of a curve less `base` that is zero where the gap stops changing.
    fn property(&self, base: Point2) -> Option<Property> {
        Some(match *self {
            Self::Line { along, .. } => {
                let n = along.perp();
                // to the bit: divided by its length again it would turn by a rounding
                Property::Across(UnitVec3::checked(Vec3::new(n.x, n.y, 0.0))?)
            }
            Self::Circle { centre, .. } => Property::Foot(flat(centre - base)),
        })
    }

    /// The largest coordinate; `None` where a number is not finite or the radius not above `tol`.
    fn size(&self, tol: f64) -> Option<f64> {
        let size = match *self {
            Self::Line { at, .. } => at.max_dimension(),
            Self::Circle { centre, radius } => {
                if radius.is_nan() || radius <= tol {
                    return None;
                }
                centre.max_dimension() + radius
            }
        };
        let finite = match self {
            Self::Line { at, .. } => at.is_finite(),
            Self::Circle { centre, .. } => centre.is_finite(),
        };
        (finite && size.is_finite()).then_some(size)
    }
}

fn flat(v: Vec2) -> Point3 {
    Point3::new(v.x, v.y, 0.0)
}

/// How many control points are copied, or knots listed, for a unit of the budget.
const POINTS_A_UNIT: usize = 64;

/// The points of a spline less `base` in the plane `z = 0`, as they are stored: each times its
/// weight where there are weights; and whether that is exact in x and in y. Each block is paid and
/// the stop asked before it is copied.
fn raised(
    points: &[[f64; 2]],
    weights: Option<&[f64]>,
    base: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<[f64; 3]>, [bool; 2])> {
    let mut up = Vec::new();
    let mut exact = [true; 2];
    for (k, block) in points.chunks(POINTS_A_UNIT).enumerate() {
        charge_units(budget, stop, 1)?;
        for (i, p) in block.iter().enumerate() {
            let w = weights.and_then(|w| w.get(k * POINTS_A_UNIT + i));
            let [(x, ex), (y, ey)] = [(p[0], base[0]), (p[1], base[1])].map(|(p, o)| match w {
                // as it is, however small it is
                _ if o == 0.0 => (p, 0.0),
                Some(&w) => less_product(p, o, w),
                None => two_sum(p, -o),
            });
            exact = [exact[0] && ex == 0.0, exact[1] && ey == 0.0];
            up.push([x, y, 0.0]);
        }
    }
    Ok((up, exact))
}

/// A number near `first` that all numbers from `lo` to `hi`, with 53 bits each, are less exactly:
/// a multiple of a power of two no less than twice how far they are apart. 0 where they are as far
/// apart as from 0, or nearly: there the coordinates are no larger than the curve.
fn near(first: f64, lo: f64, hi: f64) -> f64 {
    let most = lo.abs().max(hi.abs());
    // of a rational curve the points are read rounded
    let apart = (hi - lo).max(4.0 * f64::EPSILON * most) * (1.0 + 4.0 * f64::EPSILON);
    if 4.0 * apart >= most {
        return 0.0;
    }
    let twice = 2.0 * apart;
    let floor = f64::from_bits(twice.to_bits() & f64::INFINITY.to_bits());
    let step = if floor < twice { 2.0 * floor } else { floor };
    let base = (first / step).round() * step;
    if base.is_finite() { base } else { 0.0 }
}

/// `curve` less a point near it, in the plane `z = 0`, by the same parameter; and that point. Far
/// out the rounding of the coordinates themselves is more than the search is to tell apart.
///
/// Nothing is rounded by it: not the curve as it is stored, nor `centre` less that point. A rounding
/// of a control point is small as a length, but moves the place of a slow turn along the curve by
/// any length, or takes it away. Where no such point is found the coordinate is left as it is.
fn lifted(
    curve: &Curve2,
    centre: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Point2)> {
    let centre = centre.map(|c| [c.x, c.y]);
    let Curve2::Nurbs(n) = curve else {
        return lifted_conic(curve, centre).ok_or(NoTouch::Kind);
    };
    let first = *n.points().first().ok_or(NoTouch::Kind)?;
    let (mut lo, mut hi) = (first, first);
    let mut take = |p: &[f64; 2]| {
        lo = [lo[0].min(p[0]), lo[1].min(p[1])];
        hi = [hi[0].max(p[0]), hi[1].max(p[1])];
    };
    for block in n.points().chunks(POINTS_A_UNIT) {
        charge_units(budget, stop, 1)?;
        block.iter().for_each(&mut take);
    }
    centre.iter().for_each(&mut take);
    let clear = |base: f64, c: Option<f64>| c.is_none_or(|c| two_sum(c, -base).1 == 0.0);
    let mut base = [near(first[0], lo[0], hi[0]), near(first[1], lo[1], hi[1])];
    if !clear(base[0], centre.map(|c| c[0])) {
        base[0] = 0.0;
    }
    if !clear(base[1], centre.map(|c| c[1])) {
        base[1] = 0.0;
    }
    // the homogeneous points as they are stored: the same curve, not one rounded again
    let homogeneous = n.weighted_points().zip(n.weights());
    let (points, weights) = homogeneous.map_or_else(|| (n.points(), None), |(q, w)| (q, Some(w)));
    let (mut up, exact) = raised(points, weights, base, budget, stop)?;
    if exact != [true; 2] {
        base = [
            if exact[0] { base[0] } else { 0.0 },
            if exact[1] { base[1] } else { 0.0 },
        ];
        up = raised(points, weights, base, budget, stop)?.0;
    }
    let knots = n.knot_vector().clone();
    let n3: Option<NurbsCurve<3>> = match weights {
        Some(w) => NurbsCurve::from_homogeneous(knots, up, w.to_vec()).ok(),
        None => NurbsCurve::new(knots, up, None).ok(),
    };
    let base = Point2::new(base[0], base[1]);
    Ok((Curve::Nurbs(Arc::new(n3.ok_or(NoTouch::Kind)?)), base))
}

/// [`lifted`] for a line or a conic: less its origin, but for a coordinate in which `centre` less
/// that is rounded. `None` for a pcurve's own kinds.
fn lifted_conic(curve: &Curve2, centre: Option<[f64; 2]>) -> Option<(Curve, Point2)> {
    let origin = match curve {
        Curve2::Line(l) => l.origin(),
        Curve2::Circle(c) => c.frame().origin(),
        Curve2::Ellipse(c) => c.frame().origin(),
        Curve2::Parabola(c) => c.frame().origin(),
        Curve2::Hyperbola(c) => c.frame().origin(),
        _ => return None,
    };
    let near = |o: f64, c: Option<f64>| {
        let exact = c.is_none_or(|c| two_sum(c, -o).1 == 0.0);
        if exact { o } else { 0.0 }
    };
    let base = Point2::new(
        near(origin.x, centre.map(|c| c[0])),
        near(origin.y, centre.map(|c| c[1])),
    );
    let at = flat(origin - base);
    // the axes to the bit
    let frame = |f: &Frame2| {
        let x = f.x();
        Frame::from_axes(at, Vec3::new(x.x, x.y, 0.0), UnitVec3::Z.as_vec()).ok()
    };
    let up = match curve {
        Curve2::Line(l) => {
            let d = l.direction();
            Curve::Line(Line::new(at, Vec3::new(d.x, d.y, 0.0)).ok()?)
        }
        Curve2::Circle(c) => {
            Curve::Circle(Circle::new(frame(c.frame())?, c.radius(), c.sense()).ok()?)
        }
        Curve2::Ellipse(c) => {
            Curve::Ellipse(Ellipse::new(frame(c.frame())?, c.semi_x(), c.semi_y(), c.sense()).ok()?)
        }
        Curve2::Parabola(c) => {
            Curve::Parabola(Parabola::new(frame(c.frame())?, c.focal(), c.sense()).ok()?)
        }
        Curve2::Hyperbola(c) => Curve::Hyperbola(
            Hyperbola::new(frame(c.frame())?, c.semi_x(), c.semi_y(), c.sense()).ok()?,
        ),
        _ => return None,
    };
    Some((up, base))
}

/// One search's inputs.
struct Search<'a> {
    curve: &'a Curve2,
    /// The curve less `base`, exactly ([`lifted`]).
    up: Curve,
    base: Point2,
    /// The range's ends and the curve's breaks between them.
    cuts: Vec<f64>,
    partner: Partner,
    tol: TouchTolerance,
    /// The size of [`Partner::rate`] up to which the curve runs the partner's way: over the whole
    /// curve the gap then drifts by no more than the length tolerance. At most [`MOST_LEVEL`].
    level: f64,
}

/// The most a curve may lean on its partner's way, in radians, and still run that way, however short
/// it is.
const MOST_LEVEL: f64 = 0.01;

/// A stretch of the curve that stays at about one distance from a circle's centre: the farthest it
/// comes is no more than a few times the nearest.
#[derive(Clone, Copy)]
struct Shell {
    ends: [f64; 2],
    /// No more than the distance of any of its points, and no less.
    away: [f64; 2],
}

/// Places next to each other along the curve taken as one ([`Search::takes_in`]).
struct Run {
    /// The touch; its own range is `over` only for a stretch.
    touch: Touch,
    /// From where the first place taken in is proved to lie to the end of the last.
    over: [f64; 2],
}

impl Run {
    fn is_stretch(&self) -> bool {
        self.touch.over[0] < self.touch.over[1]
    }
}

/// How many parts of a piece about a slow turn are looked at for the way the curve runs there
/// ([`Search::sure`]).
const SURE_PARTS: usize = 256;

/// `over` as [`Search::parted`] cuts it.
#[derive(Default)]
struct Parts {
    /// Where the curve does not stop.
    ranges: Vec<Extent1d>,
    /// The touches about the stops.
    found: Vec<Touch>,
    /// The parts about the stops whose way is not proved.
    doubts: Vec<[f64; 2]>,
}

/// Which way a piece runs all along, as far as it is proved ([`Search::straight`]).
enum Way {
    /// The partner's.
    Level,
    /// Another.
    Across,
    Open,
}

/// How many times the nearest distance the farthest of a [`Shell`] may be.
const SHELL: f64 = 4.0;

/// How many parts of a stretch are looked at, beyond two for each of its pieces, for whether a place
/// is within a reach that differs from the least distance by the points' rounding.
const PLACES: usize = 2048;

/// How many points are then read on the nearest of the parts left, and fewer on the others, before
/// the question is left open. Many parameters share a computed point, but few may share the one
/// asked for: of a million next to each other, some hundreds.
const READINGS: usize = 1 << 19;

/// The golden section's share.
const GOLDEN: f64 = 0.618_033_988_749_894_9;

/// How many points are read for a unit of the budget: one costs a small part of an enclosure.
const READINGS_A_UNIT: usize = 64;

/// How many steps along the tangent are taken from the middle of a part to the foot in it.
const STEPS: usize = 6;

/// How many parts of a stretch are looked at, beyond two for each of its pieces, for its point
/// nearest to a guess: a line needs two or three.
const PARTS: usize = 256;

/// The answer of [`Search::nearest`].
struct Nearest {
    touch: Touch,
    /// How far it is from the guess.
    away: f64,
    /// Whether a place not read might be in reach, while this one is not.
    open: bool,
}

/// What [`Search::in_reach`] says.
enum Place {
    /// One in reach.
    At(f64),
    /// There is none, for certain.
    None,
    /// None was found, and places are left that might be.
    Open,
}

/// A piece of the curve and its ends as computed, less the guess.
type Piece = [(f64, Vec2); 2];

/// A piece waiting to be looked at, the one the curve runs farthest over first; of two alike, the
/// first along the curve. Not the widest: next to a stop a wide one is hardly a place.
struct Waiting {
    /// No less than the length of the curve over it, but for the first ones: they are looked at
    /// before any other.
    runs: f64,
    piece: Piece,
}

impl PartialEq for Waiting {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Waiting {}

impl PartialOrd for Waiting {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Waiting {
    fn cmp(&self, o: &Self) -> Ordering {
        let longer = self.runs.total_cmp(&o.runs);
        longer.then(o.piece[0].0.total_cmp(&self.piece[0].0))
    }
}

impl Search<'_> {
    /// The unit tangent at `t` from `side`, and the gap's rate there.
    fn way(&self, t: f64, side: Approach) -> Option<(UnitVec2, f64)> {
        let u = self.curve.tangent_dir(t, side)?;
        Some((u, self.partner.rate(self.curve.point(t), u)))
    }

    /// Whether two pieces join smoothly at a place and the gap stops changing there or turns:
    /// `before` the way into it, `after` the way out.
    fn joint(&self, before: Option<(UnitVec2, f64)>, after: Option<(UnitVec2, f64)>) -> bool {
        let (Some((u, f)), Some((v, g))) = (before, after) else {
            return false;
        };
        let angle = atan2(u.cross(*v).abs(), u.dot(*v));
        angle <= self.tol.kink
            && (f.abs() <= self.level || g.abs() <= self.level || (f > 0.0) != (g > 0.0))
    }

    fn touch(&self, at: f64, over: [f64; 2], turns: bool) -> Touch {
        let point = self.curve.point(at);
        let gap = self.partner.gap(point);
        Touch {
            at,
            over,
            within: over,
            point,
            on_partner: self.partner.place(point),
            gap,
            tangent: gap.abs() <= self.tol.length,
            turns,
        }
    }

    /// No less than the length of the curve from `a` to `b`, or a number above `most`: the bounds of
    /// its pieces between breaks are added up, each paid and the stop asked before it is read, and
    /// no more of them once they come to more than `most`.
    fn length(&self, [a, b]: [f64; 2], most: f64, budget: &mut Budget, stop: &Stop) -> Result<f64> {
        let units = enclosure_units(&self.up);
        let inside = self.cuts.partition_point(|&u| u <= a);
        let ends = self.cuts.iter().copied().skip(inside);
        let (mut from, mut sum) = (a, 0.0);
        for to in ends.take_while(|&u| u < b).chain([b]) {
            charge_units(budget, stop, units)?;
            sum += run(&self.up, from, to);
            if sum > most {
                break;
            }
            from = to;
        }
        Ok(sum)
    }

    /// Whether the curve is no longer than the length tolerance from `a` to `b`.
    fn close(&self, a: f64, b: f64, budget: &mut Budget, stop: &Stop) -> Result<bool> {
        let most = self.tol.length;
        Ok(a >= b || self.length([a, b], most, budget, stop)? <= most)
    }

    /// Whether the curve runs the partner's way.
    fn is_level(&self, way: Option<(UnitVec2, f64)>) -> bool {
        way.is_some_and(|(_, f)| f.abs() <= self.level)
    }

    /// Pays for the list of the breaks in `over` a search of the curve makes, before it does.
    fn pay_breaks(&self, over: Extent1d, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let to = |t: f64| self.cuts.partition_point(|&u| u < t);
        let inside = to(over.max()).saturating_sub(to(over.min()));
        Ok(charge_units(
            budget,
            stop,
            (1 + inside / POINTS_A_UNIT) as u64,
        )?)
    }

    /// Whether the curve ends where it starts.
    fn closes(&self) -> bool {
        let (Some(&first), Some(&last)) = (self.cuts.first(), self.cuts.last()) else {
            return false;
        };
        self.curve.point(first).distance(self.curve.point(last)) <= self.tol.length
    }

    /// `over` without the places where the curve may stop, and the touches at those. About a stop
    /// the tangent is a quotient of two numbers that both go to zero, and no enclosure of it says
    /// anything within their rounding. So the stretch about it over which the curve runs no more
    /// than a quarter of the length tolerance is left out, and the place read by the ways the curve
    /// comes to it and leaves it. It reaches to the next double on either side at least, over which
    /// the curve runs no more than that ([`Curve2::touch_search`]). What of it is exactly straight
    /// has its way all the same: it is a stretch or no touch.
    fn parted(&self, over: Extent1d, budget: &mut Budget, stop: &Stop) -> Result<Parts> {
        let units = enclosure_units(&self.up);
        let mut parts = Parts::default();
        let (mut from, last) = (over.min(), over.max());
        let most = 0.25 * self.tol.length;
        // how much is lost of what is left out last, should the next begin at its end
        let mut lost = 0.0;
        while let Some(rest) = Extent1d::new(from, last).filter(|e| e.min() < e.max()) {
            self.pay_breaks(rest, budget, stop)?;
            // halved to the floats: no length is this short
            let at = self.up.stop_within(rest, f64::MIN_POSITIVE, budget, stop)?;
            let Some(at) = at else {
                parts.ranges.push(rest);
                break;
            };
            let mut half = last - from;
            let [lo, hi] = loop {
                let (lo, hi) = (at - half, at + half);
                let least = [at.next_down(), at.next_up()];
                let ends = [lo.min(least[0]).max(from), hi.max(least[1]).min(last)];
                let runs = self.length(ends, most, budget, stop)?;
                if runs <= most {
                    break ends;
                }
                if lo >= least[0] && hi <= least[1] {
                    return Err(NoTouch::Tolerance { least: 4.0 * runs });
                }
                half *= 0.5;
            };
            if lo > from {
                lost = 0.0;
            }
            parts
                .ranges
                .extend(Extent1d::new(from, lo).filter(|e| e.min() < e.max()));
            let mut open = false;
            for [a, b] in self.at_breaks([lo, hi]) {
                charge_units(budget, stop, units)?;
                match self.straight(a) {
                    Way::Level => parts
                        .found
                        .push(self.touch(0.5 * a + 0.5 * b, [a, b], false)),
                    Way::Across => {}
                    Way::Open => {
                        parts.doubts.push([a, b]);
                        open |= a <= at && at <= b;
                        lost += self.length([a, b], most, budget, stop)?;
                    }
                }
            }
            // two such stretches end to end are one
            if lost > most {
                return Err(NoTouch::Tolerance { least: 4.0 * lost });
            }
            // the way in at the stop and where the stretch begins, and so the way out
            let mut here = false;
            for (t, side) in [(lo, Approach::Below), (hi, Approach::Above)] {
                let (way, far) = (self.way(at, side), self.way(t, side));
                let turned = way
                    .zip(far)
                    .is_some_and(|((_, f), (_, g))| t != at && (f > 0.0) != (g > 0.0));
                here |= t != at && self.is_level(way) || turned;
            }
            if here && open {
                parts.found.push(self.touch(at, [at, at], false));
            }
            from = hi;
        }
        Ok(parts)
    }

    /// Which way the piece from `t` to the next break runs, by its control points alone: where they
    /// are exactly on one straight line and every weight is above 0, all of it runs that line's way
    /// wherever it moves, on or back, and so also about a stop. One that does not move at all is no
    /// step across. Of a rational curve the homogeneous points are read, as they are the curve's own:
    /// divided by their weights two apart may round to one.
    fn straight(&self, t: f64) -> Way {
        let (Curve2::Nurbs(n), Partner::Line { along, .. }) = (self.curve, self.partner) else {
            return Way::Open;
        };
        let Ok(span) = n.knot_vector().span(t, Approach::Above) else {
            return Way::Open;
        };
        let Some(from) = span.checked_sub(n.degree()) else {
            return Way::Open;
        };
        let of = n
            .weighted_points()
            .unwrap_or_else(|| n.points())
            .get(from..=span);
        let weights = n.weights().map(|w| w.get(from..=span).unwrap_or_default());
        let Some(points) = of else {
            return Way::Open;
        };
        let weight = |i: usize| weights.map_or(1.0, |w| w.get(i).copied().unwrap_or(0.0));
        if (0..points.len()).any(|i| weight(i) <= 0.0) {
            return Way::Open;
        }
        let mut points = points
            .iter()
            .enumerate()
            .map(|(i, p)| Point3::new(p[0], p[1], weight(i)));
        let Some(first) = points.next() else {
            return Way::Open;
        };
        // from the first to `p`, times both their weights
        let to = |p: Point3| {
            let part =
                |a: f64, b: f64| Ivl::from(b) * Ivl::from(first.z) - Ivl::from(a) * Ivl::from(p.z);
            [part(first.x, p.x), part(first.y, p.y)]
        };
        let apart = |p: &Point3| {
            let differ = |a: f64, b: f64| {
                let (a, b) = (Point2::new(a, first.z), Point2::new(b, p.z));
                orient2d(a, b, Point2::new(0.0, 0.0)) != Ordering::Equal
            };
            differ(first.x, p.x) || differ(first.y, p.y)
        };
        let far = points.clone().filter(apart).max_by(|p, q| {
            let size = |p: Point3| to(p).map(|d| d.mag() / p.z);
            let [p, q] = [size(*p), size(*q)].map(|[x, y]| x.max(y));
            p.total_cmp(&q)
        });
        let Some(far) = far else {
            return Way::Level;
        };
        if points.any(|p| orient3d(first, far, p, Point3::ORIGIN) != Ordering::Equal) {
            return Way::Open;
        }
        let [x, y] = to(far);
        let size = (x.square() + y.square()).sqrt();
        let across = Ivl::from(along.x) * y - Ivl::from(along.y) * x;
        if size.lo > 0.0 && across.mag() <= self.level * size.lo {
            Way::Level
        } else if across.mig() > self.level * size.hi {
            Way::Across
        } else {
            Way::Open
        }
    }

    /// `range` cut into stretches that stay at about one distance from `about` each, along the curve;
    /// and the ends of each part that is in none, as it lies within `ball` of `about` or is one step
    /// of the parameter.
    fn shells(
        &self,
        range: Extent1d,
        about: Point2,
        ball: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Shell>, Vec<[f64; 2]>)> {
        // as the curve is read less a point near it, so is the place
        let about = about - self.base;
        // the breaks of the whole curve are read for those in the range
        charge_units(budget, stop, (1 + self.cuts.len() / POINTS_A_UNIT) as u64)?;
        let units = enclosure_units(&self.up);
        // from the breaks on: what encloses a run over many of them reads each
        let inside = |u: &&f64| range.min() < **u && **u < range.max();
        let mut ends = vec![range.min()];
        ends.extend(self.cuts.iter().filter(inside));
        ends.push(range.max());
        let mut open: Vec<[f64; 2]> = ends
            .windows(2)
            .rev()
            .filter_map(|w| <[f64; 2]>::try_from(w).ok())
            .collect();
        let (mut shells, mut within): (Vec<Shell>, Vec<[f64; 2]>) = (Vec::new(), Vec::new());
        while let Some([a, b]) = open.pop() {
            charge_units(budget, stop, units)?;
            let hull = self.up.enclose_over(a, b);
            let (dx, dy) = (hull.x - Ivl::from(about.x), hull.y - Ivl::from(about.y));
            let away = (dx.square() + dy.square()).sqrt();
            let (near, far) = (away.lo, away.hi);
            let mid = 0.5 * a + 0.5 * b;
            let level = far <= SHELL * near;
            if far <= ball || !(level || a < mid && mid < b) {
                within.push([a, b]);
                continue;
            }
            if !level {
                open.push([mid, b]);
                open.push([a, mid]);
                continue;
            }
            match shells.last_mut() {
                Some(s) if s.ends[1] == a && s.away[1].max(far) <= SHELL * s.away[0].min(near) => {
                    s.ends[1] = b;
                    s.away = [s.away[0].min(near), s.away[1].max(far)];
                }
                _ => shells.push(Shell {
                    ends: [a, b],
                    away: [near, far],
                }),
            }
        }
        Ok((shells, within))
    }

    /// The range of `shell` and the tolerance of [`Property::Foot`] in it: the property is the rate of
    /// the distance times the distance, so the level times the least distance.
    fn arm(&self, shell: Shell) -> Option<(Extent1d, f64)> {
        let ends = Extent1d::new(shell.ends[0], shell.ends[1]).filter(|e| e.min() < e.max());
        ends.map(|e| (e, self.level * shell.away[0]))
    }

    /// `range` cut into stretches for the search of the gap's rate, each with the tolerance of its
    /// property ([`Self::arm`]): what is within it runs the partner's way wherever it is, near the
    /// circle or far inside or outside. What lies within the length tolerance of the centre is in
    /// none; one step of the parameter is far less than that ([`Curve2::touch_search`]).
    fn arms(
        &self,
        range: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(Extent1d, f64)>> {
        let Partner::Circle { centre, .. } = self.partner else {
            return Ok(vec![(range, self.level)]);
        };
        let units = enclosure_units(&self.up);
        let (mut shells, _) = self.shells(range, centre, self.tol.length, budget, stop)?;
        // Two stretches part where the curve does not run the partner's way, else a turn there would
        // be found from both sides. Where it does all along, they are joined again.
        for i in 1..shells.len() {
            let (Some(&s), Some(&t)) = (shells.get(i - 1), shells.get(i)) else {
                continue;
            };
            if s.ends[1] != t.ends[0] {
                continue;
            }
            let part = |x: [f64; 2], share: f64| x[0] + (x[1] - x[0]) * share;
            let places = [
                t.ends[0],
                part(t.ends, 0.25),
                part(s.ends, 0.75),
                part(t.ends, 0.5),
                part(s.ends, 0.5),
            ];
            charge_units(budget, stop, units)?;
            let clear = |t: f64| {
                [Approach::Below, Approach::Above].into_iter().all(|side| {
                    self.way(t, side)
                        .is_some_and(|(_, f)| f.abs() > 4.0 * self.level)
                })
            };
            let Some(at) = places.into_iter().find(|t| clear(*t)) else {
                continue;
            };
            // the one that grows takes in distances of the other
            let all = [s.away[0].min(t.away[0]), s.away[1].max(t.away[1])];
            if let Some(x) = shells.get_mut(i - 1) {
                x.ends[1] = at;
                if at > t.ends[0] {
                    x.away = all;
                }
            }
            if let Some(x) = shells.get_mut(i) {
                x.ends[0] = at;
                if at < t.ends[0] {
                    x.away = all;
                }
            }
        }
        Ok(shells.into_iter().filter_map(|s| self.arm(s)).collect())
    }

    /// Every touch over `over`, along the curve; and the parts whose way is not proved.
    fn all(&self, over: Extent1d, budget: &mut Budget, stop: &Stop) -> Result<Touches> {
        let units = enclosure_units(&self.up);
        let prop = self.partner.property(self.base).ok_or(NoTouch::Partner)?;
        let Parts {
            ranges,
            mut found,
            mut doubts,
        } = self.parted(over, budget, stop)?;
        let mut arms = Vec::new();
        for range in ranges {
            arms.extend(self.arms(range, budget, stop)?);
        }
        for (range, level) in arms {
            self.pay_breaks(range, budget, stop)?;
            // its stretches are within twice the tolerance
            let zeros = self
                .up
                .property_level(range, prop, 0.5 * level, budget, stop)?;
            for z in zeros {
                let stretch = |[a, b]: [f64; 2]| self.touch(0.5 * a + 0.5 * b, [a, b], false);
                match z {
                    Zero::At(t) => {
                        // the float nearest the zero as computed: the zero is where the signs say
                        let (min, max) = (range.min(), range.max());
                        let below = self.cuts.partition_point(|&u| u < t);
                        let above = self.cuts.partition_point(|&u| u <= t);
                        let first = below.checked_sub(1).and_then(|i| self.cuts.get(i));
                        let ends = [
                            first.map_or(min, |&u| u.max(min)),
                            self.cuts.get(above).map_or(max, |&u| u.min(max)),
                        ];
                        let (within, once) =
                            self.up.crossing_within(t, prop, ends, budget, stop)?;
                        if self.close(within[0], within[1], budget, stop)? {
                            found.push(Touch {
                                within,
                                ..self.touch(t, [t, t], once)
                            });
                        } else {
                            let sure = self.sure(within, &mut doubts, budget, stop)?;
                            found.extend(sure.into_iter().map(stretch));
                        }
                    }
                    Zero::Along(e) => found.push(stretch([e.min(), e.max()])),
                    Zero::Near(t) => {
                        let sides = [Approach::Below, Approach::Above];
                        if sides
                            .into_iter()
                            .any(|side| self.is_level(self.way(t, side)))
                        {
                            found.push(self.touch(t, [t, t], false));
                        } else {
                            let ends = [t.next_down(), t.next_up()];
                            doubts.push(ends.map(|u| u.clamp(range.min(), range.max())));
                        }
                    }
                }
            }
        }
        let (first, last) = (over.min(), over.max());
        for &t in &self.cuts {
            charge_units(budget, stop, units)?;
            let (before, after) = (self.way(t, Approach::Below), self.way(t, Approach::Above));
            let here = if t <= first {
                self.is_level(after)
            } else if t >= last {
                self.is_level(before)
            } else {
                self.joint(before, after)
            };
            if here {
                found.push(self.touch(t, [t, t], false));
            }
        }
        let seam = self.closes();
        if seam
            && self.joint(
                self.way(last, Approach::Below),
                self.way(first, Approach::Above),
            )
        {
            found.push(self.touch(first, [first, first], false));
        }
        if let Partner::Circle { centre, .. } = self.partner {
            // the distance from the centre is least at the centre, whichever way the curve runs
            found.retain(|t| t.point.distance(centre) > self.tol.length);
        }
        // by where each begins, a stretch before the places in it
        found.sort_by(|a, b| {
            let ends = a.within[0].total_cmp(&b.within[0]);
            ends.then(b.within[1].total_cmp(&a.within[1]))
        });
        let mut runs: Vec<Run> = Vec::new();
        for t in found {
            charge_units(budget, stop, units)?;
            let next = Run {
                touch: t,
                over: t.within,
            };
            let taken = match runs.last_mut() {
                Some(o) => self.takes_in(o, &next, budget, stop)?,
                None => false,
            };
            if !taken {
                runs.push(next);
            }
        }
        // the seam read from its two sides is one place, that of a stretch where one ends there
        if seam
            && runs.len() > 1
            && let (Some(a), Some(b)) = (runs.first(), runs.last())
        {
            let met = a.over[0] <= first && b.over[1] >= last;
            match (a.is_stretch(), b.is_stretch()) {
                (false, false) => {
                    if self.about_seam(a.over[1], b.over[0], budget, stop)? {
                        let from = b.over[0];
                        runs.pop();
                        if let Some(a) = runs.first_mut() {
                            // what is proved of either side is not proved over the seam
                            a.touch.turns = false;
                            a.over[0] = from;
                        }
                    }
                }
                (true, false) if met => {
                    runs.pop();
                }
                (false, true) if met => {
                    runs.remove(0);
                }
                _ => {}
            }
        }
        doubts.sort_by(|a, b| a[0].total_cmp(&b[0]));
        Ok(Touches {
            found: runs
                .into_iter()
                .map(|r| Touch {
                    within: r.over,
                    ..r.touch
                })
                .collect(),
            open: doubts,
        })
    }

    /// The parts of `ends`, about a turn whose place is not known more closely, over which the curve
    /// is proved to run the partner's way. What is not settled goes to `doubts`.
    fn sure(
        &self,
        ends: [f64; 2],
        doubts: &mut Vec<[f64; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>> {
        let units = enclosure_units(&self.up);
        let mut parts: Vec<[f64; 2]> = Vec::new();
        for piece in self.at_breaks(ends) {
            let mut open = VecDeque::from([piece]);
            for _ in 0..SURE_PARTS {
                let Some([a, b]) = open.pop_front() else {
                    break;
                };
                charge_units(budget, stop, units)?;
                match self.runs([a, b]) {
                    Way::Level => parts.push([a, b]),
                    Way::Across => {}
                    Way::Open => {
                        let mid = 0.5 * a + 0.5 * b;
                        if a < mid && mid < b {
                            open.extend([[a, mid], [mid, b]]);
                        } else {
                            doubts.push([a, b]);
                        }
                    }
                }
            }
            doubts.extend(open);
        }
        parts.sort_by(|p, q| p[0].total_cmp(&q[0]));
        let mut whole: Vec<[f64; 2]> = Vec::new();
        for [a, b] in parts {
            match whole.last_mut() {
                Some(last) if last[1] == a => last[1] = b,
                _ => whole.push([a, b]),
            }
        }
        Ok(whole)
    }

    /// Which way the curve runs all over `[a, b]`, with no break inside, as far as an enclosure of
    /// its direction proves it.
    fn runs(&self, [a, b]: [f64; 2]) -> Way {
        let near = self.up.enclose_derivs_over::<1>(Ivl::new(a, b));
        let [d] = near.d;
        let speed = (d.x.square() + d.y.square()).sqrt();
        // the rate times the speed, and for a circle times the distance from its centre
        let (rate, size) = match self.partner {
            Partner::Line { along, .. } => {
                let (x, y) = (Ivl::from(along.x), Ivl::from(along.y));
                (x * d.y - y * d.x, speed)
            }
            Partner::Circle { centre, .. } => {
                let centre = centre - self.base;
                let (x, y) = (
                    near.point.x - Ivl::from(centre.x),
                    near.point.y - Ivl::from(centre.y),
                );
                let away = (x.square() + y.square()).sqrt();
                (x * d.x + y * d.y, speed * away)
            }
        };
        // no number is no proof
        if size.lo > 0.0 && rate.mag() <= self.level * size.lo {
            Way::Level
        } else if rate.mig() > self.level * size.hi {
            Way::Across
        } else {
            Way::Open
        }
    }

    /// Whether `t`, the next along the curve, is one with `o`, and then `o` with it taken in.
    ///
    /// Two plain places are one where the curve is no longer than the length tolerance from the first
    /// one taken in to the last: the proved one where one is. With a stretch it is not enough to be
    /// near: it takes in only what it meets, or what it is proved to run on to the partner's way
    /// ([`Self::runs_level`]). Where that is not proved no length and no change of the gap is small
    /// enough to make up for it.
    fn takes_in(&self, o: &mut Run, t: &Run, budget: &mut Budget, stop: &Stop) -> Result<bool> {
        let over = [o.over[0].min(t.over[0]), o.over[1].max(t.over[1])];
        if o.is_stretch() || t.is_stretch() {
            // several plain places may be taken in already: from the first of them on; and a plain one
            // is all of where it may lie
            let from = if o.is_stretch() { o.over[1] } else { o.over[0] };
            let [start, end] = t.over;
            let to = if t.is_stretch() { start } else { end };
            if !self.runs_level([from, to], budget, stop)? {
                return Ok(false);
            }
            if over != o.touch.over {
                o.touch = self.touch(0.5 * over[0] + 0.5 * over[1], over, false);
            }
        } else {
            if !self.close(over[0], over[1], budget, stop)? {
                return Ok(false);
            }
            let at = if t.touch.turns && !o.touch.turns {
                t.touch.at
            } else {
                o.touch.at
            };
            // one turn is proved for one of the two alone: it is that of both only where the other
            // lies in the piece of that proof
            let holds = |p: &Run, q: &Run| {
                p.touch.turns && p.over[0] <= q.over[0] && q.over[1] <= p.over[1]
            };
            o.touch = self.touch(at, [at, at], holds(o, t) || holds(t, o));
        }
        o.over = over;
        Ok(true)
    }

    /// Whether the curve is proved to run the partner's way all along `[a, b]`, by an enclosure of its
    /// direction over each piece between breaks; also where there is nothing between the two. A turn
    /// may be found a few roundings past the break a stretch ends at.
    fn runs_level(&self, ends: [f64; 2], budget: &mut Budget, stop: &Stop) -> Result<bool> {
        let units = enclosure_units(&self.up);
        for [a, b] in self.at_breaks(ends) {
            charge_units(budget, stop, units)?;
            let way = match self.straight(a) {
                Way::Open => self.runs([a, b]),
                way => way,
            };
            if !matches!(way, Way::Level) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the curve is no longer than the length tolerance from `t` over the seam to `s`.
    fn about_seam(&self, s: f64, t: f64, budget: &mut Budget, stop: &Stop) -> Result<bool> {
        let (Some(&first), Some(&last)) = (self.cuts.first(), self.cuts.last()) else {
            return Ok(false);
        };
        let most = self.tol.length;
        let after = self.length([first, s], most, budget, stop)?;
        Ok(after <= most && after + self.length([t, last], most, budget, stop)? <= most)
    }

    /// `[a, b]` cut at the curve's breaks inside it.
    fn at_breaks(&self, [a, b]: [f64; 2]) -> impl Iterator<Item = [f64; 2]> + '_ {
        let inside = self.cuts.partition_point(|&u| u <= a);
        let ends = self.cuts.iter().copied().skip(inside);
        let mut from = a;
        ends.take_while(move |&u| u < b)
            .chain([b])
            .map(move |to| [core::mem::replace(&mut from, to), to])
            .filter(|[a, b]| a < b)
    }

    /// [`Self::at_breaks`] of where a place is known to lie, over the seam too ([`Touch::within`]).
    fn spans(&self, [a, b]: [f64; 2]) -> impl Iterator<Item = [f64; 2]> + '_ {
        let end = |t: Option<&f64>, at: f64| t.map_or(at, |&u| if a > b { u } else { at });
        let (first, last) = (end(self.cuts.first(), a), end(self.cuts.last(), b));
        let [p, q] = if a > b {
            [[a, last], [first, b]]
        } else {
            [[a, b], [b, b]]
        };
        self.at_breaks(p).chain(self.at_breaks(q))
    }

    /// Whether a touch in a part whose way is not proved would be as good as the best found, at
    /// `least`, to within the length tolerance, and in reach.
    fn may_beat(
        &self,
        part: [f64; 2],
        least: f64,
        pick: TouchPick,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        let most = least + self.tol.length;
        match pick {
            TouchPick::Near { guess, reach } => {
                let place =
                    self.in_reach(self.at_breaks(part), guess, reach.min(most), budget, stop)?;
                Ok(!matches!(place, Place::None))
            }
            TouchPick::LeastGap => {
                charge_units(budget, stop, enclosure_units(&self.up))?;
                let p = self.curve.enclose_over(part[0], part[1]);
                let gap = match self.partner {
                    Partner::Line { at, along } => {
                        let (x, y) = (p.x - Ivl::from(at.x), p.y - Ivl::from(at.y));
                        Ivl::from(along.x) * y - Ivl::from(along.y) * x
                    }
                    Partner::Circle { centre, radius } => {
                        let (x, y) = (p.x - Ivl::from(centre.x), p.y - Ivl::from(centre.y));
                        (x.square() + y.square()).sqrt() - Ivl::from(radius)
                    }
                };
                Ok(gap.mig() <= most)
            }
        }
    }

    /// The point at `t` less `guess`, rounded by the size of that and not of the coordinates.
    fn less(&self, t: f64, guess: Point2) -> Vec2<Ivl> {
        let t = Ivl::from(t);
        if let Curve2::Nurbs(n) = self.curve {
            let [x, y] = n.point_less(t, Approach::Above, [guess.x, guess.y]);
            return Vec2::new(x, y);
        }
        let p = self.curve.point_over(t);
        Vec2::new(p.x - Ivl::from(guess.x), p.y - Ivl::from(guess.y))
    }

    /// The point at `t` as computed, less `guess`.
    fn read(&self, t: f64, guess: Point2) -> Vec2 {
        self.curve.point(t) - guess
    }

    /// Where the curve is over the piece `[a, b]`, less `guess`: in each coordinate, and no nearer
    /// to it than the number given; with its rate there. By the point in the middle and the rates
    /// all over the piece, along the middle's way and across it.
    fn whereabouts(&self, [a, b]: [f64; 2], guess: Point2) -> (Vec2<Ivl>, f64, Vec2<Ivl>) {
        let mid = 0.5 * a + 0.5 * b;
        let at = self.less(mid, guess);
        // centred: next to a stop the curve is far slower than what goes into its rate
        let [d, _] = self.up.enclose_derivs_centred::<2>(Ivl::new(a, b)).d;
        let rate = Vec2::new(d.x, d.y);
        let step = Ivl::difference(a, mid).hull(Ivl::difference(b, mid));
        let part = |p: Ivl, d: Ivl| p + d * step;
        let over = Vec2::new(part(at.x, rate.x), part(at.y, rate.y));
        let plain = (over.x.square() + over.y.square()).sqrt().lo.max(0.0);
        let (c, s) = (Ivl::from(rate.x.mid()), Ivl::from(rate.y.mid()));
        let size = (c.square() + s.square()).sqrt();
        let along = part(at.x * c + at.y * s, rate.x * c + rate.y * s);
        let across = part(at.y * c - at.x * s, rate.y * c - rate.x * s);
        let turned = ((along.square() + across.square()).sqrt() / size).lo;
        // no size, no way to turn to: not a number, or below 0
        let least = if turned > plain { turned } else { plain };
        (over, least, rate)
    }

    /// The place on `pieces`, with no break inside any, nearest to `guess`, to within the rounding of
    /// the parameter; and whether that is certain. Parts are put aside by what they are no nearer
    /// than, never by the way the curve runs at a point. It is not certain where [`PARTS`] are not
    /// enough, as about the middle of an arc, from which all of it is as far.
    fn closest(
        &self,
        pieces: impl Iterator<Item = [f64; 2]>,
        guess: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Option<f64>, bool)> {
        let units = enclosure_units(&self.up);
        let mut best: (Option<f64>, f64) = (None, f64::INFINITY);
        let look = |best: &mut (Option<f64>, f64), t: f64| {
            let p = self.less(t, guess);
            let (x, y) = (p.x.mid(), p.y.mid());
            let blur = p.x.hi - p.x.lo + (p.y.hi - p.y.lo);
            let away = hypot(x, y);
            if away < best.1 {
                *best = (Some(t), away);
            }
            // nothing that much nearer can be told from it
            (best.1 * (1.0 - 8.0 * f64::EPSILON) - blur, Vec2::new(x, y))
        };
        let mut open = VecDeque::new();
        for [a, b] in pieces {
            charge_units(budget, stop, units)?;
            look(&mut best, a);
            look(&mut best, b);
            open.push_back([a, b]);
        }
        for _ in 0..PARTS + 2 * open.len() {
            let Some([a, b]) = open.pop_front() else {
                return Ok((best.0, true));
            };
            charge_units(budget, stop, units)?;
            let mid = 0.5 * a + 0.5 * b;
            let (_, bound, rate) = self.whereabouts([a, b], guess);
            let (least, p) = look(&mut best, mid);
            if bound >= least || !(a < mid && mid < b) {
                continue;
            }
            // where the tangent at the middle is nearest, and again from there: next to a stop one step
            // is far from enough
            let (mut at, mut p) = (mid, p);
            let mut d = Vec2::new(rate.x.mid(), rate.y.mid());
            for _ in 0..STEPS {
                let next = at - p.dot(d) / d.dot(d);
                if !(a < next && next < b) || next == at {
                    break;
                }
                at = next;
                charge_units(budget, stop, units)?;
                p = look(&mut best, at).1;
                [d] = self.curve.jet::<1>(at, Approach::Above).d;
            }
            open.extend([[a, at], [at, b]]);
        }
        Ok((best.0, open.is_empty()))
    }

    /// The feet of `guess` over `over` by the search that knows an arc about it, and the ends of the
    /// ranges looked at. Stretch by stretch at about one distance from the guess, as the gap's rate
    /// about a centre: where the distance is taken not to change it drifts by no more than the length
    /// tolerance over the whole curve, however near the guess is. Where the curve may stop its way
    /// has no enclosure, and as in [`Self::all`] the ranges leave that out. What comes much nearer to
    /// the guess than the length tolerance is not told apart: [`Self::closest`] has been there.
    fn feet(
        &self,
        over: Extent1d,
        guess: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>> {
        let foot = Property::Foot(flat(guess - self.base));
        let mut found = Vec::new();
        for range in self.parted(over, budget, stop)?.ranges {
            found.extend([range.min(), range.max()]);
            let (shells, within) =
                self.shells(range, guess, 0.25 * self.tol.length, budget, stop)?;
            found.extend(within.into_iter().flatten());
            for (range, level) in shells.into_iter().filter_map(|s| self.arm(s)) {
                self.pay_breaks(range, budget, stop)?;
                let zeros = self.up.property_zeros(range, foot, level, budget, stop)?;
                found.extend(zeros.iter().flat_map(|z| [z.start(), z.end()]));
            }
        }
        Ok(found)
    }

    /// How far a computed point may be from the curve's own at that parameter, in x and in y: the
    /// roundings of the basis and of the sum, each of a share of the largest coordinate that goes
    /// into it.
    fn rounding(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec2> {
        let (roundings, size) = if let Curve2::Nurbs(n) = self.curve {
            let weight = |i: usize| {
                n.weights()
                    .map_or(1.0, |w| w.get(i).copied().unwrap_or(0.0))
            };
            let points = n.points().iter().enumerate().map(|(i, p)| (*p, weight(i)));
            let Some(size) = largest(points, budget, stop)? else {
                return Ok(Vec2::new(f64::INFINITY, f64::INFINITY));
            };
            // The basis takes 3 p + 1 of them, and the curve less a point near it, whose rates bound a
            // piece, p more; the division by the weights' sum as many again.
            let sums = if n.is_rational() { 2.0 } else { 1.0 };
            (sums * 4.0 * (n.degree() as f64 + 2.0), size)
        } else {
            let ends = [self.cuts.first(), self.cuts.last()].map(|t| t.copied().unwrap_or(0.0));
            let hull = self.curve.enclose_over(ends[0], ends[1]);
            let (origin, apart) = match self.curve {
                Curve2::Line(l) => (l.origin(), true),
                Curve2::Circle(c) => (c.frame().origin(), false),
                Curve2::Ellipse(c) => (c.frame().origin(), false),
                Curve2::Parabola(c) => (c.frame().origin(), false),
                Curve2::Hyperbola(c) => (c.frame().origin(), false),
                _ => (Point2::new(f64::INFINITY, f64::INFINITY), false),
            };
            let size = [
                hull.x.mag() + 2.0 * origin.x.abs(),
                hull.y.mag() + 2.0 * origin.y.abs(),
            ];
            let both = size[0].max(size[1]);
            (16.0, if apart { size } else { [both, both] })
        };
        let share = roundings * f64::EPSILON;
        Ok(Vec2::new(share * size[0], share * size[1]))
    }

    /// A place on one of `pieces` whose computed point is within `reach` of `guess`. A piece
    /// is put aside only where all the points computed on it are out of reach, by its bound less
    /// their rounding.
    fn in_reach(
        &self,
        pieces: impl Iterator<Item = [f64; 2]>,
        guess: Point2,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Place> {
        let units = enclosure_units(&self.up);
        let off = self.rounding(budget, stop)?;
        // and the distance's own, taken from the computed point
        let most = reach + 8.0 * f64::EPSILON * reach;
        let within = |p: Vec2| Point2::new(p.x, p.y).distance(Point2::new(0.0, 0.0)) <= reach;
        // Whether the guess is between the two in both coordinates, up to the reach: the likelier
        // places first. The computed points jump about by their rounding, so the others come too.
        let between = |[(_, p), (_, q)]: &Piece| {
            let one = |p: f64, q: f64| p.min(q) <= reach && p.max(q) >= -reach;
            one(p.x, q.x) && one(p.y, q.y)
        };
        let mut likely: BinaryHeap<Waiting> = BinaryHeap::new();
        let mut others: BinaryHeap<Waiting> = BinaryHeap::new();
        for [a, b] in pieces {
            charge_units(budget, stop, units)?;
            let (p, q) = (self.read(a, guess), self.read(b, guess));
            for (t, p) in [(a, p), (b, q)] {
                if within(p) {
                    return Ok(Place::At(t));
                }
            }
            likely.push(Waiting {
                runs: f64::INFINITY,
                piece: [(a, p), (b, q)],
            });
        }
        for turn in 0..PLACES + 2 * likely.len() {
            // Every other time the longest part, so that none is left behind: the curve may come by
            // the guess twice in a part whose ends are on one side of it.
            let long = |q: &BinaryHeap<Waiting>| q.peek().map_or(0.0, |w| w.runs);
            let next = if turn % 2 == 1 && long(&others) > long(&likely) {
                others.pop()
            } else {
                likely.pop().or_else(|| others.pop())
            };
            let Some([(a, p), (b, q)]) = next.map(|w| w.piece) else {
                return Ok(Place::None);
            };
            charge_units(budget, stop, units)?;
            let (over, least, rate) = self.whereabouts([a, b], guess);
            if over.x.mig() - off.x > most
                || over.y.mig() - off.y > most
                || least - (off.x + off.y) > most
            {
                continue;
            }
            let mid = 0.5 * a + 0.5 * b;
            if !(a < mid && mid < b) {
                continue;
            }
            let m = self.read(mid, guess);
            if within(m) {
                return Ok(Place::At(mid));
            }
            let runs = hypot(rate.x.mag(), rate.y.mag()) * (0.5 * (b - a));
            for piece in [[(a, p), (mid, m)], [(mid, m), (b, q)]] {
                let to = if between(&piece) {
                    &mut likely
                } else {
                    &mut others
                };
                to.push(Waiting { runs, piece });
            }
        }
        // What is left holds the places next to the guess, and is read as it is computed.
        let left: Vec<Piece> = likely.into_iter().chain(others).map(|w| w.piece).collect();
        if left.is_empty() {
            return Ok(Place::None);
        }
        // Of the rounding allowed for, a point has a small share as a rule: the parts by how much of
        // it they need to be in reach, from where the curve is there and not from a computed point.
        let share = |v: Ivl, off: f64| {
            let beyond = v.mid().abs() - reach;
            if beyond <= 0.0 || off <= 0.0 {
                0.0
            } else {
                beyond / off
            }
        };
        let mut near = Vec::with_capacity(left.len());
        for piece in &left {
            charge_units(budget, stop, units)?;
            let [(a, _), (b, _)] = *piece;
            let mid = self.less(0.5 * a + 0.5 * b, guess);
            near.push(share(mid.x, off.x).max(share(mid.y, off.y)));
        }
        for (most, readings) in [
            (0.0625, READINGS),
            (0.25, READINGS / 2),
            (f64::INFINITY, READINGS / 4),
        ] {
            let parts: Vec<Piece> = left
                .iter()
                .zip(&near)
                .filter(|(piece, need)| **need <= most || between(piece))
                .map(|(piece, _)| *piece)
                .collect();
            // At shares that fill it evenly, however many are read: every other time of all the parts
            // by their widths, else of each in turn, as one may be of a few parameters only.
            let mut ends = Vec::with_capacity(parts.len());
            let mut width = 0.0;
            for [(a, _), (b, _)] in &parts {
                width += b - a;
                ends.push(width);
            }
            let shares = (1..=readings).map(|k| (k as f64 * GOLDEN).fract());
            for (k, (share, turn)) in shares.zip(parts.iter().cycle()).enumerate() {
                if k % READINGS_A_UNIT == 0 {
                    charge_units(budget, stop, units)?;
                }
                let (part, share) = if k % 2 == 0 {
                    (Some(turn), share)
                } else {
                    let i = ends.partition_point(|&e| e < share * width);
                    let to = ends.get(i).copied().unwrap_or(width);
                    let part = parts.get(i);
                    let wide = part.map_or(1.0, |[(a, _), (b, _)]| b - a);
                    (part, 1.0 - (to - share * width) / wide)
                };
                let Some([(a, _), (b, _)]) = part else {
                    continue;
                };
                let at = (a + (b - a) * share).clamp(*a, *b);
                if within(self.read(at, guess)) {
                    return Ok(Place::At(at));
                }
            }
        }
        Ok(Place::Open)
    }

    /// `t` moved to the point of its stretch nearest to `guess`, to within the length tolerance, and
    /// to one in `reach` where there is one.
    fn nearest(
        &self,
        t: Touch,
        (guess, reach): (Point2, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Nearest> {
        let mut best = Nearest {
            touch: t,
            away: t.point.distance(guess),
            open: false,
        };
        let Some(over) = Extent1d::new(t.over[0], t.over[1]).filter(|e| e.min() < e.max()) else {
            // it may lie anywhere the piece it is known to within comes
            if best.away > reach {
                let place = self.in_reach(self.spans(t.within), guess, reach, budget, stop)?;
                best.open = !matches!(place, Place::None);
            }
            return Ok(best);
        };
        let better = |best: &mut Nearest, at: f64| {
            let there = self.touch(at, t.over, t.turns);
            let away = there.point.distance(guess);
            if away < best.away {
                (best.touch, best.away) = (there, away);
            }
        };
        better(&mut best, over.min());
        better(&mut best, over.max());
        let pieces = || self.at_breaks([over.min(), over.max()]);
        let (at, certain) = self.closest(pieces(), guess, budget, stop)?;
        if let Some(at) = at {
            // its neighbours too: which of them is exact is their rounding's to say
            for at in [at, at.next_down(), at.next_up()] {
                better(&mut best, at.clamp(over.min(), over.max()));
            }
        }
        if !certain {
            for at in self.feet(over, guess, budget, stop)? {
                better(&mut best, at);
            }
        }
        if best.away > reach {
            // The curve's own nearest place is out of reach, by little or by much. Points are
            // computed to within a rounding of the coordinates, and another may be in reach.
            match self.in_reach(pieces(), guess, reach, budget, stop)? {
                Place::At(at) => better(&mut best, at),
                Place::None => {}
                Place::Open => best.open = true,
            }
        }
        Ok(best)
    }

    /// Whether two stretches, each at its place nearest to one guess, are the two parts of one over
    /// the seam and those places are at it.
    fn one_over_seam(
        &self,
        s: &Touch,
        t: &Touch,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        let (s, t) = if s.at <= t.at { (s, t) } else { (t, s) };
        let (Some(&first), Some(&last)) = (self.cuts.first(), self.cuts.last()) else {
            return Ok(false);
        };
        let parts = |s: &Touch, t: &Touch| s.over[0] <= first && t.over[1] >= last;
        Ok(parts(s, t) && self.closes() && self.about_seam(s.at, t.at, budget, stop)?)
    }
}

/// The largest coordinates in x and in y of control points, each given with its weight; `None` where
/// a weight is not above 0. Each block is paid and the stop asked before it is read.
fn largest(
    mut points: impl ExactSizeIterator<Item = ([f64; 2], f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>> {
    let mut size = [0.0_f64; 2];
    while points.len() > 0 {
        charge_units(budget, stop, 1)?;
        for (p, w) in points.by_ref().take(POINTS_A_UNIT) {
            if w <= 0.0 {
                return Ok(None);
            }
            size = [size[0].max(p[0].abs()), size[1].max(p[1].abs())];
        }
    }
    Ok(Some(size))
}

/// No less than the length of `curve` from `a` to `b`, with no break between them: its largest speed
/// over the time.
fn run(curve: &Curve, a: f64, b: f64) -> f64 {
    let [d] = curve.enclose_derivs_over::<1>(Ivl::new(a, b)).d;
    hypot(d.x.mag(), d.y.mag()) * (b - a)
}

impl Curve2 {
    /// Every place over `over` where this curve touches `partner`, or would if the two were moved
    /// together by the gap there, along the curve: the places where the signed gap turns or stops
    /// changing (module docs). None is left out but on the parts named with them
    /// ([`Touches::open`]): where there are none of either, the curve runs the partner's way
    /// nowhere over the range. A stretch along the partner that runs over the seam of a closed
    /// curve is given as its two parts.
    ///
    /// ```
    /// use scx_curve::{Circle2, Curve2, touch::{Partner, TouchTolerance}};
    /// use scx_num::{budget::{Budget, Stop}, extent1d::Extent1d};
    /// use scx_num::{frame::{Frame2, Sense}, units::Length, vector2d::{Point2, UnitVec2}};
    ///
    /// // A circle of radius 2 about (0, 5) and the x axis: its bottom is 3 above, its top 7.
    /// let frame = Frame2::new(Point2::new(0.0, 5.0), *UnitVec2::X).unwrap();
    /// let curve = Curve2::from(Circle2::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
    /// let axis = Partner::Line { at: Point2::new(0.0, 0.0), along: UnitVec2::X };
    /// let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    /// let tol = TouchTolerance { length: 1e-6, kink: 1e-6 };
    /// let found = curve
    ///     .touches(over, axis, tol, &mut Budget::new(10_000), &Stop::new())
    ///     .unwrap();
    /// let gaps: Vec<f64> = found.found.iter().map(|t| t.gap.round()).collect();
    /// assert_eq!(gaps, [7.0, 3.0]);
    /// ```
    ///
    /// # Errors
    ///
    /// [`NoTouch`], but for [`NoTouch::NeverTurns`], [`NoTouch::OutOfReach`] and
    /// [`NoTouch::Unsettled`]. The budget pays a
    /// unit for each piece of the curve looked at (more above degree 3, [`enclosure_units`]), and
    /// before that one for every 64 control points copied and every 64 knots listed.
    pub fn touches(
        &self,
        over: Extent1d,
        partner: Partner,
        tol: TouchTolerance,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Touches> {
        self.touch_search(over, partner, tol, budget, stop)?
            .all(over, budget, stop)
    }

    /// The place over `over` where this curve touches `partner`, or comes nearest to it, that
    /// `pick` asks for: the one nearest to a start guess, or the one with the smallest gap. It is
    /// picked from all of [`Curve2::touches`], those out of reach left aside first, so there is no
    /// better one among them. Places as good to within the tolerance are all given ([`NearestTouch::tied`]), and the first along the curve
    /// is the answer, so rounding never settles a tie.
    ///
    /// ```
    /// use scx_curve::{Curve2, touch::{Partner, TouchPick, TouchTolerance}};
    /// use scx_num::{budget::{Budget, Stop}, extent1d::Extent1d, vector2d::{Point2, UnitVec2}};
    /// use scx_nurbs::{KnotVector, NurbsCurve};
    ///
    /// // The arch y = 4 t (1 - t), x = t: its top (1/2, 1) lies a quarter under the line y = 5/4.
    /// let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    /// let arch = NurbsCurve::new(knots, vec![[0.0, 0.0], [0.5, 2.0], [1.0, 0.0]], None).unwrap();
    /// let line = Partner::Line { at: Point2::new(0.0, 1.25), along: UnitVec2::X };
    /// let guess = Point2::new(0.4, 1.0);
    /// let found = Curve2::from(arch)
    ///     .nearest_touch(
    ///         Extent1d::new(0.0, 1.0).unwrap(),
    ///         line,
    ///         TouchPick::Near { guess, reach: 1.0 },
    ///         TouchTolerance { length: 1e-6, kink: 1e-6 },
    ///         &mut Budget::new(10_000),
    ///         &Stop::new(),
    ///     )
    ///     .unwrap();
    /// assert!((found.touch.at - 0.5).abs() < 1e-12 && (found.touch.gap + 0.25).abs() < 1e-12);
    /// assert!(!found.touch.tangent && found.tied.is_empty());
    /// ```
    ///
    /// # Errors
    ///
    /// [`NoTouch`]: none there, none within reach, one that may be ([`NoTouch::Unsettled`]), or an input or a budget that gives no answer.
    pub fn nearest_touch(
        &self,
        over: Extent1d,
        partner: Partner,
        pick: TouchPick,
        tol: TouchTolerance,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NearestTouch> {
        if let TouchPick::Near { guess, reach } = pick
            && (!guess.is_finite() || reach.is_nan() || reach < 0.0)
        {
            return Err(NoTouch::Guess);
        }
        let search = self.touch_search(over, partner, tol, budget, stop)?;
        let mut scored = Vec::new();
        let Touches { found, open } = search.all(over, budget, stop)?;
        for t in found {
            scored.push(match pick {
                TouchPick::Near { guess, reach } => {
                    search.nearest(t, (guess, reach), budget, stop)?
                }
                TouchPick::LeastGap => Nearest {
                    touch: t,
                    away: t.gap.abs(),
                    open: false,
                },
            });
        }
        // the best of all, the first along the curve where the numbers are the same
        let best = scored
            .iter()
            .reduce(|s, t| if t.away < s.away { t } else { s });
        let (nearest, least) = best.map_or((None, f64::INFINITY), |n| (Some(n.touch), n.away));
        let reach = match pick {
            TouchPick::Near { reach, .. } => reach,
            TouchPick::LeastGap => f64::INFINITY,
        };
        let good = scored
            .iter()
            .filter(|n| n.away <= reach && n.away <= least + tol.length);
        let mut good: Vec<Touch> = good.map(|n| n.touch).collect();
        // One that may be in reach is neither left out nor given, unless it is the place of one that
        // is: a stretch over the seam ends there in both its parts.
        for n in scored.iter().filter(|n| n.open) {
            let mut known = false;
            for t in &good {
                known = known || search.one_over_seam(t, &n.touch, budget, stop)?;
            }
            if !known {
                return Err(NoTouch::Unsettled {
                    nearest: Some(n.touch),
                    distance: n.away,
                });
            }
        }
        // a stretch over the seam, given as its two parts, is nearest at the seam in both
        if let [first, .., last] = good.as_slice()
            && search.one_over_seam(first, last, budget, stop)?
        {
            good.pop();
        }
        // nor is one that may be where the way is not proved, but for the place about which that is
        for part in open {
            let known = good
                .iter()
                .any(|t| part[0] <= t.over[1] && t.over[0] <= part[1]);
            if !known && search.may_beat(part, least, pick, budget, stop)? {
                return Err(NoTouch::Unsettled {
                    nearest,
                    distance: least,
                });
            }
        }
        let nearest = nearest.ok_or(NoTouch::NeverTurns)?;
        let mut good = good.into_iter();
        let touch = good.next().ok_or(NoTouch::OutOfReach {
            nearest,
            distance: least,
        })?;
        Ok(NearestTouch {
            touch,
            tied: good.collect(),
        })
    }

    /// The search over `over`, its inputs checked. The tolerance is no less than eight times what the
    /// curve runs from one double of its parameter to the next.
    fn touch_search(
        &self,
        over: Extent1d,
        partner: Partner,
        tol: TouchTolerance,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Search<'_>> {
        let centre = match partner {
            Partner::Circle { centre, .. } => Some(centre),
            Partner::Line { .. } => None,
        };
        // the partner's numbers are looked at before the curve is moved by them
        let partner_size = partner.size(tol.length).ok_or(NoTouch::Partner)?;
        let (up, base) = lifted(self, centre, budget, stop)?;
        let (mut length, mut size, mut step) = (0.0_f64, 0.0_f64, 0.0_f64);
        let units = enclosure_units(&up);
        let listed = match &up {
            Curve::Nurbs(n) => n.knots().len(),
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let quarters = (over.max() - over.min()) / std::f64::consts::FRAC_PI_2;
                quarters.clamp(0.0, MAX_PIECES as f64) as usize
            }
            _ => 0,
        };
        charge_units(budget, stop, (1 + listed / POINTS_A_UNIT) as u64)?;
        let cuts = pieces(&up, over)?;
        for w in cuts.windows(2) {
            let [a, b] = *w else { continue };
            charge_units(budget, stop, units)?;
            let runs = run(&up, a, b);
            length += runs;
            let far = a.abs().max(b.abs());
            step = step.max(runs / (b - a) * (far.next_up() - far));
            let hull = self.enclose_over(a, b);
            size = size.max(hull.x.mag()).max(hull.y.mag());
        }
        let size = size.max(partner_size);
        let least = (MIN_TOLERANCE_ROUNDINGS * f64::EPSILON * size).max(8.0 * step);
        let kink = (0.0..=std::f64::consts::FRAC_PI_2).contains(&tol.kink);
        if !(tol.length.is_finite() && tol.length >= least && tol.length > 0.0 && kink) {
            return Err(NoTouch::Tolerance { least });
        }
        let level = (tol.length / length.max(tol.length)).min(MOST_LEVEL);
        Ok(Search {
            curve: self,
            up,
            base,
            cuts,
            partner,
            tol,
            level,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    /// `spans` spans of degree 2 along the x axis, each 1 long.
    fn row(spans: usize) -> Curve2 {
        let mut knots = vec![0.0; 3];
        knots.extend((1..spans).map(|i| i as f64));
        knots.extend([spans as f64; 3]);
        let at = |i: usize| (i as f64 - 0.5).clamp(0.0, spans as f64);
        let points = (0..spans + 2).map(|i| [at(i), 0.0]).collect();
        let knots = KnotVector::new(2, knots).unwrap();
        NurbsCurve::new(knots, points, None).unwrap().into()
    }

    #[test]
    fn a_place_on_a_circle_opposite_the_x_axis_is_at_pi() {
        let circle = Partner::Circle {
            centre: Point2::new(0.0, 0.0),
            radius: 1.0,
        };
        for zero in [0.0, -0.0] {
            let place = circle.place(Point2::new(-3.0, zero));
            assert_eq!(place, core::f64::consts::PI, "{zero:?}");
        }
    }

    #[test]
    fn control_points_and_weights_are_read_block_by_block_as_they_are_paid() {
        let n = 10 * POINTS_A_UNIT + 5;
        // grant, and after how many points the stop is set
        let run = |grant: u64, set_at: usize, bad: usize| {
            let stop = Stop::new();
            let mut points = (0..n).map(|i| {
                if i == set_at {
                    stop.set();
                }
                (
                    [i as f64, -2.0 * i as f64],
                    if i == bad { 0.0 } else { 1.0 },
                )
            });
            let mut budget = Budget::new(grant);
            let size = largest(&mut points, &mut budget, &stop).map_err(|e| e.kind());
            (size, n - points.len())
        };
        let last = (n - 1) as f64;
        assert_eq!(run(11, n, n), (Ok(Some([last, 2.0 * last])), n));
        for grant in 0..11 {
            let read = grant as usize * POINTS_A_UNIT;
            assert_eq!(run(grant, n, n), (Err(ErrorKind::Exhausted), read));
        }
        for set_at in [0, 100, 400] {
            let read = (set_at / POINTS_A_UNIT + 1) * POINTS_A_UNIT;
            assert_eq!(run(11, set_at, n), (Err(ErrorKind::Cancelled), read));
        }
        assert_eq!(run(11, n, 200), (Ok(None), 201));
    }

    #[test]
    fn a_length_costs_a_unit_a_span_and_ends_at_its_limit_its_grant_or_a_stop() {
        let go = Stop::new();
        let line = Partner::Line {
            at: Point2::new(0.0, 1.0),
            along: UnitVec2::X,
        };
        let tol = TouchTolerance {
            length: 1e-6,
            kink: 1e-6,
        };
        for spans in [1_usize, 16, 256, 4096] {
            let c = row(spans);
            let end = spans as f64;
            let over = Extent1d::new(0.0, end).unwrap();
            let s = c
                .touch_search(over, line, tol, &mut Budget::new(1 << 20), &go)
                .unwrap();
            let run = |ends: [f64; 2], most: f64, limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                (s.length(ends, most, &mut budget, stop), budget.used())
            };
            let (whole, used) = run([0.0, end], f64::INFINITY, 1 << 20, &go);
            assert_eq!(used, spans as u64);
            assert!((end..=1.01 * end).contains(&whole.unwrap()), "{spans}");
            // from inside one span to inside another
            let (_, used) = run([0.25, end - 0.25], f64::INFINITY, 1 << 20, &go);
            assert_eq!(used, spans as u64);
            // no more is read than it takes to pass the limit
            let (part, used) = run([0.0, end], 0.5, 1 << 20, &go);
            assert!(part.unwrap() > 0.5 && used == 1);
            // a grant one short, and a stop
            let (short, _) = run([0.0, end], f64::INFINITY, spans as u64 - 1, &go);
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
            let set = Stop::new();
            set.set();
            let (ended, used) = run([0.0, end], f64::INFINITY, 1 << 20, &set);
            assert_eq!(ended.unwrap_err().kind(), ErrorKind::Cancelled);
            assert!(used <= 1);
        }
    }
}
