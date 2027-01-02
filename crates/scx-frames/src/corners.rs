// Written for solidcorex. Apache-2.0.
//! A section's corners (research 86 §4, task FR5): how its outline turns at each joint, which
//! of its arcs are inside corners' fillets, and how far a line leaves the box round a section.
//! The measures a member's fit is decided on: an open section (an angle, a channel, a beam)
//! against a closed one (a tube, a bar), an inside fillet that squaring would cut into, the
//! far side of the members an end fits against.
//!
//! **The outline** is a [`Region`]'s outer loop, so it is closed, simple and counter-clockwise
//! already (the region reversed it if it was drawn clockwise). The material is then on the left
//! of travel, and a joint turning left is a convex corner of the material, one turning right an
//! inside corner. No winding sum is needed (the pin summed chord areas, which mis-signs an
//! outline made mostly of arcs).
//!
//! **A turn** ([`Turn`]) is the signed angle from the tangent a segment arrives with to the one
//! the next leaves with, `atan2(cross, dot)` in `[-pi, pi]`: positive convex, negative inside,
//! zero smooth. It is scale-free where the pin's `(b - a) x (d - c) * winding` grew with the
//! side lengths. Whether a negative turn *matters* is a geometric rule on the region's own
//! resolution, in place of the pin's `-1e-9`: it is an inside corner when the sideways
//! deviation it makes over the shorter adjacent side, `|angle| * reach`, exceeds the zone.
//! A kink of `1e-12` rad on a 100 mm side is the same place as straight; one of `1e-3` is not.
//!
//! **A turn straight back.** Two circles touch at a point: a horn of material between them ends
//! there in a convex tip, `pi`, and a notch of the same shape in an inside corner, `-pi`. Their
//! tangents are the same two, so the turn is read from the bends. In the frame of the leaving
//! tangent and its left normal, the leaving segment is at `k_b s^2 / 2` a distance `s` from the
//! joint, and the arriving one, run back, at `-k_a s^2 / 2`, with `k` the curvature in the way of
//! travel, positive turning left. The material is on the left of the leaving segment, so it is the
//! thin wedge between the two where the arriving one is the further left, `k_a + k_b < 0`, and all
//! but that wedge where `k_a + k_b > 0`. A line has `k = 0`. Where the sum is zero the two run on
//! as one to the second order, and the corner is refused ([`CornersError::EqualBends`]).
//!
//! **A turn nearly straight back.** With an angle `g` left between the two, the arriving segment, run
//! back, is `g s - (k_a + k_b) s^2 / 2` further left than the leaving one. Where `g` and the bends
//! agree on the side, the turn is the angle. Where they don't, the two cross again a little way on,
//! and it depends on how far apart they get before that, the thickness of the lens between the tip
//! and the crossing: thinner than the region's resolution it counts as not there, so the bends
//! decide and the turn is `pi` or `-pi`, as if it were straight back. At the resolution and above it
//! the angle decides. It does too where the shorter of the two ends before they have crossed and
//! parted again: an ellipse's arc and its chord are all lens, and the material is in it. An ellipse
//! leaves the circle it bends as, sooner the sharper its end is, so with one the two are looked at
//! themselves: the bends decide only if they have the sides right near the end of the shorter, and
//! the two are nowhere the resolution apart the other way round before that. So it is with an arc whose
//! ends aren't equally far from its centre, which a region takes as long as they differ by no more than
//! the resolution: no circle goes through both. Equal bends are refused where the two are nowhere the
//! resolution apart.
//!
//! **An inward arc** is an arc or ellipse arc turning against the loop (reversed sense): an
//! inside corner's fillet. The whole turning of the outline closes: the joint turns plus the
//! arcs' signed sweeps add up to a full turn, `2 pi` (the turning number of a simple closed
//! curve), which is the truth the tests check.
//!
//! **The box** ([`SectionBox`], [`Passage`]): the rectangle of a section extended without end
//! along its normal. A line's passage through it is the interval of the line's parameter inside
//! both slabs, closed form `(side - end) . n / (t . n)` per slab. A slab the line runs exactly
//! along never stops it (the pin treated `|t . n| <= 1e-9` so, and a line outside the slab
//! counted as inside); a line nearly along it just has a very far crossing, which is the
//! geometry.
//!
//! | Rust                        | The pin's (`solidcore-ops` `section_corners`, kernel `query::section_corners`) |
//! |-----------------------------|----------------------------------------------------------------|
//! | [`corners`], [`Corners`]    | `measure_corner_turns`, `CornerTurns`                           |
//! | [`Corners::inward_arcs`]    | `inward_arcs`, `inside_corner_arcs`                             |
//! | [`Corners::is_open`]        | `is_open` (its `INWARD` tolerance becomes the region's zone)    |
//! | [`Corners::sharpest`]       | `sharpest_turn` (an angle, not a length-scaled cross product)   |
//! | [`SectionBox`], [`SectionBox::passage`], [`Passage::exit`] | `exit_through_box`        |
//! | [`SectionBox::reach`]       | `reach_through_box`, `slab_exits`, `nearest`                    |
//! | [`RoundBar`], [`RoundBar::exit`] | `exit_through_round`                                       |
//! | [`reach_through_rounds`]    | `reach_through_rounds`                                          |
//!
//! **The reach** of a member's end ([`SectionBox::reach`], [`reach_through_rounds`]): the
//! farthest any point of its section runs on along the member before it leaves the box round
//! another's section, or the round bar about another's line, the pin's #23490. A point's exit
//! from a box is the nearer of its two slabs' far crossings, each affine in the point, so over
//! a rectangle it is greatest at a corner or where an edge crosses the line on which the two
//! are equal. A point's exit from a bar is the farther root of a quadratic, concave along an
//! edge, so it is greatest at an end of the edge, where its derivative is zero, or where the
//! line just touches the bar, each a root of a quadratic in the edge's parameter. As for the
//! passage, a slab or a bar the line runs exactly along never stops it, where the pin took
//! `1e-9` of the direction's square part as along: a line nearly along it has a far crossing,
//! which is the geometry.
//!
//! Not ported: the winding sum (the region is already counter-clockwise), the record types.

use core::f64::consts::PI;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};
use scx_planar::{Region, Segment};

/// Why corners were not measured or a box not made: one typed cause.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CornersError {
    /// The outline's segment `segment` is a cubic Bezier: its bend has no one sense, and the
    /// planar Boolean and offset refuse it too. Arcs and ellipse arcs are measured.
    General {
        /// The segment's index in the outer loop.
        segment: usize,
    },
    /// The outline turns straight back where segment `joint` starts, or so nearly that it makes less
    /// than the resolution, and it and the segment before it bend alike there: neither their tangents
    /// nor their curvatures tell a convex tip from an inside corner.
    ///
    /// [`ErrorKind::Unsupported`], as the outline is a valid one: a region refuses a segment laid back
    /// on the one before it, but at a coarse resolution it takes an ellipse's arc beside the circle
    /// that bends as it does.
    EqualBends {
        /// The index of the segment that leaves the joint, as [`Turn::joint`].
        joint: usize,
    },
    /// A number of the box or the line is not finite.
    NotFinite,
    /// The direction has no length (below what a direction needs).
    ZeroDirection,
    /// Side `side` (0: `a -> b`, 1: `a -> d`) of the box is no longer than the resolution.
    DegenerateBox {
        /// The side.
        side: usize,
    },
    /// The four corners are not a rectangle: the farthest corner is `deviation` from
    /// `b + d - a`, or the sides are `deviation` from square, more than the resolution.
    NotRectangle {
        /// The deviation (mm).
        deviation: f64,
    },
    /// A round bar the end lies in has a radius that is not finite and positive.
    Radius {
        /// The radius (mm).
        radius: f64,
    },
    /// The farthest reach asked is negative.
    Most {
        /// The reach (mm).
        most: f64,
    },
}

impl CornersError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::General { .. } | Self::EqualBends { .. } => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::General { .. } => "general",
            Self::EqualBends { .. } => "equal_bends",
            Self::NotFinite => "not_finite",
            Self::ZeroDirection => "zero_direction",
            Self::DegenerateBox { .. } => "degenerate_box",
            Self::NotRectangle { .. } => "not_rectangle",
            Self::Radius { .. } => "radius",
            Self::Most { .. } => "most",
        }
    }
}

impl core::fmt::Display for CornersError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::General { segment } => {
                write!(
                    f,
                    "outline segment {segment} is a cubic, which has no one bend"
                )
            }
            Self::EqualBends { joint } => {
                write!(
                    f,
                    "the outline turns straight back at the start of segment {joint} between two \
                     equal bends, which tell no convex corner from an inside one"
                )
            }
            Self::NotFinite => write!(f, "a number is not finite"),
            Self::ZeroDirection => write!(f, "the direction has no length"),
            Self::DegenerateBox { side } => {
                write!(f, "side {side} of the box is no longer than the resolution")
            }
            Self::NotRectangle { deviation } => {
                write!(f, "the corners are {deviation} from a rectangle")
            }
            Self::Radius { radius } => {
                write!(
                    f,
                    "a round bar's radius {radius} is not finite and positive"
                )
            }
            Self::Most { most } => write!(f, "the farthest reach {most} is negative"),
        }
    }
}

impl core::error::Error for CornersError {}

/// How the outline turns at one joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Turn {
    /// The index of the segment that leaves the joint (the one before it arrives).
    pub joint: usize,
    /// Where the joint is.
    pub at: Point2,
    /// The signed turn from the arriving tangent to the leaving one (radians, `[-pi, pi]`):
    /// positive convex, negative inside, zero smooth. Where the outline turns straight back, to
    /// within the resolution, it is pi for a convex tip and -pi for an inside corner, by the way the
    /// two segments bend.
    pub angle: f64,
    /// The sideways deviation the turn makes over the shorter adjacent side, `|angle|` times
    /// the shorter chord (mm). The turn is a corner, not a smooth joint, when this exceeds the
    /// resolution's zone.
    pub reach: f64,
    /// A negative turn with `reach` above the zone: an inside corner with no fillet.
    pub inside: bool,
}

/// How a section's outline turns: every joint's [`Turn`], and which segments are inward arcs.
#[derive(Debug, Clone, PartialEq)]
pub struct Corners {
    turns: Vec<Turn>,
    inward: Vec<bool>,
    arc_sweeps: f64,
}

/// Measure how `region`'s outer loop turns at its corners. A joint of a whole circle (its one
/// segment closes on itself) is smooth and has no turn.
///
/// # Errors
///
/// [`CornersError::General`] for a cubic, a hyperbola arc or a Bézier segment;
/// [`CornersError::EqualBends`] where the outline turns straight back between equal bends.
pub fn corners(region: &Region) -> Result<Corners, CornersError> {
    let segs = region.outer().segments();
    let zone = region.resolution().zone().mm();
    if let Some(i) = segs.iter().position(|s| {
        matches!(
            s,
            Segment::Cubic { .. } | Segment::Conic { .. } | Segment::Bezier(_)
        )
    }) {
        return Err(CornersError::General { segment: i });
    }
    let inward = segs
        .iter()
        .map(|s| bend_sense(s) == Some(Sense::Reversed))
        .collect();
    let arc_sweeps = segs.iter().map(sweep).sum();
    let n = segs.len();
    let mut turns = Vec::new();
    if n > 1 {
        for (a, (next, b)) in segs.iter().zip(segs.iter().enumerate().cycle().skip(1)) {
            let angle = turn(a, b, zone).ok_or(CornersError::EqualBends { joint: next })?;
            let reach = angle.abs() * chord(a).min(chord(b));
            turns.push(Turn {
                joint: next,
                at: b.start(),
                angle,
                reach,
                inside: angle < 0.0 && reach > zone,
            });
        }
    }
    Ok(Corners {
        turns,
        inward,
        arc_sweeps,
    })
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn chord(s: &Segment) -> f64 {
    s.start().distance(s.end())
}

/// The turn from `a` to `b` at the resolution `zone`: the angle from tangent to tangent, and where
/// that is nearly straight back and the bends say the opposite within `zone`, `pi` or `-pi` by them
/// (the module's "A turn nearly straight back"). `None` for equal bends within `zone`.
fn turn(a: &Segment, b: &Segment, zone: f64) -> Option<f64> {
    let (t0, t1) = (a.derivative_at(1.0), b.derivative_at(0.0));
    let (cross, dot) = (cross(t0, t1), t0.dot(t1));
    let angle = fmath::atan2(cross, dot);
    if dot >= 0.0 {
        return Some(angle);
    }
    let bends = [curvature(a, 1.0), curvature(b, 0.0)];
    // twice the sine of half the angle left to straight back
    let open = 2.0 * fmath::cos(0.5 * angle);
    let lens = Lens::new(open, bends);
    // No two points of the segments as far along are further apart than this, whatever the bends.
    let swung = open * a.length_bound().min(b.length_bound());
    if lens.thickness.min(swung) >= zone {
        return Some(angle);
    }
    let [ka, kb] = bends;
    let sum = ka + kb;
    let off = ka.abs() * bend_rounding(a, b.start()) + kb.abs() * bend_rounding(b, b.start());
    let tip = if sum < -off {
        PI
    } else if sum > off {
        -PI
    } else {
        return None;
    };
    // The bends speak of what is past the crossing. There the two get the resolution apart again only
    // from 1.2 times as far on, `(1 + sqrt(2)) / 2`; a segment that ends at the crossing or before
    // it, as an arc and its chord do, has nothing there.
    let far = farthest(a, b.start()).min(farthest(b, b.start()));
    let parts = || {
        if is_as_it_bends(a) && is_as_it_bends(b) {
            far > 1.1 * lens.length
        } else {
            bends_hold(a, b, far / 1.1, tip, zone)
        }
    };
    Some(if angle * tip < 0.0 && parts() {
        tip
    } else {
        angle
    })
}

/// Whether the segment is the line or the circle that it bends as at its end, all along. An ellipse's
/// arc is not. An arc is, if its ends are equally far from its centre but for rounding ([`ROUNDING`]).
fn is_as_it_bends(s: &Segment) -> bool {
    match *s {
        Segment::Ellipse { .. } => false,
        Segment::Arc {
            centre, start, end, ..
        } => {
            let apart = (start.distance(centre) - end.distance(centre)).abs();
            apart <= ROUNDING * (size(start) + size(end) + size(centre))
        }
        _ => true,
    }
}

/// Whether what the bends say, `tip`, is so of the two segments themselves: `far` from the joint they
/// have those sides, and nearer they are nowhere `zone` apart with the sides changed. Looked at from
/// `far` inwards, each time 0.85 times as far out, which finds how thick a lens is to a hundredth, to
/// where no two places are `zone` apart.
fn bends_hold(a: &Segment, b: &Segment, far: f64, tip: f64, zone: f64) -> bool {
    let changed = |at: f64| {
        let left = further_left(a, b, at);
        left * tip < 0.0 && 2.0 * at * fmath::sin(0.5 * left.abs().min(PI)) >= zone
    };
    further_left(a, b, far) * tip > 0.0
        && !core::iter::successors(Some(far), |at| Some(0.85 * at))
            .take_while(|at| 2.0 * at >= zone)
            .any(changed)
}

/// How much further left than the leaving `b` the arriving `a`, run back, is at `far` from their
/// joint: the angle between the two places there; 0 where one doesn't get that far.
fn further_left(a: &Segment, b: &Segment, far: f64) -> f64 {
    let (Some(back), Some(on)) = (reached(a, 1.0, far), reached(b, 0.0, far)) else {
        return 0.0;
    };
    let ahead = b.derivative_at(0.0);
    let left = |q: Point2| {
        let way = q - b.start();
        fmath::atan2(cross(ahead, way), ahead.dot(way))
    };
    left(back) - left(on)
}

/// Where the segment is `far` from its end at the parameter `end`, 0 or 1; `None` where its middle and
/// its other end are both nearer.
///
/// An arc whose ends aren't equally far from its centre is read on the circle between the two, which
/// misses both, and near a joint that can change the sides. It is led through its ends here: moved by
/// what it misses them by, the more by one the nearer that is.
fn reached(s: &Segment, end: f64, far: f64) -> Option<Point2> {
    let (first, last) = (s.start() - s.point_at(0.0), s.end() - s.point_at(1.0));
    let place = |at: f64| s.point_at(at) + first * (1.0 - at) + last * at;
    let p = place(end);
    let past = |at: f64| place(at).distance(p) >= far;
    let mut beyond = [0.5, 1.0 - end].into_iter().find(|&at| past(at))?;
    let mut within = end;
    for _ in 0..50 {
        let middle = 0.5 * (within + beyond);
        if past(middle) {
            beyond = middle;
        } else {
            within = middle;
        }
    }
    Some(place(beyond))
}

/// How far from its end `p` the segment gets, by its middle and its other end: a long arc comes back.
fn farthest(s: &Segment, p: Point2) -> f64 {
    let ends = s.start().distance(p).max(s.end().distance(p));
    ends.max(s.point_at(0.5).distance(p))
}

/// What two segments have between them from a tip to where they cross again, each taken for the
/// circle, or the line, that bends as it does at the tip: for lines and for arcs of a circle that is
/// exact ([`is_as_it_bends`]).
struct Lens {
    /// How far apart the two get.
    thickness: f64,
    /// How far from the tip they cross.
    length: f64,
}

impl Lens {
    /// The lens at a tip with `open` left to straight back, twice the sine of half that angle `g`,
    /// between an arriving segment of curvature `ka` and a leaving one of `kb`.
    ///
    /// Run from the tip the two have the curvatures `-ka` and `kb`. Circles of signed radii `p` and
    /// `q` that cross at the angle `g` have their centres `d` apart, `d^2 = (p - q)^2 + p q open^2`,
    /// and are `|d - |p - q||` apart between the crossings, which are `2 |p q| sin g / d` from one
    /// another. Written with curvatures, for a line to be the circle of curvature 0, and without the
    /// difference, which would cancel. Two lines don't meet again: neither number is finite.
    fn new(open: f64, [ka, kb]: [f64; 2]) -> Self {
        let sum = ka + kb;
        let root = (sum * sum - ka * kb * open * open).max(0.0).sqrt();
        let sine = open * (1.0 - 0.25 * open * open).max(0.0).sqrt();
        Self {
            thickness: open * open / (sum.abs() + root),
            length: 2.0 * sine / root,
        }
    }
}

/// What rounding takes from a curvature, as a part of it and of the sizes it is made of
/// ([`bend_rounding`]).
///
/// A coordinate that was turned by an angle and moved is off by up to `2.5 eps` of the point's size
/// (the sine, the product, the sum, the move), so a radius by `8 eps` of the sizes of its two ends.
/// On an ellipse there is also the place on it, whose angle is read to about `17 eps`. This is twice
/// the larger.
const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// The size of a place's coordinates, which their rounding goes by.
fn size(q: Point2) -> f64 {
    q.x.abs() + q.y.abs()
}

/// The part of its curvature at its end `p` that rounding may have taken from `s`; a line has none
/// to take from.
///
/// An arc's radius `r` that is off by `e` changes `1 / r` by `e / r` of it. On an ellipse
/// `c + A cos t + B sin t` an end at `d` from the centre that is off by `e` changes the curvature
/// `|A| |B| / |T|^3`, `T` the derivative by `t`, by less than three times `e d / l^2` of it, `l` the
/// shorter semi-axis.
fn bend_rounding(s: &Segment, p: Point2) -> f64 {
    let (centre, per) = match *s {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => {
            let least = major.length() * ratio.min(1.0);
            (centre, p.distance(centre) / (least * least))
        }
        Segment::Arc { centre, .. } => (centre, 1.0 / p.distance(centre)),
        _ => return 0.0,
    };
    3.0 * ROUNDING * (1.0 + (size(p) + size(centre)) * per)
}

/// The curvature of `s` at its parameter `at`, positive where it turns left the way it runs; not a
/// number, which decides nothing, where its derivatives are not finite.
fn curvature(s: &Segment, at: f64) -> f64 {
    if matches!(s, Segment::Line { .. }) {
        return 0.0;
    }
    match s.derivatives(at, 2).as_deref() {
        Some([d, dd]) => {
            let speed = d.length();
            cross(*d, *dd) / (speed * speed * speed)
        }
        _ => f64::NAN,
    }
}

/// The sense an arc, circle or ellipse arc turns in.
fn bend_sense(s: &Segment) -> Option<Sense> {
    match *s {
        Segment::Arc { sense, .. }
        | Segment::Circle { sense, .. }
        | Segment::Ellipse { sense, .. } => Some(sense),
        _ => None,
    }
}

/// An arc's signed turning (counter-clockwise positive): the tangent's turn along it.
fn sweep(s: &Segment) -> f64 {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (u, v) = (
                Vec2::new(start.x - centre.x, start.y - centre.y),
                Vec2::new(end.x - centre.x, end.y - centre.y),
            );
            let mut a = fmath::atan2(cross(u, v), u.dot(v));
            match sense {
                Sense::Forward if a < 0.0 => a += core::f64::consts::TAU,
                Sense::Reversed if a > 0.0 => a -= core::f64::consts::TAU,
                _ => {}
            }
            a
        }
        Segment::Circle { sense, .. } => match sense {
            Sense::Forward => core::f64::consts::TAU,
            Sense::Reversed => -core::f64::consts::TAU,
        },
        _ => 0.0,
    }
}

impl Corners {
    /// Every joint's turn, in loop order (none for a lone circle).
    #[must_use]
    pub fn turns(&self) -> &[Turn] {
        &self.turns
    }

    /// For each outline segment, whether it is an inside corner's fillet: an arc turning against
    /// the loop (an angle's or a channel's root). Squaring it would cut into the material.
    #[must_use]
    pub fn inward_arcs(&self) -> &[bool] {
        &self.inward
    }

    /// The joints that are inside corners with no fillet, in loop order.
    pub fn inside_joints(&self) -> impl Iterator<Item = &Turn> {
        self.turns.iter().filter(|t| t.inside)
    }

    /// The turn most against the loop, if any joint turns against it at all (the pin's
    /// `sharpest_turn`, as an angle).
    #[must_use]
    pub fn sharpest(&self) -> Option<&Turn> {
        self.turns
            .iter()
            .filter(|t| t.angle < 0.0)
            .min_by(|a, b| a.angle.total_cmp(&b.angle))
    }

    /// Whether the section is open, like an angle, a channel or a beam: some arc is an inside
    /// fillet or some joint an inside corner. A tube's or a bar's never is.
    #[must_use]
    pub fn is_open(&self) -> bool {
        self.inward.iter().any(|a| *a) || self.turns.iter().any(|t| t.inside)
    }

    /// The outline's whole turning, joint turns plus the arcs' sweeps (radians). A simple
    /// closed counter-clockwise curve turns exactly once, `2 pi`; a straight-sided outline
    /// has no arc sweeps, and an ellipse arc's sweep is not summed (a conic's turning is not
    /// its centre angle), so the identity holds for lines and circular arcs. A tip that the
    /// bends decide ([`Turn::angle`]) is counted as a half turn, which takes from the identity the
    /// angle by which the tip is past straight back.
    #[must_use]
    pub fn total_turning(&self) -> f64 {
        self.turns.iter().map(|t| t.angle).sum::<f64>() + self.arc_sweeps
    }
}

/// The rectangle round a section, extended without end along its normal: a box with two slabs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionBox {
    origin: Point3,
    axes: [UnitVec3; 2],
    length: [f64; 2],
}

/// The part of a line inside a [`SectionBox`]: its parameter (distance, for a unit direction)
/// from `end` runs over `[enter, exit]`. A line along both slabs and inside them is inside
/// everywhere: `-inf` and `inf`. A line that misses the box has `enter > exit`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Passage {
    /// Where the line enters the box (`-inf` when it never does).
    pub enter: f64,
    /// Where the line leaves the box (`inf` when it never does).
    pub exit: f64,
}

impl Passage {
    /// Whether the line is inside the box anywhere (a touch counts).
    #[must_use]
    pub fn hits(&self) -> bool {
        self.enter <= self.exit
    }

    /// How far along the direction from `end` the line leaves the box: `None` when it never
    /// does (along both slabs) or misses the box (the pin's `exit_through_box`, which
    /// answers otherwise: `bug:ray-along-box-never-leaves`).
    #[must_use]
    pub fn exit(&self) -> Option<f64> {
        (self.hits() && self.exit.is_finite()).then_some(self.exit)
    }
}

impl SectionBox {
    /// The box through the rectangle `rect` (corners in order `a, b, c, d`, sides `a -> b` and
    /// `a -> d`) at resolution `res`.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`], [`CornersError::DegenerateBox`] for a side no longer than the
    /// resolution, [`CornersError::NotRectangle`] when `c` is off `b + d - a` or the sides are
    /// off square by more than the resolution.
    pub fn new(rect: [Point3; 4], res: Resolution) -> Result<Self, CornersError> {
        if !rect.iter().all(|p| p.is_finite()) {
            return Err(CornersError::NotFinite);
        }
        let zone = res.zone().mm();
        let [a, b, c, d] = rect;
        let side = |i: usize, v: Vec3| {
            let len = v.length();
            if !(len > zone) {
                return Err(CornersError::DegenerateBox { side: i });
            }
            let n = v
                .normalized()
                .ok_or(CornersError::DegenerateBox { side: i })?;
            Ok((n, len))
        };
        let ((n0, l0), (n1, l1)) = (side(0, b - a)?, side(1, d - a)?);
        let (axes, length) = ([n0, n1], [l0, l1]);
        // The far corner and the squareness are both lengths: how far `c` is from the
        // parallelogram's, and the second side's component along the first.
        let off = (c - (a + (b - a) + (d - a))).length();
        let skew = (d - a).dot(n0.as_vec()).abs();
        let deviation = off.max(skew);
        if !(deviation <= zone) {
            return Err(CornersError::NotRectangle { deviation });
        }
        Ok(Self {
            origin: a,
            axes,
            length,
        })
    }

    /// The part of the line through `end` along `toward` inside the box.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `end` or `toward`,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length.
    pub fn passage(&self, end: Point3, toward: Vec3) -> Result<Passage, CornersError> {
        if !end.is_finite() || !toward.is_finite() {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let from = end - self.origin;
        let mut enter = f64::NEG_INFINITY;
        let mut exit = f64::INFINITY;
        for (n, len) in self.axes.iter().zip(self.length) {
            let s = from.dot(n.as_vec());
            let rate = t.as_vec().dot(n.as_vec());
            if rate == 0.0 {
                if !(0.0..=len).contains(&s) {
                    return Ok(Passage {
                        enter: f64::INFINITY,
                        exit: f64::NEG_INFINITY,
                    });
                }
                continue;
            }
            let (p, q) = ((0.0 - s) / rate, (len - s) / rate);
            enter = enter.max(p.min(q));
            exit = exit.min(p.max(q));
        }
        Ok(Passage { enter, exit })
    }

    /// The far crossing of each slab by the line through `p` along unit `t`, `None` for a slab
    /// it runs exactly along: affine in `p` (the pin's `slab_exits`).
    fn slab_exits(&self, p: Point3, t: UnitVec3) -> [Option<f64>; 2] {
        let from = p - self.origin;
        let mut out = [None; 2];
        for ((o, n), len) in out.iter_mut().zip(&self.axes).zip(self.length) {
            let rate = t.as_vec().dot(n.as_vec());
            if rate != 0.0 {
                let s = from.dot(n.as_vec());
                *o = Some(((0.0 - s) / rate).max((len - s) / rate));
            }
        }
        out
    }

    /// The farthest any point of a member's end leaves the box along `toward`: over `end` and
    /// the rectangles `sections` (each one's corners in order, placed square to the line at
    /// `end`), a point's exit the nearer of its two slab crossings ([`Passage::exit`] for a
    /// point whose line meets the box). `None` where every point's line runs along both slabs
    /// (the pin's `reach_through_box`, #23490).
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `end`, `toward` or corner,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length.
    pub fn reach(
        &self,
        end: Point3,
        toward: Vec3,
        sections: &[[Point3; 4]],
    ) -> Result<Option<f64>, CornersError> {
        if !(end.is_finite()
            && toward.is_finite()
            && sections.iter().flatten().all(|p| p.is_finite()))
        {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let exit = |p: Point3| nearest(self.slab_exits(p, t));
        let mut reach = exit(end);
        let mut take = |s: Option<f64>| {
            if let Some(s) = s.filter(|s| s.is_finite()) {
                reach = Some(reach.map_or(s, |r: f64| r.max(s)));
            }
        };
        for section in sections {
            for (&p, &q) in section.iter().zip(section.iter().cycle().skip(1)) {
                take(exit(p));
                // Where the two slab crossings are equal along the edge `p + u (q - p)`.
                if let ([Some(p1), Some(p2)], [Some(q1), Some(q2)]) =
                    (self.slab_exits(p, t), self.slab_exits(q, t))
                {
                    let u = (p2 - p1) / ((q1 - p1) - (q2 - p2));
                    if u > 0.0 && u < 1.0 {
                        take(exit(p + (q - p) * u));
                    }
                }
            }
        }
        Ok(reach)
    }
}

/// The nearer of two slab crossings, `None` where the line runs along both.
fn nearest([x, y]: [Option<f64>; 2]) -> Option<f64> {
    match (x, y) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (one, None) | (None, one) => one,
    }
}

/// A round bar: the cylinder of `radius` about the line through `a` and `b`, without end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RoundBar {
    /// One end of the axis.
    pub a: Point3,
    /// The other end of the axis.
    pub b: Point3,
    /// The radius (mm).
    pub radius: f64,
}

impl RoundBar {
    /// How far along `toward` from `start` its line leaves the bar: the farther root `s` of
    /// `|((start + s t) - a)⊥| = radius`, `t` the unit `toward` and `⊥` the part square to the
    /// axis (the pin's `exit_through_round`). `None` where the line misses the bar, runs
    /// exactly along it, or the axis's ends are one point.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `start`, `toward` or axis end,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length, [`CornersError::Radius`]
    /// for a radius not finite and positive.
    pub fn exit(&self, start: Point3, toward: Vec3) -> Result<Option<f64>, CornersError> {
        if !(self.radius.is_finite() && self.radius > 0.0) {
            return Err(CornersError::Radius {
                radius: self.radius,
            });
        }
        if !(start.is_finite() && toward.is_finite() && self.a.is_finite() && self.b.is_finite()) {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let Some(w) = (self.b - self.a).normalized() else {
            return Ok(None);
        };
        let square = |v: Vec3| v - w.as_vec() * v.dot(w.as_vec());
        let p = square(start - self.a);
        let c = square(t.as_vec());
        let aa = c.dot(c);
        if aa == 0.0 {
            return Ok(None);
        }
        let bb = 2.0 * p.dot(c);
        let cc = p.dot(p) - self.radius * self.radius;
        let disc = bb * bb - 4.0 * aa * cc;
        if disc < 0.0 {
            return Ok(None);
        }
        let s = (-bb + sqrt(disc)) / (2.0 * aa);
        Ok(s.is_finite().then_some(s))
    }
}

/// How far past `end` along `toward` a member's end is built to leave the round bars `rounds`
/// that `end` lies in: the farthest any point of its section runs on before it leaves such a
/// bar's far side, the section bounded by `sections` (each a rectangle's corners in order,
/// placed square to the line at `end`), and `end` itself. Bars `end` lies outside of are not
/// met. At least 0, at most `most` (the member's own length: a far side that far off is no
/// joint its end makes). The pin's `reach_through_rounds` (#23490).
///
/// Along an edge `p(u) = P + u E` a point's exit is concave in `u`: greatest at an end, where
/// its derivative is zero (`(m.k)^2 = beta^2 (|c|^2 r^2 - |m|^2)`), or where the line just
/// touches the bar (`|m|^2 = |c|^2 r^2`), with `m = c x q(u)`, `k = c x E⊥`, `beta = c.E⊥`, `c`
/// the direction's part square to the axis. Each is a root of a quadratic in `u`, taken with
/// its vertex too: a double root rounds its discriminant below 0 as often as above, and the
/// vertex is where it lies. Every candidate is a point of the edge, so an extra one never makes
/// the reach too far.
///
/// # Errors
///
/// [`CornersError::NotFinite`] for a non-finite `end`, `toward`, `most` or corner,
/// [`CornersError::Most`] for a negative `most`, [`CornersError::ZeroDirection`] for a
/// `toward` with no length, [`CornersError::Radius`] for a bad radius of a bar `end` lies in.
pub fn reach_through_rounds(
    end: Point3,
    toward: Vec3,
    sections: &[[Point3; 4]],
    rounds: &[RoundBar],
    most: f64,
) -> Result<f64, CornersError> {
    if !(end.is_finite()
        && toward.is_finite()
        && most.is_finite()
        && sections.iter().flatten().all(|p| p.is_finite()))
    {
        return Err(CornersError::NotFinite);
    }
    if most < 0.0 {
        return Err(CornersError::Most { most });
    }
    let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
    let mut reach = 0.0_f64;
    for bar in rounds {
        // The nearest point of the axis's segment to `end`: a bar the end isn't in is not met.
        let axis = bar.b - bar.a;
        let off = end - scx_num::line::nearest_on_segment(end, bar.a, bar.b).0;
        let gap = off.length();
        if gap.is_nan() || gap > bar.radius {
            continue;
        }
        if !(bar.radius.is_finite() && bar.radius > 0.0) {
            return Err(CornersError::Radius { radius: bar.radius });
        }
        let Some(w) = axis.normalized() else { continue };
        let square = |v: Vec3| v - w.as_vec() * v.dot(w.as_vec());
        let c = square(t.as_vec());
        let cc = c.dot(c);
        if cc == 0.0 {
            continue;
        }
        let rr = cc * bar.radius * bar.radius;
        // The exit of a point whose part square to the axis, from the axis, is `q`.
        let exit = |q: Vec3| {
            let m = c.cross(q);
            let d = rr - m.dot(m);
            (d >= 0.0)
                .then(|| (-c.dot(q) + sqrt(d)) / cc)
                .filter(|s| s.is_finite())
        };
        if let Some(s) = exit(square(end - bar.a)) {
            reach = reach.max(s);
        }
        for rect in sections {
            for (&p, &next) in rect.iter().zip(rect.iter().cycle().skip(1)) {
                let e = square(next - p);
                let q0 = square(p - bar.a);
                let (m0, k, beta) = (c.cross(q0), c.cross(e), c.dot(e));
                let (kk, mk, m0m0) = (k.dot(k), m0.dot(k), m0.dot(m0));
                let mut us = vec![0.0, 1.0];
                let mut roots = |qa: f64, qb: f64, qc: f64| {
                    // (the pin's guard against a vanishing leading coefficient)
                    if qa.abs() > 1e-300 {
                        us.push(-qb / (2.0 * qa));
                        let disc = qb * qb - 4.0 * qa * qc;
                        if disc >= 0.0 {
                            let r = sqrt(disc);
                            us.extend([(-qb - r) / (2.0 * qa), (-qb + r) / (2.0 * qa)]);
                        }
                    }
                };
                // Where the exit's derivative along the edge is zero.
                roots(
                    kk * (kk + beta * beta),
                    2.0 * mk * (kk + beta * beta),
                    mk * mk - beta * beta * (rr - m0m0),
                );
                // Where the line just touches the bar.
                roots(kk, 2.0 * mk, m0m0 - rr);
                for u in us.into_iter().filter(|u| (0.0..=1.0).contains(u)) {
                    if let Some(s) = exit(q0 + e * u) {
                        reach = reach.max(s);
                    }
                }
            }
        }
    }
    Ok(reach.max(0.0).min(most))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ZONE: f64 = 1e-5;

    /// Asked below the region, which refuses a segment laid back on the one before it, since the
    /// two touch.
    #[test]
    fn a_segment_laid_back_on_itself_has_equal_bends() {
        for degrees in 0..360_u32 {
            let turned = f64::from(degrees).to_radians();
            for middle in [(0.0, 0.0), (131.7, -48.3), (-2.0e4, 7.0e5)] {
                let case = format!("{degrees} at {middle:?}");
                let at = |radius: f64, angle: f64| {
                    let (sin, cos) = fmath::sin_cos(turned + angle);
                    Point2::new(middle.0 + radius * cos, middle.1 + radius * sin)
                };
                let (centre, tip) = (at(0.0, 0.0), at(3.0, 0.0));
                let line = Segment::line(centre, tip);
                let back = Segment::line(tip, at(1.1, 0.0));
                assert_eq!(turn(&line, &back, ZONE), None, "{case}");
                for (sense, way) in [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)] {
                    let there = Segment::arc(centre, at(3.0, -1.3 * way), tip, sense);
                    let back = Segment::arc(centre, tip, at(3.0, -0.4 * way), sense.reversed());
                    assert_eq!(turn(&there, &back, ZONE), None, "{case}");
                    // run on, it doesn't turn back
                    let on = Segment::arc(centre, tip, at(3.0, 0.4 * way), sense);
                    assert!(turn(&there, &on, ZONE).unwrap().abs() < 1e-8, "{case}");
                }
            }
        }
    }

    /// The lens of the unit circle and a chord is `1 - cos g` thick and `2 sin g` long, and that of
    /// two circles is what their centres' distance leaves between them.
    #[test]
    fn a_lens_is_as_thick_and_long_as_its_circles_leave_it() {
        let near = |got: f64, want: f64| (got - want).abs() < 1e-13 * (1.0 + want.abs());
        for g in [1e-3_f64, 0.1, 0.7, 1.5] {
            let (sin, cos) = fmath::sin_cos(g);
            let open = 2.0 * fmath::sin(0.5 * g);
            for bends in [[0.0, 1.0], [1.0, 0.0], [0.0, -1.0], [-1.0, 0.0]] {
                let lens = Lens::new(open, bends);
                assert!(near(lens.thickness, 1.0 - cos), "{g} {bends:?}");
                assert!(near(lens.length, 2.0 * sin), "{g} {bends:?}");
            }
            // from the tip on, one of radius p and one of radius q turned by g into it
            for [p, q] in [[1.0, 2.0], [2.0, 1.0], [-1.0, 2.0], [3.0, -2.5], [1.5, 1.5]] {
                let lens = Lens::new(open, [-1.0 / p, 1.0 / q]);
                let apart = fmath::hypot(p * sin, p * cos - q);
                assert!(
                    near(lens.thickness, (apart - (p - q).abs()).abs()),
                    "{g} {p} {q}"
                );
            }
        }
    }

    /// Exactly as thick as the resolution the lens is there, and one double thinner it is not.
    #[test]
    fn a_lens_as_thick_as_the_resolution_is_there() {
        let tip = Point2::ORIGIN;
        let below = Segment::arc(
            Point2::new(0.0, -1.0),
            tip,
            Point2::new(0.6, -0.2),
            Sense::Reversed,
        );
        for open in [1e-9, 1e-4, 4e-3] {
            // the line leaves the tip under the circle, and comes out above it
            let line = Segment::line(tip, Point2::new(0.9, -0.9 * open));
            for (a, b, angle_says, bends_say) in [
                (line.reversed(), below, -PI, PI),
                (below.reversed(), line, PI, -PI),
            ] {
                let (t0, t1) = (a.derivative_at(1.0), b.derivative_at(0.0));
                let angle = fmath::atan2(cross(t0, t1), t0.dot(t1));
                let left = 2.0 * fmath::cos(0.5 * angle);
                let thick = Lens::new(left, [curvature(&a, 1.0), curvature(&b, 0.0)]).thickness;
                assert!((angle - angle_says).abs() < 1.01 * open, "{open}");
                assert_eq!(turn(&a, &b, thick), Some(angle), "{open}");
                assert_eq!(turn(&a, &b, thick.next_up()), Some(bends_say), "{open}");
            }
        }
    }

    /// The cap of an ellipse of semi-axes 2 and 1 about `(0, 1)`, 0.122 deep, under a line, an arc of
    /// radius 10 and an ellipse's arc of semi-axes 3 and 0.5, which both sag into it. Run round with the
    /// material outside, as a hole is, both ends are inside corners. A region's outer loop can't have
    /// that outline, so it is asked here. The angles are those of the tangents at the ends.
    #[test]
    fn a_cap_run_round_the_other_way_has_two_inside_corners() {
        let (sin, cos) = fmath::sin_cos(0.5);
        let (x, y) = (2.0 * sin, 1.0 - cos);
        let (from, to) = (Point2::new(-x, y), Point2::new(x, y));
        let about = |up: f64, long: f64, ratio: f64, ends: [Point2; 2], sense: Sense| {
            Segment::ellipse(
                Point2::new(0.0, up),
                Vec2::new(long, 0.0),
                ratio,
                ends,
                sense,
            )
        };
        let below = about(1.0, 2.0, 0.5, [from, to], Sense::Forward);
        let steep = fmath::atan(0.5 * sin / cos);
        let (round, flat) = (fmath::asin(x / 10.0), fmath::asin(x / 3.0));
        let centre = Point2::new(0.0, y + 10.0 * fmath::cos(round));
        let up = y + 0.5 * fmath::cos(flat);
        let over = [
            (Segment::line(to, from), 0.0, 0.11),
            (Segment::arc(centre, to, from, Sense::Reversed), round, 0.08),
            (
                about(up, 3.0, 1.0 / 6.0, [to, from], Sense::Reversed),
                fmath::atan(fmath::tan(flat) / 6.0),
                0.11,
            ),
        ];
        for (above, slant, zone) in over {
            let want = PI - (steep - slant);
            for (a, b, want) in [
                (below, above, want),
                (above, below, want),
                (above.reversed(), below.reversed(), -want),
                (below.reversed(), above.reversed(), -want),
            ] {
                let got = turn(&a, &b, zone).unwrap();
                assert!((got - want).abs() < 1e-11, "{above:?}: {got}, not {want}");
            }
        }
    }

    /// The ellipse of semi-axes 50 and 0.2 leaves its sharp end upwards, and a line, an arc and another
    /// ellipse's arc leave it to the left and cross it 5 farther on. The circles cross after 0.002, but
    /// the lens that counts is the one up to the real crossing: at less than the resolution the bends
    /// decide, at more the angle does.
    #[test]
    fn an_ellipse_and_what_crosses_it_past_its_circle_have_a_lens_of_their_own() {
        /// A segment, its height at `x`, and how much it rises from the tip, a unit to the left.
        type Crossing = (Segment, Box<dyn Fn(f64) -> f64>, f64);
        let tip = Point2::new(50.0, 0.0);
        let side = |x: f64| 0.2 * (1.0 - x * x / 2500.0).sqrt();
        let meet = side(45.0);
        let sharp = Segment::ellipse(
            Point2::ORIGIN,
            Vec2::new(50.0, 0.0),
            0.004,
            [tip, Point2::new(0.0, 0.2)],
            Sense::Forward,
        );
        // each through the tip and (45, meet), from the left
        let slope = meet / 5.0;
        let line = Segment::line(Point2::new(0.0, 50.0 * slope), tip);
        let chord = fmath::hypot(5.0, meet);
        let off = (5000.0_f64 * 5000.0 - 0.25 * chord * chord).sqrt() / chord;
        let centre = Point2::new(47.5 - off * meet, 0.5 * meet - off * 5.0);
        let arc_at =
            move |x: f64| centre.y + (5000.0 * 5000.0 - (x - centre.x) * (x - centre.x)).sqrt();
        let arc = Segment::arc(centre, Point2::new(0.0, arc_at(0.0)), tip, Sense::Reversed);
        // about (0, -1), with `1 = x^2 / long + (y + 1)^2 / short` at both places
        let ratio = ((meet + 1.0) * (meet + 1.0) - 1.0) / (2500.0 - 2025.0);
        let short = 1.0 + 2500.0 * ratio;
        let long = short / ratio;
        let bent_at = move |x: f64| (short - ratio * x * x).sqrt() - 1.0;
        let bent = Segment::ellipse(
            Point2::new(0.0, -1.0),
            Vec2::new(long.sqrt(), 0.0),
            ratio.sqrt(),
            [Point2::new(0.0, bent_at(0.0)), tip],
            Sense::Reversed,
        );
        let crossings: [Crossing; 3] = [
            (line, Box::new(move |x| (50.0 - x) * slope), slope),
            (arc, Box::new(arc_at), (50.0 - centre.x) / -centre.y),
            (bent, Box::new(bent_at), 50.0 * ratio),
        ];
        for (other, height, slope) in crossings {
            let lens = (0..=5000)
                .map(|k| 45.0 + 0.001 * f64::from(k))
                .map(|x| side(x) - height(x))
                .fold(0.0, f64::max);
            let angle = 0.5 * PI + fmath::atan(slope);
            for (zone, want) in [
                (1e-3, angle),
                (0.95 * lens, angle),
                (1.05 * lens, -PI),
                (2.0 * lens, -PI),
            ] {
                let case = format!("{other:?}, a lens of {lens} at {zone}");
                for (a, b, want) in [
                    (other, sharp, want),
                    (sharp.reversed(), other.reversed(), -want),
                ] {
                    let got = turn(&a, &b, zone).unwrap();
                    assert!((got - want).abs() < 1e-9, "{case}: {got}, not {want}");
                }
            }
        }
    }

    /// An arc and its chord at a resolution of 0.1, all of it convex. The ends are 0.608 and 0.666 from
    /// the centre given, and the circle between the two, with the tangents at the ends, crosses the chord
    /// before its end. The angles are those of the chord and the square to each radius.
    fn uneven() -> [(Segment, Segment, f64); 2] {
        let (from, to) = (Point2::new(0.6331, 0.0286), Point2::new(0.1624, 0.6126));
        let arc = Segment::arc(Point2::new(0.0294, -0.0404), from, to, Sense::Forward);
        let chord = Segment::line(to, from);
        [
            (chord, arc, 2.577_009_370_191),
            (arc, chord, 2.450_107_995_011),
        ]
    }

    #[test]
    fn an_arc_with_its_centre_off_the_middle_keeps_its_corners() {
        for (a, b, want) in uneven() {
            for (a, b, want) in [(a, b, want), (b.reversed(), a.reversed(), -want)] {
                let got = turn(&a, &b, 0.1).unwrap();
                assert!((got - want).abs() < 1e-11, "{a:?}: {got}, not {want}");
            }
        }
    }

    /// A line from the end of an arc of radius 100 that is turned into it and crosses it a fifth of the
    /// way along, with a lens of 0.6 between them. At a resolution of 1 it isn't there and the bends
    /// decide, also where the ends are 0.9 from being equally far from the centre.
    #[test]
    fn an_arc_with_its_centre_off_the_middle_can_have_a_lens_that_is_not_there() {
        let into = fmath::acos(1.0 - 0.006);
        let (sin, cos) = fmath::sin_cos(10.0 * into);
        for off in [0.45, 0.0, -0.45] {
            let (start, tip) = (
                Point2::new((100.0 + off) * cos, -(100.0 + off) * sin),
                Point2::new(100.0 - off, 0.0),
            );
            let arc = Segment::arc(Point2::ORIGIN, start, tip, Sense::Forward);
            // straight back is down
            let (aside, down) = fmath::sin_cos(into);
            let line = Segment::line(tip, tip + Vec2::new(-aside, -down) * 200.0);
            assert_eq!(is_as_it_bends(&arc), off == 0.0);
            assert_eq!(turn(&arc, &line, 1.0), Some(-PI), "{off}");
            let back = turn(&line.reversed(), &arc.reversed(), 1.0);
            assert_eq!(back, Some(PI), "{off}");
        }
    }

    /// An arc about its true centre is one circle, turned and moved too, and is read as that: the same
    /// cap as above with the centre in the middle.
    #[test]
    fn an_arc_about_its_true_centre_is_as_it_bends() {
        for degrees in 0..360_u32 {
            let (sin, cos) = fmath::sin_cos(f64::from(degrees).to_radians());
            for (x, y) in [(0.0, 0.0), (131.7, -48.3), (-2.0e4, 7.0e5)] {
                let at = |p: f64, q: f64| Point2::new(x + p * cos - q * sin, y + p * sin + q * cos);
                let arc = Segment::arc(at(0.0, 0.0), at(3.0, 0.0), at(0.0, 3.0), Sense::Forward);
                assert!(is_as_it_bends(&arc), "{degrees} at {x}, {y}");
            }
        }
        let [(chord, arc, _), _] = uneven();
        assert!(is_as_it_bends(&chord) && !is_as_it_bends(&arc));
        // the given centre's nearest place that is as far from one end as from the other
        let (from, to) = (arc.start(), arc.end());
        let (middle, along) = (from + (to - from) * 0.5, (to - from) / chord.length_bound());
        let centre = Point2::new(0.0294, -0.0404);
        let centre = centre - along * (centre - middle).dot(along);
        let arc = Segment::arc(centre, from, to, Sense::Forward);
        assert!(is_as_it_bends(&arc));
        let want = PI - fmath::asin(0.5 * from.distance(to) / from.distance(centre));
        for (a, b) in [(chord, arc), (arc, chord)] {
            let got = turn(&a, &b, 0.1).unwrap();
            assert!((got - want).abs() < 1e-11, "{got}, not {want}");
        }
    }
}
