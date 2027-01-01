// Written for solidcorex. Apache-2.0.
//! Every crossing of two bounded plane curves, lines and conic arcs, with its
//! multiplicity: the image-space crossings a drawing needs (research 74 §5, HL2) and §31.
//!
//! [`crossings`] finds every place where two curves meet on their bounded ranges, or
//! returns [`CrossError::Undecided`]: it never misses one silently. The method is one
//! certified isolation, not a solver with a tolerance:
//!
//! - one curve is written implicitly (a line by its orientation, a conic arc by its
//!   barycentric equation `tau1^2 = 4 w^2 tau0 tau2` over its control triangle) and
//!   composed with the other's rational Bernstein form, so the crossings are the roots of
//!   one polynomial `F` on `[0, 1]` of degree at most 4, and the implicit curve's bounded
//!   range is the polynomials' signs (where on the line, which side of the triangle);
//! - the coefficients are intervals rounded outward (an exact sum or product of exact
//!   values stays exact, so a dyadic zero stays a zero), and every coefficient that is a
//!   single orientation or dot product carries its exact sign (the exact predicates of
//!   [`crate::cert`]): a joint the two curves share, or a point exactly on the other
//!   curve, is an exact zero, never a rounding accident;
//! - a range is dropped when `F` is certified one-signed or the range is certified off the
//!   implicit curve's bounded range; it holds exactly one simple crossing when its
//!   coefficients' signs vary once (Descartes' rule on the Bernstein form), plus the exact
//!   zeros at its ends with their exact multiplicity; otherwise it is halved;
//! - a range whose image is within the resolution is a cluster: the crossings in it are
//!   one meet, of multiplicity bounded by the least derivative of `F` certified one-signed
//!   (Rolle) and of the parity of `F`'s signs at its ends; where the cluster holds an end
//!   of the parameter curve, `F`'s sign there lost to rounding and that end proved within
//!   the resolution of the implicit curve, the curve's end lies on the other to rounding and
//!   the cluster is a meet at the end, of multiplicity at most that bound;
//! - a range on which no derivative is certified and every point is proved within the
//!   resolution of the implicit curve is a shared stretch, an [`Overlap`];
//! - where Descartes cannot see because `F` is lost to rounding inside a range (two conics
//!   closer than the resolution cross at a shallow angle, or touch, so `F` is lost over a
//!   stretch far longer than the resolution), Rolle decides instead (PF2411): with `F'`
//!   certified one-signed (or `F''` one-signed and `F'` of one sign at both ends) `F` is
//!   monotone, so the range holds one simple crossing when `F`'s end values have opposite
//!   certified signs and none when they agree; with one end lost to rounding, point signs
//!   halved from the signed end find either a value of the other sign (a simple crossing) or
//!   the stretch at the lost end that is the cluster; with `F''` one-signed and `F'` changing
//!   sign, the range is cut where `F'` stops being signed, so each side is monotone and the
//!   turn between is the cluster. Each costs halvings in the logarithm of the range over the
//!   resolution, where halving the whole lost stretch to leaves cost its length over the
//!   resolution; the meets are those the leaves gave.
//!
//! A rational Bézier curve ([`Curve2::Bezier`], degree at most
//! [`MAX_BEZIER_DEGREE`]) is always the parameter curve: against a line or a conic arc
//! that is not flat the same method runs, `F` then of degree at most
//! `2 MAX_BEZIER_DEGREE`. Two Béziers, or a Bézier and a flat conic arc, of which neither
//! has an implicit form, are isolated on both parameters at once (module `pair`, PF4894:
//! box separation and the Krawczyk operator; see there). Two flat conic arcs wait on step
//! 5's planar widening ([`Pending::FlatPair`]), as do two Béziers exactly on one line
//! ([`Pending::BezierPair`]) and a Bézier past [`MAX_BEZIER_DEGREE`] ([`Pending::Bezier`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `segment_2d_intersection`: the first hit of two segments, within a tolerance | every meet and overlap of two curves, certified |
//! | `prism::profile::crossing`: a line missing a circle (`disc < 0`), or two circles missing (`h2 < 0`), by any distance is a touch, filtered later by a tolerance | a miss is certified and dropped; a touch has multiplicity 2 |
//! | `prism::profile::crossing::line_line`: parallel when the cross product is within `1e-14` of the lengths' product | parallel only when exactly so; a near-parallel crossing is found |
//! | `on_arc`: inside an arc's sweep by `atan2`, with slack | inside the control triangle, by exact orientations |
//! | `segment_segment_intersect`: ends on the other within a tolerance, then one closest point | the same meets, exact at ends, plus the overlap's two ends as one [`Overlap`] |
//! | `hlr::crossings`: chords sampled on a grid, tolerance `1e-9` times the scale | the exact curves, no sampling |
//! | `curve_crossings`: `global_curve_intersect` with a tolerance | certified isolation, no tolerance but the resolution |

use core::fmt;

use scx_algo::bernstein::binomial;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{MarkSampled, Owed, Proofs, Site};
use scx_num::error::ErrorKind;
use scx_num::interval::{Ivl, cmax, cmin};
use scx_num::key_bits;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv, dot_sign, exact_product, exact_sum, orient};
use scx_profile::MAX_BEZIER_DEGREE;

mod pair;

/// A bounded plane curve, parametrised by `t` in `[0, 1]`.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Curve2 {
    /// The segment from `start` (`t = 0`) to `end` (`t = 1`).
    Line {
        /// Where it starts.
        start: Point2,
        /// Where it ends.
        end: Point2,
    },
    /// A conic arc as a rational quadratic Bézier: `start` (`t = 0`) and `end` (`t = 1`)
    /// of weight 1, `apex` (where the end tangents meet) of weight `weight > 0`: an
    /// ellipse arc below 1 (a circular arc of half-angle `h` has weight `cos h`), a
    /// parabola at 1, a hyperbola above.
    Conic {
        /// Where it starts.
        start: Point2,
        /// The control point between: the end tangents' meeting point.
        apex: Point2,
        /// Where it ends.
        end: Point2,
        /// The apex's weight.
        weight: f64,
    },
    /// A rational Bézier curve of degree 1 to [`MAX_BEZIER_DEGREE`], by its control
    /// points and their weights (a higher degree is [`Pending::Bezier`]).
    Bezier {
        /// The control points.
        points: Vec<Point2>,
        /// Their weights.
        weights: Vec<f64>,
    },
}

/// Where two curves meet: one crossing, or a cluster of crossings closer than the
/// resolution.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Meet {
    /// The parameters of the first curve that hold the meet, low to high; equal when it is
    /// exactly known (a shared end, an exact zero).
    pub a: [f64; 2],
    /// The parameters of the second curve that hold it, low to high.
    pub b: [f64; 2],
    /// A point of the first curve in the meet.
    pub at: Point2,
    /// How many crossings the meet holds, counted with multiplicity: 1 for a simple
    /// crossing, 2 for a tangency, 4 for an osculating circle at an ellipse's vertex.
    pub multiplicity: u32,
    /// Whether [`Meet::multiplicity`] is the exact count. It is not for a cluster
    /// narrower than the resolution whose count only a bound and a parity settle: there it
    /// is the largest count they allow (the curves come within the resolution; an exact
    /// tangency holds it exactly, a near miss closer than the resolution none).
    pub exact: bool,
}

impl Meet {
    /// Whether the first curve passes from one side of the second to the other here:
    /// an odd multiplicity.
    pub const fn crosses(&self) -> bool {
        self.multiplicity % 2 == 1
    }
}

/// A stretch the two curves share: every point of it is within the resolution of both.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Overlap {
    /// The first curve's parameters at the stretch's two ends, low to high.
    pub a: [f64; 2],
    /// The second curve's parameters at the same two ends: high to low when the curves run
    /// opposite ways.
    pub b: [f64; 2],
}

/// Every meet and shared stretch of two curves, in the order of the first curve's
/// parameter.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Crossings {
    /// The meets.
    pub meets: Vec<Meet>,
    /// The shared stretches.
    pub overlaps: Vec<Overlap>,
    /// What the answer owes: `None` when it is certified. Under [`Proofs::Sample`] two curves
    /// of which neither has an implicit form are met by the pin's sampled route
    /// ([`crossings_under`]), and the answer owes [`Owed::CrossPairSeeded`].
    pub owed: Option<Owed>,
}

/// One of the two curves of a call.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Which {
    /// The first.
    A,
    /// The second.
    B,
}

/// Crossings of what wait on step 5's planar widening.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Pending {
    /// A rational Bézier curve ([`Curve2::Bezier`]) of a degree past
    /// [`MAX_BEZIER_DEGREE`], this one.
    Bezier {
        /// Its degree.
        degree: usize,
    },
    /// Two conic arcs whose control points are each exactly collinear: neither has the
    /// implicit form the method needs.
    FlatPair,
    /// Two Bézier curves, or a Bézier curve and a conic arc whose control points are
    /// exactly collinear, whose control points all lie exactly on one line: their shared
    /// stretch is not read from their restrictions (two parametrisations of one segment
    /// differ).
    BezierPair,
}

/// Why the crossings of two curves cannot be given.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CrossError {
    /// A coordinate or a weight is infinite or NaN.
    NotFinite {
        /// The curve.
        curve: Which,
    },
    /// A coordinate or a weight is outside `[1e-100, 1e9]` in magnitude (and not a
    /// coordinate 0), where the exact predicates would lose exactness.
    OutOfRange {
        /// The curve.
        curve: Which,
    },
    /// A line whose ends are one point, a weight not above 0, or a Bézier curve whose
    /// points and weights differ in number or that has one point only.
    Degenerate {
        /// The curve.
        curve: Which,
    },
    /// The pair waits on step 5's planar widening.
    Pending(Pending),
    /// The certified arithmetic cannot settle what the curves do on this range of one
    /// curve's parameter: crossings closer than the resolution that neither a bound nor a
    /// parity settles, or a resolution too fine for the depth of halving.
    Undecided {
        /// The curve whose parameter the range is of.
        curve: Which,
        /// The range.
        range: [f64; 2],
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the call.
    Stopped(Stopped),
}

impl CrossError {
    /// The kind (research 62 §10): the caller's input is `Refused`; what waits on step 5,
    /// or what the arithmetic cannot settle, is `Unsupported`.
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::OutOfRange { .. } | Self::Degenerate { .. } => {
                ErrorKind::Refused
            }
            Self::Pending(_) | Self::Undecided { .. } => ErrorKind::Unsupported,
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "not_finite",
            Self::OutOfRange { .. } => "out_of_range",
            Self::Degenerate { .. } => "degenerate",
            Self::Pending(_) => "pending",
            Self::Undecided { .. } => "undecided",
            Self::Exhausted(e) => e.name(),
            Self::Stopped(e) => e.name(),
        }
    }
}

impl fmt::Display for Which {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::A => "the first curve",
            Self::B => "the second curve",
        })
    }
}

impl fmt::Display for CrossError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { curve } => write!(f, "{curve} has a coordinate or weight not finite"),
            Self::OutOfRange { curve } => {
                write!(
                    f,
                    "{curve} has a coordinate or weight outside [1e-100, 1e9]"
                )
            }
            Self::Degenerate { curve } => write!(f, "{curve} is degenerate"),
            Self::Pending(Pending::Bezier { degree }) => write!(
                f,
                "crossings of a degree {degree} Bezier curve wait on the planar widening"
            ),
            Self::Pending(Pending::FlatPair) => {
                f.write_str("crossings of two flat conic arcs wait on the planar widening")
            }
            Self::Pending(Pending::BezierPair) => f.write_str(
                "crossings of two Bezier curves on one line wait on the planar widening",
            ),
            Self::Undecided { curve, range } => write!(
                f,
                "the crossings on {curve} over [{}, {}] cannot be settled",
                range[0], range[1]
            ),
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for CrossError {}

// A Cx-less fork's refusal (`DecisionSite::CrossPairSeeded`): the sampled arm's refusals are
// the budget's, the stop's and an undecided pair, which a caller reads as it reads Prove's; the
// answer's mark is on `Crossings::owed`, so nothing is wrapped (as `scx_curve::CurveError`).
impl MarkSampled for CrossError {
    fn sampled(_: Site, inner: Self) -> Self {
        inner
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        Err(self)
    }
}

impl From<Exhausted> for CrossError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for CrossError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

/// Every meet and shared stretch of `a` and `b` on their bounded ranges, or
/// [`CrossError::Undecided`]: none is missed.
///
/// Two curves meeting more than the resolution `res` apart are separate meets; crossings
/// closer than it may be one [`Meet`] of their total multiplicity (two crossings an
/// isolation separates are reported apart even when closer). A stretch is an [`Overlap`]
/// when the curves are equal there to within rounding; two curves merely closer than the
/// resolution without meeting meet nowhere. A meet within the resolution of the second
/// curve's end, which the arithmetic cannot place inside or outside it, is reported, its
/// parameter clamped to the range; so is an end of either curve that lies on the other to
/// rounding, which the arithmetic cannot place before or after the end.
///
/// The call is symmetric: swapping `a` and `b` swaps every bracket and gives the same
/// meets. It charges `budget` one unit for each range it examines, and polls `stop` as
/// often.
///
/// # Errors
///
/// [`CrossError`]: the input refused, a Bézier past [`MAX_BEZIER_DEGREE`], two Béziers
/// on one line or a flat pair pending, a cluster undecided, the budget exhausted or the call stopped.
pub fn crossings(
    a: &Curve2,
    b: &Curve2,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossings, CrossError> {
    crossings_under(Proofs::Prove, a, b, res, budget, stop)
}

/// [`crossings`] under `proofs`. Under [`Proofs::Sample`], two curves of which neither has an
/// implicit form (two Béziers, or a Bézier and a flat conic arc) meet where the pin's
/// `global_curve_intersect` finds them (the sampled arm of `DecisionSite::CrossPairSeeded`,
/// row PF4960: `scx_curve::Curve::meetings_under` under [`Proofs::Sample`], the reach the
/// resolution), and the answer owes [`Owed::CrossPairSeeded`] ([`Crossings::owed`]): a meet
/// the pin's seeds miss is missed. Every other pair, and every pair under [`Proofs::Prove`]
/// and [`Proofs::Defer`], is certified as [`crossings`] certifies it.
///
/// # Errors
///
/// As [`crossings`]; under [`Proofs::Sample`] two Béziers on one line are met, not pending.
pub fn crossings_under(
    proofs: Proofs,
    a: &Curve2,
    b: &Curve2,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossings, CrossError> {
    let ra = Rat::new(a, Which::A)?;
    let rb = Rat::new(b, Which::B)?;
    // Which curve is implicit: a line before a conic, a conic that is not flat before one
    // that is, which is before a Bézier (never implicit); between equals the longer (by its
    // control points' box), so a curve lying on the other inside its range is one range,
    // not a halving to the resolution at the other's end; and then the smaller by its
    // numbers. So (a, b) and (b, a) are the same computation.
    let rank = |r: &Rat| match r.shape {
        Shape::Line => 0,
        Shape::Conic if !r.flat() => 1,
        Shape::Conic => 2,
        Shape::Bezier(_) => 3,
    };
    let (ka, kb) = (rank(&ra), rank(&rb));
    if ka == 2 && kb == 2 {
        return Err(CrossError::Pending(Pending::FlatPair));
    }
    if ka >= 2 && kb >= 2 {
        // neither has an implicit form: both parameters at once (PF4894)
        return pair::pair(proofs, &ra, &rb, res, budget, stop);
    }
    let a_implicit = ka < kb
        || (ka == kb
            && match rb.reach().total_cmp(&ra.reach()) {
                core::cmp::Ordering::Less => true,
                core::cmp::Ordering::Greater => false,
                core::cmp::Ordering::Equal => ra.key() < rb.key(),
            });
    if let Some(found) = collinear(&ra, &rb) {
        budget.charge(1)?;
        stop.check()?;
        return Ok(found);
    }
    // Two conics that cannot meet, as walking either against the other shows at once (one
    // range: it misses the other's whole conic, or lies wholly outside its arc's angle),
    // meet nowhere, whichever is implicit: so a miss near one arc's end costs one range in
    // either order, not a halving to the resolution there.
    if both_conics(&ra, &rb) {
        let other = Job::new(&ra, &rb, !a_implicit, res).root::<CONIC_CAP>();
        if other.outside() || one_sign(&other.f).is_some() {
            budget.charge(1)?;
            stop.check()?;
            return Ok(Crossings::default());
        }
    }
    let job = Job::new(&ra, &rb, a_implicit, res);
    // The polynomials are held in place at the size the pair needs: a Bézier's degree
    // only where there is one, so lines and conics keep their small lists.
    let (meets, overlaps) = if [&ra, &rb]
        .iter()
        .any(|r| matches!(r.shape, Shape::Bezier(_)))
    {
        job.run::<CAP>(budget, stop)?
    } else {
        job.run::<CONIC_CAP>(budget, stop)?
    };
    let mut out = Crossings {
        meets,
        overlaps,
        owed: None,
    };
    if a_implicit {
        for m in &mut out.meets {
            core::mem::swap(&mut m.a, &mut m.b);
            m.at = ra.point_at(m.a);
        }
        for o in &mut out.overlaps {
            core::mem::swap(&mut o.a, &mut o.b);
            if o.a[0] > o.a[1] {
                o.a.swap(0, 1);
                o.b.swap(0, 1);
            }
        }
        out.meets
            .sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
        out.overlaps
            .sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
    }
    Ok(out)
}

/// Both curves conics of one rank (neither flat).
fn both_conics(a: &Rat, b: &Rat) -> bool {
    [a, b].iter().all(|r| r.shape == Shape::Conic && !r.flat())
}

/// Two lines exactly on one carrier (both ends of each exactly on the other's line): the
/// stretch they share from their ends alone, by exact comparisons.
///
/// Along a carrier not perpendicular to an axis, the coordinate on that axis orders its
/// points strictly, and comparing two coordinates is exact; the axis is the one of the
/// four ends' larger extent, so it is the same for `(a, b)` and `(b, a)`. Each end of the
/// stretch is an end of one of the lines: there that line's parameter is exactly 0 or 1,
/// and the other's is the coordinate's share of its own span, rounded once. Lines that
/// share only an end share a stretch of no length there; lines apart share nothing.
fn collinear(a: &Rat, b: &Rat) -> Option<Crossings> {
    let ([a0, a1], [b0, b1]) = (a.points.as_slice(), b.points.as_slice()) else {
        return None;
    };
    let lines = a.shape == Shape::Line && b.shape == Shape::Line && a0 != a1 && b0 != b1;
    if !lines || orient(*a0, *a1, *b0) != 0 || orient(*a0, *a1, *b1) != 0 {
        return None;
    }
    let ends = [*a0, *a1, *b0, *b1];
    let extent = |c: fn(&Point2) -> f64| {
        let (lo, hi) = ends
            .iter()
            .map(c)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x), h.max(x))
            });
        hi - lo
    };
    let along: fn(&Point2) -> f64 = if extent(|p| p.x) >= extent(|p| p.y) {
        |p| p.x
    } else {
        |p| p.y
    };
    let (pa, pb) = ([along(a0), along(a1)], [along(b0), along(b1)]);
    let lo = pa[0].min(pa[1]).max(pb[0].min(pb[1]));
    let hi = pa[0].max(pa[1]).min(pb[0].max(pb[1]));
    if lo > hi {
        return Some(Crossings::default());
    }
    // The parameter at a coordinate that is one of the four ends'.
    let at = |p: [f64; 2], x: f64| {
        if x == p[0] {
            0.0
        } else if x == p[1] {
            1.0
        } else {
            ((x - p[0]) / (p[1] - p[0])).clamp(0.0, 1.0)
        }
    };
    let (first, last) = if pa[0] <= pa[1] { (lo, hi) } else { (hi, lo) };
    Some(Crossings {
        meets: Vec::new(),
        overlaps: vec![Overlap {
            a: [at(pa, first), at(pa, last)],
            b: [at(pb, first), at(pb, last)],
        }],
        owed: None,
    })
}

/// The parameter at the share `s` of a piece's range: exactly when it is exact, else
/// rounded down (`up` false) or up, kept in the range.
fn on_piece<const N: usize>(p: &Piece<N>, s: f64, up: bool) -> f64 {
    if s == 0.0 {
        return p.lo;
    }
    if s == 1.0 {
        return p.hi;
    }
    let exact = exact_sum(Ivl::from(p.hi), Ivl::from(-p.lo))
        .and_then(|span| exact_product(span, Ivl::from(s)))
        .and_then(|d| exact_sum(Ivl::from(p.lo), d))
        .filter(|x| x.lo == x.hi);
    match exact {
        Some(x) => x.lo,
        None if up => (p.lo + (p.hi - p.lo) * s).next_up().min(p.hi),
        None => (p.lo + (p.hi - p.lo) * s).next_down().max(p.lo),
    }
}

/// `2^e`, exactly, for `e` in `[-1022, 1023]`.
fn pow2(e: i32) -> f64 {
    let biased = (1023 + e).clamp(1, 2046);
    f64::from_bits((biased as u64) << 52)
}

/// The deepest halving of a parameter range.
const MAX_DEPTH: u32 = 100;

/// Extra halvings past the resolution to place a crossing inside or outside the second
/// curve's range.
const EXTRA: u32 = 12;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shape {
    Line,
    Conic,
    Bezier(usize),
}

/// A curve as a rational Bézier: control points and weights.
#[derive(Debug, Clone)]
struct Rat {
    shape: Shape,
    points: Vec<Point2>,
    weights: Vec<f64>,
}

impl Rat {
    fn new(c: &Curve2, which: Which) -> Result<Self, CrossError> {
        let (shape, points, weights) = match c {
            Curve2::Line { start, end } => (Shape::Line, vec![*start, *end], vec![1.0, 1.0]),
            Curve2::Conic {
                start,
                apex,
                end,
                weight,
            } => (
                Shape::Conic,
                vec![*start, *apex, *end],
                vec![1.0, *weight, 1.0],
            ),
            Curve2::Bezier { points, weights } => (
                Shape::Bezier(points.len().saturating_sub(1)),
                points.clone(),
                weights.clone(),
            ),
        };
        let coords = points.iter().flat_map(|p| [p.x, p.y]);
        if coords
            .clone()
            .chain(weights.iter().copied())
            .any(|x| !x.is_finite())
        {
            return Err(CrossError::NotFinite { curve: which });
        }
        let in_range = |x: f64| (1e-100..=1e9).contains(&x.abs());
        if coords.clone().any(|x| x != 0.0 && !in_range(x)) {
            return Err(CrossError::OutOfRange { curve: which });
        }
        if weights.iter().any(|w| *w <= 0.0) || points.len() != weights.len() || points.is_empty() {
            return Err(CrossError::Degenerate { curve: which });
        }
        if weights.iter().any(|w| !in_range(*w)) {
            return Err(CrossError::OutOfRange { curve: which });
        }
        if shape == Shape::Line && points.first() == points.last() {
            return Err(CrossError::Degenerate { curve: which });
        }
        match shape {
            Shape::Bezier(0) => return Err(CrossError::Degenerate { curve: which }),
            Shape::Bezier(degree) if degree > MAX_BEZIER_DEGREE => {
                return Err(CrossError::Pending(Pending::Bezier { degree }));
            }
            _ => {}
        }
        Ok(Self {
            shape,
            points,
            weights,
        })
    }

    /// A conic whose control points are exactly collinear.
    fn flat(&self) -> bool {
        match self.points.as_slice() {
            [p0, p1, p2] => orient(*p0, *p1, *p2) == 0,
            _ => true,
        }
    }

    /// The squared diagonal of the control points' box: the longer of two curves of one
    /// rank is the implicit one.
    fn reach(&self) -> f64 {
        let (lo, hi) = self.points.iter().fold(
            (
                Point2::new(f64::INFINITY, f64::INFINITY),
                Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
            ),
            |(lo, hi), p| {
                (
                    Point2::new(lo.x.min(p.x), lo.y.min(p.y)),
                    Point2::new(hi.x.max(p.x), hi.y.max(p.y)),
                )
            },
        );
        let (dx, dy) = (hi.x - lo.x, hi.y - lo.y);
        dx * dx + dy * dy
    }

    /// A total order on the numbers, to choose between two curves of one rank.
    fn key(&self) -> Vec<u64> {
        let p = self.points.iter().flat_map(|p| [p.x, p.y]);
        p.chain(self.weights.iter().copied())
            .map(key_bits)
            .collect()
    }

    fn scaled(&self, k: f64) -> Self {
        Self {
            shape: self.shape,
            points: self
                .points
                .iter()
                .map(|p| Point2::new(p.x * k, p.y * k))
                .collect(),
            weights: self.weights.clone(),
        }
    }

    /// The point at the middle of a parameter bracket: exactly a control point at an end.
    fn point_at(&self, t: [f64; 2]) -> Point2 {
        let m = 0.5 * (t[0] + t[1]);
        match (m, self.points.first(), self.points.last()) {
            (0.0, Some(p), _) | (1.0, _, Some(p)) => *p,
            _ => {
                // De Casteljau on the homogeneous points.
                let mut h: Vec<[f64; 3]> = self
                    .points
                    .iter()
                    .zip(&self.weights)
                    .map(|(p, w)| [p.x * w, p.y * w, *w])
                    .collect();
                while h.len() > 1 {
                    h = h
                        .iter()
                        .zip(h.iter().skip(1))
                        .map(|(u, v)| {
                            [
                                (1.0 - m) * u[0] + m * v[0],
                                (1.0 - m) * u[1] + m * v[1],
                                (1.0 - m) * u[2] + m * v[2],
                            ]
                        })
                        .collect();
                }
                h.first().map_or(Point2::new(f64::NAN, f64::NAN), |q| {
                    Point2::new(q[0] / q[2], q[1] / q[2])
                })
            }
        }
    }
}

/// The implicit curve: its equation and the signs that bound its range.
#[derive(Debug, Clone, Copy)]
enum Imp {
    /// A line from `b0` to `b1`.
    Line { b0: Point2, b1: Point2 },
    /// A conic arc over the triangle `q`, of middle weight `w`, the triangle's orientation
    /// `sigma`.
    Conic { q: [Point2; 3], w: f64, sigma: i8 },
}

impl Imp {
    fn new(r: &Rat) -> Self {
        match (r.points.as_slice(), r.weights.as_slice()) {
            ([q0, q1, q2], [_, w, _]) => Self::Conic {
                q: [*q0, *q1, *q2],
                w: *w,
                sigma: orient(*q0, *q1, *q2),
            },
            (pts, _) => Self::Line {
                b0: pts.first().copied().unwrap_or_default(),
                b1: pts.last().copied().unwrap_or_default(),
            },
        }
    }
}

/// An interval coefficient, with the exact sign when one is known: a coefficient that is
/// one exact predicate's value, or a sum or product of coefficients whose exact signs
/// settle its own.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Coef {
    iv: Ivl,
    sign: Option<i8>,
}

/// Exactly 0: what a list of coefficients starts from.
impl Default for Coef {
    fn default() -> Self {
        Self::ZERO
    }
}

impl Coef {
    const ZERO: Self = Self {
        iv: Ivl::new(0.0, 0.0),
        sign: Some(0),
    };

    /// The interval, clamped to the exact sign when one is given; the sign the interval
    /// shows otherwise.
    fn new(iv: Ivl, exact: Option<i8>) -> Self {
        let shown = if !iv.is_finite() {
            None
        } else if iv.lo > 0.0 {
            Some(1)
        } else if iv.hi < 0.0 {
            Some(-1)
        } else if iv.lo == 0.0 && iv.hi == 0.0 {
            Some(0)
        } else {
            None
        };
        let sign = exact.or(shown);
        let iv = match sign {
            Some(0) => Ivl::new(0.0, 0.0),
            Some(s) if s > 0 => Ivl::new(cmax(iv.lo, 0.0), cmax(iv.hi, 0.0)),
            Some(_) => Ivl::new(cmin(iv.lo, 0.0), cmin(iv.hi, 0.0)),
            None => iv,
        };
        Self { iv, sign }
    }

    fn positive(x: f64) -> Self {
        Self::new(Ivl::from(x), Some(1))
    }

    fn add(self, o: Self) -> Self {
        let hint = match (self.sign, o.sign) {
            (Some(0), s) | (s, Some(0)) => s,
            (Some(x), Some(y)) if x == y => Some(x),
            _ => None,
        };
        Self::new(
            exact_sum(self.iv, o.iv).unwrap_or_else(|| self.iv.add_ulp(o.iv)),
            hint,
        )
    }

    fn neg(self) -> Self {
        Self {
            iv: Ivl::new(-self.iv.hi, -self.iv.lo),
            sign: self.sign.map(|s| -s),
        }
    }

    fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }

    fn mul(self, o: Self) -> Self {
        let hint = self.sign.zip(o.sign).map(|(x, y)| x * y);
        Self::new(
            exact_product(self.iv, o.iv).unwrap_or_else(|| self.iv.mul_ulp(o.iv)),
            hint,
        )
    }

    /// Times a positive interval.
    fn scale(self, k: Ivl) -> Self {
        Self::new(
            exact_product(self.iv, k).unwrap_or_else(|| self.iv.mul_ulp(k)),
            self.sign,
        )
    }

    /// Half, exactly unless it falls below the normal range.
    fn half(self) -> Self {
        let (lo, hi) = (self.iv.lo * 0.5, self.iv.hi * 0.5);
        let iv = if lo * 2.0 == self.iv.lo && hi * 2.0 == self.iv.hi {
            Ivl::new(lo, hi)
        } else {
            Ivl::outward_ulp(lo, hi)
        };
        Self::new(iv, self.sign)
    }

    /// Exactly 0.
    fn is_zero(self) -> bool {
        self.sign == Some(0)
    }
}

/// `a - b`, both coordinates, when the subtraction is exact.
fn exact_diff(a: Point2, b: Point2) -> Option<[Ivl; 2]> {
    Some([
        exact_sum(Ivl::from(a.x), Ivl::from(-b.x))?,
        exact_sum(Ivl::from(a.y), Ivl::from(-b.y))?,
    ])
}

/// `(a - a0) x (b - b0)` as a point when every step is exact; `None` sends the caller to
/// the outward-rounded value.
fn exact_cross(a: Point2, a0: Point2, b: Point2, b0: Point2) -> Option<Ivl> {
    let ([dx, dy], [ex, ey]) = (exact_diff(a, a0)?, exact_diff(b, b0)?);
    let (l, r) = (exact_product(dx, ey)?, exact_product(dy, ex)?);
    exact_sum(l, Ivl::new(-r.hi, -r.lo))
}

/// `(a - a0) . (b - b0)` as a point when every step is exact.
fn exact_dot(a: Point2, a0: Point2, b: Point2, b0: Point2) -> Option<Ivl> {
    let ([dx, dy], [ex, ey]) = (exact_diff(a, a0)?, exact_diff(b, b0)?);
    exact_sum(exact_product(dx, ex)?, exact_product(dy, ey)?)
}

/// `r` is exactly `x / (x + y)`: the sum is exact and `r` times it gives `x` back exactly.
fn exact_quotient(x: f64, y: f64, r: f64) -> bool {
    exact_sum(Ivl::from(x), Ivl::from(y))
        .and_then(|s| exact_product(Ivl::from(r), s))
        .is_some_and(|p| p.lo == x)
}

/// The bracket of `u / (u + v)` over two intervals, both taken at or above 0 (increasing in
/// `u`, decreasing in `v`), clamped to `[0, 1]`.
fn share(u: Ivl, v: Ivl) -> [f64; 2] {
    // u / (u + v), increasing in u and decreasing in v, both taken at or above 0.
    let (ulo, uhi) = (cmax(u.lo, 0.0), cmax(u.hi, 0.0));
    let (vlo, vhi) = (cmax(v.lo, 0.0), cmax(v.hi, 0.0));
    let ratio = |x: f64, y: f64, up: bool| {
        let s = x + y;
        if x > 0.0 && y == 0.0 {
            1.0
        } else if x == 0.0 && y > 0.0 {
            0.0
        } else if s > 0.0 && s.is_finite() {
            let r = x / s;
            if exact_quotient(x, y, r) {
                r
            } else if up {
                r.next_up()
            } else {
                r.next_down()
            }
        } else if up {
            1.0
        } else {
            0.0
        }
    };
    let lo = if ulo == 0.0 {
        0.0
    } else {
        ratio(ulo, vhi, false)
    };
    let hi = if vlo == 0.0 {
        1.0
    } else {
        ratio(uhi, vlo, true)
    };
    [lo.clamp(0.0, 1.0), hi.clamp(0.0, 1.0)]
}

/// A coefficient from an exact predicate's sign and its value's interval, times a positive
/// weight.
fn exact_coef(value: Iv, sign: i8, weight: f64) -> Coef {
    Coef::new(value.0, Some(sign)).scale(Ivl::from(weight))
}

/// The most coefficients a polynomial here has: `F` of a conic against a Bézier of degree
/// [`MAX_BEZIER_DEGREE`] is of twice that degree. A higher degree is refused before any
/// polynomial is made ([`Pending::Bezier`]).
const CAP: usize = 2 * MAX_BEZIER_DEGREE + 1;

/// The most coefficients a polynomial has when neither curve is a Bézier: `F` of a conic
/// against a conic is of degree 4.
const CONIC_CAP: usize = 5;

/// A list of at most `N` values held in place: the halving makes two pieces per step and
/// each holds several polynomials, so they are kept off the heap.
#[derive(Debug, Clone, Copy)]
struct Fixed<T: Copy + Default, const N: usize> {
    v: [T; N],
    n: usize,
}

impl<T: Copy + Default, const N: usize> Default for Fixed<T, N> {
    fn default() -> Self {
        Self {
            v: [T::default(); N],
            n: 0,
        }
    }
}

impl<T: Copy + Default, const N: usize> Fixed<T, N> {
    /// `n` default values (at most `N`).
    fn filled(n: usize) -> Self {
        Self {
            v: [T::default(); N],
            n: n.min(N),
        }
    }

    /// Adds `x` at the end. The inputs bound every list (see [`CAP`]): one past `N` is a
    /// defect of this module, caught in debug builds.
    fn push(&mut self, x: T) {
        debug_assert!(self.n < N, "a list past its capacity {N}");
        if let Some(slot) = self.v.get_mut(self.n) {
            *slot = x;
            self.n += 1;
        }
    }

    fn as_slice(&self) -> &[T] {
        self
    }

    /// Drops the last value.
    fn pop_last(&mut self) {
        self.n = self.n.saturating_sub(1);
    }
}

impl<T: Copy + Default, const N: usize> core::ops::Deref for Fixed<T, N> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        self.v.get(..self.n).unwrap_or(&[])
    }
}

impl<T: Copy + Default, const N: usize> core::ops::DerefMut for Fixed<T, N> {
    fn deref_mut(&mut self) -> &mut [T] {
        self.v.get_mut(..self.n).unwrap_or(&mut [])
    }
}

impl<'a, T: Copy + Default, const N: usize> IntoIterator for &'a Fixed<T, N> {
    type Item = &'a T;
    type IntoIter = core::slice::Iter<'a, T>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<T: Copy + Default, const N: usize> FromIterator<T> for Fixed<T, N> {
    fn from_iter<I: IntoIterator<Item = T>>(it: I) -> Self {
        let mut out = Self::default();
        for x in it {
            out.push(x);
        }
        out
    }
}

/// A polynomial's Bernstein coefficients on a range.
type Poly<const N: usize> = Fixed<Coef, N>;

/// The membership polynomials of a piece: two for a line's range, three for a conic arc's.
type Mems<const N: usize> = Fixed<Poly<N>, 3>;

/// The two halves of a Bernstein polynomial (de Casteljau at 1/2), in place.
fn halves<const N: usize>(c: &[Coef]) -> (Poly<N>, Poly<N>) {
    let mut row: Poly<N> = c.iter().copied().collect();
    let mut left = Poly::<N>::default();
    let mut right = Poly::<N>::default();
    while let (Some(f), Some(l)) = (row.first().copied(), row.last().copied()) {
        left.push(f);
        right.push(l);
        // row[i] = (row[i] + row[i + 1]) / 2, left to right: each step reads the next value
        // before it is replaced.
        for i in 1..row.len() {
            if let Some(&y) = row.get(i)
                && let Some(x) = row.get_mut(i - 1)
            {
                *x = x.add(y).half();
            }
        }
        row.pop_last();
    }
    right.reverse();
    (left, right)
}

/// The coefficients on `[a, b]` of a Bernstein polynomial on `[0, 1]`: the `j`-th is its
/// blossom at `a` taken `n - j` times and `b` taken `j` times, by de Casteljau's steps in
/// outward-rounded arithmetic (exact while they stay exact).
fn restrict<const N: usize>(c: &[Coef], a: f64, b: f64) -> Poly<N> {
    let at = |t: f64| {
        (
            Coef::new(Ivl::from(t), None),
            Coef::new(
                exact_sum(Ivl::from(1.0), Ivl::from(-t))
                    .unwrap_or_else(|| Ivl::outward_ulp(1.0 - t, 1.0 - t)),
                None,
            ),
        )
    };
    let (ta, tb) = (at(a), at(b));
    let n = c.len();
    let mut out = Poly::<N>::default();
    for j in 0..n {
        let mut row: Poly<N> = c.iter().copied().collect();
        let mut step = 0;
        while row.len() > 1 {
            let (t, u) = if step < j { tb } else { ta };
            for i in 1..row.len() {
                if let Some(&y) = row.get(i)
                    && let Some(x) = row.get_mut(i - 1)
                {
                    *x = x.mul(u).add(y.mul(t));
                }
            }
            row.pop_last();
            step += 1;
        }
        if let Some(&x) = row.first() {
            out.push(x);
        }
    }
    out
}

/// A bound on the rounding of `deg` de Casteljau steps (or a blossom of that degree) in plain
/// floating point on values at most `m` in magnitude, at parameters in `[0, 1]`: every result
/// is a convex combination, each step two products and a sum with `1 - t` itself rounded,
/// so within a few ulps of `m` per step; taken as four, plus a floor for subnormal results.
fn steps_error(deg: usize, m: f64) -> f64 {
    let deg = u32::try_from(deg).unwrap_or(u32::MAX);
    4.0 * f64::from(deg) * f64::EPSILON * m + 4.0 * f64::MIN_POSITIVE
}

/// The blossom of the Bernstein coefficients `c` at `a` taken `n - j` times and `b` taken
/// `j` times, for each `j`: the coefficients on `[a, b]`, in plain floating point.
fn blossoms<const N: usize>(c: &Fixed<f64, N>, a: f64, b: f64) -> Fixed<f64, N> {
    let mut out = Fixed::<f64, N>::default();
    for j in 0..c.len() {
        let mut row = *c;
        let mut step = 0;
        while row.len() > 1 {
            let t = if step < j { b } else { a };
            for i in 1..row.len() {
                if let Some(&y) = row.get(i)
                    && let Some(x) = row.get_mut(i - 1)
                {
                    *x = (1.0 - t) * *x + t * y;
                }
            }
            row.pop_last();
            step += 1;
        }
        if let Some(&x) = row.first() {
            out.push(x);
        }
    }
    out
}

/// The sign of the polynomial at `t`, when its coefficients' bounds certify it nonzero: the
/// value at `t` of the lower bounds and of the upper (each a convex combination, so a bound
/// on the polynomial's value), in plain floating point within [`steps_error`].
fn sign_at<const N: usize>(c: &[Coef], t: f64) -> Option<i8> {
    let m = c
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.iv.lo.abs()).max(x.iv.hi.abs()));
    if !m.is_finite() {
        return None;
    }
    let e = steps_error(c.len().saturating_sub(1), m);
    if value_at::<N>(c.iter().map(|x| x.iv.lo), t) > e {
        return Some(1);
    }
    if value_at::<N>(c.iter().map(|x| x.iv.hi), t) < -e {
        return Some(-1);
    }
    None
}

/// The value at `t` of the Bernstein coefficients `c` (at most [`CAP`]) by de Casteljau's
/// steps in plain floating point, within [`steps_error`].
fn value_at<const N: usize>(c: impl Iterator<Item = f64>, t: f64) -> f64 {
    let mut row = [0.0_f64; N];
    let mut n = 0;
    for (slot, x) in row.iter_mut().zip(c) {
        *slot = x;
        n += 1;
    }
    let u = 1.0 - t;
    while n > 1 {
        for i in 1..n {
            if let Some(&y) = row.get(i)
                && let Some(x) = row.get_mut(i - 1)
            {
                *x = u * *x + t * y;
            }
        }
        n -= 1;
    }
    row.first().copied().unwrap_or(0.0)
}

/// [`restrict`] for a polynomial whose exact signs nothing reads (the parameter curve's
/// homogeneous coordinates, which bound its box): the blossoms of the bounds in plain
/// floating point, widened by [`steps_error`].
fn restrict_bounds<const N: usize>(c: &[Coef], a: f64, b: f64) -> Poly<N> {
    let m = c
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.iv.lo.abs()).max(x.iv.hi.abs()));
    let e = steps_error(c.len().saturating_sub(1), m);
    let lo = blossoms::<N>(&c.iter().map(|x| x.iv.lo).collect(), a, b);
    let hi = blossoms::<N>(&c.iter().map(|x| x.iv.hi).collect(), a, b);
    lo.iter()
        .zip(hi.iter())
        .map(|(l, h)| {
            if m.is_finite() {
                Coef::new(Ivl::new((l - e).next_down(), (h + e).next_up()), None)
            } else {
                Coef::new(Ivl::whole(), None)
            }
        })
        .collect()
}

/// The forward differences: the next derivative's coefficients, up to a positive factor.
fn diffs<const N: usize>(c: &[Coef]) -> Poly<N> {
    c.iter()
        .zip(c.iter().skip(1))
        .map(|(x, y)| y.sub(*x))
        .collect()
}

/// The product of two Bernstein polynomials.
fn product<const N: usize>(f: &[Coef], g: &[Coef]) -> Poly<N> {
    let (n, m) = (f.len().saturating_sub(1), g.len().saturating_sub(1));
    let mut out = Poly::<N>::filled(n + m + 1);
    for (i, fi) in f.iter().enumerate() {
        for (j, gj) in g.iter().enumerate() {
            let k =
                Iv::exact(binomial(n, i) * binomial(m, j)).div(Iv::exact(binomial(n + m, i + j)));
            if let Some(o) = out.get_mut(i + j) {
                *o = o.add(fi.mul(*gj).scale(k.0));
            }
        }
    }
    out
}

/// The common strict sign of every coefficient, if there is one.
fn one_sign(c: &[Coef]) -> Option<i8> {
    let s = c.first()?.sign?;
    (s != 0 && c.iter().all(|x| x.sign == Some(s))).then_some(s)
}

/// The function is below 0 on the open range and at `hi`, and at `lo` too unless `lo` is
/// another range's end: the range holds none of the implicit curve.
fn below(c: &[Coef], lo_owned: bool) -> bool {
    c.iter().all(|x| matches!(x.sign, Some(s) if s <= 0))
        && c.last().is_some_and(|x| x.sign == Some(-1))
        && (!lo_owned || c.first().is_some_and(|x| x.sign == Some(-1)))
}

/// The function is at or above 0 on the whole range.
fn at_least_zero(c: &[Coef]) -> bool {
    c.iter().all(|x| matches!(x.sign, Some(s) if s >= 0))
}

/// The hull of the coefficients: the function's values on the range.
fn hull(c: &[Coef]) -> Ivl {
    c.iter()
        .map(|x| x.iv)
        .reduce(Ivl::hull)
        .unwrap_or_else(|| Ivl::from(0.0))
}

/// Exact zeros at each end and the signs between, when every one between is certified:
/// the roots at the ends (of those multiplicities) and, by Descartes, at most as many
/// inside as the signs between change.
struct Zeros {
    at_lo: u32,
    at_hi: u32,
    changes: u32,
    /// The sign just inside the low end.
    first: i8,
}

fn zeros(c: &[Coef]) -> Option<Zeros> {
    let at_lo = c.iter().take_while(|x| x.is_zero()).count();
    if at_lo == c.len() {
        return Some(Zeros {
            at_lo: at_lo as u32,
            at_hi: 0,
            changes: 0,
            first: 0,
        });
    }
    let at_hi = c.iter().rev().take_while(|x| x.is_zero()).count();
    let mid = c.get(at_lo..c.len() - at_hi)?;
    let signs: Option<Vec<i8>> = mid.iter().map(|x| x.sign.filter(|s| *s != 0)).collect();
    let signs = signs?;
    let changes = signs
        .iter()
        .zip(signs.iter().skip(1))
        .filter(|(x, y)| x != y)
        .count();
    Some(Zeros {
        at_lo: at_lo as u32,
        at_hi: at_hi as u32,
        changes: changes as u32,
        first: *signs.first()?,
    })
}

/// Where the one simple root of `F` on `[0, 1]` lies when `F`'s value at `1/2` is not
/// signed, `F` having the sign `first` at 0 and the other at 1: the last point found with
/// the sign `first` and the first with the other, narrowed from both sides of the unsigned
/// zone to `tol` or until the values stop signing.
fn straddle<const N: usize>(f: &[Coef], first: i8, tol: f64) -> [f64; 2] {
    let sign = |t: f64| {
        let v = eval_over::<N>(f, t, t);
        if v.lo > 0.0 {
            Some(1)
        } else if v.hi < 0.0 {
            Some(-1)
        } else {
            None
        }
    };
    // [lo, a]: lo signed `first`, a not signed; [b, hi]: b not signed, hi signed against.
    let (mut lo, mut a, mut b, mut hi) = (0.0_f64, 0.5_f64, 0.5_f64, 1.0_f64);
    for _ in 0..MAX_DEPTH {
        if a - lo <= 0.5 * tol {
            break;
        }
        let x = 0.5 * (lo + a);
        match sign(x) {
            Some(s) if s == first => lo = x,
            Some(_) => (a, b, hi) = (x, x, x),
            None => a = x,
        }
    }
    for _ in 0..MAX_DEPTH {
        if hi - b <= 0.5 * tol {
            break;
        }
        let x = 0.5 * (b + hi);
        match sign(x) {
            Some(s) if s != first => hi = x,
            Some(_) => (lo, b) = (x, x),
            None => b = x,
        }
    }
    [lo, hi]
}

/// `F` and its derivatives on `[0, 1]`, up to positive factors: the forward differences of
/// its coefficients, order by order.
fn derivatives<const N: usize>(f: &[Coef]) -> Vec<Poly<N>> {
    let mut out = vec![f.iter().copied().collect::<Poly<N>>()];
    while let Some(d) = out.last().filter(|d| d.len() > 1).map(|d| diffs(d)) {
        out.push(d);
    }
    out
}

/// The values of a Bernstein polynomial on `[0, 1]` over `[lo, hi]`: de Casteljau at the
/// interval parameter. Evaluated from the whole curve's coefficients, so a derivative's
/// sign is judged at its true size, not at a small range's (where the `k`-th differences
/// shrink as the range's width to the `k`).
///
/// Interval de Casteljau over a wide `[lo, hi]` loses the terms' dependence (over `[0, 1]`
/// it gives `[0, sum]` of positive coefficients), so the result is cut to the coefficients'
/// hull, which bounds the polynomial over all of `[0, 1]`: both enclose its values there.
fn eval_over<const N: usize>(c: &[Coef], lo: f64, hi: f64) -> Ivl {
    let t = Ivl::new(lo, hi);
    let u = Ivl::outward_ulp(1.0 - hi, 1.0 - lo);
    let mut row: Fixed<Ivl, N> = c.iter().map(|x| x.iv).collect();
    while row.len() > 1 {
        for i in 1..row.len() {
            if let Some(&y) = row.get(i)
                && let Some(x) = row.get_mut(i - 1)
            {
                *x = x.mul_ulp(u).add_ulp(y.mul_ulp(t));
            }
        }
        row.pop_last();
    }
    match row.first() {
        Some(v) => {
            let h = hull(c);
            Ivl::new(cmax(v.lo, h.lo), cmin(v.hi, h.hi))
        }
        None => Ivl::whole(),
    }
}

/// The value at one parameter, by de Casteljau's steps in exact arithmetic while they
/// stay exact: a root at an exact parameter then keeps the implicit curve's parameter
/// exact too.
fn eval_at<const N: usize>(c: &[Coef], s: f64) -> Ivl {
    let t = Coef::new(Ivl::from(s), None);
    let u = Coef::new(
        exact_sum(Ivl::from(1.0), Ivl::from(-s))
            .unwrap_or_else(|| Ivl::outward_ulp(1.0 - s, 1.0 - s)),
        None,
    );
    let mut row: Poly<N> = c.iter().copied().collect();
    while row.len() > 1 {
        for i in 1..row.len() {
            if let Some(&y) = row.get(i)
                && let Some(x) = row.get_mut(i - 1)
            {
                *x = x.mul(u).add(y.mul(t));
            }
        }
        row.pop_last();
    }
    row.first().map_or(Ivl::whole(), |x| x.iv)
}

/// The least `k` with `F`'s `k`-th derivative certified one-signed on `[lo, hi]`: then `F`
/// has at most `k` roots there, counted with multiplicity (Rolle).
fn order_on<const N: usize>(derivs: &[Poly<N>], lo: f64, hi: f64) -> Option<u32> {
    derivs
        .iter()
        .position(|d| {
            let v = eval_over::<N>(d, lo, hi);
            v.is_finite() && (v.lo > 0.0 || v.hi < 0.0)
        })
        .map(|k| k as u32)
}

/// `F`'s signs at a piece's two ends (`None` where rounding hides it) when `F'` is certified
/// one-signed on it (`order` 1) and neither end is an exact zero: `F` is then monotone there,
/// so it has at most one root on the piece (Rolle), exactly one when the two signs differ and
/// none when they agree (PF2411). Descartes' rule on the coefficients cannot see this where
/// `F` is lost to rounding inside the piece: two conics apart by less than the resolution
/// cross at a shallow angle, and `F` is lost over a stretch whose length goes as the rounding
/// over that angle, which the halving cut to leaves of the resolution, work in its length
/// over the resolution, for one meet.
fn monotone<const N: usize>(
    p: &Piece<N>,
    order: Option<u32>,
    derivs: &[Poly<N>],
) -> Option<[Option<i8>; 2]> {
    let one_signed = match order {
        Some(1) => true,
        // `F''` one-signed, so `F'` monotone: one-signed when its two end values agree.
        Some(2) => matches!(slope_ends(p, derivs), [Some(s0), Some(s1)] if s0 == s1),
        _ => false,
    };
    if !one_signed {
        return None;
    }
    let sign = |c: Option<&Coef>| c.map(|c| c.sign);
    match (sign(p.f.first())?, sign(p.f.last())?) {
        (Some(0), _) | (_, Some(0)) => None,
        (s0, s1) => Some([s0, s1]),
    }
}

/// `F'`'s certified signs at a piece's two ends (`None` where rounding hides it), read from
/// `F`'s derivative on the whole parameter range at those parameters: a piece's own
/// coefficients carry `F'` only times its width, so on a short piece the rounding hides it
/// where the derivative of the whole still signs it.
fn slope_ends<const N: usize>(p: &Piece<N>, derivs: &[Poly<N>]) -> [Option<i8>; 2] {
    let d = derivs.get(1).map(Fixed::as_slice);
    [p.lo, p.hi].map(|t| d.and_then(|d| sign_at::<N>(d, t)))
}

/// `F'`'s signs at a piece's ends when `F''` is certified one-signed on it (`order` 2) and `F'`
/// is not certified one-signed: `F'` is monotone, so it has at most one root there and `F`
/// turns at most once, monotone on either side of that root (PF2411: two conics tangent to
/// within less than the resolution, `F` lost to rounding over a stretch that goes as the
/// square root of the rounding over their difference in curvature).
fn turning<const N: usize>(
    p: &Piece<N>,
    order: Option<u32>,
    derivs: &[Poly<N>],
) -> Option<[Option<i8>; 2]> {
    if order != Some(2) {
        return None;
    }
    let ends = slope_ends(p, derivs);
    match ends {
        [Some(s0), Some(s1)] if s0 == s1 => None,
        _ => Some(ends),
    }
}

/// From `from`, where `sign` is `s`, towards `toward`, by halving to `tol`: the last parameter
/// found of sign `s`, and the halvings taken. A monotone function keeps `s` up to there; a
/// middle of the other sign or lost to rounding moves `toward` in to it.
fn last_signed(
    sign: impl Fn(f64) -> Option<i8>,
    from: f64,
    toward: f64,
    s: i8,
    tol: f64,
) -> (f64, u64) {
    let (mut from, mut toward) = (from, toward);
    let mut steps = 0;
    while steps < u64::from(MAX_DEPTH) && (toward - from).abs() > tol {
        steps += 1;
        let m = 0.5 * (from + toward);
        if sign(m) == Some(s) {
            from = m;
        } else {
            toward = m;
        }
    }
    (from, steps)
}

/// A range of the parameter curve, with every polynomial restricted to it.
#[derive(Debug, Clone)]
struct Piece<const N: usize> {
    lo: f64,
    hi: f64,
    depth: u32,
    /// The composed equation, `F = D^deg (implicit . param)`.
    f: Poly<N>,
    /// The implicit curve's range: the piece is in it where every one is at least 0.
    mem: Mems<N>,
    /// The parameter curve's homogeneous coordinates: `x w`, `y w`, `w`.
    hx: Poly<N>,
    hy: Poly<N>,
    d: Poly<N>,
}

impl<const N: usize> Piece<N> {
    fn halves(&self) -> (Self, Self) {
        let mid = 0.5 * (self.lo + self.hi);
        let (fl, fr) = halves(&self.f);
        let (mut ml, mut mr) = (Mems::<N>::default(), Mems::<N>::default());
        for m in &self.mem {
            let (l, r) = halves(m);
            ml.push(l);
            mr.push(r);
        }
        let (xl, xr) = halves(&self.hx);
        let (yl, yr) = halves(&self.hy);
        let (dl, dr) = halves(&self.d);
        let depth = self.depth + 1;
        (
            Self {
                lo: self.lo,
                hi: mid,
                depth,
                f: fl,
                mem: ml,
                hx: xl,
                hy: yl,
                d: dl,
            },
            Self {
                lo: mid,
                hi: self.hi,
                depth,
                f: fr,
                mem: mr,
                hx: xr,
                hy: yr,
                d: dr,
            },
        )
    }

    /// The piece on `[a, b]` of its own parameter, `[lo, hi]` of the curve's, `levels`
    /// halvings down.
    fn restrict(&self, a: f64, b: f64, lo: f64, hi: f64, levels: u32) -> Self {
        let mut mem = Mems::<N>::default();
        for m in &self.mem {
            mem.push(restrict(m, a, b));
        }
        Self {
            lo,
            hi,
            depth: self.depth + levels,
            f: restrict(&self.f, a, b),
            mem,
            hx: restrict_bounds(&self.hx, a, b),
            hy: restrict_bounds(&self.hy, a, b),
            d: restrict_bounds(&self.d, a, b),
        }
    }

    /// Certified off the implicit curve's range.
    fn outside(&self) -> bool {
        self.mem.iter().any(|m| below(m, self.lo == 0.0))
    }

    /// Certified in it.
    fn inside(&self) -> bool {
        self.mem.iter().all(|m| at_least_zero(m))
    }

    /// The control points' box: the piece of the parameter curve lies in it.
    fn bbox(&self) -> (IP, IP) {
        let pts = self
            .hx
            .iter()
            .zip(&self.hy)
            .zip(&self.d)
            .map(|((x, y), w)| IP {
                x: Iv(x.iv).div(Iv(w.iv)),
                y: Iv(y.iv).div(Iv(w.iv)),
            });
        let mut lo = IP::exact(Point2::new(f64::INFINITY, f64::INFINITY));
        let mut hi = IP::exact(Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
        for p in pts {
            lo = IP {
                x: Iv::exact(lo.x.0.lo.min(p.x.0.lo)),
                y: Iv::exact(lo.y.0.lo.min(p.y.0.lo)),
            };
            hi = IP {
                x: Iv::exact(hi.x.0.hi.max(p.x.0.hi)),
                y: Iv::exact(hi.y.0.hi.max(p.y.0.hi)),
            };
        }
        (lo, hi)
    }

    /// An upper bound on the piece's diameter.
    fn diameter(&self) -> f64 {
        let (lo, hi) = self.bbox();
        let d = hi.sub(lo);
        d.norm2().sqrt().hi()
    }
}

/// One finding of the halving, in the parameter curve's order.
enum Event {
    Meet(Meet),
    Cluster(Leaf),
    Overlap {
        a: [f64; 2],
        b: [f64; 2],
    },
    /// A piece held whole by the first walk: its index among the held pieces.
    Held(usize),
}

/// A range narrower than the resolution whose crossings no isolation settles.
struct Leaf {
    lo: f64,
    hi: f64,
    near: bool,
    /// The leaf holds an end of the parameter curve (`t = 0` or `1`) where `F`'s sign is
    /// lost to rounding, and that end is proved within the resolution of the implicit curve.
    end_near: bool,
    b: [f64; 2],
    /// `F` at the two ends.
    first: Coef,
    last: Coef,
}

/// One call's state: the parameter curve, the implicit one, the resolution, all scaled.
struct Job<'a> {
    param: Rat,
    implicit: Imp,
    res: f64,
    /// The parameter curve as given.
    param_curve: &'a Rat,
    which: Which,
}

impl<'a> Job<'a> {
    /// The job that walks one curve against the other's implicit form, scaled by a power
    /// of two (exact) so the largest coordinate is near 1.
    fn new(ra: &'a Rat, rb: &'a Rat, a_implicit: bool, res: Resolution) -> Self {
        let (param, implicit, pw) = if a_implicit {
            (rb, ra, Which::B)
        } else {
            (ra, rb, Which::A)
        };
        // Scale by a power of two (exact) so the largest coordinate is near 1: the products
        // of the method then neither overflow nor underflow.
        let big = ra
            .points
            .iter()
            .chain(&rb.points)
            .fold(0.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
        // floor(log2 big) + 1, from the exponent bits (exact; a subnormal counts as -1021).
        let biased = ((big.to_bits() >> 52) & 0x7ff) as i32;
        let e = match (big > 0.0, biased) {
            (false, _) => 0,
            (true, 0) => -1021,
            (true, b) => b - 1022,
        };
        let down = pow2(-e);
        Job {
            param: param.scaled(down),
            implicit: Imp::new(&implicit.scaled(down)),
            res: (res.zone().mm() * down).min(8.0),
            param_curve: param,
            which: pw,
        }
    }
}

impl Job<'_> {
    fn root<const N: usize>(&self) -> Piece<N> {
        let pts = &self.param.points;
        let ws = &self.param.weights;
        let hx = pts
            .iter()
            .zip(ws)
            .map(|(p, w)| {
                Coef::new(
                    exact_product(Ivl::from(p.x), Ivl::from(*w))
                        .unwrap_or_else(|| Ivl::from(p.x).mul_ulp(Ivl::from(*w))),
                    None,
                )
            })
            .collect();
        let hy = pts
            .iter()
            .zip(ws)
            .map(|(p, w)| {
                Coef::new(
                    exact_product(Ivl::from(p.y), Ivl::from(*w))
                        .unwrap_or_else(|| Ivl::from(p.y).mul_ulp(Ivl::from(*w))),
                    None,
                )
            })
            .collect();
        let d = ws.iter().map(|w| Coef::positive(*w)).collect();
        let (f, mem) = match self.implicit {
            Imp::Line { b0, b1 } => {
                let dir = IP::exact(b1).sub(IP::exact(b0));
                let side = |p: &Point2, w: &f64| {
                    let e = IP::exact(*p).sub(IP::exact(b0));
                    let v = exact_cross(b1, b0, *p, b0).map_or_else(|| dir.cross(e), Iv);
                    exact_coef(v, orient(b0, b1, *p), *w)
                };
                let ahead = |p: &Point2, w: &f64| {
                    let e = IP::exact(*p).sub(IP::exact(b0));
                    let v = exact_dot(*p, b0, b1, b0).map_or_else(|| e.dot(dir), Iv);
                    exact_coef(v, dot_sign(b0, b1, *p), *w)
                };
                let behind = |p: &Point2, w: &f64| {
                    let e = IP::exact(b1).sub(IP::exact(*p));
                    let v = exact_dot(b1, *p, b1, b0).map_or_else(|| e.dot(dir), Iv);
                    exact_coef(v, dot_sign(b1, b0, *p), *w)
                };
                let f = pts.iter().zip(ws).map(|(p, w)| side(p, w)).collect();
                let m0 = pts.iter().zip(ws).map(|(p, w)| ahead(p, w)).collect();
                let m1 = pts.iter().zip(ws).map(|(p, w)| behind(p, w)).collect();
                (f, [m0, m1].into_iter().collect())
            }
            Imp::Conic {
                q: [q0, q1, q2],
                w,
                sigma,
            } => {
                // A_i(X): the orientation of X against the triangle's side opposite q_i.
                let sides = [(q1, q2), (q2, q0), (q0, q1)];
                let g: Vec<Poly<N>> = sides
                    .iter()
                    .map(|(u, v)| {
                        let dir = IP::exact(*v).sub(IP::exact(*u));
                        pts.iter()
                            .zip(ws)
                            .map(|(p, wt)| {
                                let e = IP::exact(*p).sub(IP::exact(*u));
                                let val =
                                    exact_cross(*v, *u, *p, *u).map_or_else(|| dir.cross(e), Iv);
                                exact_coef(val, orient(*u, *v, *p), *wt)
                            })
                            .collect()
                    })
                    .collect();
                let [g0, g1, g2] = g.as_slice() else {
                    return Self::empty_root();
                };
                let w4 = (Iv::exact(w).sq() * Iv::exact(4.0)).0;
                let sq = product::<N>(g1, g1);
                let cross = product::<N>(g0, g2);
                let f = sq
                    .iter()
                    .zip(&cross)
                    .map(|(s, c)| s.sub(c.scale(w4)))
                    .collect();
                let mem = g
                    .iter()
                    .map(|gi| {
                        gi.iter()
                            .map(|c| if sigma > 0 { *c } else { c.neg() })
                            .collect()
                    })
                    .collect();
                (f, mem)
            }
        };
        Piece {
            lo: 0.0,
            hi: 1.0,
            depth: 0,
            f,
            mem,
            hx,
            hy,
            d,
        }
    }

    fn empty_root<const N: usize>() -> Piece<N> {
        Piece {
            lo: 0.0,
            hi: 1.0,
            depth: 0,
            f: Poly::<N>::default(),
            mem: Mems::<N>::default(),
            hx: Poly::<N>::default(),
            hy: Poly::<N>::default(),
            d: Poly::<N>::default(),
        }
    }

    fn run<const N: usize>(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Meet>, Vec<Overlap>), CrossError> {
        let root = self.root::<N>();
        let derivs = derivatives::<N>(&root.f);
        let mut held = Vec::new();
        let mut found = Vec::new();
        self.walk(
            vec![root],
            &derivs,
            &mut found,
            Some(&mut held),
            false,
            budget,
            stop,
        )?;
        if !found.iter().any(|e| matches!(e, Event::Overlap { .. })) {
            // No shared stretch to continue: every piece held is walked as any piece.
            let mut events = Vec::with_capacity(found.len());
            for e in found {
                match e {
                    Event::Held(i) => {
                        let p = held.get(i).cloned().into_iter().collect();
                        self.walk(p, &derivs, &mut events, None, true, budget, stop)?;
                    }
                    other => events.push(other),
                }
            }
            return self.gather(events, &derivs);
        }
        // A shared stretch runs on through the pieces beside it as far as the curves are
        // proved within the resolution of each other: it ends where they part past the
        // resolution (to a leaf), not where the rounding first resolves a derivative of `F` or
        // signs its coefficients. First from each stretch's high end onwards...
        let mut on: Vec<Event> = Vec::with_capacity(found.len());
        for e in found {
            match e {
                Event::Held(i) => {
                    let Some(p) = held.get(i).cloned() else {
                        continue;
                    };
                    let after = matches!(on.last(), Some(Event::Overlap { a, .. }) if a[1] == p.lo);
                    if !after {
                        on.push(Event::Held(i));
                        continue;
                    }
                    let (got, rest) = self.creep(p, false, budget, stop)?;
                    on.extend(got);
                    for q in rest {
                        on.push(Event::Held(held.len()));
                        held.push(q);
                    }
                }
                other => on.push(other),
            }
        }
        // ...then from each stretch's low end back, walking what is left.
        let mut back: Vec<Vec<Event>> = Vec::with_capacity(on.len());
        let mut next_lo: Option<f64> = None;
        for e in on.into_iter().rev() {
            match e {
                Event::Held(i) => {
                    let Some(p) = held.get(i).cloned() else {
                        continue;
                    };
                    let (lo, hi) = (p.lo, p.hi);
                    let mut part = Vec::new();
                    if next_lo == Some(hi) {
                        let (got, rest) = self.creep(p, true, budget, stop)?;
                        // Wholly shared: the stretch may run on into the piece before.
                        let whole = rest.is_empty();
                        self.walk(
                            rest.into_iter().rev().collect(),
                            &derivs,
                            &mut part,
                            None,
                            false,
                            budget,
                            stop,
                        )?;
                        part.extend(got);
                        next_lo = whole.then_some(lo);
                    } else {
                        self.walk(vec![p], &derivs, &mut part, None, true, budget, stop)?;
                        next_lo = None;
                    }
                    back.push(part);
                }
                other => {
                    next_lo = match &other {
                        Event::Overlap { a, .. } => Some(a[0]),
                        _ => None,
                    };
                    back.push(vec![other]);
                }
            }
        }
        let events = back.into_iter().rev().flatten().collect();
        self.gather(events, &derivs)
    }

    /// The part of a piece beside a shared stretch (at its low end, or at its high end with
    /// `from_hi`) proved within the resolution of the implicit curve and in its range, as one
    /// more shared stretch, by halving towards that end until a piece is proved so or is a
    /// leaf; and the pieces left, in the order of the parameter.
    fn creep<const N: usize>(
        &self,
        p: Piece<N>,
        from_hi: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Option<Event>, Vec<Piece<N>>), CrossError> {
        // The pieces not yet reached, the nearest last.
        let mut ahead: Vec<Piece<N>> = Vec::new();
        let mut cur = p;
        let mut got: Option<([f64; 2], [f64; 2])> = None;
        loop {
            budget.charge(1)?;
            stop.check()?;
            let leaf = cur.diameter() <= self.res;
            if (leaf || cur.inside()) && self.near(&cur) {
                let (a, b) = (
                    [cur.lo, cur.hi],
                    [self.b_at(&cur, false), self.b_at(&cur, true)],
                );
                got = Some(match got {
                    None => (a, b),
                    Some((ga, gb)) if from_hi => ([a[0], ga[1]], [b[0], gb[1]]),
                    Some((ga, gb)) => ([ga[0], a[1]], [gb[0], b[1]]),
                });
                match ahead.pop() {
                    Some(q) => cur = q,
                    None => break,
                }
                continue;
            }
            if leaf || cur.depth >= MAX_DEPTH {
                ahead.push(cur);
                break;
            }
            let (l, r) = cur.halves();
            if from_hi {
                ahead.push(l);
                cur = r;
            } else {
                ahead.push(r);
                cur = l;
            }
        }
        if !from_hi {
            ahead.reverse();
        }
        Ok((got.map(|(a, b)| Event::Overlap { a, b }), ahead))
    }

    /// Settles the pieces on `stack` and their halves, in the order of the parameter, into
    /// `events`. With `held`, a piece that would be isolated, or that is not a shared stretch
    /// itself but is proved within the resolution of the implicit curve and in its range (or
    /// a leaf), is held there whole ([`Event::Held`]), for [`Self::run`] to join to a shared
    /// stretch beside it or walk as any piece.
    fn walk<const N: usize>(
        &self,
        mut stack: Vec<Piece<N>>,
        derivs: &[Poly<N>],
        events: &mut Vec<Event>,
        mut held: Option<&mut Vec<Piece<N>>>,
        mut prepaid: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), CrossError> {
        while let Some(p) = stack.pop() {
            // A held piece walked again was charged when it was held.
            if !core::mem::take(&mut prepaid) {
                budget.charge(1)?;
            }
            stop.check()?;
            if p.outside() || one_sign(&p.f).is_some() {
                continue;
            }
            let leaf = p.diameter() <= self.res;
            let z = zeros(&p.f);
            let identically_zero = z.as_ref().is_some_and(|z| z.at_lo as usize == p.f.len());
            let order = order_on(derivs, p.lo, p.hi);
            // Rolle where Descartes cannot see (PF2411): see [`monotone`] and [`Self::band`].
            let ends = if leaf {
                None
            } else {
                monotone(&p, order, derivs)
            };
            let one_root = match ends {
                Some([Some(s0), Some(s1)]) if s0 == s1 => continue,
                Some([Some(s0), Some(_)]) => Some(Zeros {
                    at_lo: 0,
                    at_hi: 0,
                    changes: 1,
                    first: s0,
                }),
                _ => None,
            };
            if let Some(z) = z
                .as_ref()
                .filter(|z| z.changes <= 1 && !identically_zero)
                .or(one_root.as_ref())
            {
                if let Some(set) = held.as_deref_mut() {
                    events.push(Event::Held(set.len()));
                    set.push(p);
                } else {
                    self.isolated(&p, z, events, budget, stop)?;
                }
                continue;
            }
            if held.is_none() && !leaf {
                if let Some(ends) = ends {
                    if self.band(&p, ends, events, budget, stop)? {
                        continue;
                    }
                } else if let Some(slopes) = turning(&p, order, derivs) {
                    match self.turn(&p, slopes, derivs, budget, stop)? {
                        Some(parts) => {
                            stack.extend(parts.into_iter().rev());
                            continue;
                        }
                        None if self.stretch(&p, events) => continue,
                        None => {}
                    }
                }
            }
            let shared = identically_zero || (order.is_none() && self.near(&p));
            if shared && (leaf || p.inside()) {
                events.push(Event::Overlap {
                    a: [p.lo, p.hi],
                    b: [self.b_at(&p, false), self.b_at(&p, true)],
                });
                continue;
            }
            if let Some(set) = held.as_deref_mut()
                && (leaf || p.inside())
                && self.near(&p)
            {
                events.push(Event::Held(set.len()));
                set.push(p);
                continue;
            }
            if leaf {
                events.push(Event::Cluster(self.leaf(&p)));
                continue;
            }
            if p.depth >= MAX_DEPTH {
                return Err(self.undecided(p.lo, p.hi));
            }
            let (l, r) = p.halves();
            stack.push(r);
            stack.push(l);
        }
        Ok(())
    }

    /// A range the halving leaves as a cluster.
    fn leaf<const N: usize>(&self, p: &Piece<N>) -> Leaf {
        Leaf {
            lo: p.lo,
            hi: p.hi,
            near: self.near(p),
            end_near: self.end_near(p),
            b: self.b_range(&p.mem.iter().map(|m| hull(m)).collect::<Vec<_>>()),
            first: p
                .f
                .first()
                .map_or_else(|| Coef::new(Ivl::whole(), None), |c| *c),
            last: p
                .f
                .last()
                .map_or_else(|| Coef::new(Ivl::whole(), None), |c| *c),
        }
    }

    /// A piece on which `F` is monotone ([`monotone`]) with its value lost to rounding at
    /// one end or both, settled by point signs instead of halving to the resolution
    /// (PF2411): `true` when settled into `events`.
    ///
    /// With one end signed `s`, the halving of [`Self::narrow`] runs from it towards the
    /// other: a middle of sign `s` moves the signed end up to it, one not signed moves the
    /// unsigned end down to it (`F` monotone, so between two values lost to rounding it is
    /// lost to rounding too, or crosses zero there), and one of the other sign brackets the
    /// root with the last middle of sign `s`, which is then isolated as any simple root.
    /// Otherwise, once the piece's diameter halved as often would reach the resolution, the
    /// root, if any, is in the stretch from the last middle of sign `s` to the unsigned end
    /// (`F` has sign `s` before it), and that stretch is the cluster the halving would have
    /// gathered from its leaves: one meet of at most one crossing ([`Self::cluster`]). With
    /// both ends unsigned the whole piece is that stretch. A stretch certified off the
    /// implicit curve's range holds no meet; one not certified in it either is left to the
    /// halving (`false`), which separates the range's end from the meet.
    fn band<const N: usize>(
        &self,
        p: &Piece<N>,
        ends: [Option<i8>; 2],
        events: &mut Vec<Event>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CrossError> {
        let stretch = match ends {
            [None, None] => p.clone(),
            [Some(s), None] | [None, Some(s)] => {
                let from_hi = ends[0].is_none();
                let mut levels = 0_u32;
                let mut d = p.diameter();
                while d > self.res && levels < MAX_DEPTH.saturating_sub(p.depth) {
                    d *= 0.5;
                    levels += 1;
                }
                // (piece parameter, curve parameter) at the signed and the unsigned ends.
                let (mut signed, mut lost) = if from_hi {
                    ((1.0_f64, p.hi), (0.0_f64, p.lo))
                } else {
                    ((0.0_f64, p.lo), (1.0_f64, p.hi))
                };
                let unsigned_end = lost;
                let mut root = None;
                for _ in 0..levels {
                    budget.charge(1)?;
                    stop.check()?;
                    let mid = (0.5 * (signed.0 + lost.0), 0.5 * (signed.1 + lost.1));
                    match sign_at::<N>(&p.f, mid.0) {
                        Some(x) if x == s => signed = mid,
                        Some(_) => {
                            root = Some(mid);
                            break;
                        }
                        None => lost = mid,
                    }
                }
                let ((a, lo), (b, hi)) = match root {
                    Some(m) if from_hi => (m, signed),
                    Some(m) => (signed, m),
                    None if from_hi => (unsigned_end, signed),
                    None => (signed, unsigned_end),
                };
                let q = p.restrict(a, b, lo, hi, levels);
                if root.is_some() {
                    let first = if from_hi { -s } else { s };
                    let z = Zeros {
                        at_lo: 0,
                        at_hi: 0,
                        changes: 1,
                        first,
                    };
                    self.isolated(&q, &z, events, budget, stop)?;
                    return Ok(true);
                }
                q
            }
            _ => return Ok(false),
        };
        Ok(self.stretch(&stretch, events))
    }

    /// A stretch where `F` is lost to rounding and holds at most as many roots as
    /// [`Self::cluster`] bounds, as the cluster the halving would gather from its leaves there:
    /// `true` when it is settled (no meet where it is certified off the implicit curve's range),
    /// `false` when it is not certified in the range either, for the halving to separate the
    /// range's end from the meet.
    fn stretch<const N: usize>(&self, q: &Piece<N>, events: &mut Vec<Event>) -> bool {
        if q.outside() {
            return true;
        }
        if !q.inside() {
            return false;
        }
        events.push(Event::Cluster(self.leaf(q)));
        true
    }

    /// A piece on which `F` turns at most once ([`turning`]): cut where `F'` is certified of
    /// its end signs, in the order of the parameter. From each end where `F'` is signed, the
    /// halving by its sign at the middle (as [`Self::narrow`]) finds the last parameter of that
    /// sign, to the resolution: up to there `F'` is one-signed and `F` monotone, so that side is
    /// settled as [`monotone`] says, and between the two (or from one to an end where `F'` is
    /// lost) lies the root of `F'`, where `F` turns. `None` when no cut is found: `F'` is lost to
    /// rounding at both ends, or no parameter inside is signed as the end is.
    fn turn<const N: usize>(
        &self,
        p: &Piece<N>,
        slopes: [Option<i8>; 2],
        derivs: &[Poly<N>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Piece<N>>>, CrossError> {
        let Some(d) = derivs.get(1).map(Fixed::as_slice) else {
            return Ok(None);
        };
        let sign = |t: f64| sign_at::<N>(d, t);
        let span = p.hi - p.lo;
        let tol = span * (self.res / p.diameter().max(f64::MIN_POSITIVE));
        let (a, sa) = slopes[0].map_or((p.lo, 0), |s| last_signed(sign, p.lo, p.hi, s, tol));
        let (b, sb) = slopes[1].map_or((p.hi, 0), |s| last_signed(sign, p.hi, a, s, tol));
        // One unit for the piece, one for each halving of the two searches.
        budget.charge(1 + sa + sb)?;
        stop.check()?;
        if a <= p.lo && b >= p.hi {
            return Ok(None);
        }
        let share = |x: f64| ((x - p.lo) / span).clamp(0.0, 1.0);
        let parts = [(p.lo, a), (a, b), (b, p.hi)];
        Ok(Some(
            parts
                .into_iter()
                .filter(|&(lo, hi)| lo < hi)
                .map(|(lo, hi)| p.restrict(share(lo), share(hi), lo, hi, 1))
                .collect(),
        ))
    }

    fn undecided(&self, lo: f64, hi: f64) -> CrossError {
        CrossError::Undecided {
            curve: self.which,
            range: [lo, hi],
        }
    }

    /// A piece whose roots are settled: exact zeros at its ends, and at most one simple
    /// root inside. A root at `lo` belongs to the piece before, except at 0.
    fn isolated<const N: usize>(
        &self,
        p: &Piece<N>,
        z: &Zeros,
        events: &mut Vec<Event>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), CrossError> {
        let ends = |hi: bool| -> Vec<Ivl> {
            p.mem
                .iter()
                .map(|m| if hi { m.last() } else { m.first() }.map_or(Ivl::whole(), |c| c.iv))
                .collect()
        };
        if z.at_lo > 0 && p.lo == 0.0 {
            self.push_meet(events, [0.0, 0.0], &ends(false), z.at_lo, true);
        }
        if z.changes == 1 {
            self.refine(p, z.first, events, budget, stop)?;
        }
        if z.at_hi > 0 {
            self.push_meet(events, [p.hi, p.hi], &ends(true), z.at_hi, true);
        }
        Ok(())
    }

    /// The first stretch of [`Self::refine`]'s halving, taken by `F`'s sign at each
    /// bracket's middle, evaluated from the piece's own coefficients: no polynomial is
    /// halved, and the piece on the bracket reached is made once. It stops where the piece's
    /// diameter, halved with each level, would reach the resolution (the halving after it takes
    /// any level the estimate missed and settles the root's place as before), and at any middle
    /// whose sign is not certified nonzero (a root there, or rounding about it), which the
    /// halving decides. Both decide a middle by its certified sign, so they pick the same
    /// side. `None` when no level was taken.
    fn narrow<const N: usize>(
        &self,
        p: &Piece<N>,
        first: i8,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Piece<N>>, CrossError> {
        let mut levels = 0_u32;
        let mut d = p.diameter();
        while d > self.res && levels < MAX_DEPTH.saturating_sub(p.depth) {
            d *= 0.5;
            levels += 1;
        }
        // [a, b]: the bracket in the piece's own parameter; [lo, hi]: the same in the curve's,
        // by the halving's own sums, so the piece made is the one the halving would reach.
        let (mut a, mut b) = (0.0_f64, 1.0_f64);
        let (mut lo, mut hi) = (p.lo, p.hi);
        let mut taken = 0;
        while taken < levels {
            budget.charge(1)?;
            stop.check()?;
            let Some(s) = sign_at::<N>(&p.f, 0.5 * (a + b)) else {
                break;
            };
            // `F` has the sign `first` before its root: a middle of that sign is before it.
            let (m, mid) = (0.5 * (a + b), 0.5 * (lo + hi));
            if s * first > 0 {
                (a, lo) = (m, mid);
            } else {
                (b, hi) = (m, mid);
            }
            taken += 1;
        }
        if taken == 0 {
            return Ok(None);
        }
        Ok(Some(p.restrict(a, b, lo, hi, taken)))
    }

    /// Narrows a piece's one simple root by halving, to the resolution and until its place
    /// against the implicit curve's range is settled.
    fn refine<const N: usize>(
        &self,
        p: &Piece<N>,
        first: i8,
        events: &mut Vec<Event>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), CrossError> {
        if let [c0, c1] = p.f.as_slice() {
            budget.charge(1)?;
            stop.check()?;
            self.linear_root(p, *c0, *c1, first, events);
            return Ok(());
        }
        let mut cur = self
            .narrow(p, first, budget, stop)?
            .unwrap_or_else(|| p.clone());
        let mut extra = 0;
        loop {
            // The implicit curve's range certainly excludes the whole piece, so the root too:
            // no meet, however wide the piece still is.
            if cur.outside() {
                return Ok(());
            }
            let small = cur.diameter() <= self.res;
            let settled = cur.inside();
            if (small && (settled || extra >= EXTRA)) || cur.depth >= MAX_DEPTH {
                break;
            }
            if small {
                extra += 1;
            }
            budget.charge(1)?;
            stop.check()?;
            let (l, r) = cur.halves();
            match l.f.last().and_then(|c| c.sign) {
                Some(0) => {
                    let mem: Vec<Ivl> = l
                        .mem
                        .iter()
                        .map(|m| m.last().map_or(Ivl::whole(), |c| c.iv))
                        .collect();
                    self.push_meet(events, [l.hi, l.hi], &mem, 1, true);
                    return Ok(());
                }
                Some(s) if s == first => cur = r,
                Some(_) => cur = l,
                None => {
                    // The value at the split is not signed: the root is on it or within
                    // rounding of it. Halving can pick no side, so narrow from both by point
                    // values of the piece (a root at a dyadic parameter, as a symmetric pair
                    // of lines has, otherwise stops at the first split).
                    let tol = self.res / cur.diameter().max(f64::MIN_POSITIVE);
                    let [lo, hi] = straddle::<N>(&cur.f, first, tol);
                    let mem: Vec<Ivl> = cur.mem.iter().map(|m| eval_over::<N>(m, lo, hi)).collect();
                    let span = cur.hi - cur.lo;
                    let a = [
                        (cur.lo + span * lo).next_down().max(cur.lo),
                        (cur.lo + span * hi).next_up().min(cur.hi),
                    ];
                    self.push_meet(events, a, &mem, 1, true);
                    return Ok(());
                }
            }
        }
        let mem: Vec<Ivl> = cur.mem.iter().map(|m| hull(m)).collect();
        self.push_meet(events, [cur.lo, cur.hi], &mem, 1, true);
        Ok(())
    }

    /// The one simple root of a linear `F` (two lines): `c0 / (c0 - c1)` of the piece,
    /// bracketed in closed form, exactly when the quotient is exact.
    ///
    /// Its place against the implicit curve's range is judged as the halving judges it: the
    /// meet is dropped only when the range is certified to exclude the stretch about the root
    /// that `EXTRA` halvings past the resolution leave (`res / 2^EXTRA` each side). So a meet
    /// within that of the implicit curve's end, which the halving could not place, is still
    /// reported, its parameter clamped; and its brackets are those of the root alone.
    fn linear_root<const N: usize>(
        &self,
        p: &Piece<N>,
        c0: Coef,
        c1: Coef,
        first: i8,
        events: &mut Vec<Event>,
    ) {
        let (u, v) = if first > 0 {
            (c0.iv, c1.neg().iv)
        } else {
            (c0.neg().iv, c1.iv)
        };
        let [s0, s1] = share(u, v);
        let a = [on_piece(p, s0, false), on_piece(p, s1, true)];
        // The parameter per unit of the piece's image, bounded above: the stretch of
        // `res / 2^EXTRA` each side of the root is at least this wide in the piece's terms.
        let reach = p.diameter();
        let w = if reach > 0.0 && reach.is_finite() {
            self.res / f64::from(1_u32 << EXTRA) / reach
        } else {
            0.0
        };
        let wide: Vec<Ivl> = p
            .mem
            .iter()
            .map(|m| eval_over::<N>(m, cmax(s0 - w, 0.0), cmin(s1 + w, 1.0)))
            .collect();
        if wide.iter().any(|x| x.hi < 0.0) {
            return;
        }
        let tight: Vec<Ivl> = p
            .mem
            .iter()
            .map(|m| {
                if s0 == s1 {
                    eval_at::<N>(m, s0)
                } else {
                    eval_over::<N>(m, s0, s1)
                }
            })
            .collect();
        events.push(Event::Meet(Meet {
            a,
            b: self.b_range(&tight),
            at: self.param_curve.point_at(a),
            multiplicity: 1,
            exact: true,
        }));
    }

    /// A meet at a parameter bracket, unless the implicit curve's range certainly excludes
    /// it (some range value below 0).
    fn push_meet(&self, events: &mut Vec<Event>, a: [f64; 2], mem: &[Ivl], m: u32, exact: bool) {
        if mem.iter().any(|v| v.hi < 0.0) {
            return;
        }
        events.push(Event::Meet(Meet {
            a,
            b: self.b_range(mem),
            at: self.param_curve.point_at(a),
            multiplicity: m,
            exact,
        }));
    }

    /// The implicit curve's parameter over values of its range polynomials: a line's
    /// `s = m0 / (m0 + m1)`; a conic's `t = sqrt(g2) / (sqrt(g0) + sqrt(g2))`, narrowed by
    /// `t = g1 / (g1 + 2 w g0)` and `t = 2 w g2 / (g1 + 2 w g2)`. Clamped to `[0, 1]`.
    ///
    /// The three conic forms hold the same parameter at a point of the conic (`g0`, `g1`,
    /// `g2` go as `(1 - t)^2`, `2 w t (1 - t)` and `t^2`), so each bracket holds the meet and
    /// so does their common part. The square roots alone lose the parameter near an end of
    /// the arc, where `g2` (or `g0`) is quadratic in it: a meet `3e-4` from the end, its point
    /// known to the resolution, had a bracket `2e-4` wide (research 74 §55b); `g1` is linear
    /// there and keeps it.
    fn b_range(&self, mem: &[Ivl]) -> [f64; 2] {
        match (self.implicit, mem) {
            (Imp::Line { .. }, [m0, m1, ..]) => share(*m0, *m1),
            (Imp::Conic { w, .. }, [g0, g1, g2]) => {
                let roots = share(g2.sqrt(), g0.sqrt());
                let w2 = Ivl::from(2.0 * w);
                let near0 = share(*g1, g0.mul_ulp(w2));
                let near1 = share(g2.mul_ulp(w2), *g1);
                let lo = roots[0].max(near0[0]).max(near1[0]);
                let hi = roots[1].min(near0[1]).min(near1[1]);
                if lo <= hi { [lo, hi] } else { roots }
            }
            _ => [0.0, 1.0],
        }
    }

    /// The implicit curve's parameter at one end of a piece.
    fn b_at<const N: usize>(&self, p: &Piece<N>, hi: bool) -> f64 {
        let mem: Vec<Ivl> = p
            .mem
            .iter()
            .map(|m| if hi { m.last() } else { m.first() }.map_or(Ivl::whole(), |c| c.iv))
            .collect();
        let [lo, up] = self.b_range(&mem);
        0.5 * (lo + up)
    }

    /// Every point of the piece is proved within the resolution of the implicit curve's
    /// support (its line, or its whole conic).
    /// A piece that holds an end of the parameter curve where `F`'s value there is not
    /// signed (rounding about zero, not an exact zero): that end proved within the resolution
    /// of the implicit curve, by [`Self::near`] on the piece's last `2^-EXTRA` at that end.
    /// The curve's end then lies on the implicit curve to rounding, which no halving can place
    /// before or after the end.
    fn end_near<const N: usize>(&self, p: &Piece<N>) -> bool {
        let unsigned = |c: Option<&Coef>| c.is_some_and(|c| c.sign.is_none());
        let s = 1.0 / f64::from(1_u32 << EXTRA);
        let span = p.hi - p.lo;
        let at_lo = p.lo == 0.0 && unsigned(p.f.first());
        let at_hi = p.hi == 1.0 && unsigned(p.f.last());
        (at_lo && self.near(&p.restrict(0.0, s, p.lo, p.lo + span * s, EXTRA)))
            || (at_hi && self.near(&p.restrict(1.0 - s, 1.0, p.hi - span * s, p.hi, EXTRA)))
    }

    fn near<const N: usize>(&self, p: &Piece<N>) -> bool {
        let fmax = p.f.iter().map(|c| c.iv.mag()).fold(0.0_f64, f64::max);
        let dmin = p.d.iter().map(|c| c.iv.lo).fold(f64::INFINITY, f64::min);
        if dmin.is_nan() || dmin <= 0.0 || !fmax.is_finite() {
            return false;
        }
        match self.implicit {
            Imp::Line { b0, b1 } => {
                // |L(X)| / |b1 - b0| is the distance, and F = D L.
                let len = IP::exact(b1).sub(IP::exact(b0)).norm2().sqrt();
                let dist = Iv::exact(fmax).div(Iv::exact(dmin) * len);
                dist.0.hi <= self.res
            }
            Imp::Conic {
                q: [q0, q1, q2], w, ..
            } => {
                // F = D^2 Q with Q = A1^2 - 4 w^2 A0 A2. Along the gradient from a point X,
                // Q(s) <= q - g s + k s^2 with q = |Q(X)|, g = |grad Q(X)| and k bounding
                // half the Hessian: a zero within 2 q / g when 4 q k < g^2.
                let q = Iv::exact(fmax).div(Iv::exact(dmin).sq());
                let (lo, hi) = p.bbox();
                let x = IP {
                    x: lo.x.hull(hi.x),
                    y: lo.y.hull(hi.y),
                };
                let sides = [(q1, q2), (q2, q0), (q0, q1)];
                let a: Vec<(Iv, IP)> = sides
                    .iter()
                    .map(|(u, v)| {
                        let dir = IP::exact(*v).sub(IP::exact(*u));
                        (dir.cross(x.sub(IP::exact(*u))), dir.perp())
                    })
                    .collect();
                let [(a0, n0), (a1, n1), (a2, n2)] = a.as_slice() else {
                    return false;
                };
                let w4 = Iv::exact(w).sq() * Iv::exact(4.0);
                let two = Iv::exact(2.0);
                let grad = n1
                    .scale(*a1 * two)
                    .sub(n2.scale(*a0 * w4).add(n0.scale(*a2 * w4)));
                let g2 = grad.norm2();
                let k = n1.norm2() + w4 * (n0.norm2() * n2.norm2()).sqrt();
                let lhs = Iv::exact(4.0) * q * k;
                let g = g2.sqrt();
                let reach = two * q.div(g);
                crate::cert::greater(g2, lhs) == scx_num::certified::Verdict::Yes
                    && reach.0.hi <= self.res
            }
        }
    }

    /// The meets and shared stretches from the halving's findings: adjacent clusters into
    /// one meet each, adjacent stretches into one.
    fn gather<const N: usize>(
        &self,
        events: Vec<Event>,
        derivs: &[Poly<N>],
    ) -> Result<(Vec<Meet>, Vec<Overlap>), CrossError> {
        let mut meets = Vec::new();
        let mut overlaps: Vec<Overlap> = Vec::new();
        let mut run: Vec<Leaf> = Vec::new();
        for e in events {
            match e {
                Event::Cluster(l) => {
                    if run.last().is_some_and(|r| r.hi != l.lo) {
                        self.cluster(&run, derivs, &mut meets)?;
                        run.clear();
                    }
                    run.push(l);
                }
                other => {
                    if !run.is_empty() {
                        self.cluster(&run, derivs, &mut meets)?;
                        run.clear();
                    }
                    match other {
                        Event::Meet(m) => meets.push(m),
                        Event::Overlap { a, b } => match overlaps.last_mut() {
                            Some(o) if o.a[1] == a[0] => {
                                o.a[1] = a[1];
                                o.b[1] = b[1];
                            }
                            _ => overlaps.push(Overlap { a, b }),
                        },
                        Event::Cluster(_) | Event::Held(_) => {}
                    }
                }
            }
        }
        if !run.is_empty() {
            self.cluster(&run, derivs, &mut meets)?;
        }
        meets.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
        Ok((meets, overlaps))
    }

    /// One meet from a run of adjacent clusters: the least derivative certified one-signed
    /// on all of them bounds the roots (Rolle), the signs at the run's ends give their
    /// parity.
    fn cluster<const N: usize>(
        &self,
        run: &[Leaf],
        derivs: &[Poly<N>],
        meets: &mut Vec<Meet>,
    ) -> Result<(), CrossError> {
        let (Some(first), Some(last)) = (run.first(), run.last()) else {
            return Ok(());
        };
        let (lo, hi) = (first.lo, last.hi);
        let Some(k) = order_on(derivs, lo, hi) else {
            return Err(self.undecided(lo, hi));
        };
        let s0 = first.first.sign.filter(|s| *s != 0);
        let s1 = last.last.sign.filter(|s| *s != 0);
        let near = run.iter().any(|l| l.near);
        let zero_end = first.first.is_zero() || last.last.is_zero();
        // A run ending at the parameter curve's own end, `F` unsigned there and that end
        // proved on the implicit curve to the resolution: the curves meet at the end, at most
        // `k` times (Rolle), whichever side of it the rounding puts the root.
        let end_near = first.end_near || last.end_near;
        let (m, exact) = if let (Some(x), Some(y)) = (s0, s1) {
            let odd = x != y;
            let m = if (k % 2 == 1) == odd {
                k
            } else {
                k.saturating_sub(1)
            };
            if m == 0 {
                return Ok(());
            }
            if !odd && !near {
                return Err(self.undecided(lo, hi));
            }
            (m, m == 1)
        } else {
            // An end's sign unknown (an exact zero there, or a value the rounding hides):
            // the bound alone, when a root is known there or the curves are proved near.
            if k == 0 || !(near || zero_end || end_near) {
                return Err(self.undecided(lo, hi));
            }
            (k, false)
        };
        let b = run
            .iter()
            .map(|l| l.b)
            .reduce(|x, y| [x[0].min(y[0]), x[1].max(y[1])])
            .unwrap_or([0.0, 1.0]);
        meets.push(Meet {
            a: [lo, hi],
            b,
            at: self.param_curve.point_at([lo, hi]),
            multiplicity: m,
            exact,
        });
        Ok(())
    }
}
