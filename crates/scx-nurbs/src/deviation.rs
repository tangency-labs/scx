// Written for solidcorex. Apache-2.0.
//! A certified bound of how far apart two B-spline curves are at the same parameters, over
//! their common domain or span by span, and of how far a curve misses points it was fitted
//! through (FT1; 77 §2.3).
//!
//! | solidcore at the pin (`nurbs::crv_deviation`) | here |
//! |---|---|
//! | `certified_distance` | [`distance`] |
//! | `certified_distance_by_span`, `SpanDistance` | [`distance_by_span`], [`SpanDistance`] |
//! | `certified_distance_floor` | [`distance_floor`] |
//! | `certified_rational_distance_by_span`, `span_points` | [`distance_by_span`]: rational curves are bounded by the rational spans below, not by the pin's homogeneous-difference form |
//! | `moved_homogeneous` | private `Net::homogeneous`: from the stored homogeneous points, as the pin's, with the move's error of the moved net's size |
//! | `interpolation_bound` | [`interpolation_bound`] |
//! | `certified_hausdorff` | not here: FT1's row names the same-parameter distance; the Hausdorff bound has no row yet |
//! | `norm_up` | [`norm_up`], for any dimension (the surfaces' distance in `scx-nurbs-surface` uses it too) |
//! | none | [`rounding_apart`]: how far apart curves are that differ by rounding alone, each coordinate by its own |
//! | none | [`distance_by_weight`]: how far apart two rational curves of weights far apart are, one a cut, raised or reweighted copy of the other |
//! | none | [`heading`]: a curve's direction from differences of its stored points, with a bound of its rounding |
//! | `InvalidInput` for a rational or 2D curve, a number not finite, knots not clamped | rational curves are bounded (below), any dimension `D`, no clamped-knot requirement (a built [`NurbsCurve`] is finite), [`DeviationError`] for the rest |
//! | `QueryFailure::BoundOverflows` | [`DeviationError::BoundOverflows`] |
//!
//! # The bound
//!
//! Both curves are cut at the union of their breakpoints, so each *common span* is one
//! polynomial piece of each. A piece's Bezier control points are read straight off the
//! B-spline's local control points by the blossom (de Boor's recurrence with the arguments
//! `s` and `e` of the span; `p` convex combinations deep for every point), so no knot is
//! inserted into a copy of a curve and the work is linear in the span count.
//!
//! * **Polynomial curves.** The lower-degree piece is raised to the higher degree (Bezier
//!   elevation); the difference of two pieces of one degree is the Bezier piece of the
//!   differences of their control points, which lies in the hull of those (Farouki and
//!   Rajan 1987; Piegl and Tiller §5.6), so the largest distance between corresponding
//!   points bounds `|a(t) - b(t)|` on the span.
//! * **Rational curves** (either curve, the other taken with unit weights), through
//!   homogeneous points `(H, w)`. With the numerators `A`, `B` and weight functions `Wa`,
//!   `Wb` of the two pieces, `a - b = (A Wb - B Wa) / (Wa Wb)`. The numerator is a Bezier
//!   piece of degree `pa + pb` with control points `n_k = sum_{i+j=k} C(pa,i) C(pb,j) /
//!   C(pa+pb,k) (A_i wb_j - B_j wa_i)`, so it lies in their hull, and the denominator is at
//!   least the product of the least weights (a Bezier weight function is a convex combination
//!   of its control weights). The bound is `max |n_k| / (min wa * min wb)`. It is a true bound
//!   but looser than the polynomial one (the least weights, a hull of degree `pa + pb`); it is
//!   exactly the polynomial bound's order where the weights are near 1.
//!
//! # Rounding
//!
//! Every rounding is counted, as the pin counts them (docs/definitions-and-certificates §4.4,
//! restated): both curves are first moved into their own frame (minus the first curve's first
//! control point; each moved coordinate rounds once, `gamma_2` of the size `M`, the largest
//! coordinate of the two moved nets, homogeneous ones included). A rational curve is its stored
//! homogeneous points `H`, not the products of its points and weights: the two differ by the
//! rounding of the curve's place, a real gap (weights 1.3 at `y = 3 2^26` move a segment by
//! `1.1e-8`). They are moved as `H - w o` by error-free transforms, and the error of that is
//! counted instead of `gamma_2 M`. Before, they and the weights are multiplied by the power of two
//! that brings the largest weight into `[1, 2)` ([`weights_near_one`]): the same curve, with `M` at
//! least 1, so what a product loses below the floating range is far below the counted terms.
//! Weights so far apart that this is not exact are refused ([`DeviationError::WeightsLost`]).
//! Each Bezier control point is
//! a chain of `p` convex combinations, each adding at most `gamma_12 M`, so `gamma_(12 p)` of
//! `2 M` per coordinate; an elevation to degree `q` forms each point as a convex combination
//! of at most `p + 1` points with binomial quotients as coefficients: `gamma_(8 q)` of `M`.
//! The norm of each difference is rounded up by `gamma_8` ([`norm_up`]) and a coordinate error
//! `e` moves a point by at most `ceil(sqrt(D)) e`. The rational numerators add the rounding of
//! the products, sums and coefficients, carried as written in `rational_bound`.
//!
//! # Differences from the pin
//!
//! * The pin's error count follows the number of knots inserted into the whole curve (so a
//!   curve with many knots carries a larger term at every span). A point here depends only on
//!   the `p` combinations of its own span, so a span's bound does not grow with the other
//!   spans' knots: a refinement is no longer charged for its insertions.
//! * The pin refuses rational curves; the rational bound above is new, and certified the same
//!   way (its terms are in `rational_bound`). The floor of a rational curve is not defined
//!   ([`DeviationError::RationalFloor`]): the other curve's weights are in the denominator, so
//!   no number is a lower bound of every bound.
//! * The pin evaluated through its own basis count `gamma_(12 p + 4)`; evaluation here is the
//!   same blossom, `p` combinations deep, `gamma_(12 p)` of `2 M` (rational: divided by the
//!   weight, so a weight below the error is refused).
//! * Clamped knots are not required: the local control points of any span of a valid curve
//!   give its Bezier piece.

use core::fmt;
use std::borrow::Cow;

use scx_num::certified::{UNIT, gamma};
use scx_num::eft::{two_prod, two_sum};
use scx_num::error::ErrorKind;

use crate::{Approach, MAX_DEGREE, NurbsCurve, NurbsError, bezier, weights_near_one};

/// Combinations one control point of a Bezier piece is chained through, per degree, times
/// this many `gamma` terms: each combination is a quotient of two differences (`gamma_3`),
/// the complement, two products and a sum, and the pin's `gamma_12` covers it with room.
const LEVEL_UNITS: usize = 12;
/// `gamma` terms per degree of a Bezier elevation (the pin's `gamma_(8 q)`).
const ELEVATION_UNITS: usize = 8;
/// `gamma` terms of one coordinate moved into the curves' frame (one subtraction).
const FRAME_UNITS: usize = 2;
/// `gamma` terms of the rounding of the rational numerators beyond `gamma_(degree)`: the
/// coefficient (`gamma_3`), its product with the term (`gamma_1`), the term (`gamma_4`).
const NUMERATOR_UNITS: usize = 10;
/// `gamma` terms of the divisions and products that form a bound from its parts.
const FORM_UNITS: usize = 4;

/// How far two curves are apart over one common span ([`distance_by_span`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpanDistance {
    /// Where the span starts.
    pub from: f64,
    /// Where the span ends.
    pub to: f64,
    /// A bound of `|a(t) - b(t)|` for every `t` of the span, every rounding included.
    pub bound: f64,
}

/// Why a distance or a bound cannot be given.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DeviationError {
    /// A curve operation failed (a parameter outside the domain, a degree above the cap).
    Curve(NurbsError),
    /// The curves are on different domains: the distance is of the same parameter.
    Domains {
        /// The first curve's domain.
        a: [f64; 2],
        /// The second curve's domain.
        b: [f64; 2],
    },
    /// As many parameters as points are needed.
    Count {
        /// The parameters given.
        params: usize,
        /// The points given.
        points: usize,
    },
    /// A parameter or point is infinite or NaN.
    NotFinite,
    /// The curve has no points to measure from, or no span of non-zero length.
    Empty,
    /// A rational curve's weight is no longer provably positive after the rounding the bound
    /// counts (its weights are within that rounding of zero), or its weights are too far apart to
    /// be scaled exactly.
    WeightsLost,
    /// The bound overflows the floating range (curves too far apart or too large).
    BoundOverflows,
    /// The floor is the rounding every bound carries whatever the second curve is; a
    /// rational curve's bound divides by the second curve's weights, so it has none.
    RationalFloor,
    /// A step failed through the module's own fault: an index its invariants rule out was
    /// missing. A bug.
    Defect {
        /// The step that failed.
        why: &'static str,
    },
}

impl DeviationError {
    /// What the caller can do about the error (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Curve(e) => e.kind(),
            Self::Domains { .. }
            | Self::Count { .. }
            | Self::NotFinite
            | Self::Empty
            | Self::WeightsLost
            | Self::RationalFloor => ErrorKind::Refused,
            Self::BoundOverflows => ErrorKind::Unsupported,
            Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Curve(e) => e.name(),
            Self::Domains { .. } => "domains",
            Self::Count { .. } => "count",
            Self::NotFinite => "not_finite",
            Self::Empty => "empty",
            Self::WeightsLost => "weights_lost",
            Self::BoundOverflows => "bound_overflows",
            Self::RationalFloor => "rational_floor",
            Self::Defect { .. } => "defect",
        }
    }
}

impl fmt::Display for DeviationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Curve(e) => e.fmt(f),
            Self::Domains { a, b } => write!(
                f,
                "the curves are on different domains: [{}, {}] and [{}, {}]",
                a[0], a[1], b[0], b[1]
            ),
            Self::Count { params, points } => {
                write!(f, "{params} parameters for {points} points")
            }
            Self::NotFinite => f.write_str("a parameter or point is not finite"),
            Self::Empty => f.write_str("a curve with no span of non-zero length"),
            Self::WeightsLost => f.write_str("a weight is within the counted rounding of zero"),
            Self::BoundOverflows => f.write_str("the bound overflows the floating range"),
            Self::RationalFloor => f.write_str("a rational curve has no floor"),
            Self::Defect { why } => f.write_str(why),
        }
    }
}

impl std::error::Error for DeviationError {}

impl From<NurbsError> for DeviationError {
    fn from(e: NurbsError) -> Self {
        Self::Curve(e)
    }
}

type Result<T> = core::result::Result<T, DeviationError>;

const fn defect(why: &'static str) -> DeviationError {
    DeviationError::Defect { why }
}

/// A bound `d` with `|a(t) - b(t)| <= d` at every parameter `t` of the curves' common domain,
/// every rounding of computing it included: the largest of [`distance_by_span`]'s bounds. A
/// curve and itself, with a knot inserted or its degree raised, are within rounding.
///
/// # Errors
///
/// [`DeviationError::Domains`] for curves on different domains;
/// [`DeviationError::BoundOverflows`]; [`DeviationError::WeightsLost`] (rational).
pub fn distance<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>) -> Result<f64> {
    distance_by_span(a, b)?
        .iter()
        .map(|s| s.bound)
        .reduce(f64::max)
        .ok_or(DeviationError::Empty)
}

/// [`distance`] span by span: for each common span of the two curves (the union of their
/// breakpoints), in order from the domain's start to its end, each once and without a gap, a
/// bound `d` with `|a(t) - b(t)| <= d` at every parameter `t` of the span. The work is that of
/// the spans (module docs): `O(spans (p^3 + q^2))` for degrees `p` and `q`, plus the knots.
///
/// # Errors
///
/// As [`distance`].
pub fn distance_by_span<const D: usize>(
    a: &NurbsCurve<D>,
    b: &NurbsCurve<D>,
) -> Result<Vec<SpanDistance>> {
    let (da, db) = (domain(a), domain(b));
    if da != db {
        return Err(DeviationError::Domains { a: da, b: db });
    }
    let rational = a.is_rational() || b.is_rational();
    let origin = a.points().first().copied().ok_or(DeviationError::Empty)?;
    let (na, nb) = (
        Net::new(a, origin, rational)?,
        Net::new(b, origin, rational)?,
    );
    let size = na.size.max(nb.size);
    let spans = common_spans(a, b, da, da)?;
    if rational {
        rational_spans(&na, &nb, size, &spans)
    } else {
        polynomial_spans::<D>(&na, &nb, size, &spans)
    }
}

/// A homogeneous point and its weight.
type Row<const D: usize> = ([f64; D], f64);

/// The homogeneous points of a curve's span `k`, with their weights (1 for a polynomial curve).
/// `None` where a weight is no normal number.
fn rows_of_span<const D: usize>(c: &NurbsCurve<D>, k: usize) -> Option<Vec<Row<D>>> {
    let over = k.checked_sub(c.degree())?..k + 1;
    let points = c.weighted_points().unwrap_or_else(|| c.points());
    let points = points.get(over.clone())?;
    let weights = match c.weights() {
        Some(w) => w.get(over)?.to_vec(),
        None => vec![1.0; points.len()],
    };
    let normal = weights.iter().all(|w| w.is_normal());
    normal.then(|| points.iter().copied().zip(weights).collect())
}

/// `(a - b) / length`, the factor of a combination, for `a` not below `b`: 0 only where the two are
/// equal. `None` where it is no normal number: a factor that went to 0, or lost digits, before it met a
/// large weight would be a wrong share of the point, and nothing after it would tell.
fn share(a: f64, b: f64, length: f64) -> Option<f64> {
    if a == b {
        return Some(0.0);
    }
    let part = (a - b) / length;
    (length.is_finite() && part.is_normal() && part > 0.0).then_some(part)
}

/// `x a + y b`, of the weight too, for factors that are 0 or normal. `None` where the weight is no
/// normal number or a coordinate is not finite. What a product loses below the normal numbers is then
/// at most half the least number there is, a rounding of the sum's weight.
fn mixed<const D: usize>(x: f64, (a, wa): Row<D>, y: f64, (b, wb): Row<D>) -> Option<Row<D>> {
    let mut out = a;
    for (p, q) in out.iter_mut().zip(b) {
        *p = x * *p + y * q;
    }
    let weight = x * wa + y * wb;
    (weight.is_normal() && out.iter().all(|p| p.is_finite())).then_some((out, weight))
}

/// The Bezier points over `[s, e]` of the curve piece whose span's `rows` these are, `first` the
/// index of their first. Both factors of a combination come from their own knot difference, so each is
/// right to a few roundings of itself, as long as it is a normal number ([`share`]; `None` otherwise).
fn piece_by_weight<const D: usize>(
    knots: &[f64],
    rows: &[Row<D>],
    first: usize,
    [s, e]: [f64; 2],
) -> Option<Vec<Row<D>>> {
    let p = rows.len().checked_sub(1)?;
    let mut out = Vec::with_capacity(p + 1);
    for i in 0..=p {
        let mut buf = rows.to_vec();
        for r in 1..=p {
            let x = if r <= p - i { s } else { e };
            for t in 0..=p - r {
                let j = first + r + t;
                let (lo, hi) = (*knots.get(j)?, *knots.get(j + p + 1 - r)?);
                let (low, high) = (share(hi, x, hi - lo)?, share(x, lo, hi - lo)?);
                let made = mixed(low, *buf.get(t)?, high, *buf.get(t + 1)?)?;
                *buf.get_mut(t)? = made;
            }
        }
        out.push(*buf.first()?);
    }
    Some(out)
}

/// The Bezier points of a piece times the linear function that is `from` at its start and `to` at
/// its end, both normal: one degree more. `None` where a factor or a weight is no normal number.
fn times_linear<const D: usize>(piece: &[Row<D>], from: f64, to: f64) -> Option<Vec<Row<D>>> {
    let m = piece.len();
    let (first, last) = (*piece.first()?, *piece.last()?);
    (0..=m)
        .map(|i| {
            let (x, y) = (
                from * ((m - i) as f64 / m as f64),
                to * (i as f64 / m as f64),
            );
            // 0 only for the factor an end does not have
            if !((i == m || x.is_normal()) && (i == 0 || y.is_normal())) {
                return None;
            }
            let low = piece.get(i).copied().unwrap_or(last);
            let high = match i.checked_sub(1) {
                Some(i) => *piece.get(i)?,
                None => first,
            };
            mixed(x, low, y, high)
        })
        .collect()
}

/// A bound `d` with `|a(t) - b(t)| <= d` at every parameter `t` of `a`'s domain, every rounding
/// included, for two curves whose weights may lie far apart, and where `a`'s may be `b`'s times a
/// positive function that is linear on each common span. `None` where no bound is found: `b` does not
/// cover `a`'s domain, or a factor or weight on the way is no normal number (knots `1e308` apart and a
/// cut a rounding from one of them, say). Curves that differ in their weights by
/// more than such a function get a true bound, but a wide one.
///
/// [`distance`] divides by the least weights of both, and takes its roundings of the largest
/// coordinate: beside a weight of `1e15` it says nothing. Here the homogeneous points are compared
/// one by one, each as a part of its own weight. On a common span let `E` and `We` be `b`'s numerator
/// and weight times a linear function (any positive one: the same curve), raised to the degree of
/// `a`'s `A` and `Wa`. Then `a - b = (A - E + b (We - Wa)) / Wa`, and as the Bezier functions are
/// positive, that is at most the largest `(|A_i - E_i| + |b| |We_i - Wa_i|) / Wa_i`.
///
/// Every number is a sum of products of positive factors with the stored points. Each factor is a
/// normal number, or 0 where two knots are equal, and so is right to a few roundings of itself
/// ([`share`]); each weight on the way is normal. So a number is right to `gamma` of the same sum of
/// the weights times `size`, the largest distance of a control point of the span from the origin. One
/// unit added to `size` covers what a coordinate loses below the normal numbers, which is no more than
/// a rounding of the weight beside it.
///
/// `pay` is asked for the numbers read before they are: for both curves, and again for each span.
///
/// # Errors
///
/// What `pay` answers.
pub fn distance_by_weight<const D: usize, E>(
    a: &NurbsCurve<D>,
    b: &NurbsCurve<D>,
    pay: &mut impl FnMut(usize) -> core::result::Result<(), E>,
) -> core::result::Result<Option<f64>, E> {
    let numbers = |c: &NurbsCurve<D>| c.knots().len() + (D + 1) * c.points().len();
    pay(numbers(a) + numbers(b))?;
    if a == b {
        return Ok(Some(0.0));
    }
    let (da, db) = (domain(a), domain(b));
    if db[0] > da[0] || db[1] < da[1] {
        return Ok(None);
    }
    let Ok(spans) = common_spans(a, b, da, da) else {
        return Ok(None);
    };
    let (pa, pb) = (a.degree(), b.degree());
    let q = pa.max(pb + 1);
    let cube = |p: usize| (p + 1) * (p + 1) * (p + 1);
    let mut most = 0.0_f64;
    for (from, to, ka, kb) in spans {
        pay((D + 1) * (cube(pa) + cube(pb) + (q + 1) * (q + 1)))?;
        let Some(bound) = span_by_weight((a, ka), (b, kb), [from, to], q) else {
            return Ok(None);
        };
        most = most.max(bound);
    }
    Ok(Some(most))
}

/// [`distance_by_weight`] on the common span `over`, in the spans `ka` and `kb` of the curves, the
/// points compared at degree `q`.
fn span_by_weight<const D: usize>(
    (a, ka): (&NurbsCurve<D>, usize),
    (b, kb): (&NurbsCurve<D>, usize),
    over: [f64; 2],
    q: usize,
) -> Option<f64> {
    let (pa, pb) = (a.degree(), b.degree());
    let (ra, rb) = (rows_of_span(a, ka)?, rows_of_span(b, kb)?);
    let mut size = 0.0_f64;
    for (h, w) in ra.iter().chain(&rb) {
        size = size.max(norm_up(h)? / w * (1.0 + gamma(FORM_UNITS)));
    }
    let mut pieces = piece_by_weight(a.knots(), &ra, ka.checked_sub(pa)?, over)?;
    let of = piece_by_weight(b.knots(), &rb, kb.checked_sub(pb)?, over)?;
    let quotient = |x: Option<&Row<D>>, y: Option<&Row<D>>| {
        let rate = x?.1 / y?.1;
        rate.is_normal().then_some(rate)
    };
    let start = quotient(pieces.first(), of.first())?;
    let end = quotient(pieces.last(), of.last())?;
    let mut want = times_linear(&of, start, end)?;
    while want.len() <= q {
        want = times_linear(&want, 1.0, 1.0)?;
    }
    while pieces.len() <= q {
        pieces = times_linear(&pieces, 1.0, 1.0)?;
    }
    let units = pa.max(pb) * LEVEL_UNITS + (q + 1) * ELEVATION_UNITS;
    let lost = (norm_factor::<D>() + 2.0) * gamma(units) * (size + 1.0);
    let mut most = 0.0_f64;
    for ((x, wx), (y, wy)) in pieces.iter().zip(&want) {
        let mut gap = *x;
        for (g, y) in gap.iter_mut().zip(y) {
            *g -= y;
        }
        // each over the weight first: a weight near the least normal number would take the digits of
        // the products with it
        let bound = norm_up(&gap)? / wx + size * ((wx - wy).abs() / wx) + lost * (1.0 + wy / wx);
        if bound.is_nan() {
            return None;
        }
        most = most.max(bound);
    }
    let most = most * (1.0 + gamma(2 * units + FORM_UNITS));
    most.is_finite().then_some(most)
}

/// [`distance`] over `[from, to]` alone: a bound `d` with `|a(t) - b(t)| <= d` at every
/// parameter `t` of `[from, to]`, every rounding included, the largest of
/// [`distance_by_span`]'s bounds for the common spans that meet it (each the same bound). The
/// work is that of those spans, plus a search of the knots: a piece of a long curve is read
/// at its own length, where [`distance`] reads the whole curve (PF34: each edge on a
/// thread's intersection curve, a piece of the whole helix, read it all). The domains may
/// differ: their shared part is read, its ends breaks of both curves (88 `N1c`: an arc of a
/// section against the iso curve of the whole section).
///
/// # Errors
///
/// As [`distance`], but [`DeviationError::Domains`] only for domains that share no length;
/// [`DeviationError::Curve`] for `[from, to]` not inside the shared domain (or not in order).
pub fn distance_within<const D: usize>(
    a: &NurbsCurve<D>,
    b: &NurbsCurve<D>,
    [from, to]: [f64; 2],
) -> Result<f64> {
    let (da, db) = (domain(a), domain(b));
    let shared = [da[0].max(db[0]), da[1].min(db[1])];
    if shared[0] >= shared[1] {
        return Err(DeviationError::Domains { a: da, b: db });
    }
    if !(shared[0] <= from && from <= to && to <= shared[1]) {
        return Err(NurbsError::ParameterOutside {
            parameter: if from < shared[0] || from > to {
                from
            } else {
                to
            },
            domain: shared,
        }
        .into());
    }
    let rational = a.is_rational() || b.is_rational();
    let origin = a.points().first().copied().ok_or(DeviationError::Empty)?;
    let (na, nb) = (
        Net::new(a, origin, rational)?,
        Net::new(b, origin, rational)?,
    );
    let size = na.size.max(nb.size);
    let spans = common_spans(a, b, shared, [from, to])?;
    let by_span = if rational {
        rational_spans(&na, &nb, size, &spans)?
    } else {
        polynomial_spans::<D>(&na, &nb, size, &spans)?
    };
    by_span
        .iter()
        .map(|s| s.bound)
        .reduce(f64::max)
        .ok_or(DeviationError::Empty)
}

/// How far apart two curves on one domain are where they differ by rounding alone, each stored
/// coordinate by its own (row `PF7288`): on every common span the Bezier control points of the two
/// pieces agree, in each coordinate, within `gamma_(12 p)` of twice the largest size *that
/// coordinate* has among the control points the two pieces are read from, once for each piece. A
/// curve far out along `x` lends its `y` and `z` nothing. `None` where some coordinate differs by
/// more. The coordinates are the stored ones, not moved to a frame: homogeneous, with the weight,
/// where either curve is rational, so equal ones are one curve; each curve's are first scaled by
/// the power of two that brings its largest weight into `[1, 2)`, so that no weight is near the
/// bottom of the floating range. Rational curves that differ by another common factor of their
/// homogeneous points are not found the same, nor are curves of two degrees.
///
/// With it `d`, `|a(t) - b(t)| <= d` at every parameter, every rounding included: in each
/// coordinate the largest difference and both pieces' errors, `(dA + |b| dW) / W` of the
/// homogeneous ones for a rational curve (`a - b = (A - B - b (Wa - Wb)) / Wa`). It has the size of
/// the curves' place in it, which [`distance`]'s frame takes out; it has no product of two sizes,
/// as that of rational curves has.
///
/// # Errors
///
/// [`DeviationError::Domains`] for curves on different domains; [`DeviationError::WeightsLost`]
/// (rational; also for weights the scaling is not exact for); [`DeviationError::BoundOverflows`].
pub fn rounding_apart<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>) -> Result<Option<f64>> {
    let (da, db) = (domain(a), domain(b));
    if da != db {
        return Err(DeviationError::Domains { a: da, b: db });
    }
    if a.degree() != b.degree() {
        return Ok(None);
    }
    let rational = a.is_rational() || b.is_rational();
    let (na, nb) = (Net::stored(a, rational)?, Net::stored(b, rational)?);
    let read = 2.0 * level_error(a.degree(), 1.0);
    let grow = 1.0 + gamma(4 * FORM_UNITS);
    let mut most = 0.0_f64;
    for (from, to, ka, kb) in common_spans(a, b, da, da)? {
        let (pa, pb) = (na.piece(ka, from, to)?, nb.piece(kb, from, to)?);
        let (ra, rb) = (na.span_rows(ka)?.1, nb.span_rows(kb)?.1);
        // each coordinate's largest difference with the errors of both, and its largest size
        let mut off = Vec::with_capacity(na.dim);
        for i in 0..na.dim {
            let of = |rows: &[f64]| -> Vec<f64> {
                rows.iter().skip(i).step_by(na.dim).copied().collect()
            };
            let size = [of(ra), of(rb)]
                .concat()
                .into_iter()
                .fold(0.0_f64, |m, x| m.max(x.abs()));
            let gap = of(&pa)
                .into_iter()
                .zip(of(&pb))
                .fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()));
            // the least normal number covers what the combinations lose below the range
            let error = read * size + f64::MIN_POSITIVE;
            let rounding = gap <= error;
            if !rounding {
                return Ok(None);
            }
            off.push(((gap + error) * grow, size));
        }
        let mut apart: Vec<f64> = off.iter().take(D).map(|o| o.0).collect();
        if let Some(&(dw, w)) = off.get(D) {
            let least = least_weight(&pa, na.dim)?.min(least_weight(&pb, nb.dim)?) - read * w;
            if least.is_nan() || least <= 0.0 {
                return Err(DeviationError::WeightsLost);
            }
            for (d, &(_, size)) in apart.iter_mut().zip(&off) {
                *d = (*d + size * (1.0 + read) / least * dw) / least * grow;
            }
        }
        most = most.max(norm_up(&apart).ok_or(DeviationError::BoundOverflows)?);
    }
    finite(most).map(Some)
}

/// The unit direction in which `curve` runs at `t`, read from `side`, and a bound of the sine of
/// the angle to the one its stored data (knots, points, weights, taken as exact) gives (row
/// `PF7288`). `None` where the derivative is 0 or not read, or `t` is outside the domain.
///
/// The derivative is written in differences of the stored points alone, so the bound has the
/// size of those differences and not of the curve's place: `sum_k M_k (P_k - P_{k-1}) / w_k`
/// with `M_k` the basis one degree lower and `w_k` its knots' widths. A rational curve's, times
/// its weight squared, is `sum_k sum_j M_k N_j (D(k, j) - D(k-1, j)) / w_k` on the homogeneous
/// points, `D(a, j) = A_a W_j - W_a A_j`, each `D` from exact products ([`cross`]). Every `M`,
/// `N` and width is positive, so each term keeps its relative accuracy and only the terms'
/// cancelling against each other counts: where they cancel to their rounding the bound is large.
///
/// That accuracy holds inside the normal range alone, and a later division by a small width
/// magnifies what an earlier product lost below it. So the homogeneous points and weights are
/// first scaled by the one power of two that brings the largest weight into `[1, 2)`
/// ([`weights_near_one`]), which moves no point, and a product or quotient outside the normal
/// range, but for one that is 0 by a factor, leaves the direction not read.
#[must_use]
pub fn heading<const D: usize>(
    curve: &NurbsCurve<D>,
    t: f64,
    side: Approach,
) -> Option<([f64; D], f64)> {
    let (kv, p) = (curve.knot_vector(), curve.degree());
    let scaled = Scaled::of(curve)?;
    let (knots, points) = (curve.knots(), &*scaled.points);
    let span = kv.span(t, side).ok()?;
    let inside = *knots.get(span)? <= t && t <= *knots.get(span + 1)?;
    if !inside {
        return None;
    }
    let lower = basis_values(knots, span, p.checked_sub(1)?, t)?;
    let whole = basis_values(knots, span, p, t)?;
    let first = span - p;
    let mut sum = [0.0_f64; D];
    // the terms' sizes, and the errors of the differences beyond their relative ones
    let mut size = [0.0_f64; D];
    let mut lost = [0.0_f64; D];
    for (k, m) in (first + 1..).zip(&lower) {
        let c = in_range(m / (knots.get(k + p)? - knots.get(k)?), *m == 0.0)?;
        let (at, before) = (points.get(k)?, points.get(k - 1)?);
        let Some(w) = &scaled.weights else {
            for i in 0..D {
                let d = times(c, at.get(i)? - before.get(i)?)?;
                *sum.get_mut(i)? += d;
                *size.get_mut(i)? += d.abs();
            }
            continue;
        };
        for (j, n) in (first..).zip(&whole) {
            let (pj, wj, f) = (points.get(j)?, *w.get(j)?, times(c, *n)?);
            for i in 0..D {
                let x = *pj.get(i)?;
                let (hi, e1) = cross(*at.get(i)?, wj, *w.get(k)?, x)?;
                let (lo, e0) = cross(*before.get(i)?, wj, *w.get(k - 1)?, x)?;
                *sum.get_mut(i)? += times(f, hi - lo)?;
                *size.get_mut(i)? += times(f, hi.abs() + lo.abs())?;
                *lost.get_mut(i)? += times(f, e1 + e0)?;
            }
        }
    }
    // each term: its basis values ([`BASIS_UNITS`] a degree each), the width, the quotient, two
    // products and the differences (a `cross` to `gamma_4`); then the sum over all the terms
    let units = 2 * BASIS_UNITS * p + (p + 1) * (p + 1) + 4 * FORM_UNITS;
    let mut off = [0.0_f64; D];
    // the least normal number covers what this last product loses below the range
    for ((o, s), l) in off.iter_mut().zip(size).zip(lost) {
        *o = (gamma(units) * s + l) * (1.0 + gamma(2 * units)) + f64::MIN_POSITIVE;
    }
    let speed = norm_up(&sum)?;
    let sine = norm_up(&off)? / speed * (1.0 + gamma(4 * FORM_UNITS + D)) + gamma(FORM_UNITS + D);
    let unit = sum.map(|x| x / speed);
    (speed > 0.0 && sine.is_finite() && unit.iter().all(|x| x.is_finite())).then_some((unit, sine))
}

/// `gamma` terms per degree of a basis value: two differences, a quotient, a product and a sum.
const BASIS_UNITS: usize = 6;

/// The `degree + 1` basis functions of `degree` on `span` that are not 0 at `t`, inside the
/// span: the pin's recurrence (Piegl and Tiller, A2.2), every term of it at least 0. `None`
/// where a term leaves the normal range ([`in_range`]).
fn basis_values(knots: &[f64], span: usize, degree: usize, t: f64) -> Option<Vec<f64>> {
    let mut n = vec![1.0_f64];
    for d in 1..=degree {
        let mut next = vec![0.0_f64; d + 1];
        for (r, v) in n.iter().enumerate() {
            let (lo, hi) = (*knots.get(span + r + 1 - d)?, *knots.get(span + r + 1)?);
            let part = in_range(v / (hi - lo), *v == 0.0)?;
            *next.get_mut(r)? += times(hi - t, part)?;
            *next.get_mut(r + 1)? += times(t - lo, part)?;
        }
        n = next;
    }
    Some(n)
}

/// `x`, a computed product or quotient, where it is within one rounding of the exact one: a
/// normal number, or 0 where a factor is (`zero`). `None` for one that lost digits below the
/// normal range or overflowed.
fn in_range(x: f64, zero: bool) -> Option<f64> {
    (x.is_normal() || (zero && x == 0.0)).then_some(x)
}

/// `a b` within one rounding ([`in_range`]).
fn times(a: f64, b: f64) -> Option<f64> {
    in_range(a * b, a == 0.0 || b == 0.0)
}

/// The least size of a product whose rounding error is a double too, so that [`two_prod`] is
/// exact, and with room for that error's own rounding.
const EXACT_PRODUCT: f64 = f64::MIN_POSITIVE / (UNIT * UNIT);

/// `a w - v b` from the exact products, and a bound of its error beyond `gamma_4` of itself.
/// `None` where a product is not exact with its error ([`EXACT_PRODUCT`]).
fn cross(a: f64, w: f64, v: f64, b: f64) -> Option<(f64, f64)> {
    let exact = |x: f64, y: f64| {
        let (p, e) = two_prod(x, y);
        let held = x == 0.0 || y == 0.0 || (p.is_finite() && p.abs() >= EXACT_PRODUCT);
        held.then_some((p, e))
    };
    let ((p, ep), (q, eq)) = (exact(a, w)?, exact(v, b)?);
    let (s, es) = two_sum(p, -q);
    // the three small parts are each at most a rounding of the products
    Some((
        s + (es + (ep - eq)),
        16.0 * UNIT * UNIT * (p.abs() + q.abs()),
    ))
}

/// A curve's stored points as its evaluation reads them: a polynomial curve's as they are, a
/// rational one's homogeneous points and weights, all multiplied by the power of two that
/// brings the largest weight into `[1, 2)`, which moves no point of the curve.
struct Scaled<'a, const D: usize> {
    points: Cow<'a, [[f64; D]]>,
    weights: Option<Cow<'a, [f64]>>,
}

impl<'a, const D: usize> Scaled<'a, D> {
    /// `None` where the scaling is not exact, or a stored homogeneous point lost digits below the
    /// normal range.
    fn of(c: &'a NurbsCurve<D>) -> Option<Self> {
        let (Some(stored), Some(w)) = (c.weighted_points(), c.weights()) else {
            return Some(Self {
                points: Cow::Borrowed(c.points()),
                weights: None,
            });
        };
        let weights = weights_near_one(w)?;
        // the power of two, exactly
        let k = weights.first()? / w.first()?;
        // a homogeneous coordinate below the normal range is no longer its point times its weight
        let mut stored_points = stored.iter().flatten().zip(c.points().iter().flatten());
        if !stored_points.all(|(x, p)| in_range(*x, *p == 0.0).is_some()) {
            return None;
        }
        let points = if k == 1.0 {
            Cow::Borrowed(stored)
        } else {
            let scaled: Vec<[f64; D]> = stored.iter().map(|p| p.map(|x| x * k)).collect();
            let mut pairs = stored.iter().flatten().zip(scaled.iter().flatten());
            if !pairs.all(|(x, y)| y.is_finite() && y / k == *x) {
                return None;
            }
            Cow::Owned(scaled)
        };
        Some(Self {
            points,
            weights: Some(weights),
        })
    }
}

/// A number that no bound of [`distance`] for `a` and another (polynomial) curve, and no
/// span's bound of [`distance_by_span`], is below, `a` being the first of the two: the
/// rounding the bounds count on `a`'s own size. A caller refining a curve towards a tolerance
/// below it can stop, since no refinement brings a span's bound within it.
///
/// The bound is `(g + e) (1 + gamma_2)` with `g` the largest difference of control points,
/// not negative, and `e` the sum of the two curves' errors times `ceil(sqrt(D))`. The floor
/// forms `e` from `a`'s own size and the least degree for the other curve (the errors are
/// not below that, whatever it is), by the operations the bounds are formed by on numbers that
/// are never larger: each rounds monotonically, so no bound is below it, to the bit.
///
/// # Errors
///
/// [`DeviationError::RationalFloor`] for a rational curve.
pub fn distance_floor<const D: usize>(a: &NurbsCurve<D>) -> Result<f64> {
    if a.is_rational() {
        return Err(DeviationError::RationalFloor);
    }
    let origin = a.points().first().copied().ok_or(DeviationError::Empty)?;
    let net = Net::polynomial(a, origin);
    let ea = piece_error(a.degree(), a.degree(), net.size);
    let eb = piece_error(1, 1, net.size);
    let err = norm_factor::<D>() * (ea + eb);
    Ok(err * (1.0 + gamma(FORM_UNITS / 2)))
}

/// A bound `d` with `|c(u_k) - q_k| <= d` for every point `q_k` of `points` and its parameter
/// `u_k` of `params`, every rounding of computing it included (module docs): how far the
/// curve fitted through the points misses them.
///
/// # Errors
///
/// [`DeviationError::Count`] for other counts, [`DeviationError::NotFinite`] for a number not
/// finite, [`DeviationError::Curve`] for a parameter outside the domain,
/// [`DeviationError::BoundOverflows`], [`DeviationError::WeightsLost`] (rational).
pub fn interpolation_bound<const D: usize>(
    c: &NurbsCurve<D>,
    params: &[f64],
    points: &[[f64; D]],
) -> Result<f64> {
    if params.len() != points.len() {
        return Err(DeviationError::Count {
            params: params.len(),
            points: points.len(),
        });
    }
    if !params.iter().all(|u| u.is_finite()) || !points.iter().flatten().all(|x| x.is_finite()) {
        return Err(DeviationError::NotFinite);
    }
    let rational = c.is_rational();
    let net = Net::new(c, [0.0; D], rational)?;
    let p = c.degree();
    let eval_err = level_error(p, net.size) + net.moved;
    // the affine error of a rational point: the division by a weight at least `lo`
    let affine_err = if rational {
        let least = net.least_weight()?;
        let lo = least - eval_err;
        if lo <= 0.0 || lo.is_nan() {
            return Err(DeviationError::WeightsLost);
        }
        let reach = net.reach;
        (eval_err * (1.0 + reach) / lo + gamma(2) * reach) * (1.0 + gamma(FORM_UNITS))
    } else {
        eval_err
    };
    let (lo_knot, hi_knot) = (c.domain().min(), c.domain().max());
    let mut largest = 0.0_f64;
    for (&u, q) in params.iter().zip(points) {
        if !(lo_knot..=hi_knot).contains(&u) {
            return Err(NurbsError::ParameterOutside {
                parameter: u,
                domain: [lo_knot, hi_knot],
            }
            .into());
        }
        let k = span_at(c.knots(), p, net.len(), u);
        let row = net.point_at(k, u)?;
        let w = if rational {
            *row.last().ok_or(defect("a homogeneous row has a weight"))?
        } else {
            1.0
        };
        let mut diff = [0.0_f64; D];
        for ((d, x), y) in diff.iter_mut().zip(&row).zip(q) {
            let at = if rational { x / w } else { *x };
            *d = at - y;
        }
        let d = norm_up(&diff).ok_or(DeviationError::BoundOverflows)?;
        largest = largest.max(d);
    }
    let bound = (largest + norm_factor::<D>() * affine_err) * (1.0 + gamma(2));
    finite(bound)
}

/// A curve's control points as the blossom reads them: rows of `D` coordinates (a
/// polynomial curve) or `D + 1` (a rational curve: `H - w origin` and `w`), the knots and
/// the degree.
struct Net<'a> {
    knots: &'a [f64],
    degree: usize,
    /// The rows in order, `dim` coordinates each, in one buffer (`BO40b`: a row each was an
    /// allocation per control point of a long source on every round of a refit).
    coords: Vec<f64>,
    /// The coordinates of a row: `D`, or `D + 1` with the weight.
    dim: usize,
    /// The largest absolute coordinate of the rows, weights included.
    size: f64,
    /// The largest weight, at most 2 once scaled; 0 for rows of `D`.
    weight: f64,
    /// The largest absolute coordinate of the affine points; for a rational curve only with the
    /// frame at the origin (the points' own rounding is of their place).
    reach: f64,
    /// What a homogeneous coordinate may be off by from the move into the frame; 0 for rows of
    /// `D`, whose move is counted by [`FRAME_UNITS`].
    moved: f64,
}

impl<'a> Net<'a> {
    fn new<const D: usize>(
        c: &'a NurbsCurve<D>,
        origin: [f64; D],
        homogeneous: bool,
    ) -> Result<Self> {
        if homogeneous {
            Self::homogeneous(c, origin)
        } else {
            Ok(Self::polynomial(c, origin))
        }
    }

    /// The stored coordinates of `c`, not moved: its points, or its homogeneous points with
    /// their weights where `homogeneous`, scaled together ([`Scaled`]). For [`rounding_apart`],
    /// which reads no size or weight here.
    fn stored<const D: usize>(c: &'a NurbsCurve<D>, homogeneous: bool) -> Result<Self> {
        let scaled = Scaled::of(c).ok_or(DeviationError::WeightsLost)?;
        let mut coords = Vec::with_capacity(scaled.points.len() * (D + 1));
        for (i, row) in scaled.points.iter().enumerate() {
            coords.extend_from_slice(row);
            if homogeneous {
                let w = scaled.weights.as_ref().and_then(|w| w.get(i));
                coords.push(w.copied().unwrap_or(1.0));
            }
        }
        Ok(Self {
            knots: c.knots(),
            degree: c.degree(),
            coords,
            dim: D + usize::from(homogeneous),
            size: 0.0,
            weight: 0.0,
            reach: 0.0,
            moved: 0.0,
        })
    }

    /// The points of `c`, moved.
    fn polynomial<const D: usize>(c: &'a NurbsCurve<D>, origin: [f64; D]) -> Self {
        let mut size = 0.0_f64;
        let mut coords = Vec::with_capacity(c.points().len() * D);
        for p in c.points() {
            for (x, o) in p.iter().zip(&origin) {
                let moved = x - o;
                size = size.max(moved.abs());
                coords.push(moved);
            }
        }
        Self {
            knots: c.knots(),
            degree: c.degree(),
            coords,
            dim: D,
            size,
            weight: 0.0,
            reach: size,
            moved: 0.0,
        }
    }

    /// The stored homogeneous points of `c` (a polynomial curve's points, weighted 1), scaled by
    /// a power of two and moved, with the weights (module docs).
    fn homogeneous<const D: usize>(c: &'a NurbsCurve<D>, origin: [f64; D]) -> Result<Self> {
        let weighted = c.weighted_points().unwrap_or_else(|| c.points());
        let weights = c.weights();
        // the power of two, exactly: a quotient of a weight's scaled and stored numbers
        let k = match weights {
            None => 1.0,
            Some(w) => {
                let near = weights_near_one(w).ok_or(DeviationError::WeightsLost)?;
                match (near.first(), w.first()) {
                    (Some(n), Some(w)) => n / w,
                    _ => return Err(defect("a rational curve has a weight")),
                }
            }
        };
        let mut size = 0.0_f64;
        let mut weight = 0.0_f64;
        let mut reach = 0.0_f64;
        // the largest sum of the sizes of what the two roundings of a coordinate left
        let mut rounded = 0.0_f64;
        let mut finite = true;
        let mut coords = Vec::with_capacity(weighted.len() * (D + 1));
        for (i, (h, p)) in weighted.iter().zip(c.points()).enumerate() {
            let w = k * weights.and_then(|ws| ws.get(i)).copied().unwrap_or(1.0);
            for ((x, y), &o) in h.iter().zip(p).zip(&origin) {
                // x - w o = (x - m) - e = (d + t) - e, each pair exact
                let (m, e) = two_prod(w, o);
                let (d, t) = two_sum(k * x, -m);
                let low = t - e;
                let coord = d + low;
                finite &= coord.is_finite() && low.is_finite();
                rounded = rounded.max(low.abs() + coord.abs());
                reach = reach.max((y - o).abs());
                size = size.max(coord.abs());
                coords.push(coord);
            }
            size = size.max(w);
            weight = weight.max(w);
            coords.push(w);
        }
        // the least normal number covers a scaling or product that rounds below the range
        let moved = UNIT * rounded * (1.0 + gamma(4)) + f64::MIN_POSITIVE;
        if !(finite && moved.is_finite()) {
            return Err(DeviationError::BoundOverflows);
        }
        Ok(Self {
            knots: c.knots(),
            degree: c.degree(),
            coords,
            dim: D + 1,
            size,
            weight,
            // the points are the quotients of the homogeneous points and weights, or the
            // homogeneous points their products, within one rounding
            reach: reach * (1.0 + gamma(3)),
            moved,
        })
    }

    /// How many rows (control points) the net holds.
    fn len(&self) -> usize {
        self.coords.len().checked_div(self.dim).unwrap_or(0)
    }

    fn least_weight(&self) -> Result<f64> {
        least_weight(&self.coords, self.dim)
    }

    /// The Bezier control points of the piece over `[s, e]`, inside the span `k`.
    /// Point i has p-i copies of s followed by i copies of e. Take the common
    /// s levels only once. The live prefix of the output holds each e triangle
    /// in turn, leaving the points already written to its right untouched.
    fn piece(&self, k: usize, s: f64, e: f64) -> Result<Vec<f64>> {
        let p = self.degree;
        let dim = self.dim;
        let (first, rows) = self.span_rows(k)?;
        let mut left = rows.to_vec();
        let mut out = rows.to_vec();
        for r in 0..p {
            let i = p - r;
            for level in r + 1..=p {
                self.mix(first, level, e, &mut out)?;
            }
            out.copy_within(..dim, i * dim);
            self.mix(first, r + 1, s, &mut left)?;
            // The next point starts from the i remaining rows after r+1 copies of s.
            let live = i * dim;
            let (Some(dst), Some(src)) = (out.get_mut(..live), left.get(..live)) else {
                return Err(defect("a live prefix fits the span"));
            };
            dst.copy_from_slice(src);
        }
        Ok(out)
    }

    /// The curve's (homogeneous) point at `u`, inside the span `k`.
    fn point_at(&self, k: usize, u: f64) -> Result<Vec<f64>> {
        let (first, rows) = self.span_rows(k)?;
        let mut buf = rows.to_vec();
        for r in 1..=self.degree {
            self.mix(first, r, u, &mut buf)?;
        }
        buf.truncate(self.dim);
        Ok(buf)
    }

    fn span_rows(&self, k: usize) -> Result<(usize, &[f64])> {
        if self.degree > MAX_DEGREE {
            return Err(defect("a curve's degree is at most MAX_DEGREE"));
        }
        let first = k.checked_sub(self.degree).ok_or(defect(
            "a span of a curve has its degree of points before it",
        ))?;
        let rows = self
            .coords
            .get(first * self.dim..(k + 1) * self.dim)
            .ok_or(defect("a span's points are inside the net"))?;
        Ok((first, rows))
    }

    /// Level r of de Boor's recurrence overwrites row t with the mix of rows
    /// t and t+1, which this level has not touched yet.
    fn mix(&self, first: usize, r: usize, x: f64, buf: &mut [f64]) -> Result<()> {
        let (p, dim) = (self.degree, self.dim);
        let knot = |i: usize| {
            self.knots
                .get(i)
                .copied()
                .ok_or(defect("a span's knots are inside the knot vector"))
        };
        for t in 0..p + 1 - r {
            let j = first + r + t;
            let (lo, hi) = (knot(j)?, knot(j + p + 1 - r)?);
            if hi <= lo {
                return Err(defect("a span of non-zero length has distinct end knots"));
            }
            // past the floating range a finite numerator over it is 0, not the factor
            let length = hi - lo;
            if !length.is_finite() {
                return Err(DeviationError::BoundOverflows);
            }
            let alpha = ((x - lo) / length).clamp(0.0, 1.0);
            let mid = ((t + 1) * dim).min(buf.len());
            let (lower, upper) = buf.split_at_mut(mid);
            let (Some(head), Some(next)) = (lower.get_mut(t * dim..), upper.get(..dim)) else {
                return Err(defect("a window holds two points"));
            };
            for (a, &b) in head.iter_mut().zip(next) {
                *a = (1.0 - alpha) * *a + alpha * b;
            }
        }
        Ok(())
    }
}

/// The domain's two ends.
fn domain<const D: usize>(c: &NurbsCurve<D>) -> [f64; 2] {
    [c.domain().min(), c.domain().max()]
}

/// The span index of `u` of a curve with `n_points` points: `knots[k] <= u < knots[k + 1]`,
/// the last non-empty span at the domain's end.
fn span_at(knots: &[f64], degree: usize, n_points: usize, u: f64) -> usize {
    let above = knots.partition_point(|&x| x <= u);
    above
        .saturating_sub(1)
        .clamp(degree, n_points.saturating_sub(1))
}

/// The common spans `(from, to, span of a, span of b)`: the breakpoints of both curves
/// inside the domain, once each, in order.
fn common_spans<const D: usize>(
    a: &NurbsCurve<D>,
    b: &NurbsCurve<D>,
    [lo, hi]: [f64; 2],
    [from, to]: [f64; 2],
) -> Result<Vec<(f64, f64, usize, usize)>> {
    // Each curve's knots from its last at or before `from` to its first at or after `to`
    // (all of them for the whole domain). Between the later of the two first ones and the
    // earlier of the two last ones (`start`, `end`) they are every break there: the common
    // spans meeting `[from, to]` are the windows inside.
    fn near(k: &[f64], from: f64, to: f64) -> &[f64] {
        let s = k.partition_point(|&u| u <= from).saturating_sub(1);
        let e = k
            .partition_point(|&u| u < to)
            .saturating_add(1)
            .min(k.len());
        k.get(s..e).unwrap_or(&[])
    }
    let (ka, kb) = (near(a.knots(), from, to), near(b.knots(), from, to));
    let first = |k: &[f64]| k.first().map_or(lo, |&u| u.max(lo));
    let last = |k: &[f64]| k.last().map_or(hi, |&u| u.min(hi));
    let (start, end) = (first(ka).max(first(kb)), last(ka).min(last(kb)));
    let mut breaks: Vec<f64> = ka
        .iter()
        .chain(kb)
        .copied()
        .filter(|&u| u > lo && u < hi)
        .collect();
    breaks.push(lo);
    breaks.push(hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let spans: Vec<_> = breaks
        .windows(2)
        .filter_map(|w| Some((*w.first()?, *w.get(1)?)))
        .filter(|&(s, e)| s >= start && e <= end)
        .map(|(s, e)| {
            (
                s,
                e,
                span_at(a.knots(), a.degree(), a.points().len(), s),
                span_at(b.knots(), b.degree(), b.points().len(), s),
            )
        })
        .collect();
    if spans.is_empty() {
        return Err(DeviationError::Empty);
    }
    Ok(spans)
}

/// `ceil(sqrt(D))`: a vector of `D` coordinates each off by `e` is off by at most this times
/// `e` (two for the plane and for space, as the pin counts).
fn norm_factor<const D: usize>() -> f64 {
    (D as f64).sqrt().ceil()
}

/// Every coordinate error of a Bezier control point read from a net of size `size` by the
/// blossom: `gamma_(12 p)` of `2 size`.
fn level_error(degree: usize, size: f64) -> f64 {
    gamma(degree.saturating_mul(LEVEL_UNITS)) * 2.0 * size
}

/// The error of a coordinate of a polynomial piece of degree `degree` raised to `target`,
/// moved into the frame: the blossom's, the elevation's and the frame's.
fn piece_error(degree: usize, target: usize, size: f64) -> f64 {
    let mut err = level_error(degree, size);
    if target > degree {
        err += gamma(target.saturating_mul(ELEVATION_UNITS)) * (size + err);
    }
    err + gamma(FRAME_UNITS) * size
}

fn finite(bound: f64) -> Result<f64> {
    if bound.is_finite() {
        Ok(bound)
    } else {
        Err(DeviationError::BoundOverflows)
    }
}

fn polynomial_spans<const D: usize>(
    a: &Net<'_>,
    b: &Net<'_>,
    size: f64,
    spans: &[(f64, f64, usize, usize)],
) -> Result<Vec<SpanDistance>> {
    let q = a.degree.max(b.degree);
    let err =
        norm_factor::<D>() * (piece_error(a.degree, q, size) + piece_error(b.degree, q, size));
    let grow = 1.0 + gamma(FORM_UNITS / 2);
    let mut out = Vec::with_capacity(spans.len());
    for &(from, to, ka, kb) in spans {
        let pa = raised::<D>(a.piece(ka, from, to)?, q)?;
        let pb = raised::<D>(b.piece(kb, from, to)?, q)?;
        let mut gap = 0.0_f64;
        for (x, y) in pa.as_chunks::<D>().0.iter().zip(pb.as_chunks::<D>().0) {
            let mut diff = [0.0_f64; D];
            for ((d, u), v) in diff.iter_mut().zip(x).zip(y) {
                *d = u - v;
            }
            gap = gap.max(norm_up(&diff).ok_or(DeviationError::BoundOverflows)?);
        }
        let bound = finite((gap + err) * grow)?;
        out.push(SpanDistance { from, to, bound });
    }
    Ok(out)
}

/// A Bezier piece's points (rows of `D` in one buffer) raised to degree `q` (the points as
/// they are for `q` its degree).
fn raised<const D: usize>(piece: Vec<f64>, q: usize) -> Result<Vec<f64>> {
    let p = (piece.len() / D.max(1)).saturating_sub(1);
    if q == p {
        return Ok(piece);
    }
    let arrays = piece.as_chunks::<D>().0;
    Ok(bezier::elevate(arrays, q - p)?
        .into_iter()
        .flatten()
        .collect())
}

/// `C(n, k)` exactly, `n` at most twice [`MAX_DEGREE`].
fn binomial(n: usize, k: usize) -> u128 {
    let k = k.min(n.saturating_sub(k));
    let mut c: u128 = 1;
    for i in 1..=k {
        c = c * (n - k + i) as u128 / i as u128;
    }
    c
}

fn rational_spans(
    a: &Net<'_>,
    b: &Net<'_>,
    size: f64,
    spans: &[(f64, f64, usize, usize)],
) -> Result<Vec<SpanDistance>> {
    // every homogeneous coordinate carries `e` (the blossom's and the move's, which passes through
    // convex combinations no larger)
    let ea = (level_error(a.degree, size) + a.moved) * (1.0 + gamma(FORM_UNITS));
    let eb = (level_error(b.degree, size) + b.moved) * (1.0 + gamma(FORM_UNITS));
    let e = ea.max(eb);
    // a weight is scaled exactly and not moved: it carries the blossom's error alone, of its own
    // size (at most 2), not of the curves' (a product of the two is no larger than `s w`)
    let weight = a.weight.max(b.weight);
    let ew = level_error(a.degree.max(b.degree), weight) * (1.0 + gamma(FORM_UNITS));
    // a computed or exact coordinate is at most `s`, a weight at most `w`
    let s = size * (1.0 + gamma(FRAME_UNITS)) + e;
    let w = weight * (1.0 + gamma(FRAME_UNITS)) + ew;
    let (pa, pb) = (a.degree, b.degree);
    let terms = pa.min(pb) + 1;
    // the exact numerator's control points from the computed nets' (each product off by
    // `s ew + w e`, two of them), and the rounding of the products, sums and coefficients, whose
    // terms are each at most `2 s w` and whose coefficients sum to one
    let numerator_err = 2.0 * (s * ew + w * e)
        + 2.0 * s * w * gamma(terms + NUMERATOR_UNITS) * (1.0 + gamma(FORM_UNITS));
    let dims = a.dim;
    let factor = ((dims.saturating_sub(1)) as f64).sqrt();
    let mut out = Vec::with_capacity(spans.len());
    let mut n = vec![0.0_f64; dims.saturating_sub(1)];
    for &(from, to, ka, kb) in spans {
        let xa = a.piece(ka, from, to)?;
        let xb = b.piece(kb, from, to)?;
        let lo_a = least_weight(&xa, dims)? - ew;
        let lo_b = least_weight(&xb, dims)? - ew;
        if lo_a.is_nan() || lo_b.is_nan() || lo_a <= 0.0 || lo_b <= 0.0 {
            return Err(DeviationError::WeightsLost);
        }
        let mut largest = 0.0_f64;
        for k in 0..=(pa + pb) {
            n.fill(0.0);
            let den = binomial(pa + pb, k) as f64;
            for (i, ai) in xa.chunks_exact(dims).enumerate().take(k + 1) {
                let Some(j) = k.checked_sub(i) else { continue };
                let Some(bj) = xb.chunks_exact(dims).nth(j) else {
                    continue;
                };
                let coef = (binomial(pa, i) * binomial(pb, j)) as f64 / den;
                let (wa, wb) = (last(ai)?, last(bj)?);
                for ((acc, &x), &y) in n.iter_mut().zip(ai).zip(bj) {
                    *acc += coef * (x * wb - y * wa);
                }
            }
            largest = largest.max(norm_up(&n).ok_or(DeviationError::BoundOverflows)?);
        }
        let numerator = (largest + factor.ceil() * numerator_err) * (1.0 + gamma(FORM_UNITS));
        let denominator = lo_a * lo_b * (1.0 - gamma(FORM_UNITS));
        let bound = finite(numerator / denominator * (1.0 + gamma(FORM_UNITS)))?;
        out.push(SpanDistance { from, to, bound });
    }
    Ok(out)
}

fn last(row: &[f64]) -> Result<f64> {
    row.last().copied().ok_or(defect("a row has a weight"))
}

/// The least weight (each row's last coordinate) of rows of `dim` in one buffer.
fn least_weight(rows: &[f64], dim: usize) -> Result<f64> {
    if dim == 0 {
        return Err(DeviationError::Empty);
    }
    rows.chunks_exact(dim)
        .filter_map(|r| r.last().copied())
        .reduce(f64::min)
        .ok_or(DeviationError::Empty)
}

/// An upper bound of the length of the vector `v`, every rounding included and nothing lost to
/// underflow: the components are divided by the largest before they are squared (each
/// quotient rounds by `gamma_1`, the squares, sums and root by `gamma_5`, the product by
/// `gamma_1`, the subtractions that formed them by `gamma_1`: `gamma_8` in all), and the
/// smallest subnormals a product with a subnormal largest can lose are added back. `None` for
/// a vector that overflows.
pub fn norm_up(v: &[f64]) -> Option<f64> {
    let s = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if !s.is_finite() {
        return None;
    }
    if s == 0.0 {
        return Some(0.0);
    }
    let sum: f64 = v.iter().map(|x| (x / s) * (x / s)).sum();
    let bound = s * sum.sqrt() * (1.0 + gamma(8 + v.len())) + 4.0 * f64::from_bits(1);
    bound.is_finite().then_some(bound)
}

#[cfg(test)]
mod tests;
