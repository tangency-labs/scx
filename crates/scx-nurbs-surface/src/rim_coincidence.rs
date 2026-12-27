// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/rim_coincidence.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: the pin's own outward `Interval` is `scx_num::interval::Ivl` and its one-ulp
// operations; curves are `NurbsCurve<3>`; its `&mut usize` work is a `Budget`; refusals are
// `RimError`; span controls are owned vectors combined by `blend`, not indexed closures.
//! A certified bound of the largest distance between two rational rims on one common unit
//! parameter: a rim restricted from one surface ([`crate::parameter_line`]) against the same
//! rim restricted from another, or against a curve of its own.
//!
//! Both rims are cut at every break of either, each piece restricted to the overlap by de
//! Casteljau's algorithm, and the difference `(X_a W_b - X_b W_a) / (W_a W_b)` formed as one
//! Bernstein polynomial over the overlap. With the product weights positive, every point of the
//! difference is a convex combination of the projected controls, so the largest projected
//! control bounds the distance (Farouki and Rajan 1987). Where it is above the tolerance the
//! piece is halved, at most [`MAX_DEPTH`] times. Every operation is in outward-rounded interval
//! arithmetic ([`Ivl`]'s one-ulp operations), the knot insertion of a curve of its own
//! included, so the bound holds for the exact curves.
//!
//! | solidcore at the pin (`geom::rim_coincidence`) | here |
//! |---|---|
//! | `Curve { degree, knots, ctrl }` views of homogeneous controls | [`Piece`]s of [`NurbsCurve<3>`], read homogeneous |
//! | its own interval type, widened one ulp per operation | [`Ivl`]'s `*_ulp` operations, the same widening (exact zeros and ones kept) |
//! | `&mut usize` work, `NurbsFailure::Storage` | [`Budget`], [`RimError::Exhausted`] |
//! | `NurbsFailure::Input` | [`RimError::Invalid`] |

use core::fmt;

use scx_algo::bernstein::binomial;
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_nurbs::NurbsCurve;

use crate::parameter_line::homogeneous_points;

/// The most pieces a rim may have (the pin's `MAX_PIECES`).
pub const MAX_PIECES: usize = 512;
/// The highest degree a proof takes (the pin's `PROOF_MAX_DEGREE`).
pub const PROOF_MAX_DEGREE: usize = 16;
/// The most halvings of one overlap (the pin's `MAX_DEPTH`).
pub const MAX_DEPTH: usize = 12;

/// One piece of a fitted rim: the part `range` of the common unit parameter, and on it a
/// packed Bézier curve on `[0, 1]` (every interior knot of multiplicity the degree), as
/// [`crate::parameter_line::extract`] gives it.
pub type Piece<'a> = ([f64; 2], &'a NurbsCurve<3>);

/// Why a rim gap cannot be bounded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RimError {
    /// A rim is malformed: its pieces do not cover `[0, 1]` in order, a piece is not a packed
    /// Bézier curve on `[0, 1]`, a weight is not positive, the degree is outside
    /// `1..=`[`PROOF_MAX_DEGREE`], the tolerance is outside `(0, 1]`, or the rims share no
    /// parameter.
    Invalid,
    /// More than [`MAX_PIECES`] pieces.
    TooLarge,
    /// The work budget ran out.
    Exhausted(Exhausted),
}

impl RimError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid => ErrorKind::Refused,
            Self::TooLarge => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Invalid => "rim_invalid",
            Self::TooLarge => "rim_too_large",
            Self::Exhausted(_) => "rim_exhausted",
        }
    }
}

impl fmt::Display for RimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid => f.write_str("a rim is not a covering of packed rational pieces"),
            Self::TooLarge => write!(f, "a rim has more than {MAX_PIECES} pieces"),
            Self::Exhausted(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for RimError {}

type Result<T> = core::result::Result<T, RimError>;

type Coefficient = [Ivl; 4];

fn at(x: f64) -> Ivl {
    Ivl::from(x)
}

fn charge(budget: &mut Budget, work: usize) -> Result<()> {
    budget
        .charge(u64::try_from(work).unwrap_or(u64::MAX))
        .map_err(RimError::Exhausted)
}

/// `x` clipped to `[0, 1]`, refused where not finite.
fn unit(x: Ivl) -> Result<Ivl> {
    let clipped = Ivl::new(x.lo.max(0.0), x.hi.min(1.0));
    if x.is_finite() && clipped.is_finite() {
        Ok(clipped)
    } else {
        Err(RimError::Invalid)
    }
}

/// `x^2`, rounded outward.
fn square(x: Ivl) -> Ivl {
    if !x.is_finite() {
        return Ivl::whole();
    }
    let low = if x.lo <= 0.0 && x.hi >= 0.0 {
        0.0
    } else {
        x.lo.abs().min(x.hi.abs())
    };
    let high = x.lo.abs().max(x.hi.abs());
    Ivl::outward_ulp(low * low, high * high)
}

/// One Bézier span of a rim on the common parameter `[start, end]`.
struct Span {
    start: Ivl,
    end: Ivl,
    width: Ivl,
    reversed: bool,
    controls: Vec<Coefficient>,
}

fn spans(pieces: &[Piece<'_>], reverse: bool, budget: &mut Budget) -> Result<Vec<Span>> {
    if pieces.is_empty() || pieces.len() > MAX_PIECES {
        return Err(RimError::Invalid);
    }
    charge(budget, pieces.len() * (1 + pieces.len().ilog2() as usize))?;
    let mut pieces: Vec<_> = pieces.iter().collect();
    pieces.sort_by(|(a, _), (b, _)| a[0].total_cmp(&b[0]));
    let mut result = Vec::new();
    let mut previous = 0.0;
    for &&([a, b], curve) in &pieces {
        let degree = curve.degree();
        let ctrl = homogeneous_points(curve);
        let k = curve.knots();
        let count = ctrl.len();
        if a != previous
            || !(a < b && b <= 1.0)
            || !(1..=PROOF_MAX_DEGREE).contains(&degree)
            || count > MAX_PIECES * degree + 1
            || !(count - 1).is_multiple_of(degree)
        {
            return Err(RimError::Invalid);
        }
        previous = b;
        charge(budget, count + k.len())?;
        if k.get(..=degree).is_none_or(|s| s.iter().any(|&x| x != 0.0))
            || k.get(count..).is_none_or(|s| s.iter().any(|&x| x != 1.0))
            || ctrl.iter().any(|p| p[3] <= 0.0)
        {
            return Err(RimError::Invalid);
        }
        let span_count = (count - 1) / degree;
        if result.len() + span_count > MAX_PIECES {
            return Err(RimError::TooLarge);
        }
        let scale = at(b).sub_ulp(at(a));
        let absolute = |t: f64| {
            if t == 0.0 {
                at(a)
            } else if t == 1.0 {
                at(b)
            } else {
                at(a).add_ulp(scale.mul_ulp(at(t)))
            }
        };
        let mut start_knot = 0.0;
        for i in 0..span_count {
            let end_knot = *k.get((i + 1) * degree + 1).ok_or(RimError::Invalid)?;
            let end_group = k
                .get((i + 1) * degree + 1..=(i + 2) * degree)
                .ok_or(RimError::Invalid)?;
            if !(start_knot < end_knot && end_knot <= 1.0)
                || end_group.iter().any(|&x| x != end_knot)
            {
                return Err(RimError::Invalid);
            }
            let width = scale.mul_ulp(at(end_knot).sub_ulp(at(start_knot)));
            if !width.is_finite() || width.lo <= 0.0 {
                return Err(RimError::Invalid);
            }
            let (start, end) = (absolute(start_knot), absolute(end_knot));
            let (start, end) = if reverse {
                (at(1.0).sub_ulp(end), at(1.0).sub_ulp(start))
            } else {
                (start, end)
            };
            let controls = ctrl
                .get(i * degree..=(i + 1) * degree)
                .ok_or(RimError::Invalid)?
                .iter()
                .map(|p| p.map(at))
                .collect();
            result.push(Span {
                start,
                end,
                width,
                reversed: reverse,
                controls,
            });
            start_knot = end_knot;
        }
    }
    if previous != 1.0 {
        return Err(RimError::Invalid);
    }
    Ok(result)
}

fn native_spans(curve: &NurbsCurve<3>, reverse: bool, budget: &mut Budget) -> Result<Vec<Span>> {
    let p = curve.degree();
    let ctrl = homogeneous_points(curve);
    let knots = curve.knots();
    let n = ctrl.len();
    if !(1..=PROOF_MAX_DEGREE).contains(&p) || n > MAX_PIECES {
        return Err(RimError::Invalid);
    }
    charge(budget, n + knots.len())?;
    let interior = knots.get(p + 1..n).ok_or(RimError::Invalid)?;
    if knots.get(..=p).is_none_or(|s| s.iter().any(|&t| t != 0.0))
        || knots.get(n..).is_none_or(|s| s.iter().any(|&t| t != 1.0))
        || interior.iter().any(|&t| !(0.0 < t && t < 1.0))
        || ctrl.iter().any(|c| c[3] <= 0.0)
    {
        return Err(RimError::Invalid);
    }
    let mut knots = knots.to_vec();
    let mut controls: Vec<Coefficient> = ctrl.iter().map(|point| point.map(at)).collect();
    let mut breaks = vec![0.0];
    for group in interior.chunk_by(|a, b| a == b) {
        let &u = group.first().ok_or(RimError::Invalid)?;
        if group.len() > p {
            return Err(RimError::Invalid);
        }
        breaks.push(u);
        for _ in group.len()..p {
            if controls.len() > MAX_PIECES * p {
                return Err(RimError::TooLarge);
            }
            insert_native_knot(p, u, &mut knots, &mut controls, budget)?;
        }
    }
    breaks.push(1.0);
    if controls.len() != (breaks.len() - 1) * p + 1 {
        return Err(RimError::Invalid);
    }
    breaks
        .windows(2)
        .enumerate()
        .map(|(i, range)| {
            let &[a, b] = range else {
                return Err(RimError::Invalid);
            };
            let [a, b] = [at(a), at(b)];
            let width = b.sub_ulp(a);
            if !width.is_finite() || width.lo <= 0.0 {
                return Err(RimError::Invalid);
            }
            let (start, end) = if reverse {
                (at(1.0).sub_ulp(b), at(1.0).sub_ulp(a))
            } else {
                (a, b)
            };
            charge(budget, p + 1)?;
            let row = controls.get(i * p..=(i + 1) * p).ok_or(RimError::Invalid)?;
            Ok(Span {
                start,
                end,
                width,
                reversed: reverse,
                controls: row.to_vec(),
            })
        })
        .collect()
}

/// `alpha a + beta b`, coordinate by coordinate, rounded outward.
fn blend(a: &Coefficient, alpha: Ivl, b: &Coefficient, beta: Ivl) -> Coefficient {
    let mut out = [Ivl::from(0.0); 4];
    for ((o, x), y) in out.iter_mut().zip(a).zip(b) {
        *o = x.mul_ulp(alpha).add_ulp(y.mul_ulp(beta));
    }
    out
}

/// Boehm's insertion of `u` once, in interval arithmetic.
fn insert_native_knot(
    degree: usize,
    u: f64,
    knots: &mut Vec<f64>,
    controls: &mut Vec<Coefficient>,
    budget: &mut Budget,
) -> Result<()> {
    charge(budget, 16 * (controls.len() + 1) + knots.len())?;
    let k = knots
        .partition_point(|&t| t <= u)
        .checked_sub(1)
        .ok_or(RimError::Invalid)?;
    let mut next = Vec::with_capacity(controls.len() + 1);
    for i in 0..=controls.len() {
        let point = if i + degree <= k {
            *controls.get(i).ok_or(RimError::Invalid)?
        } else if i > k {
            *controls.get(i - 1).ok_or(RimError::Invalid)?
        } else {
            let lo = at(*knots.get(i).ok_or(RimError::Invalid)?);
            let hi = at(*knots.get(i + degree).ok_or(RimError::Invalid)?);
            let alpha = unit(at(u).sub_ulp(lo).div_ulp(hi.sub_ulp(lo)))?;
            let beta = unit(at(1.0).sub_ulp(alpha))?;
            let a = controls.get(i - 1).ok_or(RimError::Invalid)?;
            let b = controls.get(i).ok_or(RimError::Invalid)?;
            blend(a, beta, b, alpha)
        };
        next.push(point);
    }
    knots.insert(k + 1, u);
    *controls = next;
    Ok(())
}

/// De Casteljau's split of a Bézier row at `t`.
fn split(
    points: &[Coefficient],
    t: Ivl,
    budget: &mut Budget,
) -> Result<(Vec<Coefficient>, Vec<Coefficient>)> {
    let count = points.len();
    charge(budget, 8 * count * count)?;
    let mut row = points.to_vec();
    let mut left = Vec::with_capacity(count);
    let mut right = Vec::with_capacity(count);
    let other = at(1.0).sub_ulp(t);
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        left.push(a);
        right.push(b);
        row = row
            .windows(2)
            .map(|w| match w {
                [a, b] => blend(a, other, b, t),
                _ => [Ivl::whole(); 4],
            })
            .collect();
    }
    right.reverse();
    Ok((left, right))
}

/// A span's Bézier row restricted to `[start, end]` of the common parameter.
fn restrict(span: &Span, start: Ivl, end: Ivl, budget: &mut Budget) -> Result<Vec<Coefficient>> {
    let a = unit(start.sub_ulp(span.start).div_ulp(span.width))?;
    let b = unit(end.sub_ulp(span.start).div_ulp(span.width))?;
    charge(budget, span.controls.len())?;
    let mut points = span.controls.clone();
    if span.reversed {
        points.reverse();
    }
    // Either affine subdivision sequence represents the same restriction. Choose the ratio
    // with a well-separated denominator even at a shared endpoint where the actual overlap is
    // a single point.
    if b.lo >= 0.5 {
        let (left, _) = split(&points, b, budget)?;
        Ok(split(&left, unit(a.div_ulp(b))?, budget)?.1)
    } else if a.hi < 1.0 {
        let (_, right) = split(&points, a, budget)?;
        let t = unit(b.sub_ulp(a).div_ulp(at(1.0).sub_ulp(a)))?;
        Ok(split(&right, t, budget)?.0)
    } else {
        Err(RimError::Invalid)
    }
}

/// The Bernstein row of the homogeneous difference `(X_a W_b - X_b W_a, W_a W_b)`.
fn difference(
    a: &[Coefficient],
    b: &[Coefficient],
    budget: &mut Budget,
) -> Result<Vec<Coefficient>> {
    let (Some(p), Some(q)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Err(RimError::Invalid);
    };
    charge(
        budget,
        16 * (p + 1) * (q + 1) + 4 * (p + q + 1) * (p + q + 1),
    )?;
    let mut difference = vec![[Ivl::from(0.0); 4]; p + q + 1];
    for (i, a) in a.iter().enumerate() {
        for (j, b) in b.iter().enumerate() {
            let scale = at(binomial(p, i) * binomial(q, j)).div_ulp(at(binomial(p + q, i + j)));
            let coefficient = [
                a[0].mul_ulp(b[3]).sub_ulp(b[0].mul_ulp(a[3])),
                a[1].mul_ulp(b[3]).sub_ulp(b[1].mul_ulp(a[3])),
                a[2].mul_ulp(b[3]).sub_ulp(b[2].mul_ulp(a[3])),
                a[3].mul_ulp(b[3]),
            ];
            let out = difference.get_mut(i + j).ok_or(RimError::Invalid)?;
            for (o, value) in out.iter_mut().zip(coefficient) {
                *o = o.add_ulp(value.mul_ulp(scale));
            }
        }
    }
    Ok(difference)
}

/// The distance of a projected homogeneous coefficient from the origin, enclosed.
fn distance(point: Coefficient) -> Result<Ivl> {
    let [x, y, z, w] = point;
    let square = [x, y, z]
        .into_iter()
        .fold(Ivl::from(0.0), |sum, c| sum.add_ulp(square(c.div_ulp(w))));
    if !square.is_finite() {
        return Err(RimError::Invalid);
    }
    Ok(Ivl::outward_ulp(
        square.lo.max(0.0).sqrt(),
        square.hi.max(0.0).sqrt(),
    ))
}

/// The largest distance the difference row proves at most `tolerance`, halving it up to
/// [`MAX_DEPTH`] times; `None` where an end is proved farther, or the halving runs out.
fn qualify(
    points: &[Coefficient],
    tolerance: f64,
    depth: usize,
    budget: &mut Budget,
) -> Result<Option<f64>> {
    charge(budget, 16 * points.len())?;
    let mut upper = 0.0_f64;
    for (i, &point) in points.iter().enumerate() {
        let gap = distance(point)?;
        if (i == 0 || i + 1 == points.len()) && gap.lo > tolerance {
            return Ok(None);
        }
        upper = upper.max(gap.hi);
    }
    if upper <= tolerance {
        return Ok(Some(upper));
    }
    if depth == MAX_DEPTH {
        return Ok(None);
    }
    let (left, right) = split(points, at(0.5), budget)?;
    let Some(a) = qualify(&left, tolerance, depth + 1, budget)? else {
        return Ok(None);
    };
    Ok(qualify(&right, tolerance, depth + 1, budget)?.map(|b| a.max(b)))
}

fn check_tolerance(tolerance: f64) -> Result<()> {
    if !tolerance.is_finite() || tolerance <= 0.0 || tolerance > 1.0 {
        return Err(RimError::Invalid);
    }
    Ok(())
}

fn prove_gap(
    first: &[Span],
    second: &[Span],
    tolerance: f64,
    budget: &mut Budget,
) -> Result<Option<f64>> {
    let mut upper = 0.0_f64;
    let mut overlap = false;
    for a in first {
        for b in second {
            charge(budget, 1)?;
            let start = Ivl::new(a.start.lo.max(b.start.lo), a.start.hi.max(b.start.hi));
            let end = Ivl::new(a.end.lo.min(b.end.lo), a.end.hi.min(b.end.hi));
            if end.hi < start.lo {
                continue;
            }
            overlap = true;
            let a = restrict(a, start, end, budget)?;
            let b = restrict(b, start, end, budget)?;
            // The homogeneous difference (X_a W_b - X_b W_a) / (W_a W_b): with the product
            // weights positive, the ratios of its Bernstein controls bound the whole curve.
            let product = difference(&a, &b, budget)?;
            let Some(bound) = qualify(&product, tolerance, 0, budget)? else {
                return Ok(None);
            };
            upper = upper.max(bound);
        }
    }
    if overlap {
        Ok(Some(upper))
    } else {
        Err(RimError::Invalid)
    }
}

/// A certified bound of the largest distance between two fitted rims over their whole
/// common unit parameter, `None` where coincidence within `tolerance` cannot be proved.
/// `reversed` turns each rim's parameter; the caller pairs the rims.
///
/// # Errors
///
/// [`RimError`] for malformed rims, a tolerance outside `(0, 1]`, or the budget.
pub fn rational_rim_gap(
    first: &[Piece<'_>],
    second: &[Piece<'_>],
    reversed: [bool; 2],
    tolerance: f64,
    budget: &mut Budget,
) -> Result<Option<f64>> {
    check_tolerance(tolerance)?;
    let a = spans(first, reversed[0], budget)?;
    let b = spans(second, reversed[1], budget)?;
    prove_gap(&a, &b, tolerance, budget)
}

/// [`rational_rim_gap`] of a fitted rim against a curve of its own on `[0, 1]`, whose
/// interior knots are inserted (enclosed) to make it packed.
///
/// # Errors
///
/// As [`rational_rim_gap`].
pub fn rational_rim_to_native_gap(
    fitted: &[Piece<'_>],
    native: &NurbsCurve<3>,
    reversed: [bool; 2],
    tolerance: f64,
    budget: &mut Budget,
) -> Result<Option<f64>> {
    check_tolerance(tolerance)?;
    let a = spans(fitted, reversed[0], budget)?;
    let b = native_spans(native, reversed[1], budget)?;
    prove_gap(&a, &b, tolerance, budget)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    fn curve(degree: usize, knots: &[f64], points: &[[f64; 4]]) -> NurbsCurve<3> {
        NurbsCurve::from_homogeneous(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            points.iter().map(|p| [p[0], p[1], p[2]]).collect(),
            points.iter().map(|p| p[3]).collect(),
        )
        .unwrap()
    }

    // The pin's `rim_rounding_preserves_ieee_neighbors_and_refuses_nonfinite_enclosures`
    // tests its own interval type; here the widening is `Ivl::outward_ulp`'s.
    #[test]
    fn rim_rounding_keeps_ieee_neighbours_and_refuses_nonfinite_enclosures() {
        let nan = f64::from_bits(0x7ff8_0123_4567_89ab);
        let enclosure = Ivl::outward_ulp(nan, 0.0);
        assert_eq!(
            [enclosure.lo, enclosure.hi],
            [f64::NEG_INFINITY, f64::INFINITY]
        );
        let zero = Ivl::outward_ulp(0.0, 0.0);
        assert_eq!(
            [zero.lo.to_bits(), zero.hi.to_bits()],
            [(1_u64 << 63) | 1, 1]
        );
        let one = Ivl::outward_ulp(1.0, 1.0);
        assert_eq!(one.hi.to_bits(), 1.0_f64.to_bits() + 1);
        assert_eq!(one.lo.to_bits(), 1.0_f64.to_bits() - 1);
    }

    #[test]
    fn rim_span_count_refuses_incomplete_bezier_packing_and_an_empty_budget() {
        let controls = [[0.0, 0.0, 0.0, 1.0]; 4];
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let cubic = curve(3, &knots, &controls);
        let whole = [([0.0, 1.0], &cubic)];
        assert!(spans(&whole, false, &mut Budget::new(1_000)).is_ok());
        let quadratic = curve(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], &controls);
        let incomplete = [([0.0, 1.0], &quadratic)];
        assert_eq!(
            spans(&incomplete, false, &mut Budget::new(1_000)).err(),
            Some(RimError::Invalid)
        );
        assert!(matches!(
            charge(&mut Budget::new(0), 1),
            Err(RimError::Exhausted(_))
        ));
    }

    #[test]
    fn rational_gap_covers_mismatched_breaks_reversal_and_interior_deviation() {
        let knots = [0.0, 0.0, 1.0, 1.0];
        let first = curve(1, &knots, &[[0.0, 0.0, 0.0, 1.0], [2.0, 0.0, 0.0, 1.0]]);
        let a = curve(1, &knots, &[[2.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 1.0]]);
        let b = curve(1, &knots, &[[1.0, 0.0, 0.0, 1.0], [0.0, 0.0, 0.0, 1.0]]);
        let first = [([0.0, 1.0], &first)];
        let second = [([0.0, 0.5], &a), ([0.5, 1.0], &b)];
        let big = || Budget::new(2_000_000);
        assert!(
            rational_rim_gap(&first, &second, [false, true], 1e-7, &mut big())
                .unwrap()
                .unwrap()
                < 1e-8
        );
        assert_eq!(
            rational_rim_gap(&first, &second, [false, false], 1e-7, &mut big()).unwrap(),
            None
        );
        assert!(
            rational_rim_gap(&first, &second, [false, true], 1e-7, &mut Budget::new(0)).is_err()
        );
        let bowed = curve(
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            &[
                [0.0, 0.0, 0.0, 1.0],
                [1.0, 0.1, 0.0, 1.0],
                [2.0, 0.0, 0.0, 1.0],
            ],
        );
        let bowed = [([0.0, 1.0], &bowed)];
        assert_eq!(
            rational_rim_gap(&first, &bowed, [false; 2], 0.001, &mut big()).unwrap(),
            None
        );
    }

    #[test]
    fn a_native_curve_with_interior_knots_is_packed_and_bounded() {
        let line = curve(
            1,
            &[0.0, 0.0, 1.0, 1.0],
            &[[0.0, 0.0, 0.0, 1.0], [3.0, 0.0, 0.0, 1.0]],
        );
        let fitted = [([0.0, 1.0], &line)];
        let native = curve(
            2,
            &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            &[
                [0.0, 0.0, 0.0, 1.0],
                [0.75, 0.0, 0.0, 1.0],
                [2.25, 0.0, 0.0, 1.0],
                [3.0, 0.0, 0.0, 1.0],
            ],
        );
        let gap = rational_rim_to_native_gap(
            &fitted,
            &native,
            [false; 2],
            1e-7,
            &mut Budget::new(1 << 24),
        )
        .unwrap();
        assert!(gap.is_some_and(|g| g < 1e-9), "{gap:?}");
    }
}
