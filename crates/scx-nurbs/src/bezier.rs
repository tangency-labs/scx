// Written for solidcorex. Apache-2.0.
//! Bezier helpers: binomial coefficients, Bernstein polynomials, degree elevation, degree
//! reduction and subdivision.
//!
//! These follow solidcore's `nurbs::bezier` at the pin (`binomial`, `eval_one_basis`,
//! `band_matrix_into`, `elevate_degree`, `degree_reduce_coefs`, `reduce_degree`, `split`)
//! in the same arithmetic order. The pin's
//! binomials come from an 18-row Pascal table; here they are computed exactly up to the
//! largest that a double holds, so elevation reaches [`MAX_DEGREE`](crate::MAX_DEGREE).

use crate::point::Control;
use crate::{MAX_DEGREE, NurbsCurve, NurbsError, Result};

/// The binomial coefficient `C(n, k)`, exactly; `0` for `k > n`. `None` when it is above
/// `2^53`, where not every integer is a double.
#[must_use]
pub fn binomial(n: usize, k: usize) -> Option<f64> {
    if k > n {
        return Some(0.0);
    }
    let k = k.min(n - k);
    let mut c: u64 = 1;
    for i in 1..=k {
        // C(n-k+i, i) = C(n-k+i-1, i-1) (n-k+i) / i, an integer at every step.
        c = c.checked_mul((n - k + i) as u64)? / i as u64;
    }
    (c <= 1 << 53).then_some(c as f64)
}

/// The Bernstein polynomial `B[i, degree](u)` (A1.2); `0` for `i > degree`. Any finite `u`
/// is allowed: outside `[0, 1]` it is the same polynomial.
///
/// Errors when `u` is not finite.
pub fn bernstein(degree: usize, i: usize, u: f64) -> Result<f64> {
    if !u.is_finite() {
        return Err(NurbsError::ParameterNotFinite { parameter: u });
    }
    if i > degree {
        return Ok(0.0);
    }
    // A1.2: temp[j] = u1 temp[j] + u temp[j-1] for j = degree down to k, written as a
    // forward walk that carries the old temp[j-1].
    let mut temp = vec![0.0; degree + 1];
    if let Some(t) = temp.get_mut(degree - i) {
        *t = 1.0;
    }
    let u1 = 1.0 - u;
    for k in 1..=degree {
        let mut prev = None;
        for t in temp.iter_mut().skip(k - 1) {
            let here = *t;
            if let Some(prev) = prev {
                *t = u1 * here + u * prev;
            }
            prev = Some(here);
        }
    }
    Ok(temp.last().copied().unwrap_or(0.0))
}

/// The degree elevation matrix from `p` to `p + t`, rows `0..=p+t` of `p + 1` entries:
/// `[i][j] = C(p, j) C(t, i - j) / C(p + t, i)` on the band `max(0, i - t) <= j <= min(p, i)`,
/// zero off it. The lower half mirrors the upper (`[n-i][p-j]`), as the pin builds it.
pub(crate) fn elevation_matrix(p: usize, t: usize) -> Result<Vec<Vec<f64>>> {
    let n = p + t;
    if n > MAX_DEGREE {
        return Err(NurbsError::Degree {
            degree: n,
            max: MAX_DEGREE,
        });
    }
    let c = |a, b| {
        binomial(a, b).ok_or(NurbsError::Degree {
            degree: n,
            max: MAX_DEGREE,
        })
    };
    let mut m = vec![vec![0.0; p + 1]; n + 1];
    let half = n / 2;
    for (i, row) in m.iter_mut().enumerate().take(half + 1) {
        if i == 0 {
            if let Some(v) = row.first_mut() {
                *v = 1.0;
            }
            continue;
        }
        let inv = 1.0 / c(n, i)?;
        for (j, v) in row
            .iter_mut()
            .enumerate()
            .take(i.min(p) + 1)
            .skip(i.saturating_sub(t))
        {
            *v = inv * c(p, j)? * c(t, i - j)?;
        }
    }
    for i in half + 1..=n {
        let (upper, lower) = m.split_at_mut(i);
        let (Some(row), Some(mirror)) = (lower.first_mut(), upper.get(n - i)) else {
            continue;
        };
        for (v, &w) in row.iter_mut().zip(mirror.iter().rev()) {
            *v = w;
        }
    }
    Ok(m)
}

/// The Bernstein product matrix of degrees `p` and `q` (the pin's `bezier::product_matrix`),
/// rows `0..=p+q` of `p + 1` entries: `[k][i] = C(p, i) C(q, k - i) / C(p + q, k)`, so the
/// product of the Bezier curves `a` (degree `p`) and `b` (degree `q`) has the points `c[k] =
/// sum_i [k][i] a[i] b[k - i]`. The same band as [`elevate`]'s matrix, built the same way.
///
/// Errors when `p + q` exceeds [`MAX_DEGREE`].
pub fn product_matrix(p: usize, q: usize) -> Result<Vec<Vec<f64>>> {
    elevation_matrix(p, q)
}

/// `out[i] = sum_j dm[i][j] pw[j]` for `i` in `first..out.len()`: the control points of the
/// Bezier piece `pw` elevated by the matrix `dm` (`N_BezElevateDegree`).
pub(crate) fn elevate_into<P: Control>(
    pw: &[P],
    t: usize,
    dm: &[Vec<f64>],
    first: usize,
    out: &mut [P],
) {
    for (i, (slot, row)) in out.iter_mut().zip(dm).enumerate().skip(first) {
        let lo = i.saturating_sub(t);
        let mut c = P::ZERO;
        for (&m, &q) in row.iter().zip(pw).skip(lo).take(i + 1 - lo) {
            c = c.blend(m, q);
        }
        *slot = c;
    }
}

/// The control points of the Bezier curve `points` (degree `points.len() - 1`) with its
/// degree raised by `times`.
///
/// Errors when there are no points, or when the degree would exceed
/// [`MAX_DEGREE`](crate::MAX_DEGREE).
pub fn elevate<const D: usize>(points: &[[f64; D]], times: usize) -> Result<Vec<[f64; D]>> {
    let Some(p) = points.len().checked_sub(1) else {
        return Err(NurbsError::PointCount {
            count: 0,
            expected: 1,
        });
    };
    let dm = elevation_matrix(p, times)?;
    let mut out = vec![[0.0; D]; p + times + 1];
    elevate_into(points, times, &dm, 0, &mut out);
    Ok(out)
}

/// The control points of the Bezier curve `points` (degree `p = points.len() - 1`, at least
/// 2) with its degree lowered by one, by the pin's `reduce_degree` (`N_BezReduceDegree`,
/// Piegl and Tiller's (5.41)-(5.45)): the end points are kept, the points from the left are
/// solved forward with `alpha_i = i / p` up to the middle, those from the right backward, and
/// for an odd degree the middle point is the mean of the two formulas. The reduction is exact
/// when the curve is of degree `p - 1` written at degree `p`, and otherwise a curve near it;
/// how near is [`NurbsCurve::reduce_degree_once`](crate::NurbsCurve::reduce_degree_once)'s
/// certified bound (the pin's estimate of it is not kept, see there).
///
/// Errors when there are fewer than three points.
pub fn reduce<const D: usize>(points: &[[f64; D]]) -> Result<Vec<[f64; D]>> {
    reduce_points(points).ok_or(NurbsError::PointCount {
        count: points.len(),
        expected: 3,
    })
}

/// [`reduce`] for any control point; `None` for fewer than three points.
pub(crate) fn reduce_points<P: Control>(pw: &[P]) -> Option<Vec<P>> {
    let p = pw.len().checked_sub(1).filter(|&p| p >= 2)?;
    let pf = p as f64;
    // The pin's `reduce_mid` and `degree_reduce_coefs`: alpha_i = p / (p - i) on the left,
    // beta_i = p / (i + 1) on the right.
    let r = (p - 1) / 2;
    let odd = p % 2 == 1;
    let alf = |i: usize| pf / (pf - i as f64);
    let bet = |i: usize| pf / (i as f64 + 1.0);
    let mut qw = vec![P::ZERO; p];
    *qw.first_mut()? = *pw.first()?;
    *qw.last_mut()? = *pw.last()?;
    let left_end = if odd { r } else { r + 1 };
    for i in 1..left_end {
        let a = alf(i);
        let v = P::combine(a, *pw.get(i)?, 1.0 - a, *qw.get(i - 1)?);
        *qw.get_mut(i)? = v;
    }
    for i in (r + 1..=p - 2).rev() {
        let b = bet(i);
        let v = P::combine(b, *pw.get(i + 1)?, 1.0 - b, *qw.get(i + 1)?);
        *qw.get_mut(i)? = v;
    }
    if odd {
        // The middle point averages the left and right formulas.
        let (a, b) = (alf(r), bet(r));
        let pl = P::combine(a, *pw.get(r)?, 1.0 - a, *qw.get(r - 1)?);
        let pr = P::combine(b, *pw.get(r + 1)?, 1.0 - b, *qw.get(r + 1)?);
        *qw.get_mut(r)? = P::combine(0.5, pl, 0.5, pr);
    }
    Some(qw)
}

/// The control points of two Bezier pieces.
pub type Halves<P> = (Vec<P>, Vec<P>);

/// The two halves of the Bezier curve `points` at `u` by de Casteljau's algorithm: the
/// control points of the pieces over `[0, u]` and `[u, 1]`, reparametrised to `[0, 1]`.
/// A `u` outside `[0, 1]` extends the curve.
///
/// Errors when there are no points or `u` is not finite.
pub fn split<const D: usize>(points: &[[f64; D]], u: f64) -> Result<Halves<[f64; D]>> {
    if !u.is_finite() {
        return Err(NurbsError::ParameterNotFinite { parameter: u });
    }
    split_points(points, u).ok_or(NurbsError::PointCount {
        count: 0,
        expected: 1,
    })
}

/// [`split`] for any control point; `None` for no points.
pub(crate) fn split_points<P: Control>(points: &[P], u: f64) -> Option<Halves<P>> {
    let mut work = points.to_vec();
    let mut left = Vec::with_capacity(points.len());
    let mut right = Vec::with_capacity(points.len());
    left.push(*work.first()?);
    right.push(*work.last()?);
    for k in 1..points.len() {
        let live = points.len() - k;
        for i in 0..live {
            let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1)) else {
                return None;
            };
            *work.get_mut(i)? = P::combine(1.0 - u, a, u, b);
        }
        left.push(*work.first()?);
        right.push(*work.get(live - 1)?);
    }
    right.reverse();
    Some((left, right))
}

/// The part `[from, to]` of the Bezier curve `points`, reparametrised to `[0, 1]`: its control
/// points, as many as the curve's. The curve is cut at `to` and what is before it at
/// `from / to`, each cut a [`split`].
///
/// - **An end of the curve is not cut.** A `from` of 0 keeps the first control point and a `to` of 1
///   the last, and `[0, 1]` gives `points` back, bit for bit. An end past the curve's
///   own, as a share rounds to, is that end: the part never runs on past the curve, which
///   [`split`] does.
/// - **An empty range** is the curve's point there, once for each control point, where the control
///   points are finite.
/// - **Two parts that meet** have their common end from different cuts, which round apart.
///
/// Of homogeneous points, weights above 0 don't guarantee weights above 0 after the cuts: very
/// small ones can round to 0, so the caller looks at them again.
///
/// Errors when a parameter is not finite, when `to` is below `from` or the range lies wholly
/// outside `[0, 1]`, and when there are no points.
pub fn part<const D: usize>(points: &[[f64; D]], [from, to]: [f64; 2]) -> Result<Vec<[f64; D]>> {
    for end in [from, to] {
        if !end.is_finite() {
            return Err(NurbsError::ParameterNotFinite { parameter: end });
        }
    }
    if to < 0.0 {
        return Err(NurbsError::ParameterOutside {
            parameter: to,
            domain: [0.0, 1.0],
        });
    }
    let to = to.min(1.0);
    if from > to {
        return Err(NurbsError::ParameterOutside {
            parameter: from,
            domain: [0.0, to],
        });
    }
    if points.is_empty() {
        return Err(NurbsError::PointCount {
            count: 0,
            expected: 1,
        });
    }
    let before = if to < 1.0 {
        split(points, to)?.0
    } else {
        points.to_vec()
    };
    if from > 0.0 {
        Ok(split(&before, from / to)?.1)
    } else {
        Ok(before)
    }
}

/// One Bezier span's homogeneous control points: each weighted point and its weight.
pub type HomogeneousSpan<const D: usize> = Vec<([f64; D], f64)>;

/// The Bezier spans of a clamped curve, in order, each its homogeneous control points
/// (weighted point and weight; weight `1` for a polynomial curve): every interior knot raised
/// to the degree, a span every `degree` points. `None` for a curve of degree 0 or not
/// clamped, or a knot insertion refused.
#[must_use]
pub fn bezier_spans<const D: usize>(c: &NurbsCurve<D>) -> Option<Vec<HomogeneousSpan<D>>> {
    let Ok(spans) = bezier_spans_paid(c, &mut |_| Ok::<_, core::convert::Infallible>(()));
    spans
}

/// [`bezier_spans`], asking `pay` first for the stored knots and control points, and then before each
/// knot it raises for the `degree + 1` points about it.
///
/// # Errors
///
/// What `pay` answers, at once.
pub fn bezier_spans_paid<const D: usize, E>(
    c: &NurbsCurve<D>,
    pay: &mut dyn FnMut(usize) -> core::result::Result<(), E>,
) -> core::result::Result<Option<Vec<HomogeneousSpan<D>>>, E> {
    let degree = c.degree();
    if degree == 0 || !c.knot_vector().is_clamped() {
        return Ok(None);
    }
    pay(c.knots().len() + c.points().len())?;
    let (lo, hi) = (c.domain().min(), c.domain().max());
    let raised: Vec<(f64, usize)> = c
        .knot_vector()
        .breakpoints()
        .filter(|&(k, mult)| k > lo && k < hi && mult < degree)
        .map(|(k, _)| (k, degree))
        .collect();
    c.runs_raised(&raised, pay)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binomials() {
        assert_eq!(binomial(0, 0), Some(1.0));
        assert_eq!(binomial(5, 2), Some(10.0));
        assert_eq!(binomial(31, 15), Some(300_540_195.0));
        assert_eq!(binomial(3, 4), Some(0.0));
        assert_eq!(binomial(60, 30), None);
    }

    #[test]
    fn bernstein_values() {
        // B[1,3](u) = 3 u (1-u)^2.
        let u: f64 = 0.25;
        assert!((bernstein(3, 1, u).unwrap() - 3.0 * u * (1.0 - u) * (1.0 - u)).abs() < 1e-16);
        let sum: f64 = (0..=5).map(|i| bernstein(5, i, 0.3).unwrap()).sum();
        assert!((sum - 1.0).abs() < 1e-15);
        assert_eq!(bernstein(2, 3, 0.5), Ok(0.0));
        assert_eq!(bernstein(0, 0, 0.7), Ok(1.0));
        assert!(bernstein(2, 1, f64::INFINITY).is_err());
    }

    #[test]
    fn elevation_rows_sum_to_one_and_keep_the_curve() {
        let m = elevation_matrix(3, 2).unwrap();
        for row in &m {
            assert!((row.iter().sum::<f64>() - 1.0).abs() < 1e-15);
        }
        let pts = [[0.0, 0.0], [1.0, 2.0], [3.0, 2.0], [4.0, 0.0]];
        let up = elevate(&pts, 2).unwrap();
        assert_eq!(up.len(), 6);
        assert_eq!(up.first(), pts.first());
        assert_eq!(up.last(), pts.last());
        let at = |p: &[[f64; 2]], u: f64| {
            let d = p.len() - 1;
            p.iter().enumerate().fold([0.0, 0.0], |a, (i, q)| {
                let b = bernstein(d, i, u).unwrap();
                [a[0] + b * q[0], a[1] + b * q[1]]
            })
        };
        for u in [0.1, 0.5, 0.8] {
            let (a, b) = (at(&pts, u), at(&up, u));
            assert!((a[0] - b[0]).abs() < 1e-14 && (a[1] - b[1]).abs() < 1e-14);
        }
        assert!(elevate(&pts, 29).is_err());
        assert!(elevate::<2>(&[], 1).is_err());
    }

    #[test]
    fn split_halves() {
        let pts = [[0.0], [1.0], [3.0]];
        let (l, r) = split(&pts, 0.5).unwrap();
        assert_eq!(l, [[0.0], [0.5], [1.25]]);
        assert_eq!(r, [[1.25], [2.0], [3.0]]);
        assert!(split(&pts, f64::NAN).is_err());
    }

    /// The bits of `points`, so that `-0` is not `0`.
    fn bits<const D: usize>(points: &[[f64; D]]) -> Vec<[u64; D]> {
        points.iter().map(|p| p.map(f64::to_bits)).collect()
    }

    #[test]
    fn a_part_is_the_curve_between_its_parameters() {
        // `t^2` and `t` over [1/4, 1/2]: every number here is exact.
        let pts = [[0.0, 0.0], [0.0, 0.5], [1.0, 1.0]];
        let cut = part(&pts, [0.25, 0.5]).unwrap();
        assert_eq!(cut, [[0.0625, 0.25], [0.125, 0.375], [0.25, 0.5]]);

        // A rational quintic, by its homogeneous points: the same point at the same parameter.
        let pts = [
            [0.0, 0.0, 1.0],
            [1.0, 2.5, 0.8],
            [2.0, -3.0, 1.5],
            [4.5, 1.0, 1.0],
            [5.0, 0.5, 2.0],
            [7.0, 7.0, 0.6],
        ];
        let at = |p: &[[f64; 3]], t: f64| *split(p, t).unwrap().0.last().unwrap();
        for [from, to] in [
            [0.1, 0.9],
            [0.3, 0.31],
            [0.0, 0.4],
            [0.7, 1.0],
            [1e-9, 2e-9],
        ] {
            let cut = part(&pts, [from, to]).unwrap();
            assert_eq!(cut.len(), pts.len());
            for s in [0.0, 0.2, 0.5, 1.0] {
                let (a, b) = (at(&cut, s), at(&pts, from + s * (to - from)));
                // each on its own: `f64::max` would pass over a NaN
                let near = a.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-14);
                assert!(near, "{from} {to} {s}: {a:?}, {b:?}");
            }
        }
    }

    #[test]
    fn a_part_from_an_end_of_the_curve_keeps_that_end() {
        let pts = [[-0.0, 0.1], [0.1, 0.1], [0.7, 0.3], [-0.0, 0.9]];
        // Nothing to cut: the points themselves, also for an end past the curve's own.
        for whole in [
            [0.0, 1.0],
            [-0.0, 1.0],
            [-1e-17, 1.0 + f64::EPSILON],
            [-3.0, 5.0],
        ] {
            assert_eq!(bits(&part(&pts, whole).unwrap()), bits(&pts), "{whole:?}");
        }
        // One cut: the half of a split.
        for t in [1e-300, 0.1, 0.3, 0.5, 1.0 - f64::EPSILON] {
            let (before, after) = split(&pts, t).unwrap();
            for from in [0.0, -1e-17] {
                assert_eq!(bits(&part(&pts, [from, t]).unwrap()), bits(&before), "{t}");
            }
            for to in [1.0, 1.0 + f64::EPSILON] {
                assert_eq!(bits(&part(&pts, [t, to]).unwrap()), bits(&after), "{t}");
            }
        }
        // An end past the curve's own is that end for the other cut too.
        let held = part(&pts, [0.5, 1.0]).unwrap();
        assert_eq!(part(&pts, [0.5, 2.0]).unwrap(), held);
    }

    #[test]
    fn an_empty_part_is_a_point() {
        let pts = [[1.0, 0.1], [2.0, 0.7], [-3.0, 0.2], [5.0, 0.9]];
        assert_eq!(part(&pts, [0.0, 0.0]).unwrap(), [pts[0]; 4]);
        assert_eq!(part(&pts, [1.0, 1.0]).unwrap(), [pts[3]; 4]);
        for t in [1e-300, 0.3, 0.5, 0.999] {
            let point = *split(&pts, t).unwrap().0.last().unwrap();
            assert_eq!(part(&pts, [t, t]).unwrap(), [point; 4], "{t}");
        }
        // A curve of degree 0 is its one point whatever the range.
        assert_eq!(part(&[[2.5]], [0.2, 0.6]).unwrap(), [[2.5]]);
    }

    #[test]
    fn a_part_refuses_what_is_no_range() {
        let pts = [[0.0], [1.0], [3.0]];
        for ([from, to], outside) in [
            ([0.6, 0.4], 0.6),
            ([1.0, 0.0], 1.0),
            ([1.5, 2.0], 1.5),
            ([-2.0, -1.0], -1.0),
            ([0.5, -0.5], -0.5),
        ] {
            let named = match part(&pts, [from, to]) {
                Err(NurbsError::ParameterOutside { parameter, .. }) => Some(parameter),
                _ => None,
            };
            assert_eq!(named, Some(outside), "{from} {to}");
        }
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for range in [[bad, 0.5], [0.5, bad]] {
                assert!(
                    matches!(
                        part(&pts, range),
                        Err(NurbsError::ParameterNotFinite { .. })
                    ),
                    "{range:?}"
                );
            }
        }
        for range in [[0.0, 1.0], [0.2, 0.6]] {
            assert!(matches!(
                part::<2>(&[], range),
                Err(NurbsError::PointCount { count: 0, .. })
            ));
        }
    }
}
