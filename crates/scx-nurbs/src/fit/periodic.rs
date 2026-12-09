// Written for solidcorex. Apache-2.0.
//! Periodic interpolation of a closed point loop: the spline through the points that
//! continues itself across its seam as across each inner knot (the pin's
//! `cad_nurbs::interpolation::closed_curve`, #3184; de Boor, A Practical Guide to Splines,
//! periodic spline interpolation).
//!
//! [`interpolate_closed`](super::interpolate_closed) is another method: an open fit whose two
//! ends are given the same derivatives (from a local fit about the seam), on averaged knots.
//! Here the derivatives at the seam are unknowns, held equal at the two ends as equations,
//! and the inner knots are the inner parameters themselves.

use super::FitError;
use super::ends::Spline;
use super::knots::check_increasing;
use super::param::check_finite;
use crate::{Approach, KnotVector, MAX_DEGREE};

/// The most points [`interpolate_periodic`] takes: its system is dense (the end rows reach
/// across every control point), solved in `O(m^3)`. The pin's cap (`closed_curve`, `2..=1023`).
pub const MAX_PERIODIC_POINTS: usize = 1023;

/// The pin's pivot floor in `closed_curve`'s solve (`System::solve`, `1e-14`): every row is
/// scaled to the size of a value row (basis values summing to one), so a pivot below it is no
/// pivot.
const PIVOT_FLOOR: f64 = 1e-14;

/// The clamped spline of odd `degree` through the closed loop `data` (its last point not
/// repeated): `data[i]` at `t[i]`, and `data[0]` again at the last parameter (`t` has one more
/// entry than `data`). Its inner knots are the inner parameters, each once; its first and last
/// control points are both exactly `data[0]`; and its first `degree - 1` derivatives are equal
/// at its two ends, so it runs on across the seam as smoothly as across each inner knot. An
/// open fit of the same points with the first repeated (free at both ends) leaves and returns
/// at different slopes.
///
/// It has `data.len() + degree` control points.
///
/// # Errors
///
/// [`FitError::Degree`] for a degree of 0 or above [`MAX_DEGREE`]; [`FitError::EvenDegree`] for
/// an even degree (on evenly spaced parameters its periodic system is singular for an even
/// count of points); [`FitError::TooFewPoints`] for fewer than 2 points,
/// [`FitError::TooManyPoints`] for more than [`MAX_PERIODIC_POINTS`];
/// [`FitError::ParameterCount`] unless there is one parameter more than points;
/// [`FitError::NotFinite`] and [`FitError::ParametersNotIncreasing`] for such data;
/// [`FitError::Singular`] for a system with no pivot above the pin's floor, and
/// [`FitError::Overflow`] for a solve that overflows.
pub fn interpolate_periodic<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    degree: usize,
) -> Result<Spline<N>, FitError> {
    let p = degree;
    if p == 0 || p > MAX_DEGREE {
        return Err(FitError::Degree { degree });
    }
    if p.is_multiple_of(2) {
        return Err(FitError::EvenDegree { degree });
    }
    let m = data.len();
    if m < 2 {
        return Err(FitError::TooFewPoints {
            count: m,
            needed: 2,
        });
    }
    if m > MAX_PERIODIC_POINTS {
        return Err(FitError::TooManyPoints {
            count: m,
            most: MAX_PERIODIC_POINTS,
        });
    }
    if t.len() != m + 1 {
        return Err(FitError::ParameterCount {
            count: t.len(),
            points: m + 1,
        });
    }
    check_finite(data)?;
    check_increasing(t)?;
    let missing = FitError::Defect {
        why: "periodic interpolation input went missing",
    };
    let (Some(&first), Some(&last), Some(&seam)) = (t.first(), t.last(), data.first()) else {
        return Err(missing);
    };
    let inner_t = t.get(1..m).ok_or(missing)?;
    let count = m + p;
    let mut kn = vec![first; p + 1];
    kn.extend_from_slice(inner_t);
    kn.extend(core::iter::repeat_n(last, p + 1));
    let knots = KnotVector::new(p, kn)?;
    let knot = |i: usize| {
        knots.knots().get(i).copied().ok_or(FitError::Defect {
            why: "a periodic interpolation knot is missing",
        })
    };

    // Every row is over all `count` controls. The value rows at the inner parameters.
    let mut rows: Vec<Vec<f64>> = Vec::with_capacity(count - 2);
    for &u in inner_t {
        let basis = knots.basis(u, Approach::Above)?;
        let mut row = vec![0.0; count];
        for (x, v) in row.iter_mut().skip(basis.first()).zip(basis.values()) {
            *x = *v;
        }
        rows.push(row);
    }
    // The k-th derivative at each end, k = 1 .. p - 1: the first and last control points of
    // the k-th derivative curve (The NURBS Book eq. 3.8), which a clamped spline takes at its
    // ends, built from the `p` controls at that end. Each row is scaled by the mean parameter
    // step to the k (its right-hand side is zero), so it is the size of a value row whatever
    // the parameters' scale (the pin's scaling).
    #[expect(
        clippy::cast_precision_loss,
        reason = "m is at most MAX_PERIODIC_POINTS"
    )]
    let step = (last - first) / m as f64;
    let ends = |from: usize| -> Result<Vec<Vec<Vec<f64>>>, FitError> {
        let mut q: Vec<Vec<f64>> = (0..p)
            .map(|j| {
                let mut row = vec![0.0; count];
                if let Some(x) = row.get_mut(from + j) {
                    *x = 1.0;
                }
                row
            })
            .collect();
        let mut out = Vec::with_capacity(p.saturating_sub(1));
        for k in 1..p {
            let mut next = Vec::with_capacity(q.len().saturating_sub(1));
            for (j, pair) in q.windows(2).enumerate() {
                let i = from + j;
                let width = knot(i + p + 1)? - knot(i + k)?;
                if width <= 0.0 {
                    return Err(FitError::Defect {
                        why: "periodic interpolation knots do not advance",
                    });
                }
                // `q` already carries step^(k - 1): one more step makes level k step^k
                #[expect(clippy::cast_precision_loss, reason = "p is at most MAX_DEGREE")]
                let f = (p - k + 1) as f64 / width * step;
                if let [lower, upper] = pair {
                    next.push(upper.iter().zip(lower).map(|(u, l)| f * (u - l)).collect());
                }
            }
            q = next;
            out.push(q.clone());
        }
        Ok(out)
    };
    let (start, end) = (ends(0)?, ends(count - p)?);
    for (at_start, at_end) in start.iter().zip(&end) {
        if let (Some(a), Some(b)) = (at_start.first(), at_end.last()) {
            rows.push(a.iter().zip(b).map(|(x, y)| x - y).collect());
        }
    }
    // The end controls are `seam` itself: their columns go to the right-hand side, and the
    // inner controls are solved for.
    let mut values: Vec<[f64; N]> = data.iter().skip(1).copied().collect();
    values.extend(core::iter::repeat_n([0.0; N], p - 1));
    let mut inner: Vec<Vec<f64>> = Vec::with_capacity(rows.len());
    for (row, value) in rows.iter().zip(values.iter_mut()) {
        let known = row.first().copied().unwrap_or(0.0) + row.last().copied().unwrap_or(0.0);
        for (v, s) in value.iter_mut().zip(seam) {
            *v -= known * s;
        }
        inner.push(row.iter().skip(1).take(count - 2).copied().collect());
    }
    let solved = solve_dense(inner, values)?;
    let mut points = Vec::with_capacity(count);
    points.push(seam);
    points.extend(solved);
    points.push(seam);
    Spline::solved(knots, points)
}

/// `a x = b` for the square `a` (rows) and each `b` a point, by Gaussian elimination with
/// partial pivoting (the pin's `System::solve`); [`FitError::Singular`] for a column with no
/// pivot above [`PIVOT_FLOOR`].
fn solve_dense<const N: usize>(
    mut a: Vec<Vec<f64>>,
    mut b: Vec<[f64; N]>,
) -> Result<Vec<[f64; N]>, FitError> {
    let n = a.len();
    let missing = FitError::Defect {
        why: "a periodic interpolation row is missing",
    };
    for col in 0..n {
        let pivot = a
            .iter()
            .enumerate()
            .skip(col)
            .filter_map(|(i, row)| Some((i, row.get(col)?.abs())))
            .max_by(|x, y| x.1.total_cmp(&y.1))
            .filter(|(_, size)| *size > PIVOT_FLOOR)
            .ok_or(FitError::Singular { column: col })?
            .0;
        a.swap(col, pivot);
        b.swap(col, pivot);
        let row = a.get(col).ok_or(missing)?.clone();
        let rhs = *b.get(col).ok_or(missing)?;
        let divisor = *row.get(col).ok_or(missing)?;
        for (target, sample) in a.iter_mut().zip(&mut b).skip(col + 1) {
            let factor = *target.get(col).ok_or(missing)? / divisor;
            if factor != 0.0 {
                for (x, q) in target.iter_mut().zip(&row).skip(col) {
                    *x -= factor * q;
                }
                for (x, q) in sample.iter_mut().zip(rhs) {
                    *x -= factor * q;
                }
            }
        }
    }
    let mut x = vec![[0.0; N]; n];
    for (r, (row, mut value)) in a.iter().zip(b).enumerate().rev() {
        for (coefficient, point) in row.iter().zip(&x).skip(r + 1) {
            for (v, q) in value.iter_mut().zip(point) {
                *v -= coefficient * q;
            }
        }
        let divisor = *row.get(r).ok_or(missing)?;
        *x.get_mut(r).ok_or(missing)? = value.map(|v| v / divisor);
    }
    Ok(x)
}
