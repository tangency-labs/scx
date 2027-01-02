// Written for solidcorex. Apache-2.0.
//! The star proof of a dome's outline (the pin's `dome.rs`, kept nearly verbatim).
//!
//! With `C` the centre, `n` the outward unit normal and `B(t)` the outline, write
//! `g(t) = ((B(t) - C) x B'(t)) . n`. A simple closed outline whose polar angle about `C` is
//! strictly monotone winds once about `C`, so every ray from `C` meets it once: `g` must keep
//! one strict sign along the whole outline. A B-spline's `g` is a rational function whose
//! numerator is a polynomial on each Bezier span, and its Bernstein coefficients bound it
//! (the convex hull property, Piegl and Tiller, *The NURBS Book*, 2nd ed., sec. 2.4 and
//! A2.2): all coefficients of one sign prove the sign. A span whose coefficients disagree is
//! split in two, down to [`MAX_SUBDIVISIONS`] times. A span still undecided there is
//! [`Verdict::Unproven`], with the limit it ran out at; the pin called it not star-shaped.
//!
//! What the pin could not say, this can: two opposite signs, or a coefficient pair at the
//! ends of a span of opposite signs (the ends' values are coefficients), prove that the
//! outline is not star-shaped ([`Verdict::Mixed`]).

use super::spline::Hom;
use crate::error::LocalError;
use scx_algo::bernstein::binomial;

/// How many times a Bezier span whose sign is not yet proved is split in two, at most.
pub const MAX_SUBDIVISIONS: usize = 8;

/// A coefficient smaller than this share of the span's largest is not trusted for a proof
/// of the opposite sign: it may be rounding.
const TRUST: f64 = 1e-9;

/// The sign of `g`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Turn {
    /// `g > 0`: the outline runs counter-clockwise about the normal.
    Positive,
    /// `g < 0`.
    Negative,
}

/// What the proof decided about a span, an edge or an outline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Verdict {
    /// `g` keeps this one strict sign.
    Sign(Turn),
    /// `g` takes both signs (or vanishes): the outline is not star-shaped, proved.
    Mixed,
    /// The coefficients stayed undecided at [`MAX_SUBDIVISIONS`] splits.
    Unproven,
}

impl Verdict {
    /// The verdict of two parts of one whole.
    pub(super) fn and(self, other: Self) -> Self {
        match (self, other) {
            (Self::Sign(a), Self::Sign(b)) if a == b => Self::Sign(a),
            (Self::Mixed, _) | (_, Self::Mixed) | (Self::Sign(_), Self::Sign(_)) => Self::Mixed,
            _ => Self::Unproven,
        }
    }
}

/// What the proof asks before each span it examines, split halves included: one unit of the
/// caller's budget, and its stop.
pub(super) type Pay<'a> = &'a mut dyn FnMut(u64) -> Result<(), LocalError>;

/// The verdict on a clamped curve's Bezier `spans`.
///
/// # Errors
///
/// The one `pay` gives.
pub(super) fn verdict(
    spans: &[Vec<Hom>],
    centre: [f64; 3],
    normal: [f64; 3],
    pay: Pay<'_>,
) -> Result<Verdict, LocalError> {
    let mut all: Option<Verdict> = None;
    for span in spans {
        let v = span_verdict(span, centre, normal, 0, pay)?;
        all = Some(all.map_or(v, |a| a.and(v)));
    }
    Ok(all.unwrap_or(Verdict::Unproven))
}

/// The sign of `g` on a Bezier span of homogeneous control points `pts` (degree `p = len - 1`),
/// from the Bernstein coefficients of its numerator, of degree `3p - 1`:
/// `N(t) = sum b_i H_i`, `W(t) = sum b_i w_i`, `g = (N - C W) x (N' W - N W') . n / W^3`, and
/// `N' W - N W' = p sum_j b^{p-1}_j sum_m b_m [(H_{j+1} - H_j) w_m - H_m (w_{j+1} - w_j)]`.
/// The triple product of Bernstein bases is a Bernstein basis of degree `3p - 1` with the
/// coefficient `C(p,i) C(p-1,j) C(p,m) / C(3p-1,k)`, `k = i + j + m`; the convex hull
/// property gives the sign (`W > 0`, so `W^3` does not change it).
fn span_verdict(
    pts: &[Hom],
    centre: [f64; 3],
    normal: [f64; 3],
    depth: usize,
    pay: Pay<'_>,
) -> Result<Verdict, LocalError> {
    pay(1)?;
    let Some(p) = pts.len().checked_sub(1) else {
        return Ok(Verdict::Unproven);
    };
    if p == 0 || pts.iter().any(|&(_, w)| w <= 0.0) {
        return Ok(Verdict::Unproven);
    }
    let total = 3 * p - 1;
    let mut values = Vec::with_capacity(total + 1);
    for k in 0..=total {
        let mut sum = 0.0;
        for i in 0..=p {
            for j in 0..p {
                if k < i + j || k - i - j > p {
                    continue;
                }
                let m = k - i - j;
                let coeff =
                    binomial(p, i) * binomial(p - 1, j) * binomial(p, m) / binomial(total, k);
                let (Some(&(hi, wi)), Some(&(h0, w0)), Some(&(h1, w1)), Some(&(hm, wm))) =
                    (pts.get(i), pts.get(j), pts.get(j + 1), pts.get(m))
                else {
                    return Ok(Verdict::Unproven);
                };
                let rel = [
                    hi[0] - centre[0] * wi,
                    hi[1] - centre[1] * wi,
                    hi[2] - centre[2] * wi,
                ];
                let dw = w1 - w0;
                let diff = [
                    (h1[0] - h0[0]) * wm - hm[0] * dw,
                    (h1[1] - h0[1]) * wm - hm[1] * dw,
                    (h1[2] - h0[2]) * wm - hm[2] * dw,
                ];
                sum += coeff * dot(cross(rel, diff), normal);
            }
        }
        values.push(p as f64 * sum);
    }
    let lo = values.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if lo > 0.0 {
        return Ok(Verdict::Sign(Turn::Positive));
    }
    if hi < 0.0 {
        return Ok(Verdict::Sign(Turn::Negative));
    }
    // the first and last coefficients are the values of the numerator at the span's ends
    if let (Some(&first), Some(&last)) = (values.first(), values.last()) {
        let trusted = TRUST * lo.abs().max(hi.abs());
        let opposed = (first > trusted && last < -trusted) || (first < -trusted && last > trusted);
        if opposed {
            return Ok(Verdict::Mixed);
        }
    }
    if depth >= MAX_SUBDIVISIONS {
        return Ok(Verdict::Unproven);
    }
    let Some((left, right)) = split(pts) else {
        return Ok(Verdict::Unproven);
    };
    let a = span_verdict(&left, centre, normal, depth + 1, pay)?;
    if a == Verdict::Mixed {
        return Ok(a);
    }
    Ok(a.and(span_verdict(&right, centre, normal, depth + 1, pay)?))
}

/// The two Bezier pieces of `pts` split at the middle of its parameter range (de Casteljau).
/// Homogeneous points split linearly, so the weights go with the points.
fn split(pts: &[Hom]) -> Option<(Vec<Hom>, Vec<Hom>)> {
    let mut row = pts.to_vec();
    let mut left = vec![*row.first()?];
    let mut right = vec![*row.last()?];
    while row.len() > 1 {
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(&(a, aw), &(b, bw))| {
                (
                    [
                        0.5 * (a[0] + b[0]),
                        0.5 * (a[1] + b[1]),
                        0.5 * (a[2] + b[2]),
                    ],
                    0.5 * (aw + bw),
                )
            })
            .collect();
        left.push(*row.first()?);
        right.push(*row.last()?);
    }
    right.reverse();
    Some((left, right))
}

pub(super) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A span `x = 1`, `y(t)` of the given Bezier values, about the origin with normal `z`:
    /// then `g = x y' - y x' = y'`.
    fn column(y: &[f64]) -> Vec<Hom> {
        y.iter().map(|&y| ([1.0, y, 0.0], 1.0)).collect()
    }

    const NORMAL: [f64; 3] = [0.0, 0.0, 1.0];

    /// The verdict on `span` and what it paid.
    fn asked(span: Vec<Hom>) -> (Verdict, u64) {
        let mut steps = 0;
        let mut pay = |n| {
            steps += n;
            Ok(())
        };
        let v = verdict(&[span], [0.0; 3], NORMAL, &mut pay).unwrap();
        (v, steps)
    }

    #[test]
    fn a_span_touching_zero_inside_is_unproven_at_the_limit_and_counts_its_splits() {
        // y = (t - 1/3)^3, so g = 3 (t - 1/3)^2 >= 0 with a double root: no split ever shows
        // a coefficient of each sign at its ends, and every piece over the root keeps a
        // negative coefficient
        let span = column(&[-1.0 / 27.0, 2.0 / 27.0, -4.0 / 27.0, 8.0 / 27.0]);
        let (v, steps) = asked(span);
        assert_eq!(v, Verdict::Unproven);
        // one piece over the root at each depth, and its sibling that is decided: the span, then
        // two pieces for each of the MAX_SUBDIVISIONS splits
        assert_eq!(steps, 1 + 2 * MAX_SUBDIVISIONS as u64);
    }

    #[test]
    fn a_span_with_a_simple_root_is_proved_mixed_once_a_split_separates_it() {
        // y = t^2 - 2t/3, g = 2t - 2/3: root at 1/3, negative before and positive after
        let span = column(&[0.0, -1.0 / 3.0, 1.0 / 3.0]);
        let (v, steps) = asked(span);
        assert_eq!(v, Verdict::Mixed);
        assert!(steps <= 3, "steps {steps}");
    }

    #[test]
    fn a_span_turning_one_way_is_proved_with_one_step() {
        // a line passing the origin on its left: g > 0 everywhere
        let span = vec![([1.0, -1.0, 0.0], 1.0), ([1.0, 1.0, 0.0], 1.0)];
        let (v, steps) = asked(span);
        assert_eq!(v, Verdict::Sign(Turn::Positive));
        assert_eq!(steps, 1);
    }

    #[test]
    fn a_stop_between_two_spans_ends_the_proof_as_a_stop() {
        let span = vec![([1.0, -1.0, 0.0], 1.0), ([1.0, 1.0, 0.0], 1.0)];
        let mut left = 3;
        let mut pay = |_| {
            left -= 1;
            if left == 0 {
                Err(LocalError::Stopped)
            } else {
                Ok(())
            }
        };
        let got = verdict(&vec![span; 5], [0.0; 3], NORMAL, &mut pay);
        assert!(matches!(got, Err(LocalError::Stopped)));
        assert_eq!(left, 0, "nothing is read after it");
    }
}
