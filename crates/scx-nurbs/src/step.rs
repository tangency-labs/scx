// Written for solidcorex (88 "PF655 as built", the joints of a continued base). Apache-2.0.
//! Whether a derivative steps at a knot, or only the representation has a knot there.
//!
//! A knot of multiplicity `m` in degree `p` allows a step in the derivatives of order
//! `p - m + 1` and up. It does not make one: the knot [`NurbsCurve::extended`] leaves at an
//! old end has multiplicity `p` and one polynomial on both sides.
//!
//! The step of the derivative of order `r` is linear in the control points, its coefficients
//! those of the basis from the two sides: `sum_i (N_i^(r)(t+) - N_i^(r)(t-)) P_i`. For a
//! surface it is that sum on every line of the net across the knot, so the whole knot line is
//! decided by the net and nothing is sampled. A rational one is read on its homogeneous points:
//! smooth there, it is smooth.
//!
//! # What is rounding
//!
//! A sum counts as a step when it is larger than rounding can make the sum of one polynomial:
//!
//! - the sum of `|N_i^(r)|` on a side, and of the terms it is computed from, is at most
//!   `prod_(k < r) 2 (p - k) / h`, with `h` the span on that side (each order divides by a knot
//!   difference that covers the span);
//! - a control point of the continuation is a blossom of the end span's polynomial: a point of
//!   `p` levels, each an affine sum whose factors' sizes add up to at most `1 + 2 e / h`, with
//!   `e` the length continued and `h` the end span. So its error is that many times larger than
//!   the points' ([`KnotVector::held`]);
//! - the operations are counted, and the points are at most the largest of the net.
//!
//! So the limit follows from the size of the points, the knots and the degree. A step under it
//! is taken for rounding though it may be real. The answer is for choosing where to cut, and
//! never a premise of a bound: a bound has to hold each side's own piece, whatever is said here.

use scx_num::certified::gamma;

use crate::basis::BasisJet;
use crate::{Approach, KnotVector, NurbsCurve, Result};

/// The rounding a stored control point may have: so many operations, on terms so many times
/// larger than the points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Held {
    operations: usize,
    growth: f64,
}

impl Held {
    /// A point both hold: one of a surface's net, continued along both directions.
    #[must_use]
    pub fn and(self, other: Self) -> Self {
        Self {
            operations: self.operations + other.operations,
            growth: self.growth * other.growth,
        }
    }

    /// The rounding neither of the two passes.
    #[must_use]
    pub fn wider(self, other: Self) -> Self {
        Self {
            operations: self.operations.max(other.operations),
            growth: self.growth.max(other.growth),
        }
    }
}

/// The largest size a derivative of order `r` that is zero (or a step that is) can have by
/// rounding on spans of lengths `spans`, for points of at most `size` (module docs).
fn limit(held: Held, spans: &[f64], degree: usize, r: usize, size: f64) -> f64 {
    let terms: f64 = spans
        .iter()
        .map(|h| (0..r).fold(1.0, |m, k| m * (2.0 * degree.saturating_sub(k) as f64 / h)))
        .sum();
    gamma(held.operations) * held.growth * terms * size
}

/// The derivative of order `r` of the polygon `point` on the basis `b`.
fn derivative<const N: usize>(
    b: &BasisJet<N>,
    r: usize,
    point: impl Fn(usize) -> Option<f64>,
) -> Option<f64> {
    b.row(r)?
        .iter()
        .enumerate()
        .try_fold(0.0, |s, (j, n)| Some(s + n * point(b.first() + j)?))
}

/// An end of the domain read from inside ([`KnotVector::at_end`]).
#[derive(Debug, Clone)]
pub struct AtEnd<const N: usize> {
    inside: BasisJet<N>,
    span: f64,
    degree: usize,
    held: Held,
}

impl<const N: usize> AtEnd<N> {
    /// Whether a derivative of order `from` to `N` of the polygon `point` is there at the end,
    /// larger than one that is zero can come out by rounding (module docs, `line` as
    /// [`Across::rounding`]'s); a sum that is not finite is.
    #[must_use]
    pub fn bends(
        &self,
        from: usize,
        point: impl Fn(usize) -> Option<f64>,
        size: f64,
        line: Option<Held>,
    ) -> bool {
        let held = line.map_or(self.held, |l| self.held.and(l));
        (from..=N).any(|r| {
            let d = derivative(&self.inside, r, &point).map_or(f64::NAN, f64::abs);
            d.is_nan() || d > limit(held, &[self.span], self.degree, r, size)
        })
    }
}

/// An inner knot read from both sides ([`KnotVector::across`]).
#[derive(Debug, Clone)]
pub struct Across<const N: usize> {
    below: BasisJet<N>,
    above: BasisJet<N>,
    /// `h` of the two sides (module docs).
    spans: [f64; 2],
    degree: usize,
    held: Held,
}

impl KnotVector {
    /// The knot `t` from both sides, to derivatives of order `N`; `None` where `t` is not a
    /// knot strictly inside the domain.
    ///
    /// # Errors
    ///
    /// As [`KnotVector::basis_jet`].
    pub fn across<const N: usize>(&self, t: f64) -> Result<Option<Across<N>>> {
        let (low, high) = self.ends();
        let u = self.knots();
        let (from, to) = (
            u.partition_point(|&k| k < t),
            u.partition_point(|&k| k <= t),
        );
        if !(low < t && t < high) || from == to {
            return Ok(None);
        }
        let Some((&a, &b)) = from.checked_sub(1).and_then(|i| u.get(i)).zip(u.get(to)) else {
            return Ok(None);
        };
        let below = self.basis_jet::<N>(t, Approach::Below)?;
        let above = self.basis_jet::<N>(t, Approach::Above)?;
        let held = (below.first()..=above.first() + self.degree())
            .map(|i| self.held(i))
            .fold(self.held(below.first()), |m, h| Held {
                operations: m.operations,
                growth: m.growth.max(h.growth),
            });
        Ok(Some(Across {
            below,
            above,
            spans: [t - a, b - t],
            degree: self.degree(),
            held,
        }))
    }

    /// The end of the domain at its `last` (else first) knot from inside, to derivatives of
    /// order `N`; `None` for a knot vector with no span.
    ///
    /// # Errors
    ///
    /// As [`KnotVector::basis_jet`].
    pub fn at_end<const N: usize>(&self, last: bool) -> Result<Option<AtEnd<N>>> {
        let (low, high) = self.ends();
        let u = self.knots();
        let (t, side) = if last {
            (high, Approach::Below)
        } else {
            (low, Approach::Above)
        };
        let near = if last {
            u.partition_point(|&k| k < t).checked_sub(1)
        } else {
            Some(u.partition_point(|&k| k <= t))
        };
        let Some(&next) = near.and_then(|i| u.get(i)) else {
            return Ok(None);
        };
        let inside = self.basis_jet::<N>(t, side)?;
        let first = self.held(inside.first());
        let held = (inside.first()..=inside.first() + self.degree())
            .map(|i| self.held(i))
            .fold(first, |m, h| Held {
                operations: m.operations,
                growth: m.growth.max(h.growth),
            });
        Ok(Some(AtEnd {
            inside,
            span: (t - next).abs(),
            degree: self.degree(),
            held,
        }))
    }

    /// The rounding control point `i` may have as one of a continuation (module docs): `e / h`
    /// is the largest ratio of two neighbouring spans its function reaches or touches.
    #[must_use]
    pub fn held(&self, i: usize) -> Held {
        let (u, p) = (self.knots(), self.degree());
        let ends = u.get(i).zip(u.get(i + p + 1));
        let mut ratio = 0.0_f64;
        if let Some((&a, &b)) = ends {
            let from = u.partition_point(|&k| k < a).saturating_sub(1);
            let to = u.partition_point(|&k| k <= b);
            let mut last = None;
            for w in u.get(from..=to.min(u.len() - 1)).unwrap_or(u).windows(2) {
                let h = w.last().zip(w.first()).map_or(0.0, |(b, a)| b - a);
                if h > 0.0
                    && let Some(g) = last.replace(h)
                {
                    ratio = ratio.max(h / g).max(g / h);
                }
            }
        }
        Held {
            // Per level of a blossom three for the factor and three for the sum, per level of
            // the basis and its derivatives eight; the sum over the points, the weights'
            // products and quotient, and three per order, in the rest.
            operations: 20 * (p + 1),
            growth: (0..p).fold(1.0, |m, _| m * (1.0 + 2.0 * ratio)),
        }
    }
}

impl<const N: usize> Across<N> {
    /// The largest size the step of the derivative of order `r` of one polynomial can have by
    /// rounding, for points of at most `size` (module docs). `line`, for a surface, is how the
    /// line of the net is held along the knot ([`KnotVector::held`] of the other direction).
    #[must_use]
    pub fn rounding(&self, r: usize, size: f64, line: Option<Held>) -> f64 {
        let held = line.map_or(self.held, |l| self.held.and(l));
        limit(held, &self.spans, self.degree, r, size)
    }

    /// Whether a derivative of order 1 to `N` of the polygon `point` steps at the knot by more
    /// than [`Self::rounding`]; a sum that is not finite does.
    #[must_use]
    pub fn steps(
        &self,
        point: impl Fn(usize) -> Option<f64>,
        size: f64,
        line: Option<Held>,
    ) -> bool {
        (1..=N).any(|r| {
            let step = derivative(&self.above, r, &point)
                .zip(derivative(&self.below, r, &point))
                .map_or(f64::NAN, |(a, b)| (a - b).abs());
            step.is_nan() || step > self.rounding(r, size, line)
        })
    }
}

impl<const D: usize> NurbsCurve<D> {
    /// Whether a derivative of order 1 to `N` of the curve steps at `t`: `false` where `t` is no
    /// inner knot, or one the curve is smooth across to rounding (module docs of `step`). For
    /// choosing where to cut, never a premise of a bound.
    ///
    /// # Errors
    ///
    /// As [`KnotVector::basis_jet`].
    pub fn steps<const N: usize>(&self, t: f64) -> Result<bool> {
        let Some(across) = self.knot_vector().across::<N>(t)? else {
            return Ok(false);
        };
        let points = self.weighted_points().unwrap_or_else(|| self.points());
        let size = points.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
        let by_points = (0..D).any(|k| {
            across.steps(
                |i| points.get(i).and_then(|p| p.get(k)).copied(),
                size,
                None,
            )
        });
        Ok(by_points
            || self.weights().is_some_and(|w| {
                let size = w.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
                across.steps(|i| w.get(i).copied(), size, None)
            }))
    }
}

#[cfg(test)]
mod tests {
    use scx_num::extent1d::Extent1d;

    use super::*;

    fn cubic() -> NurbsCurve<2> {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
        let p = vec![[0.0, 0.0], [1.0, 2.0], [2.0, -1.0], [3.0, 5.0], [4.0, 0.0]];
        NurbsCurve::new(k, p, Some(vec![1.0, 0.8, 1.3, 0.9, 1.0])).unwrap()
    }

    #[test]
    fn a_continued_end_does_not_step_and_a_knot_of_the_curve_does() {
        for past in [0.01, 0.5, 5.0] {
            let c = cubic()
                .extended(Extent1d::new(-past, 2.0 + past).unwrap())
                .unwrap();
            assert_eq!(c.knot_vector().multiplicity(2.0), 3);
            for (t, want) in [(0.0, false), (1.0, true), (2.0, false), (1.5, false)] {
                assert_eq!(c.steps::<3>(t).unwrap(), want, "{t} past {past}");
            }
        }
        // The simple knot's first two derivatives are continuous.
        assert!(!cubic().steps::<2>(1.0).unwrap());
    }

    /// A polynomial split at a knot, one control point moved so that the third derivative's
    /// step is a factor of the limit: just under it is rounding, just over it a step.
    #[test]
    fn the_limit_is_between_a_step_just_under_it_and_one_just_over() {
        // x^3 on [0, 1] and [1, 2] in Bezier points; its step at 1 is exactly zero.
        let k = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        )
        .unwrap();
        let ys = [0.0, 0.0, 0.0, 1.0, 2.0, 4.0, 8.0];
        let across = k.across::<3>(1.0).unwrap().unwrap();
        // The last point enters the third derivative alone, six times.
        let limit = across.rounding(3, 8.0, None);
        assert!(limit > 0.0 && limit < 1e-8, "{limit}");
        for (factor, want) in [(0.0, false), (0.9, false), (1.1, true), (-1.1, true)] {
            let moved = |i: usize| {
                let y = *ys.get(i)?;
                Some(if i == 6 { y + factor * limit / 6.0 } else { y })
            };
            assert_eq!(across.steps(moved, 8.0, None), want, "{factor}");
        }
    }

    #[test]
    fn the_corner_of_a_polyline_steps_and_a_point_on_its_line_does_not() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 3.0, 3.0]).unwrap();
        let line = |y| NurbsCurve::new(k.clone(), vec![[0.0, 0.0], [1.0, 1.0], [3.0, y]], None);
        assert!(!line(3.0).unwrap().steps::<3>(1.0).unwrap());
        assert!(line(3.001).unwrap().steps::<3>(1.0).unwrap());
    }
}
