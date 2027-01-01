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
//! - where the knot has the degree's multiplicity, as a continuation's has, each side is one
//!   polynomial's own Bezier points there, and its derivative of order `r` reads the first
//!   `r + 1` of them, whose blossoms have `r` arguments past the knot at most. So that side's
//!   error is at most `(1 + 2 e / h)^r` times larger, `e` its own span and `h` the other side's:
//!   much on a long span continued from a short one, next to nothing on a short span beside a
//!   long one. Read as if either side could be the long continuation, to the degree's power,
//!   the limit beside a span of `1 / 5000` of its neighbour was 600 times a first derivative
//!   that went from 60 to 36 (row `PF12647`);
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
///
/// Each span comes with what its own points' rounding is grown by past `held`'s.
fn limit(held: Held, spans: &[(f64, f64)], degree: usize, r: usize, size: f64) -> f64 {
    let terms: f64 = spans
        .iter()
        .map(|&(h, grown)| {
            (0..r).fold(grown, |m, k| {
                m * (2.0 * degree.saturating_sub(k) as f64 / h)
            })
        })
        .sum();
    gamma(held.operations) * held.growth * terms * size
}

/// How many times larger than its span's points a blossom's rounding may be, `levels` of its
/// arguments being `ratio` spans past it (module docs).
fn grown(ratio: f64, levels: usize) -> f64 {
    (0..levels).fold(1.0, |m, _| m * (1.0 + 2.0 * ratio))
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
            d.is_nan() || d > limit(held, &[(self.span, 1.0)], self.degree, r, size)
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
    /// How the points of both sides are held, but for what each side is grown by where the
    /// knot is `full`.
    held: Held,
    /// Whether the knot has the degree's multiplicity at least: each side is Bezier there.
    full: bool,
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
        let full = to - from >= self.degree();
        let first = self.held(below.first());
        let held = if full {
            // each side's own, by the order read ([`Across::rounding`])
            Held {
                growth: 1.0,
                ..first
            }
        } else {
            (below.first()..=above.first() + self.degree())
                .map(|i| self.held(i))
                .fold(first, |m, h| Held {
                    operations: m.operations,
                    growth: m.growth.max(h.growth),
                })
        };
        Ok(Some(Across {
            below,
            above,
            spans: [t - a, b - t],
            degree: self.degree(),
            held,
            full,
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
        // A last span on its own Bezier points is grown only as one continued from the span
        // before it, all of its points' arguments past the knot between them.
        if let Some(own) = self.end_span_growth(last) {
            return Ok(Some(AtEnd {
                inside,
                span: (t - next).abs(),
                degree: self.degree(),
                held: Held {
                    growth: own,
                    ..first
                },
            }));
        }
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

    /// What the last (else first) span's points may be grown by as that of the span beside it
    /// continued, where the knot between them has the degree's multiplicity; `None` elsewhere.
    fn end_span_growth(&self, last: bool) -> Option<f64> {
        let u = self.knots();
        let (low, high) = self.ends();
        // the knot between the two spans, and the one past it
        let (at, times, far) = if last {
            let to = u.partition_point(|&k| k < high);
            let at = *u.get(to.checked_sub(1)?)?;
            let from = u.partition_point(|&k| k < at);
            (at, to - from, u.get(from.checked_sub(1)?).copied()?)
        } else {
            let from = u.partition_point(|&k| k <= low);
            let at = *u.get(from)?;
            let to = u.partition_point(|&k| k <= at);
            (at, to - from, u.get(to).copied()?)
        };
        if !(low < at && at < high) || times < self.degree() {
            return None;
        }
        let end = if last { high } else { low };
        Some(grown((end - at).abs() / (at - far).abs(), self.degree()))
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
            growth: grown(ratio, p),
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
        let [below, above] = self.spans;
        let of = |own: f64, other: f64| {
            let levels = if self.full { r } else { 0 };
            (own, grown(own / other, levels))
        };
        let spans = [of(below, above), of(above, below)];
        limit(held, &spans, self.degree, r, size)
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

    /// `f` on `[0, h]` and `g` on `[h, 1 + h]`, cubics given by their Bezier heights.
    fn beside(h: f64, f: [f64; 4], g: [f64; 3]) -> NurbsCurve<1> {
        let end = 1.0 + h;
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, h, h, h, end, end, end, end]).unwrap();
        let points = f.iter().chain(&g).map(|&y| [y]).collect();
        NurbsCurve::new(k, points, None).unwrap()
    }

    /// A line of slope 36 on a span as short as `h`, then one of slope 60 on a span of 1: the
    /// step is one of the curve however short the first is, and the same line carried on has
    /// none. So has a bend that starts at the knot.
    #[test]
    fn a_step_beside_a_short_span_is_no_rounding() {
        for h in [0.3, 1e-2, 1.7e-4, 1e-6] {
            let line = |at: f64, slope: f64| at + slope * h / 3.0;
            let (a, b) = (line(5.0, 36.0), line(line(5.0, 36.0), 36.0));
            let at = 5.0 + 36.0 * h;
            let on = |slope: f64| [at + slope / 3.0, at + 2.0 * slope / 3.0, at + slope];
            let short = [5.0, a, b, at];
            assert!(beside(h, short, on(60.0)).steps::<1>(h).unwrap(), "{h}");
            assert!(!beside(h, short, on(36.0)).steps::<3>(h).unwrap(), "{h}");
            // the same heights the other way round
            let back = |g: [f64; 3], f: [f64; 4]| {
                let end = 1.0 + h;
                let k = KnotVector::new(
                    3,
                    vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, end, end, end, end],
                )
                .unwrap();
                let points = g.iter().rev().chain(f.iter().rev()).map(|&y| [y]).collect();
                NurbsCurve::<1>::new(k, points, None).unwrap()
            };
            assert!(back(on(60.0), short).steps::<1>(1.0).unwrap(), "{h}");
            assert!(!back(on(36.0), short).steps::<3>(1.0).unwrap(), "{h}");
            // y'' goes from 0 to 6: 3 (s - h)^2 past the knot
            let mut bent = on(36.0);
            bent[1] += 1.0;
            bent[2] += 3.0;
            let bent = beside(h, short, bent);
            assert!(!bent.steps::<1>(h).unwrap(), "{h}");
            if h > 1e-5 {
                assert!(bent.steps::<2>(h).unwrap(), "{h}");
            }
        }
    }

    /// A short end span's polynomial continued over a span thousands of times longer carries its
    /// points' rounding with it, magnified, and still steps nowhere.
    #[test]
    fn a_short_end_span_continued_far_does_not_step() {
        let c = |h: f64| {
            let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, h, h, h, h]).unwrap();
            // an arc of radius 5 about (30, -20), as far as h
            let at = |t: f64| [30.1 + 5.0 * t, -20.3 + 2.5 * t * t - 0.7 * t * t * t];
            // its Bezier points, by the polynomial's own blossom
            let blossom = |a: f64, b: f64, c: f64| {
                let (s, q, p) = ((a + b + c) / 3.0, (a * b + b * c + c * a) / 3.0, a * b * c);
                [30.1 + 5.0 * s, -20.3 + 2.5 * q - 0.7 * p]
            };
            let points = vec![at(0.0), blossom(0.0, 0.0, h), blossom(0.0, h, h), at(h)];
            NurbsCurve::new(k, points, None).unwrap()
        };
        for h in [1e-2, 1e-3, 1.7e-4] {
            for ratio in [1.0, 60.0, 600.0, 4800.0] {
                let long = ratio * h;
                let on = c(h).extended(Extent1d::new(-long, h).unwrap()).unwrap();
                assert!(!on.steps::<3>(0.0).unwrap(), "{h} by {long} below");
                let on = c(h)
                    .extended(Extent1d::new(0.0, h + long).unwrap())
                    .unwrap();
                assert!(!on.steps::<3>(h).unwrap(), "{h} by {long} above");
            }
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
