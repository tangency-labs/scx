// Written for solidcorex. Apache-2.0.
//! A curve cut to a parameter range, clamped, split at its C0 knots, joined end to end with
//! another, and continued past an end along its tangent (research 81 §52, NC1).
//!
//! Every operation returns a new curve and keeps the parameter: a piece of a curve is the
//! curve over the piece's range, at the same parameters.
//!
//! - [`NurbsCurve::trimmed`]: the curve over a range inside its domain, by
//!   [`NurbsCurve::split`] at each end strictly inside it. A cut at a knot of multiplicity
//!   `p` inserts nothing, and the piece then evaluates bit for bit as the curve does.
//! - [`NurbsCurve::clamped`]: the same curve with end knots of multiplicity `p + 1`.
//! - [`NurbsCurve::split_at_c0`] and [`NurbsCurve::split_at_corners`]: the pieces between
//!   interior knots of multiplicity `p` (all of them, or those where the tangent turns), bit
//!   for bit (no knot is inserted).
//! - [`NurbsCurve::joined`]: this curve followed by another whose start lies within a stated
//!   gap of this one's end ([`NurbsError::EndsApart`] past it). The joint is a knot of
//!   multiplicity `p`.
//! - [`NurbsCurve::extended_linearly`]: the curve continued past an end by the straight
//!   line of its end tangent, at the end's speed, so C1 across the joint.
//!
//! | solidcore at the pin (`BSplineCurve`) | here |
//! |---|---|
//! | `trim` (`Trim`), with snapping within `100` scaled zeros, the zone tolerance's short end spans removed, `TrimMode` | [`NurbsCurve::trimmed`]: the exact cut, no snapping and no span removal; the pin's edge trim with both is [`crate::zone_trim`] (`zone_trimmed`, and `zone_range` for `IntervalOnly`) |
//! | `subdivide_at_discontinuity` (`SubdivideAtDiscontinuity`) at `C0` | [`NurbsCurve::split_at_c0`] (by multiplicity) and [`NurbsCurve::split_at_corners`] (by the turn of the tangent) |
//! | `split_sharp_ends` (cuts off an end whose radius of curvature fails `AssertValid` test 14) | `scx_curve::split_sharp_ends`, on the certified curve check (it needs scx-curve's `ShapeCheck`; PF2083) |
//! | `join_with` (`JoinWith`): an end of each, a gap defaulting to `1000 * SM_EFF_ZERO_SQRT` times the lengths, two lines merged into one, `create_by_joining` otherwise, `EndsApart` | [`NurbsCurve::joined`]: this end to the next start (reverse a curve first with [`NurbsCurve::reversed`]), the gap given, a typed [`NurbsError::EndsApart`]; two lines are merged by [`NurbsCurve::remove_knot`] at the joint |
//! | `create_extended_curve` with `G1` (`N_CrvEvalUnboundedPtsAndDerivs`) | [`NurbsCurve::extended_linearly`]; `CInfinity` is [`NurbsCurve::extended`] |

use scx_num::extent1d::Extent1d;

use crate::curve::{Factors, MISSING_POINT, check_finite, check_weights};
use crate::{Approach, KnotVector, NurbsCurve, NurbsError, Result};

impl<const D: usize> NurbsCurve<D> {
    /// The curve over `range`, on the same parameter: split at each end of `range` strictly
    /// inside the domain ([`NurbsCurve::split`]); an end equal to the domain's is kept as it
    /// is (clamped or not). `range` equal to the domain gives the curve, cloned.
    ///
    /// Where an end of `range` is a knot of multiplicity `p` (or the domain's end), nothing
    /// is inserted there, and the piece evaluates bit for bit as the curve does on `range`;
    /// elsewhere the inserted points round once per level of A5.1. The work is that of the spans
    /// in `range` and one past each cut, not of the whole curve.
    ///
    /// # Errors
    ///
    /// [`NurbsError::ParameterOutside`] where `range` reaches past the domain (the end
    /// named), [`NurbsError::EmptyDomain`] for a `range` of one value, and the split's own.
    pub fn trimmed(&self, range: Extent1d) -> Result<Self> {
        self.trimmed_with(range, Factors::Complement)
    }

    /// [`NurbsCurve::trimmed`] inserting the cuts with the direct factors
    /// ([`NurbsCurve::insert_knot_direct`], the pin's guide-curve restriction, PF1828).
    ///
    /// # Errors
    ///
    /// Those of [`NurbsCurve::trimmed`].
    pub fn trimmed_direct(&self, range: Extent1d) -> Result<Self> {
        self.trimmed_with(range, Factors::Direct)
    }

    fn trimmed_with(&self, range: Extent1d, factors: Factors) -> Result<Self> {
        let domain = self.domain();
        let (lo, hi) = (range.min(), range.max());
        for end in [lo, hi] {
            if !end.is_finite() {
                return Err(NurbsError::ParameterNotFinite { parameter: end });
            }
            if end < domain.min() || end > domain.max() {
                return Err(NurbsError::ParameterOutside {
                    parameter: end,
                    domain: [domain.min(), domain.max()],
                });
            }
        }
        if lo == hi {
            return Err(NurbsError::EmptyDomain { at: lo });
        }
        let near = self.around(lo, hi)?;
        let of = near.as_ref().unwrap_or(self);
        // Only the cuts needed, and no copy before a single cut (the same work as two splits).
        match (lo > domain.min(), hi < domain.max()) {
            (true, true) => Ok(of.split_with(lo, factors)?.1.split_with(hi, factors)?.0),
            (true, false) => Ok(of.split_with(lo, factors)?.1),
            (false, true) => Ok(of.split_with(hi, factors)?.0),
            (false, false) => Ok(self.clone()),
        }
    }

    /// Which control points [`NurbsCurve::trimmed`] keeps over `[a, b]`, for `a < b` in the domain,
    /// where neither cut inserts a knot: each end is the domain's or a knot of multiplicity `p`.
    /// `None` where a cut inserts one, so that the piece has points of its own.
    // perf: four binary searches and no copy, however long the curve.
    pub(crate) fn uncut_points(&self, a: f64, b: f64) -> Option<core::ops::Range<usize>> {
        let (p, knots, domain) = (self.degree(), self.knots(), self.domain());
        // The indices of the copies of `u`, when there are enough of them.
        let copies = |u: f64| {
            let (first, after) = (
                knots.partition_point(|&k| k < u),
                knots.partition_point(|&k| k <= u),
            );
            (after - first >= p).then_some((first, after))
        };
        let from = if a > domain.min() {
            copies(a)?.1.checked_sub(p + 1)?
        } else {
            0
        };
        let to = if b < domain.max() {
            copies(b)?.0
        } else {
            self.points().len()
        };
        Some(from..to)
    }

    /// The same curve on end knots of multiplicity `p + 1`, so it starts and ends at its
    /// first and last control points; the curve, cloned, when it is clamped already.
    ///
    /// An end that is not clamped gets the control points it has once its end is a knot of
    /// multiplicity `p`: the end piece's blossoms at knots inside the domain, so the curve on its
    /// domain is the same polynomial, up to their rounding. Points whose knots are not moved are
    /// kept bit for bit, and nothing is formed past the domain, where a rational curve's weight may
    /// not be positive.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsCurve::new`] and [`NurbsCurve::from_homogeneous`] for a point that is not
    /// finite, or a weight that is not positive by its rounding.
    pub fn clamped(&self) -> Result<Self> {
        let p = self.degree();
        let knots = self.knots();
        let (a, b) = (self.domain().min(), self.domain().max());
        let high_clamped = knots.iter().rev().take(p + 1).all(|&k| k == b);
        let low_clamped = knots.iter().take(p + 1).all(|&k| k == a);
        let mut curve = self.clone();
        if !high_clamped {
            curve = curve.clamped_high()?;
        }
        if !low_clamped {
            curve = curve.reversed().clamped_high()?.reversed();
        }
        Ok(curve)
    }

    /// The interior knots of multiplicity `p`, where the curve is only C0 by its knots, in
    /// increasing order.
    #[must_use]
    pub fn c0_knots(&self) -> Vec<f64> {
        let (a, b) = (self.domain().min(), self.domain().max());
        let p = self.degree();
        self.knot_vector()
            .breakpoints()
            .filter(|&(k, m)| a < k && k < b && m >= p)
            .map(|(k, _)| k)
            .collect()
    }

    /// The pieces of the curve between its interior knots of multiplicity `p`
    /// ([`NurbsCurve::c0_knots`]), in order; one piece, the curve cloned, when there are
    /// none. No knot is inserted, so each piece evaluates bit for bit as the curve does.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsCurve::split`] (none for a built curve, which has a non-empty span on
    /// each side of an interior knot).
    pub fn split_at_c0(&self) -> Result<Vec<Self>> {
        self.split_at_knots(&self.c0_knots())
    }

    /// [`NurbsCurve::split_at_c0`] at the C0 knots where the curve turns: where the
    /// directions of the first derivatives from below and from above make an angle above
    /// `min_turn` (radians), or where either derivative is zero (it gives no direction, so
    /// the knot is taken as a corner: a split keeps the curve, so it loses nothing).
    ///
    /// The angle is `2 atan2(|a - b|, |a + b|)` of the unit derivatives `a` and `b` (Kahan's
    /// form, accurate near zero and near a half turn); a straight knot reads zero, or a
    /// rounding of it.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `min_turn` that is negative, infinite or NaN; the
    /// derivatives' and the splits' own.
    pub fn split_at_corners(&self, min_turn: f64) -> Result<Vec<Self>> {
        if !(min_turn.is_finite() && min_turn >= 0.0) {
            return Err(NurbsError::Tolerance { value: min_turn });
        }
        let mut corners = Vec::new();
        for u in self.c0_knots() {
            let [_, below] = self.derivs::<2>(u, Approach::Below)?;
            let [_, above] = self.derivs::<2>(u, Approach::Above)?;
            if turn(below, above).is_none_or(|t| t > min_turn) {
                corners.push(u);
            }
        }
        self.split_at_knots(&corners)
    }

    /// The pieces between `cuts`, increasing parameters strictly inside the domain.
    fn split_at_knots(&self, cuts: &[f64]) -> Result<Vec<Self>> {
        let mut pieces = Vec::with_capacity(cuts.len() + 1);
        let mut rest = self.clone();
        for &u in cuts {
            let (left, right) = rest.split(u)?;
            pieces.push(left);
            rest = right;
        }
        pieces.push(rest);
        Ok(pieces)
    }

    /// This curve followed by `next`: one curve, `self` on its own domain `[a, b]` and `next`
    /// moved along the parameter to start at `b` (its knots plus `b - c` for its domain
    /// `[c, d]`, exact when `c = b`, as for the pieces of a split).
    ///
    /// The end of `self` and the start of `next` must lie within `gap` of each other. Unless
    /// they are equal, both are replaced by their midpoint, so each curve moves by at most
    /// half their distance, and only near the joint (the basis is non-negative and sums to
    /// one). The joint is an interior knot of multiplicity `p`, and the curve is C0 there;
    /// [`NurbsCurve::remove_knot`] at the joint, within a tolerance, makes it smoother where
    /// the curves allow (two collinear lines become one line).
    ///
    /// The lower-degree curve is raised to the other's degree ([`NurbsCurve::elevate`]). A
    /// rational curve joins with its weights, the other taken with unit weights; `next`'s
    /// weights are all multiplied by `w / w'`, the last weight of `self` over the first of
    /// `next`, which does not change its points, so the joint takes the one weight `w`.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `gap` that is negative or not finite;
    /// [`NurbsError::Unclamped`] where the end of `self` or the start of `next` is not
    /// clamped (clamp it first with [`NurbsCurve::clamped`]);
    /// [`NurbsError::EndsApart`] for ends further apart than `gap`; those of the elevation,
    /// and of building the curve (shifted knots that round together past the degree).
    pub fn joined(&self, next: &Self, gap: f64) -> Result<Self> {
        if !(gap.is_finite() && gap >= 0.0) {
            return Err(NurbsError::Tolerance { value: gap });
        }
        if !self.clamped_at(Approach::Above) || !next.clamped_at(Approach::Below) {
            return Err(NurbsError::Unclamped);
        }
        let end = *self.points().last().ok_or(MISSING_POINT)?;
        let start = *next.points().first().ok_or(MISSING_POINT)?;
        let distance = norm(zip(end, start, |x, y| x - y));
        if distance.is_nan() || distance > gap {
            return Err(NurbsError::EndsApart { distance, gap });
        }
        let p = self.degree().max(next.degree());
        let first = self.elevate(p - self.degree())?;
        let second = next.elevate(p - next.degree())?;

        let joint: [f64; D] = if end == start {
            end
        } else {
            zip(end, start, |x, y| 0.5 * x + 0.5 * y)
        };

        let shift = self.domain().max() - next.domain().min();
        let mut knots: Vec<f64> = first.knots().to_vec();
        knots.pop();
        knots.extend(second.knots().iter().skip(p + 1).map(|&k| k + shift));
        let knots = KnotVector::new(p, knots)?;

        let (n1, n2) = (first.points().len(), second.points().len());
        let mut points = Vec::with_capacity(n1 + n2 - 1);
        points.extend_from_slice(first.points().get(..n1 - 1).ok_or(MISSING_POINT)?);
        points.push(joint);
        points.extend_from_slice(second.points().get(1..).ok_or(MISSING_POINT)?);

        if !(first.is_rational() || second.is_rational()) {
            return Self::new(knots, points, None);
        }
        // The homogeneous points: those of `self` as they are, those of `next` scaled with
        // their weights (a point times its scaled weight), the joint's with the end weight.
        let (w1, h1) = homogeneous(&first);
        let (w2, h2) = homogeneous(&second);
        let w_end = *w1.last().ok_or(MISSING_POINT)?;
        let w_start = *w2.first().ok_or(MISSING_POINT)?;
        let scale = w_end / w_start;
        let mut weights = Vec::with_capacity(n1 + n2 - 1);
        weights.extend_from_slice(w1.get(..n1 - 1).ok_or(MISSING_POINT)?);
        weights.push(w_end);
        weights.extend(w2.iter().skip(1).map(|&w| w * scale));
        let mut weighted = Vec::with_capacity(n1 + n2 - 1);
        weighted.extend_from_slice(h1.get(..n1 - 1).ok_or(MISSING_POINT)?);
        weighted.push(if end == start {
            *h1.last().ok_or(MISSING_POINT)?
        } else {
            joint.map(|x| x * w_end)
        });
        if scale == 1.0 {
            weighted.extend_from_slice(h2.get(1..).ok_or(MISSING_POINT)?);
        } else {
            let tail = second.points().get(1..).ok_or(MISSING_POINT)?;
            let tail_w = weights.get(n1..).ok_or(MISSING_POINT)?;
            weighted.extend(tail.iter().zip(tail_w).map(|(q, &w)| q.map(|x| x * w)));
        }
        knots.check_continuous()?;
        if knots.point_count() != points.len() {
            return Err(MISSING_POINT);
        }
        check_weights(&weights, points.len())?;
        check_finite(&weighted)?;
        Ok(Self::from_valid_parts(
            knots,
            points,
            Some((weights, weighted)),
        ))
    }

    /// Whether the end of the domain on `side` (`Below`: the start, `Above`: the end) has
    /// `p + 1` equal knots.
    fn clamped_at(&self, side: Approach) -> bool {
        let p1 = self.degree() + 1;
        let knots = self.knots();
        match side {
            Approach::Below => {
                let a = self.domain().min();
                knots.iter().take(p1).all(|&k| k == a)
            }
            Approach::Above => {
                let b = self.domain().max();
                knots.iter().rev().take(p1).all(|&k| k == b)
            }
        }
    }

    /// The same curve over a domain that covers `to`, continued past each end `to` reaches
    /// beyond by the straight line of its tangent there, at the end's speed: past the end
    /// `b`, `C(b) + (t - b) C'(b)`, so the curve is C1 across the joint (a knot of
    /// multiplicity `p`) and straight past it. An end `to` does not pass is kept; a `to`
    /// inside the domain gives the curve, cloned.
    ///
    /// The curve on its own domain is unchanged, its points and knots bit for bit where the
    /// continued end is clamped (an unclamped end is clamped first, [`NurbsCurve::clamped`]);
    /// a rational curve's line is written with the end's weight throughout, so its weights
    /// are kept bit for bit too. The line's points are `C(b) + (i (e - b) / p) C'(b)`, one
    /// rounding of each product and sum.
    ///
    /// # Errors
    ///
    /// [`NurbsError::ZeroTangent`] for an end whose first derivative is zero; those of the
    /// clamping, the derivative and the join.
    pub fn extended_linearly(&self, to: Extent1d) -> Result<Self> {
        let domain = self.domain();
        let mut curve = self.clone();
        if to.max() > domain.max() {
            curve = curve.line_past_high(to.max())?;
        }
        if to.min() < domain.min() {
            curve = curve.reversed().line_past_high(-to.min())?.reversed();
        }
        Ok(curve)
    }

    /// The curve followed by its tangent line from the high end `b` to `e > b`.
    fn line_past_high(&self, e: f64) -> Result<Self> {
        let curve = if self.clamped_at(Approach::Above) {
            self.clone()
        } else {
            self.clamped()?
        };
        let b = curve.domain().max();
        let p = curve.degree();
        let [_, d] = curve.derivs::<2>(b, Approach::Below)?;
        if d.iter().all(|&x| x == 0.0) {
            return Err(NurbsError::ZeroTangent { parameter: b });
        }
        let end = *curve.points().last().ok_or(MISSING_POINT)?;
        let step = (e - b) / p as f64;
        let points: Vec<[f64; D]> = (0..=p)
            .map(|i| {
                let s = i as f64 * step;
                zip(end, d, |x, y| x + s * y)
            })
            .collect();
        let knots = core::iter::repeat_n(b, p + 1)
            .chain(core::iter::repeat_n(e, p + 1))
            .collect();
        let weights = curve
            .weights()
            .and_then(|w| w.last())
            .map(|&w| vec![w; p + 1]);
        let line = Self::new(KnotVector::new(p, knots)?, points, weights)?;
        curve.joined(&line, 0.0)
    }
}

/// `|v|`, scaled so that it neither overflows nor underflows before the square root.
pub(crate) fn norm<const D: usize>(v: [f64; D]) -> f64 {
    let big = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if big == 0.0 || !big.is_finite() {
        return big;
    }
    big * v.iter().map(|x| (x / big) * (x / big)).sum::<f64>().sqrt()
}

/// The angle between the directions of `a` and `b`, or `None` where either is zero.
fn turn<const D: usize>(a: [f64; D], b: [f64; D]) -> Option<f64> {
    let (na, nb) = (norm(a), norm(b));
    if na == 0.0 || nb == 0.0 || !na.is_finite() || !nb.is_finite() {
        return None;
    }
    let ua = a.map(|x| x / na);
    let ub = b.map(|x| x / nb);
    let diff = norm(zip(ua, ub, |x, y| x - y));
    let sum = norm(zip(ua, ub, |x, y| x + y));
    Some(2.0 * scx_num::fmath::atan2(diff, sum))
}

/// The weights and homogeneous points of `c`, unit weights for a polynomial curve.
fn homogeneous<const D: usize>(c: &NurbsCurve<D>) -> (Vec<f64>, Vec<[f64; D]>) {
    match c.weights().zip(c.weighted_points()) {
        Some((w, h)) => (w.to_vec(), h.to_vec()),
        None => (vec![1.0; c.points().len()], c.points().to_vec()),
    }
}

/// `f` applied to the coordinates of `a` and `b` pairwise.
fn zip<const D: usize>(a: [f64; D], b: [f64; D], f: impl Fn(f64, f64) -> f64) -> [f64; D] {
    let mut out = a;
    for (o, y) in out.iter_mut().zip(b) {
        *o = f(*o, y);
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_base::hash::Rng;

    use super::*;

    /// A curve of `degree` on `n` spans, its inner knots of any multiplicity up to the degree; its
    /// ends clamped or not.
    fn wild(
        rng: &mut Rng,
        degree: usize,
        n: usize,
        rational: bool,
        clamped: bool,
    ) -> NurbsCurve<3> {
        let mut knots = Vec::new();
        let mut at = 0.1;
        let mut push = |times: usize, step: f64| {
            at += step;
            knots.extend(core::iter::repeat_n(at, times));
        };
        for i in 0..=n {
            let end = i == 0 || i == n;
            let times = match (end, clamped) {
                (true, true) => degree + 1,
                _ => 1 + (rng.next_u64() % degree as u64) as usize,
            };
            push(times, 0.05 + rng.next_f64());
        }
        if !clamped {
            for _ in 0..2 * degree {
                push(1, 0.1 + rng.next_f64());
            }
        }
        let knots = KnotVector::new(degree, knots).unwrap();
        let count = knots.point_count();
        let points = (0..count)
            .map(|i| [i as f64, 9.0 * rng.next_f64(), 1e3 + rng.next_f64()])
            .collect();
        let weights = rational.then(|| (0..count).map(|_| 0.3 + rng.next_f64()).collect());
        NurbsCurve::new(knots, points, weights).unwrap()
    }

    /// A trim reads only the spans it keeps and one past each cut, and has the bits of two splits
    /// of the whole curve: cuts at full knots, at lesser ones and between them, on rational and
    /// polynomial curves with and without clamped ends.
    #[test]
    fn a_trim_is_two_splits_of_the_whole_to_the_bit() {
        let mut rng = Rng::new(12183);
        let mut short = 0;
        for i in 0..400 {
            let (degree, n) = (1 + i % 5, 3 + (i / 5) % 40);
            let c = wild(&mut rng, degree, n, i % 2 == 0, i % 3 != 0);
            let d = c.domain();
            let inner: Vec<f64> = c
                .knot_vector()
                .interior_breakpoints()
                .map(|b| b.0)
                .collect();
            let pick = |rng: &mut Rng| match rng.next_u64() % 4 {
                0 | 1 if !inner.is_empty() => inner[rng.next_u64() as usize % inner.len()],
                2 => [d.min(), d.max()][rng.next_u64() as usize % 2],
                _ => d.min() + (d.max() - d.min()) * rng.next_f64(),
            };
            let (a, b) = (pick(&mut rng), pick(&mut rng));
            let (lo, hi) = (a.min(b), a.max(b));
            if lo == hi {
                continue;
            }
            let right = if lo > d.min() {
                c.split(lo).unwrap().1
            } else {
                c.clone()
            };
            let whole = if hi < d.max() {
                right.split(hi).unwrap().0
            } else {
                right
            };
            assert_eq!(
                c.trimmed(Extent1d::new(lo, hi).unwrap()).unwrap(),
                whole,
                "{i}"
            );
            if let Some(near) = c.around(lo, hi).unwrap() {
                short += 1;
                let inside = c.knots().iter().filter(|k| (lo..=hi).contains(*k)).count();
                assert!(near.points().len() <= inside + 2 * degree + 2, "{i}");
            }
        }
        assert!(short > 100, "{short}");
    }

    /// The points a cut keeps are the trimmed curve's to the bit, for every pair of knots: the
    /// domain's ends (clamped or not) and knots of full multiplicity, and none where a cut inserts.
    #[test]
    fn the_points_an_uncut_range_names_are_the_trimmed_curves() {
        let joints = [1.0, 1.0, 1.0, 2.0, 3.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let ends = [
            ([0.0; 4], [6.0; 4]),
            ([-2.0, -1.0, 0.0, 0.0], [6.0, 6.0, 7.0, 7.0]),
        ];
        for (low, high) in ends {
            let knots: Vec<f64> = low.into_iter().chain(joints).chain(high).collect();
            let kv = KnotVector::new(3, knots).unwrap();
            let n = kv.point_count();
            let points: Vec<[f64; 2]> = (0..n).map(|i| [i as f64, (i * i % 7) as f64]).collect();
            let weights: Vec<f64> = (0..n).map(|i| 1.0 + (i % 3) as f64 * 0.3).collect();
            let curves = [
                NurbsCurve::new(kv.clone(), points.clone(), None),
                NurbsCurve::from_homogeneous(kv, points, weights),
            ];
            for c in curves.map(Result::unwrap) {
                let at: Vec<(f64, usize)> = c.knot_vector().breakpoints().collect();
                for (i, &(a, _)) in at.iter().enumerate() {
                    for &(b, _) in &at[i + 1..] {
                        let want = c.trimmed(Extent1d::new(a, b).unwrap()).unwrap();
                        let own = c.uncut_points(a, b).map(|own| &c.points()[own]);
                        let inserts = a == 2.0 || b == 2.0;
                        let want = (!inserts).then_some(want.points());
                        assert_eq!(own, want, "[{a}, {b}]");
                    }
                }
            }
        }
    }
}
