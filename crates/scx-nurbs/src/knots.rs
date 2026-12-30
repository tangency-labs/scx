// Written for solidcorex. Apache-2.0.
//! Knot vectors: validated construction, multiplicity, span finding, insertion and removal.
//!
//! Span finding answers the cases of solidcore's `knots::find_span` (A2.1) at the pin, but
//! exactly: the pin moves a parameter at the domain ends inwards past knots closer than an
//! absolute `1e-12`, which picks a span of the wrong piece for short spans and for knot
//! values far from 1 (`bug:spline-span-off-by-a-piece`). Here a binary search (`partition_point`) gives the span the
//! definition names.

use core::fmt;

use scx_num::extent1d::Extent1d;

use crate::{MAX_DEGREE, NurbsError, Result};

/// Which of the two pieces meeting at a knot a parameter on it belongs to.
///
/// Away from knots both sides give the same span. At a knot `u`, [`Approach::Above`] takes the
/// span `[U[i], U[i+1])` that starts at `u`, and [`Approach::Below`] the span `(U[i], U[i+1]]`
/// that ends there. At a knot of full multiplicity the two sides give the two one-sided
/// limits. At the domain ends both sides take the end span.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Approach {
    /// The span that ends at the parameter: the limit from below.
    Below,
    /// The span that starts at the parameter: the limit from above.
    Above,
}

impl fmt::Display for Approach {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Below => "below",
            Self::Above => "above",
        })
    }
}

/// A non-decreasing knot vector `U[0..=m]` of a degree `p`, with its domain
/// `[U[p], U[m-p]]`.
///
/// Built only by [`KnotVector::new`], which checks that:
/// - `1 <= p <= MAX_DEGREE`;
/// - there are at least `2 (p + 1)` knots, so at least `p + 1` basis functions;
/// - the knots are finite and non-decreasing;
/// - no value repeats more than `p + 1` times;
/// - the domain is not a single value.
///
/// The end knots need not be repeated ([`KnotVector::is_clamped`]); outside the domain each
/// end piece continues as its polynomial.
#[derive(Clone, PartialEq)]
pub struct KnotVector {
    // MAX_DEGREE fits in a byte. Keep both immutable facts in the
    // space previously occupied by the degree on its own.
    degree: u8,
    continuous: bool,
    knots: Vec<f64>,
    /// `[U[p], U[m-p]]`.
    domain: Extent1d,
}

const _: () = assert!(MAX_DEGREE <= u8::MAX as usize);

#[expect(
    clippy::missing_fields_in_debug,
    reason = "continuity is cached from the knots; preserve the knot vector debug representation"
)]
impl fmt::Debug for KnotVector {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("KnotVector")
            .field("degree", &self.degree())
            .field("knots", &self.knots)
            .field("domain", &self.domain)
            .finish()
    }
}

impl KnotVector {
    /// Validates `knots` for a basis of `degree`.
    pub fn new(degree: usize, knots: Vec<f64>) -> Result<Self> {
        if degree == 0 || degree > MAX_DEGREE {
            return Err(NurbsError::Degree {
                degree,
                max: MAX_DEGREE,
            });
        }
        let needed = 2 * (degree + 1);
        if knots.len() < needed {
            return Err(NurbsError::TooFewKnots {
                count: knots.len(),
                needed,
            });
        }
        if let Some(index) = knots.iter().position(|k| !k.is_finite()) {
            return Err(NurbsError::KnotNotFinite { index });
        }
        if let Some(index) = knots
            .iter()
            .zip(knots.iter().skip(1))
            .position(|(a, b)| b < a)
        {
            return Err(NurbsError::KnotsDecrease { index: index + 1 });
        }
        let continuous = check_multiplicity(&knots, degree + 1)?;
        let (Some(&low), Some(&high)) = (knots.get(degree), knots.iter().rev().nth(degree)) else {
            // Unreachable: there are at least 2 (degree + 1) knots.
            return Err(NurbsError::TooFewKnots {
                count: knots.len(),
                needed,
            });
        };
        if low == high {
            return Err(NurbsError::EmptyDomain { at: low });
        }
        let Some(domain) = Extent1d::new(low, high) else {
            // Unreachable: the knots are finite and non-decreasing.
            return Err(NurbsError::EmptyDomain { at: low });
        };
        Ok(Self {
            degree: u8::try_from(degree).map_err(|_| NurbsError::Degree {
                degree,
                max: MAX_DEGREE,
            })?,
            continuous,
            knots,
            domain,
        })
    }

    /// The degree `p`.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.degree as usize
    }

    /// The knots `U[0..=m]`.
    #[must_use]
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// The knots, by value.
    #[must_use]
    pub fn into_knots(self) -> Vec<f64> {
        self.knots
    }

    /// The number of basis functions, which is the number of control points of a curve
    /// on this knot vector: `m - p`.
    #[must_use]
    pub fn point_count(&self) -> usize {
        self.knots.len() - self.degree() - 1
    }

    /// The domain `[U[p], U[m-p]]`.
    #[must_use]
    pub const fn domain(&self) -> Extent1d {
        self.domain
    }

    /// The domain's ends, `(U[p], U[m-p])`.
    #[must_use]
    pub const fn ends(&self) -> (f64, f64) {
        (self.domain.min(), self.domain.max())
    }

    /// Whether the first and the last `p + 1` knots are equal, so a curve on these knots
    /// starts and ends at its first and last control points.
    #[must_use]
    pub fn is_clamped(&self) -> bool {
        let p1 = self.degree() + 1;
        self.knots.iter().take(p1).all(|&k| k == self.domain.min())
            && self
                .knots
                .iter()
                .rev()
                .take(p1)
                .all(|&k| k == self.domain.max())
    }

    /// Whether these are a periodic curve's knots: unclamped (`U[0] < U[p]`), and every knot
    /// `n` places on (`n = m - 2p`, the curve's distinct control points) one period `T =
    /// U[n + p] - U[p]` (the domain's length) past it, `U[i + n] - U[i] = T` for `i =
    /// 0..=2p`, within the rounding of knots computed on the domain (`8 ε` of the largest knot
    /// and the period). Then a polygon that repeats its first `p` points after its last closes
    /// on itself with continuity `p - 1` (Piegl and Tiller, *The NURBS Book*, 2nd ed., §12.2).
    /// The pin's `nurbs::knots::is_periodic`, which takes the slack as written.
    #[must_use]
    pub fn is_periodic(&self) -> bool {
        let (p, knots) = (self.degree(), self.knots.as_slice());
        let Some(n) = knots.len().checked_sub(2 * p + 1).filter(|&n| n > 0) else {
            return false;
        };
        let (Some(&u0), Some(&up), Some(&unp)) = (knots.first(), knots.get(p), knots.get(n + p))
        else {
            return false;
        };
        let period = unp - up;
        if !(u0 < up && period > 0.0) {
            return false;
        }
        let largest = knots.iter().fold(0.0_f64, |m, k| m.max(k.abs()));
        // The pin's slack, `8 ε (max |U| + T)`: knots computed on the domain round so.
        let slack = 8.0 * f64::EPSILON * (largest + period);
        (0..=2 * p).all(|i| match (knots.get(i), knots.get(i + n)) {
            (Some(&a), Some(&b)) => (b - a - period).abs() <= slack,
            _ => false,
        })
    }

    /// How many knots equal `u` exactly.
    #[must_use]
    pub fn multiplicity(&self, u: f64) -> usize {
        self.knots.partition_point(|&k| k <= u) - self.knots.partition_point(|&k| k < u)
    }

    /// The middle of each span of the domain (each pair of neighbouring knots with room between
    /// them), in order: the knots that, inserted once each ([`KnotVector::inserted`]), halve
    /// every span of a B-spline on this vector (the same curve, twice the spans). The pin's
    /// `span_midpoints` (#22629), which took an interval; the domain here is the vector's own.
    /// A middle is `a / 2 + z / 2`, so knots near the largest finite number do not overflow.
    #[must_use]
    pub fn span_midpoints(&self) -> Vec<f64> {
        let (t0, t1) = self.ends();
        self.knots()
            .windows(2)
            .filter_map(|w| match *w {
                [a, z] if z > a && a >= t0 && z <= t1 => Some(0.5 * a + 0.5 * z),
                _ => None,
            })
            .collect()
    }

    /// The number of non-empty spans in the domain (the Bezier pieces of a curve).
    #[must_use]
    pub fn span_count(&self) -> usize {
        // perf: not `span_indices().count()`, which reads each knot through a checked index and
        // took ten times as long on 10 spans and fifty times on 1,000
        let inner = self
            .knots
            .iter()
            .skip(self.degree())
            .take(self.knots.len() - 2 * self.degree());
        inner
            .clone()
            .zip(inner.skip(1))
            .filter(|(a, b)| b > a)
            .count()
    }

    /// The start index `s` of each positive-length span `[U[s], U[s + 1])` in the domain
    /// (`p <= s < point_count()` with `U[s] < U[s + 1]`), in increasing order.
    pub fn span_indices(&self) -> impl Iterator<Item = usize> + '_ {
        let knots = self.knots.as_slice();
        (self.degree()..self.point_count()).filter(
            move |&s| matches!((knots.get(s), knots.get(s + 1)), (Some(a), Some(b)) if a < b),
        )
    }

    /// The distinct knot values in `[U[p], U[m-p]]` with their multiplicities in the whole
    /// vector, in increasing order: the breakpoints of a curve.
    pub fn breakpoints(&self) -> impl Iterator<Item = (f64, usize)> + '_ {
        let (low, high) = (self.domain.min(), self.domain.max());
        let mut rest = self.knots.as_slice();
        core::iter::from_fn(move || {
            let (&first, _) = rest.split_first()?;
            let count = run_length(rest);
            let (_, tail) = rest.split_at(count);
            rest = tail;
            Some((first, count))
        })
        .filter(move |&(k, _)| low <= k && k <= high)
    }

    /// The distinct knot values strictly inside `(U[p], U[m-p])` with their multiplicities, in
    /// increasing order.
    pub fn interior_breakpoints(&self) -> impl Iterator<Item = (f64, usize)> + '_ {
        let (low, high) = self.ends();
        self.breakpoints()
            .filter(move |&(k, _)| k > low && k < high)
    }

    /// [`KnotVector::breakpoints`] from the first at or above `x`: the same values and
    /// multiplicities, in increasing order, found by a binary search instead of a walk from the
    /// first knot (row PF3762: a march over a net of thousands of knots asks at every span).
    pub fn breakpoints_from(&self, x: f64) -> impl Iterator<Item = (f64, usize)> + '_ {
        let (low, high) = (self.domain.min(), self.domain.max());
        let at = self.knots.partition_point(|&k| k < x);
        let mut rest = self.knots.get(at..).unwrap_or_default();
        core::iter::from_fn(move || {
            let (&first, _) = rest.split_first()?;
            let count = run_length(rest);
            let (_, tail) = rest.split_at(count);
            rest = tail;
            Some((first, count))
        })
        .filter(move |&(k, _)| low <= k && k <= high)
    }

    /// [`KnotVector::breakpoints`] from the last at or below `x`, in decreasing order: the
    /// same values and multiplicities, by a binary search per value.
    pub fn breakpoints_down_from(&self, x: f64) -> impl Iterator<Item = (f64, usize)> + '_ {
        let (low, high) = (self.domain.min(), self.domain.max());
        let knots = self.knots.as_slice();
        let mut end = knots.partition_point(|&k| k <= x);
        core::iter::from_fn(move || {
            let &last = knots.get(..end)?.last()?;
            let start = knots.get(..end)?.partition_point(|&k| k < last);
            let count = end - start;
            end = start;
            Some((last, count))
        })
        .filter(move |&(k, _)| low <= k && k <= high)
    }

    /// Checks that no knot strictly inside the domain repeats more than `p` times, so a curve
    /// on these knots is continuous (C0) there: a knot of multiplicity `p + 1` breaks the
    /// curve in two, which is a split, not a curve (04, 11-27 scx-nurbs ruling 2). This knot
    /// vector itself allows `p + 1` everywhere.
    ///
    /// Errs with [`NurbsError::Multiplicity`] (`max` the degree) at the first such knot.
    pub fn check_continuous(&self) -> Result<()> {
        // The validation already visited every run. Only a split needs
        // a search: report its first offending knot in the current
        // order, even after negation, including the original zero sign.
        if self.continuous {
            return Ok(());
        }
        let (low, high) = (self.domain.min(), self.domain.max());
        match self
            .breakpoints()
            .find(|&(k, mult)| low < k && k < high && mult > self.degree())
        {
            Some((knot, multiplicity)) => Err(NurbsError::Multiplicity {
                knot,
                multiplicity,
                max: self.degree(),
            }),
            None => Ok(()),
        }
    }

    /// The index `i` of the knot span `[U[i], U[i+1]]` that `u` lies in, with `p <= i < m - p`
    /// and `U[i] < U[i+1]`.
    ///
    /// At a knot, `side` picks the span ([`Approach`]). At or past an end of the domain the end
    /// span is returned, so a parameter outside the domain evaluates the end piece.
    #[inline]
    pub fn span(&self, u: f64, side: Approach) -> Result<usize> {
        if !u.is_finite() {
            return Err(NurbsError::ParameterNotFinite { parameter: u });
        }
        Ok(self.span_of(u, side))
    }

    /// [`KnotVector::span`] for a finite `u`, trying `near` first, including
    /// on the end pieces continued outside the domain.
    pub(crate) fn span_near(&self, u: f64, side: Approach, near: usize) -> usize {
        if let Some(&[a, b, ..]) = self.knots.get(near..) {
            let (low, high) = (self.domain.min(), self.domain.max());
            // perf: section walks on extended walls often stay past
            // an end for every Newton step at every integration node.
            // At either end both approaches select the same nonempty
            // span. Test the actual pair of knots: repeated end knots
            // need not leave the span at the first or last index.
            let inside = if u <= low {
                a == low && b > low
            } else if u >= high {
                a < high && b == high
            } else {
                match side {
                    Approach::Above => a <= u && u < b,
                    Approach::Below => a < u && u <= b,
                }
            };
            if inside {
                return near;
            }
        }
        self.span_of(u, side)
    }

    /// [`KnotVector::span`] for a finite `u`.
    #[inline]
    pub(crate) fn span_of(&self, u: f64, side: Approach) -> usize {
        // A single span also owns both extensions and both sides of
        // each end. This is the ruling of every two-row patch.
        if self.point_count() == self.degree() + 1 {
            return self.degree();
        }
        self.find_span(u, side)
    }

    fn find_span(&self, u: f64, side: Approach) -> usize {
        let (low, high) = (self.domain.min(), self.domain.max());
        // Each count below is at least p + 1 (U[p] = low <= the bound) and at most m - p
        // (U[m-p] = high > the bound), so the span is in p..m-p.
        let count = if u <= low && (side == Approach::Below || u < low) {
            // The first non-empty span: the last knot equal to the low end.
            self.knots.partition_point(|&k| k <= low)
        } else if u >= high && (side == Approach::Above || u > high) {
            // The last non-empty span: the last knot below the high end.
            self.knots.partition_point(|&k| k < high)
        } else {
            match side {
                Approach::Above => self.knots.partition_point(|&k| k <= u),
                Approach::Below => self.knots.partition_point(|&k| k < u),
            }
        };
        count - 1
    }

    /// The knots `U[span+1-p..=span]` and `U[span+1..=span+p]` the basis at `span` reads:
    /// `p` each.
    #[inline]
    pub(crate) fn window(&self, span: usize) -> Option<(&[f64], &[f64])> {
        let p = self.degree();
        let below = self.knots.get(span + 1 - p..=span)?;
        let above = self.knots.get(span + 1..=span + p)?;
        Some((below, above))
    }

    /// This knot vector with `u` inserted `times` times.
    ///
    /// `u` must lie inside the domain, and its multiplicity after the insertion must not
    /// exceed the degree (the curve stays continuous there).
    pub fn inserted(&self, u: f64, times: usize) -> Result<Self> {
        self.check_insertion(u, times)?;
        let at = self.knots.partition_point(|&k| k <= u);
        let (head, tail) = self.knots.split_at(at);
        let knots = head
            .iter()
            .copied()
            .chain(core::iter::repeat_n(u, times))
            .chain(tail.iter().copied())
            .collect();
        Ok(Self {
            degree: self.degree,
            // check_insertion limits the new run to the degree.
            // Every previous split remains strictly inside the domain.
            continuous: self.continuous,
            knots,
            domain: self.domain,
        })
    }

    /// The multiplicity of `u`, after checking that `u` may be inserted `times` times.
    pub(crate) fn check_insertion(&self, u: f64, times: usize) -> Result<usize> {
        self.check_inside(u)?;
        let multiplicity = self.multiplicity(u);
        if multiplicity.saturating_add(times) > self.degree() {
            return Err(NurbsError::InsertionMultiplicity {
                knot: u,
                multiplicity,
                times,
                degree: self.degree(),
            });
        }
        Ok(multiplicity)
    }

    /// Checks that `u` is finite and strictly inside the domain.
    pub(crate) fn check_inside(&self, u: f64) -> Result<()> {
        if !u.is_finite() {
            return Err(NurbsError::ParameterNotFinite { parameter: u });
        }
        if u <= self.domain.min() || u >= self.domain.max() {
            return Err(NurbsError::ParameterOutside {
                parameter: u,
                domain: [self.domain.min(), self.domain.max()],
            });
        }
        Ok(())
    }

    /// This knot vector with `times` copies of the interior knot `u` removed.
    ///
    /// This changes the space of splines: a curve keeps its shape through a knot removal
    /// only when it is smooth enough there, which needs the control points as well (fitting,
    /// 01 §10.2 step 5).
    pub fn removed(&self, u: f64, times: usize) -> Result<Self> {
        self.check_inside(u)?;
        let multiplicity = self.multiplicity(u);
        if times > multiplicity {
            return Err(NurbsError::RemovalMultiplicity {
                knot: u,
                multiplicity,
                times,
            });
        }
        let at = self.knots.partition_point(|&k| k < u);
        let (head, tail) = self.knots.split_at(at);
        let knots = head
            .iter()
            .chain(tail.iter().skip(times))
            .copied()
            .collect();
        Self::new(self.degree(), knots)
    }

    /// The knots mirrored about zero, `U'[i] = -U[m - i]`: the knot vector of a curve run
    /// the other way with the parameter `-t` ([`NurbsCurve::reversed`](crate::NurbsCurve::reversed)).
    /// Negation does not round, so this is exact and valid whenever `self` is; the domain is
    /// [`Extent1d::negated`].
    #[must_use]
    pub fn negated(&self) -> Self {
        Self {
            degree: self.degree,
            // Reversal preserves multiplicities and interior membership.
            continuous: self.continuous,
            knots: self.knots.iter().rev().map(|&k| -k).collect(),
            domain: self.domain.negated(),
        }
    }
}

/// How many of the sorted `knots` from the front equal the first: what
/// `knots.partition_point(|&k| k <= first)` gives. It is found by galloping from the front,
/// since a run is short and a search of the whole tail per run reads across it every time
/// (a long polyline's knots, research 74 §53f).
fn run_length(knots: &[f64]) -> usize {
    let Some(&first) = knots.first() else {
        return 0;
    };
    // `knots[..lo]` are all at most `first`; the probe is `knots[lo + step - 1]`.
    let (mut lo, mut step) = (1, 1);
    while knots.get(lo + step - 1).is_some_and(|&k| k <= first) {
        lo += step;
        step *= 2;
    }
    // The run ends in `lo..lo + step - 1`, or at the end of the knots.
    let end = (lo + step - 1).min(knots.len());
    lo + knots
        .get(lo..end)
        .map_or(0, |s| s.partition_point(|&k| k <= first))
}

/// Checks that no value of the sorted `knots` repeats more than `max` times.
/// Returns whether the valid knots are also continuous on the domain.
fn check_multiplicity(knots: &[f64], max: usize) -> Result<bool> {
    let mut continuous = true;
    let mut rest = knots;
    while let Some((&knot, _)) = rest.split_first() {
        let multiplicity = run_length(rest);
        if multiplicity > max {
            return Err(NurbsError::Multiplicity {
                knot,
                multiplicity,
                max,
            });
        }
        let (_, tail) = rest.split_at(multiplicity);
        // With p=max-1, a run is strictly inside [U[p], U[m-p]]
        // iff at least max knots precede it and at least max follow.
        // This includes unclamped nets without marking an end run.
        if multiplicity == max && knots.len() - rest.len() >= max && tail.len() >= max {
            continuous = false;
        }
        rest = tail;
    }
    Ok(continuous)
}

impl fmt::Display for KnotVector {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "degree {} knots [", self.degree())?;
        for (i, k) in self.knots.iter().enumerate() {
            if i > 0 {
                f.write_str(", ")?;
            }
            write!(f, "{k}")?;
        }
        f.write_str("]")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;

    fn kv(p: usize, k: &[f64]) -> KnotVector {
        KnotVector::new(p, k.to_vec()).unwrap()
    }

    #[test]
    fn stored_continuity_matches_the_ordered_scan_after_edits() {
        let compare = |v: &KnotVector| {
            let (lo, hi) = v.ends();
            let expected = v
                .breakpoints()
                .find(|&(k, m)| lo < k && k < hi && m > v.degree());
            let rebuilt = kv(v.degree(), v.knots());
            let before = format!("{v:?}");
            for _ in 0..2 {
                match (expected, v.check_continuous()) {
                    (None, Ok(())) => assert!(v.continuous),
                    (
                        Some((k, m)),
                        Err(NurbsError::Multiplicity {
                            knot,
                            multiplicity,
                            max,
                        }),
                    ) => {
                        assert!(!v.continuous);
                        assert_eq!(
                            (k.to_bits(), m, v.degree()),
                            (knot.to_bits(), multiplicity, max)
                        );
                    }
                    pair => panic!("{pair:?} for {v:?}"),
                }
            }
            assert_eq!(v, &rebuilt);
            assert_eq!(
                v.knots().iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                rebuilt
                    .knots()
                    .iter()
                    .map(|x| x.to_bits())
                    .collect::<Vec<_>>()
            );
            assert_eq!(before, format!("{rebuilt:?}"));
            assert_eq!(v.to_string(), rebuilt.to_string());
        };
        for degree in 1..=MAX_DEGREE {
            let max = degree + 1;
            for pre in [0, 1, degree] {
                for post in [0, 1, degree] {
                    for multi in [1, degree, max] {
                        let mut knots = vec![-3.; pre];
                        knots.extend(
                            [
                                vec![-2.; max],
                                vec![-1.; multi],
                                vec![0.; multi],
                                vec![1.; multi],
                                vec![2.; max],
                                vec![3.; post],
                            ]
                            .concat(),
                        );
                        knots[pre + max + multi] = -0.;
                        let v = kv(degree, &knots);
                        compare(&v);
                        compare(&v.negated());
                        compare(&v.inserted(0.5, degree).unwrap());
                        let without = v
                            .removed(-1., 1)
                            .unwrap()
                            .removed(0., 1)
                            .unwrap()
                            .removed(1., 1)
                            .unwrap();
                        compare(&without);
                        assert!(without.check_continuous().is_ok());
                    }
                }
            }
        }
    }

    /// Row PF3762: the searched breakpoints are the walked ones, from any value, knots and
    /// values between them and off both ends included.
    #[test]
    fn breakpoints_from_a_value_are_the_walked_ones() {
        let v = kv(
            3,
            &[
                -1.0, -1.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.5, 1.5, 1.5, 2.0, 3.0, 3.0, 3.0, 3.0,
                4.0,
            ],
        );
        let all: Vec<(f64, usize)> = v.breakpoints().collect();
        for x in [
            -2.0, -1.0, -0.5, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 1.75, 2.0, 3.0, 3.5, 5.0,
        ] {
            let up: Vec<_> = v.breakpoints_from(x).collect();
            let want: Vec<_> = all.iter().copied().filter(|&(k, _)| k >= x).collect();
            assert_eq!(up, want, "from {x}");
            let down: Vec<_> = v.breakpoints_down_from(x).collect();
            let want: Vec<_> = all.iter().rev().copied().filter(|&(k, _)| k <= x).collect();
            assert_eq!(down, want, "down from {x}");
        }
    }

    #[test]
    fn a_run_is_the_full_search() {
        assert_eq!(run_length(&[]), 0);
        // Every run length up to 40 at the front, then a tail of other values.
        for n in 1..=40 {
            for tail in [0, 1, 2, 7] {
                let mut k = vec![0.5; n];
                k.extend((1..=tail).map(|i| 0.5 + f64::from(i)));
                assert_eq!(
                    run_length(&k),
                    k.partition_point(|&x| x <= 0.5),
                    "{n} {tail}"
                );
                assert_eq!(run_length(&k), n);
            }
        }
    }

    #[test]
    fn validation() {
        assert!(matches!(
            KnotVector::new(0, vec![0.0, 1.0]),
            Err(NurbsError::Degree { degree: 0, .. })
        ));
        assert!(matches!(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0]),
            Err(NurbsError::TooFewKnots {
                count: 5,
                needed: 6
            })
        ));
        assert!(matches!(
            KnotVector::new(1, vec![0.0, 0.0, 2.0, 1.0]),
            Err(NurbsError::KnotsDecrease { index: 3 })
        ));
        assert!(matches!(
            KnotVector::new(1, vec![0.0, f64::NAN, 1.0, 1.0]),
            Err(NurbsError::KnotNotFinite { index: 1 })
        ));
        assert!(matches!(
            KnotVector::new(1, vec![0.0, 0.0, 0.0, 1.0]),
            Err(NurbsError::Multiplicity {
                multiplicity: 3,
                max: 2,
                ..
            })
        ));
        assert!(matches!(
            KnotVector::new(1, vec![0.0, 1.0, 1.0, 2.0]),
            Err(NurbsError::EmptyDomain { at: 1.0 })
        ));
        // Interior multiplicity p + 1 is a discontinuity, and allowed.
        let k = kv(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0]);
        assert_eq!(k.point_count(), 6);
        assert!(k.is_clamped());
        assert_eq!(k.span_count(), 2);
        assert!(!kv(2, &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0]).is_clamped());
    }

    /// The pin's `periodic_knots_repeat_their_spans_one_period_on`, on its `periodic_uniform`
    /// knots written out: `(i - p) / n` for `i = 0..n + 2p + 1`.
    #[test]
    fn periodic_knots_repeat_their_spans_one_period_on() {
        for (count, p) in [(3_u32, 1_u32), (4, 3), (7, 2), (12, 5)] {
            let n = f64::from(count);
            let knots: Vec<f64> = (0..=count + 2 * p)
                .map(|i| (f64::from(i) - f64::from(p)) / n)
                .collect();
            let p = p as usize;
            assert!(kv(p, &knots).is_periodic(), "{count}, {p}");
            // shifted and scaled, still periodic
            let moved: Vec<f64> = knots.iter().map(|k| 3.0 * k - 7.0).collect();
            assert!(kv(p, &moved).is_periodic(), "{count}, {p}");
        }
        // unclamped but not periodic: the spans past the domain differ from those in it
        assert!(!kv(2, &[-2.0, -1.0, 0.0, 1.0, 2.0, 4.0, 5.0, 6.0]).is_periodic());
        // clamped
        assert!(!kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).is_periodic());
    }

    #[test]
    fn spans_at_knots_and_ends() {
        let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]);
        let span = |u, s| k.span(u, s).unwrap();
        assert_eq!(span(0.5, Approach::Above), 2);
        assert_eq!(span(0.5, Approach::Below), 2);
        assert_eq!(span(1.0, Approach::Above), 3);
        assert_eq!(span(1.0, Approach::Below), 2);
        assert_eq!(span(2.0, Approach::Above), 5);
        assert_eq!(span(2.0, Approach::Below), 3);
        for s in [Approach::Above, Approach::Below] {
            assert_eq!(span(0.0, s), 2);
            assert_eq!(span(-1.0, s), 2);
            assert_eq!(span(3.0, s), 5);
            assert_eq!(span(9.0, s), 5);
        }
        assert!(k.span(f64::NAN, Approach::Above).is_err());
        assert_eq!(k.multiplicity(2.0), 2);
        assert_eq!(k.multiplicity(2.5), 0);
        assert_eq!(
            k.breakpoints().collect::<Vec<_>>(),
            [(0.0, 3), (1.0, 1), (2.0, 2), (3.0, 3)]
        );
    }

    #[test]
    fn end_hints_skip_empty_spans_and_ignore_exterior_knots() {
        // An unclamped quadratic. The first and last admissible
        // indices contain zero-width spans, and the exterior knots
        // bound spans of their own outside the domain.
        let k = kv(2, &[-2., -1., 0., 0., 1., 2., 2., 3., 4.]);
        for side in [Approach::Above, Approach::Below] {
            for hint in (0..=k.knots().len()).chain([usize::MAX]) {
                for (u, span) in [(-3., 3), (-0.5, 3), (-0., 3), (2., 4), (2.5, 4), (5., 4)] {
                    assert_eq!(k.span_near(u, side, hint), span);
                    assert_eq!(
                        k.basis_jet_near::<2>(u, side, hint),
                        k.basis_jet::<2>(u, side)
                    );
                }
            }
        }
    }

    #[test]
    fn spans_of_tiny_end_spans() {
        // The pin's absolute 1e-12 moves u = 1 into the span below a last span 1e-13 long.
        let k = kv(1, &[0.0, 0.0, 1.0 - 1e-13, 1.0, 1.0]);
        assert_eq!(k.span(1.0, Approach::Above).unwrap(), 2);
        assert_eq!(k.span(1.0, Approach::Below).unwrap(), 2);
    }

    #[test]
    fn insertion_and_removal() {
        let k = kv(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]);
        let i = k.inserted(1.0, 1).unwrap();
        assert_eq!(i.knots(), [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        assert!(matches!(
            i.inserted(1.0, 1),
            Err(NurbsError::InsertionMultiplicity {
                multiplicity: 2,
                ..
            })
        ));
        assert!(matches!(
            k.inserted(2.0, 1),
            Err(NurbsError::ParameterOutside { .. })
        ));
        assert_eq!(
            i.removed(1.0, 2).unwrap().knots(),
            [0.0, 0.0, 0.0, 2.0, 2.0, 2.0]
        );
        assert!(matches!(
            k.removed(0.5, 1),
            Err(NurbsError::RemovalMultiplicity {
                multiplicity: 0,
                ..
            })
        ));
        assert_eq!(k.to_string(), "degree 2 knots [0, 0, 0, 1, 2, 2, 2]");
    }

    #[test]
    fn interior_breakpoints_and_span_indices_cover_clamped_and_unclamped() {
        let clamped = kv(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]);
        assert_eq!(
            clamped.interior_breakpoints().collect::<Vec<_>>(),
            [(1.0, 1), (2.0, 2)]
        );
        assert_eq!(clamped.span_indices().collect::<Vec<_>>(), [2, 3, 5]);
        assert_eq!(clamped.span_count(), 3);

        let single = kv(1, &[0.0, 0.0, 1.0, 1.0]);
        assert!(single.interior_breakpoints().next().is_none());
        assert_eq!(single.span_indices().collect::<Vec<_>>(), [1]);
        assert_eq!(single.span_count(), 1);

        // Unclamped vector: domain is [2.0, 4.0], so knots outside it are excluded.
        let unclamped = kv(2, &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!(
            unclamped.interior_breakpoints().collect::<Vec<_>>(),
            [(3.0, 1)]
        );
        assert_eq!(unclamped.span_indices().collect::<Vec<_>>(), [2, 3]);
        assert_eq!(unclamped.span_count(), 2);
    }

    /// Against their definitions on random knots, clamped and not, with inner knots repeated up
    /// to `p + 1` times: each inner value once, with every one of its repeats, and each span
    /// between two neighbouring values of the domain once.
    #[test]
    fn interior_breakpoints_and_span_indices_are_the_listed_ones() {
        let mut rng = Rng::new(22);
        let mut most_repeats = 0;
        for i in 0..2000 {
            let degree = 1 + i % 5;
            let up_to = |rng: &mut Rng, n: usize| {
                usize::try_from(rng.next_u64() % 1000).unwrap() * n / 1000
            };
            let mut knots = Vec::new();
            let mut at = -2.0;
            for _ in 0..4 + up_to(&mut rng, 8) {
                let repeats = 1 + up_to(&mut rng, degree + 1);
                knots.extend(core::iter::repeat_n(at, repeats));
                at += 0.125 + rng.next_f64();
            }
            if i % 2 == 0 {
                // clamped: whole runs of p + 1 at both ends
                knots.splice(0..0, vec![-3.0; degree + 1]);
                knots.extend(vec![at; degree + 1]);
            }
            let Ok(k) = KnotVector::new(degree, knots) else {
                continue; // too few knots, or all of the domain on one
            };
            let (low, high) = k.ends();

            let mut inner: Vec<f64> = k.knots().to_vec();
            inner.retain(|&x| low < x && x < high);
            let got: Vec<(f64, usize)> = k.interior_breakpoints().collect();
            let spelled: Vec<f64> = got
                .iter()
                .flat_map(|&(x, n)| core::iter::repeat_n(x, n))
                .collect();
            assert_eq!(spelled, inner, "{k}");
            assert!(got.windows(2).all(|w| w[0].0 < w[1].0), "{k}");
            most_repeats = got.iter().map(|&(_, n)| n).fold(most_repeats, usize::max);

            // the spans run from end to end of the domain through each inner value
            let mut values = vec![low];
            values.extend(got.iter().map(|&(x, _)| x));
            values.push(high);
            let spans: Vec<[f64; 2]> = k
                .span_indices()
                .map(|s| [k.knots()[s], k.knots()[s + 1]])
                .collect();
            let want: Vec<[f64; 2]> = values.windows(2).map(|w| [w[0], w[1]]).collect();
            assert_eq!(spans, want, "{k}");
            assert_eq!(k.span_count(), spans.len(), "{k}");
            // and each index is the one a parameter inside its span finds
            for s in k.span_indices() {
                let mid = 0.5 * (k.knots()[s] + k.knots()[s + 1]);
                assert_eq!(k.span(mid, Approach::Above).unwrap(), s, "{k} at {mid}");
            }
        }
        assert_eq!(most_repeats, 6, "a knot of multiplicity p + 1 was seen");
    }

    /// A value is one breakpoint only where its knots are equal: neighbours one bit apart are
    /// two, the two zeros are one, and a knot one bit inside the domain is inside it.
    #[test]
    fn interior_breakpoints_part_values_one_bit_apart() {
        let (next, last) = (1.0_f64.next_up(), 3.0_f64.next_down());
        let k = kv(1, &[0.0, 0.0, 1.0, next, next, last, 3.0, 3.0]);
        let got: Vec<(f64, usize)> = k.interior_breakpoints().collect();
        assert_eq!(got, [(1.0, 1), (next, 2), (last, 1)]);
        assert_eq!(k.span_count(), 4);

        let zeros = kv(1, &[-1.0, -1.0, -0.0, 0.0, 1.0, 1.0]);
        assert_eq!(zeros.interior_breakpoints().collect::<Vec<_>>(), [(0.0, 2)]);
        assert_eq!(zeros.span_count(), 2);
    }
}
