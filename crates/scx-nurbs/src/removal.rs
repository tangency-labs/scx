// Written for solidcorex. Apache-2.0.
//! Knot removal of a curve within a certified bound (research 81 §52, NC1).
//!
//! [`NurbsCurve::remove_knot`] removes copies of an interior knot one at a time, each by
//! the equations of Boehm's insertion read backwards (Tiller 1992; Piegl and Tiller A5.8):
//! inserting the knot into the new curve must give the old points, which is one equation
//! more than there are new points. The equations before the middle one are solved forward,
//! those after it backward, and the middle one is dropped, as A5.8 does.
//!
//! A5.8's own test of the dropped equation is an estimate (exact arithmetic, a basis maximum
//! found numerically). It is not the certificate here: after each removal the new curve is
//! compared with the original by [`deviation::distance`](crate::deviation::distance), a
//! bound on `|C(t) - C'(t)|` over the whole domain with every rounding counted, and the
//! removal is kept only while that bound is within the tolerance. The pin certifies a
//! polynomial curve the same way in spirit (re-insertion in interval arithmetic, bound
//! `removed * tol`) and refuses a rational one; here the bound is against the original
//! curve, not per removal, and rational curves are certified too (the deviation module's
//! rational bound), removed on their homogeneous points.
//!
//! [`NurbsCurve::remove_knots`] removes every knot it can (the pin's `crv_tool::p2`
//! `Curve::remove_knots`, `remove_knots_constrained`, and `crv_adv::p2`
//! `Curve::remove_knots_deriv_constraints`): one copy at a time, always the one whose removal
//! moves the curve least, as the pin orders them. A removal changes the curve only over the
//! spans `U[r - p]..U[r + p]` about the knot's last copy `r` (outside them the spans keep
//! their knots and points, bit for bit), so its certified bound
//! ([`deviation::distance_within`](crate::deviation::distance_within)) is taken there and
//! added to those spans of the original curve; a removal is kept only while every span it
//! touches stays within the tolerance. This is the pin's per span accumulation of error
//! bounds, each bound a certificate where the pin's is an estimate (basis maxima found
//! numerically, a rational tolerance scaled by `w_min / (1 + |P|_max)`), so a removal the
//! estimate passed beyond the tolerance is refused here and one it overestimated is kept.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `crv_tool::p2::Curve::remove_knots`, `remove_knots_constrained` | [`NurbsCurve::remove_knots`] with no derivatives kept |
//! | `crv_adv::p2::Curve::remove_knots_deriv_constraints`, `ConstrainedEnds` | [`NurbsCurve::remove_knots`]: `kept` derivatives at each end, `0` for an end the pin leaves free |
//! | `crv_tool::p1::Curve::remove_knot_max_err`, `remove_knot_max_err_of`; `crv_tool::p2::span_maxima`, `min_max_or_default`, `combine_bounds` (the estimates) | the certified bound above |
//! | `REMOVAL_PARAM_TOL`, `WEIGHT_MIN`/`WEIGHT_MAX` limits | none: a knot is a knot exactly, and a removal whose weights are not positive is not made |
//! | the cancel token (`remove_knots_deriv_constraints_cancellable`) | none: each removal is one bounded step |
//! | `crv_reduce::without_smooth_joints` (#27859); its `stretch`, `sliced`, `control_range`, `same_outside`, `moved_by` | [`NurbsCurve::without_smooth_joints`]; each removal bounded on the spans it changes, as above |

use scx_num::certified::gamma;

use crate::curve::{MISSING_POINT, split_weights};
use crate::deviation;
use crate::point::{Control, Weighted};
use crate::{KnotVector, NurbsCurve, NurbsError, Result};

/// The result of [`NurbsCurve::remove_knot`] and [`NurbsCurve::remove_knots`]: the curve with
/// `removed` knot copies gone, and a certified `bound` on how far it is from the curve it came
/// from at any parameter (zero when nothing was removed).
#[derive(Debug, Clone, PartialEq)]
pub struct KnotRemoval<const D: usize> {
    /// The curve after the removals.
    pub curve: NurbsCurve<D>,
    /// How many knot copies were removed ([`NurbsCurve::remove_knot`]: at most the number
    /// asked for).
    pub removed: usize,
    /// A bound `d >= |C(t) - curve(t)|` at every parameter `t` of the domain, every rounding
    /// counted ([`deviation::distance`]; [`NurbsCurve::remove_knots`]: the largest sum of the
    /// removals' bounds over a span); `0` when `removed` is `0`.
    pub bound: f64,
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve with up to `times` copies of the interior knot `u` removed, as many as keep
    /// it within `tolerance` of this curve at every parameter, certified (module docs).
    /// Removals stop at the first whose certified distance from this curve passes
    /// `tolerance`, or that cannot be built (a weight that is not positive, a point that is
    /// not finite) or bounded; that removal and any after it are not made. `removed` is
    /// then less than `times`, and may be `0` (the curve, cloned).
    ///
    /// A knot inserted and removed again comes back within rounding; a knot the curve is not
    /// smooth enough at for the removal stays, unless `tolerance` allows the change.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `tolerance` that is negative or not finite;
    /// [`NurbsError::ParameterNotFinite`], [`NurbsError::ParameterOutside`] (`u` must lie
    /// strictly inside the domain) and [`NurbsError::RemovalMultiplicity`] for more copies
    /// than `u` has.
    pub fn remove_knot(&self, u: f64, times: usize, tolerance: f64) -> Result<KnotRemoval<D>> {
        self.remove_knot_against(self, u, times, tolerance)
    }

    /// [`NurbsCurve::remove_knot`] on this curve, held to another, `drawn`, that it came from by
    /// earlier removals: a copy goes only while the curve left is within `tolerance` of `drawn`
    /// over all the removal changes, so removals one after another do not each take a fresh
    /// tolerance. `bound` is from `drawn` there. Elsewhere this curve is kept bit for bit, so
    /// after a run of such calls the largest of their bounds holds everywhere.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::remove_knot`]. A `drawn` whose domain has another start or end is not an
    /// error: nothing is removed, and the curve comes back as it is.
    pub fn remove_knot_against(
        &self,
        drawn: &Self,
        u: f64,
        times: usize,
        tolerance: f64,
    ) -> Result<KnotRemoval<D>> {
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(NurbsError::Tolerance { value: tolerance });
        }
        // Checks `u` and `times` against the knot vector.
        self.knot_vector().removed(u, times)?;
        let changed = changed_by_removals(self.knot_vector(), u);
        let mut best = KnotRemoval {
            curve: self.clone(),
            removed: 0,
            bound: 0.0,
        };
        // The bound over a window takes any two curves that both cover it, so it does not tell.
        if self.domain() != drawn.domain() {
            return Ok(best);
        }
        for _ in 0..times {
            let Ok(candidate) = best.curve.remove_one(u) else {
                break;
            };
            // A polynomial curve's bound is read over the spans the removals change: outside
            // them both curves have the same knots and points, so each span there gives the
            // rounding term alone, which every span's bound holds, and the largest is the
            // whole curve's `distance` to the bit at the cost of the window (PF2922: the whole
            // curve read per removal was quadratic in its spans). A rational span's bound
            // depends on its own weights even where the pieces agree, so a rational curve is
            // read whole.
            let bound = match changed {
                Some(window) if !drawn.is_rational() && !candidate.is_rational() => {
                    deviation::distance_within(drawn, &candidate, window)
                }
                _ => deviation::distance(drawn, &candidate),
            };
            match bound {
                Ok(bound) if bound <= tolerance => {
                    best = KnotRemoval {
                        curve: candidate,
                        removed: best.removed + 1,
                        bound,
                    };
                }
                _ => break,
            }
        }
        Ok(best)
    }

    /// The curve with every interior knot copy removed that keeps it within `tolerance` of
    /// this curve at every parameter, certified (module docs), and with its derivatives of
    /// order `1..=kept[0]` at the start and `1..=kept[1]` at the end unchanged (the pin's
    /// `remove_knots`, and `remove_knots_deriv_constraints` with `ConstrainedEnds` and `der`;
    /// `0` leaves an end free). Copies are removed one at a time, always the one whose removal
    /// moves the curve least, the first in parameter order among equals; a copy whose removal
    /// would take a span past the tolerance, or that cannot be made (a weight that is not
    /// positive, a point that is not finite) or bounded, stays, and is not tried again (the
    /// pin's `NOT_REMOVABLE`).
    ///
    /// The derivatives are kept as the pin keeps them: a copy is not removed while its last
    /// copy's index `r` is at most `p + kept[0]`, or more than `n - kept[1]` (`n` the highest
    /// control point index of the curve so far). The removal then moves neither the control
    /// points nor the knots the end derivatives are made of, so they stay bit for bit.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `tolerance` that is negative or not finite.
    pub fn remove_knots(&self, tolerance: f64, kept: [usize; 2]) -> Result<KnotRemoval<D>> {
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(NurbsError::Tolerance { value: tolerance });
        }
        let mut spans = Spans::new(self, tolerance);
        let (lo, hi) = self.knot_vector().ends();
        let mut tried: Vec<Tried<D>> = Vec::new();
        for &k in self.knots() {
            if k > lo && k < hi && tried.last().is_none_or(|t| t.knot != k) {
                tried.push(Tried {
                    knot: k,
                    state: State::Unknown,
                });
            }
        }
        loop {
            for t in &mut tried {
                if matches!(t.state, State::Unknown) {
                    t.state = spans.step(t.knot).map_or(State::Refused, State::Ready);
                }
            }
            // The smallest bound, the first among equals (the pin's strict `<`).
            let mut best: Option<(usize, f64)> = None;
            for (i, t) in tried.iter().enumerate() {
                if let State::Ready(step) = &t.state
                    && best.is_none_or(|(_, b)| step.bound < b)
                {
                    best = Some((i, step.bound));
                }
            }
            let Some((i, _)) = best else {
                return Ok(spans.finish());
            };
            let Some(t) = tried.get_mut(i) else {
                return Ok(spans.finish());
            };
            let State::Ready(step) = core::mem::replace(&mut t.state, State::Refused) else {
                continue;
            };
            if spans.blocked(t.knot, kept) {
                continue;
            }
            // A step made before a removal elsewhere holds the curve without that removal:
            // made again on the curve so far. Its points and bound are the same (a removal
            // that moved its window made it again), so only the curve is rebuilt.
            let step = if step.made == spans.removed {
                step
            } else {
                let Ok(curve) = spans.current.remove_one(t.knot) else {
                    continue;
                };
                Step {
                    curve,
                    made: spans.removed,
                    ..step
                }
            };
            let range = step.range;
            if !spans.accept(step) {
                continue;
            }
            let knot = t.knot;
            let current = spans.current.knot_vector();
            if current.multiplicity(knot) == 0 {
                tried.remove(i);
            } else {
                // A copy is left: its removal is tried again on the new curve.
                t.state = State::Unknown;
            }
            // The removals whose points or knots the kept one moved are made again.
            for t in &mut tried {
                if matches!(t.state, State::Ready(_))
                    && window(current, t.knot).is_none_or(|[a, b]| a <= range[1] && range[0] <= b)
                {
                    t.state = State::Unknown;
                }
            }
        }
    }

    /// The curve with the copies of its joints that it runs through smoothly taken out (the
    /// pin's `crv_reduce::without_smooth_joints`, #27859): a joint is an interior knot held at
    /// least `p` times (a projected curve's or a joined run's rational pieces meet there), and
    /// at each joint in parameter order its copies are removed one at a time while every span
    /// of this curve stays within `tolerance` of where it was. Other knots are not touched (see
    /// [`NurbsCurve::remove_knots`] for every removable knot).
    ///
    /// Each removal is certified on the spans it changes and added to them, as in
    /// [`NurbsCurve::remove_knots`] (module docs): so each point stays within `tolerance`.
    /// The first removal at a joint that would take a span past `tolerance`, or that cannot be
    /// made (a weight that is not positive, a point that is not finite) or bounded, ends that
    /// joint's removals; it is not an error. A curve that turns a corner at a joint keeps
    /// every copy there.
    ///
    /// The pin certifies each removal on the stretch between the joints on either side (the
    /// curve cut there exactly, `stretch`, `sliced`, `control_range`, `same_outside`,
    /// `moved_by`); here the bound is over the spans the removal's equations reach
    /// ([`deviation::distance_within`]), which lie inside that stretch, so the same removals
    /// pass with a bound no larger.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `tolerance` that is negative or not finite;
    /// [`NurbsError::Unclamped`] for a curve whose end knots are not held `p + 1` times.
    pub fn without_smooth_joints(&self, tolerance: f64) -> Result<KnotRemoval<D>> {
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(NurbsError::Tolerance { value: tolerance });
        }
        let kv = self.knot_vector();
        if !kv.is_clamped() {
            return Err(NurbsError::Unclamped);
        }
        let p = kv.degree();
        let (lo, hi) = kv.ends();
        let joints: Vec<f64> = kv
            .breakpoints()
            .filter(|&(k, m)| k > lo && k < hi && m >= p)
            .map(|(k, _)| k)
            .collect();
        let mut spans = Spans::new(self, tolerance);
        for u in joints {
            for _ in 0..p {
                let Some(step) = spans.step(u) else {
                    break;
                };
                if !spans.accept(step) {
                    break;
                }
            }
        }
        Ok(spans.finish())
    }

    /// One copy of the interior knot `u` removed, uncertified.
    fn remove_one(&self, u: f64) -> Result<Self> {
        let (knots, plan) = Removal::of(self.knot_vector(), u)?;
        match self.weights().zip(self.weighted_points()) {
            None => Self::new(knots, plan.points(self.points())?, None),
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let (weighted, weights) = split_weights(plan.points(&h)?);
                Self::from_homogeneous(knots, weighted, weights)
            }
        }
    }
}

/// One copy of `u` removed from control points on `knots`: the old points `P[first..=last]`
/// are those of inserting `u` into the new points `Q[first - 1..=last]`. One plan serves
/// every polygon on the knots ([`NurbsCurve::remove_knot`], and
/// [`CompatibleCurves::without_knot`](crate::CompatibleCurves::without_knot) for a
/// surface's lines).
pub(crate) struct Removal<'a> {
    knots: &'a [f64],
    degree: usize,
    first: usize,
    last: usize,
    u: f64,
}

impl<'a> Removal<'a> {
    /// The knots with one copy of the interior knot `u` removed, and the plan for the
    /// points. Errs as [`KnotVector::removed`] does: `u` not strictly inside the domain, or
    /// not a knot.
    pub(crate) fn of(knot_vector: &'a KnotVector, u: f64) -> Result<(KnotVector, Self)> {
        let knots = knot_vector.removed(u, 1)?;
        let old = knot_vector.knots();
        let p = knot_vector.degree();
        let s = knot_vector.multiplicity(u);
        // The last copy of `u`.
        let r = old.partition_point(|&k| k <= u) - 1;
        let plan = Removal {
            knots: old,
            degree: p,
            first: r.checked_sub(p).ok_or(MISSING_POINT)?,
            last: r.checked_sub(s).ok_or(MISSING_POINT)?,
            u,
        };
        Ok((knots, plan))
    }

    /// The new points: `P[..first]`, the solved `Q[first..last]`, then `P[last + 1..]`.
    ///
    /// With `a_i = (u - U[i]) / (U[i + p + 1] - U[i])`, insertion gives
    /// `P[i] = a_i Q[i] + (1 - a_i) Q[i - 1]` for `i` in `first..=last`, with
    /// `Q[first - 1] = P[first - 1]` and `Q[last] = P[last + 1]`. Forward:
    /// `Q[i] = (P[i] - (1 - a_i) Q[i - 1]) / a_i`; backward:
    /// `Q[i - 1] = (P[i] - a_i Q[i]) / (1 - a_i)`.
    pub(crate) fn points<P: Control>(&self, pw: &[P]) -> Result<Vec<P>> {
        let (first, last) = (self.first, self.last);
        let unknowns = last - first;
        let forward = unknowns / 2;
        let alpha = |i: usize| -> Option<f64> {
            let lo = *self.knots.get(i)?;
            let hi = *self.knots.get(i + self.degree + 1)?;
            Some((self.u - lo) / (hi - lo))
        };
        let mut q: Vec<P> = vec![P::ZERO; unknowns];
        let mut prev = *pw
            .get(first.checked_sub(1).ok_or(MISSING_POINT)?)
            .ok_or(MISSING_POINT)?;
        for k in 0..forward {
            let i = first + k;
            let a = alpha(i).ok_or(MISSING_POINT)?;
            let pi = *pw.get(i).ok_or(MISSING_POINT)?;
            prev = P::combine(1.0 / a, pi, -(1.0 - a) / a, prev);
            *q.get_mut(k).ok_or(MISSING_POINT)? = prev;
        }
        let mut next = *pw.get(last + 1).ok_or(MISSING_POINT)?;
        for k in (forward..unknowns).rev() {
            // Q[first + k] from the equation at i = first + k + 1.
            let i = first + k + 1;
            let a = alpha(i).ok_or(MISSING_POINT)?;
            let pi = *pw.get(i).ok_or(MISSING_POINT)?;
            next = P::combine(1.0 / (1.0 - a), pi, -a / (1.0 - a), next);
            *q.get_mut(k).ok_or(MISSING_POINT)? = next;
        }
        let mut out = Vec::with_capacity(pw.len() - 1);
        out.extend_from_slice(pw.get(..first).ok_or(MISSING_POINT)?);
        out.extend_from_slice(&q);
        out.extend_from_slice(pw.get(last + 1..).ok_or(MISSING_POINT)?);
        Ok(out)
    }
}

/// One removal tried: the curve after it, the parameters it changes, and its certified bound
/// there.
struct Step<const D: usize> {
    curve: NurbsCurve<D>,
    range: [f64; 2],
    bound: f64,
    /// How many removals the curve it was made on had kept ([`Spans::removed`]): a step made
    /// before the last removal holds a curve without it.
    made: usize,
}

/// What is known of removing a copy of a knot: nothing yet, refused for good, or a step.
enum State<const D: usize> {
    Unknown,
    Refused,
    Ready(Step<D>),
}

/// A distinct interior knot of the curve and what is known of removing a copy of it.
struct Tried<const D: usize> {
    knot: f64,
    state: State<D>,
}

/// The parameters a removal of a copy of `u` on `kv` reads: from the knot `p + 1` places
/// before its last copy to the knot `p + 1` places after it, which holds every knot and the
/// support of every point its equations use. `None` when `u` is not a knot.
fn window(kv: &KnotVector, u: f64) -> Option<[f64; 2]> {
    let knots = kv.knots();
    let p = kv.degree();
    let r = knots.partition_point(|&k| k <= u).checked_sub(1)?;
    let lo = *knots.get(r.saturating_sub(p + 1))?;
    let hi = *knots.get((r + p + 1).min(knots.len().checked_sub(1)?))?;
    Some([lo, hi])
}

/// The parameters where removing any number of the copies of the interior knot `u` from a
/// curve on `kv` can change it: from the knot `p` places before `u`'s first copy to the knot
/// `p` places after its last. The `t`-th removal (last copy at `r_t`, from `r - t + 1` down to
/// the first copy) solves points on the knots `U[r_t - p]..U[r_t + p]` of the curve so far;
/// before the copies those are this curve's own knots, after them its knots `t - 1` places
/// on, so every removal's reach lies within `U[first - p]..U[last + p]` here (cut to the
/// domain). Outside it every span keeps its knots and points bit for bit. `None` when `u` is
/// not a knot.
fn changed_by_removals(kv: &KnotVector, u: f64) -> Option<[f64; 2]> {
    let knots = kv.knots();
    let p = kv.degree();
    let first = knots.partition_point(|&k| k < u);
    let last = knots.partition_point(|&k| k <= u).checked_sub(1)?;
    if knots.get(first) != Some(&u) {
        return None;
    }
    let (low, high) = kv.ends();
    let lo = *knots.get(first.checked_sub(p)?)?;
    let hi = *knots.get(last.checked_add(p)?)?;
    Some([lo.max(low), hi.min(high)])
}

/// The removals made so far, and what each span of the original curve has moved (module
/// docs).
struct Spans<const D: usize> {
    tolerance: f64,
    /// The distinct knots of the original curve: the spans' ends.
    edges: Vec<f64>,
    /// The bounds added over each span.
    moved: Vec<f64>,
    current: NurbsCurve<D>,
    removed: usize,
}

impl<const D: usize> Spans<D> {
    fn new(c: &NurbsCurve<D>, tolerance: f64) -> Self {
        let mut edges = c.knots().to_vec();
        edges.dedup();
        Self {
            tolerance,
            moved: vec![0.0; edges.len().saturating_sub(1)],
            edges,
            current: c.clone(),
            removed: 0,
        }
    }

    /// One copy of `u` removed from the current curve, and its bound over the spans it
    /// changes; `None` when it cannot be made or bounded.
    fn step(&self, u: f64) -> Option<Step<D>> {
        let kv = self.current.knot_vector();
        let knots = kv.knots();
        let p = kv.degree();
        let r = knots.partition_point(|&k| k <= u).checked_sub(1)?;
        let lo = *knots.get(r.saturating_sub(p))?;
        let hi = *knots.get((r + p).min(knots.len().checked_sub(1)?))?;
        let curve = self.current.remove_one(u).ok()?;
        let bound = deviation::distance_within(&self.current, &curve, [lo, hi]).ok()?;
        Some(Step {
            curve,
            range: [lo, hi],
            bound,
            made: self.removed,
        })
    }

    /// Whether removing a copy of `u` would change the derivatives kept at the ends: its
    /// last copy's index `r` at most `p + kept[0]`, or more than `n - kept[1]`.
    fn blocked(&self, u: f64, kept: [usize; 2]) -> bool {
        let kv = self.current.knot_vector();
        let p = kv.degree();
        let n = kv.point_count().saturating_sub(1);
        let Some(r) = kv.knots().partition_point(|&k| k <= u).checked_sub(1) else {
            return true;
        };
        r <= p.saturating_add(kept[0]) || r.saturating_add(kept[1]) > n
    }

    /// The sum `a + b` rounded up (the sums of bounds are bounds).
    fn up(a: f64, b: f64) -> f64 {
        (a + b) * (1.0 + gamma(1))
    }

    /// Keeps `step` when every span it touches stays within the tolerance; whether it did.
    fn accept(&mut self, step: Step<D>) -> bool {
        let [lo, hi] = step.range;
        let touched: Vec<usize> = (0..self.moved.len())
            .filter(|&i| {
                self.edges
                    .get(i)
                    .zip(self.edges.get(i + 1))
                    .is_some_and(|(&a, &b)| lo <= a && b <= hi)
            })
            .collect();
        let fits = touched.iter().all(|&i| {
            self.moved
                .get(i)
                .is_some_and(|&m| Self::up(m, step.bound) <= self.tolerance)
        });
        if !fits {
            return false;
        }
        for i in touched {
            if let Some(m) = self.moved.get_mut(i) {
                *m = Self::up(*m, step.bound);
            }
        }
        self.removed += 1;
        self.current = step.curve;
        true
    }

    fn finish(self) -> KnotRemoval<D> {
        KnotRemoval {
            bound: self.moved.iter().fold(0.0_f64, |m, &x| m.max(x)),
            curve: self.current,
            removed: self.removed,
        }
    }
}
