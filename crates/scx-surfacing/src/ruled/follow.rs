// Written for solidcorex. Apache-2.0.
//! The far edge of a free strip that follows its rulings' ends (row `PF10352`; the pin's
//! `followed`, SolidCraft #40705).
//!
//! **The far curve** ([`followed`]) is the least-squares fit of the rulings' ends on its edge's
//! own basis, from corner to corner, and nothing else: no fairness, end tangents or joint terms.
//! Those pull the far curve straight by as much however narrow the strip is: a strip 0.5 wide
//! off a wavy edge came out up to 2.9 times too large. While the curve strays past the tolerance
//! the edge is taken with more knots (the same curve, exactly). A far curve that cannot follow
//! is refused, never built wide or narrow.
//!
//! **The knots** ([`rung`]). Round `k` cuts every span of the edge in `2^k`, and, unlike the
//! pin's halving, closes in on each knot the edge has: the direction square to an edge is one
//! order less smooth there than the edge is, so an even halving gains a fourth of the error a
//! round there (a half where the edge's curvature jumps, which the pin ends off the rulings)
//! while it gains a sixteenth elsewhere. The rounds depend on the edge alone, never on the strip's
//! width or angle, so a list of handles still finds its knots by its length when those change
//! ([`knots_for`]).
//!
//! **Work** is paid and polled before it is done ([`pay`]), the lists of knots included.

use scx_bodyq::BodyqError;
use scx_num::banded::solve_banded_many;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;

use super::{
    CLOSE_PER_SPAN, Edge, Field, MAX_FREE, Reading, StripError, StripRefusal, point,
    rational_basis, refused, with_points,
};

/// Rounds of more knots. The pin's `MAX_HALVINGS`, 6, are of a far curve within `1e-5` of the body's
/// size; this one is held to the approximation tolerance.
const ROUNDS: u32 = 9;
/// Rounds that close in on the knots: past them the spans there would be shorter than rounding.
const CLOSING: u32 = 6;
/// How many halvings a round closes in on a knot by, over halving the spans: there the error falls
/// with the span's length alone, elsewhere with its fourth power.
const CLOSER: u32 = 3;
/// The least share of the largest diagonal number a pivot of the fit may be.
const LEAST_PIVOT: f64 = 1e-14;
/// Numbers read, copied or sorted for a unit of the budget.
const LISTED: usize = 16;

/// Work paid and polled before it is done.
pub(super) fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StripError> {
    #[cfg(test)]
    tests::late(budget, stop);
    stop.check().map_err(BodyqError::from)?;
    Ok(budget.charge(units as u64).map_err(BodyqError::from)?)
}

/// [`pay`] for a walk over `count` numbers: a unit for each [`LISTED`] begun.
pub(super) fn pay_list(count: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StripError> {
    pay(count.div_ceil(LISTED), budget, stop)
}

/// The spans of a curve.
pub(super) fn spans(
    c: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, StripError> {
    Ok(Knots::of(c, budget, stop)?
        .spans
        .into_iter()
        .map(|(s, _)| s)
        .collect())
}

/// A curve's knots, read once for all its rounds ([`rung`]).
struct Knots {
    /// Its spans, and which of their two ends are knots to close in on: inside the curve, and
    /// smooth there (not a corner of it, at its degree).
    spans: Vec<([f64; 2], [bool; 2])>,
    joints: usize,
    points: usize,
}

impl Knots {
    fn of(c: &NurbsCurve<3>, budget: &mut Budget, stop: &Stop) -> Result<Self, StripError> {
        pay_list(c.knots().len(), budget, stop)?;
        let (d, p) = (c.domain(), c.degree());
        let (mut spans, mut joints) = (Vec::new(), 0);
        let mut before: Option<(f64, bool)> = None;
        for (t, m) in c.knot_vector().breakpoints() {
            let here = t > d.min() && t < d.max() && m < p;
            joints += usize::from(here);
            if let Some((a, there)) = before
                && a >= d.min()
                && t <= d.max()
            {
                spans.push(([a, t], [there, here]));
            }
            before = Some((t, here));
        }
        Ok(Self {
            spans,
            joints,
            points: c.points().len(),
        })
    }

    /// How many control points [`rung`] `k` has.
    fn count(&self, k: u32, close_in: bool) -> usize {
        let near = if close_in {
            2 * closings(k) as usize * self.joints
        } else {
            0
        };
        self.points + self.spans.len() * ((1_usize << k) - 1) + near
    }
}

/// How often round `k` halves the part beside a knot towards it.
fn closings(k: u32) -> u32 {
    CLOSER * k.min(CLOSING)
}

/// `c`, whose knots are `of`, with each span cut in `2^k` even parts, and, to `close_in` on its
/// knots, the part on either side of each knot it is smooth at halved [`closings`] times towards
/// it (Boehm's insertion: the same curve).
fn rung(
    c: &NurbsCurve<3>,
    of: &Knots,
    k: u32,
    close_in: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let count = of.count(k, close_in);
    pay_list(count, budget, stop)?;
    let parts = 1_u32 << k;
    let near = if close_in { closings(k) } else { 0 };
    let mut knots: Vec<f64> = Vec::with_capacity(count.saturating_sub(of.points));
    for &([a, z], [from, to]) in &of.spans {
        let part = (z - a) / f64::from(parts);
        let by = |halving: u32| part * fmath::powi(0.5, halving as i32);
        if from {
            knots.extend((1..=near).rev().map(|h| a + by(h)));
        }
        knots.extend((1..parts).map(|i| a + (z - a) * f64::from(i) / f64::from(parts)));
        if to {
            knots.extend((1..=near).map(|h| z - by(h)));
        }
    }
    let mut out = c.clone();
    for t in knots {
        pay(1 + out.points().len() / 64, budget, stop)?;
        out = out.insert_knot(t, 1)?;
    }
    Ok(out)
}

/// The edge a list of handles for `count` control points was given for, by its length alone: the
/// edge as it is (`own`), then `needed` (its joints less those it does not need) with its spans
/// halved evenly, as the pin lists them, then one of [`followed`]'s rounds. `None` for a length
/// none of them has.
pub(super) fn knots_for(
    own: &NurbsCurve<3>,
    needed: &NurbsCurve<3>,
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NurbsCurve<3>>, StripError> {
    if own.points().len() == count {
        pay_list(count, budget, stop)?;
        return Ok(Some(own.clone()));
    }
    let knots = Knots::of(needed, budget, stop)?;
    for close_in in [false, true] {
        for k in 0..=ROUNDS {
            if knots.count(k, close_in) == count {
                return rung(needed, &knots, k, close_in, budget, stop).map(Some);
            }
        }
    }
    Ok(None)
}

/// Whether [`knots_for`] would read a list of handles for round `k` as another edge's.
fn taken(own: &NurbsCurve<3>, needed: &Knots, k: u32) -> bool {
    let count = needed.count(k, true);
    k > 0
        && (own.points().len() == count
            || (needed.count(k, false) != count
                && (0..=ROUNDS).any(|j| needed.count(j, false) == count)))
}

/// A free strip to be followed.
pub(super) struct Free<'a> {
    pub(super) edge: &'a Edge<'a>,
    /// The edge's own form: the rulings stand on it, whatever its knots become.
    pub(super) own: &'a NurbsCurve<3>,
    pub(super) field: &'a Field,
    /// The strip's place in the chain.
    pub(super) place: usize,
    /// Its first and last reading: the far edge runs from the one's ruling end to the other's.
    pub(super) ends: [Reading; 2],
    /// Fractions of the edge the far curve is measured at, besides those in its spans.
    pub(super) watch: &'a [f64],
}

impl Free<'_> {
    /// The place a fraction `f` of the way along the edge as the body has it, and its ruling's end.
    fn at(&self, f: f64, budget: &mut Budget, stop: &Stop) -> Result<[Point3; 2], StripError> {
        let r = self.edge.at(self.own, self.field, f, budget, stop)?;
        Ok([r.p, r.p + r.ruling * self.field.distance])
    }
}

/// The strip's edge on the knots its far curve needs, and that far curve: within `tol` of the
/// rulings' ends, and its edge of the body's, at [`CLOSE_PER_SPAN`] places a span and at every
/// place watched (module docs).
/// Sampled between them ([`scx_num::cert::Owed::RuledFarCurve`]).
///
/// More knots by a stated rule while a measured distance is past its bound, not a retry; past
/// [`ROUNDS`] or [`MAX_FREE`] the strip is refused ([`StripRefusal::FarStrays`]).
// perf: some tens of ms for a wavy edge of four spans, one or two before (PF10352), when it missed.
// Each round reads the face at some 13 places a span; a round costs about twice the one
// before it. The fit is banded: its cost runs with the control points.
pub(super) fn followed(
    free: &Free<'_>,
    needed: &NurbsCurve<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsCurve<3>, NurbsCurve<3>), StripError> {
    let knots = Knots::of(needed, budget, stop)?;
    for k in (0..=ROUNDS).filter(|&k| !taken(free.own, &knots, k)) {
        let count = knots.count(k, true);
        if count > MAX_FREE {
            if k == 0 {
                return refused(StripRefusal::TooManyFree(count));
            }
            break;
        }
        let base = rung(needed, &knots, k, true, budget, stop)?;
        let top = fitted(free, &base, budget, stop)?;
        if !strays(free, &base, &top, tol, budget, stop)? {
            return Ok((base, top));
        }
    }
    refused(StripRefusal::FarStrays {
        strip: free.place,
        tol,
    })
}

/// The far curve on `base`'s knots and weights nearest the rulings' ends in least squares, at the
/// Greville abscissae and [`CLOSE_PER_SPAN`] places inside each span; its ends the rulings' own.
fn fitted(
    free: &Free<'_>,
    base: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let singular = || StripError::Refused(StripRefusal::Singular);
    let [a, b] = free.ends.map(|r| r.p + r.ruling * free.field.distance);
    let (count, p, d) = (base.points().len(), base.degree(), base.domain());
    let m = count.saturating_sub(2);
    if m == 0 {
        return with_points(base, &[a, b]);
    }
    let within = spans(base, budget, stop)?;
    let width = 2 * p + 1;
    let listed = count * p + within.len() * CLOSE_PER_SPAN + m * width;
    pay_list(listed, budget, stop)?;
    let mut at: Vec<f64> = (0..count)
        .map(|i| base.knots().iter().skip(i + 1).take(p).sum::<f64>() / p.max(1) as f64)
        .collect();
    for [a, z] in within {
        at.extend(
            (0..CLOSE_PER_SPAN).map(|q| a + (z - a) * (q as f64 + 0.5) / CLOSE_PER_SPAN as f64),
        );
    }
    let mut rows = vec![0.0; m * width];
    let mut right = vec![[0.0; 3]; m];
    for t in at {
        let t = t.clamp(d.min(), d.max());
        pay(1, budget, stop)?;
        let [_, end] = free.at((t - d.min()) / (d.max() - d.min()), budget, stop)?;
        let mut rest = end.to_vec();
        let mut unknown: Vec<(usize, f64)> = Vec::with_capacity(p + 1);
        for (i, [r, ..]) in rational_basis(base, t).ok_or_else(singular)? {
            if i == 0 {
                rest -= a.to_vec() * r;
            } else if i > m {
                rest -= b.to_vec() * r;
            } else {
                unknown.push((i - 1, r));
            }
        }
        for &(i, ri) in &unknown {
            for &(j, rj) in &unknown {
                if let Some(x) = rows.get_mut(i * width + j + p - i) {
                    *x += ri * rj;
                }
            }
            if let Some(x) = right.get_mut(i) {
                for (x, r) in x.iter_mut().zip([rest.x, rest.y, rest.z]) {
                    *x += ri * r;
                }
            }
        }
    }
    pay(m * (p + 1), budget, stop)?;
    let x = solve_banded_many(m, p, &rows, &right, LEAST_PIVOT).map_err(|_| singular())?;
    let points: Vec<Point3> = core::iter::once(a)
        .chain(x.into_iter().map(Point3::from_array))
        .chain([b])
        .collect();
    with_points(base, &points)
}

/// Whether `top` is more than `tol` from a ruling's end, or `base` from the body's edge, where
/// they are measured ([`followed`]): between the places the fit read, and at the knots.
fn strays(
    free: &Free<'_>,
    base: &NurbsCurve<3>,
    top: &NurbsCurve<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let d = base.domain();
    let inside = spans(base, budget, stop)?.into_iter().flat_map(|[a, z]| {
        (0..CLOSE_PER_SPAN).map(move |q| a + (z - a) * q as f64 / CLOSE_PER_SPAN as f64)
    });
    let at = free
        .watch
        .iter()
        .copied()
        .chain(inside.map(|t| (t - d.min()) / (d.max() - d.min())));
    for f in at {
        pay(1, budget, stop)?;
        for (c, want) in [base, top].into_iter().zip(free.at(f, budget, stop)?) {
            let on =
                point(c, f).ok_or(StripError::Refused(StripRefusal::NoTangent(free.edge.id)))?;
            // a distance that is not a number strays
            if on.distance(want).partial_cmp(&tol) != Some(core::cmp::Ordering::Less) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
#[path = "follow/tests.rs"]
mod tests;
