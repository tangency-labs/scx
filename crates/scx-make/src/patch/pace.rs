// Written for solidcorex. Apache-2.0.
//! A side read by its length (issue #2841; the pin's `nurbs::network`, whose `Track` measures
//! every curve by its normalised arc length).
//!
//! A boundary surface joins its curves point to point, and how a curve is written (its knots, its
//! pieces, its weights) is no part of its shape. So a curve of a boundary surface runs by its
//! length: at the parameter `x` it is `x` of its length from its start.
//!
//! **Weights.** The blends add homogeneous curves, so a weight that varies along one curve scales
//! what the curves across add there, though the curve itself is the same at every parameter. Only
//! curves of constant weight blend as their points do. A line is written plainly first ([`is_line`]:
//! its poles on it and never running back, which proves the curve does neither), so its weights
//! and its pace are gone before anything else is asked.
//!
//! **Kept as given** ([`by_length`]) where that is the same surface within the zone: a family of
//! constant weights whose curves all run by their length already; and a family whose curves are at
//! equal shares of their lengths at equal parameters, across lines or nothing. The surface is
//! then `sum N_k(v) w_k(u) C_k(u) / sum N_k(v) w_k(u)`, whose points do not depend on the pace the
//! `C_k` share. Its weights fall out where every curve's are the same function but for a factor
//! ([`same_weights`]); between two curves they only move a point along the straight ruling. Across one curve
//! that is no line, the family's weights must be constant too. So alike arcs with lines across
//! stay exact. So is a net of one curve carried along another ([`translates`]), whatever their
//! paces.
//!
//! **Refitted** otherwise: the other curves of the family as `C2` cubic splines through their
//! points at equal shares of length, on one mesh for the whole family, so opposite curves hold the
//! same knots and none a rounding apart. The mesh starts at every knot of every curve and halves
//! where a refit is off its curve by more than [`REFIT_SHARE`] of the zone. A curve is refitted
//! apart on either side of a knot where it is not `C2`: its tangent, and so a corner, is kept
//! there exactly. That test is sampled and bounds nothing: the finished surface is proved against
//! the curve as given ([`Paced::given_at`]), so the bound a maker returns states the refit's error.

use super::across::{BREAK_GAP, Mesh};
use super::gordon::{collapsed, unit_of};
use super::{H, PatchError, PatchRefusal, at, defect, ends, homogeneous, lift, project};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{self, End};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_surface::certificate::SpanBound;

/// The first steps of the length table over each span between a curve's knots.
const PACE_STEPS: usize = 32;
/// The Gauss-Legendre points and weights on `[-1, 1]` a step's length is integrated at.
const GAUSS: [(f64, f64); 3] = [
    (-0.774_596_669_241_483_4, 5.0 / 9.0),
    (0.0, 8.0 / 9.0),
    (0.774_596_669_241_483_4, 5.0 / 9.0),
];
/// How many stored numbers, table entries or steps of a walk one unit of the budget reads.
const READS_A_UNIT: usize = 32;

/// Pays for `n` cheap reads before they are made, one unit for [`READS_A_UNIT`], and polls the stop.
pub(super) fn pay(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), PatchError> {
    stop.check().map_err(|_| PatchError::Stopped)?;
    charge(budget, n.div_ceil(READS_A_UNIT))
}

/// Polls the stop.
pub(super) fn poll(stop: &Stop) -> Result<(), PatchError> {
    stop.check().map_err(|_| PatchError::Stopped)
}

/// A curve's length from its start at rising unit parameters, as shares of the whole.
#[derive(Debug, Clone)]
pub(super) struct Pace {
    pub(super) own: Vec<f64>,
    pub(super) share: Vec<f64>,
    pub(super) length: f64,
}

/// The unit parameters a curve is measured at: [`PACE_STEPS`] a span between its knots, rising.
/// Paid for by a unit a knot, which is a unit for every [`PACE_STEPS`] of them.
pub(super) fn steps(
    c: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, PatchError> {
    poll(stop)?;
    charge(budget, c.knots().len())?;
    let knots: Vec<f64> = c
        .knot_vector()
        .breakpoints()
        .map(|(t, _)| unit_of(c, t))
        .collect();
    let mut out = super::gordon::samples(&knots, PACE_STEPS);
    out.dedup();
    Ok(out)
}

/// The rising `xs` and `keep` in one rising list: every entry of `keep`, and those of `xs` further
/// than [`BREAK_GAP`] from each of them and from the one of `xs` kept before. One walk along both.
fn told_apart(xs: &[f64], keep: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::with_capacity(xs.len() + keep.len());
    let mut rest = keep.iter().copied().peekable();
    let (mut kept, mut own) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &x in xs {
        while let Some(k) = rest.next_if(|k| *k <= x) {
            out.push(k);
            kept = k;
        }
        let clear = rest.peek().is_none_or(|k| k - x > BREAK_GAP);
        if clear && x - kept > BREAK_GAP && x - own > BREAK_GAP {
            out.push(x);
            own = x;
        }
    }
    out.extend(rest);
    out
}

/// How far, over the coarse length of the whole curve, a step's length may be from its halves'.
const STEP_ERROR: f64 = 1e-11;

/// The length of `c` between its unit parameters `a` and `b`, by [`GAUSS`].
fn stretch(c: &NurbsCurve<3>, a: f64, b: f64) -> Result<f64, PatchError> {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = 0.0;
    for (x, weight) in GAUSS {
        sum += weight * half * speed(c, mid + half * x, Approach::Above)?;
    }
    Ok(sum)
}

impl Pace {
    /// `c` measured at its [`steps`], the rising `also` and its ends: the speed integrated over each
    /// step, which is halved until its halves add up to it within [`STEP_ERROR`]. A curve may run
    /// through most of its length in a small part of its parameter, where even steps misread it. A
    /// unit of the `budget` a [`PACE_STEPS`] of them and one a halving, the stop polled at each.
    pub(super) fn new(
        c: &NurbsCurve<3>,
        also: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, PatchError> {
        pay(budget, stop, also.len())?;
        let mut keep = vec![0.0, 1.0];
        keep.extend(also.iter().copied().filter(|s| *s > 0.0 && *s < 1.0));
        keep.sort_by(f64::total_cmp);
        keep.dedup();
        let coarse = told_apart(&steps(c, budget, stop)?, &keep);
        let mut whole = Vec::with_capacity(coarse.len());
        for w in coarse.windows(2) {
            poll(stop)?;
            let &[a, b] = w else {
                return Err(defect("a step of a curve"));
            };
            whole.push((a, b, stretch(c, a, b)?));
        }
        let limit = STEP_ERROR * whole.iter().map(|s| s.2).sum::<f64>();
        let mut own = Vec::with_capacity(coarse.len());
        let mut share = Vec::with_capacity(coarse.len());
        let mut sum = 0.0;
        own.push(0.0);
        share.push(sum);
        let mut open = Vec::new();
        for step in whole {
            open.push(step);
            while let Some((a, b, long)) = open.pop() {
                poll(stop)?;
                let m = 0.5 * (a + b);
                let (l, r) = (stretch(c, a, m)?, stretch(c, m, b)?);
                let off = (l + r - long).abs();
                if off.is_nan() {
                    return Err(defect("a curve's speed"));
                }
                if off <= limit || m - a <= 2.0 * BREAK_GAP {
                    sum += l + r;
                    own.push(b);
                    share.push(sum);
                } else {
                    charge(budget, 1)?;
                    open.push((m, b, r));
                    open.push((a, m, l));
                }
            }
        }
        if sum.is_nan() || sum <= 0.0 {
            return Err(defect("a curve of no length"));
        }
        for x in &mut share {
            *x /= sum;
        }
        if let Some(l) = share.last_mut() {
            *l = 1.0;
        }
        Ok(Self {
            own,
            share,
            length: sum,
        })
    }

    /// The value of `to` where `from` is `x`, both rising, straight between their entries.
    fn read(from: &[f64], to: &[f64], x: f64) -> f64 {
        let k = from
            .partition_point(|&y| y <= x)
            .clamp(1, from.len().max(2) - 1);
        let g = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(0.0);
        let (x0, x1, y0, y1) = (g(from, k - 1), g(from, k), g(to, k - 1), g(to, k));
        if x1 > x0 {
            y0 + (y1 - y0) * ((x - x0) / (x1 - x0)).clamp(0.0, 1.0)
        } else {
            y0
        }
    }

    /// Whether the curve runs by its length: every entry within the `zone` along it.
    fn even(&self, zone: f64) -> bool {
        let mut at = self.own.iter().zip(&self.share);
        at.all(|(s, x)| (s - x).abs() * self.length <= zone)
    }

    /// The curve's length.
    pub(super) const fn length(&self) -> f64 {
        self.length
    }

    pub(super) fn share_at(&self, own: f64) -> f64 {
        Self::read(&self.own, &self.share, own)
    }

    pub(super) fn own_at(&self, share: f64) -> f64 {
        Self::read(&self.share, &self.own, share)
    }

    /// The entries of `from` beside `x`: the index of the one before it.
    fn before(from: &[f64], x: f64) -> usize {
        from.partition_point(|&y| y <= x)
            .clamp(1, from.len().max(2) - 1)
            - 1
    }

    /// The length of `c` from the table's entry `k` to its unit parameter `s`, over the whole.
    fn past(&self, c: &NurbsCurve<3>, k: usize, s: f64) -> Result<f64, PatchError> {
        let a = *self.own.get(k).ok_or(defect("a step of a curve"))?;
        Ok(stretch(c, a, s)? / self.length)
    }

    /// The share of the length of `c` (whose table this is) at `own`, integrated from the entry
    /// before it: [`Pace::share_at`] reads straight between entries, too coarse to fit by.
    pub(super) fn share_of(&self, c: &NurbsCurve<3>, own: f64) -> Result<f64, PatchError> {
        if own <= 0.0 || own >= 1.0 {
            return Ok(own.clamp(0.0, 1.0));
        }
        let k = Self::before(&self.own, own);
        let at = self.share.get(k).copied().ok_or(defect("a share"))?;
        Ok((at + self.past(c, k, own)?).clamp(0.0, 1.0))
    }

    /// The unit parameter of `c` (whose table this is) at the `share` of its length: Newton's
    /// steps in the table's interval, halved where one leaves it.
    pub(super) fn own_of(&self, c: &NurbsCurve<3>, share: f64) -> Result<f64, PatchError> {
        if share <= 0.0 || share >= 1.0 {
            return Ok(share.clamp(0.0, 1.0));
        }
        let k = Self::before(&self.share, share);
        let (Some(&from), Some(&a), Some(&b)) =
            (self.share.get(k), self.own.get(k), self.own.get(k + 1))
        else {
            return Err(defect("a share"));
        };
        let (mut lo, mut hi) = (a, b);
        let mut s = self.own_at(share);
        for _ in 0..NEWTON_STEPS {
            let off = from + self.past(c, k, s)? - share;
            if off > 0.0 {
                hi = s;
            } else {
                lo = s;
            }
            let next = s - off * self.length / speed(c, s, Approach::Above)?;
            let next = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
            if (next - s).abs() <= f64::EPSILON {
                return Ok(next);
            }
            s = next;
        }
        Ok(s)
    }
}

/// The length of `c`'s derivative by its unit parameter at `s`, read from `side`.
pub(super) fn speed(c: &NurbsCurve<3>, s: f64, side: Approach) -> Result<f64, PatchError> {
    let d = c.domain();
    let width = d.max() - d.min();
    let t = if s >= 1.0 {
        d.max()
    } else {
        d.min() + width * s
    };
    let [_, [x, y, z]] = c
        .derivs::<2>(t, side)
        .map_err(|_| defect("a curve's derivative"))?;
    Ok((x * x + y * y + z * z).sqrt() * width)
}

/// Whether the curves `rings` keep pace on their own parameters: at each measured parameter of either,
/// every one is at the same share of its length as the first, within the `zone` along it.
pub(super) fn keep_pace(
    rings: &[&NurbsCurve<3>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let Some((first, rest)) = rings.split_first() else {
        return Ok(true);
    };
    for c in rest {
        let (sa, sb) = (steps(first, budget, stop)?, steps(c, budget, stop)?);
        let a = Pace::new(first, &sb, budget, stop)?;
        let b = Pace::new(c, &sa, budget, stop)?;
        let long = a.length.max(b.length);
        pay(budget, stop, a.own.len() + b.own.len())?;
        // either may be measured at steps the other is not: both are integrated to them
        for &s in a.own.iter().chain(&b.own) {
            poll(stop)?;
            let off = (a.share_of(first, s)? - b.share_of(c, s)?).abs() * long;
            if off.is_nan() || off > zone {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The most steps of [`Pace::own_of`].
const NEWTON_STEPS: usize = 60;
/// The part of the zone a refit may be off its curve; the rest is the surface's.
const REFIT_SHARE: f64 = 0.125;
/// The most times a span between two nodes is halved ([`Paced::nodes`]).
pub(super) const MOST_HALVINGS: usize = 12;
/// The most spans of a refit's mesh.
const MAX_REFIT_SPANS: usize = 8192;

/// A curve refitted to run by its length on `[0, 1]`, beside the curve as given.
#[derive(Debug, Clone)]
pub(super) struct Paced {
    /// The refit.
    pub(super) curve: NurbsCurve<3>,
    /// The curve as given.
    form: NurbsCurve<3>,
    places: Places,
    /// The parameters of the refit where a certificate's node belongs: its knots, and those the
    /// curve was given with.
    knots: Vec<f64>,
    /// How far the refit may be off the curve.
    within: f64,
}

/// Where a curve is at the family's common breaks.
#[derive(Debug, Clone)]
struct Places {
    pace: Pace,
    /// The family's first breaks, on the refit's parameter.
    breaks: Vec<f64>,
    /// The curve's own unit parameter at each break, its own knot exactly where that is one.
    own: Vec<f64>,
    /// The share of the curve's length at each `own`.
    share: Vec<f64>,
    /// Whether the refit is parted at the break.
    parted: Vec<bool>,
}

impl Places {
    /// The curve's own unit parameter at the refit's parameter `x`.
    fn at(&self, c: &NurbsCurve<3>, x: f64) -> Result<f64, PatchError> {
        let j = Pace::before(&self.breaks, x);
        let g = |v: &[f64], i: usize| v.get(i).copied().ok_or(defect("a refit's break"));
        for i in [j, j + 1] {
            if g(&self.breaks, i)? == x {
                return g(&self.own, i);
            }
        }
        let (x0, x1) = (g(&self.breaks, j)?, g(&self.breaks, j + 1)?);
        let (a, b) = (g(&self.share, j)?, g(&self.share, j + 1)?);
        self.pace.own_of(c, a + (b - a) * ((x - x0) / (x1 - x0)))
    }

    /// The refit's parameters where the inner knots of `c` lie that are at none of the breaks. A
    /// piece next to none long may hold a good part of the curve's own parameters: a pair of a
    /// certificate that ran over its start would be matched far off.
    fn of_knots(
        &self,
        c: &NurbsCurve<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, PatchError> {
        pay(budget, stop, c.knots().len())?;
        let mut out = Vec::new();
        for (t, _) in c.knot_vector().breakpoints() {
            poll(stop)?;
            let own = unit_of(c, t);
            if self.own.binary_search_by(|o| o.total_cmp(&own)).is_ok() {
                continue;
            }
            let share = self.pace.share_of(c, own)?;
            let j = Pace::before(&self.share, share);
            let of = |v: &[f64]| match (v.get(j), v.get(j + 1)) {
                (Some(a), Some(b)) => Ok((*a, *b)),
                _ => Err(defect("a refit's break")),
            };
            let ((x0, x1), (a, b)) = (of(&self.breaks)?, of(&self.share)?);
            let x = x0 + (x1 - x0) * ((share - a) / (b - a));
            if x > 0.0 && x < 1.0 {
                out.push(x);
            }
        }
        Ok(out)
    }

    /// The derivative by `x` of the curve run by its length, at the break `x` read from `side`.
    fn tangent(&self, c: &NurbsCurve<3>, x: f64, side: Approach) -> Result<[f64; 3], PatchError> {
        let s = self.at(c, x)?;
        let i = match side {
            Approach::Above => Pace::before(&self.breaks, x),
            Approach::Below => {
                self.breaks
                    .partition_point(|&b| b < x)
                    .clamp(1, self.breaks.len().max(2) - 1)
                    - 1
            }
        };
        let step = |v: &[f64]| match (v.get(i), v.get(i + 1)) {
            (Some(a), Some(b)) => Ok(b - a),
            _ => Err(defect("a refit's break")),
        };
        let rate = self.pace.length * step(&self.share)? / step(&self.breaks)?;
        let d = c.domain();
        let t = if s >= 1.0 {
            d.max()
        } else {
            d.min() + (d.max() - d.min()) * s
        };
        let [_, r1, r2] = c
            .derivs::<3>(t, side)
            .map_err(|_| defect("a curve's derivatives"))?;
        let r1 = Vec3::new(r1[0], r1[1], r1[2]);
        // where the curve stands still, the way it sets off or arrives
        let way = if r1.length() * (d.max() - d.min()) > STILL * self.pace.length {
            r1
        } else {
            let turn = Vec3::new(r2[0], r2[1], r2[2]);
            match side {
                Approach::Above => turn,
                Approach::Below => turn * -1.0,
            }
        };
        let long = way.length();
        if !(long.is_finite() && long > 0.0) {
            return Err(defect("a curve that stands still"));
        }
        Ok((way * (rate / long)).to_array())
    }

    /// The refit through the curve's points at the `sites`, which hold every break.
    fn fitted(
        &self,
        c: &NurbsCurve<3>,
        sites: &[f64],
        stop: &Stop,
    ) -> Result<NurbsCurve<3>, PatchError> {
        let mut knots: Vec<f64> = Vec::with_capacity(sites.len() + 6);
        let mut points: Vec<[f64; 3]> = Vec::with_capacity(sites.len() + 2);
        let mut from = 0;
        let mut next = 0;
        for (i, &x) in sites.iter().enumerate().skip(1) {
            while self.breaks.get(next).is_some_and(|b| *b < x) {
                next += 1;
            }
            let parted =
                self.breaks.get(next) == Some(&x) && self.parted.get(next).copied() == Some(true);
            if !(parted || i + 1 == sites.len()) {
                continue;
            }
            let t = sites.get(from..=i).ok_or(defect("a refit's sites"))?;
            let (Some(&a), Some(&b)) = (t.first(), t.last()) else {
                return Err(defect("a refit's sites"));
            };
            let data = t
                .iter()
                .map(|&x| {
                    poll(stop)?;
                    Ok(point(c, self.at(c, x)?)?.to_array())
                })
                .collect::<Result<Vec<_>, PatchError>>()?;
            let mut own = vec![a; 3];
            own.extend_from_slice(t);
            own.extend([b; 3]);
            let kv = KnotVector::new(3, own.clone()).map_err(PatchError::Compatible)?;
            let start = End::Tangent {
                d1: self.tangent(c, a, Approach::Above)?,
            };
            let end = End::Tangent {
                d1: self.tangent(c, b, Approach::Below)?,
            };
            let piece = fit::interpolate_on(&kv, &data, t, &start, &end)
                .map_err(|cause| {
                    PatchError::Fit(SurfaceFitError::Fit {
                        axis: ParamAxis::U,
                        cause,
                    })
                })?
                .into_curve()
                .map_err(PatchError::Compatible)?;
            // the piece before ends where this one starts, its last knot once less
            if from == 0 {
                knots = own;
                points.extend_from_slice(piece.points());
            } else {
                knots.pop();
                knots.extend(own.iter().skip(4));
                points.extend(piece.points().iter().skip(1));
            }
            from = i;
        }
        let kv = KnotVector::new(3, knots).map_err(PatchError::Compatible)?;
        NurbsCurve::new(kv, points, None).map_err(PatchError::Compatible)
    }
}

/// The speed, over a curve's length, under which it stands still.
const STILL: f64 = 1e-9;

impl Paced {
    /// The curve as given, which the surface is proved against.
    pub(super) const fn form(&self) -> &NurbsCurve<3> {
        &self.form
    }

    /// The refit's parameter at the curve's own unit parameter `own`.
    pub(super) fn share_of(&self, own: f64) -> Result<f64, PatchError> {
        self.places.pace.share_of(&self.form, own)
    }

    /// The parameter of the curve as given at the refit's parameter `s`.
    pub(super) fn given_at(&self, s: f64) -> Result<f64, PatchError> {
        let own = self.places.at(&self.form, s)?;
        let d = self.form.domain();
        Ok(if own >= 1.0 {
            d.max()
        } else {
            d.min() + (d.max() - d.min()) * own
        })
    }

    /// Where a certificate's node belongs, rising from 0 to 1.
    pub(super) fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// The certificate's nodes `(x, s)`: the surface's rising parameters `xs` with the refit's
    /// there, `along(x)`. The certificate pairs points straight between two nodes, and a curve's own
    /// parameter is not straight in its length: a span where the pairing is off by more than the
    /// refit may be, along the curve, is halved until it is not: where the parameter bunches, the
    /// halves do too.
    pub(super) fn nodes(
        &self,
        xs: &[f64],
        along: impl Fn(f64) -> f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(f64, f64)>, PatchError> {
        let c = &self.form;
        halved(
            c,
            xs,
            along,
            |s| self.places.at(c, s),
            self.within,
            budget,
            stop,
        )
    }
}

/// The nodes `(x, along(x))` at the rising `xs`, each span halved until the curve `c`, at its unit
/// parameter `own(along(x))`, is paired straight to `within` along itself.
pub(super) fn halved(
    c: &NurbsCurve<3>,
    xs: &[f64],
    along: impl Fn(f64) -> f64,
    own: impl Fn(f64) -> Result<f64, PatchError>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, PatchError> {
    pay(budget, stop, xs.len())?;
    let given = |x: f64| own(along(x));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(xs.len());
    let mut open = Vec::new();
    for w in xs.windows(2) {
        let &[a, b] = w else {
            return Err(defect("a pair of nodes"));
        };
        open.push((a, b, given(a)?, given(b)?, 0));
        while let Some((a, b, ga, gb, cuts)) = open.pop() {
            poll(stop)?;
            let x = 0.5 * (a + b);
            let mid = given(x)?;
            let off = (mid - 0.5 * (ga + gb)).abs() * speed(c, mid, Approach::Above)?;
            if off <= within || cuts == MOST_HALVINGS || x <= a || x >= b {
                out.push((a, along(a)));
            } else {
                charge(budget, 1)?;
                open.push((x, b, mid, gb, cuts + 1));
                open.push((a, x, ga, mid, cuts + 1));
            }
        }
    }
    out.extend(xs.last().map(|&x| (x, along(x))));
    Ok(out)
}

/// Whether the curves of `family` are one curve moved without a turn, their points polynomial in
/// their parameters: control points apart by one vector each, within the `zone`. Where both
/// directions of a net are so, its surface is one curve carried along the other, whatever pace
/// either has.
pub(super) fn translates(
    family: &[&NurbsCurve<3>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let Some((first, rest)) = family.split_first() else {
        return Ok(true);
    };
    if family
        .iter()
        .any(|c| c.weights().is_some() || c.knots().len() != first.knots().len())
    {
        return Ok(false);
    }
    let start = |c: &NurbsCurve<3>| c.points().first().copied().unwrap_or([0.0; 3]);
    let a = start(first);
    for c in rest {
        pay(budget, stop, 2 * c.knots().len())?;
        let b = start(c);
        let mut knots = first.knots().iter().zip(c.knots());
        let mut points = first.points().iter().zip(c.points());
        let alike = c.degree() == first.degree()
            && knots.all(|(s, t)| unit_of(first, *s) == unit_of(c, *t))
            && points.all(|(p, q)| {
                let d: [f64; 3] = core::array::from_fn(|i| {
                    let g = |v: &[f64; 3]| v.get(i).copied().unwrap_or(0.0);
                    (g(q) - g(&b)) - (g(p) - g(&a))
                });
                Vec3::new(d[0], d[1], d[2]).length() <= zone
            });
        if !alike {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Takes `n` units of the `budget`.
fn charge(budget: &mut Budget, n: usize) -> Result<(), PatchError> {
    budget.charge(n as u64).map_err(PatchError::Exhausted)
}

/// What a family's curves are blended across.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Across {
    /// Lines, or nothing.
    Lines,
    /// One curve that is no line, the same all along the family.
    One,
    /// Curves.
    Curves,
}

/// How a curve of a family goes into its blend.
#[derive(Debug, Clone)]
pub(super) enum Run {
    /// As it is written.
    Kept,
    /// A curve collapsed to a point, on these homogeneous points: its own weights would scale what
    /// the curves across add.
    Point(NurbsCurve<4>),
    /// Refitted.
    Refit(Box<Paced>),
}

/// A curve of a family: as given, and the form its blend takes it in.
pub(super) type Member<'c> = (&'c NurbsCurve<3>, &'c NurbsCurve<4>);

/// Whether `c` is a line from its start to its end that never runs back, however it is written: its
/// poles within `REFIT_SHARE` of the `zone` of the line and never falling along it. The weights are
/// positive, so the curve is as near and never falls either (its variation is at most its poles').
/// A curve collapsed to a point is one.
pub(super) fn is_line(
    c: &NurbsCurve<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    pay(budget, stop, c.points().len())?;
    if collapsed(c, zone) {
        return Ok(true);
    }
    let [a, b] = ends(c)?;
    let way = b - a;
    let long = way.length();
    if long.is_nan() || long <= 0.0 {
        return Ok(false);
    }
    let within = zone * REFIT_SHARE;
    let mut far = 0.0;
    Ok(c.points().iter().all(|p| {
        let d = Point3::new(p[0], p[1], p[2]) - a;
        let along = d.dot(way) / long;
        // a pole behind by rounding alone is none that runs back
        let rises = along >= far - BACK_ULPS * f64::EPSILON * long && along <= long + within;
        far = along.max(far);
        rises && (d - way * (along / long)).length() <= within
    }))
}

/// Whether every curve of a family is a line ([`is_line`]).
pub(super) fn all_lines<'c>(
    family: impl IntoIterator<Item = &'c NurbsCurve<3>>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    for c in family {
        if !is_line(c, zone, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The ulps of a line's length its poles may fall back by.
const BACK_ULPS: f64 = 16.0;

/// Whether the weights of `c` are one constant, as far as a point of a sheet `size` across tells
/// `within`.
fn constant_weights(c: &NurbsCurve<3>, size: f64, within: f64) -> bool {
    let Some(w) = c.weights() else { return true };
    let low = w.iter().copied().fold(f64::INFINITY, f64::min);
    let high = w.iter().copied().fold(0.0, f64::max);
    (high / low - 1.0) * size <= within
}

/// The diagonal of the box of the family's poles.
fn size_of(family: &[Member<'_>]) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in family.iter().flat_map(|(c, _)| c.points()) {
        for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    let [x, y, z] = core::array::from_fn(|i| {
        let g = |v: &[f64; 3]| v.get(i).copied().unwrap_or(0.0);
        g(&hi) - g(&lo)
    });
    Vec3::new(x, y, z).length()
}

/// Whether the weights along `works` are one function but for a factor each, as [`constant_weights`]
/// tells: read at degree + 1 parameters of each span between their knots, which is all a polynomial of
/// that degree has. Forms written alike agree to rounding.
fn same_weights(
    works: &[&NurbsCurve<4>],
    size: f64,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let mut knots: Vec<f64> = Vec::new();
    for c in works {
        pay(budget, stop, c.knots().len())?;
        knots.extend(c.knot_vector().breakpoints().map(|(t, _)| t));
    }
    knots.sort_by(f64::total_cmp);
    knots.dedup();
    let degree = works.iter().map(|c| c.degree()).max().unwrap_or(1);
    let at = super::gordon::samples(&knots, degree);
    let mut first: Option<Vec<f64>> = None;
    for c in works {
        pay(budget, stop, at.len())?;
        let mut row = Vec::with_capacity(at.len());
        for &x in &at {
            poll(stop)?;
            let h: H = c
                .point(x, Approach::Above)
                .map_err(PatchError::Compatible)?;
            row.push(h[3]);
        }
        let start = row.first().copied().ok_or(defect("a curve's weights"))?;
        for w in &mut row {
            *w /= start;
        }
        let Some(first) = &first else {
            first = Some(row);
            continue;
        };
        if !first
            .iter()
            .zip(&row)
            .all(|(a, b)| (a / b - 1.0).abs() * size <= within)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the closed curves `rings`, `count` with those collapsed to a point, blend across lines as
/// their points do: they keep pace, and their weights fall out (module docs).
pub(super) fn keep_together(
    rings: &[Member<'_>],
    count: usize,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let within = zone * REFIT_SHARE;
    let rails: Vec<&NurbsCurve<3>> = rings.iter().map(|m| m.0).collect();
    for c in &rails {
        pay(budget, stop, 4 * c.points().len())?;
    }
    let size = size_of(rings);
    let works: Vec<&NurbsCurve<4>> = rings.iter().map(|m| m.1).collect();
    Ok(keep_pace(&rails, zone, budget, stop)?
        && (count <= 2
            || rails.iter().all(|c| constant_weights(c, size, within))
            || same_weights(&works, size, within, budget, stop)?))
}

/// The curve `c` collapsed to a point, on the weights of `like`, or its own poles without weights.
pub(super) fn point_on(
    c: &NurbsCurve<3>,
    like: Option<&NurbsCurve<4>>,
) -> Result<NurbsCurve<4>, PatchError> {
    if let Some(like) = like {
        let &[x, y, z] = c.points().first().ok_or(defect("a curve without points"))?;
        let points = like
            .points()
            .iter()
            .map(|h| lift(Point3::new(x, y, z), h[3]))
            .collect();
        return NurbsCurve::new(like.knot_vector().clone(), points, None)
            .map_err(PatchError::Compatible);
    }
    let bare = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), None)
        .map_err(PatchError::Compatible)?;
    super::unit(&homogeneous(&bare)?)
}

/// `rail` at the parameters `work` runs at. The two differ where the end weights do: writing the form
/// with end weights of 1 changes its pace.
fn as_run(rail: &NurbsCurve<3>, work: &NurbsCurve<4>) -> Result<NurbsCurve<3>, PatchError> {
    if rail.weights().is_none_or(|w| w.first() == w.last()) {
        return Ok(rail.clone());
    }
    let points = work
        .points()
        .iter()
        .map(|h| project(*h).to_array())
        .collect();
    let weights = work.points().iter().map(|h| h[3]).collect();
    NurbsCurve::new(work.knot_vector().clone(), points, Some(weights))
        .map_err(PatchError::Compatible)
}

/// How each curve of `family`, one direction's, goes into the blend `across` the other (module docs).
/// A curve measured is one unit of the `budget` a span, and so is a round of its refit.
pub(super) fn by_length(
    family: &[Member<'_>],
    across: Across,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, PatchError> {
    let within = zone * REFIT_SHARE;
    let rails: Vec<&NurbsCurve<3>> = family.iter().map(|m| m.0).collect();
    for c in &rails {
        pay(budget, stop, 4 * c.points().len())?;
    }
    let size = size_of(family);
    let mut out = vec![Run::Kept; family.len()];
    // each curve's measure and whether it is even; the curves that are no lines
    let mut paces: Vec<Option<(Pace, bool)>> = Vec::with_capacity(family.len());
    let mut bent = Vec::new();
    let mut lines = false;
    let (mut plain, mut even) = (true, true);
    for (k, ((c, work), slot)) in family.iter().zip(&mut out).enumerate() {
        if collapsed(c, zone) {
            paces.push(None);
            continue;
        }
        let run = as_run(c, work)?;
        let bare = constant_weights(&run, size, within);
        let pace = Pace::new(&run, &[], budget, stop)?;
        let by = pace.even(zone);
        if is_line(c, zone, budget, stop)? {
            lines = true;
            if bare && by {
                paces.push(Some((pace, true)));
            } else {
                *slot = Run::Refit(Box::new(written_plainly(c, within, zone, budget, stop)?));
                paces.push(None);
            }
            continue;
        }
        plain &= bare;
        even &= by;
        bent.push((k, run));
        paces.push(Some((pace, bare && by)));
    }
    let works: Vec<&NurbsCurve<4>> = bent
        .iter()
        .filter_map(|b| family.get(b.0))
        .map(|m| m.1)
        .collect();
    let runs: Vec<&NurbsCurve<3>> = bent.iter().map(|b| &b.1).collect();
    let kept = (plain && even)
        || (across != Across::Curves
            && (plain
                || (across == Across::Lines
                    && (family.len() <= 2
                        || (!lines && same_weights(&works, size, within, budget, stop)?))))
            && if lines {
                even
            } else {
                keep_pace(&runs, zone, budget, stop)?
            });
    // a point's own weights go; among more than two curves whose weights are kept it takes theirs
    let like = if kept && !plain && family.len() > 2 {
        works.first().copied()
    } else {
        None
    };
    for ((c, _), slot) in family.iter().zip(&mut out) {
        if collapsed(c, zone) && (like.is_some() || !constant_weights(c, size, 0.0)) {
            *slot = Run::Point(point_on(c, like)?);
        }
    }
    if !kept {
        refitted(&rails, paces, &mut out, zone, budget, stop)?;
    }
    Ok(out)
}

/// The line `c` as the one span between its ends, run by its length.
fn written_plainly(
    c: &NurbsCurve<3>,
    within: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Paced, PatchError> {
    let pace = Pace::new(c, &[], budget, stop)?;
    let near = (zone / pace.length).max(BREAK_GAP);
    let paces = [Some((pace, false))];
    let breaks = family_breaks(&[c], &paces, near, budget, stop)?;
    let [Some((pace, _))] = paces else {
        return Err(defect("a line's measure"));
    };
    let places = placed(c, pace, &breaks, near, budget, stop)?;
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(PatchError::Compatible)?;
    let points = ends(c)?.map(Point3::to_array).to_vec();
    Ok(Paced {
        curve: NurbsCurve::new(kv, points, None).map_err(PatchError::Compatible)?,
        form: c.clone(),
        places,
        knots: breaks,
        within,
    })
}

/// Refits every curve of `family` whose measure in `paces` says it is not kept, on one mesh, into its
/// slot of `out`.
fn refitted(
    family: &[&NurbsCurve<3>],
    mut paces: Vec<Option<(Pace, bool)>>,
    out: &mut [Run],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    // measured as given, which is what a refit follows
    for (c, p) in family.iter().zip(&mut paces) {
        if let Some((pace, false)) = p {
            *pace = Pace::new(c, &[], budget, stop)?;
        }
    }
    let longest = paces
        .iter()
        .flatten()
        .map(|p| p.0.length)
        .fold(0.0, f64::max);
    let near = (zone / longest).max(BREAK_GAP);
    let breaks = family_breaks(family, &paces, near, budget, stop)?;
    let past = |bound| PatchError::Refused(PatchRefusal::PastTolerance { bound });
    if breaks.len() > MAX_REFIT_SPANS + 1 {
        return Err(past(SpanBound::Unbounded));
    }
    let mut mesh = Mesh::new(&breaks, 1)?;
    let mut places = Vec::with_capacity(family.len());
    for (c, p) in family.iter().zip(paces) {
        places.push(match p {
            Some((pace, false)) => Some(placed(c, pace, &breaks, near, budget, stop)?),
            _ => None,
        });
    }
    let within = zone * REFIT_SHARE;
    // Each round halves the spans a refit misses: a span is not halved below the width two breaks
    // are told apart by, and the mesh never holds more than its most spans.
    loop {
        let sites = mesh.breaks()?;
        let mut cut = vec![false; mesh.len()];
        let mut worst: f64 = 0.0;
        let mut curves = Vec::with_capacity(family.len());
        for (c, p) in family.iter().zip(&places) {
            poll(stop)?;
            let Some(p) = p else {
                curves.push(None);
                continue;
            };
            charge(budget, mesh.len())?;
            let curve = p.fitted(c, &sites, stop)?;
            for (w, cut) in sites.windows(2).zip(&mut cut) {
                poll(stop)?;
                let &[a, b] = w else {
                    return Err(defect("a span of a refit"));
                };
                for f in [0.25, 0.5, 0.75] {
                    let x = a + (b - a) * f;
                    let off = at(&curve, x)?.distance(point(c, p.at(c, x)?)?);
                    worst = worst.max(off);
                    *cut |= off.is_nan() || off > within;
                }
            }
            curves.push(Some(curve));
        }
        let more = cut.iter().filter(|c| **c).count();
        if more == 0 {
            for (((c, p), curve), slot) in family.iter().zip(places).zip(curves).zip(out) {
                let (Some(places), Some(curve)) = (p, curve) else {
                    continue;
                };
                let mut knots = places.of_knots(c, budget, stop)?;
                knots.extend(curve.knot_vector().breakpoints().map(|(t, _)| t));
                knots.sort_by(f64::total_cmp);
                knots.dedup();
                *slot = Run::Refit(Box::new(Paced {
                    knots,
                    curve,
                    form: (*c).clone(),
                    places,
                    within,
                }));
            }
            return Ok(());
        }
        let fine = mesh
            .widths()?
            .iter()
            .zip(&cut)
            .any(|(w, c)| *c && w / 2.0 < 2.0 * BREAK_GAP);
        if fine || mesh.len() + more > MAX_REFIT_SPANS {
            return Err(past(SpanBound::Bounded(scx_num::units::Length::from_mm(
                worst,
            ))));
        }
        mesh.split(&cut)?;
    }
}

/// The breaks a family's refits start from: the knots of every curve, at their shares of its
/// length, one for each run of them within `near` of its first; a curve that is kept keeps its
/// knots exactly.
fn family_breaks(
    family: &[&NurbsCurve<3>],
    paces: &[Option<(Pace, bool)>],
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, PatchError> {
    let mut all: Vec<(f64, bool)> = Vec::new();
    for (c, p) in family.iter().zip(paces) {
        let Some((p, even)) = p else { continue };
        pay(budget, stop, c.knots().len())?;
        for (t, _) in c.knot_vector().breakpoints() {
            let own = unit_of(c, t);
            all.push((if *even { own } else { p.share_of(c, own)? }, *even));
        }
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out = vec![(0.0, true)];
    for (x, even) in all {
        if x <= near || x >= 1.0 - near {
            continue;
        }
        match out.last_mut() {
            Some(l) if x - l.0 <= near => {
                if even && !l.1 {
                    *l = (x, even);
                }
            }
            _ => out.push((x, even)),
        }
    }
    out.push((1.0, true));
    Ok(out.into_iter().map(|b| b.0).collect())
}

/// The places of `c` at the family's `breaks`: each of its inner knots at the break nearest it,
/// within `near`.
fn placed(
    c: &NurbsCurve<3>,
    pace: Pace,
    breaks: &[f64],
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Places, PatchError> {
    pay(budget, stop, breaks.len() + c.knots().len())?;
    let mut own = Vec::with_capacity(breaks.len());
    for &x in breaks {
        poll(stop)?;
        own.push(pace.own_of(c, x)?);
    }
    let mut parted = vec![false; breaks.len()];
    let inner = 1..breaks.len().saturating_sub(1);
    for (t, multiplicity) in c.knot_vector().breakpoints() {
        poll(stop)?;
        let s = unit_of(c, t);
        let x = pace.share_of(c, s)?;
        let j = Pace::before(breaks, x);
        let j = match (breaks.get(j), breaks.get(j + 1)) {
            (Some(a), Some(b)) if b - x < x - a => j + 1,
            _ => j,
        };
        let (Some(b), Some(slot), Some(part)) = (breaks.get(j), own.get_mut(j), parted.get_mut(j))
        else {
            return Err(defect("a break beside a knot"));
        };
        if inner.contains(&j) && (b - x).abs() <= 2.0 * near {
            // of two knots at one break, the one the curve is less smooth at
            let rough = multiplicity + 2 > c.degree();
            if rough || !*part {
                *slot = s;
                *part = rough;
            }
        }
    }
    if !own.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
        return Err(defect("a curve's breaks in order"));
    }
    let share = own
        .iter()
        .map(|&s| pace.share_of(c, s))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Places {
        pace,
        breaks: breaks.to_vec(),
        own,
        share,
        parted,
    })
}

/// The point of `c` at the unit parameter `s`.
fn point(c: &NurbsCurve<3>, s: f64) -> Result<Point3, PatchError> {
    let d = c.domain();
    at(
        c,
        if s >= 1.0 {
            d.max()
        } else {
            d.min() + (d.max() - d.min()) * s
        },
    )
}

/// The unit parameters of `c` at the `shares` of its length: the shares themselves where it runs by
/// its length within the `zone` along it.
pub(super) fn own_at(
    c: &NurbsCurve<3>,
    shares: &[f64],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, PatchError> {
    let p = Pace::new(c, &[], budget, stop)?;
    if p.even(zone) {
        return Ok(shares.to_vec());
    }
    shares.iter().map(|&x| p.own_of(c, x)).collect()
}

#[cfg(test)]
mod tests {
    use super::{BREAK_GAP, Pace, is_line, point, told_apart};
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// The cubic along x with these poles and weights, `z` its second pole's height.
    fn along_x(x: [f64; 4], w: [f64; 4], z: f64) -> NurbsCurve<3> {
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points: Vec<[f64; 3]> = x.iter().map(|x| [*x, 0.0, 0.0]).collect();
        points[1][2] = z;
        NurbsCurve::new(kv, points, Some(w.to_vec())).unwrap()
    }

    #[test]
    fn a_line_is_told_however_it_is_written_but_not_one_that_runs_back() {
        let line =
            |c: &NurbsCurve<3>| is_line(c, 1e-5, &mut Budget::unlimited(), &Stop::new()).unwrap();
        for k in [3.0, 1.0, -0.5] {
            let a = -10.0 + 20.0 / (3.0 + k);
            let w = [1.0, 1.0 + k / 3.0, 1.0 + k / 3.0, 1.0];
            assert!(line(&along_x([-10.0, a, -a, 10.0], w, 0.0)), "{k}");
            // a pole a tenth of the zone off is on it, one at half the zone is not
            assert!(line(&along_x([-10.0, a, -a, 10.0], w, 1e-6)), "{k}");
            assert!(!line(&along_x([-10.0, a, -a, 10.0], w, 5e-6)), "{k}");
        }
        assert!(!line(&along_x([-10.0, 8.0, -8.0, 10.0], [1.0; 4], 0.0)));
        assert!(!line(&along_x([-10.0, -30.0, 0.0, 10.0], [1.0; 4], 0.0)));
    }

    /// The arch of radius 12.5 over 20, its parameter `t` taken as `q t / (1 - t + q t)`: its length
    /// is `25 asin(0.8)` at any `q`.
    #[test]
    fn a_curve_that_rushes_is_measured_right() {
        let half = scx_num::fmath::asin(0.8);
        for q in [1.0, 100.0, 500.0, 1e4, 1e6, 1e-6] {
            let points = vec![[-10.0, 0.0, 0.0], [0.0, 0.0, 8.0 / 0.6], [10.0, 0.0, 0.0]];
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(kv, points, Some(vec![1.0, 0.6 * q, q * q])).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let pace = Pace::new(&c, &[], &mut budget, &stop).unwrap();
            assert!(
                (pace.length - 25.0 * half).abs() < 1e-8,
                "{q}: {}",
                pace.length
            );
            assert!(budget.used() < 1000, "{q}: {}", budget.used());
            for x in [0.1, 0.5, 0.9] {
                let p = point(&c, pace.own_of(&c, x).unwrap()).unwrap();
                let want = 12.5 * scx_num::fmath::sin(half * (2.0 * x - 1.0));
                assert!((p.x - want).abs() < 1e-7, "{q}: {p:?}");
            }
        }
    }

    #[test]
    fn two_grids_are_merged_in_one_walk() {
        let keep = [0.0, 0.25, 0.5, 1.0];
        let near = 0.5 * BREAK_GAP;
        let xs = [0.0, 0.1, 0.1 + near, 0.25 - near, 0.3, 0.5 + near, 0.9, 1.0];
        assert_eq!(told_apart(&xs, &keep), [0.0, 0.1, 0.25, 0.3, 0.5, 0.9, 1.0]);
        // entries kept stay, however near each other
        assert_eq!(told_apart(&[], &[0.0, near, 1.0]), [0.0, near, 1.0]);
    }
}
