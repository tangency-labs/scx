// Written for solidcorex. Apache-2.0.
//! The 2D path's candidates (PF2083 slice 3, the pin's `rebuild_smooth_uv_trim`): smooth
//! pcurves for a use whose pcurve fails the trim check's radius test (test 13 of the pin's
//! `AssertValid` on a trim, [`TrimFault::Sharp`](scx_check::TrimFault::Sharp)), handed to the
//! caller in the pin's order; the caller installs each and keeps the first the check
//! certifies.
//!
//! **Traces.** The edge's curve is read at 65 even parameters over its interval; two traces
//! in the surface's parameters follow it:
//!
//! - **Excised** (`trace_orig_uv_excised`): the pcurve's own points, those within two and a
//!   half sample steps of a failing parameter replaced by the line between their neighbours,
//!   each then moved to the surface's foot of the curve's point from there where that foot
//!   is within the edge's tolerance;
//! - **Projected** (`trace_projected_uv`): the foot of each of the curve's points, seeded from
//!   the pcurve's point and from the trace's own continuation, the pin's rule choosing; the
//!   ends the pcurve's own.
//!
//! Both have the pin's outlier pass (`suppress_uv_outliers`): a point farther from its
//! neighbours' midpoint than half their chord is moved to the foot seeded there where that
//! halves the excursion without leaving the surface by more.
//!
//! **Fits.** Each trace is fitted by least squares with cubics on 8, 12, 24 and 48 even spans
//! of the interval, through its end points (`fit_clamped_cubic`); then, where the edge's
//! curve has 2 to 64 inner breaks, the projected trace at four steps a span on cubics with
//! those breaks (the pin's fallback for uneven spans).
//!
//! **The surface's box** (the pin's `UvClamp`, PF2083 slice 4): in each bounded direction of
//! the surface's domain, a fit whose control points leave the box has its inner control
//! points clamped into it, the end points (the pcurve's own) kept; a fit still outside is
//! not offered (`control_points_within`, `clamp_bspline_interior`). The excised trace's
//! stand-in point on the line between its neighbours, taken where no foot is near, is
//! clamped into the box as the pin's projection clamps its start.
//!
//! **Against the pin.** The pin's foot is a damped Gauss-Newton from the seed clamped to the
//! surface's box (`project_near_uv`); here it is the surface's certified nearest point
//! ([`Surface::invert`], the seed its warm start, which stays in the box), each periodic
//! direction turned by whole periods to lie nearest the seed. The pin clamps a direction
//! that is finite, shorter than `1e8` and not closed (read by sampling); here every bounded
//! direction is clamped and a periodic one is not (a pcurve outside a bounded domain is
//! refused by the finish anyway, so the `1e8` cap and the sampled closure choose nothing
//! here). The pin keeps the fit with the least sampled gap within the original's gap
//! (`allowed_gap`, which may exceed the edge's tolerance); here the first fit the check
//! certifies is kept, with no more gap findings than the edge had.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::fit::{End, least_squares};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Aim, GapError, Short, Surface, SurfaceError, pcurve_edge_gap};

use crate::error::RepairError;

/// The traces' sample steps (one more sample than this, the pin's `sample_count`).
pub(super) const TRACE_SAMPLES: usize = 64;

/// The fits' even span counts, in the pin's order.
pub(super) const TRIM_SPANS: [usize; 4] = [8, 12, 24, 48];

/// The excised neighbourhood of a failing parameter, in sample steps (the pin's `2.5 * dt`).
const EXCISE_STEPS: f64 = 2.5;

/// The fallback's samples per span of the edge's curve.
const BREAK_STEPS: usize = 4;

/// The most breaks (ends included) the fallback fits with (the pin's `<= 65`).
const MOST_BREAKS: usize = 65;

type P2 = [f64; 2];

/// How far past the box a control point may stand and count as in it (the pin's `eps`).
const BOX_SLACK: f64 = 1e-12;

/// The surface's box in its bounded directions (the pin's `UvClamp`); a periodic or
/// half-bounded direction is free.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct UvBox {
    u: Option<[f64; 2]>,
    v: Option<[f64; 2]>,
}

impl UvBox {
    /// The box of `surface`'s domain (`UvClamp::from_surface`).
    pub(super) fn of(surface: &Surface) -> Self {
        let side = |d: ParamDomain| match d {
            ParamDomain::Bounded(e) => Some([e.min(), e.max()]),
            _ => None,
        };
        let d = surface.domain();
        Self {
            u: side(d.u),
            v: side(d.v),
        }
    }

    /// `uv` moved into the box (`UvClamp::clamp`).
    pub(super) fn clamp(&self, uv: P2) -> P2 {
        let one = |x: f64, b: Option<[f64; 2]>| b.map_or(x, |[lo, hi]| x.max(lo).min(hi));
        [one(uv[0], self.u), one(uv[1], self.v)]
    }

    /// Whether every control point of `c` is finite and in the box
    /// (`UvClamp::control_points_within`).
    pub(super) fn holds(&self, c: &NurbsCurve<2>) -> bool {
        let one = |x: f64, b: Option<[f64; 2]>| {
            x.is_finite() && b.is_none_or(|[lo, hi]| x >= lo - BOX_SLACK && x <= hi + BOX_SLACK)
        };
        c.points()
            .iter()
            .all(|p| one(p[0], self.u) && one(p[1], self.v))
    }

    /// `c` with its inner control points clamped into the box, its ends kept
    /// (`UvClamp::clamp_bspline_interior`; a rational point clamped as its image, its weight
    /// kept).
    pub(super) fn clamped(&self, c: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
        let n = c.points().len();
        let points: Vec<P2> = c
            .points()
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                if i == 0 || i + 1 == n {
                    p
                } else {
                    self.clamp(p)
                }
            })
            .collect();
        NurbsCurve::new(
            c.knot_vector().clone(),
            points,
            c.weights().map(<[f64]>::to_vec),
        )
        .ok()
    }

    /// `c` where its control points are in the box, else clamped into it where that holds;
    /// `None` where no fit in the box comes of it (`validate_2d_uv_trim_candidate`'s start).
    pub(super) fn boxed(&self, c: NurbsCurve<2>) -> Option<NurbsCurve<2>> {
        if self.holds(&c) {
            return Some(c);
        }
        self.clamped(&c).filter(|k| self.holds(k))
    }
}

fn ended(e: &SurfaceError) -> Option<RepairError> {
    match e {
        SurfaceError::Exhausted(_) => Some(RepairError::Exhausted { item: 0, work: 0 }),
        SurfaceError::Stopped => Some(RepairError::Cancelled),
        _ => None,
    }
}

/// What the candidates read: the surface, the edge's curve over its interval and the edge's
/// tolerance.
pub(super) struct Source<'a> {
    pub surface: &'a Surface,
    pub curve: &'a Curve,
    pub interval: Extent1d,
    pub tol: f64,
}

impl Source<'_> {
    /// The foot of `p` on the surface seeded at `seed`, turned by whole periods to lie
    /// nearest it, and its distance; `None` where the search has no foot.
    fn foot(
        &self,
        p: Point3,
        seed: P2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(P2, f64)>, RepairError> {
        let near = Point2::new(seed[0], seed[1]);
        let foot = match self.surface.invert(p, Some(near), None, budget, stop) {
            Ok(inv) => inv.into_foot(),
            Err(e) => return ended(&e).map_or(Ok(None), Err),
        };
        if !foot.distance.is_finite() {
            return Ok(None);
        }
        let d = self.surface.domain();
        let unwrap = |x: f64, near: f64, period: Option<f64>| match period {
            Some(q) if q > 0.0 => x - ((x - near) / q).round() * q,
            _ => x,
        };
        Ok(Some((
            [
                unwrap(foot.at.x, near.x, d.u.period()),
                unwrap(foot.at.y, near.y, d.v.period()),
            ],
            foot.distance,
        )))
    }

    /// How far the surface's point at `uv` stands from `p`.
    fn residual(&self, uv: P2, p: Point3) -> f64 {
        (self.surface.point(Point2::new(uv[0], uv[1])) - p).length()
    }

    /// The even parameters over the interval and the curve's points there.
    fn samples(&self, n: usize) -> (Vec<f64>, Vec<Point3>) {
        let (t0, t1) = (self.interval.min(), self.interval.max());
        let ts: Vec<f64> = (0..=n)
            .map(|i| {
                if i == n {
                    t1
                } else {
                    t0 + (t1 - t0) * (i as f64) / (n as f64)
                }
            })
            .collect();
        let ps = ts.iter().map(|&t| self.curve.point(t)).collect();
        (ts, ps)
    }

    /// The pin's `suppress_uv_outliers`: two passes over the inner points.
    fn suppress_outliers(
        &self,
        ps: &[Point3],
        uvs: &mut [P2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), RepairError> {
        let last = uvs.len().saturating_sub(1);
        for _ in 0..2 {
            for i in 1..last {
                let (Some(&prev), Some(&curr), Some(&next), Some(&p)) =
                    (uvs.get(i - 1), uvs.get(i), uvs.get(i + 1), ps.get(i))
                else {
                    continue;
                };
                let mid = [0.5 * (prev[0] + next[0]), 0.5 * (prev[1] + next[1])];
                let chord = hypot(next[0] - prev[0], next[1] - prev[1]);
                let dev = hypot(curr[0] - mid[0], curr[1] - mid[1]);
                if dev <= 0.5 * chord + 1e-6 {
                    continue;
                }
                let Some((cand, d_cand)) = self.foot(p, mid, budget, stop)? else {
                    continue;
                };
                let d_curr = self.residual(curr, p);
                let dev_cand = hypot(cand[0] - mid[0], cand[1] - mid[1]);
                if d_cand <= (0.5 * self.tol).max(d_curr + 1e-9)
                    && dev_cand < 0.5 * dev
                    && let Some(slot) = uvs.get_mut(i)
                {
                    *slot = cand;
                }
            }
        }
        Ok(())
    }

    /// The excised trace (module docs).
    fn excised(
        &self,
        pc: &NurbsCurve<2>,
        ts: &[f64],
        ps: &[Point3],
        at: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<P2>>, RepairError> {
        let n = ts.len().saturating_sub(1);
        let dt = self.interval.length() / (n.max(1) as f64);
        let bx = UvBox::of(self.surface);
        let mut uvs = Vec::with_capacity(ts.len());
        let mut flagged = vec![false; ts.len()];
        for (i, &t) in ts.iter().enumerate() {
            let Ok(uv) = pc.point(t, Approach::Above) else {
                return Ok(None);
            };
            uvs.push(uv);
            if i > 0
                && i < n
                && at.iter().any(|&f| (t - f).abs() <= EXCISE_STEPS * dt)
                && let Some(slot) = flagged.get_mut(i)
            {
                *slot = true;
            }
        }
        let mut i = 1;
        while i < n {
            if !flagged.get(i).copied().unwrap_or(false) {
                i += 1;
                continue;
            }
            let start = i - 1;
            let mut end = i + 1;
            while end < n && flagged.get(end).copied().unwrap_or(false) {
                end += 1;
            }
            if let (Some(&a), Some(&b), Some(&ta), Some(&tb)) =
                (uvs.get(start), uvs.get(end), ts.get(start), ts.get(end))
            {
                let span = (tb - ta).max(scx_num::math::EFF_ZERO_PARAM);
                for j in (start + 1)..end {
                    let (Some(&tj), Some(&pj)) = (ts.get(j), ps.get(j)) else {
                        continue;
                    };
                    let s = ((tj - ta) / span).clamp(0.0, 1.0);
                    let line = [a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])];
                    let chosen = match self.foot(pj, line, budget, stop)? {
                        Some((uv, d)) if d <= self.tol => uv,
                        _ => bx.clamp(line),
                    };
                    if let Some(slot) = uvs.get_mut(j) {
                        *slot = chosen;
                    }
                }
            }
            i = end + 1;
        }
        self.suppress_outliers(ps, &mut uvs, budget, stop)?;
        Ok(Some(uvs))
    }

    /// The projected trace (module docs).
    fn projected(
        &self,
        pc: &NurbsCurve<2>,
        ts: &[f64],
        ps: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<P2>>, RepairError> {
        let last = ts.len().saturating_sub(1);
        let (Some(&t0), Some(&t1)) = (ts.first(), ts.last()) else {
            return Ok(None);
        };
        let (Ok(uv0), Ok(uv1)) = (pc.point(t0, Approach::Above), pc.point(t1, Approach::Below))
        else {
            return Ok(None);
        };
        let mut uvs: Vec<P2> = vec![uv0];
        for i in 1..last {
            let (Some(&t), Some(&p)) = (ts.get(i), ps.get(i)) else {
                return Ok(None);
            };
            let Ok(old) = pc.point(t, Approach::Above) else {
                return Ok(None);
            };
            let cont = match (i.checked_sub(2).and_then(|k| uvs.get(k)), uvs.get(i - 1)) {
                (Some(a), Some(b)) => [2.0 * b[0] - a[0], 2.0 * b[1] - a[1]],
                _ => uv0,
            };
            let first = self.foot(p, old, budget, stop)?;
            let second = self.foot(p, cont, budget, stop)?;
            let chosen = match (first, second) {
                (Some((c1, d1)), Some((c2, d2))) => {
                    if d1 <= 0.5 * self.tol && d1 <= 1.5 * d2 {
                        c1
                    } else if d2 <= d1 + 1e-6 * self.tol.max(1e-6) {
                        c2
                    } else {
                        c1
                    }
                }
                (Some((c, _)), None) | (None, Some((c, _))) => c,
                (None, None) => return Ok(None),
            };
            uvs.push(chosen);
        }
        uvs.push(uv1);
        self.suppress_outliers(ps, &mut uvs, budget, stop)?;
        Ok(Some(uvs))
    }
}

/// Whether the lift of `pc` onto `surface` is certified within `tol` of `curve` at the same
/// parameter over `ivl` ([`pcurve_edge_gap`] decided against `tol`; the pin's
/// `trim_same_parameter_gap_bound_within`). An undecided or failed reading is `false`; the
/// budget's and the stop's ends are errors.
///
/// # Errors
///
/// [`RepairError::Exhausted`], [`RepairError::Cancelled`].
pub(super) fn lift_within(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    ivl: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, RepairError> {
    match pcurve_edge_gap(surface, pc, curve, &ivl, Aim::near(tol), budget, stop) {
        Ok(b) => Ok(b.exceeds(tol) == Some(false)),
        Err(GapError::Undecided {
            why: Short::Exhausted(_),
            ..
        }) => Err(RepairError::Exhausted { item: 0, work: 0 }),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(RepairError::Cancelled),
        Err(_) => Ok(false),
    }
}

/// The cubic on `knots` closest to `trace` at `ts`, through its end points (the pin's
/// `fit_clamped_cubic` / `fit_clamped_cubic_knots`, in two dimensions).
fn fitted(knots: Vec<f64>, trace: &[P2], ts: &[f64]) -> Option<NurbsCurve<2>> {
    let kv = KnotVector::new(3, knots).ok()?;
    least_squares(&kv, trace, ts, &End::Point, &End::Point)
        .ok()?
        .into_curve()
        .ok()
}

/// The clamped cubic knots on `spans` even spans of `[t0, t1]`.
fn even_knots(t0: f64, t1: f64, spans: usize) -> Vec<f64> {
    let mut knots = vec![t0; 4];
    knots.extend((1..spans).map(|j| t0 + (t1 - t0) * (j as f64) / (spans as f64)));
    knots.extend([t1; 4]);
    knots
}

/// The candidates for the use's pcurve `pc` (module docs), each in the surface's box
/// ([`UvBox::boxed`]) handed to `accept` in the pin's order until it takes one: `true` when
/// one was taken.
///
/// # Errors
///
/// The budget's and the stop's ends ([`RepairError::Exhausted`], [`RepairError::Cancelled`]),
/// and whatever `accept` returns.
pub(super) fn candidates(
    src: &Source<'_>,
    pc: &NurbsCurve<2>,
    at: &[f64],
    budget: &mut Budget,
    stop: &Stop,
    accept: &mut dyn FnMut(NurbsCurve<2>) -> Result<bool, RepairError>,
) -> Result<bool, RepairError> {
    let (t0, t1) = (src.interval.min(), src.interval.max());
    let bx = UvBox::of(src.surface);
    let mut offer = |c: NurbsCurve<2>| match bx.boxed(c) {
        Some(c) => accept(c),
        None => Ok(false),
    };
    let (ts, ps) = src.samples(TRACE_SAMPLES);
    let excised = src.excised(pc, &ts, &ps, at, budget, stop)?;
    let projected = src.projected(pc, &ts, &ps, budget, stop)?;
    for trace in [&excised, &projected].into_iter().flatten() {
        for spans in TRIM_SPANS {
            if let Some(c) = fitted(even_knots(t0, t1, spans), trace, &ts)
                && offer(c)?
            {
                return Ok(true);
            }
        }
    }
    // the fallback on the edge's curve's own breaks
    let Curve::Nurbs(edge) = src.curve else {
        return Ok(false);
    };
    let zero = scx_num::math::EFF_ZERO_PARAM * (1.0 + t0.abs().max(t1.abs()));
    let mut breaks = vec![t0];
    for &k in edge.knots() {
        if k > t0 + zero && k < t1 - zero && breaks.last().is_none_or(|&b| k - b > zero) {
            breaks.push(k);
        }
    }
    breaks.push(t1);
    if !(3..=MOST_BREAKS).contains(&breaks.len()) {
        return Ok(false);
    }
    let mut bts = vec![t0];
    for w in breaks.windows(2) {
        let [a, b] = *w else { continue };
        bts.extend((1..=BREAK_STEPS).map(|j| {
            if j == BREAK_STEPS {
                b
            } else {
                a + (b - a) * (j as f64) / (BREAK_STEPS as f64)
            }
        }));
    }
    let bps: Vec<Point3> = bts.iter().map(|&t| src.curve.point(t)).collect();
    let Some(trace) = src.projected(pc, &bts, &bps, budget, stop)? else {
        return Ok(false);
    };
    let mut knots = vec![t0; 4];
    knots.extend(
        breaks
            .get(1..breaks.len() - 1)
            .unwrap_or(&[])
            .iter()
            .copied(),
    );
    knots.extend([t1; 4]);
    match fitted(knots, &trace, &bts) {
        Some(c) => offer(c),
        None => Ok(false),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    /// The pin's `clamp_bspline_interior_keeps_endpoints_and_bounds_non_rational_cpts`: a
    /// trace along `v` with a dip to the box's side `u = 0`, fitted by a cubic on 6 spans,
    /// overshoots past `u = 0`; clamped, every control point is in the unit box and the
    /// ends are where they were.
    #[test]
    fn a_fit_past_the_box_is_clamped_into_it() {
        let ts: Vec<f64> = (0..=20).map(|i| f64::from(i) / 20.0).collect();
        let trace: Vec<P2> = ts
            .iter()
            .map(|&t| {
                let d = t - 0.5;
                [(d * d * 0.4 - 0.01).max(0.0), t]
            })
            .collect();
        let fit = fitted(even_knots(0.0, 1.0, 6), &trace, &ts).unwrap();
        let bx = UvBox {
            u: Some([0.0, 1.0]),
            v: Some([0.0, 1.0]),
        };
        assert!(!bx.holds(&fit), "{:?}", fit.points());
        let c = bx.boxed(fit.clone()).unwrap();
        assert!(bx.holds(&c));
        for t in [0.0, 1.0] {
            let (a, b) = (
                c.point(t, Approach::Above).unwrap(),
                fit.point(t, Approach::Above).unwrap(),
            );
            assert!((a[0] - b[0]).abs() < 1e-12 && (a[1] - b[1]).abs() < 1e-12);
        }
        assert!((c.point(1.0, Approach::Below).unwrap()[1] - 1.0).abs() < 1e-12);
        // a free direction is never clamped
        let free = UvBox { u: None, v: None };
        assert_eq!(free.boxed(fit.clone()), Some(fit));
    }
}
