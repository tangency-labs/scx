// Written for solidcorex. Apache-2.0.
//! The sampled drop of a curve onto a surface with no closed-form foot (row PF4267, Owed
//! `DropTrace`): the pin's march, ported.
//!
//! [`fit_drop`](crate::fit_drop) takes the kinds with a closed foot and certifies the fit
//! against it. A NURBS surface or a procedural one (a revolution, a spindle torus's apple or
//! lemon) has none: [`trace_drop`] marches the drop as the pin's `DropAndTrimCurve` does, and
//! the result is sampled, not proved (its basis [`Basis::Sampled`] owing
//! [`Owed::DropTrace`]). Its one caller, `scx_boolean::trim_by_dropped_curves`, runs it in
//! every mode, as each pending kind's sampled path runs (the certified arm is owed), and
//! marks its result Sampled.
//!
//! | pin (`surface_drop_curve`, `surface_tracer`) | here |
//! |---|---|
//! | `boundary_start_points` / `find_interior_curves_base`: the pieces of the curve whose foot is inside the surface's domain | [`runs`]: the foot read at even samples, each change of side bisected |
//! | `compute_point_values_with_prev`: the foot, the curve tangent projected onto the tangent plane, its uv by `drop_vectors` | [`Tracer::at`]: the foot's own derivative (the distance's Hessian solved against the curve's tangent); the projection is that derivative only for a curve on the surface, and off it the uv span misses the foot by the order of the step, so the march stalled at the tolerance (scx: the exact derivative, a pin-shape fix) |
//! | `next_point` / `drop_local_point_solve`: the next foot by a local solve from the tangent step's guess; no progress, a turn past 20 degrees or a step back is no good point | [`Tracer::next`] |
//! | `span_deviation`: five inner points of the uv Hermite span, each surface point against the foot of its curve point, within the approximation tolerance | [`Tracer::next`], and the same five points of the 3-D span (the pin's `LiftCurve` fits the 3-D curve within the tolerance) |
//! | `trace_curve_base`: halve on a bad point, double while good and well inside, stop under `EFF_ZERO_SQRT` or past 1000 points; steps end at the curve's knots (`step_size`) | [`Tracer::run`] |
//! | `flush_curve` / `LiftCurve`: the uv curve lifted to a 3-D NURBS curve | [`hermite`]: the 3-D Hermite spans as one cubic NURBS curve |
//!
//! Not ported: the pin's seam split (`drop_curve_splitting_seams`, `SeamWrap`): a periodic
//! coordinate is unwrapped along the march, and the 3-D curve does not see the seam; the
//! imprint cuts the face's seam itself.

use std::sync::Arc;

use scx_curve::{Curve, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::FitError;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::drop_fit::DropFitError;
use crate::project::Projected;
use crate::{Surface, SurfaceError};

/// The pin's `NUM_TEST_POINTS`: the inner points a span is read at.
const TEST_POINTS: usize = 5;
/// The pin's `ang_tol_rad`: the most the drop's tangent may turn over one span.
const TURN: f64 = 20.0 * core::f64::consts::PI / 180.0;
/// The pin's cap on a trace's points.
const MOST_POINTS: usize = 1000;
/// The most Newton steps [`Tracer::polish`] takes.
const POLISH: usize = 6;
/// The even samples [`runs`] reads the foot's side at.
const SAMPLES: usize = 64;

/// The drop of `c` over `ce` onto `s`, marched (module docs): one piece per run of the curve
/// whose foot is inside the surface's domain, each a cubic NURBS curve over its run of the
/// curve's parameter, within `res`'s approximation tolerance at the samples the pin reads.
/// The basis is [`Basis::Sampled`] owing [`Owed::DropTrace`].
///
/// # Errors
///
/// [`DropFitError::NotTraced`] where the march finds no next point (a singular foot, the
/// curve leaving the surface along it); [`DropFitError::Fit`] with `Exhausted` or `Stopped`
/// from the feet's searches.
pub fn trace_drop(
    c: &Curve,
    ce: Extent1d,
    s: &Surface,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Projected>, Basis), DropFitError> {
    let domain = s.domain();
    let size = ce.length().max(f64::MIN_POSITIVE);
    let mut pieces = Vec::new();
    for run in runs(c, ce, s, &domain, budget, stop)? {
        let mut tracer = Tracer {
            c,
            s,
            domain: &domain,
            tol: res.approx().mm(),
            least: size * 1e-9,
            budget: &mut *budget,
            stop,
        };
        let stations = tracer.run(run)?;
        let curve = hermite(&stations).ok_or(DropFitError::NotTraced)?;
        pieces.push(Projected {
            curve: Curve::Nurbs(Arc::new(curve)),
            extent: run,
            from: run,
            kept: Some(ParamShift::NONE),
        });
    }
    Ok((
        pieces,
        Basis::Sampled {
            owed: Owed::DropTrace,
        },
    ))
}

/// A search's failure as the drop's.
fn searched(e: SurfaceError) -> DropFitError {
    match e {
        SurfaceError::Exhausted(x) => DropFitError::Fit(FitError::Exhausted(x)),
        SurfaceError::Stopped => DropFitError::Fit(FitError::Stopped(scx_num::budget::Stopped)),
        _ => DropFitError::NotTraced,
    }
}

/// Whether `uv` lies inside the domain's bounded ends, `edge` the margin (a periodic or open
/// direction has no end).
fn inside(domain: &UvDomain, uv: Point2, edge: f64) -> bool {
    let within = |d: &ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => x > e.min() + edge && x < e.max() - edge,
        _ => d.holds(x),
    };
    within(&domain.u, uv.x) && within(&domain.v, uv.y)
}

/// The margin [`inside`] reads a foot against: a millionth of the domain's bounded size.
fn margin(domain: &UvDomain) -> f64 {
    let size = |d: &ParamDomain| match d {
        ParamDomain::Bounded(e) => e.length(),
        _ => 0.0,
    };
    1e-9 * size(&domain.u).max(size(&domain.v)).max(1.0)
}

/// The runs of `ce` whose foot (the nearest point) is inside the domain (the pin's start
/// points on the domain's boundary, `boundary_start_points`, and its interior curves): the
/// side read at [`SAMPLES`] even samples, each change bisected to the curve's parameter
/// rounding.
fn runs(
    c: &Curve,
    ce: Extent1d,
    s: &Surface,
    domain: &UvDomain,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, DropFitError> {
    let edge = margin(domain);
    let side = |t: f64, budget: &mut Budget| -> Result<bool, DropFitError> {
        let uv = s
            .invert(c.point(t), None, None, budget, stop)
            .map_err(searched)?
            .foot()
            .at;
        Ok(inside(domain, uv, edge))
    };
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| ce.min() + ce.length() * (i as f64) / (SAMPLES as f64);
    let mut out = Vec::new();
    let mut prev = side(ce.min(), budget)?;
    let mut from = prev.then_some(ce.min());
    for i in 1..=SAMPLES {
        let t = at(i);
        let here = side(t, budget)?;
        if here != prev {
            let (mut a, mut b) = (at(i - 1), t);
            while b - a > ce.length() * 1e-12 {
                let m = a.midpoint(b);
                // Far along the curve two neighbouring numbers are farther apart than that
                // share of a short range: no number is between them, and they are the ends.
                if !(a < m && m < b) {
                    break;
                }
                if side(m, budget)? == prev {
                    a = m;
                } else {
                    b = m;
                }
            }
            // The run takes the change's inner end.
            if here {
                from = Some(b);
            } else if let Some(f) = from.take()
                && let Some(r) = Extent1d::new(f, a)
                && r.length() > 0.0
            {
                out.push(r);
            }
        }
        prev = here;
    }
    if let Some(f) = from
        && let Some(r) = Extent1d::new(f, ce.max())
        && r.length() > 0.0
    {
        out.push(r);
    }
    Ok(out)
}

/// A point of the march (the pin's `TracePoint`): the curve's parameter, the foot's uv and
/// point, and the drop's tangents by the curve's parameter, in uv (the foot's own
/// derivative) and in 3-D (its image on the surface).
#[derive(Clone, Copy, Debug)]
struct Station {
    t: f64,
    uv: Point2,
    p: Point3,
    d: Vec3,
    duv: Point2,
}

/// The march over one run.
struct Tracer<'a> {
    c: &'a Curve,
    s: &'a Surface,
    domain: &'a UvDomain,
    tol: f64,
    /// The shortest step taken: under it the march gives up (the pin's `EFF_ZERO_SQRT`).
    least: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Tracer<'_> {
    /// The foot of the curve's point at `t` near `uv` (a local solve), each periodic
    /// coordinate moved to the copy nearest `uv`'s.
    fn foot(&mut self, t: f64, uv: Point2) -> Result<Point2, DropFitError> {
        let q = self.c.point(t);
        let f = self
            .s
            .foot_near(q, uv, self.budget, self.stop)
            .map_err(searched)?;
        let f = Point2::new(
            unwrap(&self.domain.u, f.x, uv.x),
            unwrap(&self.domain.v, f.y, uv.y),
        );
        Ok(self.polish(q, f))
    }

    /// `uv` refined by Newton on the distance's gradient from `q` (the pin's local point
    /// solve): the search's own stop leaves its foot up to about the approximation tolerance
    /// off along the surface, which a span's deviation then reads as its own. At most
    /// [`POLISH`] steps, kept in the domain's bounded ends; a step that does not solve keeps
    /// the last point.
    fn polish(&self, q: Point3, mut uv: Point2) -> Point2 {
        for _ in 0..POLISH {
            let j = self.s.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(p), Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
                j.get(0, 0),
                j.get(1, 0),
                j.get(0, 1),
                j.get(2, 0),
                j.get(1, 1),
                j.get(0, 2),
            ) else {
                return uv;
            };
            let r = p - q.to_vec();
            let (fu, fv) = (r.dot(su), r.dot(sv));
            let a = su.dot(su) + r.dot(suu);
            let b = su.dot(sv) + r.dot(suv);
            let e = sv.dot(sv) + r.dot(svv);
            let det = a * e - b * b;
            if !(det.is_finite() && det > 0.0) {
                return uv;
            }
            let du = (e * fu - b * fv) / det;
            let dv = (a * fv - b * fu) / det;
            let next = self.domain.held(Point2::new(uv.x - du, uv.y - dv));
            let moved = (su * (next.x - uv.x) + sv * (next.y - uv.y)).length();
            uv = next;
            if moved.is_nan() || moved <= 1e-15 * (1.0 + p.length()) {
                break;
            }
        }
        uv
    }

    /// The station at `t` with its foot at `uv` (the pin's `compute_point_values_with_prev`),
    /// the curve's tangent read on `side` (a station a step reaches ends a span, read below):
    /// a zero projected tangent takes `prev`'s.
    fn at(&self, t: f64, uv: Point2, side: Approach, prev: Option<&Station>) -> Option<Station> {
        let cj = self.c.jet::<1>(t, side);
        let sj = self.s.jet::<2>(uv, [Approach::Above; 2]);
        let p = sj.get(0, 0)?;
        let (su, sv) = (sj.get(1, 0)?, sj.get(0, 1)?);
        let (suu, suv, svv) = (sj.get(2, 0)?, sj.get(1, 1)?, sj.get(0, 2)?);
        let ct = cj.d[0];
        // The foot's own derivative: the gradient `(S - q) . [Su, Sv] = 0` held as `q`
        // moves, `A duv = [Su . q', Sv . q']` with `A` the distance's Hessian (the pin
        // projects `q'` onto the tangent plane, the derivative of a foot on the surface's
        // own point only: off the surface its uv span then misses the foot by the step).
        let r = p - cj.point.to_vec();
        let a = su.dot(su) + r.dot(suu);
        let b = su.dot(sv) + r.dot(suv);
        let e = sv.dot(sv) + r.dot(svv);
        let det = a * e - b * b;
        if !(det.is_finite() && det > 0.0) {
            return None;
        }
        let (fu, fv) = (su.dot(ct), sv.dot(ct));
        let mut duv = Point2::new((e * fu - b * fv) / det, (a * fv - b * fu) / det);
        let mut d = su * duv.x + sv * duv.y;
        if d.length().is_nan() || d.length() <= f64::EPSILON * ct.length() {
            let prev = prev?;
            (d, duv) = (prev.d, prev.duv);
        }
        Some(Station {
            t,
            uv,
            p: p.to_point(),
            d,
            duv,
        })
    }

    /// The next station from `cur` by `h`, or `None` where it is no good point (the pin's
    /// `next_point` and `span_deviation`), with the span's deviation and the tangent's turn.
    fn next(&mut self, cur: &Station, h: f64) -> Result<Option<(Station, f64, f64)>, DropFitError> {
        let t = cur.t + h;
        let guess = Point2::new(cur.uv.x + h * cur.duv.x, cur.uv.y + h * cur.duv.y);
        let uv = self.foot(t, guess)?;
        let Some(next) = self.at(t, uv, Approach::Below, Some(cur)) else {
            return Ok(None);
        };
        // No progress in uv, or a step back along the tangent.
        let step = Point2::new(next.uv.x - cur.uv.x, next.uv.y - cur.uv.y);
        let moved = scx_num::fmath::hypot(step.x, step.y);
        if (moved.is_nan() || moved <= 0.0) && next.p.distance(cur.p) <= 0.0 {
            return Ok(None);
        }
        if step.x * cur.duv.x + step.y * cur.duv.y < 0.0 {
            return Ok(None);
        }
        let turn = cur.d.angle_between(next.d).unwrap_or(core::f64::consts::PI);
        if turn > TURN && h > self.least * 100.0 {
            return Ok(None);
        }
        let mut worst: f64 = 0.0;
        for i in 1..=TEST_POINTS {
            #[allow(clippy::cast_precision_loss)]
            let w = i as f64 / (TEST_POINTS + 1) as f64;
            let (h0, h1, h2, h3) = basis(w);
            let uv_w = Point2::new(
                h0 * cur.uv.x + h1 * h * cur.duv.x + h2 * next.uv.x + h3 * h * next.duv.x,
                h0 * cur.uv.y + h1 * h * cur.duv.y + h2 * next.uv.y + h3 * h * next.duv.y,
            );
            let on = self.s.point(uv_w);
            let foot = self.foot(cur.t + w * h, uv_w)?;
            let truth = self.s.point(foot);
            let lifted =
                (cur.p.to_vec() * h0 + cur.d * (h1 * h) + next.p.to_vec() * h2 + next.d * (h3 * h))
                    .to_point();
            let dev = truth.distance(on).max(truth.distance(lifted));
            if dev.is_nan() || dev > self.tol {
                return Ok(None);
            }
            worst = worst.max(dev);
        }
        Ok(Some((next, worst, turn)))
    }

    /// The stations over `run` (the pin's `trace_curve_base`): from the nearest foot at its
    /// start, each step ending on the curve's knots and the run's end, halved on a bad point
    /// and doubled while the span is well within the tolerance and the turn small.
    fn run(&mut self, run: Extent1d) -> Result<Vec<Station>, DropFitError> {
        let t0 = run.min();
        let uv0 = self
            .s
            .invert(self.c.point(t0), None, None, self.budget, self.stop)
            .map_err(searched)?
            .foot()
            .at;
        let first = self
            .at(t0, uv0, Approach::Above, None)
            .ok_or(DropFitError::NotTraced)?;
        let mut stations = vec![first];
        let breaks = self.breaks(run);
        let mut h = run.length();
        while let Some(cur) = stations.last().copied() {
            if cur.t >= run.max() {
                break;
            }
            if stations.len() > MOST_POINTS {
                return Err(DropFitError::NotTraced);
            }
            self.stop
                .check()
                .map_err(|s| DropFitError::Fit(FitError::Stopped(s)))?;
            let end = breaks
                .iter()
                .copied()
                .find(|&b| b > cur.t + self.least)
                .unwrap_or_else(|| run.max());
            let mut step = h.min(end - cur.t);
            let mut halved = false;
            let found = loop {
                if let Some(f) = self.next(&cur, step)? {
                    break f;
                }
                step *= 0.5;
                halved = true;
                if step < self.least {
                    return Err(DropFitError::NotTraced);
                }
            };
            let (mut next, dev, turn) = found;
            let mut used = step;
            // Well within: try the double, keeping the last good one.
            if !halved && dev < self.tol / 8.0 && turn < TURN / 2.0 {
                while cur.t + 2.0 * used <= end + self.least {
                    let longer = (2.0 * used).min(end - cur.t);
                    match self.next(&cur, longer)? {
                        Some((n, _, _)) if n.t > next.t => {
                            next = n;
                            used = longer;
                        }
                        _ => break,
                    }
                }
            }
            h = used;
            stations.push(next);
        }
        Ok(stations)
    }

    /// The curve's knots inside `run`, where the pin's steps end.
    fn breaks(&self, run: Extent1d) -> Vec<f64> {
        match self.c {
            Curve::Nurbs(n) => n
                .knots()
                .iter()
                .copied()
                .filter(|&k| run.min() < k && k < run.max())
                .collect(),
            _ => Vec::new(),
        }
    }
}

/// `x` moved by whole periods of `d` to the copy nearest `near` (as is, where `d` has no
/// period).
fn unwrap(d: &ParamDomain, x: f64, near: f64) -> f64 {
    match d.period() {
        Some(p) => x - ((x - near) / p).round() * p,
        None => x,
    }
}

/// The cubic Hermite basis at `w`: the weights of the start point, start tangent, end point
/// and end tangent.
fn basis(w: f64) -> (f64, f64, f64, f64) {
    let (w2, w3) = (w * w, w * w * w);
    (
        2.0 * w3 - 3.0 * w2 + 1.0,
        w3 - 2.0 * w2 + w,
        -2.0 * w3 + 3.0 * w2,
        w3 - w2,
    )
}

/// The stations' 3-D Hermite spans as one cubic NURBS curve over their parameters: each
/// span's Bezier points `p0, p0 + d0 h / 3, p1 - d1 h / 3, p1`, interior knots triple (the
/// spans meet with one tangent direction; their lengths differ by the steps).
fn hermite(stations: &[Station]) -> Option<NurbsCurve<3>> {
    let first = stations.first()?;
    let last = stations.last()?;
    if stations.len() < 2 {
        return None;
    }
    let mut knots = vec![first.t; 4];
    let mut points = vec![first.p.to_array()];
    for pair in stations.windows(2) {
        let [a, b] = pair else { return None };
        let h = b.t - a.t;
        points.push((a.p + a.d * (h / 3.0)).to_array());
        points.push((b.p - b.d * (h / 3.0)).to_array());
        points.push(b.p.to_array());
        if b.t < last.t {
            knots.extend([b.t; 3]);
        }
    }
    knots.extend([last.t; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()
}
