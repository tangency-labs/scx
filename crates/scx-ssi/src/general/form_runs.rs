// Written for solidcorex. Apache-2.0.
//! Row PF7015: whether another reading of a pair holds every run a fitted form's trace found
//! there, one or more of which the form's own patch refuted ([`SsiError::Refuted`]).
//!
//! A refuted run's vertices lie on the other surface, each its gap off the patch. Where the two
//! cross at an angle, the crossing is to first order the gap over the angle's sine from the
//! vertex: a run is placed by a returned crossing that passes every vertex no farther off than
//! that, in the run's order. The curve may go on past the run's ends, where the form's zero set
//! left the patch and the crossing did not; it may not stop short of them. No two runs are
//! placed by one stretch of a curve: two may share the joint where one ends and the next starts,
//! a stretch that stays within the zone all along, not one whose ends alone are that near (a
//! curve that comes back beside its own start). The form's other curves and its touches are read the same
//! way, by what they claim.
//!
//! Where the surfaces cross at a small angle a vertex off the patch does not say where the
//! crossing is, and a refuted run with such a vertex is not placed. A chain the trace could not
//! cut into runs is no refuted one, and is left to the next reading as every trace that ends
//! unresolved is; what it does say is held to all the same: its other vertices are placed as a
//! run's, and a point of the intersection solved for from one at a small angle is to be on the
//! other answer. (A screwed disc's form runs off the patch beside the ridge where the disc
//! leaves the groove's wall, 1.3e-3 off at the end, its vertices known no nearer than that.)
//! Anything not so matched is not known to be in the other answer,
//! and the refusal stands: one curve near one point is no answer for a run that leaves it
//! there, nor for a second run elsewhere.

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::march::solve4;
use super::traced::{Branch, Ends, Traced};
use crate::analytic::Contact;
use crate::error::SsiError;

/// A run of a form's trace that gave no curve, refuted by the form's patch or found after one
/// that was: its vertices in order, each with its uv on both surfaces, and whether it closes on
/// itself.
pub(super) struct FormRun {
    pub(super) points: Vec<([Point2; 2], Point3)>,
    pub(super) closed: bool,
    /// Whether it is a run its chain was cut into, refuted, or the inside of a chain not cut.
    pub(super) cut: bool,
}

/// What a form's trace found where its patch refuted part of it.
pub(super) struct Refuted {
    /// The vertex farthest off, and how far.
    pub(super) at: Point3,
    pub(super) gap: Length,
    /// The runs with no curve.
    pub(super) runs: Vec<FormRun>,
    /// The rest of the trace.
    pub(super) rest: Traced,
}

impl Refuted {
    /// The refusal that stands where no other answer holds the runs.
    pub(super) const fn error(&self) -> SsiError {
        SsiError::Refuted {
            at: self.at,
            gap: self.gap,
        }
    }
}

/// The least sine of the angle the surfaces cross at (30 degrees) for a vertex off the patch to
/// say where the crossing is: from there on, within twice its gap.
const STEEP: f64 = 0.5;

/// The most steps [`solved`] takes.
const STEPS: usize = 20;

/// A point of a run as an answer must hold it: the point, and how far from an answer's curve
/// it may stand besides that curve's own bound.
type Held = (Point3, f64);

/// A stretch of an answer's branch, by its index, that a run is placed on.
type Stretch = (usize, f64, f64);

/// Whether `answer` holds every run of `form` (module docs), at the coincidence `within`.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(super) fn held_by(
    form: &Refuted,
    answer: &Traced,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let (zone, tol) = (res.zone().mm(), within.mm());
    if !form.rest.coincident.is_empty() && answer.coincident.is_empty() {
        return Ok(false);
    }
    let mut taken: Vec<Stretch> = Vec::new();
    for run in &form.runs {
        budget.charge(run.points.len() as u64)?;
        stop.check()?;
        let Some(stretches) = stretches(run, answer, surfaces, extents, (tol, zone), budget, stop)?
        else {
            return Ok(false);
        };
        for held in &stretches {
            if !placed(
                held, run.closed, true, answer, zone, &mut taken, budget, stop,
            )? {
                return Ok(false);
            }
        }
    }
    for b in &form.rest.branches {
        let claim = tol + b.certificate.curve.to_surfaces().mm();
        let curve = Curve::Nurbs(b.curve.clone());
        let mut ts = b.curve.knot_vector().knots().to_vec();
        ts.dedup();
        let held: Vec<Held> = ts.iter().map(|&t| (curve.point(t), claim)).collect();
        let crosses = b.contact() == Contact::Transversal;
        let closed = matches!(b.ends, Ends::Closed);
        if !placed(
            &held, closed, crosses, answer, zone, &mut taken, budget, stop,
        )? {
            return Ok(false);
        }
    }
    for t in &form.rest.touches {
        if answer
            .touches
            .iter()
            .any(|x| (x.point - t.point).length() <= zone)
        {
            continue;
        }
        let mut on = false;
        for b in &answer.branches {
            on = on || place(b, (t.point, zone), budget, stop)?.is_some();
        }
        if !on {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The run's stretches that an answer must hold, in order: its vertices, each allowed the
/// first-order distance to the crossing and `tol` besides. `None` where the surfaces cross at
/// less than [`STEEP`] at a vertex of a refuted run, or where a chain not cut has a point of the
/// intersection by such a vertex ([`solved`]) that `answer` has not.
fn stretches(
    run: &FormRun,
    answer: &Traced,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    (tol, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<Held>>>, SsiError> {
    let [a, b] = surfaces;
    let normal = |s: &Surface, q: Point2| s.normal(q, [Approach::Above; 2]).map(Vec3::from);
    let mut stretches = vec![Vec::new()];
    for (i, &(uv, p)) in run.points.iter().enumerate() {
        let [qa, qb] = uv;
        let (Some(na), Some(nb)) = (normal(a, qa), normal(b, qb)) else {
            return Ok(None);
        };
        let sin = na.cross(nb).length();
        if sin >= STEEP {
            let gap = (a.point(qa) - b.point(qb)).length();
            if let Some(s) = stretches.last_mut() {
                s.push((p, gap / sin + tol));
            }
            continue;
        }
        if run.cut {
            return Ok(None);
        }
        stretches.push(Vec::new());
        let beside = |k: Option<usize>| k.and_then(|k| run.points.get(k)).map_or(p, |v| v.1);
        let chord = beside(Some(i + 1)) - beside(i.checked_sub(1));
        budget.charge(1)?;
        stop.check()?;
        let Some(x) = chord
            .normalized()
            .and_then(|d| solved(surfaces, extents, uv, (p, Vec3::from(d)), tol, zone))
        else {
            continue;
        };
        let mut on = answer
            .touches
            .iter()
            .any(|t| (t.point - x).length() <= zone);
        for b in &answer.branches {
            on = on || place(b, (x, zone), budget, stop)?.is_some();
        }
        if !on {
            return Ok(None);
        }
    }
    stretches.retain(|s| !s.is_empty());
    Ok(Some(stretches))
}

/// A point of the intersection of `surfaces` within `extents` in the plane at `at.0` square to
/// `at.1` (within `zone`), by Newton from `uv`; `None` where it does not settle within `tol`.
fn solved(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    mut uv: [Point2; 2],
    at: (Point3, Vec3),
    tol: f64,
    zone: f64,
) -> Option<Point3> {
    let side = |x: f64, hi: f64| {
        if x >= hi {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let jet = |s: &Surface, e: &Extent2d, q: Point2| {
        let j = s.jet::<1>(q, [side(q.x, e.x_max()), side(q.y, e.y_max())]);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        Some((s.point(q), su, sv, Vec3::from(su.cross(sv).normalized()?)))
    };
    let ([sa, sb], [ea, eb]) = (surfaces, extents);
    for _ in 0..STEPS {
        let [qa, qb] = uv;
        let ((pa, au, av, na), (pb, bu, bv, nb)) = (jet(sa, ea, qa)?, jet(sb, eb, qb)?);
        let d = pa - pb;
        let p = pb + d * 0.5;
        let across = (p - at.0).dot(at.1);
        if d.length() <= 0.25 * tol * na.cross(nb).length() && across.abs() <= zone {
            return Some(p);
        }
        let row = |f: fn(Vec3) -> f64| [f(au), f(av), -f(bu), -f(bv), -f(d)];
        let n = at.1;
        let step = solve4([
            row(|v| v.x),
            row(|v| v.y),
            row(|v| v.z),
            [
                0.5 * au.dot(n),
                0.5 * av.dot(n),
                0.5 * bu.dot(n),
                0.5 * bv.dot(n),
                -across,
            ],
        ])?;
        if !step.iter().all(|x| x.is_finite()) {
            return None;
        }
        let [u, v, w, x] = step;
        uv = [
            ea.clamp_point(Point2::new(qa.x + u, qa.y + v)),
            eb.clamp_point(Point2::new(qb.x + w, qb.y + x)),
        ];
    }
    None
}

/// Where on `b` the point `held` lies, within its allowance and the branch's own bound
/// together; `None` where it is farther.
fn place(
    b: &Branch,
    (p, allowance): Held,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SsiError> {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi);
    let curve = Curve::Nurbs(b.curve.clone());
    let inv = match curve.invert_within(p, over.as_ref(), budget, stop) {
        Ok(inv) => inv,
        Err(CurveError::Exhausted(e)) => return Err(SsiError::Budget(e)),
        Err(CurveError::Stopped) => return Err(SsiError::Stopped),
        Err(_) => return Ok(None),
    };
    let foot = inv.into_foot();
    let near = foot.distance <= allowance + b.certificate.curve.to_surfaces().mm();
    Ok(near.then(|| foot.at.clamp(lo, hi)))
}

/// Whether the points `held`, at `ts` on an open `curve`, are in order along it, toward the last
/// one's side of the first: each stands behind any one before it by no more than the two places
/// are off the two points, each its allowance and the curve's `bound`, over all of the curve
/// between and not in its chord alone (a curve that comes back beside itself). Every such pair is
/// asked: a point known loosely ahead of another says nothing of the tighter ones before it.
///
/// perf: one hull proof ([`Curve::stays_within`]), one budget unit, for each pair out of order;
/// the others are told by their parameters.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`].
fn in_order(
    curve: &Curve,
    ts: &[f64],
    held: &[Held],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let up = ts.last() >= ts.first();
    for (i, (&t, h)) in ts.iter().zip(held).enumerate() {
        stop.check()?;
        for (&s, g) in ts.iter().zip(held).take(i) {
            let behind = if up { t < s } else { t > s };
            if !behind {
                continue;
            }
            budget.charge(1)?;
            if !curve.stays_within(t, s, curve.point(t), g.1 + h.1 + 2.0 * bound) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Places a run on one branch of `answer`, a crossing where the run `crosses`: every point
/// `held` of it on the branch, in order along it (a loop on a loop), and sharing no more with a
/// stretch that is `taken` than a joint: what they have in common is proved within `zone` of one
/// point, all of it. All of the branch from the first to the last place of any of its points is
/// then taken.
#[allow(clippy::too_many_arguments)]
fn placed(
    held: &[Held],
    closed: bool,
    crosses: bool,
    answer: &Traced,
    zone: f64,
    taken: &mut Vec<Stretch>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    'branches: for (k, b) in answer.branches.iter().enumerate() {
        if (crosses && b.contact() != Contact::Transversal)
            || closed != matches!(b.ends, Ends::Closed)
        {
            continue;
        }
        let mut ts = Vec::with_capacity(held.len());
        for &h in held {
            let Some(t) = place(b, h, budget, stop)? else {
                continue 'branches;
            };
            ts.push(t);
        }
        let curve = Curve::Nurbs(b.curve.clone());
        let (lo, hi) = b.curve.knot_vector().ends();
        let apart = |s: f64, t: f64| (curve.point(s) - curve.point(t)).length();
        let bound = b.certificate.curve.to_surfaces().mm();
        let Some(&start) = ts.first() else {
            continue;
        };
        if closed {
            let slack = |h: &Held| 2.0 * (h.1 + bound);
            // Once round: one step alone passes the curve's own join.
            let steps: Vec<f64> = ts
                .windows(2)
                .zip(held.windows(2))
                .filter_map(|(t, h)| match (t, h) {
                    ([s, t], [_, h]) if apart(*s, *t) > slack(h) => Some(t - s),
                    _ => None,
                })
                .collect();
            let ups = steps.iter().filter(|s| **s > 0.0).count();
            if ups.min(steps.len() - ups) > 1 {
                continue;
            }
            if taken.iter().any(|&(j, ..)| j == k) {
                continue;
            }
            taken.push((k, lo, hi));
            return Ok(true);
        }
        let ordered = in_order(&curve, &ts, held, bound, budget, stop)?;
        let (from, to) = ts
            .iter()
            .fold((start, start), |(l, h), &t| (l.min(t), h.max(t)));
        let free = taken.iter().all(|&(j, s, t)| {
            j != k || {
                let (l, h) = (s.max(from), t.min(to));
                h <= l || curve.stays_within(l, h, curve.point(l), zone)
            }
        });
        if ordered && free {
            taken.push((k, from, to));
            return Ok(true);
        }
    }
    Ok(false)
}
