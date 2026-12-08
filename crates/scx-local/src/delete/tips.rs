// Written for solidcorex. Apache-2.0.
//! A round that narrows to nothing at both ends (the pin's `fillet_removal::chain::lens_plan`,
//! pin #27115): the one along half a mitre's ellipse between two tubes, which ends where the
//! tubes are tangent. Its gap is one cycle over two neighbours, `N1` and `N2`, whose two runs
//! meet at the round's two tips; the deleted faces are one face or a strip of faces joined by
//! cross edges (a tube's seam once split the round there).
//!
//! **The closure.** The neighbours, two quadrics of which one is a cylinder, meet from tip to
//! tip along a plane section of the cylinder: the sharp edge. It is the ellipse through both
//! tips and the point where the neighbours meet between the first face's rails (found from
//! halfway between the rails' middles, moved onto each neighbour in turn until it stays put:
//! the pin's alternating projection, at most [`MEET_STEPS`] steps). Both runs are taken out of
//! their neighbours' loops and the one new edge put in their place; the tips stay where they
//! are, and nothing grows: analytic neighbours carry no domain.
//!
//! **Proved on both.** The ellipse is the cylinder's section by construction; the other
//! neighbour must hold it exactly: a cylinder whose own section by the same plane through the
//! tips is the same ellipse (centre, axes and semi-axes within the resolution), or a plane
//! that is the ellipse's own. Where the neighbours lie on each other at the meeting point
//! (their normals within the pin's [`CROSSING_SINE`]), it is not a lens.
//!
//! **Not a lens** (`None`, for the other closures): neighbours that cross at a tip rather
//! than touch, other neighbour kinds (a sphere, which the
//! pin takes too, is owed to its first case), a deleted face with an edge that is neither on
//! the cycle nor shared with another deleted face, no meeting point on both, or a sharp edge
//! that is not the other neighbour's.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::FaceId;
use scx_curve::Curve;
use scx_curve::Ellipse;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Ins, Plan, Run, bound_use, gap_face};
use crate::error::LocalError;
use crate::replace::{Work, absent};

/// Most steps of the alternating projection that finds a point where the neighbours meet
/// (the pin's `MEET_STEPS`).
const MEET_STEPS: usize = 200;

/// The least sine of the angle between the neighbours' normals where they meet between the
/// rails (2 degrees, the removal's tangency; the pin's `CROSSING_SINE`): below it they lie on
/// each other.
const CROSSING_SINE: f64 = 0.034_899_496_702_500_97;

/// A neighbour the closure takes: a plane (a point on it, its normal) or a cylinder (a point
/// on its axis, the axis, the radius).
#[derive(Clone, Copy)]
enum Quadric {
    Plane(Point3, Vec3),
    Cylinder(Point3, Vec3, f64),
}

impl Quadric {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Plane(p) => Some(Self::Plane(p.frame().origin(), p.frame().z().as_vec())),
            Surface::Cylinder(c) => Some(Self::Cylinder(
                c.frame().origin(),
                c.frame().z().as_vec(),
                c.radius().mm(),
            )),
            _ => None,
        }
    }

    /// `x` moved onto the quadric along its normal (the pin's `onto`); `None` on a
    /// cylinder's axis.
    fn onto(self, x: Point3) -> Option<Point3> {
        match self {
            Self::Plane(o, n) => Some(x - n * (x - o).dot(n)),
            Self::Cylinder(o, d, r) => {
                let w = x - o;
                let foot = o + d * w.dot(d);
                let radial = unit(x - foot)?;
                Some(foot + radial * r)
            }
        }
    }

    /// The unit normal at `x` (on the quadric).
    fn normal(self, x: Point3) -> Option<Vec3> {
        match self {
            Self::Plane(_, n) => Some(n),
            Self::Cylinder(o, d, _) => {
                let w = x - o;
                unit(w - d * w.dot(d))
            }
        }
    }
}

/// `v`'s direction; `None` for a vector too short to have one.
fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(scx_num::math::UnitVec3::as_vec)
}

/// The plane section of a cylinder through three of its points (the pin's `Conic::through`):
/// its centre, minor axis `x` (the radius long), `y` in the plane (`ry` long) and the plane's
/// normal. `None` where the plane runs along the axis or the points do not span it.
fn section(
    cyl: (Point3, Vec3, f64),
    pa: Point3,
    q: Point3,
    pz: Point3,
) -> Option<(Frame, f64, f64)> {
    let (o, d, r) = cyl;
    let n = unit((pz - pa).cross(q - pa))?;
    let tilt = d.dot(n);
    if tilt.abs() <= scx_num::math::EFF_ZERO {
        return None;
    }
    let centre = o + d * ((pa - o).dot(n) / tilt);
    let (x, ry) = match unit(d.cross(n)) {
        Some(minor) => (minor, r / tilt.abs()),
        // the plane square to the axis: a circle
        None => (unit(pa - centre)?, r),
    };
    Some((Frame::new(centre, n, x)?, r, ry))
}

/// Plans the closure of a two-run cycle whose runs meet at a round's two tips (module docs);
/// `None` where it is not such a lens.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let [r0, r1] = runs else { return Ok(None) };
    if r0.face == r1.face {
        return Ok(None);
    }
    // The deleted faces hold only the cycle's edges and the cross edges between them.
    let mut cycle = BTreeSet::new();
    for r in runs {
        for b in &r.bounds {
            cycle.insert(bound_use(body, b)?.edge);
        }
    }
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        for u in face.uses() {
            let e = u.edge();
            if !cycle.contains(&e.id()) && !e.fins().all(|x| gone.contains(&x.face)) {
                return Ok(None);
            }
        }
    }
    let surface = |f: FaceId| -> Result<Option<Quadric>, LocalError> {
        Ok(Quadric::of(
            body.face(f).ok_or_else(|| absent(f.into()))?.surface(),
        ))
    };
    let (Some(q0), Some(q1)) = (surface(r0.face)?, surface(r1.face)?) else {
        return Ok(None);
    };
    let (cyl, other) = match (q0, q1) {
        (Quadric::Cylinder(o, d, r), x) | (x, Quadric::Cylinder(o, d, r)) => ((o, d, r), x),
        _ => return Ok(None),
    };
    // The first rail of each run on the first deleted face: the meeting point between them.
    let b0 = *r0.bounds.first().ok_or(super::LocalDefect::Boundary)?;
    let g = gap_face(body, &gone, b0)?;
    let mut b1 = None;
    for b in &r1.bounds {
        if gap_face(body, &gone, *b)? == g {
            b1 = Some(*b);
            break;
        }
    }
    let Some(b1) = b1 else { return Ok(None) };
    let middle = |b: super::Bound| -> Result<Option<Point3>, LocalError> {
        let e = bound_use(body, &b)?.edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        Ok(match &edge.geometry().shape {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                Some(curve.point(interval.evaluate(0.5)))
            }
            scx_brep::EdgeShape::Collapsed => None,
        })
    };
    let (Some(m0), Some(m1)) = (middle(b0)?, middle(b1)?) else {
        return Ok(None);
    };
    let mut q = m0 + (m1 - m0) * 0.5;
    for _ in 0..MEET_STEPS {
        let Some(next) = q0.onto(q).and_then(|on0| q1.onto(on0)) else {
            return Ok(None);
        };
        let moved = (next - q).length();
        q = next;
        if moved <= tol * 1e-3 {
            break;
        }
    }
    let on_both = |p: Point3| {
        [q0, q1]
            .iter()
            .all(|s| s.onto(p).is_some_and(|f| (f - p).length() <= tol))
    };
    let point = |v| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The run on N1 goes from the tip `ja` to the tip `jz`.
    let (ja, jz) = (r1.junction, r0.junction);
    let (pa, pz) = (point(ja)?, point(jz)?);
    if !(on_both(q) && on_both(pa) && on_both(pz)) {
        return Ok(None);
    }
    let (Some(n0), Some(n1)) = (q0.normal(q), q1.normal(q)) else {
        return Ok(None);
    };
    if n0.cross(n1).length() <= CROSSING_SINE {
        return Ok(None);
    }
    // The round narrows to nothing at both tips: the neighbours touch there. Where they cross
    // at a tip (a keyway or a rim cut), the gap is the other closures'.
    for p in [pa, pz] {
        let (Some(t0), Some(t1)) = (q0.normal(p), q1.normal(p)) else {
            return Ok(None);
        };
        if t0.cross(t1).length() > CROSSING_SINE {
            return Ok(None);
        }
    }
    let Some((frame, rx, ry)) = section(cyl, pa, q, pz) else {
        return Ok(None);
    };
    // The other neighbour holds the same ellipse.
    let holds = match other {
        Quadric::Plane(o, n) => {
            n.cross(frame.z().as_vec()).length() <= tol / rx.max(ry)
                && (frame.origin() - o).dot(n).abs() <= tol
        }
        Quadric::Cylinder(o, d, r) => section((o, d, r), pa, q, pz).is_some_and(|(f, sx, sy)| {
            (f.origin() - frame.origin()).length() <= tol
                && (sx - rx).abs() <= tol
                && (sy - ry).abs() <= tol
                && f.x().as_vec().cross(frame.x().as_vec()).length() * rx.max(ry) <= tol
        }),
    };
    if !holds {
        return Ok(None);
    }
    let curve = Curve::Ellipse(
        Ellipse::new(
            frame,
            Length::from_mm(rx),
            Length::from_mm(ry),
            Sense::Forward,
        )
        .map_err(|_| super::LocalDefect::Boundary)?,
    );
    // From `pa` through `q` to `pz`, or back the other way round where the ellipse runs so.
    let angle = |p: Point3| {
        let w = p - frame.origin();
        fmath::atan2(
            w.dot(frame.y().as_vec()) / ry,
            w.dot(frame.x().as_vec()) / rx,
        )
    };
    let (a, tq, tz) = (angle(pa), angle(q), angle(pz));
    let past = |t: f64, from: f64| from + (t - from).rem_euclid(TAU);
    let (lo, hi, ends, sense) = if past(tq, a) < past(tz, a) {
        (a, past(tz, a), [ja, jz], Sense::Forward)
    } else {
        (tz, past(a, tz), [jz, ja], Sense::Reversed)
    };
    if (curve.point(lo) - point(ends[0])?).length() > tol
        || (curve.point(hi) - point(ends[1])?).length() > tol
        || hi - lo <= scx_num::math::EFF_ZERO
    {
        return Ok(None);
    }
    let ivl = scx_num::extent1d::Extent1d::new(lo, hi).ok_or(super::LocalDefect::Boundary)?;
    let patch = work.held.curve(&curve, lo, hi)?;
    let idx = plan.edges.len();
    plan.edges.push((curve, ivl, ends));
    // each run on one loop of its neighbour
    if runs.iter().any(|r| {
        r.bounds
            .iter()
            .any(|b| Some(b.lp) != r.bounds.first().map(|x| x.lp))
    }) {
        return Ok(None);
    }
    for (r, s) in [(r0, sense), (r1, sense.reversed())] {
        plan.touched.insert(r.face);
        let first = *r.bounds.first().ok_or(super::LocalDefect::Boundary)?;
        let ed = plan.edits.entry((r.face, first.lp)).or_default();
        ed.out.extend(r.bounds.iter().map(|x| x.pos));
        ed.new
            .entry(first.pos)
            .or_default()
            .push((Ins::New(idx), s));
    }
    Ok(Some(patch))
}
