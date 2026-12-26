// Written for solidcorex. Apache-2.0.
//! A round that narrows to nothing at both ends (the pin's `fillet_removal::chain::lens_plan`,
//! pin #27115): the one along half a mitre's ellipse between two tubes, which ends where the
//! tubes are tangent. Its gap is one cycle over two neighbours, `N1` and `N2`, whose two runs
//! meet at the round's two tips; the deleted faces are one face or a strip of faces joined by
//! cross edges (a tube's seam once split the round there, or a held chamfer starts to narrow there).
//!
//! **The closure.** The neighbours, two quadrics of which one is a cylinder, meet from tip to
//! tip along a plane section of the cylinder: the sharp edge. It is the ellipse through both
//! tips and the point where the neighbours meet between the rails of the deleted face farthest from the tips (found
//! from halfway between the rails' middles, moved onto each neighbour in turn until it stays put:
//! the pin's alternating projection, at most [`MEET_STEPS`] steps). Both runs are taken out of
//! their neighbours' loops and the one new edge put in their place; the tips stay where they
//! are, and no face grows: analytic neighbours carry no domain. A neighbour's own seam cut short of a
//! tip by the run runs on to it ([`seams_ending`]).
//!
//! **Proved on both.** The ellipse is the cylinder's section by construction; the other
//! neighbour must hold it exactly: a cylinder whose own section by the same plane through the
//! tips is the same ellipse (centre, axes and semi-axes within the resolution), or a plane
//! that is the ellipse's own. Where the neighbours lie on each other at the meeting point
//! (their normals within the pin's [`CROSSING_SINE`]), it is not a lens.
//!
//! **Not a lens** (`None`, for the other closures): neighbours that cross at a tip rather
//! than touch, a run at which another edge ends between the tips, other neighbour kinds (a sphere, which the
//! pin takes too, is owed to its first case), a deleted face with an edge that is neither on
//! the cycle nor shared with another deleted face, no meeting point on both, or a sharp edge
//! that is not the other neighbour's.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_curve::Ellipse;
use scx_num::extent1d::Extent1d;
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

/// A neighbour's own seam that the run cut short of a tip, on again to it ([`seams_ending`]).
struct Seam {
    edge: EdgeId,
    /// Its end on the run, and the tip that takes its place.
    left: VertexId,
    tip: VertexId,
    curve: Curve,
    /// Its interval to the tip, and the part of it that is new.
    over: Extent1d,
    grown: [f64; 2],
}

/// The seams of the neighbours that end on their run between the `tips` (row `PF9401`). Where a
/// tube's seam runs through a tangent point, a chamfer that narrows into that point has its foot
/// there on the seam's own ruling: its rail takes the seam's place from where it starts to narrow.
/// So with the rail gone the seam runs on along its line to the tip. `mid` is each run's rail on the
/// deleted face the meeting was found at: a seam ending between it and an end of the run goes to
/// the tip there. `None` where any other edge ends on a run, or a seam whose line the rails from its end
/// to the tip do not lie on, read at three points of each. That is a screen, no proof that a rail is the
/// seam's ruling: a curve can leave the line between the points read. Nothing made
/// rests on it: the seam runs on along its own line, a ruling of its neighbour, and the tip is within the
/// tolerance of that line, the last rail's end being one of the points.
fn seams_ending(
    work: &Work<'_, '_>,
    runs: &[Run],
    mid: [usize; 2],
    tips: [VertexId; 2],
    plan: &Plan,
) -> Result<Option<Vec<Seam>>, LocalError> {
    let (body, tol) = (work.body, work.tol);
    let mut out = Vec::new();
    for (r, w) in runs.iter().zip(mid) {
        let mut on_run = BTreeSet::new();
        for b in &r.bounds {
            on_run.insert(bound_use(body, b)?.edge);
        }
        for i in 1..r.bounds.len() {
            let (before, after) = r.bounds.split_at(i);
            let (Some(last), Some(next)) = (before.last(), after.first()) else {
                continue;
            };
            let v = next.from;
            if last.to != v {
                return Ok(None);
            }
            let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let mut others = vertex.edges().filter(|x| {
                !on_run.contains(&x.id()) && x.fins().any(|f| runs.iter().any(|r| r.face == f.face))
            });
            let Some(seam) = others.next() else { continue };
            let (piece, tip) = if i <= w {
                (before, before.first().map(|b| b.from))
            } else {
                (after, after.last().map(|b| b.to))
            };
            let Some(tip) = tip.filter(|t| tips.contains(t)) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &seam.geometry().shape else {
                return Ok(None);
            };
            if !matches!(curve, Curve::Line(_)) {
                return Ok(None);
            }
            if others.next().is_some()
                || !seam.fins().all(|f| f.face == r.face)
                || plan.spokes.contains_key(&seam.id())
                || plan.merges.contains_key(&v)
            {
                return Ok(None);
            }
            // the rails from the seam's end to the tip, on the seam's line at three points each: a screen
            let (o, end) = (curve.point(interval.min()), curve.point(interval.max()));
            let Some(along) = unit(end - o) else {
                return Ok(None);
            };
            let on_line = |p: Point3| (p - o).cross(along).length() <= tol;
            for b in piece {
                let e = bound_use(body, b)?.edge;
                let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                    return Ok(None);
                };
                if ![0.0, 0.5, 1.0]
                    .iter()
                    .all(|&t| on_line(curve.point(interval.evaluate(t))))
                {
                    return Ok(None);
                }
            }
            let p = body.vertex(tip).ok_or_else(|| absent(tip.into()))?.point();
            // a line's parameter runs evenly along it
            let t = interval.min() + interval.length() * (p - o).dot(along) / (end - o).length();
            let (over, grown) = if seam.start().id() == v && t < interval.min() {
                (Extent1d::new(t, interval.max()), [t, interval.min()])
            } else if seam.end().id() == v && t > interval.max() {
                (Extent1d::new(interval.min(), t), [interval.max(), t])
            } else {
                return Ok(None);
            };
            let over = over.ok_or(super::LocalDefect::Boundary)?;
            let (edge, curve) = (seam.id(), curve.clone());
            out.push(Seam {
                edge,
                left: v,
                tip,
                curve,
                over,
                grown,
            });
        }
    }
    Ok(Some(out))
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
    // The meeting point is sought between the two rails of the deleted face at whose rails' middles
    // the neighbours turn most from each other: a chamfer that narrows into both tips is three
    // faces (row PF9401), and beside a tip the neighbours lie too near each other to say where they
    // meet.
    let middle = |b: super::Bound| -> Result<Option<Point3>, LocalError> {
        let e = bound_use(body, &b)?.edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        Ok(match &edge.geometry().shape {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.evaluate(0.5))),
            EdgeShape::Collapsed => None,
        })
    };
    // each rail of the first run with its middle, by the deleted face it bounds
    let mut rails: BTreeMap<FaceId, Vec<(usize, Point3)>> = BTreeMap::new();
    for (i0, b0) in r0.bounds.iter().enumerate() {
        work.stop.check().map_err(|_| LocalError::Stopped)?;
        if let Some(m0) = middle(*b0)? {
            let of = rails.entry(gap_face(body, &gone, *b0)?).or_default();
            of.push((i0, m0));
        }
    }
    let mut between: Option<(f64, Point3, [usize; 2])> = None;
    for (i1, b1) in r1.bounds.iter().enumerate() {
        work.stop.check().map_err(|_| LocalError::Stopped)?;
        let Some(across) = rails.get(&gap_face(body, &gone, *b1)?) else {
            continue;
        };
        let Some(m1) = middle(*b1)? else { continue };
        let Some(n1) = q1.normal(m1) else { continue };
        for &(i0, m0) in across {
            work.stop.check().map_err(|_| LocalError::Stopped)?;
            let Some(n0) = q0.normal(m0) else { continue };
            let sine = n0.cross(n1).length();
            // of two alike, the first along the first run
            if between.is_none_or(|(s, _, at)| sine > s || (sine == s && [i0, i1] < at)) {
                between = Some((sine, m0 + (m1 - m0) * 0.5, [i0, i1]));
            }
        }
    }
    let Some((_, mut q, mid)) = between else {
        return Ok(None);
    };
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
    let ivl = Extent1d::new(lo, hi).ok_or(super::LocalDefect::Boundary)?;
    let mut patch = work.held.curve(&curve, lo, hi)?;
    // each run on one loop of its neighbour
    if runs.iter().any(|r| {
        r.bounds
            .iter()
            .any(|b| Some(b.lp) != r.bounds.first().map(|x| x.lp))
    }) {
        return Ok(None);
    }
    let Some(seams) = seams_ending(work, runs, mid, [ja, jz], plan)? else {
        return Ok(None);
    };
    for x in seams {
        patch = patch.union(work.held.curve(&x.curve, x.grown[0], x.grown[1])?);
        plan.merges.insert(x.left, x.tip);
        plan.spokes.insert(x.edge, (x.curve, x.over));
    }
    let idx = plan.edges.len();
    plan.edges.push((curve, ivl, ends));
    for (r, s, at) in [(r0, sense, mid[0]), (r1, sense.reversed(), mid[1])] {
        plan.touched.insert(r.face);
        // where the rail of the face it was found at stood: a seam's two uses stand in the loop between it and
        // a tip's rail
        let first = *r.bounds.get(at).ok_or(super::LocalDefect::Boundary)?;
        let ed = plan.edits.entry((r.face, first.lp)).or_default();
        ed.out.extend(r.bounds.iter().map(|x| x.pos));
        ed.new
            .entry(first.pos)
            .or_default()
            .push((Ins::New(idx), s));
    }
    Ok(Some(patch))
}
