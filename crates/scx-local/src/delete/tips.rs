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

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Mm, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::{Curve, CurveError, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

use super::{DeleteRefusal, DeleteUnsupported};
use super::{Ins, Plan, Run, bound_use, gap_face};
use crate::error::{LocalCause, LocalError, LocalRefusal};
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

/// A flat end of a picked chamfer that nothing is left of once the chamfer's two tubes meet again
/// ([`caps`]), not picked itself.
pub(super) struct Cap {
    /// The flat.
    pub(super) face: FaceId,
    /// The chamfer.
    pub(super) by: FaceId,
    /// The tubes.
    walls: [FaceId; 2],
    /// Its tip, where the tubes are tangent and the sharp edge ends again, and how far the tip is from
    /// the flat's plane.
    at: Point3,
    clear: f64,
    /// Where the tubes' axes cross: the centre of that edge's ellipse.
    centre: Point3,
    /// The flat's normal, away from the material: the chamfer's side.
    out: Vec3,
}

/// The caps of the `picked` faces (row `PF9744`), each shown by itself to have nothing left of it.
///
/// A chamfer held along a mitre's outer half still has its whole width where the tubes turn tangent,
/// and ends there in a flat cap square to the sharp edge, between the chamfer and the two tubes.
/// It is there only for the chamfer, and is not picked with it.
///
/// **What is shown.** The tubes have one radius `R` and axes that cross at `X`, material inside
/// each, so they meet in two ellipses about `X` through the two points `X +- R u`, `u` square to both
/// axes ([`tangent_at`]). The cap's tip is one of the two.
///
/// - *The cap is inside both tubes.* Its one loop is one straight edge on the picked face and
///   ellipses on the tubes. No curve of the loop leaves either solid tube, or the cap's plane, by
///   more than the approximation tolerance, both departures and the edges' and the face's recorded accuracy
///   counted together ([`strays`]). A solid tube grown by that much is convex and
///   holds the loop, so it holds all that the loop bounds.
/// - *The chamfer is on the cap's outer side*, every point of its trim, by its control points
///   ([`ahead`]).
///
/// The tubes run on to their ellipse again fill the chamfer's side, so no part of the cap is on the
/// skin.
///
/// A flat with any other face, loop or edge (a notch, a hole, a step, a part past the tubes) is not
/// shown so and stays, as is one of a hollow's walls, whose material is outside the tubes. After the
/// deletion [`closed_at`] asks that this closure is the one that was made.
///
/// perf: the picks and the flats beside each curved one are read once, and a chamfer's net once for each cap
/// at its end, one unit of `budget` for each edge use and piece of net.
///
/// # Errors
///
/// A spent budget, or the stop flag set.
pub(super) fn caps(
    body: &Brep,
    picked: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Cap>, LocalError> {
    let mut charge = || {
        if stop.check().is_err() {
            return Err(LocalError::Stopped);
        }
        Ok(budget.charge(1).map_err(CurveError::Exhausted)?)
    };
    let mut out = Vec::new();
    for &by in picked {
        let Some(face) = body.face(by) else {
            continue;
        };
        let net = match face.surface() {
            Surface::Nurbs(net) => net,
            // a blend is its net, point for point
            Surface::Procedural(p) => match p.exact_net() {
                Some(net) => net,
                None => continue,
            },
            _ => continue,
        };
        let mut beside = BTreeSet::new();
        for u in face.uses() {
            charge()?;
            beside.extend(u.edge().fins().map(|x| x.face).filter(|&f| f != by));
        }
        for &c in beside.difference(picked) {
            let Some(cap) = cap(body, by, &beside, c, &mut charge)? else {
                continue;
            };
            if ahead(
                face,
                net,
                &cap,
                body.resolution().approx().mm(),
                &mut charge,
            )? {
                out.push(cap);
            }
        }
    }
    Ok(out)
}

/// `c` as a [`Cap`] of the chamfer `by`, whose neighbours are `beside`, where all but the chamfer's own
/// side is shown ([`caps`]).
fn cap(
    body: &Brep,
    by: FaceId,
    beside: &BTreeSet<FaceId>,
    c: FaceId,
    charge: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<Option<Cap>, LocalError> {
    let Some(face) = body.face(c) else {
        return Ok(None);
    };
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    if face.record().loops.len() != 1 {
        return Ok(None);
    }
    let mut on_pick = None;
    // the vertices of its edges with each neighbour that stays
    let mut stays: BTreeMap<FaceId, BTreeSet<VertexId>> = BTreeMap::new();
    let mut rim = Vec::new();
    for u in face.uses() {
        charge()?;
        let e = u.edge();
        let mut others = e.fins().map(|x| x.face).filter(|&x| x != c);
        let (Some(n), None) = (others.next(), others.next()) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(None);
        };
        rim.push((
            curve,
            *interval,
            (e.accuracy().and_then(Recorded::stated)).map_or(0.0, |a| a.length().mm()),
        ));
        if n != by {
            stays.entry(n).or_default().extend(e.ends());
        } else if !straight(curve) || on_pick.replace(e.ends()).is_some() {
            return Ok(None);
        }
    }
    let shown = || {
        let tol = body.resolution().approx().mm();
        let foot = on_pick?;
        let mut two = stays.iter();
        let (Some((&n0, v0)), Some((&n1, v1)), None) = (two.next(), two.next(), two.next()) else {
            return None;
        };
        // the straight edge runs from one tube to the other
        let runs = |[a, b]: [VertexId; 2]| {
            (v0.contains(&a) && v1.contains(&b)) || (v0.contains(&b) && v1.contains(&a))
        };
        if ![n0, n1].iter().all(|n| beside.contains(n)) || !runs(foot) {
            return None;
        }
        let tube = |f: FaceId| {
            let q = Quadric::of(body.face(f)?.surface())?;
            let Quadric::Cylinder(o, d, _) = q else {
                return None;
            };
            // material inside
            let (p, out) = crate::beyond::outward_normal(body, f)?;
            let v = p - o.to_vec();
            (out.dot(v - d * v.dot(d)) > 0.0).then_some(q)
        };
        let tubes = [tube(n0)?, tube(n1)?];
        let mut tips = v0.intersection(v1).filter(|v| !foot.contains(v));
        let (Some(&tip), None) = (tips.next(), tips.next()) else {
            return None;
        };
        let at = body.vertex(tip)?.point();
        let centre = tangent_at(tubes[0], tubes[1], at, tol)?;
        let flat = (plane.frame().origin(), plane.frame().z().as_vec());
        let own = face.accuracy().map_or(0.0, |a| a.length().mm());
        // (a number that is none fails it too)
        let held = |&(curve, over, accuracy): &(&Curve, Extent1d, f64)| {
            strays(curve, over, flat, tubes)
                .is_some_and(|far| (far + Ivl::from(accuracy) + Ivl::from(own)).hi <= tol)
        };
        if !rim.iter().all(held) {
            return None;
        }
        let (_, out) = crate::beyond::outward_normal(body, c)?;
        Some(Cap {
            face: c,
            by,
            walls: [n0, n1],
            at,
            clear: (at - flat.0).dot(flat.1).abs(),
            centre,
            out,
        })
    };
    Ok(shown())
}

/// A piece of a rim as [`strays`] reads it: a stored point, the way from it to a centre, and two half axes about
/// that, empty for a lone point.
type Part = (Point3<Ivl>, Vec3<Ivl>, [Vec3<Ivl>; 2]);

/// How far `curve` over `over` leaves the solid tubes `tubes`, at most, and the plane `flat` (a point on
/// it, its normal) with it, the two added: 0 for a curve inside. An ellipse is read whole: from a line it is no
/// farther than its centre is and the longest half axis of its shadow square to the line together. A straight
/// one is read at its ends, for a solid tube is convex: a line's from its stored origin and direction, never from an
/// evaluated point, whose rounding far from zero can be more than the tolerance (review 1327V); a
/// spline's of two poles at the poles, which hold all between them where the weights are over zero. `None`
/// for a spline run on past its poles, and for any other curve.
fn strays(curve: &Curve, over: Extent1d, flat: (Point3, Vec3), tubes: [Quadric; 2]) -> Option<Ivl> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let pt = |p: Point3| p.map(Ivl::from);
    let dot = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.x * b.x + a.y * b.y + a.z * b.z;
    let len = |a: Vec3<Ivl>| (a.x.square() + a.y.square() + a.z.square()).sqrt();
    let none = iv(Vec3::ZERO);
    let parts: Vec<Part> = match curve {
        Curve::Ellipse(e) => {
            let axis = |v: scx_num::math::UnitVec3, r: Length| iv(v.as_vec()) * Ivl::from(r.mm());
            let f = e.frame();
            let half = [axis(f.x(), e.semi_x()), axis(f.y(), e.semi_y())];
            vec![(pt(f.origin()), none, half)]
        }
        Curve::Line(l) => [over.min(), over.max()]
            .map(|t| (pt(l.origin()), iv(l.direction()) * Ivl::from(t), [none; 2]))
            .to_vec(),
        Curve::Nurbs(n) if straight(curve) => {
            let own = n.domain();
            if !(own.min() <= over.min() && over.max() <= own.max()) {
                return None;
            }
            // the curve is stored as `w P` and `w` where it has weights
            let poles: Vec<_> = match (n.weighted_points(), n.weights()) {
                (Some(p), Some(w)) => (p.iter().zip(w))
                    .map(|(p, &w)| p.map(|x| Ivl::from(x) / Ivl::from(w)))
                    .collect(),
                (None, None) => n.points().iter().map(|p| p.map(Ivl::from)).collect(),
                _ => return None,
            };
            (poles.into_iter())
                .map(|[x, y, z]| (Point3::new(x, y, z), none, [none; 2]))
                .collect()
        }
        _ => return None,
    };
    let mut most = 0.0_f64;
    for (base, to, half) in parts {
        let n = iv(flat.1);
        let off = dot(base - pt(flat.0) + to, n);
        let [a, b] = half.map(|h| dot(h, n));
        let off_plane = Ivl::from(off.mag()) + (a.square() + b.square()).sqrt();
        for q in tubes {
            let Quadric::Cylinder(o, d, r) = q else {
                return None;
            };
            let d = iv(d);
            // from the axis, times the direction's length
            let [a, b] = half.map(|h| h.cross(d));
            let (aa, bb) = (dot(a, a), dot(b, b));
            let two = Ivl::from(2.0);
            let apart = ((aa - bb).square() + (two * dot(a, b)).square()).sqrt();
            let long = Ivl::from(((aa + bb + apart) / two).hi.max(0.0)).sqrt();
            let far = (len((base - pt(o) + to).cross(d)) + long) / len(d) - Ivl::from(r);
            let all = (Ivl::from(far.hi.max(0.0)) + off_plane).hi;
            if !all.is_finite() {
                return None;
            }
            most = most.max(all);
        }
    }
    Some(Ivl::from(most))
}

/// Whether the whole of the chamfer `face`, on `net`, stands on the outer side of `cap`'s plane, to `tol`
/// at most behind it: every piece of the net its trim covers by its control points, whose hull holds it
/// ([`super::net_shown`]). A face that may run on past an open end of its net
/// ([`Face::uv_whole`](scx_brep::Face::uv_whole)) is not shown.
fn ahead(
    face: scx_brep::Face<'_>,
    net: &NurbsSurface<3>,
    cap: &Cap,
    tol: f64,
    charge: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<bool, LocalError> {
    let Some(over) = face.uv_whole() else {
        return Ok(false);
    };
    let own = Ivl::from(face.accuracy().map_or(0.0, |a| a.length().mm()));
    net_ahead(net, over, (cap.at, cap.out), own, tol, charge)
}

/// [`ahead`] for a net over a trim box: the plane by a point on it and its normal, `less` taken off for what the
/// face may stand off the net.
fn net_ahead(
    net: &NurbsSurface<3>,
    over: Extent2d,
    (at, out): (Point3, Vec3),
    less: Ivl,
    tol: f64,
    charge: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<bool, LocalError> {
    let level = |p: Point3| {
        Ivl::from(p.x) * Ivl::from(out.x)
            + Ivl::from(p.y) * Ivl::from(out.y)
            + Ivl::from(p.z) * Ivl::from(out.z)
    };
    let least = level(at) - Ivl::from(tol) + less;
    super::net_shown(
        net,
        over,
        tol,
        &|hull, mid, gap| {
            let least = least + gap;
            (level(mid).hi >= least.lo).then(|| hull.range_along(out).lo >= least.hi)
        },
        charge,
    )
}

/// Whether `curve` runs in a straight line: a line, or a spline of two points (a chamfer's rule), which
/// with weights over zero stays between them.
fn straight(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) => true,
        Curve::Nurbs(n) => {
            n.points().len() == 2 && n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
        }
        _ => false,
    }
}

/// Where the axes of two tubes of one radius cross, if `tip` is a point where the tubes are tangent on one
/// side of both: that crossing plus or minus the radius square to both axes. `None` for axes that
/// pass each other: tubes can touch at a point there too, back to back, and meet in no ellipse.
fn tangent_at(q0: Quadric, q1: Quadric, tip: Point3, tol: f64) -> Option<Point3> {
    let (Quadric::Cylinder(o0, d0, r0), Quadric::Cylinder(o1, d1, r1)) = (q0, q1) else {
        return None;
    };
    let across = d0.cross(d1);
    if (r0 - r1).abs() > tol || across.length() <= CROSSING_SINE {
        return None;
    }
    let u = unit(across)?;
    let w = o1 - o0;
    if w.dot(u).abs() > tol {
        return None;
    }
    // along the first axis to the plane of the second and `u`
    let centre = o0 + d0 * (w.cross(d1).dot(across) / across.dot(across));
    let reach = tip - centre;
    ((reach - u * reach.dot(u)).length() <= tol && (reach.dot(u).abs() - r0).abs() <= tol)
        .then_some(centre)
}

/// Whether in `made`, the body the deletion of `body`'s faces left, the gap at `cap` is closed as
/// [`caps`] says: the cap is gone, and from its tip an edge between its two tubes runs into the
/// chamfer's side, where `body` had none between them. That edge is an ellipse about the point the axes
/// cross at, in a plane square to the cap: of the two ellipses the tubes share, which have
/// their centre and both tips in common, the other one is the cap's own. It runs from the tip or through it.
/// Through it where the other half of the mitre is one curve with this one and nothing else ends
/// there: the closure leaves no vertex between the two.
pub(super) fn closed_at(body: &Brep, made: &Brep, cap: &Cap) -> bool {
    let tol = made.resolution().approx().mm();
    if made.face(cap.face).is_some() {
        return false;
    }
    closes(sharp(body, cap.walls), sharp(made, cap.walls), cap, tol)
}

/// [`closed_at`] of the tubes' common edges before (`old`) and after (`made`).
fn closes<'a>(
    mut old: impl Iterator<Item = Arc<'a>>,
    made: impl Iterator<Item = Arc<'a>>,
    cap: &Cap,
    tol: f64,
) -> bool {
    let on = |x: &Ellipse| {
        let long = x.semi_x().mm().max(x.semi_y().mm());
        x.frame().origin().distance(cap.centre) <= tol
            && x.frame().z().as_vec().dot(cap.out).abs() * long <= tol
    };
    let new = made
        .filter(|(_, x, _)| on(x))
        .find_map(|(curve, x, over)| past_tip(curve, x, over, cap, tol));
    new.is_some_and(|p| {
        !old.any(|(curve, x, over)| on_run(curve, x, over, p, tol).next().is_some())
    })
}

/// An edge's curve, the ellipse it is, and its interval.
type Arc<'a> = (&'a Curve, &'a Ellipse, Extent1d);

/// The ellipses `b` has for edges between the two faces `walls`, each with its curve and interval.
fn sharp(b: &Brep, [w0, w1]: [FaceId; 2]) -> impl Iterator<Item = Arc<'_>> {
    (b.face(w0).into_iter())
        .flat_map(scx_brep::Face::uses)
        .filter_map(move |u| {
            let e = u.edge();
            match e.shape() {
                EdgeShape::Curve {
                    curve: curve @ Curve::Ellipse(x),
                    interval,
                } if e.fins().any(|f| f.face == w1) => Some((curve, x, *interval)),
                _ => None,
            }
        })
}

/// The parameters in `over` at which `curve`, the ellipse `x`, passes `p`, to `tol`: two where a whole
/// turn starts and ends there.
fn on_run(
    curve: &Curve,
    x: &Ellipse,
    over: Extent1d,
    p: Point3,
    tol: f64,
) -> impl Iterator<Item = f64> {
    let w = p - x.frame().origin();
    let (a, b) = (x.semi_x().mm(), x.semi_y().mm());
    let angle = fmath::atan2(
        w.dot(x.frame().y().as_vec()) / (b * x.sense().sign()),
        w.dot(x.frame().x().as_vec()) / a,
    );
    // an angle's slack is the tolerance on the short half axis
    let slack = tol / a.min(b);
    let there = curve.point(angle).distance(p) <= tol;
    let first = ((over.min() - slack - angle) / TAU).ceil();
    [0.0, 1.0]
        .map(|k| angle + (first + k) * TAU)
        .into_iter()
        .filter(move |&t| there && t <= over.max() + slack)
}

/// A point well inside what `curve` over `over` runs from `cap`'s tip into the chamfer's side; `None` where it
/// does not pass the tip, or ends there on that side.
fn past_tip(curve: &Curve, x: &Ellipse, over: Extent1d, cap: &Cap, tol: f64) -> Option<Point3> {
    on_run(curve, x, over, cap.at, tol).find_map(|t| {
        // the chamfer's side is the half turn from this tip to the other
        [over.max() - t, over.min() - t]
            .map(|way| curve.point(t + 0.5 * way.clamp(-PI, PI)))
            .into_iter()
            .find(|&p| (p - cap.at).dot(cap.out) > tol)
    })
}

/// `error` of a deletion of `picked`, or the refusal that names the flat which stopped it: one at a tip
/// of a picked chamfer between two tubes, not picked and not one of those shown to go with it (`taken`, [`caps`]), where
/// that chamfer's gap failed.
pub(super) fn named(
    body: &Brep,
    picked: &[FaceId],
    taken: &[Cap],
    error: LocalError,
) -> LocalError {
    let failed: Vec<FaceId> = match &error {
        LocalError::Unsupported(LocalCause::Delete(
            DeleteUnsupported::Junction { vertex } | DeleteUnsupported::Pinched { vertex },
        )) => {
            let holds = |f: FaceId| {
                body.face(f)
                    .is_some_and(|f| f.uses().any(|u| u.edge().ends().contains(vertex)))
            };
            // a corner of the chamfer, or of a face beside it
            let at = |f: &FaceId| holds(*f) || super::adjacent(body, *f).into_iter().any(holds);
            picked.iter().copied().filter(at).collect()
        }
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces, ..
        }))
        | LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::NeighbourCount {
            faces,
            ..
        })) => faces.clone(),
        _ => return error,
    };
    let all: BTreeSet<FaceId> = picked.iter().copied().collect();
    for &by in failed.iter().filter(|f| all.contains(f)) {
        for face in super::adjacent(body, by) {
            if !all.contains(&face)
                && taken.iter().all(|c| c.face != face)
                && at_a_tip(body, by, face)
            {
                return DeleteUnsupported::BevelEndStays { face, by }.into();
            }
        }
    }
    error
}

/// Whether the flat `c` stands where a cap of the chamfer `by` would: beside two of its tubes, with a
/// vertex where they are tangent.
fn at_a_tip(body: &Brep, by: FaceId, c: FaceId) -> bool {
    let (Some(face), false) = (body.face(c), by == c) else {
        return false;
    };
    let flat = |f: FaceId| {
        let s = body.face(f).map(scx_brep::Face::surface);
        matches!(s, Some(Surface::Plane(_)))
    };
    if !flat(c) || flat(by) {
        return false;
    }
    let tol = body.resolution().approx().mm();
    let beside = super::adjacent(body, by);
    let tubes: Vec<Quadric> = (super::adjacent(body, c).intersection(&beside))
        .filter_map(|&f| Quadric::of(body.face(f)?.surface()))
        .filter(|q| matches!(q, Quadric::Cylinder(..)))
        .collect();
    let &[q0, q1] = tubes.as_slice() else {
        return false;
    };
    face.uses().any(|u| {
        let e = u.edge();
        [e.start(), e.end()]
            .iter()
            .any(|v| tangent_at(q0, q1, v.point(), tol).is_some())
    })
}

/// What a deletion that took `cap` with it says of it.
pub(super) fn used_up(cap: &Cap) -> Warning {
    Warning {
        entity: Entity::Face(cap.face),
        kind: WarningKind::FaceUsedUp {
            at: [cap.at.x, cap.at.y, cap.at.z].map(Mm::new),
            after: None,
            clear: Some(Mm::new(cap.clear)),
            others: 0,
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The tubes of a mitre are tangent at two points and nowhere else, and two tubes whose axes pass
    /// each other touch at one point, back to back, that is no tip.
    #[test]
    fn only_tubes_whose_axes_cross_are_tangent_at_a_tip() {
        let r = 40.0;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let at = |x, y, z| Point3::new(x, y, z);
        let up = Quadric::Cylinder(at(0.0, 0.0, -7.0), z, r);
        let along = |y| Quadric::Cylinder(at(5.0, y, 80.0), x, r);
        let tol = 1e-5;
        for y in [r, -r] {
            let c = tangent_at(up, along(0.0), at(0.0, y, 80.0), tol);
            assert!(c.is_some_and(|c| c.distance(at(0.0, 0.0, 80.0)) < 1e-12));
        }
        assert!(tangent_at(up, along(0.0), at(r, 0.0, 80.0), tol).is_none());
        // the axes (0, 0, t) and (t, 2 R, 80)
        assert!(tangent_at(up, along(2.0 * r), at(0.0, r, 80.0), tol).is_none());
        // two tubes of unlike radii
        let thin = Quadric::Cylinder(at(5.0, 0.0, 80.0), x, r - 1.0);
        assert!(tangent_at(up, thin, at(0.0, r, 80.0), tol).is_none());
    }

    /// Two tubes of radius 40 whose axes cross at the origin, 30 degrees to either side of x.
    fn leaning() -> [Quadric; 2] {
        let (c, s) = (fmath::cos(PI / 6.0), fmath::sin(PI / 6.0));
        [s, -s].map(|s| Quadric::Cylinder(Point3::ORIGIN, Vec3::new(c, s, 0.0), 40.0))
    }

    fn ellipse(centre: Point3, z: Vec3, x: Vec3, semi: [f64; 2]) -> Curve {
        let frame = Frame::new(centre, z, x).unwrap();
        let [a, b] = semi.map(Length::from_mm);
        Ellipse::new(frame, a, b, Sense::Forward).unwrap().into()
    }

    /// A cap's rim is held to both tubes and its plane with one allowance (review 1326A): on a plane
    /// three quarters of the tolerance off the axes, each arc lies on one tube and leaves the other
    /// by 1.3 tolerances, though the tip, the centre and the half axes are each within one.
    #[test]
    fn a_rim_on_one_tube_and_off_the_other_is_no_cap() {
        let (t, r) = (1e-5, 40.0);
        let (cos, sin) = (fmath::cos(PI / 6.0), fmath::sin(PI / 6.0));
        let [x, y] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let quarter = Extent1d::new(0.0, 0.5 * PI).unwrap();
        // the sections of either tube by the plane y = c
        for (c, side, held) in [
            (0.0, 1.0, true),
            (0.75 * t, 1.0, false),
            (0.75 * t, -1.0, false),
        ] {
            let flat = (Point3::new(0.0, c, 0.0), y);
            let arc = ellipse(
                Point3::new(side * c * cos / sin, c, 0.0),
                y,
                x,
                [r / sin, r],
            );
            let far = strays(&arc, quarter, flat, leaning()).unwrap();
            assert_eq!(far.hi <= t, held, "{c}, {side}: {far:?}");
            let off = if held { 0.0 } else { 2.0 * c * cos };
            assert!((far.hi - off).abs() < 1e-9, "{c}, {side}: {far:?}");
        }
        // the chord between the two arcs' far ends, and one curve that is neither
        let c = 0.75 * t;
        let end = |s: f64| Point3::new(s * (r + c * cos) / sin, c, 0.0);
        let chord = scx_curve::Line::through(end(-1.0), end(1.0)).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let flat = (Point3::new(0.0, c, 0.0), y);
        let far = strays(&chord.into(), over, flat, leaning()).unwrap();
        assert!((far.hi - 2.0 * c * cos).abs() < 1e-9, "{far:?}");
    }

    /// A straight rim is read from what is stored, not from its evaluated ends (review 1327V): 2^38 from
    /// zero both ends round to 50 from the axes' crossing, on the tubes, and the line reaches
    /// 2e-5 past them. The same line a little shorter is held, there as at zero.
    #[test]
    fn a_far_straight_rim_is_read_as_it_is_stored() {
        let r = 40.0;
        let y = Vec3::new(0.0, 1.0, 0.0);
        for from in [0.0, 274_877_906_944.0 + 256.0] {
            let o = Point3::new(from, 0.0, 0.0);
            let tubes = [0.8, -0.8].map(|s| Quadric::Cylinder(o, Vec3::new(0.6, s, 0.0), r));
            let line: Curve = scx_curve::Line::new(o, Vec3::new(1.0, 0.0, 0.0))
                .unwrap()
                .into();
            let far = |half: f64| {
                let over = Extent1d::new(-half, half).unwrap();
                strays(&line, over, (o, y), tubes).unwrap().hi
            };
            let out = far(50.000_025);
            assert!((out - 2e-5).abs() < 1e-9, "{from}: {out}");
            assert!(far(50.0) < 1e-9 && far(49.999_975) < 1e-9, "{from}");
        }
        // the poles of a spline of two, with weights and without, and none past them
        let spline = |half: f64, weights| {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let poles = vec![[-half, 0.0, 0.0], [half, 0.0, 0.0]];
            Curve::Nurbs(
                scx_nurbs::NurbsCurve::new(knots, poles, weights)
                    .unwrap()
                    .into(),
            )
        };
        let tubes =
            [0.8, -0.8].map(|s| Quadric::Cylinder(Point3::ORIGIN, Vec3::new(0.6, s, 0.0), r));
        for weights in [None, Some(vec![1.0, 3.0])] {
            let far = |half: f64, end: f64| {
                let over = Extent1d::new(0.0, end).unwrap();
                strays(
                    &spline(half, weights.clone()),
                    over,
                    (Point3::ORIGIN, y),
                    tubes,
                )
            };
            let out = far(50.000_025, 1.0).unwrap().hi;
            assert!((out - 2e-5).abs() < 1e-9, "{weights:?}: {out}");
            assert!(far(49.999_975, 1.0).unwrap().hi < 1e-9, "{weights:?}");
            assert!(far(49.0, 1.001).is_none(), "{weights:?}");
        }
    }

    /// A chamfer with both ends of an edge on the cap's plane and its middle behind it is not on the
    /// outer side (review 1326A): its middle stands half as far back as its control point.
    #[test]
    fn a_chamfer_is_ahead_by_its_whole_trim() {
        let t = 1e-5;
        let net = |middle: f64| {
            let row = |z: [f64; 3], y| [[0.0, y, z[0]], [1.0, y, z[1]], [2.0, y, z[2]]];
            let [a, b, c] = row([0.0, middle, 0.0], 0.0);
            let [d, e, f] = row([1.0; 3], 1.0);
            let knots = |k: &[f64], p| scx_nurbs::KnotVector::new(p, k.to_vec()).unwrap();
            NurbsSurface::new(
                knots(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2),
                knots(&[0.0, 0.0, 1.0, 1.0], 1),
                scx_nurbs_surface::Net::new(3, 2, vec![a, d, b, e, c, f]).unwrap(),
                None,
            )
            .unwrap()
        };
        let plane = (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
        let shown = |middle: f64, spend: u64| {
            let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let mut budget = Budget::new(spend);
            net_ahead(&net(middle), over, plane, Ivl::from(0.0), t, &mut || {
                Ok(budget.charge(1).map_err(CurveError::Exhausted)?)
            })
        };
        assert!(!shown(-4.0 * t, 100_000).unwrap());
        assert!(shown(-1.5 * t, 100_000).unwrap());
        assert!(shown(4.0 * t, 100_000).unwrap());
        assert!(shown(4.0 * t, 0).is_err());
    }

    fn list(l: &[(Curve, Extent1d)]) -> impl Iterator<Item = Arc<'_>> {
        l.iter().filter_map(|(c, over)| match c {
            Curve::Ellipse(x) => Some((c, x, *over)),
            _ => None,
        })
    }

    /// The closure at a cap is a new run of the mitre's own ellipse from the tip into the chamfer's side:
    /// not the cap's ellipse, which has the same centre and tips, not one that was there before, and
    /// not the other half's edge, which ends at the tip.
    #[test]
    fn only_a_new_run_past_the_tip_closes_the_gap() {
        let r = 40.0;
        let (cos, sin) = (fmath::cos(PI / 6.0), fmath::sin(PI / 6.0));
        let [x, y] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        // the cap in the plane y = 0, the chamfer at y > 0
        let cap = Cap {
            face: FaceId::from_raw(1),
            by: FaceId::from_raw(2),
            walls: [FaceId::from_raw(3), FaceId::from_raw(4)],
            at: Point3::new(0.0, 0.0, r),
            clear: 0.0,
            centre: Point3::ORIGIN,
            out: y,
        };
        let own = ellipse(Point3::ORIGIN, y, x, [r / sin, r]);
        let mitre = ellipse(Point3::ORIGIN, x, y, [r / cos, r]);
        // the tip is a quarter turn on, the chamfer's side before it
        let q = 0.5 * PI;
        let at = |curve: &Curve, t: f64| curve.point(t).distance(cap.at) < 1e-9;
        assert!(at(&mitre, q) && mitre.point(0.0).y > 0.0);
        let closes = |old: &[(&Curve, f64, f64)], made: &[(&Curve, f64, f64)]| {
            let arcs = |l: &[(&Curve, f64, f64)]| -> Vec<(Curve, Extent1d)> {
                l.iter()
                    .map(|&(c, a, b)| (c.clone(), Extent1d::new(a, b).unwrap()))
                    .collect()
            };
            let (old, made) = (arcs(old), arcs(made));
            closes(list(&old), list(&made), &cap, 1e-5)
        };
        let (gap, rest) = ((&mitre, -q, q), (&mitre, q, 3.0 * q));
        assert!(closes(&[], &[gap]));
        assert!(closes(&[rest], &[rest, gap]));
        // the two halves one curve, cut anywhere or at the tip itself
        assert!(closes(&[rest], &[(&mitre, 0.3, 0.3 + TAU)]));
        assert!(closes(&[rest], &[(&mitre, q, q + TAU)]));
        assert!(!closes(&[], &[]));
        assert!(!closes(&[rest], &[rest]));
        assert!(!closes(&[], &[(&own, -q, q)]));
        assert!(!closes(&[gap], &[gap]));
    }
}
