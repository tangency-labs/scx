// Written for solidcorex. Apache-2.0.
//! A rod's cavity from the zone to two zones across, written in closed form (row PF3398).
//!
//! [`cavity_gone`](super::cavity_gone)'s rod certificate proves the rod is the solid cylinder
//! of radius `r` cut by its two end planes. Either join's cavity is then the solid cylinder of
//! radius `c = r - w` about the same axis, cut by each closed end's plane moved in by the wall
//! and each open end's plane where it is: for the sharp wall the intersection of the closed
//! faces' moved sides; for the rounded one the set of points at least `w` from every closed
//! face, which is the same set wherever no open face is slanted to the axis (the segment
//! argument at `cavity_gone`; a slanted open face with a rounded wall takes main's route
//! before this). A diameter `2 c` from the zone to two zones is at or above the resolution,
//! so the cavity stays (the owner's 12-10 ruling (e)); but every point of it lies within the
//! intersection tolerance of its axis, so the general offset and the Boolean, which separate
//! surfaces by that tolerance, read its rims as points (`ClosesBand`), drop it, or refuse it.
//!
//! So the cavity is written here from those closed forms, before any offset, as an edit of
//! the rod with the same ids: the wall's faces on the cylinder of radius `c`, each end on its
//! moved plane (an open one unmoved), each rim the plane's section of that cylinder (a circle
//! about the axis where the plane is square to it, otherwise the ellipse of semi-axes
//! `c / |n . z|` and `c`), each rim's vertex where its generator meets its moved plane, the
//! wall's seam the generator between them, and every pcurve exact. The shell's
//! direct writer then copies it in, each copy the offset of the rod's entity of its id, an
//! open end gaining the cavity's rim as its hole, as for any cavity the offset builds.
//!
//! Written only where each end is bounded by one closed edge and the rims stand at least the
//! zone apart ([`apart`]: the least gap along a generator times the lesser `|n . z|` of the
//! ends, not the gap along the generator alone, which overstates it beside a slanted end);
//! a band cavity whose rims stand under the zone apart along every generator is thinner than
//! the zone between its ends and gone ([`cavity_gone`](super::cavity_gone)); elsewhere (a
//! wedge under the zone only at its thinnest generator among them) the wall is refused
//! naming the room, as before. A rim in several edges is not written: two half-circles of a diameter under
//! `sqrt 2` zones lie within the zone of each other both ways (the check reads them as one
//! edge held twice), so the cavity's wall would have to be one face, not the rod's faces.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Plane, Surface};

use super::{Pair, Rim, Rims, Shelled, inward};
use crate::error::{OffsetDefect, OffsetError};

/// The inward shell of the rod `body` by the wall `w`, its cavity written in closed form
/// (module docs): `None` where the cavity cannot be written so (the caller refuses the wall
/// naming the room, as before), `finish`'s refusal where the written shell fails it.
pub(super) fn built(
    body: &Brep,
    walls: &[FaceId],
    c: &Cylinder,
    opened: &BTreeSet<FaceId>,
    w: f64,
    pair: Pair,
    cx: &mut Cx<'_>,
) -> Option<Result<Done<Shelled>, OffsetError>> {
    let cavity = cavity(body, walls, c, opened, w, cx)?;
    // Every open face is an end plane of one loop, its rim the cavity's section of it.
    let rims: Rims = opened.iter().map(|&o| (o, Rim::Hole)).collect();
    Some(write(body, &cavity, &rims, pair, cx))
}

/// The shell of `body` less `cavity` (`body`'s ids), each open face of `rims` taking the
/// cavity's rim on it as a hole: the direct writer's inward arm. Not gated: no two faces
/// pass through each other by construction (the cavity lies `w` inside every closed face and
/// its rim `r - c` inside an open face's), and the gate's planar read of a loop the zone
/// across, as the Boolean's, takes it for a point (`TopologyChanges`). The full check finds
/// nothing on what is written; where the rims stand under two zones apart (the intersection
/// tolerance) it may leave the pair of them on the cavity's wall undecided at its precision
/// (one `LoopsCross`, row PF3867), from two zones on it decides them apart.
fn write(
    body: &Brep,
    cavity: &Brep,
    rims: &Rims,
    pair: Pair,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let mut draft = body.edit();
    // the cavity is written on the body's ids: it made nothing of its own to name
    let said = super::Changes::default();
    inward(&mut draft, body, (cavity, &said), rims, pair)?;
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(Done::new(made, changes, Report::empty(0)))
}

/// An end plane of the rod: its outward normal (away from the material) and its plane moved
/// in by the wall (unmoved where open).
#[derive(Clone, Copy)]
struct End {
    n: Vec3,
    moved: Frame,
}

/// The rod's cavity as an edit of `body` with its ids (module docs); `None` where it is not
/// written so.
fn cavity(
    body: &Brep,
    walls: &[FaceId],
    c: &Cylinder,
    opened: &BTreeSet<FaceId>,
    w: f64,
    cx: &Cx<'_>,
) -> Option<Brep> {
    let zone = body.resolution().zone().mm();
    let o = c.frame().origin();
    let z = c.frame().z().as_vec();
    let cr = c.radius().mm() - w;
    let ends = end_planes(body, walls, opened, w)?;
    // one closed edge round each end
    let one_edge = |g: &FaceId| {
        body.face(*g)
            .is_some_and(|g| matches!(g.record().loops.as_slice(), [l] if l.uses.len() == 1))
    };
    if !ends.keys().all(one_edge) {
        return None;
    }
    // the rims at least the zone apart ([`cavity_gone`](super::cavity_gone) reads a cavity
    // whose rims stand under it along every generator as gone; one under it only along some
    // is refused naming the room)
    if !apart(&ends, c, cr).is_some_and(|d| d.least >= zone) {
        return None;
    }
    // Each vertex where its generator, `cr` from the axis, meets its end's moved plane.
    let mut points: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for v in body.vertices() {
        let mut on = v
            .edges()
            .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
            .filter(|f| ends.contains_key(f));
        let g = on.next()?;
        if on.any(|f| f != g) {
            return None;
        }
        let end = ends.get(&g)?;
        let d = v.point() - o;
        let e = (d - z * d.dot(z)).normalized()?;
        let base = o + e * cr;
        let s = end.n.dot(end.moved.origin() - base) / end.n.dot(z);
        points.insert(v.id(), base + z * s);
    }
    let mut shapes: BTreeMap<EdgeId, EdgeShape> = BTreeMap::new();
    for e in body.edges() {
        let [v0, v1] = e.ends();
        let (q0, q1) = (*points.get(&v0)?, *points.get(&v1)?);
        let EdgeShape::Curve {
            curve: old,
            interval,
        } = e.shape()
        else {
            return None;
        };
        let end = e.fins().map(|fin| fin.face).find(|f| ends.contains_key(f));
        let shape = match end {
            // the wall's seam: the generator between its new ends
            None => {
                if !matches!(old, Curve::Line(_)) {
                    return None;
                }
                EdgeShape::Curve {
                    curve: Curve::Line(Line::through(q0, q1).ok()?),
                    interval: Extent1d::new(0.0, 1.0)?,
                }
            }
            Some(g) => {
                let end = *ends.get(&g)?;
                // the old rim's turn about the axis at its start
                let t0 = interval.min();
                let p0 = old.point(t0);
                let d0 = old.jet::<1>(t0, Approach::Above).d[0];
                let turn = z.dot((p0 - o).cross(d0));
                if turn == 0.0 {
                    return None;
                }
                rim(&end, o, z, cr, turn > 0.0, c, q0)?
            }
        };
        shapes.insert(e.id(), shape);
    }
    let mut draft = body.edit();
    for (&v, &q) in &points {
        let rec = draft.vertex_mut(v)?;
        rec.point = q;
        rec.accuracy = None;
    }
    for (&e, shape) in &shapes {
        let g = draft.edge_mut(e)?;
        g.shape = shape.clone();
        g.accuracy = None;
    }
    for f in body.faces() {
        let surface = match (f.surface(), ends.get(&f.id())) {
            (Surface::Cylinder(k), None) => {
                Surface::Cylinder(Cylinder::new(*k.frame(), Length::from_mm(cr), k.sense()).ok()?)
            }
            (Surface::Plane(_), Some(_)) if opened.contains(&f.id()) => f.surface().clone(),
            (Surface::Plane(_), Some(end)) => Surface::Plane(Plane::new(end.moved)),
            _ => return None,
        };
        let loops: Vec<Vec<(EdgeId, Sense)>> = f
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let records = draft.exact_loops(&surface, &loops, cx.doc).ok()?;
        let rec = draft.face_mut(f.id())?;
        rec.surface = surface;
        rec.loops = records;
    }
    draft.finish(cx.doc).ok().map(|(b, _)| b)
}

/// The rod's end planes (every face of `body` not in `walls`), each with its outward normal
/// and its plane moved in by the wall `w` (unmoved where open); `None` where one is not a
/// plane solid on exactly one side.
fn end_planes(
    body: &Brep,
    walls: &[FaceId],
    opened: &BTreeSet<FaceId>,
    w: f64,
) -> Option<BTreeMap<FaceId, End>> {
    let mut ends = BTreeMap::new();
    for g in body.faces().filter(|g| !walls.contains(&g.id())) {
        let Surface::Plane(pl) = g.surface() else {
            return None;
        };
        let solid = |side| g.shell(side).region().is_solid();
        let up = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => up,
            (true, false) => -up,
            _ => return None,
        };
        let fr = pl.frame();
        let moved = if opened.contains(&g.id()) {
            *fr
        } else {
            Frame::from_axes(fr.origin() - n * w, fr.x().as_vec(), up).ok()?
        };
        ends.insert(g.id(), End { n, moved });
    }
    Some(ends)
}

/// How far apart the rims of the cavity of radius `cr` about `c`'s axis stand on the rod's
/// moved end planes `ends` (one each way along the axis, else `None`), at the generator where
/// they stand closest and where they stand furthest ([`Apart`]). Along the generator at the
/// radial direction `e` an end stands at the height `(n . (O - o) - cr n . e) / (n . z)`, so
/// the gap `g(e)` between the ends is least where `e` runs along the difference of their
/// slopes and greatest where it runs against it, the two `2 cr` times that difference apart.
/// A rim's point on a generator lies `g(e) |n . z|` from the other end's plane, `n` that
/// plane's normal (the generator meets it at the other rim's point, `g(e)` away along `z`).
fn apart(ends: &BTreeMap<FaceId, End>, c: &Cylinder, cr: f64) -> Option<Apart> {
    let o = c.frame().origin();
    let z = c.frame().z().as_vec();
    let [a, b] = <[End; 2]>::try_from(ends.values().copied().collect::<Vec<_>>()).ok()?;
    let (top, bottom) = match (a.n.dot(z) > 0.0, b.n.dot(z) > 0.0) {
        (true, false) => (a, b),
        (false, true) => (b, a),
        _ => return None,
    };
    let rise = |end: End| {
        let nz = end.n.dot(z);
        let tilt = (end.n - z * nz) * (1.0 / nz);
        (end.n.dot(end.moved.origin() - o) / nz, tilt)
    };
    let ((h_top, s_top), (h_bot, s_bot)) = (rise(top), rise(bottom));
    let spread = cr * (s_top - s_bot).length();
    let (nt, nb) = (top.n.dot(z).abs(), bottom.n.dot(z).abs());
    let least = (h_top - h_bot - spread) * nt.min(nb);
    let most = (h_top - h_bot + spread) * nt.max(nb);
    (!least.is_nan() && !most.is_nan()).then_some(Apart { least, most })
}

/// How far apart a band cavity's rims stand ([`apart`]), read by
/// [`cavity_gone`](super::cavity_gone) and [`cavity`]'s guard.
#[derive(Clone, Copy, Debug)]
pub(super) struct Apart {
    /// At least: the least gap along a generator times the lesser `|n . z|` of the ends, so
    /// each rim stands at least this far from the other's plane (the true distance where the
    /// planes are parallel; shell-cavity-review-1 F1: the gap along a generator alone
    /// overstates it beside a slanted end). Negative where the moved planes cross inside the
    /// cylinder. From the zone on the band is written.
    pub(super) least: f64,
    /// At most: the greatest gap along a generator times the greater `|n . z|`, so on no
    /// generator does a rim stand further than this from the other's plane. Under the zone
    /// the cavity is thinner than the zone between its ends along every generator, and gone
    /// (the 12-12 sub-resolution ruling); a wedge under the zone only at its thinnest
    /// generator keeps a part past the zone, and is refused naming the room (PF3398 fix
    /// round; building that part is row PF3889).
    pub(super) most: f64,
}

/// [`apart`] for the cavity of the rod `body` (its wall faces `walls` on `c`) shelled by the
/// wall `w`, read by [`cavity_gone`](super::cavity_gone) to tell a band cavity that stays from
/// one thinner than the zone between its ends.
pub(super) fn rims_apart(
    body: &Brep,
    walls: &[FaceId],
    c: &Cylinder,
    opened: &BTreeSet<FaceId>,
    w: f64,
) -> Option<Apart> {
    apart(&end_planes(body, walls, opened, w)?, c, c.radius().mm() - w)
}

/// The rim of the cavity on `end`'s moved plane, once round from `q0`: the plane's section of the cylinder of radius `cr` about the axis `o`, `z`, a
/// circle where the plane is square to the axis, else the ellipse of semi-axes `cr / |n . z|`
/// (up the slope) and `cr`; run about the axis the way the old rim ran (`ccw` about `z`).
fn rim(
    end: &End,
    o: Point3,
    z: Vec3,
    cr: f64,
    ccw: bool,
    c: &Cylinder,
    q0: Point3,
) -> Option<EdgeShape> {
    let n = end.n;
    let nz = n.dot(z);
    let centre = o + z * (n.dot(end.moved.origin() - o) / nz);
    // the curve's normal: its counter-clockwise turn runs about `z` the old rim's way
    let normal = if (nz > 0.0) == ccw { n } else { -n };
    let square = scx_num::predicates::cross_is_zero(Point3::ORIGIN, Point3::new(n.x, n.y, n.z), z);
    let (curve, frame, semi) = if square {
        let frame = Frame::new(centre, normal, c.frame().x().as_vec())?;
        let circle = Circle::new(frame, Length::from_mm(cr), Sense::Forward).ok()?;
        (Curve::Circle(circle), frame, [cr, cr])
    } else {
        let up = (z - n * nz).normalized()?;
        let frame = Frame::new(centre, normal, up.as_vec())?;
        let a = cr / nz.abs();
        let ellipse = Ellipse::new(
            frame,
            Length::from_mm(a),
            Length::from_mm(cr),
            Sense::Forward,
        )
        .ok()?;
        (Curve::Ellipse(ellipse), frame, [a, cr])
    };
    let (fx, fy) = (frame.x().as_vec(), frame.y().as_vec());
    let d = q0 - centre;
    let t0 = fmath::atan2(d.dot(fy) / semi[1], d.dot(fx) / semi[0]);
    Some(EdgeShape::Curve {
        curve,
        interval: Extent1d::new(t0, t0 + core::f64::consts::TAU)?,
    })
}
