// Written for solidcorex. Apache-2.0.
//! A convex polyhedron grown with round joins, made piece by piece.
//!
//! Everything within `d` of a convex polyhedron is bounded by one piece for each of its faces,
//! edges and corners (Steiner): the face moved out by `d`, the cylinder of radius `d` about the
//! edge between the two moved faces, and the ball of radius `d` about the corner between the
//! cylinders there. All are trimmed by the same points and curves: a corner `v` of a face with
//! outward normal `n` goes to `v + d n`, an edge to its copy on each of its two faces, and at
//! each end of an edge the arc about the corner joins the two copies. So the ball's trims are
//! one arc for each edge of the corner, however many edges meet there.
//!
//! This is the pin's own construction (`offset_geometry_creation.rs`: `edge_offset`, and
//! `vertex_offset_with_backend`, whose cap is trimmed by the corner's three arcs, or four since
//! #33153). The other route of [`crate::round`] rolls the ball on the extended join, which needs
//! the moved faces of a corner to meet in one point. Moved planes of a corner of four or more
//! faces in general do not: the extended join has a short edge there that the body has not, and
//! no tube belongs on it. The route is chosen from the body before anything is built
//! ([`convex`]).

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, FaceSide, Origin, ShellId,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use crate::error::{OffsetDefect, OffsetError};
use crate::join::Offset;

/// A face of the polyhedron: its outward unit normal, and its edges in loop order, each with
/// the corners the loop runs it from and to.
struct Side {
    out: Vec3,
    /// The shells outside and inside the solid.
    shells: [ShellId; 2],
    ring: Vec<(EdgeId, VertexId, VertexId)>,
}

/// An edge: its two faces, and the corners it runs from and to, the first face's material on
/// its left seen from outside.
struct Ridge {
    faces: [FaceId; 2],
    ends: [VertexId; 2],
}

/// A corner: its faces in turn, each with the edge to the next one, and its ball.
struct Corner {
    around: Vec<(FaceId, EdgeId)>,
    ball: Surface,
}

/// The body as a convex polyhedron grown by `d`.
pub(crate) struct Convex {
    d: f64,
    sides: BTreeMap<FaceId, Side>,
    edges: BTreeMap<EdgeId, Ridge>,
    corners: BTreeMap<VertexId, Corner>,
}

/// What [`convex`] read: the plan, if the body and the ask have one, and the work it took.
pub(crate) struct Reading {
    pub(crate) plan: Option<Convex>,
    pub(crate) work: u64,
}

/// `body` as a convex polyhedron that `asks` grows by one distance; no plan for any other body
/// or ask, one whose rounds are under the smallest round, one with a turn across an edge too
/// slight for an arc longer than the resolution, and one whose corners stand so far off their
/// faces that an arc would leave its cylinder ([`ridge`]).
///
/// **Convex** is proved edge by edge. The shell is closed and is one sphere (Euler's count, and
/// each corner's faces are one cycle), and across every edge the material turns by less than a
/// half ([`ridge`]). At a corner that makes the faces cut a small sphere in a simple polygon
/// with every angle under a half turn, so in a convex one: the body is convex about every point
/// of its boundary, and a closed connected set that is so is convex (Tietze and Nakajima). A
/// sign not certain is no proof.
///
/// # Errors
///
/// [`OffsetError::Stopped`].
pub(crate) fn convex(
    body: &Brep,
    asks: &[(FaceId, Length)],
    stop: &Stop,
) -> Result<Reading, OffsetError> {
    let mut work = 0;
    let plan = read(body, asks, &mut work, stop)?;
    Ok(Reading { plan, work })
}

fn read(
    body: &Brep,
    asks: &[(FaceId, Length)],
    work: &mut u64,
    stop: &Stop,
) -> Result<Option<Convex>, OffsetError> {
    let res = body.resolution();
    if body.regions().len() != 2
        || body.shells().len() != 2
        || body.vertices().len() + body.faces().len() != body.edges().len() + 2
    {
        return Ok(None);
    }
    // Every face, each once: anything else is the general join's to answer, or to refuse.
    *work += asks.len() as u64;
    let Some(d) = crate::by_shell::one_distance(body, asks).map(Length::mm) else {
        return Ok(None);
    };
    if d <= 0.0 || !scx_blend::radius_supported(d, res.zone().mm()) {
        return Ok(None);
    }
    let mut sides = BTreeMap::new();
    // Each edge's faces, with the corners the face's loop runs it from and to,
    // counter-clockwise from outside.
    let mut uses: BTreeMap<EdgeId, Vec<(FaceId, [VertexId; 2])>> = BTreeMap::new();
    // The edges a face's loop leaves and reaches a corner by.
    let mut at: BTreeMap<(FaceId, VertexId), [Option<EdgeId>; 2]> = BTreeMap::new();
    // Each corner's first face and how many it has.
    let mut met: BTreeMap<VertexId, (FaceId, usize)> = BTreeMap::new();
    for face in body.faces() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let Surface::Plane(p) = face.surface() else {
            return Ok(None);
        };
        let front = face.shell(FaceSide::Front);
        let back = face.shell(FaceSide::Back);
        let z = p.frame().z().as_vec();
        let (out, shells, along) = match (front.region().is_solid(), back.region().is_solid()) {
            (false, true) => (z, [front.id(), back.id()], true),
            (true, false) => (-z, [back.id(), front.id()], false),
            _ => return Ok(None),
        };
        let mut loops = face.loops();
        let (Some(only), None) = (loops.next(), loops.next()) else {
            return Ok(None);
        };
        let mut ring = Vec::new();
        for u in only.uses() {
            *work += 1;
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = u.edge().shape()
            else {
                return Ok(None);
            };
            // The corner stands on the plane as far as the body's geometry is told apart.
            let off = (u.start().point() - p.frame().origin()).dot(out);
            if off.is_nan() || off.abs() > res.approx().mm() {
                return Ok(None);
            }
            let (e, v, w) = (u.edge().id(), u.start().id(), u.end().id());
            // The loop runs counter-clockwise about its surface's normal.
            let run = if along { [v, w] } else { [w, v] };
            uses.entry(e).or_default().push((face.id(), run));
            for (corner, way) in [(v, 0), (w, 1)] {
                let slot = at.entry((face.id(), corner)).or_default();
                if let Some(s) = slot.get_mut(way)
                    && s.replace(e).is_some()
                {
                    return Ok(None);
                }
            }
            met.entry(v).or_insert_with(|| (face.id(), 0)).1 += 1;
            ring.push((e, v, w));
        }
        sides.insert(face.id(), Side { out, shells, ring });
    }
    if met.len() != body.vertices().len() || uses.len() != body.edges().len() {
        return Ok(None);
    }
    let mut edges = BTreeMap::new();
    for (e, by) in uses {
        *work += 1;
        let &[(f, run), (g, back)] = by.as_slice() else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (sides.get(&f), sides.get(&g)) else {
            return Ok(None);
        };
        if back != [run[1], run[0]] || !ridge(body, run, [a.out, b.out], d) {
            return Ok(None);
        }
        edges.insert(
            e,
            Ridge {
                faces: [f, g],
                ends: run,
            },
        );
    }
    let mut corners = BTreeMap::new();
    for (&v, &(first, n)) in &met {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        // Across each edge to the next face, and there to the face's other edge at the corner.
        let mut around = Vec::with_capacity(n);
        let mut face = first;
        let mut e = at.get(&(first, v)).and_then(|s| s[0]);
        while let Some(by) = e {
            *work += 1;
            around.push((face, by));
            let Some(r) = edges.get(&by) else {
                return Ok(None);
            };
            let [f, g] = r.faces;
            face = if face == f { g } else { f };
            if face == first || around.len() == n {
                break;
            }
            e = at
                .get(&(face, v))
                .and_then(|&[x, y]| if x == Some(by) { y } else { x });
        }
        // Not one cycle of all its faces: two solids' corners in one point.
        if n < 3 || face != first || around.len() != n {
            return Ok(None);
        }
        let Some(centre) = body.vertex(v).map(scx_brep::Vertex::point) else {
            return Ok(None);
        };
        let feet: Vec<Vec3> = around
            .iter()
            .filter_map(|(f, _)| sides.get(f).map(|s| s.out * d))
            .collect();
        let Some(ball) = scx_blend::patch_sphere(centre, d, &feet) else {
            return Ok(None);
        };
        corners.insert(v, Corner { around, ball });
    }
    Ok(Some(Convex {
        d,
        sides,
        edges,
        corners,
    }))
}

/// Whether the material turns by less than a half across the edge its first face runs from
/// `run[0]` to `run[1]`, counter-clockwise from outside, `out` its two faces' outward normals;
/// and whether the pieces of radius `d` along it meet as built.
///
/// With `t` the edge's direction, the first face's material lies along `f x t`, and the second
/// face turns down from the first where `g . (f x t) < 0`, so where `t . (f x g) > 0`. The
/// planes' line is `+-(f x g)`, and the corners stand within the approximation tolerance of
/// both planes, so `t` is along that line one way or the other unless the edge is as short as
/// their distance off it: under half a cosine the way is not certain.
///
/// A corner off a face's plane tilts `t` out of it. The arc about a corner runs in the plane of
/// `f` and `g`, the cylinder about `t`: a direction `u` of the arc has
/// `|u . t| <= max(|f . t|, |g . t|) / cos(turn / 2) = s`, and its point is `d sqrt(1 - s^2)`
/// from the cylinder's axis or further, within `d s^2` of the cylinder. That must be within the
/// approximation tolerance. The faces' copies of the edge run along `t`, as near.
fn ridge(body: &Brep, run: [VertexId; 2], [f, g]: [Vec3; 2], d: f64) -> bool {
    let res = body.resolution();
    let (Some(a), Some(b)) = (body.vertex(run[0]), body.vertex(run[1])) else {
        return false;
    };
    let turned = f.cross(g);
    let (Some(t), Some(line)) = ((b.point() - a.point()).normalized(), turned.normalized()) else {
        return false;
    };
    let t = t.as_vec();
    let turn = atan2(turned.length(), f.dot(g));
    let tilt = f.dot(t).abs().max(g.dot(t).abs()) / (0.5 * (f + g).length());
    turn > crate::round::SMOOTH
        && d * turn > res.zone().mm()
        && t.dot(line.as_vec()) > 0.5
        && d * tilt * tilt <= res.approx().mm()
}

fn geometry() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn table(e: scx_brep::TableFull) -> OffsetError {
    OffsetError::Defect(OffsetDefect::Table(e))
}

/// An edge of the result between two of its vertices, `from` where its curve starts.
#[derive(Clone, Copy)]
struct Made {
    edge: EdgeId,
    from: VertexId,
}

impl Made {
    /// The edge run from the vertex `v`.
    fn run(self, v: VertexId) -> (EdgeId, Sense) {
        let sense = if self.from == v {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        (self.edge, sense)
    }
}

/// `body` grown as `plan` read it (module docs). The faces keep their ids; each cylinder comes
/// from its edge and each ball from its corner.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; a defect where a piece's geometry or the draft does not finish.
pub(crate) fn grown(
    body: &Brep,
    plan: &Convex,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    let d = plan.d;
    let radius = Length::from_mm(d);
    let mut draft = body.edit();
    let point = |v: VertexId| {
        body.vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(geometry)
    };
    // Each corner of each face, moved with it.
    let mut feet: BTreeMap<(FaceId, VertexId), (VertexId, Point3)> = BTreeMap::new();
    for (&f, side) in &plan.sides {
        for &(_, v, _) in &side.ring {
            let p = point(v)? + side.out * d;
            let id = draft.add_vertex(VertexRecord::new(p)).map_err(table)?;
            feet.insert((f, v), (id, p));
        }
    }
    let foot = |f: FaceId, v: VertexId| feet.get(&(f, v)).copied().ok_or_else(geometry);
    // Each edge's copy on each of its faces.
    let mut lines: BTreeMap<(EdgeId, FaceId), Made> = BTreeMap::new();
    for (&f, side) in &plan.sides {
        for &(e, v, w) in &side.ring {
            let ((a, p), (b, q)) = (foot(f, v)?, foot(f, w)?);
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).map_err(|_| geometry())?),
                interval: Extent1d::new(0.0, 1.0).ok_or_else(geometry)?,
            };
            let edge = draft
                .add_edge(EdgeGeom::new(shape, [a, b]))
                .map_err(table)?;
            lines.insert((e, f), Made { edge, from: a });
        }
    }
    let line = |e: EdgeId, f: FaceId| lines.get(&(e, f)).copied().ok_or_else(geometry);
    // The faces, moved.
    for (&f, side) in &plan.sides {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let Some(Surface::Plane(p)) = body.face(f).map(scx_brep::Face::surface) else {
            return Err(geometry());
        };
        let fr = p.frame();
        let moved =
            Frame::new(fr.origin() + side.out * d, *fr.z(), *fr.x()).ok_or_else(geometry)?;
        let surface = Surface::Plane(Plane::new(moved));
        let mut ring = Vec::with_capacity(side.ring.len());
        for &(e, v, _) in &side.ring {
            ring.push(line(e, f)?.run(foot(f, v)?.0));
        }
        let loops = draft
            .exact_loops(&surface, &[ring], cx.doc)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
        draft
            .edit_face(f, |rec| {
                rec.surface = surface;
                rec.loops = loops;
            })
            .ok_or_else(geometry)?;
    }
    // The cylinders, and the arcs about the corners that end them.
    let mut arcs: BTreeMap<(EdgeId, VertexId), Made> = BTreeMap::new();
    for (&e, ridge) in &plan.edges {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let ([f, g], [a, b]) = (ridge.faces, ridge.ends);
        let side = plan.sides.get(&f).ok_or_else(geometry)?;
        let other = plan.sides.get(&g).ok_or_else(geometry)?;
        for v in [a, b] {
            let ((from, p), (to, q)) = (foot(f, v)?, foot(g, v)?);
            let curve = arc(point(v)?, p, q, radius)?;
            let edge = draft
                .add_edge(EdgeGeom::new(curve, [from, to]))
                .map_err(table)?;
            arcs.insert((e, v), Made { edge, from });
        }
        // Along `out x other`, the turn from `f` to `g` is counter-clockwise from outside when
        // the line on `f` runs against it.
        let (pa, pb) = (point(a)?, point(b)?);
        let turn = side.out.cross(other.out);
        let (v, w) = if (pb - pa).dot(turn) > 0.0 {
            (a, b)
        } else {
            (b, a)
        };
        let axis = (pb - pa) * if v == a { 1.0 } else { -1.0 };
        let frame = Frame::new(pa, axis, side.out).ok_or_else(geometry)?;
        let surface = Surface::Cylinder(
            Cylinder::new(frame, radius, Sense::Forward).map_err(|_| geometry())?,
        );
        let end = |v: VertexId| arcs.get(&(e, v)).copied().ok_or_else(geometry);
        // The turn about the axis at its start, along it on `g`, back at its end, and home.
        let ring = vec![
            end(v)?.run(foot(f, v)?.0),
            line(e, g)?.run(foot(g, v)?.0),
            end(w)?.run(foot(g, w)?.0),
            line(e, f)?.run(foot(f, w)?.0),
        ];
        piece(&mut draft, surface, ring, side.shells, Origin::Edge(e), cx)?;
    }
    // The balls, each round the arcs of its corner's edges.
    let shells = plan.sides.values().next().ok_or_else(geometry)?.shells;
    for (&v, corner) in &plan.corners {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let centre = point(v)?;
        let mut out = Vec::with_capacity(corner.around.len());
        let mut ring = Vec::with_capacity(corner.around.len());
        for &(f, e) in &corner.around {
            let (id, foot) = foot(f, v)?;
            out.push(foot - centre);
            ring.push(arcs.get(&(e, v)).ok_or_else(geometry)?.run(id));
        }
        // Counter-clockwise from outside: about the middle of the feet the loop turns left.
        let middle = out.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, &w| s + w);
        let turned: f64 = out
            .iter()
            .zip(out.iter().cycle().skip(1))
            .map(|(p, q)| p.cross(*q).dot(middle))
            .sum();
        if turned < 0.0 {
            ring.reverse();
            for u in &mut ring {
                u.1 = u.1.reversed();
            }
        }
        piece(
            &mut draft,
            corner.ball.clone(),
            ring,
            shells,
            Origin::Vertex(v),
            cx,
        )?;
    }
    for &e in plan.edges.keys() {
        draft.remove_edge(e).ok_or_else(geometry)?;
    }
    for v in body.vertices().map(scx_brep::Vertex::id) {
        draft.remove_vertex(v).ok_or_else(geometry)?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // The pieces of a convex body lie on its parallel surface, which never meets itself, so
    // nothing is left for the join's gate to find.
    let work = (plan.sides.len() + plan.edges.len() + plan.corners.len()) as u64;
    Ok(Done::new(made, changes, Report::empty(work)))
}

/// The arc about `centre` from `p` to `q`, the short way.
fn arc(centre: Point3, p: Point3, q: Point3, r: Length) -> Result<EdgeShape, OffsetError> {
    let (x, y) = (p - centre, q - centre);
    let normal = x.cross(y);
    let frame = Frame::new(centre, normal, x).ok_or_else(geometry)?;
    let turn = atan2(normal.length(), x.dot(y));
    Ok(EdgeShape::Curve {
        curve: Curve::Circle(Circle::new(frame, r, Sense::Forward).map_err(|_| geometry())?),
        interval: Extent1d::new(0.0, turn).ok_or_else(geometry)?,
    })
}

/// A new face on `surface`, its normal outward, round `ring`.
fn piece(
    draft: &mut Draft,
    surface: Surface,
    ring: Vec<(EdgeId, Sense)>,
    shells: [ShellId; 2],
    from: Origin,
    cx: &Cx<'_>,
) -> Result<(), OffsetError> {
    let loops = draft
        .exact_loops(&surface, &[ring], cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
    let face = draft
        .add_face(FaceRecord::new(surface, shells, loops))
        .map_err(table)?;
    draft
        .derive(face, from)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Lineage(e)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    fn planned(points: &[[f64; 3]], rings: &[Vec<usize>], d: f64) -> bool {
        let doc = Document::default();
        let points: Vec<Point3> = points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        let b = scx_make::polyhedron(&points, rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
        convex(&b, &asks, &Stop::new()).unwrap().plan.is_some()
    }

    fn box_rings() -> Vec<Vec<usize>> {
        vec![
            vec![3, 2, 1, 0],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ]
    }

    /// A box of side `a`, one top corner `up` higher: the top's corners stand `up / 4` off it.
    fn lifted(a: f64, up: f64) -> Vec<[f64; 3]> {
        vec![
            [0.0, 0.0, 0.0],
            [a, 0.0, 0.0],
            [a, a, 0.0],
            [0.0, a, 0.0],
            [0.0, 0.0, a],
            [a, 0.0, a],
            [a, a, a + up],
            [0.0, a, a],
        ]
    }

    #[test]
    fn a_box_has_a_plan_and_a_block_on_a_plate_none_in_any_face_order() {
        assert!(planned(&lifted(10.0, 0.0), &box_rings(), 1.0));
        assert!(!planned(&lifted(10.0, 0.0), &box_rings(), -1.0));
        let points = [
            [-1.0, -1.0, -2.0],
            [10.0, -1.0, -2.0],
            [10.0, 10.0, -2.0],
            [-1.0, 10.0, -2.0],
            [-1.0, -1.0, 0.0],
            [10.0, -1.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [-1.0, 10.0, 0.0],
            [0.0, 0.0, 2.0],
            [10.0, 0.0, 2.0],
            [10.0, 10.0, 2.0],
            [0.0, 10.0, 2.0],
        ];
        let mut rings = vec![
            vec![3, 2, 1, 0],
            vec![10, 11, 12, 13],
            vec![0, 1, 5, 4],
            vec![3, 0, 4, 9],
            vec![1, 2, 12, 11, 6, 5],
            vec![2, 3, 9, 8, 13, 12],
            vec![7, 6, 11, 10],
            vec![8, 7, 10, 13],
            vec![4, 5, 6, 7, 8, 9],
        ];
        for _ in 0..rings.len() {
            assert!(!planned(&points, &rings, 0.05));
            rings.reverse();
            assert!(!planned(&points, &rings, 0.05));
            rings.reverse();
            rings.rotate_left(1);
        }
    }

    /// A top whose corners stand 2e-6 off its plane, along edges of 0.02: the edges lean
    /// 2e-4 out of the top, so an arc of radius `d` leaves its cylinder by up to 8e-8 `d`,
    /// under the approximation tolerance of 5e-6 at 1 and over it at 100.
    #[test]
    fn corners_off_their_face_have_a_plan_only_while_the_arcs_meet_the_cylinders() {
        let points = lifted(0.02, 8.0e-6);
        assert!(planned(&points, &box_rings(), 1.0));
        assert!(!planned(&points, &box_rings(), 100.0));
        assert!(planned(&lifted(0.02, 0.0), &box_rings(), 100.0));
    }

    #[test]
    fn a_stopped_reading_says_so() {
        let doc = Document::default();
        let points: Vec<Point3> = lifted(1.0, 0.0)
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect();
        let b = scx_make::polyhedron(&points, &box_rings(), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(1.0))).collect();
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            convex(&b, &asks, &stop),
            Err(OffsetError::Stopped)
        ));
    }
}
