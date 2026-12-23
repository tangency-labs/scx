// Written for solidcorex. Apache-2.0.
//! The ball about a cone's apex (the pin's `do_extended_offset` vertex caps, fork WR-531,
//! tangency-labs/smlib@d5dadaa; test `wr_531_shell_drilled_hole_tip`).
//!
//! **The event.** A vertex where one face closes on itself to a point (a cone's apex: the tip
//! of a drilled hole, a pointed cone's top) has no edges whose offsets could meet there. Where
//! the offset moves the cone away from its axis, the face's offset ends short of the moved
//! apex: on the circle that the old apex's normals sweep out, its points at the distance from
//! the old apex. The offset of the point is the ball about it through that circle, as the
//! pin's unextended offset builds it (`build_offset_of_vertex`: a strut vertex with one arc to
//! blend). The extended join extends edges, and a point has none: its offset is the ball, the
//! true offset of the point, tangent to the moved cone along the circle.
//!
//! **Where.** A solid offset (the shell, the sheet offset) caps; moving faces (the pin's local
//! operation, [`offset_faces`](crate::offset_faces)) does not: it moves faces onto new
//! surfaces, with no offset distance about a point to cap. A cone moved toward its axis has
//! its moved apex nearer than the distance, inside the ball: nothing to cap (the old apex's
//! foot on the moved cone is its apex, `Cone::closest`).
//!
//! **How.** The moved cone's face is cut by the plane of the circle ([`scx_boolean::split_faces`]),
//! and the piece holding the apex is put on the ball: its seam becomes the ball's meridian
//! from the circle to the pole, its apex the ball's pole beyond the old apex. Exact: the
//! circle is the cone's parallel at the old apex's foot, the ball's centre the old apex. A
//! circle that does not lie inside the face (a cone shorter than the cap) is not built and
//! refuses as a change of topology.

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, FaceId, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Closest, Cone, Plane, Sphere, Surface};

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};
use crate::join::{Join, Offset};

/// A cone apex of the source to cap: the face, its vertex and the ask.
#[derive(Debug, Clone, Copy)]
struct Apex {
    face: FaceId,
    vertex: VertexId,
    distance: f64,
}

/// `made`, the offset of `body` by `asks` joined by `join`, with each cone apex the offset
/// moves away from its axis capped by the ball about it (module docs). Only
/// [`Join::Extend`] caps: the rounded join balls the apex itself.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the cone where the cap's circle does not lie
/// inside its moved face; [`OffsetError::Boolean`] for the cut refused; a defect where the
/// draft does not finish.
pub(crate) fn capped(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    made: Done<Offset>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if join != Join::Extend {
        return Ok(made);
    }
    // perf: one scan of the asked cone faces' uses per call (linear); per apex capped, one
    // `split_faces` and one draft over the result (added work the sharp tip did not do).
    let apexes = apexes(body, asks);
    let mut made = made;
    for a in apexes {
        made = cap(body, a, made, cx)?;
    }
    Ok(made)
}

/// Whether [`capped`] caps any apex of `body` for `asks` and `join` (else it gives the offset
/// back as it is).
pub(crate) fn caps(body: &Brep, asks: &[(FaceId, Length)], join: Join) -> bool {
    join == Join::Extend && !apexes(body, asks).is_empty()
}

/// The cone apexes of `body` whose face is asked: a vertex whose every edge is a seam or a
/// collapsed edge of one cone face (a lone point of it).
fn apexes(body: &Brep, asks: &[(FaceId, Length)]) -> Vec<Apex> {
    let mut found = Vec::new();
    for &(g, d) in asks {
        let Some(face) = body.face(g) else { continue };
        if !matches!(face.surface(), Surface::Cone(_)) {
            continue;
        }
        let mut seen: Vec<VertexId> = Vec::new();
        for u in face.uses() {
            let v = u.start();
            if seen.contains(&v.id()) {
                continue;
            }
            seen.push(v.id());
            // Every edge here is a collapsed edge or a seam of `g` alone (its fins all `g`'s,
            // two of them on a curve).
            let lone = v.edges().all(|e| {
                let mut fins = e.fins();
                let n = fins.len();
                fins.all(|f| f.face == g) && (n >= 2 || matches!(e.shape(), EdgeShape::Collapsed))
            });
            if lone {
                found.push(Apex {
                    face: g,
                    vertex: v.id(),
                    distance: d.mm(),
                });
            }
        }
    }
    found
}

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// `made` with apex `a` capped, or as it is where the moved apex lies within the ball.
fn cap(
    body: &Brep,
    a: Apex,
    made: Done<Offset>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let old = body.vertex(a.vertex).ok_or_else(defect)?.point();
    let Some(Surface::Cone(moved)) = made.body.face(a.face).map(|f| f.surface().clone()) else {
        return Ok(made);
    };
    let zone = body.resolution().zone().mm();
    // The old apex's foot on the moved cone: a circle of feet on the face's nappe where the
    // cone moved away from its axis, its apex where it moved toward it.
    let Closest::AlongU { v, distance } = moved.closest(old) else {
        return Ok(made);
    };
    let rho = moved.radius().mm() + moved.slope() * v;
    if rho <= zone {
        return Ok(made);
    }
    let d = a.distance.abs();
    if (distance - d).abs() > zone {
        return Err(defect());
    }
    let frame = *moved.frame();
    let axis = frame.z();
    let centre = frame.origin() + axis * v;
    // The circle must lie inside the face: every other vertex of it farther from the apex.
    let face = made.body.face(a.face).ok_or_else(defect)?;
    let apex_side = (made.body.vertex(a.vertex).ok_or_else(defect)?.point() - centre).dot(*axis);
    let past = face.uses().all(|u| {
        let p = u.start().point();
        u.start().id() == a.vertex || (p - centre).dot(*axis) * apex_side < -zone
    });
    if !past {
        return Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: vec![a.face],
                cause: None,
            },
        ));
    }
    let plane = Surface::Plane(Plane::new(
        Frame::new(centre, *axis, *frame.x()).ok_or_else(defect)?,
    ));
    let split = split_faces(&made.body, &[a.face], &[Tool::Surface(&plane)], cx)
        .map_err(OffsetError::Boolean)?;
    let ball = ball_on(&split.body, a, old, d, &moved)?;
    let mut draft = split.body.edit();
    put_on_ball(&mut draft, &split.body, a.vertex, ball, old, d, cx)?;
    let (capped, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    let changes =
        made.changes
            .then(split.changes, &split.body, |o| o)
            .then(changes, &capped, |o| o);
    // The offset's and the split's reports stand in the capped result's (row `PF3482`).
    let report = made.report.then(split.report.kind());
    Ok(Done::new(capped, changes, report))
}

/// The piece of the cut cone that holds the apex, and the ball it goes on: about the old
/// apex `old`, of radius `d`, its north pole toward the moved apex, `u = 0` on the piece's
/// seam, facing as the moved cone does.
fn ball_on(
    body: &Brep,
    a: Apex,
    old: Point3,
    d: f64,
    moved: &Cone,
) -> Result<(FaceId, Sphere), OffsetError> {
    let piece = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cone(_)) && f.uses().any(|u| u.start().id() == a.vertex)
        })
        .ok_or_else(defect)?;
    let tip = body.vertex(a.vertex).ok_or_else(defect)?.point();
    // The seam's end on the circle: the end of a seam use of the piece that is not the apex.
    let on_circle = piece
        .uses()
        .filter(|u| matches!(u.edge().shape(), EdgeShape::Curve { .. }))
        .find_map(|u| {
            let (s, e) = (u.start(), u.end());
            if s.id() == a.vertex {
                Some(e.point())
            } else if e.id() == a.vertex {
                Some(s.point())
            } else {
                None
            }
        })
        .ok_or_else(defect)?;
    let up = (tip - old).normalized().ok_or_else(defect)?;
    let frame = Frame::new(old, *up, on_circle - old).ok_or_else(defect)?;
    // The moved cone's normal at the circle against the ball's outward normal there.
    let uv = match moved.closest(on_circle) {
        Closest::One(f) => f.at,
        _ => return Err(defect()),
    };
    let n = moved.normal(uv).ok_or_else(defect)?;
    let sense = if n.dot(on_circle - old) > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let ball = Sphere::new(frame, Length::from_mm(d), sense).map_err(|_| defect())?;
    Ok((piece.id(), ball))
}

/// Puts the piece on the ball (module docs): its surface, its apex at the ball's pole, each
/// straight seam from the circle to the apex the ball's meridian, and its pcurves.
fn put_on_ball(
    draft: &mut scx_brep::Draft,
    body: &Brep,
    apex: VertexId,
    (piece, ball): (FaceId, Sphere),
    old: Point3,
    d: f64,
    cx: &Cx<'_>,
) -> Result<(), OffsetError> {
    let pole = old + *ball.frame().z() * d;
    let seams: Vec<scx_brep::EdgeId> = body
        .face(piece)
        .ok_or_else(defect)?
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }) && e.ends().contains(&apex))
        .map(scx_brep::Edge::id)
        .collect();
    for e in seams {
        let ends = body.edge(e).ok_or_else(defect)?.ends();
        let at = |v: VertexId| -> Result<Point3, OffsetError> {
            if v == apex {
                Ok(pole)
            } else {
                Ok(body.vertex(v).ok_or_else(defect)?.point())
            }
        };
        let (s, t) = (at(ends[0])?, at(ends[1])?);
        let (x, y) = (s - old, t - old);
        let normal = x.cross(y);
        let frame = Frame::new(old, normal, x).ok_or_else(defect)?;
        let turn = scx_num::fmath::atan2(normal.length(), x.dot(y));
        let arc = Circle::new(frame, Length::from_mm(d), Sense::Forward).map_err(|_| defect())?;
        let rec = draft.edge_mut(e).ok_or_else(defect)?;
        rec.shape = EdgeShape::Curve {
            curve: Curve::Circle(arc),
            interval: Extent1d::new(0.0, turn).ok_or_else(defect)?,
        };
        scx_brep::op::rewrite(&mut rec.accuracy, None);
    }
    let v = draft.vertex_mut(apex).ok_or_else(defect)?;
    v.point = pole;
    scx_brep::op::rewrite(&mut v.accuracy, None);
    draft.face_mut(piece).ok_or_else(defect)?.surface = Surface::Sphere(ball);
    draft
        .write_pcurves(piece, cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))
}
