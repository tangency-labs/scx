// Written for solidcorex. Apache-2.0.
//! The sweep of a body's own faces, edges and vertices, each one dimension higher, kept in
//! the body (the pin's `non_manifold_sweep` and `non_manifold_rotational_sweep`,
//! `SmApiNonManifoldSweep` and `SmApiNonManifoldRotationalSweep`).
//!
//! Each selected entity sweeps a piece of its own, built exactly:
//!
//! - **A face** sweeps a solid. Under a slide it is the oblique prism of a planar face (the
//!   [`sweep_solid`](crate::sweep_solid) planar route's prism), and for a face on a
//!   cylinder, a cone or a sphere that the slide carries across itself one way, the solid
//!   between the face and its slid copy walled by its edges' slid surfaces (`moved_piece`,
//!   [`slid_across`]); for such a face the slide carries across itself both ways, the face
//!   is cut on its characteristic (where `n . v` changes sign) and each way's pieces sweep
//!   such a solid, which overlap and are kept as cells (`cut_pieces`; built where every wall
//!   is a plane or a cylinder); under a turn it is the
//!   revolve of the face's region about the axis where the axis lies in the face's plane,
//!   and otherwise the solid between the face and its turned copy walled by its edges'
//!   surfaces of revolution, where the turn crosses the plane one way over the whole face
//!   and is short of a whole turn (its walls proved apart by construction, `moved_piece`);
//!   where it crosses one way on one part and the other way on another, the face is cut on
//!   the plane through the axis where the way changes and each way's pieces sweep such a
//!   solid, kept as overlapping cells (`cut_pieces`; not where the axis meets the face).
//! - **An edge** sweeps a face between the edge and its moved copy, bounded by the edge
//!   itself, the paths of its ends and the moved copy. Under a slide it is a plane for a line
//!   and a cylinder for a circle slid along its axis, and the exact extrusion of another curve
//!   proved, seen along the slide, regular and meeting itself nowhere (one way across its
//!   chord, a convex chain of conic arcs turning once, a whole circle among them, or a chain
//!   of spans each regular and parted from the others); under a turn, for a line or a circular
//!   arc in a plane through the axis, the analytic surface of revolution (a plane, cylinder
//!   or cone, a sphere or torus). A whole turn's copy is the edge itself, its seam; an end
//!   on the axis is a pole.
//! - **A vertex** sweeps an edge: the segment of the slide, or the arc of the turn, from the
//!   vertex itself. Each vertex sweeps once: the edges at it share its path, and a selected
//!   face's edges and vertices sweep with the face (as the pin's topology sweep does).
//!
//! The body and the faces' solids are kept together as one cellular body
//! ([`merge`](scx_boolean::merge)): every cell in some operand is solid and the faces between
//! two cells all stay (the wall where a face's solid meets the body). The edges' faces and
//! the vertices' edges are then written onto that body, on the body's own edge or vertex
//! and in the shell of the outside round it, as the pin's topology sweep writes them
//! (without its merge: what they cross is not cut). The body's own entities keep their
//! identity in the changes; the pieces' are new.
//!
//! **Refused, as the pin refuses them** (not upstream): a planar face of a solid slid into
//! its body ([`SweepSolidRefusal::IntoBody`]), an edge between two planar faces of a solid
//! slid into the body or along one of them ([`SweepSolidRefusal::OntoBody`]), and a face
//! that stays in its own plane ([`SweepSolidRefusal::InItsPlane`]: the pin refuses it under
//! a turn and its sweep builds nothing under a slide). The pin sweeps the whole B-rep when
//! nothing is selected; here that is [`SweepSolidRefusal::NothingSelected`], the whole
//! body's sweep being [`sweep_solid`](crate::sweep_solid). An edge that meets the turn's
//! axis past its ends is refused, as the pin's `RotOnCurve`
//! ([`SweepSolidRefusal::MeetsAxis`]). An edge slid other than as a line or a circle along
//! its axis, an edge turned whose surface of revolution is not proved sound
//! ([`SweepSolidUnsupported::TurnedEdge`]), a face turned about an axis off its plane by a
//! whole turn or that the axis meets, a curved face turned, and a curved face slid
//! that is not proved to cross one way and either has no characteristic (a cylinder slid
//! along its axis) or would need a wall other than a plane or a cylinder once cut, are not
//! built yet, by name.

use core::f64::consts::TAU;
use scx_boolean::{Faces, Membership, NoItems, Rule, Tool, merge, order_fins, split_faces};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, Entity, Face, FaceId, FaceRecord, FaceSide,
    Operand, RegionId, ShellId, ShellRecord, UvSide, VertexId, VertexRecord,
};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Cone, Cylinder, Plane, Procedural, ProceduralError, Revolution, Sphere, Surface, SurfaceError,
    Torus,
};

mod conic_spans;
mod meridian;
mod one_way;

use conic_spans::ConicSpans;
use one_way::{Flat, Spline, Work, clear_of_turn_axis, one_way};

use crate::MakeError;
use crate::revolve::{Turn, revolve};
use crate::sweep_solid::{
    Motion, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, face_region, prism,
};

/// What [`sweep_selected`] sweeps: ids of the body's faces, edges and vertices.
#[derive(Debug, Clone, Copy, Default)]
pub struct Selection<'a> {
    /// Faces, each swept into a solid.
    pub faces: &'a [FaceId],
    /// Edges, each swept into a face.
    pub edges: &'a [EdgeId],
    /// Vertices, each swept into an edge.
    pub vertices: &'a [VertexId],
}

/// The slide or turn a selection is swept by, checked.
#[derive(Debug, Clone, Copy)]
enum Move {
    Slide(Vec3),
    Turn {
        origin: Point3,
        /// Unit.
        axis: Vec3,
        angle: f64,
    },
}

/// Sweeps `selection` of `body` by `motion`, each entity one dimension higher, and keeps the
/// pieces in the body as cells of their own (module docs). The changes are against `body`.
///
/// # Errors
///
/// - [`SweepSolidRefusal::NothingSelected`] for an empty selection,
///   [`SweepSolidRefusal::NotInBody`] for an id not in `body`.
/// - [`SweepSolidRefusal::Motion`] for a slide not finite or not longer than the
///   resolution, [`SweepSolidRefusal::Turn`] for a turn not finite or with a zero axis.
/// - [`SweepSolidUnsupported::SelectionMotion`] for a screw or a composed motion.
/// - For a face: [`SweepSolidRefusal::IntoBody`], [`SweepSolidRefusal::InItsPlane`],
///   [`SweepSolidUnsupported::Surface`] for one not planar,
///   [`SweepSolidUnsupported::OffMeridian`] for one turned about an axis outside its
///   plane by a whole turn, or crossed both ways by a turn whose axis meets it (or is not
///   proved to miss it) or whose pieces' ways no inner point decides (its edges then
///   refused as an edge's turn is),
///   [`SweepSolidUnsupported::Edge`] for an edge neither a line nor a circle, and
///   the prism's or the revolve's errors ([`SweepSolidError::Make`]).
/// - For an edge: [`SweepSolidRefusal::OntoBody`], [`SweepSolidRefusal::MeetsAxis`],
///   [`SweepSolidUnsupported::SlidEdge`] for one slid other than as a line, a circle along
///   its axis or a curve proved to run one way across the slide,
///   [`SweepSolidUnsupported::TurnedEdge`] for one turned other than as a line or arc in a
///   plane through the axis, a skew line, or a curve proved to turn into a surface meeting
///   each parallel once (an end on the axis a pole, left at an angle, square to the axis or
///   along it), its face's pcurves' errors
///   ([`SweepSolidError::Make`]), and [`SweepSolidError::Boolean`] where its face cannot be
///   ordered among the others at the edge (one that meets them there to second order).
/// - For a vertex: [`SweepSolidRefusal::OnAxis`].
/// - [`SweepSolidRefusal::TurnTooShort`] for a turn that carries a vertex of the selection off
///   the axis no farther than the resolution.
/// - The merge's errors ([`SweepSolidError::Boolean`]), and [`SweepSolidError::Finish`]
///   when the body with the edges' faces and the vertices' edges written does not finish.
pub fn sweep_selected(
    body: &Brep,
    selection: &Selection<'_>,
    motion: &Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, SweepSolidError> {
    let mark = cx.scratch.owed_mark();
    let (mut done, work) = settled(cx, |budget, cx| {
        selected(body, selection, motion, cx, budget)
    })?;
    done.report = done.report.plus_work(work);
    // a retry taken on the way (an edge read span by span, RD3) is recorded on the result
    done.settle(cx.scratch, mark);
    Ok(done)
}

/// Runs `f` on one budget for the proofs about all the walls it makes and counts what they
/// spent in `cx`'s scratch, on whichever way out; the work comes back beside the answer, for its
/// report.
pub(crate) fn settled<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<T, SweepSolidError>,
) -> Result<(T, u64), SweepSolidError> {
    let mut budget = cx.budget();
    let made = f(&mut budget, cx);
    let work = budget.used();
    cx.scratch.note_charged(work);
    if made.is_err() {
        cx.scratch.note_unreported(work);
    }
    Ok((made?, work))
}

/// [`sweep_selected`] before its work and the retries it took are recorded on its result.
fn selected(
    body: &Brep,
    selection: &Selection<'_>,
    motion: &Motion,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<NoItems>, SweepSolidError> {
    cx.stop.check().map_err(MakeError::from)?;
    if selection.faces.is_empty() && selection.edges.is_empty() && selection.vertices.is_empty() {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::NothingSelected));
    }
    let zone = cx.doc.resolution().zone();
    let step = checked(motion, zone)?;
    let missing = |entity| SweepSolidError::Refused(SweepSolidRefusal::NotInBody { entity });
    // Every check before any build: a refusal costs no piece.
    let mut faces = Vec::with_capacity(selection.faces.len());
    for &f in selection.faces {
        let face = body.face(f).ok_or_else(|| missing(Entity::Face(f)))?;
        let across = check_face(face, step, zone.mm(), cx, budget)?;
        faces.push((face, across));
    }
    // A selected face's edges and vertices sweep with it, in its solid (the pin sweeps each
    // once): selected again, they add nothing.
    let mut on_faces: (Vec<EdgeId>, Vec<VertexId>) = (Vec::new(), Vec::new());
    for (face, _) in &faces {
        for u in face.uses() {
            on_faces.0.push(u.edge().id());
            on_faces.1.push(u.start().id());
        }
    }
    let mut edges = Vec::with_capacity(selection.edges.len());
    for &e in selection.edges {
        body.edge(e).ok_or_else(|| missing(Entity::Edge(e)))?;
        if !on_faces.0.contains(&e) {
            edges.push((e, check_edge(body, e, step, cx, budget)?));
        }
    }
    let mut vertices = Vec::with_capacity(selection.vertices.len());
    for &v in selection.vertices {
        let p = body
            .vertex(v)
            .ok_or_else(|| missing(Entity::Vertex(v)))?
            .point();
        if let Move::Turn { origin, axis, .. } = step
            && off_axis(p, origin, axis) <= zone.mm()
        {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                vertex: v,
            }));
        }
        if !on_faces.1.contains(&v) {
            vertices.push(v);
        }
    }
    // The pin's `VertexSweepSame`: each vertex off the axis that the selection turns (a
    // face's, an edge's end, a selected one) must move farther than the resolution, or the
    // edge it sweeps is shorter than an edge may be and its turned copy lies on it
    // (`SweepTooShort`). A whole turn leaves them where they are.
    if let Move::Turn {
        origin,
        axis,
        angle,
    } = step
        && angle.abs() < TAU
    {
        let ends = edges
            .iter()
            .filter_map(|(e, _)| body.edge(*e))
            .flat_map(Edge::ends);
        let half = fmath::sin_cos(0.5 * angle).0.abs();
        for v in on_faces
            .1
            .iter()
            .copied()
            .chain(ends)
            .chain(vertices.iter().copied())
        {
            let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            let r = off_axis(p, origin, axis);
            let moved = 2.0 * r * half;
            if r > zone.mm() && moved <= zone.mm() {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::TurnTooShort {
                    vertex: v,
                    moved,
                }));
            }
        }
    }
    // The faces' solids, kept with the body as cells.
    let merged = if faces.is_empty() {
        None
    } else {
        let mut pieces: Vec<Brep> = Vec::with_capacity(faces.len());
        for (face, across) in faces {
            cx.stop.check().map_err(MakeError::from)?;
            pieces.extend(face_piece(body, face, step, across, cx, budget)?);
        }
        let mut operands: Vec<&Brep> = Vec::with_capacity(1 + pieces.len());
        operands.push(body);
        operands.extend(pieces.iter());
        let cells = merge(&operands, cx).map_err(SweepSolidError::Boolean)?;
        let in_some = |m: Membership| m != Membership::NONE;
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid: &in_some,
            faces: Faces::Where(&every),
        };
        Some(cells.select(&rule, cx).map_err(SweepSolidError::Boolean)?)
    };
    if edges.is_empty() && vertices.is_empty() {
        return merged.ok_or(SweepSolidError::Defect {
            why: "a selection of faces made no cells",
        });
    }
    // The edges' faces and the vertices' edges, written on the body (or on the cells, whose
    // changes keep the body's ids).
    let base = merged.as_ref().map_or(body, |d| &d.body);
    let mut draft = base.edit();
    let mut paths = Paths::new(step);
    for (e, sweep) in &edges {
        cx.stop.check().map_err(MakeError::from)?;
        attach_edge(base, &mut draft, &mut paths, *e, sweep, cx)?;
    }
    for &v in &vertices {
        attach_vertex(base, &mut draft, &mut paths, v, zone.mm())?;
    }
    let (out, written) = draft
        .finish(cx.doc)
        .map_err(|un| SweepSolidError::Finish(un.cause))?;
    Ok(match merged {
        Some(done) => {
            let changes = done.changes.then(written, &out, |o: Operand| o);
            Done::new(out, changes, done.report)
        }
        None => Done::new(out, written, Report::empty(0)),
    })
}

/// The motion as a slide or a turn, or why it is neither.
fn checked(motion: &Motion, zone: Length) -> Result<Move, SweepSolidError> {
    match *motion {
        Motion::Translate(v) => {
            if v.is_finite() && v.length() > zone.mm() {
                Ok(Move::Slide(v))
            } else {
                Err(SweepSolidError::Refused(SweepSolidRefusal::Motion {
                    vector: [v.x, v.y, v.z],
                    floor: zone,
                }))
            }
        }
        Motion::Turn {
            origin,
            axis,
            angle,
        } => {
            let refused = SweepSolidError::Refused(SweepSolidRefusal::Turn {
                origin: [origin.x, origin.y, origin.z],
                axis: [axis.x, axis.y, axis.z],
                angle,
            });
            if !(origin.is_finite() && angle.is_finite() && angle != 0.0) {
                return Err(refused);
            }
            let unit = axis.normalized().ok_or(refused)?;
            Ok(Move::Turn {
                origin,
                axis: unit.as_vec(),
                angle,
            })
        }
        _ => Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::SelectionMotion,
        )),
    }
}

/// `p`'s distance from the line through `origin` along the unit `axis`.
fn off_axis(p: Point3, origin: Point3, axis: Vec3) -> f64 {
    let d = p - origin;
    (d - axis * d.dot(axis)).length()
}

/// A planar face's plane normal, and its outward normal when it bounds a solid on one side
/// only.
fn normals(face: Face<'_>) -> Result<(Vec3, Option<Vec3>), SweepSolidError> {
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Surface { face: face.id() },
        ));
    };
    let n = plane.frame().z().as_vec();
    let solid = |side| face.shell(side).region().is_solid();
    let outward = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(n),
        (true, false) => Some(-n),
        _ => None,
    };
    Ok((n, outward))
}

/// How a curved face slid crosses itself ([`slid_across`]).
#[derive(Debug, Clone)]
enum Across {
    /// One way over the whole face: `+1` towards its front, `-1` away.
    Way(f64),
    /// Both ways: the face is cut on these surfaces, its characteristic under the slide
    /// (where `n . v` changes sign, `sweep_envelope`'s `characteristic`: one plane, or for
    /// a torus slid square to its axis a plane and a cylinder), and each piece crosses one
    /// way.
    Cut(Vec<Surface>),
}

/// The refusals of a face, before anything is built, and for a curved face slid how it
/// crosses itself ([`slid_across`]).
fn check_face(
    face: Face<'_>,
    step: Move,
    zone: f64,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Across>, SweepSolidError> {
    if let (Move::Slide(v), false) = (step, matches!(face.surface(), Surface::Plane(_))) {
        let across = slid_across(face, v, zone, cx)?;
        // A face cut on its characteristic sweeps pieces that overlap one another, so the
        // merge meets their walls with each other's faces: built where every wall is a plane,
        // a cylinder (a cylinder or cone slid square to its axis, a sphere's great circle
        // slid along its axis), or the extrusion of a cylinder's, cone's or sphere's own rim
        // circle slid aslant, which scx-ssi meets in closed form with that surface, its slid
        // copy and the other piece's extrusion of the same circle (PF2021; a cone's in two
        // plane conics, a sphere's in the circle and its mirror image). The merge does not yet meet another
        // procedural or NURBS wall with the other piece's faces, so those stay refused here,
        // before anything is built. The walls' kinds are read from the edges' curves first
        // ([`met_wall`]), so such a face refuses at the cost it did before the cut was built.
        if matches!(across, Across::Cut(_))
            && !face
                .uses()
                .all(|u| seam(face, u.edge().id()) || met_wall(face, u.edge(), v, zone))
        {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::CurvedSlide { face: face.id() },
            ));
        }
        for u in face.uses() {
            let pole = matches!(u.edge().shape(), EdgeShape::Collapsed);
            if !pole && !seam(face, u.edge().id()) {
                slid_wall(u.edge(), v, zone)?;
            }
        }
        return Ok(Some(across));
    }
    let (n, outward) = normals(face)?;
    let id = face.id();
    match step {
        Move::Slide(v) => {
            if let Some(out) = outward
                && v.dot(out) < -zone
            {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::IntoBody {
                    face: id,
                    depth: -v.dot(out),
                }));
            }
            let drift = v.dot(n).abs();
            if drift <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::InItsPlane {
                    face: id,
                    drift,
                }));
            }
        }
        Move::Turn {
            origin,
            axis,
            angle,
        } => {
            let (corners, reach, holds) = meridian(face, n, origin, axis, zone)?;
            // A turn moves a point at distance `r` by a vector square to the axis and at
            // most `2 r` long, whose part along `n` is at most `2 r |n x a|` (the pin's bound).
            let drift = 2.0 * reach * n.cross(axis).length();
            if drift <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::InItsPlane {
                    face: id,
                    drift,
                }));
            }
            if !holds {
                // Off the meridian: built short of a whole turn, where the turn crosses the
                // face's plane one way over the whole face ([`moved_piece`]), or else cut on
                // the plane through the axis where it changes way ([`straddled`]), with every
                // edge's surface of revolution.
                let off =
                    SweepSolidError::Unsupported(SweepSolidUnsupported::OffMeridian { face: id });
                if angle.abs() >= TAU {
                    return Err(off);
                }
                let cut = match transverse(&corners, n, origin, axis, zone) {
                    Some(_) => None,
                    None => Some(straddled(face, n, origin, axis, zone).ok_or(off)?),
                };
                for u in face.uses() {
                    wall(u.edge(), origin, axis, cx, budget)?;
                }
                return Ok(cut.map(|plane| Across::Cut(vec![plane])));
            }
        }
    }
    Ok(None)
}

/// A planar face's box corners, the farthest it reaches from the axis (distance to a line
/// is convex, so the box's corners bound it over the box), and whether its plane holds the
/// axis.
fn meridian(
    face: Face<'_>,
    n: Vec3,
    origin: Point3,
    axis: Vec3,
    zone: f64,
) -> Result<([Point3; 8], f64, bool), SweepSolidError> {
    let corners = face
        .bounding_box()
        .ok_or(SweepSolidError::Defect {
            why: "a selected face has no box",
        })?
        .corners();
    let reach = corners
        .iter()
        .map(|&c| off_axis(c, origin, axis))
        .fold(0.0_f64, f64::max);
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Defect {
            why: "a checked face is not planar",
        });
    };
    let height = (origin - plane.frame().origin()).dot(n).abs();
    Ok((
        corners,
        reach,
        height <= zone && n.dot(axis).abs() * reach <= zone,
    ))
}

/// The sense in which a turn about `axis` carries a face across its plane (normal `n`),
/// proved one way over the face: `+1` towards `n`, `-1` away, for a positive angle; `None`
/// where some point of the face's box crosses no faster than the resolution per radian, or
/// the other way. A point `p` crosses at `f(p) = n . (axis x (p - origin)) = (p - origin) .
/// (n x axis)` per radian, linear in `p`, so its least and largest over the box are at
/// corners, and the face lies in its box.
fn transverse(
    corners: &[Point3; 8],
    n: Vec3,
    origin: Point3,
    axis: Vec3,
    zone: f64,
) -> Option<f64> {
    let m = n.cross(axis);
    let (lo, hi) = corners
        .iter()
        .map(|&c| (c - origin).dot(m))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
            (lo.min(f), hi.max(f))
        });
    if lo > zone {
        Some(1.0)
    } else if hi < -zone {
        Some(-1.0)
    } else {
        None
    }
}

/// The plane a planar face (normal `n`) is cut on where a turn about `axis` crosses its plane
/// one way on one part and the other way on another: `{(p - origin) . (n x axis) = 0}`, the
/// plane through the axis where the crossing rate `f` of [`transverse`] changes sign (`f` is
/// linear, so each piece of the face crosses one way). Its cut edges lie in a plane through
/// the axis, so each turns to a plane, a cone or a cylinder ([`turned_surface`]). `None`
/// where the axis meets the face, or may (a cell of the zone about the point where it meets
/// the face's plane not proved outside the face): a piece's vertex would lie on the axis.
fn straddled(face: Face<'_>, n: Vec3, origin: Point3, axis: Vec3, zone: f64) -> Option<Surface> {
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let frame = plane.frame();
    // how far along the axis it meets the face's plane: not finite where it runs beside it
    let t = (frame.origin() - origin).dot(n) / n.dot(axis);
    if t.is_finite() {
        let d = origin + axis * t - frame.origin();
        let uv = scx_num::vector2d::Point2::new(d.dot(*frame.x()), d.dot(*frame.y()));
        let cell = scx_num::extent2d::Extent2d::from_point(uv)?.expanded(zone)?;
        if face.side_of_cell(cell) != Some(UvSide::Outside) {
            return None;
        }
    }
    let m = n.cross(axis);
    Frame::new(origin, m, axis).map(|f| Surface::Plane(Plane::new(f)))
}

/// How a slide by `v` carries a face on a cylinder, a cone, a sphere or a torus (along its
/// axis) across itself: proved
/// one way over the face, `+1` towards its front (its surface's normal) or `-1` away
/// ([`Across::Way`]); otherwise cut on its characteristic ([`Across::Cut`]), the plane where
/// `n . v` changes sign (a plane through a cylinder's axis square to the slide's part across
/// it, a cone's pair of rulings through its apex, a sphere's great circle square to the
/// slide), so that each piece crosses one way (the pin's `swept_volume` cut, which its
/// `non_manifold_sweep` does not make: there the face's slid copy and walls bound no solid,
/// docs/12 `curved-face-slid-both-ways-unchecked`). [`Surface::normal_angle_over`] bounds the angle between `v` and the normal
/// over the face's own pieces, so `v . n` is bounded by `|v| cos` of its ends; both
/// bounds must clear the resolution on one side.
///
/// **The slide is then one to one on the face.** On a quadric `f = 0` a line meets the
/// surface where a quadratic in its parameter vanishes, and at two roots of a quadratic its
/// derivative `grad f . v` has opposite signs; the face's normal is `grad f` turned one way
/// over the whole face (a cylinder's, a cone's off its apex, a sphere's), so a line along
/// `v` meets the face at most once while `v . n` keeps one sign. The map `(p, t) -> p + t v`
/// is regular (`v` leaves the face) and one to one, and the piece is its image: the face, its
/// slid copy, and its edges' slid surfaces meeting only on the paths of the vertices. A seam
/// (an edge the face uses twice) sweeps inside the piece and adds no wall.
///
/// # Errors
///
/// [`SweepSolidUnsupported::Surface`] for a face on another surface (a torus slid aslant, a
/// NURBS or procedural surface), [`SweepSolidUnsupported::CurvedSlide`]
/// for one with a pole (a collapsed edge) that is not proved to cross one way, or for one not
/// proved to cross one way and with no characteristic (a cylinder slid along its axis, which
/// slides along itself).
///
/// **A torus slid along its axis** is one to one the same way, though a line along the axis
/// meets the torus up to four times: `n . z` has the sign of the point's height above the
/// equators' plane (the tube's normal is `(p - c) / r`, `c` the tube's centre circle in that
/// plane), so a face where `v . n` keeps one sign lies on one side of that plane, and each
/// half of the torus is a graph over the annulus `R - r <= rho <= R + r` (height
/// `sqrt(r^2 - (rho - R)^2)`), met once by a line along the axis. Its characteristic is the
/// equators' plane (the pin's `characteristic` of a torus slid along its axis).
///
/// **A torus slid square to its axis**, along `x` in its frame: at the angles `u` about the
/// axis and `v` about the tube, `n = cos v (cos u, sin u, 0) + sin v z`, so `n . x =
/// cos u cos v` changes sign on the meridian plane through the axis square to `x` (`cos u =
/// 0`) and on the top and bottom circles (`cos v = 0`, on the cylinder of radius `R` about
/// the axis): the pin's two tools. A face where `v . n` keeps one sign lies in one of the
/// four parts these part the torus into (outer or inner half, `x` either sign), and a line
/// along `x` at height `h` and offset `y` meets each part once, at `rho = R +- sqrt(r^2 -
/// h^2)` and `x = +- sqrt(rho^2 - y^2)` (the pin's `prism_embeds` for a slid torus piece).
/// A torus slid aslant stays [`SweepSolidUnsupported::Surface`]: its silhouette is a curve
/// of degree eight, which no tool cuts (`sweep_envelope::torus_slides_aslant`), and a face
/// that it crosses one way is not proved met once by each line.
fn slid_across(face: Face<'_>, v: Vec3, zone: f64, cx: &Cx<'_>) -> Result<Across, SweepSolidError> {
    let id = face.id();
    // A torus slid along or square to its axis: its characteristic's tools.
    let speed = v.length();
    let torus = match face.surface() {
        Surface::Torus(_) => {
            let d = v * (1.0 / speed);
            (!crate::sweep_envelope::torus_slides_aslant(face.surface(), d))
                .then(|| crate::sweep_envelope::characteristic(face.surface(), d))
        }
        _ => None,
    };
    if torus.is_none()
        && !matches!(
            face.surface(),
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
        )
    {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Surface { face: id },
        ));
    }
    let unproved = || SweepSolidError::Unsupported(SweepSolidUnsupported::CurvedSlide { face: id });
    // A pole (a collapsed edge) of a face slid one way is a point of the face's inside that
    // the slide carries off the face (`v . n` is not zero there): its path lies inside the
    // piece and stands no wall ([`moved_patch`]'s pole). A face cut on its characteristic
    // with a pole stays refused by name.
    let poled = face
        .uses()
        .any(|u| !matches!(u.edge().shape(), EdgeShape::Curve { .. }));
    let uv = face.uv_box().ok_or_else(unproved)?;
    let mut outside = |cell| face.side_of_cell(cell) == Some(UvSide::Outside);
    let [lo, hi] = face
        .surface()
        .normal_angle_over(uv, v, &mut outside, &mut cx.budget(), cx.stop)
        .map_err(MakeError::from)?
        .ok_or_else(unproved)?;
    if speed * fmath::cos(hi) > zone {
        Ok(Across::Way(1.0))
    } else if speed * fmath::cos(lo) < -zone {
        Ok(Across::Way(-1.0))
    } else if poled {
        Err(unproved())
    } else if let Some(tools) = torus {
        Ok(Across::Cut(tools))
    } else {
        let d = v * (1.0 / speed);
        crate::sweep_envelope::characteristic_one(face.surface(), d)
            .map(|plane| Across::Cut(vec![plane]))
            .ok_or_else(unproved)
    }
}

/// Whether the merge meets the wall `edge` of `face` sweeps slid by `v` with the other
/// piece's faces ([`check_face`]): a plane or a cylinder ([`slid_surface`]'s first arms: a
/// line, or a circle slid along its axis or in its plane), or a rim circle of a cylinder or
/// cone face (square to its axis and centred on it, within the zone) or any circle of a
/// sphere face slid aslant, whose extrusion scx-ssi meets in closed form (PF2021).
fn met_wall(face: Face<'_>, edge: Edge<'_>, v: Vec3, zone: f64) -> bool {
    match edge.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => true,
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => {
            let z = c.frame().z().as_vec();
            let rim_of = |frame: &Frame| {
                let axis = frame.z().as_vec();
                let d = c.frame().origin() - frame.origin();
                let off = (d - axis * d.dot(axis)).length();
                off + z.cross(axis).length() * c.radius().mm() <= zone
            };
            // A circle on a sphere: its centre's offset from the sphere's runs along its
            // normal, and its radius is the sphere's section at that height.
            let on_sphere = |centre: Point3, radius: f64| {
                let d = c.frame().origin() - centre;
                let h = d.dot(z);
                let off = (d - z * h).length();
                let section = (radius * radius - h * h).max(0.0).sqrt();
                off + (c.radius().mm() - section).abs() <= zone
            };
            let rim = match face.surface() {
                Surface::Cylinder(k) => rim_of(k.frame()),
                Surface::Cone(k) => rim_of(k.frame()),
                Surface::Sphere(k) => on_sphere(k.frame().origin(), k.radius().mm()),
                _ => false,
            };
            rim || v.cross(z).length() <= zone || v.dot(z).abs() <= zone
        }
        _ => false,
    }
}

/// Whether `face` uses `edge` twice (a seam of its periodic surface).
fn seam(face: Face<'_>, edge: EdgeId) -> bool {
    face.uses().filter(|u| u.edge().id() == edge).count() > 1
}

/// The curve of a face's edge slid by `v`, its interval, and the surface it sweeps
/// ([`slid_surface`]); [`SweepSolidUnsupported::SlidEdge`] where none is built.
pub(crate) fn slid_wall(
    edge: Edge<'_>,
    v: Vec3,
    zone: f64,
) -> Result<(Curve, Extent1d, Surface), SweepSolidError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(SweepSolidError::Defect {
            why: "a selected face's edge is collapsed",
        });
    };
    let ends = [edge.start().point(), edge.end().point()];
    let surface = slid_surface(curve, *interval, ends, v, zone)?.ok_or_else(|| {
        SweepSolidError::Unsupported(SweepSolidUnsupported::SlidEdge { edge: edge.id() })
    })?;
    Ok((curve.clone(), *interval, surface))
}

/// The curve of a face's edge turned off the meridian, its interval, and the surface of
/// revolution it sweeps ([`turned_surface`]). Whether the edge keeps apart from its copy is not
/// asked: the face is cut where its edges would turn back ([`straddled`]), and this is called
/// before that cut too.
fn wall(
    edge: Edge<'_>,
    origin: Point3,
    axis: Vec3,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<(Curve, Extent1d, Surface), SweepSolidError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(SweepSolidError::Defect {
            why: "a selected face's edge is collapsed",
        });
    };
    let ends = [edge.start().point(), edge.end().point()];
    let turned = turned_surface(edge.id(), curve, *interval, ends, origin, axis, cx, budget)?;
    Ok((curve.clone(), *interval, turned.surface))
}

/// A selected edge's sweep, checked: its curve and interval, and the surface it sweeps.
struct EdgeSweep {
    curve: Curve,
    interval: Extent1d,
    surface: Surface,
}

/// The refusals of an edge, before anything is built, and the surface it sweeps.
fn check_edge(
    body: &Brep,
    e: EdgeId,
    step: Move,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<EdgeSweep, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a checked edge is gone",
    })?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(SweepSolidError::Defect {
            why: "a selected edge is collapsed",
        });
    };
    let ends = [edge.start().point(), edge.end().point()];
    let surface = match step {
        Move::Slide(v) => {
            let surface = slid_surface(curve, *interval, ends, v, zone)?.ok_or(
                SweepSolidError::Unsupported(SweepSolidUnsupported::SlidEdge { edge: e }),
            )?;
            onto_body(body, edge, v, zone)?;
            surface
        }
        Move::Turn { origin, axis, .. } => {
            let turned = turned_surface(e, curve, *interval, ends, origin, axis, cx, budget)?;
            if turned.turns_back {
                return Err(SweepSolidError::Unsupported(
                    SweepSolidUnsupported::TurnedEdge { edge: e },
                ));
            }
            turned.surface
        }
    };
    Ok(EdgeSweep {
        curve: curve.clone(),
        interval: *interval,
        surface,
    })
}

/// The surface a slid edge sweeps: a plane for a line and for a circle slid in its plane, a
/// cylinder for a circle slid along its axis, the procedural extrusion of a circle or ellipse
/// slid out of its plane, the exact NURBS extrusion of another curve where [`slid_form`] proves it;
/// `None` for any other.
fn slid_surface(
    curve: &Curve,
    interval: Extent1d,
    [p, q]: [Point3; 2],
    v: Vec3,
    zone: f64,
) -> Result<Option<Surface>, SweepSolidError> {
    // An ellipse whose shadow along `v` is a circle lies on the circular cylinder along `v`
    // through it, and slides along that cylinder: its wall is the cylinder (row PF2973; a cut
    // cylinder's ellipse slid along the axis, whose wall is then the body's own cylinder).
    if let Curve::Ellipse(el) = curve
        && let Some(c) = shadow_cylinder(el, v, zone)?
    {
        return Ok(Some(Surface::Cylinder(c)));
    }
    Ok(match curve {
        // `z = d x v`, `x = d`: the slide is square to neither, so the plane holds both.
        Curve::Line(_) => {
            let d = q - p;
            Frame::new(p, d.cross(v), d).map(|f| Surface::Plane(Plane::new(f)))
        }
        Curve::Circle(c) if v.cross(c.frame().z().as_vec()).length() <= zone => {
            Some(Surface::Cylinder(
                Cylinder::new(*c.frame(), c.radius(), Sense::Forward).map_err(MakeError::from)?,
            ))
        }
        // A circle slid in its own plane: the wall is flat, its plane (the pin's `flat_wall`).
        Curve::Circle(c) if v.dot(c.frame().z().as_vec()).abs() <= zone => {
            Some(Surface::Plane(Plane::new(*c.frame())))
        }
        // A circle or an ellipse slid out of its plane: the procedural extrusion of the conic
        // itself (the pin's `SurfOfExtrusion`), at any length of arc. A planar curve slid out
        // of its plane is one to one and regular (seen along `v` it is its own affine image,
        // an arc within one turn), and its conic iso curves are exact on the extrusion (on the
        // NURBS form of an arc past a quarter turn the relations' frustum slid across finds no
        // exact pcurve, `NeedsFit`). A short arc takes it too (PF2021): the rim walls of a
        // cylinder's wall cut on its silhouette and slid aslant are then all extrusions of one
        // circle, which scx-ssi meets in closed form with the cylinder, its slid copy and each
        // other; their NURBS form left the neighbour arc's end touch undecided.
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let along = Extent1d::new(0.0, 1.0).ok_or(SweepSolidError::Defect {
                why: "the unit range is not a range",
            })?;
            let procedural = |e: ProceduralError| {
                SweepSolidError::from(MakeError::from(SurfaceError::Procedural(e)))
            };
            match scx_surface::Extrusion::new(curve, interval, v, along) {
                Ok(e) => Some(Surface::Procedural(Arc::new(
                    Procedural::new(e).map_err(procedural)?,
                ))),
                // `v` in the conic's plane (within its own flatness) is not built.
                Err(ProceduralError::Flat) => None,
                Err(e) => return Err(procedural(e)),
            }
        }
        _ => slid_form(curve, interval, [p, q], v, zone),
    })
}

/// The circular cylinder along `v` that the ellipse `el` lies on, where its shadow along `v`
/// (the conic carried square onto the plane square to `v`) is a circle: its two semi-axes'
/// shadows equal in length and square to each other, within the zone. `None` otherwise.
///
/// # Errors
///
/// [`SweepSolidError::Make`] where the cylinder is refused.
pub(crate) fn shadow_cylinder(
    el: &Ellipse,
    v: Vec3,
    zone: f64,
) -> Result<Option<Cylinder>, SweepSolidError> {
    let Some(d) = v.normalized() else {
        return Ok(None);
    };
    let d = d.as_vec();
    let f = el.frame();
    let flat = |w: Vec3| w - d * d.dot(w);
    let a = flat(f.x().as_vec()) * el.semi_x().mm();
    let b = flat(f.y().as_vec()) * el.semi_y().mm();
    let r = a.length();
    if !((b.length() - r).abs() <= zone && a.dot(b).abs() <= zone * r) {
        return Ok(None);
    }
    let Some(frame) = Frame::new(f.origin(), d, a) else {
        return Ok(None);
    };
    Ok(Some(
        Cylinder::new(frame, Length::from_mm(r), Sense::Forward).map_err(MakeError::from)?,
    ))
}

/// The exact NURBS surface `C(u) + t v`, `t` in `[0, 1]`, swept by a curve slid other than
/// as a line or a conic (the pin's `edge_sweep_higher` extrusion, here of
/// the curve's exact NURBS form over the edge, [`NurbsSurface::translational`]). Built where
/// one of three proofs holds that, seen along `v`, the curve is regular and does not meet
/// itself, so that no tangent lies along `v` (the surface is regular) and no line along `v`
/// meets the curve twice (the surface does not cross itself):
///
/// - the curve runs strictly one way across `d`, its chord less the chord's part along `v`
///   ([`monotone_along`]): `d . C'` never vanishes;
/// - or the curve is a chain of conic arcs (its form's quadratic spans) that, seen along
///   `v`, turns one way round once ([`convex_across`]): a NURBS curve of circular arcs, as a
///   slot's rounded end, slid aslant;
/// - or, span by span, each Bezier span's hodograph seen along `v` keeps to one open half
///   plane, neighbouring spans meet only at their joint and the rest lie apart by a line
///   ([`simple_across`]): an S-bend, a cubic with an inflection seen along the slide, a hook.
///
/// The three are one predicate, decided before anything is built. The pin builds every curve
/// with no tangent along `v` (`check_curve_sweep`), unchecked for crossing itself. `None` here
/// where no proof holds: a curve with a tangent along the slide, one seen crossing or touching
/// itself, or one whose spans the up-front tests cannot part (no refinement is tried).
fn slid_form(
    curve: &Curve,
    interval: Extent1d,
    [p, q]: [Point3; 2],
    v: Vec3,
    zone: f64,
) -> Option<Surface> {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let form = curve.nurbs_over(interval).ok()?;
    if !form.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)) {
        return None;
    }
    let chord = q - p;
    let across = chord - v * (chord.dot(v) / v.dot(v));
    let len = across.length();
    let one_way = scx_num::certified::above(len, zone)
        && monotone_along(&form, across * (1.0 / len), Point3::ORIGIN);
    if !(one_way || convex_across(&form, v, p == q) || simple_across(&form, v, p == q)) {
        return None;
    }
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
    let path = NurbsCurve::new(knots, vec![[0.0; 3], [v.x, v.y, v.z]], None).ok()?;
    let surface = scx_nurbs_surface::NurbsSurface::translational(&form, &path).ok()?;
    Some(Surface::Nurbs(Arc::new(surface)))
}

/// The pin's `EdgeSweptOntoBody`: an edge between two planar faces of a solid slid with no
/// part along either face's outward normal past the resolution.
fn onto_body(body: &Brep, edge: Edge<'_>, v: Vec3, zone: f64) -> Result<(), SweepSolidError> {
    let fins: Vec<_> = edge.fins().collect();
    let [a, b] = fins.as_slice() else {
        return Ok(());
    };
    let outward = |f: FaceId| -> Result<Option<Vec3>, SweepSolidError> {
        let face = body.face(f).ok_or(SweepSolidError::Defect {
            why: "a fin's face is gone",
        })?;
        match face.surface() {
            Surface::Plane(_) => Ok(normals(face)?.1),
            _ => Ok(None),
        }
    };
    if let (Some(n1), Some(n2)) = (outward(a.face)?, outward(b.face)?) {
        // Near the edge the body lies on the inner side of both planes where the edge is
        // convex, and of at least one where it is concave: a slide whose parts along both
        // outward normals are within the resolution moves the edge into the body or along a
        // face (the pin's rule; a concave edge slid out of one face is left to the merge).
        let out = v.dot(n1).max(v.dot(n2));
        if out <= zone {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OntoBody {
                edge: edge.id(),
                outward: out,
            }));
        }
    }
    Ok(())
}

/// The surface a turned edge sweeps, and whether the edge comes back over its own turned copy
/// on it.
struct Turned {
    surface: Surface,
    /// The edge nears the axis and leaves it again (or lies on a circle about it), so it
    /// crosses its turned copy and bounds no wall of its own. A picked edge is then refused; a
    /// picked face is cut there instead ([`straddled`]).
    turns_back: bool,
}

impl From<Surface> for Turned {
    fn from(surface: Surface) -> Self {
        Self {
            surface,
            turns_back: false,
        }
    }
}

/// The surface of revolution a turned edge sweeps, its axis the turn's: a plane, cylinder or
/// cone for a line, a sphere or torus for a circular arc, either in a plane through the axis
/// (the pin's analytic revolutions); for a skew line, an arc off every plane through the axis or
/// another curve, [`revolved`]. Refused where the edge meets the axis past its ends
/// (the pin's `RotOnCurve`).
fn turned_surface(
    e: EdgeId,
    curve: &Curve,
    interval: Extent1d,
    [p, q]: [Point3; 2],
    origin: Point3,
    axis: Vec3,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Turned, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let meets = SweepSolidError::Refused(SweepSolidRefusal::MeetsAxis { edge: e });
    let off = SweepSolidError::Unsupported(SweepSolidUnsupported::TurnedEdge { edge: e });
    // The half-plane through the axis that holds the edge's farthest of its ends and middle.
    let middle = curve.point(0.5 * (interval.min() + interval.max()));
    let far = [p, middle, q]
        .into_iter()
        .max_by(|a, b| off_axis(*a, origin, axis).total_cmp(&off_axis(*b, origin, axis)))
        .unwrap_or(p);
    let reach = off_axis(far, origin, axis);
    if reach <= zone {
        return Err(meets);
    }
    let d = far - origin;
    let radial = (d - axis * d.dot(axis)) * (1.0 / reach);
    let across = axis.cross(radial);
    // Radius and height in that half-plane (a negative radius is past the axis).
    let rh = |x: Point3| {
        let d = x - origin;
        (d.dot(radial), d.dot(axis))
    };
    let skew = matches!(curve, Curve::Line(_))
        && ((p - origin).dot(across).abs() > zone || (q - origin).dot(across).abs() > zone);
    let (hp, hq) = ((p - origin).dot(axis), (q - origin).dot(axis));
    if let Curve::Line(line) = curve
        && skew
        && (hp - hq).abs() <= zone
    {
        // A skew line square to the axis sweeps the plane square to it at its height (a
        // sector of an annulus), refused where it passes within the zone of the axis.
        let h = 0.5 * (hp + hq);
        let centre = origin + axis * h;
        if scx_num::line::distance_to_segment(centre, p, q) <= zone {
            return Err(meets);
        }
        let frame = Frame::new(centre, axis, radial).ok_or(SweepSolidError::Defect {
            why: "a meridian frame has parallel axes",
        })?;
        return Ok(Turned {
            surface: Surface::Plane(Plane::new(frame)),
            turns_back: line_turns_back(line, interval, origin, axis, zone),
        });
    }
    if skew || !matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return revolved(
            e,
            curve,
            interval,
            [p, q],
            origin,
            axis,
            [radial, across],
            cx,
            budget,
        );
    }
    let (a, b) = (rh(p), rh(q));
    // An end past the axis in the half-plane of a meridian edge: the edge crosses the axis.
    // (A circle off the meridian is decided below by where it lies, not by this.)
    let past = a.0 < -zone || b.0 < -zone;
    let frame = |h: f64| {
        Frame::new(origin + axis * h, axis, radial).ok_or(SweepSolidError::Defect {
            why: "a meridian frame has parallel axes",
        })
    };
    let mm = Length::from_mm;
    let surface = match curve {
        Curve::Line(_) if past => return Err(meets),
        Curve::Line(_) => {
            if (a.0 - b.0).abs() <= zone {
                Surface::Cylinder(
                    Cylinder::new(frame(a.1)?, mm(0.5 * (a.0 + b.0)), Sense::Forward)
                        .map_err(MakeError::from)?,
                )
            } else if (a.1 - b.1).abs() <= zone {
                Surface::Plane(Plane::new(frame(0.5 * (a.1 + b.1))?))
            } else {
                // From the wider end, the radius changing by `tan(half_angle)` per unit up.
                let (big, small) = if a.0 >= b.0 { (a, b) } else { (b, a) };
                let half_angle = fmath::atan((small.0 - big.0) / (small.1 - big.1));
                Surface::Cone(
                    Cone::new(frame(big.1)?, mm(big.0), half_angle, Sense::Forward)
                        .map_err(MakeError::from)?,
                )
            }
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let z = f.z().as_vec();
            let r = c.radius().mm();
            let centre = f.origin();
            if z.cross(axis).length() * r <= zone {
                // A circle square to the axis turns in its own plane: its wall is that plane
                // (the pin's `flat_wall`, a curve turned in a plane square to the axis).
                // Refused where the arc passes within the zone of the axis: its point nearest
                // the axis, toward the axis from the centre, `|d - r|` from it.
                let h = (centre - origin).dot(axis);
                let toward = origin + axis * h - centre;
                let d = toward.length();
                if (d - r).abs() <= zone {
                    let t = fmath::atan2(
                        c.sense().sign() * toward.dot(f.y().as_vec()),
                        toward.dot(f.x().as_vec()),
                    );
                    let [lo, hi] = [interval.min(), interval.max()];
                    let at_end = [lo, hi].iter().any(|&x| {
                        let gap = (t - x).rem_euclid(TAU);
                        gap.min(TAU - gap) * r <= zone
                    });
                    if at_end || inside(t, interval, zone / r) {
                        return Err(meets);
                    }
                }
                // The distance from the axis differs by at most `2 d` along the circle: below
                // the zone the arc turns along itself and its wall is nowhere as wide.
                return Ok(Turned {
                    surface: Surface::Plane(Plane::new(frame(h)?)),
                    turns_back: 2.0 * d < zone || arc_turns_back(c, interval, toward, origin, zone),
                });
            }
            if let Some(at) = axes_meet(centre, z, origin, axis, zone)
                && ((centre - origin).dot(across).abs() > zone || z.dot(radial).abs() * r > zone)
            {
                // The circle's own axis meets the turn's at `at`: every point of the circle
                // is `sqrt(r^2 + |centre - at|^2)` from `at`, so it lies on the sphere about
                // `at`, which the turn carries into itself. Its wall is that sphere (the pin's
                // rational surface of revolution of the arc, here its exact kind). Refused
                // where the arc passes through a pole of the sphere, on the axis.
                let rad = (p - at).length();
                for pole in [at + axis * rad, at - axis * rad] {
                    let d = pole - centre;
                    if d.dot(z).abs() <= zone && (d.length() - r).abs() <= zone {
                        let t = fmath::atan2(
                            c.sense().sign() * d.dot(f.y().as_vec()),
                            d.dot(f.x().as_vec()),
                        );
                        let ends = [p, q].iter().any(|x| (*x - pole).length() <= zone);
                        if ends || inside(t, interval, zone / r) {
                            return Err(meets);
                        }
                    }
                }
                let h = (at - origin).dot(axis);
                return Ok(Surface::Sphere(
                    Sphere::new(frame(h)?, mm(rad), Sense::Forward).map_err(MakeError::from)?,
                )
                .into());
            }
            let off_meridian = (centre - origin).dot(across).abs() > zone
                || z.dot(axis).abs() * r > zone
                || z.dot(radial).abs() * r > zone;
            if !off_meridian && past {
                return Err(meets);
            }
            if off_meridian {
                // No plane through the axis holds the arc: the Revolution of its exact form
                // where [`revolved`] proves it turns once (the pin's `wall`, the rational
                // surface of revolution of the edge's NURBS form).
                return revolved(
                    e,
                    curve,
                    interval,
                    [p, q],
                    origin,
                    axis,
                    [radial, across],
                    cx,
                    budget,
                );
            }
            let (rc, hc) = rh(centre);
            // The circle's point nearest the axis, `centre - r radial`, is at the angle `t`
            // with `cos t = -radial . x` and `sense sin t = -radial . y`.
            let t = fmath::atan2(
                -c.sense().sign() * radial.dot(f.y().as_vec()),
                -radial.dot(f.x().as_vec()),
            );
            if rc - r <= zone && inside(t, interval, zone / r) {
                return Err(meets);
            }
            if rc.abs() <= zone {
                Surface::Sphere(
                    Sphere::new(frame(hc)?, c.radius(), Sense::Forward).map_err(MakeError::from)?,
                )
            } else if (rc.abs() - r).abs() <= zone {
                Surface::Torus(
                    Torus::horn(frame(hc)?, c.radius(), Sense::Forward).map_err(MakeError::from)?,
                )
            } else if rc.abs() > r {
                Surface::Torus(
                    Torus::new(frame(hc)?, mm(rc.abs()), c.radius(), Sense::Forward)
                        .map_err(MakeError::from)?,
                )
            } else if [a.0, b.0].iter().all(|&x| x > zone || x.abs() <= zone) {
                // A spindle torus's arc: its circle crosses the axis outside the arc (inside
                // it, the arc's nearest point is refused above). The Revolution of the arc's
                // exact NURBS form at the form's own parameter, so the arc's pcurve on it is
                // its angle line (row PF1180). An end on the axis is a pole where the
                // Revolution reads it as one ([`poles_held`]); the circle crosses the axis
                // there, so the arc leaves it at an angle.
                let form = curve.nurbs_form(interval).map_err(MakeError::from)?;
                let domain = form.curve.domain();
                let rev = Revolution::new(&Curve::Nurbs(form.curve), domain, origin, axis);
                if let Ok(rev) = &rev
                    && !poles_held(rev, [a.0, b.0].map(|x| x.abs() <= zone), domain)
                {
                    return Err(off);
                }
                return Ok(revolution_surface(rev, e)?.into());
            } else {
                return Err(off);
            }
        }
        _ => return Err(off),
    };
    Ok(surface.into())
}

/// Where the line through `c` along the unit `z` meets the line through `origin` along the
/// unit `axis`, within the zone, at an angle to it: the point of the axis nearest the line.
/// `None` for parallel lines or ones that pass farther apart than the zone.
fn axes_meet(c: Point3, z: Vec3, origin: Point3, axis: Vec3, zone: f64) -> Option<Point3> {
    let n = z.cross(axis);
    let len = n.length();
    if len <= crate::sweep_solid::PARALLEL {
        return None;
    }
    let w = c - origin;
    if w.dot(n).abs() / len > zone {
        return None;
    }
    // origin + s axis on the line: (c - origin - s axis) x z = 0, so s = (w x z) . (axis x z)
    // / |axis x z|^2
    let s = w.cross(z).dot(axis.cross(z)) / (len * len);
    Some(origin + axis * s)
}

/// The exact surface of revolution ([`Revolution`]) of a turned edge that is not a line or a
/// circular arc in a plane through the axis: a line skew to the axis (a hyperboloid's
/// patch), or any other curve in a plane through the axis, read as its NURBS form over the
/// edge's interval (the pin's `CreateSurfOfRevolution` of the edge's B-spline, here exact),
/// or a curve no plane through the axis holds where [`turns_once`] proves it. A skew line is
/// refused where it passes within the zone of the axis. Another curve is
/// built where every control point of its form lies within the zone of the half-plane
/// `radial`, `across` and farther than the zone from the axis (its weights positive, the
/// curve lies in their hull, so in the half-plane and clear of the axis), or where an end
/// lies within the zone of the axis and the inner control points farther than the zone (a
/// pole, the curve crossing the axis there, held by [`poles_held`]), or, where the hull
/// reaches nearer, where its Bezier pieces halved prove the curve so ([`clear_of_axis`]; the
/// control point next to a pole may lie on the axis, a tangent touch turning to a spike);
/// refused where a point of the curve inside it is proved within the zone of the axis, or an
/// end or the middle lies past it; otherwise not built (a piece left undecided, or an end the surface does not read as its pole,
/// [`SweepSolidUnsupported::TurnedEdge`]).
///
/// A curve whose form lies within the zone of one plane square to the axis turns in that
/// plane: its wall is that plane (the pin's `flat_wall`, a curve turned in a plane square to
/// the axis, as [`turned_surface`] makes a circle's), built where its Bezier pieces prove it
/// farther than the zone from the axis ([`clear_of_turn_axis`]) and its distance from the axis
/// proved monotone ([`one_way`]: each circle about the axis meets it once within the
/// zone, so the wall does not cross itself; the pin's `flat_wall` takes any flat wall
/// unchecked), refused where a point of it is proved within the zone. A line and a circular arc
/// have that in closed form ([`line_turns_back`], [`arc_turns_back`]).
#[allow(clippy::too_many_arguments)]
fn revolved(
    e: EdgeId,
    curve: &Curve,
    interval: Extent1d,
    [p, q]: [Point3; 2],
    origin: Point3,
    axis: Vec3,
    [radial, across]: [Vec3; 2],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Turned, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let meets = || SweepSolidError::Refused(SweepSolidRefusal::MeetsAxis { edge: e });
    let off = || SweepSolidError::Unsupported(SweepSolidUnsupported::TurnedEdge { edge: e });
    let rev = if let Curve::Line(_) = curve {
        // The nearest the segment comes to the axis: `w + s d` square to the axis, `s` in
        // `[0, 1]`.
        let flat = |v: Vec3| v - axis * v.dot(axis);
        let (w, d) = (flat(p - origin), flat(q - p));
        let (near, _) = scx_num::line::nearest_on_run(Point3::ORIGIN, w.to_point(), d);
        if near.to_vec().length() <= zone {
            return Err(meets());
        }
        Revolution::new(curve, interval, origin, axis)
    } else {
        let mut work = Work::new(budget, cx.stop);
        // a stored spline's control points, before they are copied and gone through
        work.read(match curve {
            Curve::Nurbs(c) => c.points().len(),
            _ => 1,
        })?;
        let form = curve.nurbs_over(interval).map_err(|_| off())?;
        let positive = form.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0));
        if let Some(h) = square_level(&form, origin, axis, zone) {
            let centre = origin + axis * h;
            if !positive {
                return Err(off());
            }
            // A stored spline is read as it is stored, over the edge's own range: the form cut to
            // it is rounded. A conic is read from its own numbers, about its own origin: its
            // form's poles and weights are rounded.
            let flat = match curve {
                Curve::Nurbs(form) => Flat::Stored {
                    form,
                    range: [interval.min(), interval.max()],
                },
                _ => Flat::Conic(ConicSpans::new(curve, interval).ok_or_else(off)?),
            };
            let Some(spline) = Spline::new(&flat, origin, axis, zone, &mut work)? else {
                return Err(off());
            };
            return match clear_of_turn_axis(&spline, &mut work)? {
                // One to one: each circle about the axis met once within the zone, so the
                // curve and its turned copy keep apart and the wall is the plane's region
                // between them.
                AxisSide::Clear if !one_way(spline, &mut work)? => Err(off()),
                AxisSide::Clear => Frame::new(centre, axis, radial)
                    .map(|f| Surface::Plane(Plane::new(f)).into())
                    .ok_or(SweepSolidError::Defect {
                        why: "a meridian frame has parallel axes",
                    }),
                AxisSide::Meets => Err(meets()),
                AxisSide::Undecided => Err(off()),
            };
        }
        let in_plane = form
            .points()
            .iter()
            .all(|c| (Point3::new(c[0], c[1], c[2]) - origin).dot(across).abs() <= zone);
        if !in_plane {
            let poles = if positive {
                turns_once(&form, origin, axis, zone, &mut work)?
            } else {
                None
            };
            let Some(poles) = poles else {
                return Err(off());
            };
            // A circular arc turns its exact conic (the Revolution's conic generator over
            // the edge's own interval, so the arc and its turned copy have their closed-form
            // pcurves); another curve its NURBS form. The proof above reads the form either
            // way: it is the same point set.
            let (rev, domain) = if let Curve::Circle(_) = curve {
                (Revolution::new(curve, interval, origin, axis), interval)
            } else {
                let domain = form.domain();
                (
                    Revolution::new(&Curve::Nurbs(Arc::new(form)), domain, origin, axis),
                    domain,
                )
            };
            if poles.contains(&true)
                && let Ok(rev) = &rev
                && !poles_held(rev, poles, domain)
            {
                return Err(off());
            }
            return Ok(revolution_surface(rev, e)?.into());
        }
        // The distance of each control point from the axis along `radial`; an end within
        // the zone of the axis may be a pole (below).
        let r: Vec<f64> = form
            .points()
            .iter()
            .map(|c| (Point3::new(c[0], c[1], c[2]) - origin).dot(radial))
            .collect();
        let last = r.len().saturating_sub(1);
        let inner = r
            .get(1..last)
            .unwrap_or_default()
            .iter()
            .fold(f64::INFINITY, |m, &x| m.min(x));
        let ends = [r.first(), r.last()].map(|x| x.copied().unwrap_or(f64::NAN));
        // An end on the axis is a pole the curve crosses the axis at (the pin's revolution
        // of a B-spline edge with an end on the axis, its side curve dropped as degenerate):
        // the inner control points clear of the axis keep the curve off it between its ends
        // and its tangent at the pole, towards the next control point, off the axis. It is
        // built where the revolution reads that end as its pole (`Revolution::poles`), so
        // the face's collapsed edge there is the surface's own.
        let poles = ends.map(|x| x.abs() <= zone);
        let side = if positive && ends.iter().all(|&x| x > zone || x.abs() <= zone) {
            // the hull of the whole form first: clear of the axis (or touching it only at a
            // pole) is the curve clear, as before; else its Bezier pieces, halved
            if inner > zone {
                AxisSide::Clear
            } else {
                clear_of_axis(&form, origin, radial, zone, poles)
            }
        } else {
            AxisSide::Undecided
        };
        match side {
            AxisSide::Clear => {}
            AxisSide::Meets => return Err(meets()),
            AxisSide::Undecided => {
                let middle = curve.point(0.5 * (interval.min() + interval.max()));
                let past = [p, middle, q]
                    .into_iter()
                    .any(|x| (x - origin).dot(radial) < -zone);
                return Err(if past { meets() } else { off() });
            }
        }
        let domain = form.domain();
        let rev = Revolution::new(&Curve::Nurbs(Arc::new(form)), domain, origin, axis);
        if poles.contains(&true)
            && let Ok(rev) = &rev
            && !poles_held(rev, poles, domain)
        {
            return Err(off());
        }
        rev
    };
    Ok(revolution_surface(rev, e)?.into())
}

/// How a curve in a plane through the axis lies against the axis ([`clear_of_axis`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AxisSide {
    /// Farther than the zone from the axis between its ends (an end on it a pole the curve
    /// leaves off the axis).
    Clear,
    /// A point of the curve inside it lies within the zone of the axis: the pin's
    /// `RotOnCurve`.
    Meets,
    /// Neither proved.
    Undecided,
}

/// How the curve `form` (positive weights, its control points within the zone of the
/// half-plane through the axis along `radial`) lies against the axis, `poles` marking its
/// ends within the zone of the axis (the pin's `check_curve_sweep`, which intersects the
/// curve with the axis and refuses a crossing inside it, here proved on its hull): its
/// Bezier pieces, each halved by de Casteljau's algorithm until it is decided. This is a
/// search refined by a stated rule, not a retry: a piece whose control points all lie
/// farther than the zone from the axis along `radial` is clear (the piece lies in their hull;
/// at a pole end, the pole itself excepted, and the control point next to it, which may lie on
/// the axis: a tangent touch); a piece no wider than the zone (its control box's diagonal)
/// that is not clear is decided by its end points, which are the curve's: one within the
/// zone of the axis meets it, otherwise it is undecided. Halving shrinks every piece below the zone, so the
/// search ends.
fn clear_of_axis(
    form: &scx_nurbs::NurbsCurve<3>,
    origin: Point3,
    radial: Vec3,
    zone: f64,
    poles: [bool; 2],
) -> AxisSide {
    let Some(spans) = scx_nurbs::bezier::bezier_spans(form) else {
        return AxisSide::Undecided;
    };
    let point = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    let r = |h: &[f64; 4]| (point(h) - origin).dot(radial);
    let count = spans.len();
    let mut pieces: Vec<(Vec<[f64; 4]>, bool, bool)> = spans
        .into_iter()
        .enumerate()
        .map(|(i, span)| {
            let hom = span.iter().map(|&(q, w)| [q[0], q[1], q[2], w]).collect();
            (hom, i == 0 && poles[0], i + 1 == count && poles[1])
        })
        .collect();
    while let Some((pts, pole_lo, pole_hi)) = pieces.pop() {
        let n = pts.len();
        let clear = pts.iter().enumerate().all(|(i, h)| {
            r(h) > zone
                    || (i == 0 && pole_lo)
                    || (i + 1 == n && pole_hi)
                    // a tangent touch at the pole: the control point next to it on the axis
                    || (r(h).abs() <= zone && ((i == 1 && pole_lo) || (i + 2 == n && pole_hi)))
        });
        if clear {
            continue;
        }
        // the hull's diameter: the farthest two control points apart
        let wide = pts
            .iter()
            .flat_map(|a| pts.iter().map(move |b| (point(a) - point(b)).length()))
            .fold(0.0_f64, f64::max);
        if !wide.is_finite() {
            return AxisSide::Undecided;
        }
        if wide <= zone {
            let (Some(first), Some(last)) = (pts.first(), pts.last()) else {
                return AxisSide::Undecided;
            };
            return if !pole_lo && !pole_hi && (r(first) <= zone || r(last) <= zone) {
                AxisSide::Meets
            } else {
                AxisSide::Undecided
            };
        }
        let Ok((left, right)) = scx_nurbs::bezier::split(&pts, 0.5) else {
            return AxisSide::Undecided;
        };
        pieces.push((right, false, pole_hi));
        pieces.push((left, pole_lo, false));
    }
    AxisSide::Clear
}

/// The height along the unit `axis` from `origin` of the plane square to it that holds every
/// control point of `form` within the zone (so the curve, in their hull for positive
/// weights), `None` where none does.
fn square_level(
    form: &scx_nurbs::NurbsCurve<3>,
    origin: Point3,
    axis: Vec3,
    zone: f64,
) -> Option<f64> {
    let height = |c: &[f64; 3]| (Point3::new(c[0], c[1], c[2]) - origin).dot(axis);
    let h = height(form.points().first()?);
    form.points()
        .iter()
        .all(|c| (height(c) - h).abs() <= zone)
        .then_some(h)
}

/// Whether a point lies inside an edge, farther than the zone from both ends: `depth` is how
/// far in along the edge it lies from the nearer end (below 0 outside), `slip` bounds that
/// number's rounding. A point that only rounding puts past the zone is at the end; where the
/// rounding itself passes the zone, one not clear of the edge counts as inside.
fn well_inside(depth: f64, slip: f64, zone: f64) -> bool {
    // the tests are written so that a NaN counts as inside
    let outside = depth < -slip;
    let at_end = slip <= zone && depth <= zone + slip;
    !(outside || at_end)
}

/// Whether a line square to the turn's axis passes its point nearest the axis inside its
/// interval, farther than the zone from both ends: its distance from the axis then falls and
/// rises again, and the edge crosses its turned copy. Read off the line's own direction and
/// range, about the line's origin less the axis's, so a chord of two rounded points far from
/// the origin does not enter. The part past the nearest point, at most the zone long on an edge
/// farther than the zone from the axis, changes the distance by less than half the zone.
fn line_turns_back(line: &Line, interval: Extent1d, origin: Point3, axis: Vec3, zone: f64) -> bool {
    let w = line.origin() - origin;
    let flat = |v: Vec3| v - axis * v.dot(axis);
    let d = flat(line.direction());
    let speed = d.length();
    // lengths along the line from its origin: the nearest point and the interval's ends
    let foot = -flat(w).dot(d) / speed;
    let (lo, hi) = (interval.min() * speed, interval.max() * speed);
    // `w` is rounded once a coordinate, the two projections and the quotient take fewer than
    // 16 steps more, each relative to the lengths they work on.
    let slip = scx_num::certified::gamma(24) * (w.length() + lo.abs().max(hi.abs()));
    well_inside((foot - lo).min(hi - foot), slip, zone)
}

/// Whether a circular arc passes one of its two points farthest along `toward` and against it
/// (`toward` in the arc's plane, any length) inside its interval, farther than the zone from
/// both ends. With `toward` from the arc's centre to the axis it turns about in its own plane
/// these are its points nearest the axis and farthest from it, `|d - r|` and `d + r` away, and
/// between them the distance runs one way (its square is `d^2 + r^2 - 2 d r cos`): an arc that
/// passes neither keeps apart from its turned copy, a whole circle passes both. No search: the
/// cost does not grow with the arc.
fn arc_turns_back(c: &Circle, interval: Extent1d, toward: Vec3, origin: Point3, zone: f64) -> bool {
    let f = c.frame();
    let r = c.radius().mm();
    let near = fmath::atan2(
        c.sense().sign() * toward.dot(f.y().as_vec()),
        toward.dot(f.x().as_vec()),
    );
    // `toward` is off by the rounding of the centre's offset from the axis's origin, which
    // turns it by that over its length; the angles add a few units of a turn.
    let far = (f.origin() - origin).length();
    let slip =
        r * scx_num::certified::gamma(24) * (TAU + interval.max().abs() + far / toward.length());
    let (lo, span) = (interval.min(), interval.max() - interval.min());
    [near, near + core::f64::consts::PI].into_iter().any(|t| {
        let at = (t - lo).rem_euclid(TAU);
        let depth = if at < span {
            at.min(span - at)
        } else {
            -(at - span).min(TAU - at)
        };
        well_inside(depth * r, slip, zone)
    })
}

/// Whether each end of the generator's `domain` that `on` marks as on the axis (its start,
/// its end) is a pole of `rev` ([`Revolution::poles`]: the surface's own test, so the face's
/// collapsed edge there is where the surface collapses). An end within the zone of the axis
/// that the surface does not read as its pole is not built.
fn poles_held(rev: &Revolution, on: [bool; 2], domain: Extent1d) -> bool {
    let at = rev.poles();
    on.into_iter()
        .zip([domain.min(), domain.max()])
        .all(|(pole, v)| !pole || at.iter().any(|q| q.v == v))
}

/// The procedural surface of a built [`Revolution`], its refusals by the edge `e`.
fn revolution_surface(
    rev: Result<Revolution, ProceduralError>,
    e: EdgeId,
) -> Result<Surface, SweepSolidError> {
    let surface = rev.and_then(Procedural::new).map_err(|err| match err {
        ProceduralError::Generator { .. } => {
            SweepSolidError::Unsupported(SweepSolidUnsupported::TurnedEdge { edge: e })
        }
        ProceduralError::OnAxis => {
            SweepSolidError::Refused(SweepSolidRefusal::MeetsAxis { edge: e })
        }
        err => SweepSolidError::from(MakeError::from(SurfaceError::Procedural(err))),
    })?;
    Ok(Surface::Procedural(Arc::new(surface)))
}

/// Whether the curve `form` (positive weights), which no plane through the axis holds, is
/// proved to turn into a regular surface that passes each parallel circle once, and which of
/// its ends (its start, its end) lie on the axis as poles (the pin's `edge_sweep_higher`
/// turns any curve the axis meets at most at its ends, `check_curve_sweep`; scx builds where
/// this is proved and names the rest [`SweepSolidUnsupported::TurnedEdge`]); `None` where it
/// is not proved. `axis` is a unit vector.
///
/// - **Clear of the axis.** The control points less their part along the axis lie more than
///   `zone` along one direction (the sum of the unit directions of those off the axis); an
///   end control point within `zone` of the axis is a pole instead, and the control point
///   next to a pole may lie within `zone` of the axis too (a tangent touch, the curve leaving
///   the pole along the axis and turning to a spike, as [`clear_of_axis`] takes it in a
///   meridian plane; degree two or more, so the curve leaves the axis past it). The curve lies
///   in their hull, so farther than `zone` from the axis but next to a pole. (A tangent touch
///   needs a curve no plane holds, since the plane of a planar one holds the axis there.)
/// - **Its meridian image** `(distance, h)` regular and one-to-one ([`meridian::one_to_one`]):
///   the curve split at its knots and at certified turning points of its height or distance,
///   each piece a graph over one of them, the pieces kept apart. The proof reads the form with
///   each pole's control point moved onto its foot on the axis (by no more than `zone`, the
///   resolution's, as the Revolution reads that end as its pole), so the distance's square
///   has a double root there and a curve leaving the pole square to the axis is a graph over
///   its distance.
///
/// The pieces are charged to `work`. Where the budget runs out or the stop is set, that is the
/// error, not a curve that is not proved.
fn turns_once(
    form: &scx_nurbs::NurbsCurve<3>,
    origin: Point3,
    axis: Vec3,
    zone: f64,
    work: &mut Work<'_>,
) -> Result<Option<[bool; 2]>, SweepSolidError> {
    let Some((snapped, poles)) = clear_past_its_poles(form, origin, axis, zone) else {
        return Ok(None);
    };
    let pay = &mut |units| work.read(units);
    Ok(meridian::one_to_one(&snapped, origin, axis, zone, poles, pay)?.then_some(poles))
}

/// The first half of [`turns_once`]: the curve with the control point of each end on the axis
/// moved onto its foot there, and which ends those are; `None` where it is not proved clear of
/// the axis past them.
fn clear_past_its_poles(
    form: &scx_nurbs::NurbsCurve<3>,
    origin: Point3,
    axis: Vec3,
    zone: f64,
) -> Option<(scx_nurbs::NurbsCurve<3>, [bool; 2])> {
    let flat = |c: &[f64; 3]| {
        let v = Point3::new(c[0], c[1], c[2]) - origin;
        v - axis * v.dot(axis)
    };
    let unit = |v: Vec3| {
        let l = v.length();
        (l > 0.0 && l.is_finite()).then(|| v * (1.0 / l))
    };
    let points = form.points();
    let last = points.len().checked_sub(1)?;
    let pole =
        |i: usize| (i == 0 || i == last) && points.get(i).is_some_and(|c| flat(c).length() <= zone);
    let poles = [pole(0), pole(last)];
    // The control point next to a pole within `zone` of the axis: a tangent touch.
    let touch = |i: usize| {
        form.degree() >= 2
            && last >= 2
            && ((i == 1 && poles[0]) || (i + 1 == last && poles[1]))
            && points.get(i).is_some_and(|c| flat(c).length() <= zone)
    };
    let mut sum = Vec3::ZERO;
    for (i, c) in points.iter().enumerate() {
        if !pole(i) && !touch(i) {
            sum += unit(flat(c))?;
        }
    }
    let d = unit(sum)?;
    if !points
        .iter()
        .enumerate()
        .all(|(i, c)| pole(i) || touch(i) || flat(c).dot(d) > zone)
    {
        return None;
    }
    // The pole control points on their feet on the axis, for the meridian proof.
    let on_axis: Vec<[f64; 3]> = points
        .iter()
        .enumerate()
        .map(|(i, c)| {
            if pole(i) {
                (Point3::new(c[0], c[1], c[2]) - flat(c)).to_array()
            } else {
                *c
            }
        })
        .collect();
    let snapped = scx_nurbs::NurbsCurve::new(
        form.knot_vector().clone(),
        on_axis,
        form.weights().map(<[f64]>::to_vec),
    )
    .ok()?;
    Some((snapped, poles))
}

/// Whether the height `h = d . (C - origin)` of the curve `form` (positive weights) along
/// the unit `d` is proved strictly monotone. `h = N / W`, `N` the dot of `d` with the
/// homogeneous points less `W` times the origin's; `h'` has the sign of the spline
/// `N' W - N W'` (`N'` alone for a polynomial curve), which its B-spline coefficients
/// enclose. All of them past their rounding on one side prove `h' != 0`. A derivative that
/// jumps at a knot, or a height that turns back, is not proved.
fn monotone_along(form: &scx_nurbs::NurbsCurve<3>, d: Vec3, origin: Point3) -> bool {
    use scx_nurbs::NurbsCurve;
    let axis = d;
    let count = form.points().len();
    let weights = form
        .weights()
        .map_or_else(|| vec![1.0; count], <[f64]>::to_vec);
    let ao = axis.dot(origin - Point3::ORIGIN);
    let height = |c: &[f64; 3]| axis.x * c[0] + axis.y * c[1] + axis.z * c[2] - ao;
    let n: Vec<[f64; 1]> = form
        .points()
        .iter()
        .zip(&weights)
        .map(|(c, &w)| [w * height(c)])
        .collect();
    // Rounding: each `N` coefficient is within `gamma(6)` of its magnitude `|w| (|a . c| +
    // |a . o|)`; a derivative coefficient is `p` times a difference over a knot span at
    // least `span`, and a product's coefficients convex sums of products. `gamma(16 p + 8)`
    // of the magnitudes covers every step with room but for the joining of a product's pieces,
    // whose error is measured and added.
    let p = form.degree();
    let knots = form.knots();
    let span = (0..count.saturating_sub(1))
        .filter_map(|i| Some(knots.get(i + p + 1)? - knots.get(i + 1)?))
        .filter(|&s| s > 0.0)
        .fold(f64::INFINITY, f64::min);
    let big_n = form
        .points()
        .iter()
        .zip(&weights)
        .map(|(c, &w)| {
            w.abs()
                * ((axis.x * c[0]).abs() + (axis.y * c[1]).abs() + (axis.z * c[2]).abs() + ao.abs())
        })
        .fold(0.0_f64, f64::max);
    let big_w = weights.iter().fold(0.0_f64, |m, w| m.max(w.abs()));
    #[allow(clippy::cast_precision_loss)]
    let slope = 2.0 * p as f64 / span;
    let Ok(curve_n) = NurbsCurve::new(form.knot_vector().clone(), n, None) else {
        return false;
    };
    let Ok(dn) = curve_n.derivative_curve(1) else {
        return false;
    };
    let (h, size, off) = if form.is_rational() {
        let w: Vec<[f64; 1]> = weights.iter().map(|&w| [w]).collect();
        let parts = NurbsCurve::new(form.knot_vector().clone(), w, None).and_then(|cw| {
            let dw = cw.derivative_curve(1)?;
            let (a, off_a) = dn.times_with_distance(&cw)?;
            let (b, off_b) = curve_n.times_with_distance(&dw)?;
            Ok((a.difference(&b)?, off_a + off_b))
        });
        let Ok((h, off)) = parts else {
            return false;
        };
        (h, 2.0 * slope * big_n * big_w, off)
    } else {
        (dn, slope * big_n, 0.0)
    };
    let e = scx_num::certified::gamma(16 * p + 8) * size + off;
    let c = h.points();
    e.is_finite() && (c.iter().all(|x| x[0] > e) || c.iter().all(|x| x[0] < -e))
}

/// Whether the curve `form`, seen along `v` (projected on a plane square to `v`), is proved
/// a convex chain of conic arcs that goes round once at most: regular, and meeting itself
/// nowhere (the second proof of [`slid_form`]).
///
/// `form` must be quadratic and in Bezier form (each interior knot double, as a conic's form
/// is), with positive weights. Seen along `v` each span `P0 P1 P2` is a rational quadratic
/// whose triangle turns by `s_i = v . ((P1 - P0) x (P2 - P1))`: where that is clear of its
/// rounding the span is an arc of a proper conic, regular, its tangent turning one way from
/// `P1 - P0` to `P2 - P1` by less than a half turn. Every span and every join must turn the
/// same way (a join within rounding of no turn, as a conic's form joins, turns by none),
/// and the curve closed by its chord back (or by itself, `closed`: the edge's ends one vertex) must turn the same
/// way at the chord's two corners. The closed outline then turns one way throughout, by a
/// whole number of turns; its total, summed from the projected angles, below two turns is
/// one turn, and a closed outline that turns one way once round is convex and simple. So
/// the curve meets itself nowhere seen along `v`, and no tangent lies along `v` (each span is
/// regular there). The bound for each triple product is `gamma(12)` of the product of the
/// magnitudes of `v` and of the points it is formed from.
fn convex_across(form: &scx_nurbs::NurbsCurve<3>, v: Vec3, closed: bool) -> bool {
    let pts: Vec<Point3> = form
        .points()
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    let n = pts.len();
    let knots = form.knots();
    if form.degree() != 2 || n < 3 || n % 2 == 0 || knots.len() != n + 3 {
        return false;
    }
    // Bezier form: interior knots in pairs, each pair a double knot.
    let double = knots
        .get(3..n)
        .is_some_and(|k| k.as_chunks::<2>().0.iter().all(|[a, b]| a == b));
    if !double {
        return false;
    }
    if !form.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)) {
        return false;
    }
    let l1 = |a: Vec3| a.x.abs() + a.y.abs() + a.z.abs();
    let mag = |q: Point3| l1(q - Point3::ORIGIN);
    let vv = v.dot(v);
    // The turn from `a` to `b` seen along `v`: its sign (0 within rounding) and its angle.
    // `a = a1 - a0`, `b = b1 - b0` from the points given, for the rounding bound.
    let turn = |[a0, a1, b0, b1]: [Point3; 4]| -> (i8, f64) {
        let (a, b) = (a1 - a0, b1 - b0);
        let t = v.dot(a.cross(b));
        let e = scx_num::certified::gamma(12) * l1(v) * (mag(a0) + mag(a1)) * (mag(b0) + mag(b1));
        let sign = if t > e {
            1
        } else if t < -e {
            -1
        } else {
            0
        };
        let ap = a - v * (a.dot(v) / vv);
        let bp = b - v * (b.dot(v) / vv);
        (sign, fmath::atan2(t / vv.sqrt(), ap.dot(bp)))
    };
    let mut way = 0_i8;
    let mut total = 0.0_f64;
    // Each span: a proper conic arc, turning one way.
    for w in pts.windows(3).step_by(2) {
        let &[a, b, c] = w else { return false };
        let (sign, angle) = turn([a, b, b, c]);
        if sign == 0 || (way != 0 && sign != way) {
            return false;
        }
        way = sign;
        total += angle;
    }
    // Each join (and a closed curve's own close): no turn back, no cusp.
    let (Some(&f0), Some(&f1), Some(&l0), Some(&l1)) =
        (pts.first(), pts.get(1), pts.get(n - 2), pts.last())
    else {
        return false;
    };
    let (first, last) = ((f0, f1), (l0, l1));
    let mut joins: Vec<[Point3; 4]> = pts
        .windows(3)
        .skip(1)
        .step_by(2)
        .filter_map(|w| match *w {
            [a, b, c] => Some([a, b, b, c]),
            _ => None,
        })
        .collect();
    if closed {
        joins.push([last.0, last.1, first.0, first.1]);
    }
    for corner in joins {
        let (sign, angle) = turn(corner);
        let (a, b) = (corner[1] - corner[0], corner[3] - corner[2]);
        if (sign != 0 && sign != way) || (sign == 0 && a.dot(b) <= 0.0) {
            return false;
        }
        total += angle;
    }
    if !closed {
        // The chord back from the end to the start, and its two corners.
        for corner in [
            [last.0, last.1, last.1, first.0],
            [last.1, first.0, first.0, first.1],
        ] {
            let (sign, angle) = turn(corner);
            if sign != way {
                return false;
            }
            total += angle;
        }
    }
    // One way throughout: the total is a whole number of turns, and one turn when below two.
    total.abs() < 1.5 * TAU
}

/// Whether the curve `form` (positive weights), seen along `v` (projected on a plane square
/// to `v`), is proved regular and meeting itself nowhere, span by span (the third proof of
/// [`slid_form`]: an S-bend, a cubic with an inflection, any curve that turns back across
/// its chord and is not a convex chain of conics).
///
/// The form is cut into its Bezier spans ([`scx_nurbs::bezier::bezier_spans`]); a rational
/// Bezier span with positive weights lies in the hull of its control points. Then:
///
/// - **each span is regular and simple**: the numerator `W X' - W' X` of its derivative is a
///   Bezier of degree `2p - 1` whose coefficients `p w_i (w_(k+1) (x_(k+1) - x_i) - w_k (x_k -
///   x_i))`, at index `i + k` weighted by `C(p, i) C(p - 1, k) / C(2p - 1, i + k)`, enclose it.
///   All of them, seen along `v`, past their rounding on one side of a line through the
///   origin (the direction `d` of their summed unit vectors) prove the span's tangent never
///   lies along `v` and the span runs strictly one way along `d`, so it meets itself nowhere;
/// - **two spans that follow each other meet only at their join** `J`: a line through `J`
///   square to `n = b - a`, `a` and `b` the unit directions from `J` to the control points
///   beside it on either side, has the one span's other control points strictly on one side
///   and the other's strictly on the other (a smooth join's `n` is its tangent). A closed
///   edge's last and first spans follow each other too;
/// - **any other two spans are apart**: their hulls, seen along `v`, have a separating line,
///   one square to the segment between two control points of one span (a convex polygon's
///   edges are among those segments, so the separating axis test is complete).
///
/// Every dot is cleared by `gamma(16 p + 16)` of its terms' magnitudes, the form's own size
/// added to each point's for the rounding of the knot insertions. The route is one test,
/// decided up front, with no refinement: spans whose hulls overlap (a tight bend whose
/// spans lie close) are not proved, and the edge stays [`SweepSolidUnsupported::SlidEdge`].
/// The pin builds every curve with no tangent along `v` (`check_curve_sweep`), unchecked for
/// the sheet crossing itself; a curve that does cross itself seen along `v` is refused here.
fn simple_across(form: &scx_nurbs::NurbsCurve<3>, v: Vec3, closed: bool) -> bool {
    let p = form.degree();
    let Some(spans) = scx_nurbs::bezier::bezier_spans(form) else {
        return false;
    };
    let l1 = |a: Vec3| a.x.abs() + a.y.abs() + a.z.abs();
    let size = form
        .points()
        .iter()
        .map(|c| c[0].abs() + c[1].abs() + c[2].abs())
        .fold(0.0_f64, f64::max);
    let vv = v.dot(v);
    if !(vv.is_finite() && vv > 0.0 && size.is_finite()) {
        return false;
    }
    let flat = |a: Vec3| a - v * (a.dot(v) / vv);
    let e = scx_num::certified::gamma(16 * p + 16);
    // Each span's control points (Cartesian) and weights.
    let mut pieces: Vec<(Vec<Vec3>, Vec<f64>)> = Vec::with_capacity(spans.len());
    for span in &spans {
        let mut xs = Vec::with_capacity(span.len());
        let mut ws = Vec::with_capacity(span.len());
        for &(h, w) in span {
            if !(w > 0.0 && w.is_finite()) {
                return false;
            }
            xs.push(Vec3::new(h[0] / w, h[1] / w, h[2] / w));
            ws.push(w);
        }
        pieces.push((xs, ws));
    }
    // A point's magnitude, with the form's size for the knot insertions' rounding.
    let mag = |x: Vec3| l1(x) + size;
    // Each span regular and one way along its own `d`.
    for (xs, ws) in &pieces {
        let mut coef: Vec<(Vec3, f64)> = vec![(Vec3::new(0.0, 0.0, 0.0), 0.0); 2 * p];
        for i in 0..=p {
            for k in 0..p {
                let (Some(&xi), Some(&wi), Some(&xk), Some(&wk), Some(&xk1), Some(&wk1)) = (
                    xs.get(i),
                    ws.get(i),
                    xs.get(k),
                    ws.get(k),
                    xs.get(k + 1),
                    ws.get(k + 1),
                ) else {
                    return false;
                };
                let (Some(a), Some(b), Some(c)) = (
                    scx_nurbs::bezier::binomial(p, i),
                    scx_nurbs::bezier::binomial(p - 1, k),
                    scx_nurbs::bezier::binomial(2 * p - 1, i + k),
                ) else {
                    return false;
                };
                let s = a * b / c * wi;
                let term = (xk1 - xi) * wk1 - (xk - xi) * wk;
                let size = wk1 * (mag(xk1) + mag(xi)) + wk * (mag(xk) + mag(xi));
                let Some(slot) = coef.get_mut(i + k) else {
                    return false;
                };
                slot.0 += term * s;
                slot.1 += s * size;
            }
        }
        let d = flat(coef.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, (h, _)| {
            let f = flat(*h);
            let n = f.length();
            if n > 0.0 { sum + f * (1.0 / n) } else { sum }
        }));
        let ld = l1(d);
        if !(ld.is_finite() && ld > 0.0)
            || coef
                .iter()
                .any(|(h, m)| h.dot(d) <= e * m * ld || h.dot(d).is_nan())
        {
            return false;
        }
    }
    // Two spans apart seen along `v`: points `a` all strictly before, `b` all strictly past,
    // a line square to `n` through `o` (`skip` the shared join, which lies on it).
    let apart = |a: &[Vec3], b: &[Vec3], o: Vec3, n: Vec3, skip: bool| {
        let ln = l1(n);
        let side = |x: Vec3| {
            let t = (x - o).dot(n);
            let err = e * (mag(x) + mag(o)) * ln;
            if t > err {
                1
            } else if t < -err {
                -1
            } else {
                0
            }
        };
        let gone = |x: &Vec3| skip && *x == o;
        a.iter().filter(|x| !gone(x)).all(|&x| side(x) == -1)
            && b.iter().filter(|x| !gone(x)).all(|&x| side(x) == 1)
    };
    let count = pieces.len();
    for i in 0..count {
        for j in i + 1..count {
            let (Some((a, _)), Some((b, _))) = (pieces.get(i), pieces.get(j)) else {
                return false;
            };
            let next = j == i + 1;
            let wraps = closed && count > 2 && i == 0 && j == count - 1;
            if next || wraps {
                // `first` ends at the join, `then` starts there.
                let (first, then) = if next { (a, b) } else { (b, a) };
                let (Some(&o), Some(&before), Some(&after)) = (
                    first.last(),
                    first.get(first.len().wrapping_sub(2)),
                    then.get(1),
                ) else {
                    return false;
                };
                let (Some(back), Some(on)) =
                    (flat(before - o).normalized(), flat(after - o).normalized())
                else {
                    return false;
                };
                let n = flat(on.as_vec() - back.as_vec());
                if !apart(first, then, o, n, true) {
                    return false;
                }
            } else {
                // `lo` past `hi` along `n`, each dot cleared by its rounding.
                let below = |lo: &[Vec3], hi: &[Vec3], n: Vec3| {
                    let ln = l1(n);
                    let top = lo
                        .iter()
                        .map(|&x| x.dot(n) + e * mag(x) * ln)
                        .fold(f64::NEG_INFINITY, f64::max);
                    let bottom = hi
                        .iter()
                        .map(|&x| x.dot(n) - e * mag(x) * ln)
                        .fold(f64::INFINITY, f64::min);
                    top < bottom
                };
                let separated = [a, b].iter().any(|hull| {
                    hull.iter().enumerate().any(|(s, &x)| {
                        hull.iter().skip(s + 1).any(|&y| {
                            let n = v.cross(y - x);
                            below(a, b, n) || below(b, a, n)
                        })
                    })
                });
                if !separated {
                    return false;
                }
            }
        }
    }
    true
}

/// Whether the angle `t`, taken modulo a turn, lies in `interval` more than `margin` from
/// both its ends.
fn inside(t: f64, interval: Extent1d, margin: f64) -> bool {
    let lo = interval.min();
    let t = t - TAU * ((t - lo) / TAU).floor();
    t > lo + margin && t < interval.max() - margin
}

/// A face's solids (one, or for a curved face cut on its characteristic one a piece);
/// `across` is how a curved face of `body` slid crosses itself, from [`check_face`].
fn face_piece(
    body: &Brep,
    face: Face<'_>,
    step: Move,
    across: Option<Across>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Brep>, SweepSolidError> {
    match step {
        Move::Slide(v) => match across {
            Some(Across::Way(sign)) => Ok(vec![moved_piece(face, step, sign, cx, budget)?]),
            Some(Across::Cut(tools)) => cut_pieces(body, face, step, &tools, cx, budget),
            None => Ok(vec![prism(face, v, cx)?.ok_or(
                SweepSolidError::Defect {
                    why: "a checked face's prism is flat",
                },
            )?]),
        },
        Move::Turn {
            origin,
            axis,
            angle,
        } => {
            if let Some(Across::Cut(tools)) = across {
                return cut_pieces(body, face, step, &tools, cx, budget);
            }
            let (n, _) = normals(face)?;
            let zone = cx.doc.resolution().zone().mm();
            let (corners, _, holds) = meridian(face, n, origin, axis, zone)?;
            if !holds {
                let sign = transverse(&corners, n, origin, axis, zone).ok_or_else(|| {
                    SweepSolidError::Unsupported(SweepSolidUnsupported::OffMeridian {
                        face: face.id(),
                    })
                })?;
                return Ok(vec![moved_piece(
                    face,
                    step,
                    sign * angle.signum(),
                    cx,
                    budget,
                )?]);
            }
            // The region in the meridian plane: the frame's y the axis, its z the face's
            // normal, so its x runs out from the axis in the face's plane.
            let frame = Frame::new(origin, n, axis.cross(n)).ok_or(SweepSolidError::Defect {
                why: "a meridian frame has parallel axes",
            })?;
            let region = face_region(face, &frame, cx.doc.resolution())?;
            let turn = if angle.abs() >= TAU {
                Turn::Full
            } else if angle > 0.0 {
                Turn::Partial {
                    from: 0.0,
                    to: angle,
                }
            } else {
                Turn::Partial {
                    from: angle,
                    to: 0.0,
                }
            };
            Ok(vec![revolve(&region, &frame, turn, cx)?.body])
        }
    }
}

/// The solids of a face of `body` that the move carries across itself both ways: a curved
/// face slid ([`slid_across`]) or a planar face turned about an axis off its plane
/// ([`straddled`]). The face is cut on `tools` (in a copy of `body`), where the move changes
/// way: its characteristic under a slide (where `n . v` changes sign), the plane through the
/// axis where the crossing rate `f` changes sign under a turn. Each patch of pieces moving one
/// way then sweeps the solid between it and its moved copy ([`moved_patch`]); the patches'
/// solids overlap one another, which the cellular merge resolves.
///
/// **Each patch's solid is one to one.** Under a slide `n . v` keeps one sign on a piece, zero
/// only on its cut edges, so a line along `v` meets the pieces moving one way at most once
/// ([`slid_across`]'s argument, the pin's `prism_embeds` for a quadric piece). Under a turn an
/// orbit circle meets the face's plane at most twice, crossing it in opposite senses, so at
/// most once where `f` has one sign; a piece's volume is `|angle| |f(c)| A` (`c` its centroid,
/// `A` its area), as [`moved_piece`]'s. Pieces moving one way that share an edge (the face's
/// seam, cut apart from it) are one patch, the edge sweeping inside it; pieces apart are
/// patches apart. Each piece moves to its front where the move crosses it that way at a point
/// inside it ([`sense`]).
///
/// # Errors
///
/// The cut's errors ([`SweepSolidError::Boolean`]); for a piece whose sense no point inside
/// it decides, [`SweepSolidUnsupported::CurvedSlide`] under a slide and
/// [`SweepSolidUnsupported::OffMeridian`] under a turn; and [`moved_patch`]'s.
fn cut_pieces(
    body: &Brep,
    face: Face<'_>,
    step: Move,
    tools: &[Surface],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Brep>, SweepSolidError> {
    let id = face.id();
    let undecided = || match step {
        Move::Slide(_) => SweepSolidUnsupported::CurvedSlide { face: id },
        Move::Turn { .. } => SweepSolidUnsupported::OffMeridian { face: id },
    };
    let tools: Vec<Tool<'_>> = tools.iter().map(Tool::Surface).collect();
    let cut = split_faces(body, &[id], &tools, cx)?;
    let ids = cut
        .changes
        .faces
        .split_of(id)
        .map_or_else(|| vec![id], |s| s.pieces.clone());
    let mut pieces: Vec<(Face<'_>, f64)> = Vec::with_capacity(ids.len());
    for f in ids {
        let piece = cut.body.face(f).ok_or(SweepSolidError::Defect {
            why: "a cut face's piece is gone",
        })?;
        let sign = sense(piece, step).ok_or_else(|| SweepSolidError::Unsupported(undecided()))?;
        pieces.push((piece, sign));
    }
    // Patches: the pieces moving one way, joined where two share an edge. A piece joins
    // every patch it shares an edge with, merged in place of the first.
    let mut patches: Vec<Vec<(Face<'_>, f64)>> = Vec::with_capacity(2);
    for piece in pieces {
        let shares = |p: &(Face<'_>, f64)| {
            (p.1 > 0.0) == (piece.1 > 0.0)
                && p.0
                    .uses()
                    .any(|u| piece.0.uses().any(|w| w.edge().id() == u.edge().id()))
        };
        let mut joined: Option<usize> = None;
        let mut kept: Vec<Vec<(Face<'_>, f64)>> = Vec::with_capacity(patches.len() + 1);
        for patch in patches {
            match joined {
                Some(k) if patch.iter().any(shares) => {
                    if let Some(first) = kept.get_mut(k) {
                        first.extend(patch);
                    }
                }
                None if patch.iter().any(shares) => {
                    joined = Some(kept.len());
                    kept.push(patch);
                }
                _ => kept.push(patch),
            }
        }
        match joined.and_then(|k| kept.get_mut(k)) {
            Some(first) => first.push(piece),
            None => kept.push(vec![piece]),
        }
        patches = kept;
    }
    let mut solids = Vec::with_capacity(patches.len());
    for one in &patches {
        cx.stop.check().map_err(MakeError::from)?;
        solids.push(moved_patch(one, step, cx, budget)?);
    }
    Ok(solids)
}

/// The way the move carries `face` across itself at a point inside it, read at the face's
/// inner points in turn until one decides beyond a billionth (`sweep_envelope`'s `leads_by`
/// test, without the material side): `+1` towards the front of its surface's normal `n`, `-1`
/// away. Under a slide by `v` the sign of `n . v`; under a turn the sign of the crossing rate
/// `(p - origin) . (n x axis)` (relative to `p`'s distance from `origin`) times the angle's.
/// `None` where no inner point decides.
fn sense(face: Face<'_>, step: Move) -> Option<f64> {
    let s = face.surface();
    let rate = |uv| {
        let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
        Some(match step {
            Move::Slide(v) => (n.dot(v), 1e-9 * v.length()),
            Move::Turn {
                origin,
                axis,
                angle,
            } => {
                let d = s.point(uv) - origin;
                (d.dot(n.cross(axis)) * angle.signum(), 1e-9 * d.length())
            }
        })
    };
    face.inner_uv()
        .into_iter()
        .chain(face.record().inner_uvs())
        .filter_map(rate)
        .find(|(f, tol)| f.abs() > *tol)
        .map(|(f, _)| f.signum())
}

/// The solid the planar `face` sweeps turning by `angle` (positive) about the line through
/// `origin` along the unit `axis`, moving to its front where `s` is positive: [`moved_piece`]
/// under a turn, for the whole-body turn's front faces (`sweep_turn_planes`). The caller has
/// decided that the turn crosses the face's plane one way over the face.
pub(crate) fn turned_piece(
    face: Face<'_>,
    origin: Point3,
    axis: Vec3,
    angle: f64,
    s: f64,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, SweepSolidError> {
    moved_piece(
        face,
        Move::Turn {
            origin,
            axis,
            angle,
        },
        s,
        cx,
        budget,
    )
}

/// The solid a connected patch of planar `faces` of one body sweeps turning by `angle`
/// (positive) about the line through `origin` along the unit `axis`, each face moving to its
/// front where its `s` is positive: [`moved_piece`] over the patch, its walls only on the
/// patch's boundary. The caller has proved every orbit meets the patch at most once
/// (`sweep_turn_planes::meets_once`), which makes the patch's prism one to one.
pub(crate) fn turned_patch(
    faces: &[(Face<'_>, f64)],
    origin: Point3,
    axis: Vec3,
    angle: f64,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, SweepSolidError> {
    moved_patch(
        faces,
        Move::Turn {
            origin,
            axis,
            angle,
        },
        cx,
        budget,
    )
}

/// The solid a face sweeps between itself and its moved copy, moving to its front where `s`
/// is positive: the pin's `non_manifold_sweep_with` of a face, the face, its moved copy and
/// the surface each edge sweeps, joined along the paths of its vertices. Under a turn the
/// face is planar, turned short of a whole turn about an axis its plane does not hold,
/// crossing the plane one way ([`transverse`]), and its walls are surfaces of revolution
/// ([`turned_surface`]); under a slide it is a curved face crossing itself one way
/// ([`slid_across`], which proves the piece one to one), and its walls are slid surfaces
/// ([`slid_surface`]), a seam adding none.
///
/// **Its faces meet only where they are built to.** `Phi(p, t) = R(t) p`, `p` in the face
/// and `t` between `0` and `angle`, is one to one: two points of one orbit circle on the
/// plane cross it in opposite senses, so at most one of them is in the face (which crosses
/// one way, [`transverse`]), and a point comes back to itself only after a whole turn. Its
/// `t` derivative leaves the plane, so it is regular. The solid is its image, bounded by
/// the face's images at both ends and its edges' images between: the walls meet only on
/// their vertices' arcs, and the caps only on their own edges. A face off the axis keeps
/// every vertex off it (on the axis `f = 0`). The volume is `|angle| |f(c)| A`, `c` the
/// face's centroid and `A` its area (`f` linear and one-signed).
fn moved_piece(
    face: Face<'_>,
    step: Move,
    s: f64,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, SweepSolidError> {
    moved_patch(&[(face, s)], step, cx, budget)
}

/// The solid the face `face` of a body cut on its characteristics sweeps slid by `v`, moving
/// to its front where `s` is positive: [`moved_piece`] under the slide, for the whole-body
/// slide's leading faces (`sweep_envelope`'s prism route, the pin's `assemble` of one front
/// face). The caller has cut the face so that `v . n` keeps one sign over it, zero only on
/// its cut edges: a line along `v` then meets a plane or a quadric face at most once (as
/// [`slid_across`] argues; a line along the cut edge touches the face there), so the piece
/// is one to one (the pin's `prism_embeds` for a plane, cylinder, cone or sphere).
pub(crate) fn slid_piece(
    face: Face<'_>,
    v: Vec3,
    s: f64,
    cx: &Cx<'_>,
) -> Result<Brep, SweepSolidError> {
    // a slid wall asks for none of it
    moved_piece(face, Move::Slide(v), s, cx, &mut cx.budget())
}

/// [`moved_piece`] of a patch of faces of one body, each with its own `s`: an edge two of the
/// faces share is swept inside the patch's solid (its copies and paths, no wall), so walls
/// stand only on the patch's boundary. One face is [`moved_piece`] itself. Under a turn the
/// caller proves the patch one to one (every orbit meets it at most once).
fn moved_patch(
    faces: &[(Face<'_>, f64)],
    step: Move,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, SweepSolidError> {
    let doc = cx.doc;
    let zone = doc.resolution().zone().mm();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let region = draft.add_region(true).map_err(MakeError::from)?;
    let solid = draft
        .add_shell(ShellRecord::new(region))
        .map_err(MakeError::from)?;
    let sides = |front_out: bool| {
        if front_out {
            [outside, solid]
        } else {
            [solid, outside]
        }
    };
    let off = || SweepSolidError::Defect {
        why: "a face off the axis has a vertex on it",
    };
    // an edge of two of the patch's faces: swept inside the patch's solid
    let shared = |fi: usize, e: EdgeId| {
        faces
            .iter()
            .enumerate()
            .any(|(j, (f, _))| j != fi && f.uses().any(|u| u.edge().id() == e))
    };
    // A pole (a collapsed edge) sweeps nothing: no wall stands on it, and its vertex keeps a
    // path only where an edge with a wall ends there (the pin's `assemble` keeps a pole as a
    // vertex loop, with no wall).
    let pole = |face: Face<'_>, e: EdgeId| {
        face.uses()
            .any(|u| u.edge().id() == e && matches!(u.edge().shape(), EdgeShape::Collapsed))
    };
    let inner = |fi: usize, face: Face<'_>, e: EdgeId| match step {
        _ if pole(face, e) => true,
        Move::Slide(_) => seam(face, e) || shared(fi, e),
        Move::Turn { .. } => shared(fi, e),
    };
    // The vertices on an edge that stands a wall: only these sweep a path (a wall's side);
    // a vertex inside the patch has its moved copy alone.
    let mut rim: Vec<VertexId> = Vec::new();
    for (fi, &(face, _)) in faces.iter().enumerate() {
        for u in face.uses() {
            if !inner(fi, face, u.edge().id()) {
                rim.extend(u.edge().ends());
            }
        }
    }
    let mut paths = Paths::new(step);
    let affine = paths.affine()?;
    let mut copies: Vec<(VertexId, VertexId)> = Vec::new();
    // the moved copies of the vertices inside the patch
    let mut lone: Vec<(VertexId, VertexId)> = Vec::new();
    // each edge's near and far copies, made at its first use, and the face that made them
    let mut seen: Vec<(EdgeId, EdgeId, EdgeId, usize)> = Vec::new();
    for (fi, &(face, s)) in faces.iter().enumerate() {
        let (mut near_loops, mut far_loops) = (Vec::new(), Vec::new());
        for lp in face.loops() {
            let (mut near_loop, mut far_loop) = (Vec::new(), Vec::new());
            for u in lp.uses() {
                cx.stop.check().map_err(MakeError::from)?;
                let edge = u.edge();
                if let Some(&(_, near, far, by)) = seen.iter().find(|(e, ..)| *e == edge.id()) {
                    if let (Move::Turn { .. }, true) = (step, by == fi) {
                        // an edge used twice by a planar face (a slit) would sweep two walls
                        // on one surface
                        return Err(SweepSolidError::Unsupported(
                            SweepSolidUnsupported::OffMeridian { face: face.id() },
                        ));
                    }
                    // a seam, or an edge two faces of the patch share: its sweep lies inside
                    // the piece, between the two sides of it
                    near_loop.push((near, u.sense()));
                    far_loop.push((far, u.sense()));
                    continue;
                }
                if let EdgeShape::Collapsed = edge.shape() {
                    // a pole: collapsed at its vertex's copy and at that copy moved
                    let [a, _] = edge.ends();
                    let x = edge.start().point();
                    let va = copied(&mut draft, &mut copies, a, x)?;
                    let fa = if rim.contains(&a) {
                        paths.of(&mut draft, va, x, zone)?.0.ok_or_else(off)?.far
                    } else if let Some(&(_, w)) = lone.iter().find(|(u, _)| *u == a) {
                        w
                    } else {
                        let w = draft
                            .add_vertex(VertexRecord::new(affine.apply(x)))
                            .map_err(MakeError::from)?;
                        lone.push((a, w));
                        w
                    };
                    let near = draft
                        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [va, va]))
                        .map_err(MakeError::from)?;
                    let far = draft
                        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [fa, fa]))
                        .map_err(MakeError::from)?;
                    seen.push((edge.id(), near, far, fi));
                    near_loop.push((near, u.sense()));
                    far_loop.push((far, u.sense()));
                    continue;
                }
                // a seam's sweep, or that of an edge two of the patch's faces share, lies
                // inside the piece: its copies and paths, but no wall
                let (curve, interval, surface) = match step {
                    _ if inner(fi, face, edge.id()) => {
                        let EdgeShape::Curve { curve, interval } = edge.shape() else {
                            return Err(SweepSolidError::Defect {
                                why: "a selected face's edge is collapsed",
                            });
                        };
                        (curve.clone(), *interval, None)
                    }
                    Move::Slide(v) => {
                        let (c, i, s) = slid_wall(edge, v, zone)?;
                        (c, i, Some(s))
                    }
                    Move::Turn { origin, axis, .. } => {
                        let (c, i, s) = wall(edge, origin, axis, cx, budget)?;
                        (c, i, Some(s))
                    }
                };
                let [a, b] = edge.ends();
                let (p, q) = (edge.start().point(), edge.end().point());
                let va = copied(&mut draft, &mut copies, a, p)?;
                let vb = copied(&mut draft, &mut copies, b, q)?;
                let near = draft
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: curve.clone(),
                            interval,
                        },
                        [va, vb],
                    ))
                    .map_err(MakeError::from)?;
                // a vertex's path where it is on the rim, else its moved copy alone
                let mut end = |v: VertexId, dv: VertexId, x: Point3| {
                    if rim.contains(&v) {
                        let path = paths.of(&mut draft, dv, x, zone)?.0.ok_or_else(off)?;
                        Ok::<_, SweepSolidError>((path.far, Some(path)))
                    } else if let Some(&(_, w)) = lone.iter().find(|(u, _)| *u == v) {
                        Ok((w, None))
                    } else {
                        let w = draft
                            .add_vertex(VertexRecord::new(affine.apply(x)))
                            .map_err(MakeError::from)?;
                        lone.push((v, w));
                        Ok((w, None))
                    }
                };
                let (fa, pa) = end(a, va, p)?;
                let (fb, pb) = if a == b { (fa, pa) } else { end(b, vb, q)? };
                let (turned, shift) = curve.transformed(&affine).map_err(MakeError::from)?;
                let far_interval = shift.extent(interval).ok_or(SweepSolidError::Defect {
                    why: "a turned edge's interval overflows",
                })?;
                let far = draft
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: turned,
                            interval: far_interval,
                        },
                        [fa, fb],
                    ))
                    .map_err(MakeError::from)?;
                seen.push((edge.id(), near, far, fi));
                near_loop.push((near, u.sense()));
                far_loop.push((far, u.sense()));
                let (Some(surface), Some(pa), Some(pb)) = (surface, pa, pb) else {
                    continue;
                };
                // The wall's loop, counter-clockwise about `t x w` (`t` the edge's direction, `w`
                // the motion's at its middle), turned to run counter-clockwise about its front.
                let mut uses = vec![
                    (near, Sense::Forward),
                    (pb.edge, pb.sense),
                    (far, Sense::Reversed),
                    (pa.edge, pa.sense.reversed()),
                ];
                let mid = 0.5 * (interval.min() + interval.max());
                let x = curve.point(mid);
                let t = curve
                    .tangent_dir(mid, Approach::Above)
                    .ok_or(SweepSolidError::Defect {
                        why: "a turned edge has no direction at its middle",
                    })?
                    .as_vec();
                let w = match step {
                    Move::Slide(v) => v,
                    Move::Turn {
                        origin,
                        axis,
                        angle,
                    } => axis.cross(x - origin) * angle.signum(),
                };
                let uv = surface
                    .invert(x, None, None, &mut cx.budget(), cx.stop)
                    .map_err(MakeError::from)?
                    .into_foot()
                    .at;
                let front = surface
                    .normal(uv, [Approach::Above; 2])
                    .ok_or(SweepSolidError::Defect {
                        why: "a turned edge's surface has no normal at its middle",
                    })?
                    .as_vec();
                let along = front.dot(t.cross(w));
                if along < 0.0 {
                    uses.reverse();
                    for u in &mut uses {
                        u.1 = u.1.reversed();
                    }
                }
                // `t x w` points out of the solid where the use runs with the edge and the face
                // moves to its front, or neither: the face lies left of its use seen from its
                // front `n`, so its outward side there is `t_use x n`, and `(t x w) . (t x n) =
                // |t|^2 (w . n)`.
                let with = if u.sense() == Sense::Forward {
                    1.0
                } else {
                    -1.0
                };
                let records = draft
                    .exact_loops(&surface, &[uses], doc)
                    .map_err(MakeError::from)?;
                draft
                    .add_face(FaceRecord::new(
                        surface,
                        sides(along * with * s > 0.0),
                        records,
                    ))
                    .map_err(MakeError::from)?;
            }
            near_loops.push(near_loop);
            far_loops.push(far_loop);
        }
        // The face moves to its front (`s > 0`): its own copy faces into the solid, the
        // turned one out of it.
        let base = face.surface().clone();
        let records = draft
            .exact_loops(&base, &near_loops, doc)
            .map_err(MakeError::from)?;
        draft
            .add_face(FaceRecord::new(base, sides(s < 0.0), records))
            .map_err(MakeError::from)?;
        let (end, _) = face
            .surface()
            .transformed(&affine)
            .map_err(MakeError::from)?;
        let records = draft
            .exact_loops(&end, &far_loops, doc)
            .map_err(MakeError::from)?;
        draft
            .add_face(FaceRecord::new(end, sides(s > 0.0), records))
            .map_err(MakeError::from)?;
    }
    let (body, _) = draft
        .finish(doc)
        .map_err(|un| SweepSolidError::Finish(un.cause))?;
    Ok(body)
}

/// The draft's copy of the face's vertex `v` at `p`, made the first time.
fn copied(
    draft: &mut Draft,
    made: &mut Vec<(VertexId, VertexId)>,
    v: VertexId,
    p: Point3,
) -> Result<VertexId, SweepSolidError> {
    if let Some(&(_, w)) = made.iter().find(|(u, _)| *u == v) {
        return Ok(w);
    }
    let w = draft
        .add_vertex(VertexRecord::new(p))
        .map_err(MakeError::from)?;
    made.push((v, w));
    Ok(w)
}

/// The shell of the outside next to `face`, if either side of it is outside.
fn void_shell(face: Face<'_>) -> Option<ShellId> {
    [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .map(|side| face.shell(side))
        .find(|sh| !sh.region().is_solid())
        .map(scx_brep::Shell::id)
}

/// The shell of the outside a new piece at the edge `e` of `body` joins.
fn shell_at_edge(body: &Brep, e: EdgeId) -> Result<ShellId, SweepSolidError> {
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a selected edge is gone from the cells",
    })?;
    for fin in edge.fins() {
        if let Some(sh) = body.face(fin.face).and_then(void_shell) {
            return Ok(sh);
        }
    }
    // A wire edge: the shell that holds it.
    body.shells()
        .find(|sh| sh.record().wires.contains(&e))
        .map(scx_brep::Shell::id)
        .ok_or(SweepSolidError::Defect {
            why: "a selected edge has no outside beside it",
        })
}

/// The shell of the outside a new edge at the vertex `v` of `body` joins.
fn shell_at_vertex(body: &Brep, v: VertexId) -> Result<ShellId, SweepSolidError> {
    if let Some(e) = body.edges().find(|e| e.ends().contains(&v)) {
        return shell_at_edge(body, e.id());
    }
    body.shells()
        .find(|sh| sh.record().lone_vertices.contains(&v))
        .map(scx_brep::Shell::id)
        .ok_or(SweepSolidError::Defect {
            why: "a selected vertex has no shell",
        })
}

/// A straight edge from `a` to `b`, over `[0, 1]`.
fn segment(
    draft: &mut Draft,
    a: VertexId,
    p: Point3,
    b: VertexId,
    q: Point3,
) -> Result<EdgeId, SweepSolidError> {
    let line = Line::new(p, q - p).map_err(MakeError::from)?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(SweepSolidError::Defect {
        why: "the unit interval",
    })?;
    Ok(draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit,
            },
            [a, b],
        ))
        .map_err(MakeError::from)?)
}

/// The edge a vertex sweeps: a use of it from the vertex, and the vertex's moved place (the
/// vertex itself for a whole turn).
#[derive(Debug, Clone, Copy)]
struct Path {
    edge: EdgeId,
    sense: Sense,
    far: VertexId,
}

/// The vertices' sweeps, each written once: a vertex two selected edges share, or one
/// selected with its edge, sweeps one edge (the pin's topology sweep sweeps each vertex once).
struct Paths {
    step: Move,
    made: Vec<(VertexId, Option<Path>)>,
}

impl Paths {
    const fn new(step: Move) -> Self {
        Self {
            step,
            made: Vec::new(),
        }
    }

    /// Whether the motion is a whole turn or more: the moved edge is the edge itself.
    fn whole(&self) -> bool {
        matches!(self.step, Move::Turn { angle, .. } if angle.abs() >= TAU)
    }

    /// The path of the vertex `v` at `p`, written onto `draft` the first time (`None` for a
    /// vertex on the axis, which stays), and whether this call wrote it.
    fn of(
        &mut self,
        draft: &mut Draft,
        v: VertexId,
        p: Point3,
        zone: f64,
    ) -> Result<(Option<Path>, bool), SweepSolidError> {
        if let Some(&(_, path)) = self.made.iter().find(|(w, _)| *w == v) {
            return Ok((path, false));
        }
        let path = match self.step {
            Move::Slide(d) => {
                let far = draft
                    .add_vertex(VertexRecord::new(p + d))
                    .map_err(MakeError::from)?;
                Some(Path {
                    edge: segment(draft, v, p, far, p + d)?,
                    sense: Sense::Forward,
                    far,
                })
            }
            Move::Turn {
                origin,
                axis,
                angle,
            } => {
                if off_axis(p, origin, axis) <= zone {
                    None
                } else {
                    Some(arc(draft, v, p, origin, axis, angle)?)
                }
            }
        };
        self.made.push((v, path));
        Ok((path, true))
    }

    /// The motion as a map of space, for an edge's moved copy.
    fn affine(&self) -> Result<Affine, SweepSolidError> {
        Ok(match self.step {
            Move::Slide(v) => Affine::translation(v),
            Move::Turn {
                origin,
                axis,
                angle,
            } => Affine::rotation(origin, axis, angle).map_err(|_| SweepSolidError::Defect {
                why: "a checked turn has no map",
            })?,
        })
    }
}

/// The arc the vertex `v` at `p` (off the axis) turns along, from `v`: a whole circle on `v`
/// alone for a whole turn or more.
fn arc(
    draft: &mut Draft,
    v: VertexId,
    p: Point3,
    origin: Point3,
    axis: Vec3,
    angle: f64,
) -> Result<Path, SweepSolidError> {
    let centre = origin + axis * (p - origin).dot(axis);
    let out = p - centre;
    let frame = Frame::new(centre, axis, out).ok_or(SweepSolidError::Defect {
        why: "a vertex's turn frame has parallel axes",
    })?;
    let circle = Circle::new(frame, Length::from_mm(out.length()), Sense::Forward)
        .map_err(MakeError::from)?;
    let whole = angle.abs() >= TAU;
    let span = angle.clamp(-TAU, TAU);
    let interval = if whole {
        Extent1d::new(0.0, TAU)
    } else {
        Extent1d::new(span.min(0.0), span.max(0.0))
    }
    .ok_or(SweepSolidError::Defect {
        why: "a turned vertex's interval",
    })?;
    // The circle runs with a positive turn: the arc starts on the vertex for one and ends
    // there for a negative turn.
    let far = if whole {
        v
    } else {
        draft
            .add_vertex(VertexRecord::new(circle.point(span)))
            .map_err(MakeError::from)?
    };
    let (ends, sense) = if angle > 0.0 {
        ([v, far], Sense::Forward)
    } else {
        ([far, v], Sense::Reversed)
    };
    let edge = draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            },
            ends,
        ))
        .map_err(MakeError::from)?;
    Ok(Path { edge, sense, far })
}

/// Writes the face the edge `e` of `body` sweeps onto `draft`, on the body's edge, in the
/// outside's shell at the edge: bounded by the edge, its end's path, its moved copy back and
/// its start's path back. A whole turn's moved copy is the edge itself, its seam; an end on
/// the axis has no path, a pole of the surface (a collapsed edge, but in a plane).
fn attach_edge(
    body: &Brep,
    draft: &mut Draft,
    paths: &mut Paths,
    e: EdgeId,
    sweep: &EdgeSweep,
    cx: &Cx<'_>,
) -> Result<(), SweepSolidError> {
    let doc = cx.doc;
    let zone = doc.resolution().zone().mm();
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a selected edge is gone from the cells",
    })?;
    let [a, b] = edge.ends();
    let (p, q) = (edge.start().point(), edge.end().point());
    let (from_p, _) = paths.of(draft, a, p, zone)?;
    let from_q = if a == b {
        from_p
    } else {
        paths.of(draft, b, q, zone)?.0
    };
    let copy = if paths.whole() {
        e
    } else {
        let (moved, shift) = sweep
            .curve
            .transformed(&paths.affine()?)
            .map_err(MakeError::from)?;
        let far = shift
            .extent(sweep.interval)
            .ok_or(SweepSolidError::Defect {
                why: "a swept edge's interval overflows",
            })?;
        let ends = [from_p.map_or(a, |w| w.far), from_q.map_or(b, |w| w.far)];
        draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: moved,
                    interval: far,
                },
                ends,
            ))
            .map_err(MakeError::from)?
    };
    let plane = matches!(sweep.surface, Surface::Plane(_));
    let mut uses = vec![(e, Sense::Forward)];
    rim(draft, &mut uses, from_q, b, Sense::Forward, plane)?;
    uses.push((copy, Sense::Reversed));
    rim(draft, &mut uses, from_p, a, Sense::Reversed, plane)?;
    // The loop runs counter-clockwise seen from the surface's front when the front is
    // `t x w`: `t` the edge's direction and `w` the motion's at the edge's middle.
    let s = 0.5 * (sweep.interval.min() + sweep.interval.max());
    let x = sweep.curve.point(s);
    let t = sweep
        .curve
        .tangent_dir(s, Approach::Above)
        .ok_or(SweepSolidError::Defect {
            why: "a swept edge has no direction at its middle",
        })?
        .as_vec();
    let w = match paths.step {
        Move::Slide(v) => v,
        Move::Turn {
            origin,
            axis,
            angle,
        } => axis.cross(x - origin) * angle.signum(),
    };
    let uv = sweep
        .surface
        .invert(x, None, None, &mut cx.budget(), cx.stop)
        .map_err(MakeError::from)?
        .into_foot()
        .at;
    let front = sweep
        .surface
        .normal(uv, [Approach::Above; 2])
        .ok_or(SweepSolidError::Defect {
            why: "a swept edge's surface has no normal at its middle",
        })?
        .as_vec();
    if front.dot(t.cross(w)) < 0.0 {
        uses.reverse();
        for u in &mut uses {
            u.1 = u.1.reversed();
        }
    }
    let shell = shell_at_edge(body, e)?;
    let records = draft
        .exact_loops(&sweep.surface, &[uses], doc)
        .map_err(MakeError::from)?;
    draft
        .add_face(FaceRecord::new(
            sweep.surface.clone(),
            [shell, shell],
            records,
        ))
        .map_err(MakeError::from)?;
    // A sheet ends at the edge and at its ends' paths, so its fins go in among the others
    // there by angle.
    order_fins(draft, e, true, zone).map_err(SweepSolidError::Boolean)?;
    for w in [from_p, from_q].into_iter().flatten() {
        order_fins(draft, w.edge, true, zone).map_err(SweepSolidError::Boolean)?;
    }
    Ok(())
}

/// Pushes the use of a face's loop at the vertex `v`: its path in `sense` (against the
/// path's own when `Reversed`), or for a vertex on the axis a collapsed edge of the face's
/// own, none for a plane, which passes through it.
fn rim(
    draft: &mut Draft,
    uses: &mut Vec<(EdgeId, Sense)>,
    path: Option<Path>,
    v: VertexId,
    sense: Sense,
    plane: bool,
) -> Result<(), SweepSolidError> {
    match path {
        Some(w) => uses.push((
            w.edge,
            if sense == Sense::Forward {
                w.sense
            } else {
                w.sense.reversed()
            },
        )),
        None if plane => {}
        None => {
            let pole = draft
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .map_err(MakeError::from)?;
            uses.push((pole, Sense::Forward));
        }
    }
    Ok(())
}

/// Writes the edge the vertex `v` of `body` sweeps onto `draft`, as a wire from the vertex
/// in the outside's shell at it, unless a selected edge's face already took it.
fn attach_vertex(
    body: &Brep,
    draft: &mut Draft,
    paths: &mut Paths,
    v: VertexId,
    zone: f64,
) -> Result<(), SweepSolidError> {
    let p = body
        .vertex(v)
        .ok_or(SweepSolidError::Defect {
            why: "a selected vertex is gone from the cells",
        })?
        .point();
    let (path, fresh) = paths.of(draft, v, p, zone)?;
    let path = path.ok_or(SweepSolidError::Defect {
        why: "a vertex on the axis passed its check",
    })?;
    if fresh {
        let shell = shell_at_vertex(body, v)?;
        draft
            .shell_mut(shell)
            .ok_or(SweepSolidError::Defect {
                why: "the outside's shell is gone",
            })?
            .wires
            .push(path.edge);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::PI;

    /// The radius 2 circle about `(0, 0, 4)` in the plane `z = 4`, as its exact form over
    /// `[a, b]`.
    fn circle_form(a: f64, b: f64) -> scx_nurbs::NurbsCurve<3> {
        let frame = Frame::new(Point3::new(0.0, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
        c.nurbs_over(Extent1d::new(a, b).unwrap()).unwrap()
    }

    /// A whole circle seen aslant is an ellipse, convex once round; seen along a slide in its
    /// plane it folds onto a segment.
    #[test]
    fn a_whole_circle_is_convex_across_a_slide_out_of_its_plane_only() {
        let form = circle_form(0.0, TAU);
        assert!(convex_across(&form, Vec3::new(1.0, 1.5, 2.0), true));
        assert!(convex_across(&form, Vec3::new(0.0, 0.0, -3.0), true));
        assert!(!convex_across(&form, Vec3::new(1.0, 1.5, 0.0), true));
    }

    /// Open arcs closed by their chord: a half and a three-quarter turn are convex.
    #[test]
    fn open_arcs_are_convex_with_their_chord() {
        let v = Vec3::new(1.0, -1.5, 2.0);
        assert!(convex_across(&circle_form(0.0, PI), v, false));
        assert!(convex_across(&circle_form(-0.5, 1.5 * PI), v, false));
    }

    /// An S-bend (two quarter arcs turning opposite ways) is not convex, and a cubic is not a
    /// chain of conic arcs.
    #[test]
    fn an_s_bend_and_a_cubic_are_not_convex_chains() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let s = NurbsCurve::new(
            knots,
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [1.0, 2.0, 0.0],
                [2.0, 2.0, 0.0],
            ],
            None,
        )
        .unwrap();
        assert!(!convex_across(&s, Vec3::Z, false));
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cubic = NurbsCurve::new(
            knots,
            vec![[0.0; 3], [1.0, 1.0, 0.0], [2.0, 1.0, 0.0], [3.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        assert!(!convex_across(&cubic, Vec3::Z, false));
    }

    /// An S with hooks: three quarters of the unit circle about `(0, 1)` from `(-1, 1)`
    /// down and round to `(0, 2)`, then three quarters of the unit circle about `(0, 3)` the
    /// other way round to `(1, 3)`, six quarter spans. Seen along `z` it turns back across
    /// its chord and turns both ways, so neither of the first two proofs holds; it meets
    /// itself nowhere, which the span-by-span proof shows. Seen along a slide in its plane
    /// it folds, and is not proved.
    #[test]
    fn a_hooked_s_is_proved_simple_span_by_span() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let knots = KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 5.0, 5.0, 6.0, 6.0, 6.0,
            ],
        )
        .unwrap();
        let pts = [
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
            [-1.0, 2.0],
            [-1.0, 3.0],
            [-1.0, 4.0],
            [0.0, 4.0],
            [1.0, 4.0],
            [1.0, 3.0],
        ];
        let weights = (0..pts.len())
            .map(|i| if i % 2 == 1 { s } else { 1.0 })
            .collect();
        let hook = NurbsCurve::new(
            knots,
            pts.iter().map(|&[x, y]| [x, y, 0.0]).collect(),
            Some(weights),
        )
        .unwrap();
        let v = Vec3::new(0.5, -0.25, 2.0);
        assert!(!convex_across(&hook, v, false));
        let chord = Vec3::new(2.0, 2.0, 0.0);
        let across = chord - v * (chord.dot(v) / v.dot(v));
        let len = across.length();
        assert!(!monotone_along(&hook, across * (1.0 / len), Point3::ORIGIN));
        assert!(simple_across(&hook, v, false));
        assert!(simple_across(&hook, Vec3::Z, false));
        assert!(!simple_across(&hook, Vec3::new(1.0, 0.0, 0.0), false));
    }

    /// The hook cubic of the scx-make test `a_cubic_that_turns_back_across_its_chord_sweeps_
    /// its_extrusion`, slid `(0.5, -0.25, 2)`: not one way across its chord, not a conic
    /// chain, proved simple span by span.
    #[test]
    fn a_hook_cubic_is_proved_by_the_third_proof_only() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let hook = NurbsCurve::new(
            knots,
            vec![
                [0.0, 0.0, 4.0],
                [6.0, 0.0, 4.0],
                [6.0, 1.5, 4.0],
                [5.0, 2.1, 4.0],
            ],
            None,
        )
        .unwrap();
        let v = Vec3::new(0.5, -0.25, 2.0);
        let chord = Vec3::new(5.0, 2.1, 0.0);
        let across = chord - v * (chord.dot(v) / v.dot(v));
        let len = across.length();
        assert!(!monotone_along(&hook, across * (1.0 / len), Point3::ORIGIN));
        assert!(!convex_across(&hook, v, false));
        assert!(simple_across(&hook, v, false));
    }

    /// Seen along `z`, a polyline whose first and third legs cross, and a cubic with a loop
    /// (its tangent turning past a half turn), are not proved simple.
    #[test]
    fn a_crossing_or_looping_curve_is_not_proved_simple() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let z = NurbsCurve::new(
            knots,
            vec![
                [0.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, -1.0, 0.0],
            ],
            None,
        )
        .unwrap();
        assert!(!simple_across(&z, Vec3::Z, false));
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let looped = NurbsCurve::new(
            knots,
            vec![[0.0; 3], [3.0, 3.0, 0.0], [-1.0, 3.0, 0.0], [2.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        assert!(!simple_across(&looped, Vec3::Z, false));
    }

    /// The part `range` of a stored spline, read about the upright line through `at`.
    fn read(
        form: &scx_nurbs::NurbsCurve<3>,
        range: [f64; 2],
        at: [f64; 2],
        work: &mut Work<'_>,
    ) -> Result<Spline, SweepSolidError> {
        let flat = Flat::Stored { form, range };
        let origin = Point3::new(at[0], at[1], 0.0);
        Ok(Spline::new(&flat, origin, Vec3::Z, 1e-5, work)?.unwrap())
    }

    /// [`one_way`] over `range` about the upright line through `at`, and the units it spent.
    fn told_over(form: &scx_nurbs::NurbsCurve<3>, range: [f64; 2], at: [f64; 2]) -> (bool, u64) {
        let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
        let mut work = Work::new(&mut budget, &stop);
        let spline = read(form, range, at, &mut work).unwrap();
        let way = one_way(spline, &mut work).unwrap();
        (way, budget.used())
    }

    fn told(form: &scx_nurbs::NurbsCurve<3>, at: [f64; 2]) -> (bool, u64) {
        let over = form.domain();
        told_over(form, [over.min(), over.max()], at)
    }

    /// A curve in the plane `z = 0`.
    fn flat_form(
        knots: &[f64],
        degree: usize,
        points: &[[f64; 2]],
        weights: Option<&[f64]>,
    ) -> scx_nurbs::NurbsCurve<3> {
        scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(degree, knots.to_vec()).unwrap(),
            points.iter().map(|&[x, y]| [x, y, 0.0]).collect(),
            weights.map(<[f64]>::to_vec),
        )
        .unwrap()
    }

    /// A curve all but on a circle about the axis is told in a few readings, not one for each
    /// step of the zone along it, whichever way it goes.
    #[test]
    fn a_curve_nearly_about_the_axis_is_told_in_few_readings() {
        let whole = circle_form(0.0, 2.0 * PI);
        // from the point nearest the axis to the farthest, and a quarter past it
        let (half, past) = (circle_form(0.0, PI), circle_form(0.0, 1.5 * PI));
        for off in [6e-6, 2e-5, 1e-3, 0.1, 1.0] {
            for (form, want) in [(&half, true), (&whole, false), (&past, false)] {
                let (way, work) = told(form, [off, 0.0]);
                assert_eq!(way, want, "{off}");
                assert!(work <= 2000, "{off}: {work}");
            }
        }
        assert!(!told(&whole, [0.0, 0.0]).0);
    }

    /// A way back is summed over the stretches it takes: two quarters of a circle whose centre
    /// is 9e-6 from the axis come back by 1.8e-5 with the tangent never more than 9e-6 off
    /// square, and the last span goes out again. With 4.9e-6 they come back by less than the
    /// resolution, and the curve runs one way.
    #[test]
    fn a_slow_return_over_several_spans_is_summed() {
        let h = 0.5_f64.sqrt();
        let form = |x: f64| {
            flat_form(
                &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
                2,
                &[
                    [2.0, 0.0],
                    [2.0, 2.0],
                    [0.0, 2.0],
                    [-2.0, 2.0],
                    [-2.0, 0.0],
                    [-2.0, -2.0],
                    [-3.0, -3.0],
                ]
                .map(|[a, b]| [a + x, b + x]),
                Some(&[1.0, h, 1.0, h, 1.0, 1.0, 1.0]),
            )
        };
        for far in [0.0, 1_073_741_824.0] {
            let form = form(far);
            assert!(!told(&form, [far - 9e-6, far]).0, "{far}");
            assert!(!told(&form, [far - 1.1e-5, far]).0, "{far}");
            assert!(told(&form, [far - 4.9e-6, far]).0, "{far}");
        }
    }

    /// Far from the axis a way back lost in the coefficients' rounding is not taken for none,
    /// and a short chord keeps its direction.
    #[test]
    fn far_from_the_axis_the_rounding_is_carried() {
        let r = 274_877_906_944.0;
        let bend = flat_form(
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            2,
            &[[r, 0.0], [r - 6.103_515_625e-5, 1.0], [r, 2.0]],
            Some(&[1.0, 0.25, 0.0625]),
        );
        assert!(!told(&bend, [0.0, 0.0]).0);
        let chord = flat_form(
            &[0.0, 0.0, 1.0, 1.0],
            1,
            &[[0.0, 0.0], [0.006, 0.008]],
            None,
        );
        assert!(told(&chord, [400_000.0, -300_000.0]).0);
        let twice = flat_form(
            &[0.0, 0.0, 1.0, 1.0],
            1,
            &[[0.0, 0.0], [0.012, 0.016]],
            None,
        );
        assert!(told(&twice, [400_000.0, -300_000.0]).0);
    }

    /// An edge on a part of a spline is judged from the spline's own control points. Cut to the
    /// edge's range their rounding far out hides the way back: at `x = 2^38` the first point of
    /// the cut at .75 lands on the next control point's `x`, 1.5e-5 off.
    #[test]
    fn a_part_of_a_spline_is_read_from_its_stored_points() {
        for (far, by) in [
            (0.0, 6.103_515_625e-5),
            (274_877_906_944.0, 6.103_515_625e-5),
            (0.0, 2.384_185_791_015_625e-7),
            (1_073_741_824.0, 2.384_185_791_015_625e-7),
        ] {
            let form = flat_form(
                &[0.0, 0.0, 1.0, 2.0, 2.0],
                1,
                &[[far + by, 0.0], [far, 0.001], [far + 1.0, 0.002]],
                None,
            );
            for (start, want) in [
                (0.0, false),
                (0.25, false),
                (0.625, false),
                (0.75, false),
                (1.0, true),
                (1.5, true),
            ] {
                let said = told_over(&form, [start, 2.0], [far - 10.0, 0.0]).0;
                assert_eq!(said, want, "{far} {by} {start}");
                assert_eq!(
                    turns_back(&form, [start, 2.0], [far - 10.0, 0.0]),
                    !want,
                    "{far} {by} {start}"
                );
            }
        }
        // an edge that starts a hair before a knot keeps its direction there: a quarter of a
        // circle, going on tangent to it
        let h = 0.5_f64.sqrt();
        for far in [0.0, 1_073_741_824.0] {
            let form = flat_form(
                &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
                2,
                &[
                    [2.0, 0.0],
                    [2.0, 2.0],
                    [0.0, 2.0],
                    [-2.0, 2.0],
                    [-2.0, 0.0],
                    [-2.0, -2.0],
                    [-3.0, -3.0],
                ]
                .map(|[x, y]| [x + far, y + far]),
                Some(&[1.0, h, 1.0, h, 1.0, 1.0, 1.0]),
            );
            for start in [1.0_f64.next_down(), 1.0 - 1e-12, 1.0 - 1e-8, 1.0 - 1e-6] {
                for (end, right) in [(3.0, 0.5), (1.5, 0.5), (3.0, -0.5)] {
                    let said = told_over(&form, [start, end], [far + right, far]).0;
                    assert_eq!(said, right > 0.0, "{far} {start} {end} {right}");
                }
            }
        }
        // the way to the axis is read off the same points: the edge ends 9e-6 or 1.1e-5 from it
        let far = 1_073_741_824.0;
        let form = flat_form(
            &[0.0, 0.0, 4.0, 4.0],
            1,
            &[[far, 0.0], [far + 4.0, 0.0]],
            None,
        );
        for (gap, want) in [(9e-6, AxisSide::Meets), (1.1e-5, AxisSide::Clear)] {
            let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
            let mut work = Work::new(&mut budget, &stop);
            let spline = read(&form, [1.0 + gap, 3.0], [far + 1.0, 0.0], &mut work).unwrap();
            assert_eq!(
                clear_of_turn_axis(&spline, &mut work).unwrap(),
                want,
                "{gap}"
            );
        }
    }

    /// Whether the wall of the spline's part `range` is refused as an edge that turns back.
    fn turns_back(form: &scx_nurbs::NurbsCurve<3>, range: [f64; 2], at: [f64; 2]) -> bool {
        wall_turns_back(&Curve::Nurbs(Arc::new(form.clone())), range, at)
    }

    /// Whether the wall of the curve's part `range`, turned about the upright line through
    /// `at`, is refused as an edge that turns back.
    fn wall_turns_back(curve: &Curve, [a, b]: [f64; 2], at: [f64; 2]) -> bool {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let (mut scratch, stop, settings) = (
            Scratch::new(),
            scx_num::budget::Stop::new(),
            Settings::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let some = crate::block(&frame, [Length::from_mm(1.0); 3], &mut cx).unwrap();
        // named in a refusal only
        let edge = some.body.edges().next().unwrap().id();
        let ends = [curve.point(a), curve.point(b)];
        let made = turned_surface(
            edge,
            curve,
            Extent1d::new(a, b).unwrap(),
            ends,
            Point3::new(at[0], at[1], 0.0),
            Vec3::Z,
            &cx,
            &mut Budget::unlimited(),
        );
        match made {
            Ok(made) => made.turns_back,
            Err(SweepSolidError::Unsupported(SweepSolidUnsupported::TurnedEdge { .. })) => true,
            Err(e) => panic!("{e:?}"),
        }
    }

    /// An ellipse's arc about its centre runs one way between its vertices, whole turns along
    /// too, and folds where it passes one; likewise a hyperbola's branch and a parabola.
    #[test]
    fn a_conics_arc_is_judged_from_its_own_numbers() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let ellipse = Ellipse::new(frame, mm(2.0), mm(1.0), Sense::Forward).unwrap();
        let hyperbola = scx_curve::Hyperbola::new(frame, mm(1.0), mm(1.0), Sense::Forward).unwrap();
        let parabola = scx_curve::Parabola::new(frame, mm(1.0), Sense::Forward).unwrap();
        let ellipse = Curve::from(ellipse);
        for (range, folds) in [
            ([0.0, 0.875], false),
            ([4097.0, 4097.875], false),
            ([4097.0, 4098.5], true),
            ([4096.0, 4096.5], false),
            ([4096.0, 4097.0], true),
        ] {
            let said = wall_turns_back(&ellipse, range, [0.0, 0.0]);
            assert_eq!(said, folds, "{range:?}");
        }
        for curve in [Curve::from(hyperbola), Curve::from(parabola)] {
            for (range, folds) in [
                ([0.5, 2.0], false),
                ([-2.0, -0.5], false),
                ([-1.0, 2.0], true),
            ] {
                let said = wall_turns_back(&curve, range, [-1.0, 0.0]);
                assert_eq!(said, folds, "{curve:?} {range:?}");
            }
        }
    }

    /// Where a curve stands still (its first two control points are one) it has no direction to
    /// ask for, and is told by the stretches beside it. A straight one that goes in for hardly
    /// more than the zone before its foot has a direction all along: it is refused, however
    /// short the part past the zone.
    #[test]
    fn only_a_point_without_speed_goes_without_a_direction() {
        let still = |x: f64| {
            flat_form(
                &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                3,
                &[[0.0, 0.0], [0.0, 0.0], [x, 0.5], [3.0, 1.0]],
                None,
            )
        };
        assert!(told(&still(1.0), [-5.0, 0.0]).0);
        assert!(!told(&still(-1.0), [-5.0, 0.0]).0);
        let straight = flat_form(&[0.0, 0.0, 1.0, 1.0], 1, &[[0.0, 0.0], [1.0, 0.0]], None);
        for far in [1.0, 6e4] {
            assert!(!told(&straight, [1e-5_f64.next_up(), far]).0, "{far}");
            assert!(!told(&straight, [1.000_001e-5, far]).0, "{far}");
            assert!(told(&straight, [9.999e-6, far]).0, "{far}");
        }
    }

    /// The control points are paid for and the stop is asked before anything is read, though
    /// nothing is halved; a halving past the limit is not taken, nor charged.
    #[test]
    fn the_work_is_paid_before_it_is_done() {
        use scx_num::budget::Stop;
        use scx_num::error::ErrorKind;
        // ten thousand spans along the x axis, away from the origin
        let count = 10_001_u32;
        let mut knots = vec![0.0];
        knots.extend((0..count).map(f64::from));
        knots.push(f64::from(count - 1));
        let points: Vec<[f64; 2]> = (0..count).map(|i| [f64::from(i) + 1.0, 0.0]).collect();
        let long = flat_form(&knots, 1, &points, None);
        let run = |limit: u64, stop: &Stop, clear: bool| {
            let mut budget = Budget::new(limit);
            let mut work = Work::new(&mut budget, stop);
            let made = read(&long, [0.0, f64::from(count - 1)], [0.0, 0.0], &mut work).and_then(
                |spline| {
                    if clear {
                        clear_of_turn_axis(&spline, &mut work).map(|s| s == AxisSide::Clear)
                    } else {
                        one_way(spline, &mut work)
                    }
                },
            );
            (made.map_err(|e| e.kind()), budget.used())
        };
        for clear in [true, false] {
            let (free, set) = (Stop::new(), Stop::new());
            set.set();
            let (made, used) = run(u64::MAX, &free, clear);
            assert_eq!(made, Ok(true));
            assert!(used >= 20_000, "{used}");
            assert_eq!(run(u64::MAX, &set, clear), (Err(ErrorKind::Cancelled), 0));
            assert_eq!(run(100, &free, clear).0, Err(ErrorKind::Exhausted));
            // spent within the last of the spans
            assert_eq!(run(used - 1, &free, clear).0, Err(ErrorKind::Exhausted));
        }
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work::new(&mut budget, &stop);
        let taken = (0..=Work::MOST).take_while(|_| work.split()).count();
        assert_eq!(u32::try_from(taken).unwrap(), Work::MOST);
        assert_eq!(budget.used(), 0);
    }
}
