// Written for solidcorex. Apache-2.0.
//! Control-point editing of a NURBS face (research 88 PT22): the pin's ops `surface_cvs`
//! face half (`face_net`, `tied_points`, `move_face_cvs`, `move_face_net`, and their
//! `follow` and `splice`) and its `rebuild`, on a body.
//!
//! A face has a control net here when it lies on a NURBS surface and is that surface's
//! whole box, untrimmed: one loop, every use's pcurve an axis line on a side of the box (as
//! [`scx_make::nurbs_sheet`] makes it). Its edges are the box's sides, each the exact iso
//! curve of its side. The net is the surface's ([`FaceNet`]).
//!
//! An edit moves points of the face's net ([`NurbsSurface::with_points_moved`],
//! [`NurbsSurface::displaced`]), and the body follows, as the pin's `splice` does:
//!
//! - **Seams.** Each edge the face shares with another net face pairs the two rows along it
//!   ([`seam_twins`]); a moving point's twins move to the same place, and so on across that
//!   face's edges and its own ties, until nothing is left (the pin's `follow`). A seam whose
//!   rows are not one curve's is refused when a moving point lies on it
//!   ([`NetUnsupported::SeamMismatch`]).
//! - **Edges.** Each edge on a side whose row moved is the moved surface's iso curve there,
//!   exactly; the edited faces' pcurves are kept, exact for the moved surface too (an axis
//!   line of its box). A corner of a face's box whose net point moved moves its vertex to
//!   that point (decided from the net, as the pin does, not from coordinates).
//! - **Neighbours.** A planar face that uses a moved edge takes it while the edge's control
//!   points stay in its plane within the zone (so the curve does, by the convex hull), and
//!   gets its exact pcurves again ([`scx_brep::Draft::write_pcurves`]). A line between
//!   planar faces that a moved vertex ends runs on to it. Any other neighbour or edge is
//!   refused by name ([`NetUnsupported`]).
//!
//! A refit ([`rebuild_face`], the pin's `rebuild`) puts the face on a least-squares fit of
//! other degrees and spans over its own box, kept when a certified bound holds it within
//! the tolerance, and the body follows as above with every side moved.
//!
//! **A face on an analytic surface** (a cylinder, a cone, a sphere, a torus, a revolved or
//! extruded surface; row PF2961) is edited on its exact NURBS form over its box, as the pin
//! makes it a sheet with a net first ([`scx_make::editable_sheet`], the pin's kernel
//! `editable_sheet`): the form is in the analytic surface's own uv (the NURBS-compatible
//! one), so the face's pcurves lie on the box's sides of the form as they lay on the
//! surface (an axis line, an angle line at one height, a pole's point), and the face is a
//! net face of the form. An edit puts the face on the moved form; an edge on a side whose row
//! moved becomes the moved form's iso curve there, and the face's uses of it take the axis
//! line of that side as their pcurve (the curve's parameter is the iso's now, not the
//! angle); an edge on a side that did not move keeps its curve and its pcurve, exact on the
//! form as on the surface. A face the form does not cover whole ([`NetUnsupported::Editable`]:
//! trimmed inside its box, or a surface with no exact form) is refused by name.
//!
//! **A face on a plane** (row PF2987) is edited on the Coons spline of its edges, as the pin
//! makes it a sheet first ([`scx_make::editable_sheet`], the pin's `face_spline_sheet`): one
//! loop of three or four edges, each a side of the spline in the loop's order (`v = 0`, then
//! `u = 1`, `v = 1`, `u = 0`; a three-sided face's fourth side is a pole at its first
//! vertex), the pin's `sheet_sided_loop`. The spline is on parameters of its own, so every
//! use of the face takes a pcurve on its box: a moved edge's the side's axis line in the
//! moved iso's parameter; a kept line's or polynomial spline's the side's axis line affine in
//! its own parameter, exact (the spline's side is that curve, reparametrised affinely). A
//! kept conic or rational edge would need its rational parameter: it takes the spline's side
//! as its curve instead (the same points), and its other faces follow as a moved edge's do.
//! The pin makes the kept edges' pcurves again on the spline (fitted); scx's are exact.
//! A plane face the spline does not take (holes, other than three or four edges, a patch
//! that folds) is refused by name ([`NetUnsupported::Editable`]).
//!
//! An edit is exact: no fit, no sampling, so nothing is owed (a refit's distance is
//! certified, so nothing is owed for it either), except a plane's spline whose no-fold
//! verdict is the pin's sampled grid (where its net does not decide it): the edited face
//! owes [`Owed::CoonsFold`]. What the pin does and this does not yet: a neighbour on a
//! curved surface other than a net face (the pin refuses that too).

use std::collections::BTreeMap;
use std::sync::Arc;

use core::fmt;

use scx_brep::op::{Cx, Done, Report, marked, note_owed};
use scx_brep::{
    Absent, Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceSide, Fin,
    FinishCause, FitCause, OrientationCause, PcurveWriteError, UseGeom, VertexId,
};
use scx_curve::{AngleAxis, Curve, Curve2, CurveError, Line, Line2};
use scx_make::{EditableError, EditableUnsupported, editable_sheet};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::net_edit::{
    Falloff, Index, NetEditError, Picks, Seam, SeamMismatch, net_weights, seam_twins, tied,
};
use scx_nurbs_surface::offset_field::FieldError;
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::error::{LocalDefect, LocalError, LocalRefusal};

mod convert;
mod edit;
mod field;
mod rest;
#[cfg(test)]
mod side_tests;

pub use convert::{Converted, FaceConverted, NurbsForm, convert_faces};
pub use edit::{
    EDIT_MAX_SAMPLES, EdgeEdited, EdgeKind, EditLimits, EditReport, Edited, FaceEdited,
    FaceRebuild, NetShape, edit_faces,
};
pub use field::{field_face, field_of_moves};

/// A face's control net as an edit reads it: its surface and the side of its box each edge
/// it uses runs along (the pin's `NetFace`).
#[derive(Clone, Debug, PartialEq)]
pub struct FaceNet {
    /// The face's surface, whose net is the face's.
    pub surface: Arc<NurbsSurface<3>>,
    /// Each edge of the face's one loop with its side of the box, in the loop's order.
    pub sides: Vec<(EdgeId, Boundary)>,
    /// The net's own ties ([`NurbsSurface::net_ties`] within the body's zone): a closed
    /// surface's seam, a pole.
    pub ties: Vec<Vec<Index>>,
}

impl FaceNet {
    /// The net's rows (u indices) and columns (v indices).
    #[must_use]
    pub fn dims(&self) -> (usize, usize) {
        let net = self.surface.points();
        (net.nrows(), net.ncols())
    }

    /// The side of the box `edge` runs along.
    #[must_use]
    pub fn side(&self, edge: EdgeId) -> Option<Boundary> {
        self.sides
            .iter()
            .find(|&&(e, _)| e == edge)
            .map(|&(_, s)| s)
    }
}

/// One control point of a body: its face and its `(row, column)` (u index, v index) in that
/// face's net.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FacePoint {
    /// The face.
    pub face: FaceId,
    /// The point's u index.
    pub row: usize,
    /// The point's v index.
    pub column: usize,
}

/// An edge two net faces share, with the control points along it that are one point.
#[derive(Clone, Debug, PartialEq)]
pub struct TiedEdge {
    /// The edge.
    pub edge: EdgeId,
    /// Its two faces, in the order of the edge's uses.
    pub faces: [FaceId; 2],
    /// Each point of the first face's row along the edge with its twin on the second's, or
    /// why the rows are not one curve's control polygon.
    pub ties: Result<Vec<[FacePoint; 2]>, SeamMismatch>,
}

/// The marker for a control-net edit's [`Done`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NetMoved {}

/// A control-net edit the caller asked wrongly.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NetRefusal {
    /// The picks, places or delta the net refuses.
    Edit(NetEditError),
    /// A refit's degrees, spans or tolerance ([`rebuild_face`]): a degree of 0, no spans, a
    /// tolerance not finite or negative, or more samples than [`REBUILD_MAX_SAMPLES`].
    Rebuild,
    /// A net read ([`surface_net`]) of more points than the caller takes.
    TooLarge {
        /// The net's points, rows times columns.
        count: usize,
        /// The most the caller takes.
        max: usize,
    },
    /// The refit of `face` is farther than the tolerance from its surface at some parameter.
    PastTolerance {
        /// The face.
        face: FaceId,
        /// The certified bound of the refit's distance from the surface.
        bound: f64,
        /// The tolerance asked.
        tol: f64,
    },
    /// An edge of two refitted faces ([`edit_faces`]) with another degree or span count along
    /// it on each; or one whose faces' held rows keep knots that do not match along it (as
    /// they would have to for its two rows to be one curve).
    SpansDiffer {
        /// The edge.
        edge: EdgeId,
        /// Its faces.
        faces: [FaceId; 2],
    },
    /// More sample points than a face's refit, or an [`edit_faces`] call, takes.
    TooManySamples {
        /// The samples asked.
        samples: usize,
        /// The most taken.
        max: usize,
    },
    /// An edge to a face [`edit_faces`] was not given that the refit can neither hold
    /// exactly nor keep on that face's surface within the body's zone (its pcurve there made
    /// again and its gap from the edge bounded; the pin's `EditRefusal::HeldEdge`).
    HeldEdge {
        /// The edge.
        edge: EdgeId,
        /// The face not given.
        neighbour: FaceId,
    },
    /// An edge (or a closed face's own seam) proved less continuous after an
    /// [`edit_faces`] under [`EditLimits::keep`] than before.
    ContinuityLost {
        /// The edge.
        edge: EdgeId,
        /// The order proved before (at most G2).
        before: scx_bodyq::Order,
        /// The order proved after; `None`: not even G0.
        after: Option<scx_bodyq::Order>,
        /// The largest normal angle measured before, degrees.
        angle_before_deg: f64,
        /// The largest normal angle measured after, degrees.
        angle_after_deg: f64,
    },
    /// The edited body is inside out: a closed shell's faces, moved, enclose its region with
    /// their normals turned in (a crescent's outer wall rebuilt below its inner one; the
    /// finished body's own orientation test, the pin's solid verdict by volume sign).
    InsideOut {
        /// The volume the finish's orientation test found on the wrong side, cubic
        /// millimetres ([`scx_brep::OrientationCause::Inward`]).
        volume: f64,
    },
    /// A moved vertex comes within the body's zone of another it stood apart from (a box's
    /// top corner moved down onto its bottom one): the two would be one.
    VerticesMeet {
        /// The moved vertex.
        vertex: VertexId,
        /// The vertex it comes to.
        other: VertexId,
    },
    /// The loops of a planar face whose edges moved cross or touch, or leave a hole outside
    /// (a side of a box whose top corner is moved past the bottom one): it bounds no region
    /// of its plane.
    LoopsCross {
        /// The planar face.
        face: FaceId,
    },
    /// A moved face of a solid passes through another face of it.
    FacesCross {
        /// One face.
        face: FaceId,
        /// The other.
        other: FaceId,
    },
    /// A moved face of a solid passes through the face beside it at the edge they share: the
    /// faces round the edge change their order along it.
    EdgeCrossed {
        /// The edge.
        edge: EdgeId,
    },
    /// A moved face folds over itself.
    FaceFolds {
        /// The face.
        face: FaceId,
    },
    /// The body the edit makes fails another question of the check
    /// ([`scx_check::Finding`]) that its body passed.
    Unsound {
        /// Where the check found the fault.
        at: Entity,
    },
    /// An offset field ([`field_face`]) that moves a side of a face whose parameter range is not
    /// the one the field says it was made on: read in fractions of the range, it would move each
    /// place of the side by what was saved for another.
    RangeChanged {
        /// The face.
        face: FaceId,
        /// The field's range, `[[u0, u1], [v0, v1]]`.
        made_on: [[f64; 2]; 2],
    },
    /// An offset field ([`field_of_moves`], [`field_face`]) the net refuses: a move past the
    /// net, not finite or held by a lock; a rational net other than the field's.
    Field(FieldError),
}

/// A control-net edit this method does not make yet.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NetUnsupported {
    /// The face is not on a NURBS surface, where a NURBS surface is read as it is
    /// ([`surface_net`], [`face_net`]).
    NotNurbs(FaceId),
    /// The face is on an analytic surface whose exact NURBS form is not the face's net, or a
    /// plane whose Coons spline is not ([`scx_make::editable_sheet`]): the face is trimmed
    /// inside its box, the surface has no exact form, or the plane face has holes, other than
    /// three or four edges, or a spline that folds.
    Editable {
        /// The face.
        face: FaceId,
        /// Why.
        why: EditableUnsupported,
    },
    /// The net a plane face's edges make has a flaw the body's check refuses
    /// ([`scx_surface::nurbs_health`]): [`convert_faces`] does not put the face on it.
    Flaw {
        /// The face.
        face: FaceId,
        /// The first flaw.
        flaw: scx_surface::Flaw,
    },
    /// The face has holes.
    Holes(FaceId),
    /// A use of `edge` is not an axis line on a side of the face's box: the face is trimmed.
    Trimmed {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A knot vector of the face's surface is periodic ([`KnotVector::is_periodic`]): an
    /// edit takes clamped nets only.
    Periodic {
        /// The face.
        face: FaceId,
        /// The direction.
        axis: ParamAxis,
    },
    /// A knot vector of the face's surface is not clamped ([`KnotVector::is_clamped`]), so
    /// the net's outer lines are not the surface's boundary curves: an edit takes clamped
    /// nets only.
    Unclamped {
        /// The face.
        face: FaceId,
        /// The direction.
        axis: ParamAxis,
    },
    /// A moving point lies on `edge`, whose two faces' rows are not one curve's.
    SeamMismatch {
        /// The edge.
        edge: EdgeId,
        /// Why.
        why: SeamMismatch,
    },
    /// An edge a moved vertex ends that cannot follow it (not a line between planar faces).
    EdgeLeftBehind {
        /// The edge.
        edge: EdgeId,
    },
    /// A moved edge leaves the plane of `face`, which it bounds.
    LeavesPlane {
        /// The planar face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A moved edge bounds `face`, neither planar nor a net face that moved with it.
    Neighbour {
        /// The face.
        face: FaceId,
    },
    /// A closed face's own seam `edge` whose two uses are not on opposite sides of the
    /// face's box ([`edit_faces`]).
    SeamAcross {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A vertex of refitted faces ([`edit_faces`]) that two held rows put at different
    /// points: the rows shared there cannot meet with each held row exact. Named by an edge
    /// between refitted faces (or a closed face's seam) that reaches the vertex.
    CornerHeld {
        /// The edge.
        edge: EdgeId,
        /// The face whose held row sets the vertex's point, then the face whose held row
        /// puts it elsewhere (the same face twice for two held rows of one face).
        faces: [FaceId; 2],
    },
    /// A side of a refitted face's box holding more than one edge, which the refit does not
    /// hold exactly (one row cannot be shared by several edges; [`edit_faces`]).
    SideSplit {
        /// The face.
        face: FaceId,
        /// An edge on that side.
        edge: EdgeId,
    },
    /// The continuity across `edge` could not be read ([`scx_bodyq::continuity`]) for
    /// [`edit_faces`]' guard ([`EditLimits::keep`]) or its report.
    Continuity {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: scx_bodyq::BodyqError,
    },
    /// An offset field ([`field_face`]) that moves a side of a face whose net is not the
    /// one the field was made on: the points that move are named by the net.
    NetChanged(FaceId),
}

impl fmt::Display for NetUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotNurbs(face) => write!(f, "{face}: not on a NURBS surface"),
            Self::Editable { face, why } => write!(f, "{face}: no net of its own: {why}"),
            Self::Flaw { face, .. } => {
                write!(f, "{face}: the net of its edges is not a sound surface")
            }
            Self::Holes(face) => write!(f, "{face}: a face with holes"),
            Self::Trimmed { face, edge } => {
                write!(
                    f,
                    "{face}: a trimmed face (edge {edge} is off its box's sides)"
                )
            }
            Self::Periodic { face, axis } => {
                write!(f, "{face}: periodic knots along {axis}")
            }
            Self::Unclamped { face, axis } => {
                write!(f, "{face}: unclamped knots along {axis}")
            }
            Self::SeamMismatch { edge, why } => {
                write!(
                    f,
                    "edge {edge}: the two faces' rows are not one curve's: {why}"
                )
            }
            Self::EdgeLeftBehind { edge } => {
                write!(
                    f,
                    "edge {edge}: a moved vertex ends it and it cannot follow"
                )
            }
            Self::LeavesPlane { face, edge } => {
                write!(f, "edge {edge}: the moved edge leaves the plane of {face}")
            }
            Self::Neighbour { face } => write!(
                f,
                "{face}: a moved edge bounds a face that is not planar, which is not rebuilt yet"
            ),
            Self::SeamAcross { face, edge } => {
                write!(f, "{face}: its seam {edge} is not across its box")
            }
            Self::CornerHeld { edge, faces } => write!(
                f,
                "edge {edge}: held rows of {} and {} put a shared corner at two points",
                faces[0], faces[1]
            ),
            Self::SideSplit { face, edge } => write!(
                f,
                "{face}: a side of several edges (edge {edge}) that the refit does not hold"
            ),
            Self::Continuity { edge, cause } => {
                write!(f, "edge {edge}: its continuity could not be read: {cause}")
            }
            Self::NetChanged(face) => write!(
                f,
                "{face}: the edit moves a side of a face whose net changed since it was made"
            ),
        }
    }
}

impl From<NetRefusal> for LocalError {
    fn from(r: NetRefusal) -> Self {
        Self::Refused(LocalRefusal::Net(r))
    }
}

impl From<NetEditError> for LocalError {
    fn from(e: NetEditError) -> Self {
        if e.kind() == ErrorKind::Defect {
            Self::Defect(LocalDefect::NetEdit(e))
        } else {
            Self::Refused(LocalRefusal::Net(NetRefusal::Edit(e)))
        }
    }
}

/// The zone of `body`, in model units: the tolerance ties and seams are read within.
pub(crate) fn zone(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

/// The side of the box `domain` (`[[u0, u1], [v0, v1]]`) a use's pcurve runs along: an
/// axis line whose fixed coordinate is a side's, exactly. A segment written as a polynomial spline
/// ([`scx_nurbs::NurbsCurve::segment`], as solidcore's records hold a straight pcurve) is that
/// line where both its points have the side's coordinate (PF11328). The pin's `side_in`, which
/// takes a polynomial spline of any degree with every control point there.
fn side_in(domain: [[f64; 2]; 2], geom: &UseGeom) -> Option<Boundary> {
    let [[u0, u1], [v0, v1]] = domain;
    let (o, d) = match geom {
        UseGeom::Pcurve {
            curve: Curve2::Line(l),
            ..
        } => (l.origin(), l.direction()),
        // An analytic face's iso line in the angle's arc parameter: its other coordinate is
        // fixed (PF2961; the form shares the surface's uv).
        UseGeom::Pcurve {
            curve: Curve2::AngleLine(l),
            ..
        } if l.rate() == 0.0 => match l.axis() {
            AngleAxis::U => (Point2::new(0.0, l.other()), Vec2::new(1.0, 0.0)),
            AngleAxis::V => (Point2::new(l.other(), 0.0), Vec2::new(0.0, 1.0)),
        },
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(n),
            ..
        } => match n.segment()? {
            [a, b] if a == b => return None,
            // Doubles that differ have a difference that is not zero.
            [a, b] => (Point2::from(a), Vec2::new(b[0] - a[0], b[1] - a[1])),
        },
        _ => return None,
    };
    if d.x == 0.0 {
        if o.x == u0 {
            return Some(Boundary::UMin);
        }
        if o.x == u1 {
            return Some(Boundary::UMax);
        }
    }
    if d.y == 0.0 {
        if o.y == v0 {
            return Some(Boundary::VMin);
        }
        if o.y == v1 {
            return Some(Boundary::VMax);
        }
    }
    None
}

/// The domain of `s`'s knots, `[[u0, u1], [v0, v1]]` (`[U[p], U[m - p]]` each way): the box
/// an untrimmed face covers. The pin's `knot_domain` in `untrimmed_face`.
fn domain_box(s: &NurbsSurface<3>) -> [[f64; 2]; 2] {
    let ends = |axis| {
        let (a, b) = s.knot_vector(axis).ends();
        [a, b]
    };
    [ends(ParamAxis::U), ends(ParamAxis::V)]
}

/// Face `face` of `body` and the NURBS surface it lies on.
fn nurbs_face(body: &Brep, face: FaceId) -> Result<&Arc<NurbsSurface<3>>, LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    match f.surface() {
        Surface::Nurbs(surface) => Ok(surface),
        _ => Err(NetUnsupported::NotNurbs(face).into()),
    }
}

/// The side of `surface`'s domain box each edge of face `face`'s one loop runs along, in the
/// loop's order; why the face is less than that whole box where it is (holes, an edge off the
/// box's sides). The pin's `untrimmed_face`.
fn box_sides(
    body: &Brep,
    face: FaceId,
    surface: &NurbsSurface<3>,
) -> Result<Vec<(EdgeId, Boundary)>, NetUnsupported> {
    let Some(f) = body.face(face) else {
        return Err(NetUnsupported::NotNurbs(face));
    };
    let mut loops = f.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return Err(NetUnsupported::Holes(face));
    };
    let domain = domain_box(surface);
    let zone = zone(body);
    lp.uses()
        .map(|u| {
            let edge = u.record().edge;
            let side = match u.geom() {
                UseGeom::Point(p) => pole_side(surface, domain, *p, zone),
                geom @ UseGeom::Pcurve { .. } => side_in(domain, geom),
            };
            side.map(|s| (edge, s))
                .ok_or(NetUnsupported::Trimmed { face, edge })
        })
        .collect()
}

/// The side of the box `domain` of `surface` a pole's use at the point `p` stands on: a side
/// `p` lies on whose whole iso line `surface` collapses to a point within `zone`, proved on
/// its control points ([`NurbsSurface::collapsed`]). An analytic face's pole (a cone's apex,
/// a sphere's) is a point in uv, not a line along its side (PF2961).
fn pole_side(
    surface: &NurbsSurface<3>,
    domain: [[f64; 2]; 2],
    p: Point2,
    zone: f64,
) -> Option<Boundary> {
    let [[u0, u1], [v0, v1]] = domain;
    let sides = [
        (Boundary::VMin, p.y == v0, ParamAxis::U, [p.x, v0], [u0, u1]),
        (Boundary::VMax, p.y == v1, ParamAxis::U, [p.x, v1], [u0, u1]),
        (Boundary::UMin, p.x == u0, ParamAxis::V, [u0, p.y], [v0, v1]),
        (Boundary::UMax, p.x == u1, ParamAxis::V, [u1, p.y], [v0, v1]),
    ];
    sides
        .into_iter()
        .find(|&(_, on, axis, at, range)| {
            on && surface
                .collapsed(axis, at, zone, Some(range))
                .unwrap_or(false)
        })
        .map(|(side, ..)| side)
}

/// Why a net edit does not take face `face`'s surface `surface` for its knots: periodic
/// knots, then unclamped ones (the net's outer lines are then not the surface's boundary
/// curves, which an edit's edges and corners follow). The knot half of the pin's
/// `FaceNet::edit_refusal`.
fn knot_refusal(face: FaceId, surface: &NurbsSurface<3>) -> Option<NetUnsupported> {
    let axes = [ParamAxis::U, ParamAxis::V];
    if let Some(&axis) = axes.iter().find(|&&a| surface.knot_vector(a).is_periodic()) {
        return Some(NetUnsupported::Periodic { face, axis });
    }
    axes.iter()
        .find(|&&a| !surface.knot_vector(a).is_clamped())
        .map(|&axis| NetUnsupported::Unclamped { face, axis })
}

/// Face `face` of `body` as a [`FaceNet`] when it is a net face; `Err` saying why not.
fn read_net(body: &Brep, face: FaceId) -> Result<FaceNet, LocalError> {
    net_on(body, face, nurbs_face(body, face)?)
}

/// Face `face` of `body` as a [`FaceNet`] on `surface`, the face's own or its exact form.
fn net_on(
    body: &Brep,
    face: FaceId,
    surface: &Arc<NurbsSurface<3>>,
) -> Result<FaceNet, LocalError> {
    let sides = box_sides(body, face, surface)?;
    if let Some(why) = knot_refusal(face, surface) {
        return Err(why.into());
    }
    let ties = surface.net_ties(zone(body))?;
    Ok(FaceNet {
        surface: Arc::clone(surface),
        sides,
        ties,
    })
}

/// Where the net an edit moves comes from ([`edit_net`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Form {
    /// The face's own NURBS surface: its pcurves are the net's, kept.
    Own,
    /// An analytic face's exact form (PF2961), in the surface's own uv: its uses of a moved
    /// edge take the axis line of their side, the others stay.
    Exact,
    /// A plane face's Coons spline (PF2987), on parameters of its own: every use takes a
    /// pcurve on the spline's box. `sampled` when the spline's no-fold verdict is the pin's
    /// sampled grid ([`Owed::CoonsFold`], [`scx_make::Editable::basis`]).
    Coons {
        /// The fold verdict is sampled.
        sampled: bool,
    },
}

/// The sides of a plane face's Coons spline its loop's uses run along, in the loop's
/// order: [`scx_make::coons`] puts its first side at `v = 0`, then `u = 1`, `v = 1` and
/// `u = 0` (the fourth a point for a three-sided face, with no use).
const COONS_SIDES: [Boundary; 4] = [
    Boundary::VMin,
    Boundary::UMax,
    Boundary::VMax,
    Boundary::UMin,
];

/// Face `face` of `body` as the net an edit moves, and where it comes from (module docs):
/// a NURBS face's own net ([`read_net`]); an analytic face's exact form over its box, or a
/// plane face's Coons spline of its edges, as [`scx_make::editable_sheet`] makes them. The
/// exact form's uses lie on its sides as they lay on the surface; the Coons spline's uses
/// are its sides in the loop's order ([`COONS_SIDES`], the pin's `sheet_sided_loop`).
fn edit_net(body: &Brep, face: FaceId, cx: &mut Cx<'_>) -> Result<(FaceNet, Form), LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    if let Surface::Nurbs(_) = f.surface() {
        return Ok((read_net(body, face)?, Form::Own));
    }
    let plane = matches!(f.surface(), Surface::Plane(_));
    let sheet = match editable_sheet(body, face, cx) {
        Ok(Some(sheet)) => sheet,
        Ok(None) => return Err(NetUnsupported::NotNurbs(face).into()),
        Err(EditableError::NoFace(_)) => return Err(LocalRefusal::NoFace(face).into()),
        Err(EditableError::Unsupported(why)) => {
            return Err(NetUnsupported::Editable { face, why }.into());
        }
        // A stop is one whichever stage met it; a spent budget keeps its kind in the defect
        // ([`LocalError::kind`]).
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(LocalError::Stopped),
        // Edges the patch does not take (rational sides whose blended weights vanish) are no
        // fault of the body.
        Err(EditableError::Patch(e))
            if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) =>
        {
            let why = EditableUnsupported::NoPatch;
            return Err(NetUnsupported::Editable { face, why }.into());
        }
        Err(e) => return Err(LocalDefect::Editable(e).into()),
    };
    let form = match sheet
        .body
        .face(sheet.faces.face)
        .map(scx_brep::Face::surface)
    {
        Some(Surface::Nurbs(n)) => Arc::clone(n),
        _ => return Err(NetUnsupported::NotNurbs(face).into()),
    };
    if !plane {
        return Ok((net_on(body, face, &form)?, Form::Exact));
    }
    // `editable_sheet` took the plane face's one loop of three or four edges.
    let sides = f
        .uses()
        .zip(COONS_SIDES)
        .map(|(u, s)| (u.record().edge, s))
        .collect();
    if let Some(why) = knot_refusal(face, &form) {
        return Err(why.into());
    }
    let ties = form.net_ties(zone(body))?;
    let sampled = sheet.faces.basis.is_some();
    Ok((
        FaceNet {
            surface: form,
            sides,
            ties,
        },
        Form::Coons { sampled },
    ))
}

/// A face's control net as it is read for display ([`surface_net`]): the net of the NURBS
/// surface the face lies on, whole, however the face is trimmed on it. Its points, weights,
/// knots, degrees and domain are the surface's ([`NurbsSurface::points`],
/// [`NurbsSurface::weights`], [`NurbsSurface::knot_vector`], [`NurbsSurface::domain`]). The
/// pin's ops `surface_cvs::FaceNet`.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceNet {
    /// The face.
    pub face: FaceId,
    /// The surface the face lies on.
    pub surface: Arc<NurbsSurface<3>>,
    /// The net's own ties ([`NurbsSurface::net_ties`] within the body's zone): a closed
    /// surface's seam, a pole.
    pub ties: Vec<Vec<Index>>,
    /// Whether each knot vector (u, v) is clamped ([`KnotVector::is_clamped`]).
    pub clamped: [bool; 2],
    /// Whether each knot vector (u, v) is a periodic one ([`KnotVector::is_periodic`]).
    pub periodic: [bool; 2],
    /// Why the face is less than its surface's whole domain box (holes, or an edge off the
    /// box's sides), or `None` where it is that box: a net edit refuses a trimmed face, though
    /// its net reads.
    pub trimmed: Option<NetUnsupported>,
    /// Whether the face's normal in its shell is its surface's natural normal: for a face
    /// bounding material, whether its front side is the void (the back solid); for a sheet's
    /// face (no material on either side), `true`, as its sense is the natural one by
    /// definition. `None` only for a face with material on both sides, which has no one
    /// sense. The pin's `same_sense`, its first shell use's sense, which a sheet's face has
    /// too (SolidCraft reads it for every face a shell uses).
    pub same_sense: Option<bool>,
}

impl SurfaceNet {
    /// Whether the surface is rational: then [`NurbsSurface::weights`] holds a weight for
    /// each point.
    #[must_use]
    pub fn is_rational(&self) -> bool {
        self.surface.weights().is_some()
    }

    /// Why a net edit ([`move_face_cvs`], [`move_face_net`], [`rebuild_face`]) does not take
    /// this face as it is, or `None` when it does: a trimmed face, then periodic knots, then
    /// unclamped ones. The pin's `FaceNet::edit_refusal`; the edits refuse by the same
    /// causes.
    #[must_use]
    pub fn edit_refusal(&self) -> Option<NetUnsupported> {
        self.trimmed
            .or_else(|| knot_refusal(self.face, &self.surface))
    }
}

/// The control net of the NURBS surface face `face` of `body` lies on, for a client to draw:
/// the surface (its points, weights, knots and degrees), its own ties, whether the face is
/// trimmed on it and which way the face faces ([`SurfaceNet`]). A trimmed face reads too: the
/// net is its whole surface's (an edit of it is [`move_face_cvs`]'s, which takes untrimmed
/// faces only, [`SurfaceNet::edit_refusal`]). At most `max_points` points are read. The
/// pin's ops `surface_cvs::face_surface_net` (with its `face_record_net` and `face_spline`).
///
/// # Errors
///
/// [`LocalRefusal::NoFace`] for a face the body does not hold; [`NetUnsupported::NotNurbs`]
/// for a face not on a NURBS surface (the pin's `NotSpline`: an analytic face's exact NURBS
/// form is a working form, not a net the face was modelled with);
/// [`NetRefusal::TooLarge`] for a net of more than `max_points` points.
pub fn surface_net(body: &Brep, face: FaceId, max_points: usize) -> Result<SurfaceNet, LocalError> {
    let surface = nurbs_face(body, face)?;
    let net = surface.points();
    let count = net.nrows().saturating_mul(net.ncols());
    if count > max_points {
        return Err(LocalRefusal::Net(NetRefusal::TooLarge {
            count,
            max: max_points,
        })
        .into());
    }
    let trimmed = box_sides(body, face, surface).err();
    let ties = surface.net_ties(zone(body))?;
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    let axes = [ParamAxis::U, ParamAxis::V];
    Ok(SurfaceNet {
        face,
        surface: Arc::clone(surface),
        ties,
        clamped: axes.map(|a| surface.knot_vector(a).is_clamped()),
        periodic: axes.map(|a| surface.knot_vector(a).is_periodic()),
        trimmed,
        same_sense: match (front, back) {
            (false, false) => Some(true),
            (true, true) => None,
            _ => Some(back),
        },
    })
}

/// The control net of face `face` of `body`: the net [`move_face_cvs`] and
/// [`move_face_net`] move, its own ties included. A NURBS face's own, an analytic face's
/// exact form and a plane face's Coons spline (module docs). The pin's `face_net`.
///
/// # Errors
///
/// [`LocalRefusal::NoFace`] for a face the body does not hold; [`NetUnsupported::Holes`] and
/// [`NetUnsupported::Trimmed`] for a NURBS face that is not its surface's whole box;
/// [`NetUnsupported::Editable`] for another face [`scx_make::editable_sheet`] does not take;
/// [`LocalDefect::Editable`] for its defects.
pub fn face_net(body: &Brep, face: FaceId, cx: &mut Cx<'_>) -> Result<FaceNet, LocalError> {
    edit_net(body, face, cx).map(|(net, _)| net)
}

/// Every net face of `body` ([`face_net`]), by id.
fn net_faces(body: &Brep) -> Result<BTreeMap<FaceId, FaceNet>, LocalError> {
    let mut faces = BTreeMap::new();
    for f in body.faces() {
        match read_net(body, f.id()) {
            Ok(n) => {
                faces.insert(f.id(), n);
            }
            Err(LocalError::Unsupported(_)) => {}
            Err(e) => return Err(e),
        }
    }
    Ok(faces)
}

/// An edge two net faces share, its faces and the twins of their rows along it.
struct SeamEdge {
    edge: EdgeId,
    faces: [FaceId; 2],
    seam: Seam,
}

/// The edges of `body` used once each by two different faces of `faces`, with the twins of
/// the two rows along each ([`seam_twins`]) within the larger of the zone and the edge's
/// recorded accuracy. The pin's `seam_edges`.
fn seam_edges(body: &Brep, faces: &BTreeMap<FaceId, FaceNet>) -> Result<Vec<SeamEdge>, LocalError> {
    let zone = zone(body);
    let mut seams = Vec::new();
    for e in body.edges() {
        let mut uses = e.uses();
        let (Some(a), Some(b), None) = (uses.next(), uses.next(), uses.next()) else {
            continue;
        };
        let (fa, fb) = (a.face().id(), b.face().id());
        if fa == fb {
            continue;
        }
        let (Some(na), Some(nb)) = (faces.get(&fa), faces.get(&fb)) else {
            continue;
        };
        let (Some(sa), Some(sb)) = (na.side(e.id()), nb.side(e.id())) else {
            continue;
        };
        let tol = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
        let seam = seam_twins(&na.surface, sa, &nb.surface, sb, tol)?;
        seams.push(SeamEdge {
            edge: e.id(),
            faces: [fa, fb],
            seam,
        });
    }
    Ok(seams)
}

/// The control points of `body` that are one point across its edges: for each edge two net
/// faces share, each point of the first face's row along it with its twin on the second's,
/// or why the rows are not one curve's. A face's own ties are its [`FaceNet::ties`]. The
/// pin's `tied_points`.
///
/// # Errors
///
/// A [`LocalDefect`] for a surface the seam reading refuses.
pub fn tied_points(body: &Brep) -> Result<Vec<TiedEdge>, LocalError> {
    let faces = net_faces(body)?;
    Ok(seam_edges(body, &faces)?
        .into_iter()
        .map(|s| {
            let [fa, fb] = s.faces;
            let at = |face, (row, column): Index| FacePoint { face, row, column };
            TiedEdge {
                edge: s.edge,
                faces: s.faces,
                ties: match s.seam {
                    Seam::Tied(pairs) => Ok(pairs
                        .into_iter()
                        .map(|(a, b)| [at(fa, a), at(fb, b)])
                        .collect()),
                    Seam::Mismatched(why) => Err(why),
                },
            }
        })
        .collect())
}

/// Whether point `(i, j)` of a `rows` by `cols` net lies on side `side`'s boundary row.
const fn on_side(side: Boundary, (i, j): Index, rows: usize, cols: usize) -> bool {
    match side {
        Boundary::UMin => i == 0,
        Boundary::UMax => i + 1 == rows,
        Boundary::VMin => j == 0,
        Boundary::VMax => j + 1 == cols,
    }
}

/// Where points move, by face, then point.
type Moves = BTreeMap<FaceId, BTreeMap<Index, [f64; 3]>>;

/// Every control point tied to one of `seeds` with where it moves, its seed's place: a
/// face's own ties and the twins across each seam, followed until none is left. The pin's
/// `follow`.
fn follow(
    seams: &[SeamEdge],
    faces: &BTreeMap<FaceId, FaceNet>,
    seeds: Vec<(FacePoint, [f64; 3])>,
    steps: &mut u64,
) -> Result<Moves, LocalError> {
    let mut moved: BTreeMap<FacePoint, [f64; 3]> = BTreeMap::new();
    let mut todo = seeds;
    while let Some((p, to)) = todo.pop() {
        *steps += 1;
        if moved.contains_key(&p) {
            continue;
        }
        moved.insert(p, to);
        let Some(nf) = faces.get(&p.face) else {
            continue;
        };
        let here = (p.row, p.column);
        for (row, column) in tied(&nf.ties, here) {
            todo.push((
                FacePoint {
                    face: p.face,
                    row,
                    column,
                },
                to,
            ));
        }
        let (rows, cols) = nf.dims();
        for s in seams {
            let [fa, fb] = s.faces;
            let first = fa == p.face;
            if !first && fb != p.face {
                continue;
            }
            if !nf
                .side(s.edge)
                .is_some_and(|side| on_side(side, here, rows, cols))
            {
                continue;
            }
            let pairs = match &s.seam {
                Seam::Tied(pairs) => pairs,
                Seam::Mismatched(why) => {
                    return Err(NetUnsupported::SeamMismatch {
                        edge: s.edge,
                        why: *why,
                    }
                    .into());
                }
            };
            for &(a, b) in pairs {
                let (mine, (row, column), face) = if first { (a, b, fb) } else { (b, a, fa) };
                if mine == here {
                    todo.push((FacePoint { face, row, column }, to));
                }
            }
        }
    }
    let mut by_face = Moves::new();
    for (p, to) in moved {
        by_face
            .entry(p.face)
            .or_default()
            .insert((p.row, p.column), to);
    }
    Ok(by_face)
}

/// `body` with face `face`'s control points `moves` moved (`((i, j), to)`, the points tied
/// to each moving with it), and the body about it following as the [module](self) says. The
/// pin's `move_face_cvs`.
///
/// # Errors
///
/// As [`face_net`]; [`NetRefusal::Edit`] for a point past the net or a place not finite;
/// the [`NetUnsupported`] causes the [module](self) names; [`LocalError::Stopped`] when the
/// stop flag was set; a [`LocalDefect`] for a result the draft refuses.
pub fn move_face_cvs(
    body: &Brep,
    face: FaceId,
    moves: &[(Index, [f64; 3])],
    cx: &mut Cx<'_>,
) -> Result<Done<NetMoved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let (net, form) = edit_net(body, face, cx)?;
    let moved = net.surface.with_points_moved(moves, zone(body))?;
    let mut picked = Vec::new();
    for &(p, _) in moves {
        picked.extend(tied(&net.ties, p));
    }
    follow_and_splice(body, face, (net, form), moved, &picked, cx)
}

/// `body` with face `face`'s picked control points moved by `delta` (and with a `falloff`
/// the points about them by their share of it, [`NurbsSurface::displaced`]), and the body
/// about it following as [`move_face_cvs`] has it: an edge moves where a point of its row
/// moves by any share. The pin's `move_face_net`.
///
/// As the pin's, the falloff does not cross a seam: a net neighbour's row along the seam
/// follows its twins, its inner rows do not move.
///
/// # Errors
///
/// As [`move_face_cvs`]; [`NetRefusal::Edit`] for picks past the net or a delta not finite.
pub fn move_face_net(
    body: &Brep,
    face: FaceId,
    picks: &Picks,
    delta: [f64; 3],
    falloff: Option<Falloff>,
    cx: &mut Cx<'_>,
) -> Result<Done<NetMoved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let (net, form) = edit_net(body, face, cx)?;
    let moved = net.surface.displaced(picks, delta, falloff, zone(body))?;
    let (rows, cols) = net.dims();
    let weights = net_weights(rows, cols, picks, falloff)?;
    let mut picked = Vec::new();
    for (i, row) in weights.rows().enumerate() {
        for (j, &w) in row.iter().enumerate() {
            if w > 0.0 {
                picked.extend(tied(&net.ties, (i, j)));
            }
        }
    }
    follow_and_splice(body, face, (net, form), moved, &picked, cx)
}

/// The most samples [`rebuild_face`] takes (the pin's `REBUILD_MAX_SAMPLES`).
pub const REBUILD_MAX_SAMPLES: usize = 1 << 20;

/// A face refitted by [`rebuild_face`]: the body, and the certified bound of how far the
/// refit is from the face's surface at every parameter.
#[derive(Debug)]
pub struct Rebuilt {
    /// The body with the face on its refit.
    pub done: Done<NetMoved>,
    /// The bound, at most the tolerance asked.
    pub bound: f64,
}

/// `body` with face `face`'s surface refitted to degrees `degrees` on `spans` uniform spans
/// each way over the surface's own box, kept when it is within `tol` of the surface at
/// every parameter, certified ([`NurbsSurface::distance_within`]): [`edit_faces`] of the one face
/// (the pin's `surface_cvs::rebuild`, which the pin's `edit_faces` refits the same way). An
/// edge to a neighbour is held where the refit's space holds the face's row along it (the
/// edge does not move), else followed as [`move_face_cvs`] has it; a free edge is the refit's
/// iso curve on its side.
///
/// The surface is sampled at even steps of each parameter, four per control point of the
/// refit each way plus one, and fitted by least squares through its boundary rows
/// ([`scx_nurbs_surface::rebuild::refit`], The NURBS Book §9.4.3), as the pin does.
///
/// Departures from the pin, on purpose: the refit keeps the surface's box (the pin's
/// `rebuild` maps it onto `[0, 1]²`; its `edit_faces` keeps it), so the face's pcurves stay
/// exact and it stays on its body; a corner the refit leaves within the zone keeps its
/// vertex. A rational surface (an analytic face's exact form, a revolve) is refitted to a
/// polynomial net, as the pin's is, its bound refined towards `tol`.
///
/// # Errors
///
/// As [`edit_faces`].
pub fn rebuild_face(
    body: &Brep,
    face: FaceId,
    degrees: (usize, usize),
    spans: (usize, usize),
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Rebuilt, LocalError> {
    let asked = FaceRebuild {
        face,
        degree: [degrees.0, degrees.1],
        spans: [spans.0, spans.1],
    };
    let edited = edit_faces(
        body,
        &[asked],
        &EditLimits {
            tolerance: tol,
            keep: None,
        },
        cx,
    )?;
    let bound = edited
        .report
        .faces
        .first()
        .map(|f| f.bound)
        .ok_or(LocalDefect::Boundary)?;
    Ok(Rebuilt {
        done: edited.done,
        bound,
    })
}

/// One face's part of an edit: the face, its net before, its surface after and the points
/// of its net that moved.
struct Edit {
    face: FaceId,
    net: FaceNet,
    moved: NurbsSurface<3>,
    points: Vec<Index>,
    /// Every side and corner moved (a refit, whose net is not the old one's), but `kept`.
    whole: bool,
    /// The sides whose rows a refit holds exactly ([`edit_faces`]): their edges stay.
    kept: Vec<Boundary>,
    /// Where the face's net came from: an analytic face's exact form (PF2961) or a plane's
    /// Coons spline (PF2987) gives its uses new pcurves ([`Form`]).
    form: Form,
}

impl Edit {
    /// Whether the boundary row of `side` holds a moved point.
    fn changed(&self, side: Boundary) -> bool {
        let (rows, cols) = self.net.dims();
        !self.kept.contains(&side)
            && (self.whole || self.points.iter().any(|&p| on_side(side, p, rows, cols)))
    }

    /// Whether the net point `c` of the moved surface moved.
    fn moved_point(&self, c: Index) -> bool {
        self.whole || self.points.contains(&c)
    }

    /// The index in the moved surface's net of the corner where sides `a` and `b` meet;
    /// `None` for two sides that do not meet.
    fn corner(&self, a: Boundary, b: Boundary) -> Option<Index> {
        let (rows, cols) = (self.moved.points().nrows(), self.moved.points().ncols());
        let i = |s| match s {
            Boundary::UMin => Some(0),
            Boundary::UMax => rows.checked_sub(1),
            Boundary::VMin | Boundary::VMax => None,
        };
        let j = |s| match s {
            Boundary::VMin => Some(0),
            Boundary::VMax => cols.checked_sub(1),
            Boundary::UMin | Boundary::UMax => None,
        };
        i(a).or_else(|| i(b)).zip(j(a).or_else(|| j(b)))
    }
}

/// [`move_face_cvs`]'s and [`move_face_net`]'s body: face `face` (whose net is `net`) on
/// `moved` (the net with the points `picked` moved), the net neighbours' tied points moved
/// with them ([`follow`]), and every moved face spliced in.
fn follow_and_splice(
    body: &Brep,
    face: FaceId,
    (net, form): (FaceNet, Form),
    moved: NurbsSurface<3>,
    picked: &[Index],
    cx: &mut Cx<'_>,
) -> Result<Done<NetMoved>, LocalError> {
    let tol = zone(body);
    let mut steps = 0_u64;
    let mut seeds = Vec::new();
    for &(row, column) in picked {
        let to = moved
            .points()
            .get(row, column)
            .copied()
            .ok_or(NetEditError::IndexPast { row, column })?;
        seeds.push((FacePoint { face, row, column }, to));
    }
    let mut faces = net_faces(body)?;
    faces.insert(face, net.clone());
    let seams = seam_edges(body, &faces)?;
    let mut moves = follow(&seams, &faces, seeds, &mut steps)?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    // the edited face first, moved again where a seam ties more of its points to the moved
    let mine = moves.remove(&face).unwrap_or_default();
    let more: Vec<(Index, [f64; 3])> = mine
        .iter()
        .filter(|(p, _)| !picked.contains(p))
        .map(|(&p, &to)| (p, to))
        .collect();
    let moved = if more.is_empty() {
        moved
    } else {
        moved.with_points_moved(&more, tol)?
    };
    let mut edits = vec![Edit {
        face,
        net,
        moved,
        points: mine.into_keys().collect(),
        whole: false,
        kept: Vec::new(),
        form,
    }];
    for (g, points) in moves {
        let Some(n) = faces.remove(&g) else {
            continue;
        };
        let list: Vec<(Index, [f64; 3])> = points.iter().map(|(&p, &to)| (p, to)).collect();
        let moved = n.surface.with_points_moved(&list, tol)?;
        edits.push(Edit {
            face: g,
            net: n,
            moved,
            points: points.into_keys().collect(),
            whole: false,
            kept: Vec::new(),
            form: Form::Own,
        });
    }
    splice(body, &edits, steps, false, cx)
}

/// The curve of the moved edge `edge` that `face`'s use runs along `side` of `moved`, with
/// its interval: the iso curve there, run as the use runs from the edge's start to its end
/// (the iso over the along-coordinates `a0` to `a1` of the use's two ends, or reversed, its
/// parameter negated, over `-a0` to `-a1`). On a net face whose pcurve is the iso's own
/// parameter, that is the edge's interval as it was; on one whose pcurve is affine in it
/// (a plane's Coons spline edited before, PF2987), and on an analytic face's form (PF2961),
/// whose pcurve runs in the edge's own parameter, the iso's. On a plane's Coons spline
/// (PF2987) the use runs the whole side, its ends the side's ([`coons_ends`]).
fn moved_curve(
    body: &Brep,
    face: FaceId,
    edge: EdgeId,
    side: Boundary,
    moved: &NurbsSurface<3>,
    form: Form,
) -> Result<(NurbsCurve<3>, Extent1d, bool), LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    let trimmed = NetUnsupported::Trimmed { face, edge };
    let u = f.uses().find(|u| u.record().edge == edge).ok_or(trimmed)?;
    let domain = domain_box(moved);
    // A plane's Coons spline: the use runs the whole side. A net face's use is an axis line
    // on its side (`box_sides`), an analytic face's form shares the surface's uv: either way
    // the iso runs between the side coordinates of the use's ends, and the use takes the
    // side's line afresh in the iso's parameter (`splice`).
    let (fixed_axis, at, [a0, a1]) = match form {
        Form::Coons { .. } => coons_ends(domain, side, u.record().sense),
        Form::Own | Form::Exact => {
            let (axis, at) = side_axis(domain, side);
            (axis, at, pcurve_ends(u.geom(), axis).ok_or(trimmed)?)
        }
    };
    let iso = moved.iso(fixed_axis, at).map_err(NetEditError::Surface)?;
    let (curve, span, reversed) = if a0 < a1 {
        (iso, Extent1d::new(a0, a1), false)
    } else {
        (iso.reversed(), Extent1d::new(-a0, -a1), true)
    };
    Ok((curve, span.ok_or(trimmed)?, reversed))
}

/// A Coons spline's side `side` of its box `domain` (`[[u0, u1], [v0, v1]]`) as a use of
/// sense `sense` runs it ([`COONS_SIDES`]): the axis it is fixed in, where, and the
/// along-coordinates of the edge's start and end. The loop runs `v = v0` toward `u1`,
/// `u = u1` toward `v1`, `v = v1` toward `u0` and `u = u0` toward `v0`; a reversed use's
/// edge runs the other way.
fn coons_ends(domain: [[f64; 2]; 2], side: Boundary, sense: Sense) -> (ParamAxis, f64, [f64; 2]) {
    let [[u0, u1], [v0, v1]] = domain;
    let (axis, at, ends) = match side {
        Boundary::VMin => (ParamAxis::V, v0, [u0, u1]),
        Boundary::UMax => (ParamAxis::U, u1, [v0, v1]),
        Boundary::VMax => (ParamAxis::V, v1, [u1, u0]),
        Boundary::UMin => (ParamAxis::U, u0, [v1, v0]),
    };
    let [a, b] = ends;
    match sense {
        Sense::Forward => (axis, at, [a, b]),
        Sense::Reversed => (axis, at, [b, a]),
    }
}

/// The axis side `side` of the box `domain` is fixed in, and where.
fn side_axis(domain: [[f64; 2]; 2], side: Boundary) -> (ParamAxis, f64) {
    let [[u0, u1], [v0, v1]] = domain;
    match side {
        Boundary::UMin => (ParamAxis::U, u0),
        Boundary::UMax => (ParamAxis::U, u1),
        Boundary::VMin => (ParamAxis::V, v0),
        Boundary::VMax => (ParamAxis::V, v1),
    }
}

/// The along-coordinates (the one not fixed in `fixed_axis`) of the start and end of the
/// pcurve `geom`, which run with its edge from start to end; `None` for a point. A segment
/// written as a spline is at its own points at its domain's ends, as they are stored.
fn pcurve_ends(geom: &UseGeom, fixed_axis: ParamAxis) -> Option<[f64; 2]> {
    let UseGeom::Pcurve { curve, interval } = geom else {
        return None;
    };
    let along = |p: Point2| match fixed_axis {
        ParamAxis::U => p.y,
        ParamAxis::V => p.x,
    };
    let segment = match curve {
        Curve2::Nurbs(n) => n.segment().map(|ends| (n.domain(), ends.map(Point2::from))),
        _ => None,
    };
    let at = |t: f64| match segment {
        Some((d, [a, _])) if t == d.min() => a,
        Some((d, [_, b])) if t == d.max() => b,
        _ => curve.point(t),
    };
    Some([along(at(interval.min())), along(at(interval.max()))])
}

/// The axis line fixed at `at` in `axis`, affine in an edge's parameter over `interval`
/// from the along-coordinate `s0` at the edge's start to `s1` at its end.
fn axis_pcurve(
    (axis, at, [s0, s1]): (ParamAxis, f64, [f64; 2]),
    interval: Extent1d,
) -> Result<UseGeom, LocalError> {
    let (a, b) = (interval.min(), interval.max());
    let rate = (s1 - s0) / (b - a);
    let o = s0 - a * rate;
    let (origin, dir) = match axis {
        ParamAxis::U => (Point2::new(at, o), Vec2::new(0.0, rate)),
        ParamAxis::V => (Point2::new(o, at), Vec2::new(rate, 0.0)),
    };
    let line = Line2::new(origin, dir).map_err(LocalDefect::Curve)?;
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    })
}

/// The pcurve of an unmoved edge of a plane's Coons spline (PF2987) along `side` of its box
/// `domain`, used with `sense`: the side's axis line, affine in the edge's parameter over
/// `interval` from the side's coordinate at the edge's start to that at its end. Exact for
/// an edge the spline's side is an affine reparametrisation of ([`affine_side`]).
fn coons_pcurve(
    domain: [[f64; 2]; 2],
    side: Boundary,
    sense: Sense,
    interval: Extent1d,
) -> Result<UseGeom, LocalError> {
    axis_pcurve(coons_ends(domain, side, sense), interval)
}

/// Whether a plane's Coons spline keeps edge shape `shape` as its side up to an affine
/// change of parameter: a line, or a polynomial NURBS curve ([`scx_make::coons`] takes
/// either's exact form over its interval, maps it onto `[0, 1]` and makes it compatible by
/// degree raising and knot insertion, none of which moves a parameter). A conic's or a
/// rational curve's side is in another parameter (its rational form's, standardised), so
/// such an edge is given the spline's side as its curve instead (PF2987).
fn affine_side(shape: &EdgeShape) -> bool {
    match shape {
        EdgeShape::Curve { curve, .. } => match curve {
            Curve::Line(_) => true,
            Curve::Nurbs(c) => c.weights().is_none(),
            _ => false,
        },
        EdgeShape::Collapsed => false,
    }
}

/// The pcurve of a use along `side` of the box `domain` of an edge [`moved_curve`] made over
/// `interval`: the side's axis line in the iso's parameter, or its negation for a reversed
/// iso (a negative interval's).
fn side_pcurve(
    domain: [[f64; 2]; 2],
    side: Boundary,
    reversed: bool,
    interval: Extent1d,
) -> Result<UseGeom, LocalError> {
    let [[u0, u1], [v0, v1]] = domain;
    let s = if reversed { -1.0 } else { 1.0 };
    let (origin, dir) = match side {
        Boundary::UMin => (Point2::new(u0, 0.0), Vec2::new(0.0, s)),
        Boundary::UMax => (Point2::new(u1, 0.0), Vec2::new(0.0, s)),
        Boundary::VMin => (Point2::new(0.0, v0), Vec2::new(s, 0.0)),
        Boundary::VMax => (Point2::new(0.0, v1), Vec2::new(s, 0.0)),
    };
    let line = Line2::new(origin, dir).map_err(LocalDefect::Curve)?;
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    })
}

/// The collapsed edge a three-sided plane face `face` of `body` takes on `draft` for the side
/// its Coons spline draws to a point, at the loop's first vertex, with its fin.
fn add_pole(body: &Brep, draft: &mut Draft, face: FaceId) -> Result<EdgeId, LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    let at = f
        .uses()
        .next()
        .map(|u| u.start().id())
        .ok_or(LocalDefect::Boundary)?;
    let e = draft
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [at, at]))
        .map_err(LocalDefect::Full)?;
    draft
        .adjacency_mut(e)
        .ok_or_else(|| absent(e))?
        .fins
        .push(Fin::new(face, Sense::Forward));
    Ok(e)
}

/// The use of the pole `edge` ([`add_pole`]) on the spline's box `domain`: its `u = u0` side from
/// `v1` to `v0`, as the loop runs there.
fn pole_use(edge: EdgeId, domain: [[f64; 2]; 2]) -> Result<EdgeUse, LocalError> {
    let [[u0, _], [v0, v1]] = domain;
    let line =
        Line2::new(Point2::new(u0, v1), Vec2::new(0.0, v0 - v1)).map_err(LocalDefect::Curve)?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?;
    let geom = UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval: unit,
    };
    Ok(EdgeUse::new(edge, Sense::Forward, geom))
}

/// The defect of an edge the body or draft does not hold.
fn absent(edge: EdgeId) -> LocalDefect {
    LocalDefect::Absent(Absent {
        entity: edge.into(),
    })
}

/// The signed distance of `p` from the plane through `origin` with unit normal `normal`.
fn plane_distance(origin: Point3, normal: [f64; 3], p: [f64; 3]) -> f64 {
    let o = origin.to_array();
    (0..3)
        .map(|k| {
            (p.get(k).copied().unwrap_or(f64::NAN) - o.get(k).copied().unwrap_or(f64::NAN))
                * normal.get(k).copied().unwrap_or(f64::NAN)
        })
        .sum()
}

/// Face `n` of `draft`, no edit's, with the pcurves of its moved `edges` fitted again on
/// its surface and every other use given as it is; each of `edges` proved on the surface
/// within `tol` (the fit's certified gap; under [`Proofs::Defer`](scx_num::cert::Proofs) and
/// `Sample` the gap the fit states, recorded so), else [`NetRefusal::HeldEdge`] naming it and
/// `n`. The pin's `follows` screen (its sampled `pcurves_within`) and `unproved` proof
/// (`trim_deviation_bound` at the body's tolerance) in one step: the fit is both. A write
/// the fitter refuses (the curve off the surface, a fit it cannot make) is the pin's
/// `pcurve::Error::Failed`, which `follows` reads as an edge that does not follow. Returns
/// the work done: one step per fit.
fn prove_followed(
    draft: &mut Draft,
    n: FaceId,
    edges: &[EdgeId],
    tol: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<u64, LocalError> {
    let Some(&first) = edges.first() else {
        return Ok(0);
    };
    let held = |edge: EdgeId| -> LocalError { NetRefusal::HeldEdge { edge, neighbour: n }.into() };
    let view = draft.face(n).ok_or(LocalRefusal::NoFace(n))?;
    let given = view.record().given_where(|e| !edges.contains(&e));
    let fits = match draft.write_pcurves_fitting_given(
        n,
        &given,
        cx.doc,
        cx.settings.proofs,
        budget,
        cx.stop,
    ) {
        Ok(fits) => fits,
        Err(PcurveWriteError::Absent(a)) => return Err(LocalDefect::Absent(a).into()),
        // Work cut short says nothing of the edge.
        Err(PcurveWriteError::Fit {
            cause: FitCause::Exhausted(e),
            ..
        }) => return Err(CurveError::Exhausted(e).into()),
        Err(e) => {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            let named = pcurve_edge(&e).filter(|x| edges.contains(x));
            return Err(held(named.unwrap_or(first)));
        }
    };
    let mut work = 0_u64;
    for &edge in edges {
        // An edge with no fit has its exact pcurve on the surface: it lies on it.
        let Some(f) = fits.iter().find(|f| f.edge == edge) else {
            continue;
        };
        work += f.fits as u64;
        if !(f.bound <= tol && (f.proved || f.deferred)) {
            return Err(held(edge));
        }
    }
    Ok(work)
}

/// The edge a pcurve write names, where it names one.
const fn pcurve_edge(e: &PcurveWriteError) -> Option<EdgeId> {
    match *e {
        PcurveWriteError::Pending { edge }
        | PcurveWriteError::NeedsFit { edge }
        | PcurveWriteError::OffSurface { edge, .. }
        | PcurveWriteError::CrossesPole { edge, .. }
        | PcurveWriteError::Pcurve { edge, .. }
        | PcurveWriteError::Fit { edge, .. } => Some(edge),
        _ => None,
    }
}

/// The pin's `splice`, on a draft: each edit's face on its moved surface, each edge on a
/// side whose row moved the moved surface's iso curve there, each moved corner's vertex at
/// its net point, each line between planar faces a moved vertex ends run on to it, and each
/// planar face such an edge bounds given its pcurves again.
///
/// A face no edit gave that a moved edge bounds must be planar, unless `proved` (the pin's
/// `proved`: [`edit_faces`]' followed edges): there its moved edges' pcurves are fitted
/// again, its other uses given as they are ([`scx_brep::Draft::write_pcurves_fitting_given`]),
/// and each moved edge must be proved on its surface within the body's zone (the fit's
/// certified gap, the pin's `unproved` by `trim_deviation_bound`), or the splice is refused
/// naming the edge and the face ([`NetRefusal::HeldEdge`]).
fn splice(
    body: &Brep,
    edits: &[Edit],
    mut steps: u64,
    proved: bool,
    cx: &mut Cx<'_>,
) -> Result<Done<NetMoved>, LocalError> {
    let tol = zone(body);
    let mut draft = body.edit();
    let edited: Vec<FaceId> = edits.iter().map(|e| e.face).collect();
    // the moved edges and their curves, the first edit that has each giving it: a net
    // face's first (its iso in its own parameter keeps its other net faces' pcurves), then
    // an analytic face's form's or a plane's spline's. Every other edited face holding the
    // edge is tied to the giver along it (`seam_twins`: the rows' knots map affinely, their
    // points within the tolerance), so its side is the same curve, affine in the giver's
    // parameter: its use takes that axis line (below).
    let mut moved_edges: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    let mut spans: BTreeMap<EdgeId, (Extent1d, bool)> = BTreeMap::new();
    let mut givers: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
    let own = |e: &&Edit| e.form == Form::Own;
    for edit in edits
        .iter()
        .filter(own)
        .chain(edits.iter().filter(|e| !own(e)))
    {
        for &(edge, side) in &edit.net.sides {
            if moved_edges.contains_key(&edge) {
                continue;
            }
            let e = body.edge(edge).ok_or_else(|| absent(edge))?;
            if matches!(e.shape(), EdgeShape::Collapsed) {
                continue;
            }
            // A plane's Coons spline keeps an unmoved edge only where its side is the edge
            // in an affine parameter; any other edge takes the side as its curve.
            let given = matches!(edit.form, Form::Coons { .. }) && !affine_side(e.shape());
            if !(edit.changed(side) || given) {
                continue;
            }
            let (c, span, reversed) =
                moved_curve(body, edit.face, edge, side, &edit.moved, edit.form)?;
            steps += c.points().len() as u64;
            moved_edges.insert(edge, Curve::Nurbs(Arc::new(c)));
            spans.insert(edge, (span, reversed));
            givers.insert(edge, edit.face);
        }
    }
    // the vertices that moved: each corner of an edited face's box whose net point moved
    let mut shifted: BTreeMap<VertexId, [f64; 3]> = BTreeMap::new();
    for edit in edits {
        let f = body
            .face(edit.face)
            .ok_or(LocalRefusal::NoFace(edit.face))?;
        for (u, (&(_, a), &(_, b))) in f.uses().zip(
            edit.net
                .sides
                .iter()
                .zip(edit.net.sides.iter().cycle().skip(1)),
        ) {
            if a == b {
                continue;
            }
            // A three-sided Coons spline's loop runs from its `v = v1` side straight to its
            // `v = v0` side, at the pole its `u = u0` side collapses to.
            let pole = matches!(edit.form, Form::Coons { .. })
                && (a, b) == (Boundary::VMax, Boundary::VMin);
            let Some(c) = edit.corner(a, b).or_else(|| pole.then_some((0, 0))) else {
                continue;
            };
            if !edit.moved_point(c) {
                continue;
            }
            let Some(&to) = edit.moved.points().get(c.0, c.1) else {
                continue;
            };
            // a refit's corner within the zone of its vertex leaves it where it is
            if edit.whole && u.end().point().distance(Point3::from_array(to)) <= tol {
                continue;
            }
            shifted.entry(u.end().id()).or_insert(to);
        }
    }
    for (&v, &to) in &shifted {
        if let Some(r) = draft.vertex_mut(v) {
            r.point = Point3::from_array(to);
        }
    }
    // Decided before an edge is run on between two vertices the move brings together.
    rest::vertices_apart(body, &shifted, tol)?;
    // each other edge a shifted vertex ends: a line between planar faces runs on to it
    let mut followed: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    for e in body.edges() {
        if moved_edges.contains_key(&e.id()) {
            continue;
        }
        if !e.ends().iter().any(|v| shifted.contains_key(v)) {
            continue;
        }
        let line = matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        let collapsed = matches!(e.shape(), EdgeShape::Collapsed);
        if collapsed && e.uses().all(|u| edited.contains(&u.face().id())) {
            continue;
        }
        let between_planes = e.uses().all(|u| {
            !edited.contains(&u.face().id()) && matches!(u.face().surface(), Surface::Plane(_))
        });
        if !(line && between_planes) {
            return Err(NetUnsupported::EdgeLeftBehind { edge: e.id() }.into());
        }
        let at = |v: VertexId| {
            shifted
                .get(&v)
                .map(|&p| Point3::from_array(p))
                .or_else(|| body.vertex(v).map(scx_brep::Vertex::point))
        };
        let [s, t] = e.ends();
        let (Some(start), Some(end)) = (at(s), at(t)) else {
            return Err(NetUnsupported::EdgeLeftBehind { edge: e.id() }.into());
        };
        followed.insert(e.id(), Curve::Line(Line::through(start, end)?));
    }
    for edit in edits {
        // A three-sided Coons spline's `u = u0` side is a pole at the loop's first vertex,
        // which the face's loop passes as a collapsed edge there (the body's idiom for a
        // pole, as a cone's apex; the pin's face drops the degenerate side).
        let pole = match (edit.form, edit.net.sides.as_slice()) {
            (Form::Coons { .. }, [_, _, _]) => Some(add_pole(body, &mut draft, edit.face)?),
            _ => None,
        };
        let Some(f) = draft.face_mut(edit.face) else {
            continue;
        };
        f.surface = Surface::Nurbs(Arc::new(edit.moved.clone()).with_smooth_periods());
        let domain = domain_box(&edit.moved);
        let Some(lp) = f.loops.first_mut() else {
            continue;
        };
        for (u, &(edge, side)) in lp.uses.iter_mut().zip(&edit.net.sides) {
            if u.edge != edge {
                return Err(absent(edge).into());
            }
            let geom = match (spans.get(&edge), givers.get(&edge)) {
                // The giver's use: the side's axis line in its iso's parameter.
                (Some(&(span, reversed)), Some(&g)) if g == edit.face => {
                    side_pcurve(domain, side, reversed, span)?
                }
                // Another's: the side's axis line, affine in the giver's parameter from this
                // side's coordinate at the edge's start to that at its end. Tied to the giver
                // only where its own row along the edge moved too.
                (Some(&(span, _)), _) => {
                    if !edit.changed(side) {
                        return Err(NetUnsupported::Neighbour { face: edit.face }.into());
                    }
                    let ends = match edit.form {
                        Form::Coons { .. } => coons_ends(domain, side, u.sense),
                        Form::Own | Form::Exact => {
                            let (axis, at) = side_axis(domain, side);
                            let ends =
                                pcurve_ends(&u.geom, axis).ok_or(NetUnsupported::Trimmed {
                                    face: edit.face,
                                    edge,
                                })?;
                            (axis, at, ends)
                        }
                    };
                    axis_pcurve(ends, span)?
                }
                // An unmoved edge of a plane's spline: affine in its own parameter (exact,
                // `affine_side`). A net face's or an analytic face's form's stays.
                (None, _) => match (edit.form, body.edge(edge).map(scx_brep::Edge::shape)) {
                    (Form::Coons { .. }, Some(EdgeShape::Curve { interval, .. })) => {
                        coons_pcurve(domain, side, u.sense, *interval)?
                    }
                    (Form::Coons { .. }, _) => return Err(absent(edge).into()),
                    (Form::Own | Form::Exact, _) => continue,
                },
            };
            if u.geom != geom {
                u.geom = geom;
                u.bound = None;
            }
        }
        if let Some(e) = pole {
            lp.uses.push(pole_use(e, domain)?);
        }
    }
    for (edge, curve) in moved_edges.iter().chain(&followed) {
        let r = draft.edge_mut(*edge).ok_or_else(|| absent(*edge))?;
        let interval = match (&r.shape, followed.contains_key(edge)) {
            (_, true) => {
                Extent1d::new(0.0, 1.0).ok_or(NetUnsupported::EdgeLeftBehind { edge: *edge })?
            }
            (EdgeShape::Curve { .. }, false) => spans.get(edge).ok_or_else(|| absent(*edge))?.0,
            (EdgeShape::Collapsed, false) => continue,
        };
        r.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval,
        };
    }
    // the faces besides the edited ones a moved edge bounds: planar, holding the edge; or,
    // where the caller proves them, any other, each moved edge proved on it below
    let mut refit: Vec<FaceId> = Vec::new();
    let mut fitted: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for (&edge, curve) in moved_edges.iter().chain(&followed) {
        let Some(e) = body.edge(edge) else {
            continue;
        };
        for u in e.uses() {
            let n = u.face().id();
            if edited.contains(&n) {
                continue;
            }
            let Surface::Plane(plane) = u.face().surface() else {
                if !proved {
                    return Err(NetUnsupported::Neighbour { face: n }.into());
                }
                let on = fitted.entry(n).or_default();
                if !on.contains(&edge) {
                    on.push(edge);
                }
                continue;
            };
            let frame = plane.frame();
            let normal = frame.z().as_vec().to_array();
            let off = |p: [f64; 3]| plane_distance(frame.origin(), normal, p).abs() <= tol;
            let inside = match curve {
                Curve::Nurbs(c) => c.points().iter().all(|&p| off(p)),
                Curve::Line(l) => {
                    off(l.origin().to_array()) && off((l.origin() + l.direction()).to_array())
                }
                _ => false,
            };
            if !inside {
                return Err(NetUnsupported::LeavesPlane { face: n, edge }.into());
            }
            if !refit.contains(&n) {
                refit.push(n);
            }
        }
    }
    let mark = cx.scratch.owed_mark();
    rest::loops_hold(body, &draft, &refit, cx)?;
    for &n in &refit {
        draft
            .write_pcurves(n, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    // One budget for the edit's searches: the neighbours' fits and the result's check.
    let mut budget = cx.budget();
    for (&n, edges) in &fitted {
        steps += prove_followed(&mut draft, n, edges, tol, &mut budget, cx)?;
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let (mut made, changes) = draft.finish(cx.doc).map_err(|un| match un.cause {
        FinishCause::Orientation(OrientationCause::Inward { volume, .. }) => {
            LocalError::from(NetRefusal::InsideOut { volume })
        }
        cause => LocalDefect::Finish(cause).into(),
    })?;
    let fits = budget.used();
    rest::stays_sound(body, &made, &mut budget, cx)?;
    let mut said = rest::creases(body, edits, &mut budget, cx)?;
    steps += budget.used() - fits;
    for e in edits {
        steps += e.points.len() as u64;
        // A plane's Coons spline taken on the pin's sampled no-fold grid: the edited face
        // owes the proof (`scx_make::editable_sheet`).
        if e.form == (Form::Coons { sampled: true }) {
            cx.scratch.owe(Owed::CoonsFold, Some(Entity::Face(e.face)));
        }
    }
    if let Some(owed) = note_owed(&mut made, cx.scratch, mark) {
        said.extend(marked(owed, &made));
    }
    said.sort();
    let report = Report::new(said, Vec::new(), Vec::new(), steps);
    Ok(Done::new(made, changes, report))
}

impl scx_brep::Located for NetRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::PastTolerance { face, .. }
            | Self::LoopsCross { face }
            | Self::RangeChanged { face, .. }
            | Self::FaceFolds { face } => face.loci(),
            Self::SpansDiffer { edge, faces } => [edge.loci(), faces.loci()].concat(),
            Self::HeldEdge { edge, neighbour } => [edge.loci(), neighbour.loci()].concat(),
            Self::ContinuityLost { edge, .. } | Self::EdgeCrossed { edge } => edge.loci(),
            Self::VerticesMeet { vertex, other } => [vertex.loci(), other.loci()].concat(),
            Self::FacesCross { face, other } => [face.loci(), other.loci()].concat(),
            Self::Unsound { at } => at.loci(),
            Self::Edit(..)
            | Self::Rebuild
            | Self::TooLarge { .. }
            | Self::TooManySamples { .. }
            | Self::InsideOut { .. }
            | Self::Field(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for NetUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotNurbs(c0) | Self::Holes(c0) | Self::NetChanged(c0) => c0.loci(),
            Self::Editable { face, .. }
            | Self::Flaw { face, .. }
            | Self::Periodic { face, .. }
            | Self::Unclamped { face, .. }
            | Self::Neighbour { face } => face.loci(),
            Self::Trimmed { face, edge }
            | Self::LeavesPlane { face, edge }
            | Self::SeamAcross { face, edge }
            | Self::SideSplit { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::SeamMismatch { edge, .. } | Self::EdgeLeftBehind { edge } => edge.loci(),
            Self::CornerHeld { edge, faces } => [edge.loci(), faces.loci()].concat(),
            Self::Continuity { edge, cause } => [edge.loci(), cause.loci()].concat(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// A 4 x 4 bicubic on `u` knots `u` and clamped `v` knots.
    fn bicubic(u: Vec<f64>) -> NurbsSurface<3> {
        let mut pts = Vec::new();
        for i in 0..4_u8 {
            for j in 0..4_u8 {
                let z = if (i, j) == (1, 2) { 1.0 } else { 0.0 };
                pts.push([f64::from(i), f64::from(j), z]);
            }
        }
        let u = KnotVector::new(3, u).unwrap();
        let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(4, 4, pts).unwrap(), None).unwrap()
    }

    /// The pin's unclamped bicubic (#26261): `u` knots -3..4 at degree 3 are periodic on
    /// [0, 1], refused by name; unclamped knots not one period apart are refused as
    /// unclamped; clamped ones are taken. (No maker builds a face on unclamped knots, since
    /// its iso edges cannot be formed, so the refusal is tested on the surface.)
    #[test]
    fn knots_that_are_periodic_or_unclamped_are_refused_by_name() {
        let face = FaceId::from_raw(0);
        let periodic = bicubic(vec![-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]);
        let d = periodic.domain();
        assert_eq!((d.x_min(), d.x_max()), (0.0, 1.0));
        assert_eq!(
            knot_refusal(face, &periodic),
            Some(NetUnsupported::Periodic {
                face,
                axis: ParamAxis::U
            })
        );
        let unclamped = bicubic(vec![-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 5.0]);
        assert_eq!(
            knot_refusal(face, &unclamped),
            Some(NetUnsupported::Unclamped {
                face,
                axis: ParamAxis::U
            })
        );
        let clamped = bicubic(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        assert_eq!(knot_refusal(face, &clamped), None);
    }
}
