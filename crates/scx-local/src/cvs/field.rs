// Written for solidcorex. Apache-2.0.
//! Edit Face (row PF6090): one face of a body displaced in place by an offset field
//! ([`OffsetField`]), the edit a client keeps and adds again on every evaluation, and the
//! field a client's control-point moves make. The pin's ops `surface_cvs::field`
//! (`field_of_moves`, `field_face`).
//!
//! The face is edited on its control net as [`face_net`](super::face_net) reads it: a NURBS
//! face that is its surface's whole box on that surface, an analytic face on its exact NURBS
//! form, a plane face on the Coons spline of its edges (each kept by the edit: Edit Face is
//! asked for; nothing is converted on its own). The field is added to the net's surface on
//! its own box ([`OffsetField::apply`]); a rational net (an analytic face's form) takes it as
//! its points moved, their weights kept. A side the field leaves where it was (its boundary
//! curve read on the displaced surface against the net's, [`moved_sides`]) does not move, so
//! its edge and the faces across it stay as they are. A side the field moves is followed by
//! the faces across it as a control-point move's is ([`move_face_cvs`](super::move_face_cvs)):
//! that needs the field made on the face's net as it is now, since the points that move are
//! named by the net ([`NetUnsupported::NetChanged`]).
//!
//! **A side moved on another net.** Where no other face has to follow, no point has to be named
//! ([`alone`]): the moved side is one edge that only this face uses, the face lies on a NURBS
//! surface of its own, and a corner that moves ends no edge of another face. The field is then
//! read as the displacement it is, `S(u, v) + D(u, v)` on both nets' knots, and the side's edge
//! and vertices are those of that surface. A side another face shares stays as it was to its
//! ends, or the field is refused as before.
//!
//! **The range.** The field's knots are on `[0, 1]`, so it is read in fractions of the range the
//! face's surface has now: where the range has changed since the edit was made, the edit stretches
//! with the face, a side it moves as well as the inside. Only a field that holds the range it was
//! made on ([`OffsetField::range`]: one of [`field_of_moves`], or given by
//! [`OffsetField::with_range`]) can tell. It is refused where it moves a side of a face with
//! another range now ([`NetRefusal::RangeChanged`]), and named in the report where it moves the
//! inside alone ([`WarningKind::EditStretched`]).
//!
//! The edit follows the fractions, not the place in space: a face whose surface was turned over along
//! an axis takes it from the other end. Its range is another one then, and that is told as above,
//! but for a range that is its own mirror image, `[-1, 1]` say, where nothing tells it.
//!
//! The joint net is counted from both nets' knots and paid for before it is built, and is
//! refused over [`MAX_NET_POINTS`] points ([`NetEditError::NetSize`]).
//!
//! The edit is exact (the field's sum is exact edits of the surface, and the side reading is
//! exact up to its rounding, [`moved_sides`]): nothing is owed.

use std::sync::Arc;

use scx_brep::op::{Cx, Done, Warning, WarningKind};
use scx_brep::{Brep, EdgeShape, Entity, FaceId};
use scx_curve::CurveError;
use scx_nurbs_surface::net_edit::{Index, MAX_NET_POINTS, NetEditError};
use scx_nurbs_surface::offset_field::{FieldError, Locks, OffsetField, moved_sides};

use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};

use super::{
    FaceNet, Form, NetMoved, NetRefusal, NetUnsupported, edit_net, follow_and_splice, on_side, zone,
};
use crate::error::{LocalDefect, LocalError, LocalRefusal};

impl From<FieldError> for LocalError {
    fn from(e: FieldError) -> Self {
        if e.kind() == scx_num::error::ErrorKind::Defect {
            Self::Defect(LocalDefect::Field(e))
        } else {
            Self::Refused(LocalRefusal::Net(NetRefusal::Field(e)))
        }
    }
}

/// The offset field of face `face` of `body`, on the net [`face_net`](super::face_net)
/// reads, with the control points `moves` names (net index `(i, j)` and displacement) moved
/// and every other point still ([`OffsetField::from_moves`] on the net's surface): the field
/// an Edit Face keeps. The pin's ops `surface_cvs::field_of_moves`.
///
/// # Errors
///
/// As [`face_net`](super::face_net) for the face; [`NetRefusal::Field`] for a move past the
/// net ([`FieldError::OutsideNet`]), not finite ([`FieldError::NotFinite`]) or held by a lock
/// ([`FieldError::Held`]), or on a net whose knots the field can't hold closely enough for a move
/// that long ([`FieldError::Merge`]).
pub fn field_of_moves(
    body: &Brep,
    face: FaceId,
    moves: &[(Index, [f64; 3])],
    locks: Locks,
    cx: &mut Cx<'_>,
) -> Result<OffsetField, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let (net, _) = edit_net(body, face, cx)?;
    Ok(OffsetField::from_moves(&net.surface, moves, locks)?)
}

/// `body` with face `face` displaced by `field` (on its net as [`face_net`](super::face_net)
/// reads it, which the face keeps), every other face as it was, unless a side the field moves
/// carries an edge into it: that face then follows, as a control-point move's neighbours do
/// ([`move_face_cvs`](super::move_face_cvs)). The pin's ops `surface_cvs::field_face`.
///
/// The edit stretches with the face: a field is read in fractions of the parameter range the face
/// has now, and one that holds no range of its own ([`OffsetField::range`]) can't tell that it was
/// another when the edit was made; nor can any where the surface was turned over along a range that
/// is its own mirror image (module docs).
///
/// # Errors
///
/// As [`face_net`](super::face_net) for the face; [`NetRefusal::Field`] for a field the net
/// refuses ([`FieldError::OtherNet`]: a rational net other than the one it was made on;
/// [`FieldError::Merge`]: a range so far from 0 for its width that the field's knots can't be placed
/// on it to a tenth of the resolution); [`NetRefusal::Edit`] with [`NetEditError::NetSize`] for a field and a
/// face that make a net of more than [`MAX_NET_POINTS`] points; [`NetRefusal::RangeChanged`] for a
/// field that moves a side and holds another range than the face's; [`NetUnsupported::NetChanged`]
/// for a field that moves a side of a face whose net is not the one it was made on, unless the
/// side is the face's alone (module docs); as [`move_face_cvs`](super::move_face_cvs)
/// for the faces that follow a moved side.
pub fn field_face(
    body: &Brep,
    face: FaceId,
    field: &OffsetField,
    cx: &mut Cx<'_>,
) -> Result<Done<NetMoved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let (net, form) = edit_net(body, face, cx)?;
    pay(field, &net.surface, cx)?;
    let [still, displaced] = field.apply_on_joint_net(&net.surface)?;
    // The sides the field moved, read off the displaced surface against the net's, and the
    // boundary points of the displaced net on them.
    let [u_min, u_max, v_min, v_max] = moved_sides(&net.surface, &displaced)?;
    let moved: Vec<Boundary> = [
        (Boundary::UMin, u_min),
        (Boundary::UMax, u_max),
        (Boundary::VMin, v_min),
        (Boundary::VMax, v_max),
    ]
    .into_iter()
    .filter_map(|(side, moved)| moved.then_some(side))
    .collect();
    let stretched = field.range_changed(&net.surface);
    if moved.is_empty() {
        let mut done = follow_and_splice(body, face, (net, form), displaced, &[], cx)?;
        if stretched {
            done.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::EditStretched,
            });
            done.report.warnings.sort();
        }
        return Ok(done);
    }
    if let Some(made_on) = field.range().filter(|_| stretched) {
        return Err(NetRefusal::RangeChanged { face, made_on }.into());
    }
    let after = displaced.points();
    let (rows, cols) = (after.nrows(), after.ncols());
    let other_net = (rows, cols) != net.dims();
    if other_net && !alone(body, &net, form, &moved, cx)? {
        return Err(NetUnsupported::NetChanged(face).into());
    }
    let sides = [
        Boundary::UMin,
        Boundary::UMax,
        Boundary::VMin,
        Boundary::VMax,
    ];
    let mut picked = Vec::new();
    for i in 0..rows {
        for j in 0..cols {
            let mut on = sides
                .iter()
                .filter(|&&s| on_side(s, (i, j), rows, cols))
                .map(|s| moved.contains(s));
            // A corner that is on a still side is still: on another net nothing ties it.
            let moves = if other_net {
                on.next() == Some(true) && on.all(|m| m)
            } else {
                on.any(|m| m)
            };
            if moves {
                picked.push((i, j));
            }
        }
    }
    let net = if other_net {
        FaceNet {
            ties: still.net_ties(zone(body))?,
            surface: Arc::new(still),
            sides: net.sides,
        }
    } else {
        net
    };
    follow_and_splice(body, face, (net, form), displaced, &picked, cx)
}

/// Pays for each knot of both nets and each vector of the field before they are read, and one for each point of the net
/// `field` and `surface` make together before it is built, and refuses one of more than
/// [`MAX_NET_POINTS`]. A field on the surface's own net adds none, and a rational surface takes no
/// other ([`OffsetField::apply`]).
fn pay(field: &OffsetField, surface: &NurbsSurface<3>, cx: &mut Cx<'_>) -> Result<(), LocalError> {
    if surface.is_rational() || field.on_net(surface) {
        return Ok(());
    }
    // Each knot is compared over the field's degree, and the longest vector is looked for.
    let [p, q] = field.degrees();
    let knots = |a: ParamAxis, p: usize| {
        let both = surface.knots(a).len() + field.knots(a).len();
        both.saturating_mul(p + 1)
    };
    let vectors = field.vectors().points().len();
    let read = knots(ParamAxis::U, p).saturating_add(knots(ParamAxis::V, q));
    charge(read.saturating_add(vectors), cx)?;
    let [rows, cols] = field.joint_dims(surface).ok_or(FieldError::Merge)?;
    let points = rows.checked_mul(cols).filter(|&n| n <= MAX_NET_POINTS);
    let Some(points) = points else {
        return Err(NetEditError::NetSize { rows, cols }.into());
    };
    charge(points, cx)
}

/// Pays `units` before the work they stand for, and looks at the stop.
fn charge(units: usize, cx: &mut Cx<'_>) -> Result<(), LocalError> {
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget = cx.budget();
    let paid = budget.charge(units as u64);
    cx.scratch.note_charged(budget.used());
    // No report carries it, as for the picks of a draft.
    cx.scratch.note_unreported(budget.used());
    paid.map_err(|e| LocalDefect::Curve(CurveError::from(e)).into())
}

/// Whether the sides `moved` of the face of `net` can take a displacement on another net: each is
/// one edge that only this face uses, and where a corner moves (both sides at it do) no edge but
/// the face's own ends at its vertex. Only a face on a NURBS surface of its own: an analytic
/// face's form is rational as a rule, and a plane's spline is made of its edges. The body's edges
/// are paid for each time they are read.
fn alone(
    body: &Brep,
    net: &FaceNet,
    form: Form,
    moved: &[Boundary],
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    if form != Form::Own {
        return Ok(false);
    }
    for side in moved {
        let mut on = net.sides.iter().filter(|(_, s)| s == side);
        let (Some(&(id, _)), None) = (on.next(), on.next()) else {
            return Ok(false);
        };
        let Some(edge) = body.edge(id) else {
            return Ok(false);
        };
        if edge.uses().count() != 1 || matches!(edge.shape(), EdgeShape::Collapsed) {
            return Ok(false);
        }
        for v in edge.ends() {
            let still = net.sides.iter().any(|&(e, s)| {
                !moved.contains(&s) && body.edge(e).is_some_and(|e| e.ends().contains(&v))
            });
            if still {
                continue;
            }
            charge(body.edges().len(), cx)?;
            let mut at = body.edges().filter(|e| e.ends().contains(&v));
            if at.any(|e| net.side(e.id()).is_none()) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
