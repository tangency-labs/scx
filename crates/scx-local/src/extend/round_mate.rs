// Written for solidcorex. Apache-2.0.
//! Move a free ruling by sliding the round on its tangent plane.

use super::{ExtendRefusal, Extended, mate};
use crate::{LocalError, LocalRefusal, Motion, move_faces};
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId,
    op::{Cx, Done},
};
use scx_curve::Curve;
use scx_num::{
    fmath,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Plane, Surface};

/// How much of the free boundary is to meet the target plane.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MateScope {
    /// Move only the selected edge. Pin the far end of an adjacent ruling.
    Edge,
    /// Continue through the shared corners of the open rim.
    Contour,
}

/// Move a planar face and its incident straight fillets as one rim.
/// Returns `None` if its adjacent walls or meetings need a general reblend.
/// The target must have the same orientation as the original face.
///
/// # Errors
///
/// A different document, cancellation or exhausted budget.
pub fn try_move_rounded_rim(
    body: &Brep,
    id: FaceId,
    target: &Plane,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<crate::Moved>>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let Surface::Plane(old) = face.surface() else {
        return Ok(None);
    };
    if face.loops().len() != 1
        || old.frame().z().as_vec().dot(*target.frame().z()) <= crate::TANGENT_ANGLE
        || !face.uses().any(|u| {
            u.edge().fins().any(|f| {
                f.face != id
                    && body
                        .face(f.face)
                        .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
            })
        })
    {
        return Ok(None);
    }
    let Some(seed) = face.uses().next() else {
        return Ok(None);
    };
    super::rim::slide(body, seed.edge().id(), Some(id), target, false, cx)
}

/// Mate a free boundary to a plane, allowing an open cylindrical round to
/// slide on its tangent support. On a continuous planar rim the common
/// tangent plane moves with the whole belt. For a single edge the other free vertices stay
/// fixed. Adjacent rounds may need tangent transitions between their
/// moving and stationary ends.
/// The radius is kept. The straight free ruling may turn in its own plane.
/// For a trim on fixed supports use [`crate::mate_sheet_edge`] or
/// [`crate::mate_sheet_edge_local`] instead.
///
/// # Errors
///
/// As for the fixed mate and [`crate::move_faces`]. An ambiguous return,
/// a missed corner or a second obstruction is not resolved by moving more faces.
pub fn mate_sheet_edge_with_round(
    sheet: &Brep,
    edge: EdgeId,
    plane: &Plane,
    scope: MateScope,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    let target = Surface::Plane(*plane);
    let all = scope == MateScope::Contour;
    let mut budget = cx.budget();
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    if sheet.resolution() == cx.doc.resolution()
        && let Some(done) = cx.metered(&mut budget, |cx| {
            if !all && let Some(done) = super::rim::revisit(sheet, edge, plane, cx)? {
                return Ok(Some(done));
            }
            super::rim::slide(sheet, edge, None, plane, !all, cx)
        })?
    {
        return Ok(done);
    }
    let err = match cx.metered(&mut budget, |cx| mate(sheet, edge, &target, all, cx)) {
        Ok(done) => return Ok(done),
        Err(e) => e,
    };
    let LocalError::Refused(LocalRefusal::Extend(
        ExtendRefusal::NoSection(at) | ExtendRefusal::NeverMeets(at) | ExtendRefusal::Flips(at),
    )) = &err
    else {
        return Err(err);
    };
    let Some((face, by, pinned)) = carry(sheet, edge, *at, plane, all) else {
        return Err(err);
    };
    let first = cx.metered(&mut budget, |cx| move_faces(sheet, &[face], by, cx))?;
    let kept = first.changes.edges.kept(edge);
    let &[id] = kept.as_slice() else {
        return Err(err);
    };
    let second = cx.metered(&mut budget, |cx| mate(&first.body, id, &target, all, cx))?;
    let done = first.kind().then(second);
    let tol = sheet.resolution().zone().mm();
    if let Some((v, p)) = pinned
        && !done
            .body
            .vertex(v)
            .is_some_and(|q| q.point().distance(p) <= tol)
    {
        return Err(err);
    }
    Ok(done)
}

type Pin = Option<(scx_brep::VertexId, Point3)>;

fn carry(
    sheet: &Brep,
    pick: EdgeId,
    at: EdgeId,
    plane: &Plane,
    all: bool,
) -> Option<(FaceId, Motion, Pin)> {
    let edge = sheet.edge(pick)?;
    let mut rounds = sheet.edge(at)?.fins().filter_map(|u| {
        let f = sheet.face(u.face)?;
        if let Surface::Cylinder(c) = f.surface() {
            Some((f, c))
        } else {
            None
        }
    });
    let (face, c) = rounds.next()?;
    if rounds.next().is_some() || face.loops().len() != 1 || face.uses().count() != 4 {
        return None;
    }
    let side = sheet.face(crate::motion::open_return(sheet, face.id())?)?;
    let Surface::Plane(wall) = side.surface() else {
        return None;
    };
    let mut free = face
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().len() == 1);
    let rail = free.next()?;
    if free.next().is_some()
        || !matches!(
            rail.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    {
        return None;
    }
    let [a, b] = rail.ends();
    let (p, q) = (sheet.vertex(a)?.point(), sheet.vertex(b)?.point());
    let t = q - p;
    let axis = wall.frame().z().as_vec();
    let unit = t.normalized()?.as_vec();
    if unit.cross(*c.frame().z()).length() > crate::TANGENT_ANGLE {
        return None;
    }
    // The line may only move across the axis within the supporting
    // plane. Intersect both endpoint tracks with the requested plane.
    let up = axis.cross(unit);
    let n = plane.frame().z().as_vec();
    let den = up.dot(n);
    if den.abs() <= crate::TANGENT_ANGLE {
        return None;
    }
    let rise = |pt: Point3| up * ((plane.frame().origin() - pt).dot(n) / den);
    let (x, y, pin) = match (
        all || edge.ends().contains(&a),
        all || edge.ends().contains(&b),
    ) {
        (true, true) => (rise(p), rise(q), None),
        (true, false) => (rise(p), Vec3::ZERO, Some((b, q))),
        (false, true) => (Vec3::ZERO, rise(q), Some((a, p))),
        _ => return None,
    };
    let new = t + (y - x);
    let angle = fmath::atan2(axis.dot(t.cross(new)), t.dot(new));
    if !(angle.is_finite() && x.length().is_finite() && y.length().is_finite()) {
        return None;
    }
    Some((
        face.id(),
        Motion::TurnThenShift {
            point: p,
            axis: wall.frame().z(),
            angle,
            shift: x,
        },
        pin,
    ))
}
