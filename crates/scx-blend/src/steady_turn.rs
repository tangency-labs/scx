// Written for solidcorex. Apache-2.0.
//! Straight edges read for a price, and walls that turn from their neighbour by one angle all along
//! such an edge (row `PF13048`).
//!
//! Whether a part turns away at an edge is read at one place of it, its middle or an end. Along a
//! straight edge that place speaks for all of it only where the normal of both faces is one along
//! the edge: on a plane, a cylinder or a cone, whose straight edges are its rulings, and on a surface
//! swept along the edge. A wall ruled between two lines that are not parallel can turn out at one end
//! and in at the other, and is none.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::carry_on::parallel;
use crate::flat::{Halt, extruded_along, pay, pay_wall, read_as};

/// The start and the unit direction of the line edge `e` runs on, within `tol`; `None` where it is not
/// straight.
///
/// # Errors
///
/// [`Halt`]: a unit for the edge, one for the ends of a spline and one for each of its poles, before
/// it is read.
pub(crate) fn straight(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, Halt> {
    pay(1, budget, stop)?;
    match body.edge(e).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve { curve, interval }) => {
            curve.line_within_paid(*interval, tol, || {
                #[cfg(test)]
                crate::trace::sets_the_stop(stop, budget.used());
                pay(1, budget, stop)
            })
        }
        Some(EdgeShape::Collapsed) | None => Ok(None),
    }
}

/// Whether the normal of face `f` is one along every straight edge of it in direction `along` (the
/// module docs), a net read as the surface it is proved to be within `tol`. `false` where that is not
/// known.
///
/// # Errors
///
/// [`Halt`]: a unit for the face, what is stored of a net and of its boundary before it is read, and
/// the proof's own.
pub(crate) fn steady(
    body: &Brep,
    f: FaceId,
    along: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    pay(1, budget, stop)?;
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    pay_wall(face, budget, stop)?;
    if extruded_along(body, f).is_some_and(|d| parallel(d, along)) {
        return Ok(true);
    }
    if matches!(face.surface(), Surface::Nurbs(_)) {
        // the first read of the box the proof is made over
        face.uv_box_by(|n| pay(n, budget, stop))?;
    }
    let read = read_as(body, f, tol, budget, stop)?;
    Ok(matches!(
        read,
        Some(Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_))
    ))
}

/// Whether face `f` turns away from `across` at vertex `v` of it, a direction square to a straight
/// edge there: its normal out of the part leans along `across` by more than `tol`.
///
/// # Errors
///
/// [`Halt`]: as [`steady`], for what a net's normal at its corner is read from.
pub(crate) fn turns_away(
    body: &Brep,
    f: FaceId,
    v: (scx_brep::VertexId, Point3),
    (across, tol): (Vec3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    pay(1, budget, stop)?;
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    if matches!(face.surface(), Surface::Nurbs(_)) {
        pay_wall(face, budget, stop)?;
        face.uv_box_by(|n| pay(n, budget, stop))?;
    }
    Ok(crate::outline::outward_at(body, f, v).is_some_and(|n| n.dot(across) > tol))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
pub(crate) mod tests;
