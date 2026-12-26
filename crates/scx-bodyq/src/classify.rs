// Written for solidcorex. Apache-2.0.
//! [`classify_point`]: the three steps in order.

use scx_brep::{Brep, Entity, RegionId};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::near::nearest_region;
use crate::on::{on_entity, on_kinds};
use crate::rays::{Cast, RAYS, Rays, cast, cast_sampled};

/// Where a point lies against a body.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PointClass {
    /// Inside this region, away from the boundary: [`RegionId::OUTSIDE`] or one of the
    /// body's own.
    In(RegionId),
    /// On this face, edge or vertex, within coincidence of it.
    On(Entity),
}

/// Where `p` lies against `body`: in a region, or on a face, edge or vertex (see the
/// crate's note for the method).
///
/// The work is charged to `budget`, one unit for each inversion and two for each piece
/// of curve an intersection isolates, and `stop` is checked before each face; the same
/// body and point charge the same work every time.
///
/// # Errors
///
/// - [`BodyqError::Refused`] for a point with a coordinate that is not finite.
/// - [`BodyqError::Unsupported`] when no ray is clean and the nearest boundary point is one
///   where more than two regions meet. A NURBS face or edge the ray cannot decide against
///   makes that ray unclean; it is no refusal.
/// - [`BodyqError::Exhausted`] when `budget` runs out and [`BodyqError::Cancelled`] when
///   `stop` is set; neither leaves anything behind.
/// - [`BodyqError::Defect`] on a body whose geometry the method should take and cannot,
///   among them [`BodyqDefect::NoFaceBox`] for a body with a face that cannot be enclosed.
pub fn classify_point(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointClass, BodyqError> {
    classify_with(body, p, &RAYS, budget, stop)
}

/// [`classify_point`] for an operation run under `proofs`: a mode that takes the estimate of a
/// procedural face's net as stated ([`scx_surface::Procedural::stated_estimate`]) reads the face
/// through it, which the face owes ([`Owed::OffsetFit`](scx_num::cert::Owed::OffsetFit));
/// [`Proofs::Prove`], and [`classify_point`] always, has the estimate proved first (row PF7071).
/// Everything else is certified in every mode.
///
/// # Errors
///
/// As [`classify_point`].
pub fn classify_point_under(
    body: &Brep,
    p: Point3,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointClass, BodyqError> {
    classify_by(body, p, &RAYS, Rays::Certified(proofs), budget, stop)
}

/// The Sample arm of [`Owed::PointClass`](scx_num::cert::Owed::PointClass) (row PF3769): where
/// `p` lies against `body` as the pin's `BrepQuery::point_3d_classify` reads it, its rays
/// meeting each NURBS face by the pin's ray fire (a tree walk and a local f64 solve,
/// [`scx_surface::intersect_line_sampled`]) instead of the certified box search. The steps,
/// the rays and their order, the clean-hit rules and the fallback are [`classify_point`]'s, so
/// only a NURBS crossing the local solve misses can change the answer. Charged and stopped as
/// [`classify_point`]. Only a sampled arm calls it (it takes the arm's licence), and the
/// answer is that arm's own reading, which leaves it only through the arm's
/// [`Unproved`](scx_num::cert::Unproved).
///
/// # Errors
///
/// As [`classify_point`].
pub fn classify_point_sampled(
    licence: &Licence<'_>,
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointClass, BodyqError> {
    classify_by(body, p, &RAYS, Rays::Sampled(licence), budget, stop)
}

/// The region the first ray of [`classify_point_sampled`] reads from `p`, without its
/// boundary step (the pin's `point_3d_classify` with its boundary test off, as
/// `keeps_material_behind` fires it first): `Some` of that region where the ray is clean, the
/// outside for a point outside the body's box, `None` where the ray is not clean. Only the
/// first ray is read: a point on the boundary mostly grazes, and the full classification
/// answers it without rays. A point off the boundary is in the region
/// [`classify_point_sampled`] gives it (that ray is its first read); a point on the boundary
/// may read either region beside it. A caller that needs only "in a solid region, or on the
/// boundary" (both keep material) takes a solid region here as that answer and asks
/// [`classify_point_sampled`] for every other. Charged and stopped as [`classify_point`];
/// sampled as [`classify_point_sampled`] (the arm's licence).
///
/// # Errors
///
/// As [`classify_point`], but [`BodyqError::Unsupported`] is never given (the fallback is
/// not run).
pub fn ray_region_sampled(
    licence: &Licence<'_>,
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RegionId>, BodyqError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    stop.check()?;
    let Some(body_box) = body.bounding_box() else {
        return Ok(None);
    };
    if !body_box.contains_point(p, 0.0) {
        return Ok(Some(body.outside().id()));
    }
    let len = body_box.max_distance_to_point(p) * 1.0625 + 1.0;
    let Some(&d) = RAYS.first() else {
        return Ok(None);
    };
    let read = cast_sampled(licence, body, p, d, len, budget, stop)?;
    Ok(match read {
        Cast::Clean(r) => Some(r.unwrap_or_else(|| body.outside().id())),
        Cast::Unclean => None,
    })
}

/// The vertex or edge of `body` that `p` is on, as [`classify_point`] gives it in
/// [`PointClass::On`]; `None` for a point on a face alone, or off the boundary.
///
/// perf: a caller that asks only for the edges searches no face and fires no ray (row PF6562:
/// over a body of NURBS faces each of these is a search of every face it may meet).
///
/// # Errors
///
/// [`BodyqError`] for a point that is not finite, and as [`classify_point`]'s boundary step.
pub fn edge_or_vertex_at(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Entity>, BodyqError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    stop.check()?;
    match body.bounding_box() {
        Some(b) if !b.contains_point(p, 0.0) => Ok(None),
        _ => on_kinds(body, None, p, false, budget, stop),
    }
}

/// [`classify_point`] with the rays `rays` tried in order before the fallback.
pub(crate) fn classify_with(
    body: &Brep,
    p: Point3,
    rays: &[Vec3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointClass, BodyqError> {
    classify_by(body, p, rays, Rays::Certified(Proofs::Prove), budget, stop)
}

/// [`classify_with`], each ray's faces read as `read` says.
fn classify_by(
    body: &Brep,
    p: Point3,
    rays: &[Vec3],
    read: Rays<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PointClass, BodyqError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    stop.check()?;
    let outside = PointClass::In(body.outside().id());
    // A body with no box is empty, all outside, unless a face has no box: then no
    // answer can be proved (a face that cannot be enclosed is no evidence of absence).
    let Some(body_box) = body.bounding_box() else {
        return match body.faces().find(|f| f.bounding_box().is_none()) {
            Some(f) => Err(BodyqError::Defect(BodyqDefect::NoFaceBox { face: f.id() })),
            None => Ok(outside),
        };
    };
    // Every box is grown by its entity's accuracy and the resolution, so a point outside
    // the body's box is on nothing and in the outside region.
    if !body_box.contains_point(p, 0.0) {
        return Ok(outside);
    }
    if let Some(e) = on_entity(body, p, budget, stop)? {
        return Ok(PointClass::On(e));
    }
    // Each ray runs past the far side of the body's box.
    let len = body_box.max_distance_to_point(p) * 1.0625 + 1.0;
    for &d in rays {
        let read = match read {
            Rays::Sampled(licence) => cast_sampled(licence, body, p, d, len, budget, stop)?,
            Rays::Certified(proofs) => cast(body, p, d, len, proofs, budget, stop)?,
        };
        if let Cast::Clean(r) = read {
            return Ok(PointClass::In(r.unwrap_or_else(|| body.outside().id())));
        }
    }
    nearest_region(body, &body_box, p, budget, stop).map(PointClass::In)
}

/// What each ray alone tells, in order: for the determinism test.
#[cfg(test)]
pub(crate) fn each_ray(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Option<RegionId>>, BodyqError> {
    let body_box = body.bounding_box().expect("a bounded body");
    let len = body_box.max_distance_to_point(p) * 1.0625 + 1.0;
    RAYS.iter()
        .map(|&d| {
            cast(body, p, d, len, Proofs::Prove, budget, stop).map(|c| match c {
                Cast::Clean(r) => Some(r.unwrap_or_else(|| body.outside().id())),
                Cast::Unclean => None,
            })
        })
        .collect()
}
