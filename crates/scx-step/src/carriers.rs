// Written for solidcorex. Apache-2.0.
//! Part 42 curves and surfaces, as `scx-p21` holds them, into the kernel's kinds: the STEP
//! build's own conversion, public for another front end whose carriers are the same (scx-cadir's
//! neutral model, research 86 CD2), so a body read from either source is made of the same
//! geometry: the same quadric recognition within the resolution, the same swept and offset
//! closed forms, a cone kept a cone, and the same typed refusals.
//!
//! Values are in millimetres (the p21 reader scales a file's lengths before this step). An
//! entity that is not made is a [`BuildError::Pending`] (a kind a later task reads) or a
//! [`BuildError::Geometry`] (numbers that do not make the kind), naming the caller's `entity`.

use scx_curve::Curve;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_p21::part42::geom;
use scx_surface::Surface;

use crate::BuildError;
pub use crate::geom::{Ends, Hull, Recognize, Rim};
use crate::write::Unwritable;

/// The curve `c` is, named `entity` in an error.
///
/// # Errors
///
/// [`BuildError::Pending`] for a kind a later task reads; [`BuildError::Geometry`] where the
/// numbers do not make the kind.
pub fn curve(entity: u64, c: &geom::Curve) -> Result<Curve, BuildError> {
    crate::geom::curve(c).map_err(|n| n.at(entity))
}

/// The curve `c` is as an edge reads it, and whether it runs at `c`'s own parameter, named
/// `entity` in an error: [`curve`], with a two-point degree-1 B-spline of positive weights
/// read as the straight segment it is (PF1781, PF1802). Where the weights differ, the line
/// meets the curve's ends at its end parameters but runs evenly between them, so a pcurve
/// given over `c` is not one over the line (`false`).
///
/// # Errors
///
/// As [`curve`].
pub fn edge_curve(entity: u64, c: &geom::Curve) -> Result<(Curve, bool), BuildError> {
    crate::geom::edge_curve(c).map_err(|n| n.at(entity))
}

/// The surface `s` is, and where it is built as another kind than written (a B-spline proved a
/// quadric within `rec.kind`), the proved deviation from the written one; named `entity`
/// in an error.
///
/// # Errors
///
/// As [`curve`].
pub fn surface(
    entity: u64,
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
) -> Result<(Surface, Option<Length>), BuildError> {
    crate::geom::surface(s, rec).map_err(|n| n.at(entity))
}

/// Whether making `s` needs to know how far its face reaches ([`surface_over`]): a surface of
/// revolution or extrusion, or a replica, an offset or a trim of one.
#[must_use]
pub fn reaches(s: &geom::Surface) -> bool {
    crate::geom::reaches(s)
}

/// [`surface`] for a face with the vertices `corners`, whose edges lie in `reach`: a swept surface
/// that is no quadric is made over the piece that box needs, as the STEP build makes it. With
/// `None` such a surface is refused as [`surface`] refuses it.
///
/// # Errors
///
/// As [`curve`].
pub fn surface_over(
    entity: u64,
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    reach: Option<&Extent3d>,
) -> Result<(Surface, Option<Length>), BuildError> {
    crate::geom::cornered(s, rec, corners, reach).map_err(|n| n.at(entity))
}

/// The Part 42 curve of a kernel curve over the same parameter, the conversion the STEP writer
/// makes (the inverse of [`curve`], for a writer into another carrier model): a reversed conic
/// is written with its frame's z turned over, so the same point is at the same parameter.
///
/// # Errors
///
/// [`Unwritable::Curve`] for a kind with no Part 42 form here.
pub fn to_part42_curve(c: &Curve) -> Result<geom::Curve, Unwritable> {
    crate::write::geometry::curve(c)
}

/// The Part 42 surface of a kernel surface (the same set of points), and whether the surface's
/// natural normal is the Part 42 surface's own: a face on it is written with `same_sense`
/// true only where the face's normal and this agree. The conversion the STEP writer makes.
///
/// # Errors
///
/// [`Unwritable::Surface`] for a procedural surface, which has no Part 42 form but its net;
/// convert the net (`Surface::Nurbs`) instead.
pub fn to_part42_surface(s: &Surface) -> Result<(geom::Surface, bool), Unwritable> {
    let written = crate::write::geometry::surface(s)?;
    Ok((written, crate::write::geometry::surface_normal_agrees(s)))
}
