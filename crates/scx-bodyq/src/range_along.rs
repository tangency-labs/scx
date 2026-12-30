// Written for solidcorex. Apache-2.0.
//! [`face_range_along`]: a certified interval holding `d . p` for every point `p` of a face, so
//! a caller can prove which side of a plane across `d` a face, a lump or a body lies on.
//!
//! The interval is the face's surface's range along `d` over the face's uv box
//! ([`Surface::range_along`](scx_surface::Surface::range_along): outward interval arithmetic,
//! never samples), met with the face's box seen along `d`, which is the tighter of the two on a
//! curved face whose enclosure is loose (a sphere's, by about a third of its radius). Both hold
//! the whole face, so their meet does too. A uv box holds the face's trim, so the interval can
//! be wider than the face (never narrower).

use scx_brep::Face;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::error::{BodyqDefect, BodyqError};

/// An interval holding `d . p` for every point `p` of `face` (see the module). `d` is taken
/// as given: the range scales with its length.
///
/// # Errors
///
/// [`BodyqDefect::NoFaceBox`] for a face whose uv box or surface range cannot be enclosed.
pub fn face_range_along(face: Face<'_>, d: Vec3) -> Result<Ivl, BodyqError> {
    let no_box = BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() });
    let uv = face.uv_box().ok_or(no_box)?;
    let mut r = face.surface().range_along(d, uv).ok_or(no_box)?;
    if let Some(bx) = face.bounding_box() {
        let s = box_along(bx, d);
        if s.lo <= r.hi && r.lo <= s.hi {
            r = Ivl::new(r.lo.max(s.lo), r.hi.min(s.hi));
        }
    }
    Ok(r)
}

/// The range of `bx` along `d`, rounded outward: the cheap first read where a face's box
/// (`Face::bounding_box`, stored) already decides, before [`face_range_along`].
#[must_use]
pub fn box_along(bx: Extent3d, d: Vec3) -> Ivl {
    let (lo, hi) = (bx.min(), bx.max());
    let part = |c: f64, a: f64, b: f64| Ivl::from(c) * Ivl::new(a, b);
    part(d.x, lo.x, hi.x) + part(d.y, lo.y, hi.y) + part(d.z, lo.z, hi.z)
}

/// An interval holding `d . p` for every point `p` of a cylinder's or a cone's face, by its axis:
/// the heights the face has along it, and about it the whole circle there. `None` for a face on
/// any other surface, or with no uv box.
///
/// It is tight where `d` is near the axis, however the body lies: [`face_range_along`] adds up
/// what each coordinate may be, so of a rod standing on a plate at an angle to the coordinates it
/// says that the rod reaches into the plate (issue 1059). Across the axis that one is the tighter
/// for a part of a turn.
#[must_use]
pub fn round_range_along(face: Face<'_>, d: Vec3) -> Option<Ivl> {
    let (frame, sense, radius, slope) = match face.surface() {
        Surface::Cylinder(c) => (c.frame(), c.sense(), c.radius(), 0.0),
        Surface::Cone(c) => (c.frame(), c.sense(), c.radius(), c.slope()),
        _ => return None,
    };
    let dot = |w: Vec3| {
        let part = |a: f64, b: f64| Ivl::from(a) * Ivl::from(b);
        part(d.x, w.x) + part(d.y, w.y) + part(d.z, w.z)
    };
    let uv = face.uv_box()?;
    let v = Ivl::new(uv.min().y, uv.max().y);
    // The heights of a face turned inside out run down its frame's axis.
    let up = v * Ivl::from(sense.sign());
    let widest = (Ivl::from(radius.mm()) + Ivl::from(slope) * v).mag();
    let across = dot(frame.x().into()).square() + dot(frame.y().into()).square();
    let about = round_up(widest * across.sqrt().hi);
    Some(dot(frame.origin().to_vec()) + dot(frame.z().into()) * up + Ivl::new(-about, about))
}
