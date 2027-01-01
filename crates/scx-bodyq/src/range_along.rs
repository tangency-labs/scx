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
use scx_num::expansion::{difference3, dot3, vec3};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::{Point3, Vec3};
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

/// [`face_range_along`], read tightly for a cylinder's or a cone's wall seen along its own axis or nearly so.
///
/// The surface's range there is a box of the arc times `d`: on a turned one the two parts of the
/// circle's lean, each as wide as the radius, no longer cancel in the box, and the wall reads far past its ends.
/// Here the circle's part is the greatest radius times how far `d` leans off the axis, a rounding where it does not
/// (row `PF10945`: a rod's wall on a turned block read across the plane it stands off).
///
/// Nothing of the face is left out at a cut or an end: a closed surface's uv box takes off what passes its cut by
/// a rounding's bar, and an open one's what passes its end, and what is taken off can stand farther out than all
/// that is left. So the surface is ranged over `uv`, which holds all of the face
/// ([`Face::uv_reach_by`](scx_brep::Face::uv_reach_by), read and paid for by the caller); where that passes the uv box
/// the range is the surface's over all of it, not met with the box of the part left.
///
/// # Errors
///
/// As [`face_range_along`].
pub fn face_heights(face: Face<'_>, uv: Extent2d, d: Vec3) -> Result<Ivl, BodyqError> {
    let no_box = BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() });
    let held = face.uv_box().ok_or(no_box)?;
    let past = uv.x_min() < held.x_min()
        || uv.x_max() > held.x_max()
        || uv.y_min() < held.y_min()
        || uv.y_max() > held.y_max();
    let read = if past {
        face.surface().range_along(d, uv).ok_or(no_box)?
    } else {
        face_range_along(face, d)?
    };
    let run = Ivl::new(uv.y_min(), uv.y_max());
    let (f, radius) = match face.surface() {
        Surface::Cylinder(c) => (c.frame(), Ivl::from(c.radius().mm())),
        Surface::Cone(c) => {
            let grows = Ivl::from(c.slope()) * run;
            (c.frame(), Ivl::from(c.radius().mm()) + grows)
        }
        _ => return Ok(read),
    };
    let dot = |x: f64, y: f64, z: f64| {
        Ivl::from(x) * d.x.into() + Ivl::from(y) * d.y.into() + Ivl::from(z) * d.z.into()
    };
    let o = f.origin();
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| dot(a.as_vec().x, a.as_vec().y, a.as_vec().z));
    let lean = (Ivl::from(radius.mag()) * (x.square() + y.square()).sqrt()).hi;
    Ok(read.narrowed(dot(o.x, o.y, o.z) + run * z + Ivl::new(-lean, lean)))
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
    round_range(face, d, |o| {
        let part = |a: f64, b: f64| Ivl::from(a) * Ivl::from(b);
        part(d.x, o.x) + part(d.y, o.y) + part(d.z, o.z)
    })
}

/// [`round_range_along`] of `d . (p - from)`, the difference of the axis' own point and `from` taken
/// before it is multiplied: near `from` it is rounded by the size of the face, not by how far out it lies.
pub(crate) fn round_range_from(face: Face<'_>, d: Vec3, from: Point3) -> Option<Ivl> {
    round_range(face, d, |o| {
        dot3(&difference3(o, from), &vec3(d)).enclosure()
    })
}

/// The range of a cylinder's or a cone's face along `d`, `foot` the height of a point of its axis.
fn round_range(face: Face<'_>, d: Vec3, foot: impl Fn(Point3) -> Ivl) -> Option<Ivl> {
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
    Some(foot(frame.origin()) + dot(frame.z().into()) * up + Ivl::new(-about, about))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_brep::Document;
    use scx_brep::iso_face::{box_loops, iso_sheet};
    use scx_num::budget::Budget;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

    use super::*;

    /// A wall from a quarter of the turn to 1/64 past the cut of its net, which stands out to 3 in that 1/64 and
    /// nowhere else past 1. With the knots at `2^45` the uv box takes the 1/64 for a rounding: the range read from it
    /// misses the 3; the heights hold it.
    #[test]
    fn what_a_far_cut_takes_off_is_not_left_out_of_the_heights() {
        let net = |knots: &[f64], ring: &[[f64; 2]]| {
            let mut u = vec![knots[0]];
            u.extend_from_slice(knots);
            u.push(knots[knots.len() - 1]);
            let u = KnotVector::new(1, u).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = ring
                .iter()
                .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
                .collect();
            let points = Net::new(ring.len(), 2, points).unwrap();
            NurbsSurface::new(u, v, points, None).unwrap()
        };
        let past = 1.0 / 64.0;
        let [e, n, w, s, out] = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [3.0, 0.1]];
        for base in [0.0, f64::from(1 << 15) * f64::from(1 << 30)] {
            let at = |t: f64| base + t;
            let held = net(
                &[0.25, 0.5, 0.75, 1.0, 1.0 + past].map(at),
                &[n, w, s, e, out],
            );
            let ring = [e, out, n, w, s, e];
            let wall = net(&[0.0, past, 0.25, 0.5, 0.75, 1.0].map(at), &ring);
            let wall = wall.with_period(ParamAxis::U).unwrap();
            let doc = Document::default();
            let over = Extent2d::from_bounds(at(0.25), 0.0, at(1.0 + past), 1.0).unwrap();
            let on = Surface::Nurbs(Arc::new(held.clone()));
            let loops = box_loops(&over).unwrap();
            let mut budget = Budget::unlimited();
            let (sheet, id) = iso_sheet(&on, &held, loops, false, &mut budget, doc).unwrap();
            let mut d = sheet.into_draft();
            d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let face = body.face(id).unwrap();
            let whole = face.uv_reach_by(|_| Ok::<_, ()>(())).unwrap().unwrap();
            let heights = face_heights(face, whole, Vec3::X);
            assert!(heights.unwrap().hi >= 3.0, "{base}");
            if base > 0.0 {
                assert!(face_range_along(face, Vec3::X).unwrap().hi < 3.0);
            }
        }
    }
}
