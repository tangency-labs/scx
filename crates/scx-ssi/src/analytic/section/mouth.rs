// Written for solidcorex. Apache-2.0.
//! The opened mouth of a near-tangent plane section (PF2786, PF2787; Brett's sub-resolution
//! ruling 12-10, clauses (a) and (b)).
//!
//! Where a plane and a cylinder along it, or a plane and a sphere, part by no more than the
//! tolerance at their nearest, [`super::section`] answers one tangent line or a touch point
//! (the depth rule). A caller that has read the place as a wall thinner than the resolution
//! between two voids asks for the mouth instead: two lines or a circle, the edges of the
//! opening, where the surfaces part by the zone: the section by the plane moved the zone
//! towards the quadric. The curves lie on the quadric exactly and stand the zone off the
//! plane, recorded as each curve's [`near`](super::super::IntersectionCurve::near): the
//! material between the plane and the quadric inside them, thinner than the resolution
//! everywhere, is opened.
//!
//! The same for a quadric that passes the plane by less than the tolerance (a hole that
//! breaks a wall's end by `h`): the exact crossing would leave the wall's sub-resolution
//! sliver beside each of its edges, and notches `h` deep in the faces the section's curve
//! crosses, which the rest of the Boolean reads as touches (the depth rule there too) and
//! cannot build below a few nanometres; opened at the zone, the mouth is one construction
//! for every place from `-zone` to the tolerance, continuous across the touch.
//!
//! A quadric farther than the zone from the plane leaves a wall at or above the resolution,
//! which is not opened (clause (e)): `None`, as for any other pair.

use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Closed, Cylinder, Plane, Sphere, Surface};

use super::super::Intersection;
use super::super::clip::{Axes, Clip, Part, step_bounds};
use super::{Found, Order, Transversal, Z, add, clipped, cut_heights, heights, lean, scale};

/// The mouth of `s` over `se` against `plane` over `pe` (module docs), its curves oriented by
/// `order`; `None` where the pair is no near-tangent plane and cylinder along it, or plane and
/// sphere, within `tol` and past `-zone`.
pub(in crate::analytic) fn opened(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    zone: f64,
    order: Order,
) -> Option<Closed<Intersection>> {
    let p0 = plane.frame().origin();
    let mut found = Found::default();
    let near = match s {
        Surface::Cylinder(k) => cylinder(k, se, plane, pe, tol, zone, &mut found)?,
        Surface::Sphere(k) => sphere(k, plane, p0, tol, zone, &mut found)?,
        _ => return None,
    };
    let part = Part::of(s, se)?;
    let flat = Part::plane(plane, pe);
    let clip = match order {
        Order::PlaneSecond => Clip::new(part, flat, tol),
        Order::PlaneFirst => Clip::new(flat, part, tol),
    };
    let mut answer = clipped(&clip, found, tol);
    if let Closed::Solved(Intersection::Pieces { curves, .. }) = &mut answer {
        for c in curves {
            c.near = Length::from_mm(near);
        }
    }
    Some(answer)
}

/// A cylinder whose axis runs along the plane within half the zone over the heights where
/// both faces lie: the two lines, and how far they may stand from the plane (the zone). The
/// lines run along the axis, so their stand-off from the plane changes by the lean over the
/// height: they are placed from the end where they stand farthest, the zone off the plane
/// there and nearer it everywhere else, so no wall the zone thick or more is opened (clause
/// (e)). A lean of half the zone or more would bring the lines' near end to the plane or past
/// it: no mouth, and the depth rule's answer stands (PF2937).
///
/// The heights are the cylinder face's cut to the plane face's span ([`cut_heights`]), as the
/// depth rule reads them: the wall lies only where both faces do (PF2938).
fn cylinder(
    k: &Cylinder,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<f64> {
    let n = *plane.frame().z();
    let p0 = plane.frame().origin();
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let nz = nl[2];
    let d = n.dot(p0 - axes.o);
    let (_, face) = step_bounds(|p| k.to_step(p), se);
    let [v0, v1] = cut_heights(face, heights(&axes, plane, pe))?;
    let (vm, hh) = (0.5 * (v0 + v1), 0.5 * (v1 - v0));
    // Along the plane within half the zone over the height: the lines' stand-off changes by
    // twice this from end to end.
    let lean_by = nz.abs() * hh;
    if s == 0.0
        || !matches!(
            lean_by.partial_cmp(&(0.5 * zone)),
            Some(core::cmp::Ordering::Less)
        )
    {
        return None;
    }
    let dm = (d - nz * vm) / s;
    // How far the cylinder passes the plane at its deepest, along the plane's normal.
    let depth = s * (r - dm.abs());
    if !(depth <= tol && depth > -zone) {
        return None;
    }
    // The plane moved towards the axis by the zone less the lean: the lines stand the zone
    // off it at their far end and `zone - 2 lean_by` (above none) at the near one.
    let delta = dm.abs() - (zone - lean_by) / s;
    if !(0.0..r).contains(&delta) {
        return None;
    }
    let half = ((r - delta) * (r + delta)).sqrt();
    let toward = scale(e_r, delta * dm.signum());
    for side in [1.0, -1.0] {
        let at = add(add(toward, scale(e_t, side * half)), scale(Z, vm));
        found.line(axes.point(at), axes.z, Transversal)?;
    }
    Some(zone)
}

/// A sphere within `tol` of the plane: the circle, and how far it may stand from the plane.
fn sphere(
    k: &Sphere,
    plane: &Plane,
    p0: Point3,
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<f64> {
    let o = k.frame().origin();
    let big = k.radius().mm();
    let fp = plane.frame();
    let n = *fp.z();
    let d = n.dot(p0 - o);
    let depth = big - d.abs();
    if !(depth <= tol && depth > -zone) {
        return None;
    }
    // The plane moved the zone towards the centre.
    let h = d.abs() - zone;
    if !(0.0..big).contains(&h) {
        return None;
    }
    let rho = ((big - h) * (big + h)).sqrt();
    let c = o + n * (h * d.signum());
    found.conic(c, *fp.x() * rho, *fp.y() * rho, true, Transversal);
    Some(zone)
}
