// Written for solidcorex. Apache-2.0.
//! A screw of a body with curved faces: the body cut on its characteristics, united with the
//! solid each front face sweeps (the pin's `swept_volume` prism route under
//! `Motion::Screw`: `solidcore-ops` `swept_volume` with the kernel's `screw_characteristic`
//! and `screw_prism_embeds`; the pin never takes its envelope route under a screw).
//!
//! Under a screw about the unit axis `a` through `o` advancing `c` per radian, a point `x`
//! moves with the velocity (per radian) `t(x) = a x (x - o) + c a`. A point of the boundary
//! with outward normal `n` leaves the body where `n . t > 0` (a **front** point). Each face is
//! cut where `n . t` changes sign ([`characteristic`], the pin's `screw_characteristic`):
//!
//! - a plane of normal `n`: `(n x a) . (x - o) = -c (n . a)`, the plane square to `n x a`
//!   (none for a plane square to the axis, where `n . t = c (n . a)` all over);
//! - a sphere about `s`: `(x - s) . (a x (s - o) + c a) = 0`, the plane through its centre;
//! - a cylinder, cone or torus about an axis `e` parallel to `a`: coaxial, a cylinder moves
//!   along itself, a cone keeps one sign (`n . a` the same all round, `n . (a x r)` nought),
//!   a torus changes sign on its equator (`n . t = c sin w`); off the axis, a cylinder's
//!   `n . a` is nought and it is cut, as turned, on the meridian plane of both axes.
//!   A cylinder, cone or torus about an axis not parallel to the screw's, or a cone or torus
//!   about a parallel one off it, is refused ([`SweepSolidUnsupported::ScrewFace`], the
//!   pin's `ScrewOffAxis`): its characteristic is no plane.
//!
//! The swept solid is the cut body united with the screw prism of each front face
//! ([`prism`]), each decided one to one before any is built ([`embeds`], the pin's
//! `screw_prism_embeds`: a sphere's piece is refused, [`SweepSolidUnsupported::ScrewCrosses`]),
//! and no vertex of a front face on the axis ([`SweepSolidRefusal::OnAxis`]).

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::frame::Frame;
use scx_surface::Surface;

use crate::MakeError;
use crate::sweep_envelope::{cut_at, leads_by};
use crate::sweep_screw::{Helical, embeds, prism, screw_of};
use crate::sweep_solid::{
    Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, joined,
};
use crate::sweep_turn_faces::{plane, unit};

/// The pin's `SMALL`: a cross product of unit vectors, or a distance against
/// `max(|o - c|, 1)`, this small is taken as none.
const SMALL: f64 = 1e-12;

/// Whether this route takes `face`: on a plane, sphere, cylinder, cone or torus.
pub(crate) fn takes_face(face: Face<'_>) -> bool {
    face.surface().is_analytic()
}

/// The solid `body` (every face [`takes_face`]) fills under the screw `h` (the module docs).
///
/// # Errors
///
/// - [`SweepSolidUnsupported::ScrewFace`] for a face with no plane for its characteristic,
///   [`SweepSolidUnsupported::ScrewCrosses`] for a front piece its screw may carry across
///   itself, [`SweepSolidRefusal::OnAxis`] for a vertex of a front piece on the axis.
/// - The cut's, the pieces' and the union's errors.
pub(crate) fn screw(body: &Brep, h: &Helical, cx: &mut Cx<'_>) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let cut = cut_at(body, |f| characteristic(f, h), cx)?;
    let mut front = Vec::new();
    for face in cut.faces() {
        if leads_by(face, |x| h.velocity(x), moves_along(face, h))? {
            front.push(face);
        }
    }
    if front.is_empty() {
        return Err(SweepSolidError::Defect {
            why: "a screwed body has no front face",
        });
    }
    // Decided before any piece is built: each front piece's prism is one to one, and no
    // vertex of it stays on the axis.
    for &face in &front {
        embeds(face, h)?;
        read(face, h)?;
        for u in face.uses() {
            for v in [u.edge().start(), u.edge().end()] {
                if (v.point() - h.origin).cross(h.axis).length() <= zone {
                    return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                        vertex: v.id(),
                    }));
                }
            }
        }
    }
    let screw = screw_of(h, doc)?;
    let end = h.end()?;
    let mut pieces = Vec::with_capacity(front.len());
    for &face in &front {
        cx.stop.check().map_err(MakeError::from)?;
        pieces.push(prism(face, h, &screw, &end, cx)?);
    }
    let refs: Vec<&Brep> = pieces.iter().collect();
    // perf: (SD175) against the pin (instructions, with the volume): a rod about the axis 0.85x, a
    // torus 0.34x; a frustum whose two front pieces share their rim 64x (197.8e9 against
    // 3.1e9), the coincident screw walls on that rim read through their nets by the union.
    let done = boolean_all(&cut, &refs, BooleanOp::Union, cx)?;
    Ok(Swept {
        body: joined(done.body, cx)?,
        route: Route::ScrewFaces,
        pieces: pieces.len(),
        warnings: done.report.warnings,
    })
}

/// Whether the union reads the screw wall of every edge of the front piece `face`: a line
/// (the closed forms of a line on a screwed line, PF1577), a circle about the screw's axis
/// square to it (whose screw wall is its cylinder), or a circle beside the axis square to it
/// (a level arc: `scx_surface`'s closed forms of a level or upright curve against a level
/// circle's screw wall, and of a circle against an upright line's, PF1917; two pieces of one
/// level line or circle, as a characteristic cut leaves on a rim two front pieces share,
/// meet in `scx_ssi`'s closed form, PF1939), or any other circle or ellipse whose plane the
/// lead outruns (`scx_surface::screw_outruns_lean`: its wall meets its plane only on it, so the
/// union reads the conic, the rest of its conic and the upright lines' walls against it by
/// closed forms, PF2053: the slanted rod's elliptic rim); a seam stands no wall. The wall of
/// any other curve is refused up front, before anything is built.
///
/// # Errors
///
/// [`SweepSolidUnsupported::ScrewFace`] for such a piece.
fn read(face: Face<'_>, h: &Helical) -> Result<(), SweepSolidError> {
    // a seam (an edge the piece uses twice) sweeps inside the prism, with no wall
    let seam = |u: &scx_brep::Use<'_>| {
        face.uses()
            .filter(|w| w.edge().id() == u.edge().id())
            .count()
            > 1
    };
    let ok = face.uses().all(|u| {
        seam(&u)
            || match u.edge().shape() {
                EdgeShape::Collapsed
                | EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => true,
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } if about(c.frame(), h).is_some() => true,
                EdgeShape::Curve {
                    curve: c @ (Curve::Circle(_) | Curve::Ellipse(_)),
                    interval,
                } => scx_surface::screw_outruns_lean(c, interval, h.origin, h.axis, h.per_radian),
                EdgeShape::Curve { .. } => false,
            }
    });
    if ok {
        Ok(())
    } else {
        Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::ScrewFace { face: face.id() },
        ))
    }
}

/// For a frame's z axis parallel to the screw's, whether it is the screw's axis; `None`
/// where they are not parallel.
fn about(f: &Frame, h: &Helical) -> Option<bool> {
    let e = f.z().as_vec();
    (h.axis.cross(e).length() <= SMALL).then(|| {
        let oc = f.origin() - h.origin;
        (oc - e * oc.dot(e)).length() <= SMALL * oc.length().max(1.0)
    })
}

/// The pin's `screw_characteristic` of `face`'s surface (the module docs): the planes that
/// cut it where `n . t` changes sign; none where it keeps one sign or the surface moves
/// along itself.
///
/// # Errors
///
/// [`SweepSolidUnsupported::ScrewFace`] where that is no plane.
fn characteristic(face: Face<'_>, h: &Helical) -> Result<Vec<Surface>, SweepSolidError> {
    let (a, c, lead) = (h.axis, h.origin, h.per_radian);
    let off = || SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewFace { face: face.id() });
    match face.surface() {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            let m = n.cross(a);
            let len = m.length();
            if len <= SMALL {
                return Ok(Vec::new());
            }
            let m = m * (1.0 / len);
            Ok(vec![plane(c + m * (-lead * n.dot(a) / len), m)?])
        }
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            Ok(vec![plane(o, unit(a.cross(o - c) + a * lead)?)?])
        }
        Surface::Cylinder(s) => match about(s.frame(), h) {
            Some(true) => Ok(Vec::new()),
            Some(false) => {
                let (o, e) = (s.frame().origin(), s.frame().z().as_vec());
                let oc = o - c;
                let w = oc - e * oc.dot(e);
                Ok(vec![plane(o, unit(e.cross(w))?)?])
            }
            None => Err(off()),
        },
        Surface::Cone(s) => match about(s.frame(), h) {
            Some(true) => Ok(Vec::new()),
            _ => Err(off()),
        },
        Surface::Torus(s) => match about(s.frame(), h) {
            Some(true) => Ok(vec![plane(s.frame().origin(), s.frame().z().as_vec())?]),
            _ => Err(off()),
        },
        _ => Err(off()),
    }
}

/// Whether the screw carries `face`'s surface along itself everywhere (the pin's
/// `Characteristic::Along`): a cylinder about the screw's axis.
fn moves_along(face: Face<'_>, h: &Helical) -> bool {
    matches!(face.surface(), Surface::Cylinder(s) if about(s.frame(), h) == Some(true))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::{Point3, Vec3};

    #[test]
    fn a_frame_about_the_screw_axis_is_coaxial_and_a_parallel_one_beside_it_is_not() {
        let h = crate::sweep_screw::helical(Point3::ORIGIN, Vec3::Z, 1.0, 2.0).unwrap();
        let on = Frame::new(Point3::new(0.0, 0.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let beside = Frame::new(Point3::new(5.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
        let across = Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        assert_eq!(about(&on, &h), Some(true));
        assert_eq!(about(&beside, &h), Some(false));
        assert_eq!(about(&across, &h), None);
    }
}
