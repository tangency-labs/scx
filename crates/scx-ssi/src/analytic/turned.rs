// Written for solidcorex. Apache-2.0.
//! A sphere centred on the axis of a NURBS generator's whole-turn revolution (row PF1551,
//! brep-bench BB3): the two meet in the parallels of the generator's points on the sphere.
//!
//! Turning about the axis moves no point's distance from the sphere's centre (it is on the
//! axis), so a generator point lies on the sphere exactly when its whole parallel does, and
//! one within `d` of the sphere has its parallel within `d` of it. The pair is therefore the
//! generator (the definition's own NURBS curve, exact) against the sphere,
//! [`scx_surface::intersect_curve`]'s certified analytic pair, read in the generator's
//! parameter: a crossing is a transversal parallel circle, a touch a tangent one, and either
//! on the axis (its parallel no wider than the tolerance) is the surfaces' touch point there.
//! Where the two are tangent to high order at the axis (a ball resting in a paraboloid of its
//! own curvature at the tip, whose meridians part as `r^4`), the general intersector cannot
//! decide the band near the touch; the generator's polynomial against the sphere's implicit
//! form can.
//!
//! Taken up front when both extents cover a whole turn (the revolution's `u` period, the
//! sphere's `u`), so every parallel is whole on both. A generator lying on the sphere over a
//! range (a zone of the sphere shared) is not placed here: the general intersector answers
//! it, as before this route (declared, PF1551).

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Closed, CurveSurfaceHit, Definition, Generator, Procedural, Sphere, Surface, intersect_curve,
};

use super::{Contact, Intersection, IntersectionCurve, IntersectionPoint};

/// The rounding of a coordinate of size `size`: the slack within which a centre is on the
/// axis.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The pair when one of `a`, `b` is a sphere centred on the axis of the other, a whole-turn
/// NURBS revolution, both extents whole turns: `None` for any other pair, decided before any
/// solve.
pub(super) fn sphere_revolution(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: Length,
) -> Option<Closed<Intersection>> {
    let (sphere_first, k, ke, q, s, qe) = match (a, b) {
        (Surface::Sphere(k), Surface::Procedural(q)) => (true, k, ae, q, b, be),
        (Surface::Procedural(q), Surface::Sphere(k)) => (false, k, be, q, a, ae),
        _ => return None,
    };
    let Definition::Revolution(r) = q.definition() else {
        return None;
    };
    if !matches!(r.generator(), Generator::Nurbs(_)) {
        return None;
    }
    let axis = r.axis().as_vec();
    let o = r.origin();
    let c = k.frame().origin();
    let w = c - o;
    let size = w.length() + k.radius().mm() + o.to_vec().length();
    if (w - axis * w.dot(axis)).length() > rounding(size) {
        return None;
    }
    let period = q.domain().u.period()?;
    if qe.x_interval().length() < period || ke.x_interval().length() < 1.0 {
        return None;
    }
    let res = Resolution::new(tol)?;
    Some(solve(sphere_first, (k, ke), (q, s, qe), axis, res))
}

fn solve(
    sphere_first: bool,
    (k, ke): (&Sphere, &Extent2d),
    (q, s, qe): (&Arc<Procedural>, &Surface, &Extent2d),
    axis: Vec3,
    res: Resolution,
) -> Closed<Intersection> {
    let Definition::Revolution(r) = q.definition() else {
        return Closed::General;
    };
    let Some(generator) = r.generator_nurbs() else {
        return Closed::General;
    };
    let Some(ve) = qe.y_interval().intersect(r.range()) else {
        return Closed::Solved(Intersection::Empty);
    };
    let tol = res.zone().mm();
    let ball = Surface::Sphere(*k);
    // The whole generator against the sphere: certified, closed form, no budget beyond its
    // own polynomial isolation (charged to an unlimited budget: a fixed few units a span).
    // The isolation could not certify a root: no closed form here (PF1551).
    let Ok(found) = intersect_curve(
        &Curve::Nurbs(Arc::new(generator)),
        &ve,
        &ball,
        ke,
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    ) else {
        return Closed::General;
    };
    let o = r.origin();
    let (mut curves, mut points) = (Vec::new(), Vec::new());
    for h in found {
        let CurveSurfaceHit::Point { point, contact, .. } = h else {
            // A generator on the sphere over a range: no closed form placed here, the
            // general intersector's as before this route (PF1551).
            return Closed::General;
        };
        let w = point - o;
        let height = w.dot(axis);
        let foot = o + axis * height;
        let rho = (w - axis * height).length();
        if rho <= tol {
            points.push(IntersectionPoint {
                point: foot,
                contact: Contact::Tangent,
                narrow: false,
            });
            continue;
        }
        let contact = match contact {
            scx_surface::Contact::Crossing => Contact::Transversal,
            scx_surface::Contact::Tangent => Contact::Tangent,
        };
        let Some(circle) = parallel(foot, axis, point, rho, sphere_first, (&ball, s), contact)
        else {
            return Closed::General;
        };
        curves.push(IntersectionCurve::new(
            Curve::Circle(circle),
            Extent1d::new(0.0, TAU).unwrap_or_else(|| unreachable!()),
            contact,
        ));
    }
    Closed::Solved(Intersection::pieces(curves, points))
}

/// The parallel through `point` about the axis at `foot`, turning along the first surface's
/// normal across the second's (`n_a x n_b`) where the pair crosses; a tangent one turns
/// right-handed about the axis.
fn parallel(
    foot: Point3,
    axis: Vec3,
    point: Point3,
    rho: f64,
    sphere_first: bool,
    (ball, turned): (&Surface, &Surface),
    contact: Contact,
) -> Option<Circle> {
    let f = Frame::new(foot, axis, point - foot)?;
    let mut sense = Sense::Forward;
    if contact == Contact::Transversal {
        let normal = |s: &Surface| -> Option<Vec3> {
            let uv: Point2 = s
                .invert(point, None, None, &mut Budget::unlimited(), &Stop::new())
                .ok()?
                .foot()
                .at;
            s.normal(uv, [Approach::Above, Approach::Above])
                .map(UnitVec3::as_vec)
        };
        let (na, nb) = if sphere_first {
            (normal(ball)?, normal(turned)?)
        } else {
            (normal(turned)?, normal(ball)?)
        };
        // The circle's tangent at its start is `axis x (point - foot)`.
        let along = axis.cross(point - foot);
        if na.cross(nb).dot(along) < 0.0 {
            sense = Sense::Reversed;
        }
    }
    Circle::new(f, Length::from_mm(rho), sense).ok()
}

#[cfg(test)]
mod tests;
