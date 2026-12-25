// Written for solidcorex. Apache-2.0.
//! A revolution's face and a NURBS face on the two sides of the plane through the
//! revolution's end meridian (row PF2641: a bent sweep's stretch and the bend's side wall
//! that carries it on round the bend, meeting along the section's rim on the plane where
//! the bend starts or ends, the side's generator reaching the bend's axis at a pole).
//!
//! **The plane.** The face turns over `u0..u1`, less than a half turn (half the period of
//! `u`). At its end `u1` the
//! generator (in the half-plane of the axis along `g`, [`Revolution::half_plane`]) stands in
//! the half-plane along `d1`, `g` turned by `u1`; the plane `P1` through the axis holding
//! `d1` has the unit normal `m1 = a x d1`, the way the turn goes on there. Every point of
//! the face is turned back from `P1` by at most a half turn, so it lies on `P1`'s side
//! `m1 . (x - o) <= 0` (to the rounding); at `u0` the same with `m0 = a x d0`, the face on the
//! side `m0 . (x - o) >= 0`.
//!
//! **The other face across it.** Where every control point of the NURBS surface lies on the
//! other side (within the rounding of the coordinates; the weights positive, so the surface
//! lies in their hull), the two meet only on `P1`. The face meets `P1` only in its end
//! meridian, the generator turned to `u1` ([`Revolution::turned_curve`]) over the face's `v`,
//! and the axis points of the generator, which that meridian passes (the plane holds no
//! other turn of the face: the turn is under a half). So the pair's answer is that meridian
//! against the NURBS surface, [`scx_surface::intersect_curve`] over its extent: each overlap
//! is a curve of the answer, each point a point. A NURBS surface lying in `P1` (every control
//! point within the rounding of it) is not taken.
//!
//! **The contact.** Along an overlap the revolution's normal lies in `P1`. The two normals,
//! read at the overlap's middle (the NURBS one at the meridian point's foot), parting by an
//! angle whose sine is at most `tol / size` (`size` the generator's reach: over the face the
//! two stand within the tolerance of each other near the curve) is a tangent curve, else a
//! crossing one, run along the first surface's normal across the second's. A point is the
//! curve-surface hit's contact.
//!
//! **Where it is taken.** Decided up front from the definitions and the nets: a procedural
//! revolution whose generator lies in one half-plane and reaches the axis at a pole inside
//! the face's `v` (where the surface's net collapses and the general intersector, reading
//! the pair as a band near the pole, cannot decide it), turned under a half turn, against a
//! NURBS surface across one of its end planes. Where the meridian against the surface is not
//! answered (an undecided or unsupported hit), the pair is the general intersector's, as
//! before: a fallback, as for the generator against a sphere (`turned`, PF1551).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{CurveSurfaceHit, Definition, Procedural, Surface, intersect_curve};

use super::{Contact, Intersection, IntersectionCurve, IntersectionPoint};

/// The rounding of a coordinate of size `size`.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The pair's answer when one of `a`, `b` is such a revolution and the other such a NURBS
/// surface (module docs); `None` for any other pair.
pub(super) fn apart(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    match (a, b) {
        (Surface::Procedural(q), Surface::Nurbs(n)) => one_way(q, ae, (b, n), be, tol, true),
        (Surface::Nurbs(n), Surface::Procedural(q)) => one_way(q, be, (a, n), ae, tol, false),
        _ => None,
    }
}

fn one_way(
    q: &Procedural,
    qe: &Extent2d,
    (s, n): (&Surface, &NurbsSurface<3>),
    ne: &Extent2d,
    tol: f64,
    revolution_first: bool,
) -> Option<Intersection> {
    let Definition::Revolution(r) = q.definition() else {
        return None;
    };
    let ve = qe.y_interval().intersect(r.range())?;
    if !r.poles().iter().any(|p| ve.contains_value(p.v, 0.0)) {
        return None;
    }
    let (axis, o) = (r.axis().as_vec(), r.origin());
    let generator = r.generator_nurbs()?;
    let reach = generator
        .points()
        .iter()
        .map(|&p| (Point3::from_array(p) - o).length())
        .fold(0.0, f64::max);
    if n.weights()
        .is_some_and(|w| w.points().iter().any(|&x| x.is_nan() || x <= 0.0))
    {
        return None;
    }
    let net: Vec<Point3> = n
        .points()
        .points()
        .iter()
        .map(|&p| Point3::from_array(p))
        .collect();
    let size =
        net.iter().map(|&p| (p - o).length()).fold(reach, f64::max) + (o - Point3::ORIGIN).length();
    let slack = rounding(size);
    let g = r.half_plane(&generator, slack)?;
    let ue = qe.x_interval();
    // Under a half turn: the turn's angle grows with `u`, half a period a half turn.
    let period = q.domain().u.period()?;
    if 2.0 * ue.length() >= period || ue.length().is_nan() {
        return None;
    }
    // Each end plane, its normal the way the face lies from it (`side`).
    for (u, side) in [(ue.max(), -1.0), (ue.min(), 1.0)] {
        let turned = r.turned_curve(&generator, u)?;
        let at = r.turned_point(o + g, u) - o;
        let d = (at - axis * at.dot(axis)).normalized()?.as_vec();
        let m = axis.cross(d) * side;
        let heights: Vec<f64> = net.iter().map(|&p| m.dot(p - o)).collect();
        // The NURBS surface on the other side, not in the plane.
        if !heights.iter().all(|&h| h <= slack) || heights.iter().all(|&h| h.abs() <= slack) {
            continue;
        }
        let meridian = Curve::Nurbs(Arc::new(turned.clone()));
        let res = Resolution::new(scx_num::units::Length::from_mm(tol))?;
        // perf: the meridian against the net (its patch search over the net's spans),
        // charged to an unlimited budget as `turned`'s is: the closed forms take none. Only
        // for a pair that takes this route.
        let hits = intersect_curve(
            &meridian,
            &ve,
            s,
            ne,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .ok()?;
        let (mut curves, mut points) = (Vec::new(), Vec::new());
        for h in hits {
            match h {
                CurveSurfaceHit::Overlap { t } => {
                    let mid = t.mid();
                    let at = meridian.point(mid);
                    let nq = q
                        .normal(Point2::new(u, mid), [Approach::Above; 2])?
                        .as_vec();
                    let foot = s
                        .invert(at, None, Some(ne), &mut Budget::unlimited(), &Stop::new())
                        .ok()?
                        .foot()
                        .at;
                    let nn = s.normal(foot, [Approach::Above; 2])?.as_vec();
                    let (na, nb) = if revolution_first { (nq, nn) } else { (nn, nq) };
                    let across = na.cross(nb);
                    if across.length() * reach <= tol {
                        curves.push(IntersectionCurve::new(
                            meridian.clone(),
                            t,
                            Contact::Tangent,
                        ));
                    } else {
                        let tangent = meridian.jet::<1>(mid, Approach::Above).d[0];
                        let curve = if tangent.dot(across) >= 0.0 {
                            IntersectionCurve::new(meridian.clone(), t, Contact::Transversal)
                        } else {
                            IntersectionCurve::new(
                                Curve::Nurbs(Arc::new(turned.reversed())),
                                Extent1d::new(-t.max(), -t.min())?,
                                Contact::Transversal,
                            )
                        };
                        curves.push(curve);
                    }
                }
                CurveSurfaceHit::Point { point, contact, .. } => {
                    points.push(IntersectionPoint {
                        point,
                        contact: match contact {
                            scx_surface::Contact::Crossing => Contact::Transversal,
                            scx_surface::Contact::Tangent => Contact::Tangent,
                        },
                        narrow: false,
                    });
                }
            }
        }
        return Some(if curves.is_empty() && points.is_empty() {
            Intersection::Empty
        } else {
            Intersection::pieces(curves, points)
        });
    }
    None
}
