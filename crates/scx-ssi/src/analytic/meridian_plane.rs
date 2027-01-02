// Written for solidcorex. Apache-2.0.
//! A plane through a revolution's axis, against the revolution of a generator lying in one
//! half-plane of the axis (row PF2641: a bent sweep's next stretch starts on the plane
//! through the bend's axis where the bend's side walls end, its start cap in that plane).
//!
//! **The section.** Let `e` be a unit of the plane square to the axis. The generator lies in
//! the half-plane of the axis along a unit `g` (every control point within the rounding of
//! it, the weights positive: [`Revolution::half_plane`]), so its point `G(v)` turned by `u`
//! stands at the azimuth of `g` turned by `u`. A surface point lies in the plane exactly
//! where that azimuth is `e`'s or `-e`'s, or where it is on the axis (on every turn): the
//! plane meets the surface in the generator turned into each of its halves (at the turns
//! [`Revolution::turn_to`] gives), and nowhere else. Each is the generator's NURBS with its
//! control points turned ([`Revolution::turned_curve`]), exact to the rounding of the turn.
//! On the face, the turned generators whose turn lies in the face's `u`
//! ([`Revolution::turn_within`]), over the face's `v`; one of them passes every axis point
//! of the generator, so the axis points are in the answer too.
//!
//! **The contact.** A revolution's normal lies in the plane through the axis at its point,
//! here the plane itself, so it is square to the plane's normal: the two cross along each
//! curve ([`Contact::Transversal`]) wherever the surface has a normal. The curve runs along
//! the first surface's normal across the second's, read at the middle of its span.
//!
//! **Where it is taken.** Decided up front from the definitions: a procedural revolution
//! with such a generator, a plane holding its axis to the rounding of their coordinates, a
//! turn into one of the plane's halves inside the face's `u`, and each curve shown inside the
//! plane's extent grown by the tolerance by its control points (halved where they stand out,
//! [`f64::MANTISSA_DIGITS`] levels at most). A turn outside the face's `u` is not answered:
//! the face is clipped to its `u` to the rounding, as every closed form clips to its extents;
//! a turn past the face's end by no more than the angle the half-plane is known to (the
//! rounding over the farthest control point's distance from the axis) is the end's.
//! `None` for any other pair (the general intersector's, as before).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Definition, Plane, Procedural, Revolution};

use super::section::Order;
use super::{Contact, Intersection, IntersectionCurve};

/// The rounding of a coordinate of size `size`: the slack within which the plane holds the
/// axis.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The section of the revolution `q` over `se` by `plane` over `pe` (module docs); `None`
/// where the pair does not take this route.
pub(super) fn section(
    q: &Procedural,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let Definition::Revolution(r) = q.definition() else {
        return None;
    };
    let (a, o) = (r.axis().as_vec(), r.origin());
    let f = plane.frame();
    let (n, p0) = (f.z().as_vec(), f.origin());
    // The plane holds the axis: its normal square to it, the axis's point on it, both to the
    // rounding over the generator's reach.
    let generator = r.generator_nurbs()?;
    let reach = generator
        .points()
        .iter()
        .map(|&p| (Point3::from_array(p) - o).length())
        .fold(0.0, f64::max);
    let size = reach + (o - Point3::ORIGIN).length() + (p0 - o).length();
    let slack = rounding(size);
    if n.dot(a).abs() * reach > slack || n.dot(o - p0).abs() > slack {
        return None;
    }
    let g = r.half_plane(&generator, slack)?;
    // PF3544: `g` is read off the generator's farthest control point, so its direction is
    // known only to `slack` over that point's distance from the axis, and the turns into the
    // plane's halves only to that angle (`spin`): a shallow lens across a bend's axis, its
    // farthest point a hair from it, turned in a tilted frame, read its turn past the face's
    // end at the plane by that and was left to the general intersector.
    let far = generator
        .points()
        .iter()
        .map(|&p| {
            let w = Point3::from_array(p) - o;
            (w - a * w.dot(a)).length()
        })
        .fold(0.0, f64::max);
    let spin = slack / far;
    let e = n.cross(a).normalized()?.as_vec();
    let ve = se.y_interval().intersect(r.range())?;
    let ue = se.x_interval();
    let local = |p: Point3| {
        let w = p - p0;
        Point2::new(w.dot(f.x().as_vec()), w.dot(f.y().as_vec()))
    };
    let mut curves = Vec::new();
    for half in [e, -e] {
        let turn = r.turn_to(g, half);
        let grown = Extent1d::new(ue.min() - spin, ue.max() + spin)?;
        let Some(u) = Revolution::turn_within(turn, ue)
            .or_else(|| Revolution::turn_within(turn, grown).map(|u| u.clamp(ue.min(), ue.max())))
        else {
            continue;
        };
        let turned = r.turned_curve(&generator, u)?;
        if !inside(&turned, ve, pe, tol, &local) {
            return None;
        }
        // The curve along the first surface's normal across the second's.
        let mid = ve.mid();
        let ns = q
            .normal(Point2::new(u, mid), [Approach::Above; 2])?
            .as_vec();
        let np = plane.normal(Point2::new(0.0, 0.0)).as_vec();
        let along = match order {
            Order::PlaneSecond => ns.cross(np),
            Order::PlaneFirst => np.cross(ns),
        };
        let tangent = Curve::Nurbs(Arc::new(turned.clone()))
            .jet::<1>(mid, Approach::Above)
            .d[0];
        let (curve, span) = if tangent.dot(along) >= 0.0 {
            (turned, ve)
        } else {
            (turned.reversed(), Extent1d::new(-ve.max(), -ve.min())?)
        };
        curves.push(IntersectionCurve::new(
            Curve::Nurbs(Arc::new(curve)),
            span,
            Contact::Transversal,
        ));
    }
    if curves.is_empty() {
        return None;
    }
    Some(Intersection::pieces(curves, Vec::new()))
}

/// Whether `c` over `v` lies inside `pe` grown by `tol`, read in the plane's axes by `local`:
/// a piece whose control points all do lies there (in their hull, the weights positive); one
/// whose control points stand out is halved, [`f64::MANTISSA_DIGITS`] levels at most. A piece
/// with every control point beyond one side by more than `tol` leaves the extent: `false`.
fn inside(
    c: &NurbsCurve<3>,
    v: Extent1d,
    pe: &Extent2d,
    tol: f64,
    local: &impl Fn(Point3) -> Point2,
) -> bool {
    let (lo, hi) = (pe.min(), pe.max());
    let over = v.intersect(c.domain());
    let Some(first) = over.and_then(|v| c.trimmed(v).ok()) else {
        return false;
    };
    let mut work = vec![(first, 0_u32)];
    while let Some((piece, depth)) = work.pop() {
        let uv: Vec<Point2> = piece
            .points()
            .iter()
            .map(|&p| local(Point3::from_array(p)))
            .collect();
        let within = |p: &Point2| {
            p.x >= lo.x - tol && p.x <= hi.x + tol && p.y >= lo.y - tol && p.y <= hi.y + tol
        };
        if uv.iter().all(within) {
            continue;
        }
        let beyond = uv.iter().all(|p| p.x < lo.x - tol)
            || uv.iter().all(|p| p.x > hi.x + tol)
            || uv.iter().all(|p| p.y < lo.y - tol)
            || uv.iter().all(|p| p.y > hi.y + tol);
        if beyond || depth >= f64::MANTISSA_DIGITS {
            return false;
        }
        let Ok((x, y)) = piece.split(piece.domain().mid()) else {
            return false;
        };
        work.push((x, depth + 1));
        work.push((y, depth + 1));
    }
    true
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs::KnotVector;

    use super::*;

    /// What is asked about is the curve over the range: of a range of one value, or past the curve's
    /// ends, there is none, and it is not said to lie inside.
    #[test]
    fn a_curve_is_inside_over_a_range_it_has() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, vec![[0.0; 3], [4.0, 0.0, 0.0]], None).unwrap();
        let wide = Extent2d::from_bounds(-1.0, -1.0, 5.0, 1.0).unwrap();
        let near = Extent2d::from_bounds(1.0, -1.0, 3.0, 1.0).unwrap();
        let local = |p: Point3| Point2::new(p.x, p.y);
        let held = |v: [f64; 2], pe: &Extent2d| {
            inside(&c, Extent1d::new(v[0], v[1]).unwrap(), pe, 1e-9, &local)
        };
        for v in [[0.0, 1.0], [0.5, 0.75], [0.5, 2.0]] {
            assert!(held(v, &wide), "{v:?}");
        }
        assert!(held([0.5, 0.75], &near) && !held([0.5, 1.0], &near));
        for v in [[0.0, 0.0], [0.5, 0.5], [1.0, 1.0], [1.5, 2.0]] {
            assert!(!held(v, &wide), "{v:?}");
        }
    }
}
