// Written for solidcorex. Apache-2.0.
//! The curvature of the curve where two surfaces cross (PF2147): the classical closed form
//! from the surfaces' normals and normal curvatures at one point of the crossing, for a
//! caller that must tell a curve's own tight turn (a knee where the surfaces are nearly
//! tangent) from a fit's.
//!
//! At a point `p` on both surfaces, with unit normals `n1`, `n2` not parallel, the crossing's
//! unit tangent is `T = n1 x n2 / |n1 x n2|`. Its curvature vector `k` is square to `T`, so
//! it lies in the plane of `n1` and `n2`, and Meusnier's theorem gives its part along each
//! normal as that surface's normal curvature along `T`: `k . n1 = k1`, `k . n2 = k2`. With
//! `c = n1 . n2`, solving `k = a n1 + b n2` for those two gives
//!
//! `|k|^2 = (k1^2 + k2^2 - 2 c k1 k2) / (1 - c^2)`.
//!
//! Near tangency `1 - c^2` is the squared sine of the angle between the surfaces, and the
//! crossing turns as `|k1 - k2| / sin(angle)`: a hyperbola's knee where a torus meets the
//! cylinder it is nearly tangent to.
//!
//! Exact up to rounding for the analytic kinds (their jets are closed forms); a NURBS
//! surface's jet is its own evaluation.

use scx_num::vector2d::Point2;
use scx_nurbs::Approach;

use crate::Surface;

/// The curvature `|k|` of the crossing of `a` and `b` at the point `a(ua)` = `b(ub)` (module
/// docs), each read on the pieces `side` picks.
///
/// `None` where either normal or normal curvature cannot be read, or the normals are parallel
/// to rounding (no transversal crossing there).
#[must_use]
pub fn meet_curvature(
    a: &Surface,
    ua: Point2,
    b: &Surface,
    ub: Point2,
    side: [Approach; 2],
) -> Option<f64> {
    meet_curvature_on([a, b], [ua, ub], [side; 2])
}

/// [`meet_curvature`] of two surfaces at their points `at`, each read on its own pieces: `sides[0]`
/// picks the first's, `sides[1]` the second's. Where both have a crease there, the crossing's arm
/// may run below a line of the one and above a line of the other.
#[must_use]
pub fn meet_curvature_on(
    [a, b]: [&Surface; 2],
    [ua, ub]: [Point2; 2],
    sides: [[Approach; 2]; 2],
) -> Option<f64> {
    let n1 = a.normal(ua, sides[0])?.as_vec();
    let n2 = b.normal(ub, sides[1])?.as_vec();
    let cross = n1.cross(n2);
    let sine = cross.length();
    if !(sine > 0.0 && sine.is_finite()) {
        return None;
    }
    let t = cross / sine;
    let k1 = a.normal_curvature(ua, sides[0], t)?.along;
    let k2 = b.normal_curvature(ub, sides[1], t)?.along;
    let c = n1.dot(n2);
    let square = (k1 * k1 + k2 * k2 - 2.0 * c * k1 * k2) / (sine * sine);
    (square >= 0.0 && square.is_finite()).then(|| square.sqrt())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::{Cylinder, Plane, Torus};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    const SIDE: [Approach; 2] = [Approach::Below; 2];

    fn at(s: &Surface, p: Point3) -> Point2 {
        let mut budget = scx_num::budget::Budget::unlimited();
        let foot = *s
            .invert(p, None, None, &mut budget, &scx_num::budget::Stop::new())
            .unwrap()
            .foot();
        assert!(foot.distance < 1e-12, "{}", foot.distance);
        foot.at
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// A plane square to a cylinder's axis crosses it in a circle of the cylinder's radius.
    #[test]
    fn a_plane_square_to_a_cylinder_crosses_it_in_its_own_circle() {
        let r = 3.0;
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let p = Point3::new(r, 0.0, 0.0);
        let k = meet_curvature(&cyl, at(&cyl, p), &plane, at(&plane, p), SIDE).unwrap();
        assert!((k - 1.0 / r).abs() < 1e-12, "{k}");
    }

    /// A torus's inner equator against an upright cylinder through it whose normal there is
    /// `theta` off the torus's: the crossing is upright there, the torus bends `1 / minor` along
    /// it and the cylinder not at all, so the knee's radius is `minor sin(theta)` (PF2147).
    #[test]
    fn a_cylinder_nearly_tangent_to_a_torus_crosses_it_in_a_knee_of_radius_minor_sine() {
        let (major, minor, big) = (10.6, 0.6, 42.0);
        let torus =
            Surface::Torus(Torus::new(Frame::WORLD, mm(major), mm(minor), Sense::Forward).unwrap());
        let p = Point3::new(major - minor, 0.0, 0.0);
        for theta in [1e-4_f64, 3e-3, 0.2] {
            let centre = p + Vec3::new(-fmath::cos(theta), fmath::sin(theta), 0.0) * big;
            let frame =
                Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let cyl = Surface::Cylinder(Cylinder::new(frame, mm(big), Sense::Forward).unwrap());
            let k = meet_curvature(&torus, at(&torus, p), &cyl, at(&cyl, p), SIDE).unwrap();
            let want = minor * fmath::sin(theta);
            assert!(
                (1.0 / k - want).abs() < 1e-9 * want,
                "theta {theta}: {} vs {want}",
                1.0 / k
            );
        }
    }

    /// Parallel normals (a plane touching a cylinder along a line) have no crossing to bend.
    #[test]
    fn tangent_surfaces_have_none() {
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
        let p = Point3::new(2.0, 0.0, 0.0);
        let frame = Frame::new(p, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        assert_eq!(
            meet_curvature(&cyl, at(&cyl, p), &plane, at(&plane, p), SIDE),
            None
        );
    }
}
