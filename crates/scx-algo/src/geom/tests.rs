// Written for solidcorex. Apache-2.0.
//! Truth tests for the geometric helpers. Every expected value is a closed form, an
//! invariant or a round trip, worked from the definition of the quantity (a plane, a line,
//! an area), never read back from the pin.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_num::fmath::{cos, hypot, powi, sin};
use scx_num::math::{EFF_ZERO, Point3};
use scx_num::vector3d::{UnitVec3, Vec3};

use super::fit::{PointSetType, best_fit_line, best_fit_plane, best_fit_point};
use super::line::{
    line_closest_point, line_line_closest_point, line_plane_intersect, line_plane_intersect_uv,
    line_point_distance, segment_point_angle_to_perp, segment_point_distance,
};
use super::plane::{
    Plane, PlanesIntersection, intersect_three_planes, intersect_two_planes, point_project_to_plane,
};
use super::polygon::{
    parallelogram_cross_vectors, polygon_area, triangle_area_squared, triangle_decomposition,
};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}
fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}
fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    v(x, y, z).normalized().unwrap()
}
fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs()))
}
fn assert_near(a: f64, b: f64) {
    assert!(near(a, b, 1e-12), "{a} != {b}");
}
fn assert_pt(a: Point3, b: Point3) {
    assert!(
        near(a.x, b.x, 1e-12) && near(a.y, b.y, 1e-12) && near(a.z, b.z, 1e-12),
        "{a:?} != {b:?}"
    );
}

// ---------------------------------------------------------------- planes

#[test]
fn plane_distance_is_the_absolute_signed_offset_along_the_normal() {
    let pl = Plane::new(p(1.0, 2.0, 3.0), UnitVec3::Z);
    assert_near(pl.distance_to(p(9.0, -4.0, 3.0)), 0.0);
    assert_near(pl.distance_to(p(0.0, 0.0, 8.0)), 5.0);
    assert_near(pl.distance_to(p(0.0, 0.0, -2.0)), 5.0);
    // Flipping the normal does not change an unsigned distance.
    let flipped = Plane::new(pl.point, unit(0.0, 0.0, -1.0));
    assert_near(flipped.distance_to(p(0.0, 0.0, 8.0)), 5.0);
    // Oblique: plane x + y + z = 0 through the origin, point (1,1,1) is sqrt(3) away.
    let oblique = Plane::new(Point3::ORIGIN, unit(1.0, 1.0, 1.0));
    assert_near(oblique.distance_to(p(1.0, 1.0, 1.0)), 3f64.sqrt());
}

#[test]
fn three_axis_planes_meet_at_their_offsets() {
    let a = Plane::new(p(1.0, 50.0, 60.0), UnitVec3::X);
    let b = Plane::new(p(70.0, 2.0, 80.0), UnitVec3::Y);
    let c = Plane::new(p(90.0, 100.0, 3.0), UnitVec3::Z);
    assert_pt(
        intersect_three_planes(&a, &b, &c).unwrap(),
        p(1.0, 2.0, 3.0),
    );
}

#[test]
fn three_oblique_planes_through_a_point_meet_there_in_any_order() {
    let target = p(0.3, -1.7, 2.9);
    let make = |n: UnitVec3, off: Vec3| Plane::new(target + off, n);
    // Anchor each plane at a different point of itself: target plus an in-plane vector.
    let n1 = unit(1.0, 2.0, 3.0);
    let n2 = unit(-2.0, 1.0, 0.5);
    let n3 = unit(0.1, -1.0, 4.0);
    let a = make(n1, n1.cross(*n2));
    let b = make(n2, n2.cross(*n3) * 3.0);
    let c = make(n3, n3.cross(*n1) * -2.0);
    for (x, y, z) in [(&a, &b, &c), (&b, &c, &a), (&c, &a, &b), (&a, &c, &b)] {
        assert_pt(intersect_three_planes(x, y, z).unwrap(), target);
    }
    // The result lies on all three planes.
    let q = intersect_three_planes(&a, &b, &c).unwrap();
    for pl in [&a, &b, &c] {
        assert!(pl.distance_to(q) < 1e-12);
    }
}

/// Asserts `q` is off each plane by at most 8 roundings of the sizes of `q` and of that
/// plane's own point, and never more for the angle between the planes.
fn assert_on(q: Point3, planes: &[Plane]) {
    for plane in planes {
        let size = q.to_vec().length() + plane.point.to_vec().length();
        let off = plane.distance_to(q);
        assert!(
            off <= 4.0 * f64::EPSILON * size,
            "{q:?} is {off:e} off {plane:?}, of size {size:e}"
        );
    }
}

/// Cramer's rule put this line `1.1e-12`, `2.6e-10`, `7.0e-9`, `3.0e-6` and `2.4e-4` off its
/// planes: its rounding over the sine of their angle.
#[test]
fn the_line_of_almost_parallel_planes_is_on_both() {
    for s in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10] {
        let a = Plane::new(p(300.1, 200.3, 100.7), unit(1.0, 2.0, 2.0));
        let b = Plane::new(p(300.6, 200.05, 100.7), unit(1.0 + s, 2.0 - s, 2.0));
        for (a, b) in [(a, b), (b, a)] {
            let Some(PlanesIntersection::Line { point, .. }) = intersect_two_planes(&a, &b) else {
                panic!("expected a line at {s:e}");
            };
            assert_on(point, &[a, b]);
        }
    }
}

/// The point of one plane is `1e7` away along that plane: only the distance from that plane
/// feels it. Planes measured from that point would all be off by its rounding over the
/// determinant.
#[test]
fn a_far_point_of_one_plane_does_not_move_the_common_point_off_the_others() {
    for s in [1.0, 1e-3, 1e-6, 1e-9] {
        let n1 = unit(1.0, 2.0, 2.0);
        let n2 = unit(1.0 + s, 2.0 - s, 2.0);
        let n3 = unit(-0.4, 0.1, 1.3);
        let far = n1.cross(Vec3::new(0.3, -0.5, 0.8)) * 1e7;
        let a = Plane::new(p(300.1, 200.3, 100.7) + far, n1);
        let b = Plane::new(p(300.6, 200.05, 100.7), n2);
        let c = Plane::new(p(299.8, 200.0, 101.1), n3);
        for planes in [[a, b, c], [b, a, c], [c, b, a], [b, c, a]] {
            let [x, y, z] = &planes;
            assert_on(intersect_three_planes(x, y, z).unwrap(), &planes);
        }
    }
}

/// Cramer's rule written out, for planes whose normals are not almost dependent: the answer
/// has its bits, and it is still on the planes.
#[test]
fn usual_planes_meet_in_the_bits_of_cramers_rule() {
    let normals = [
        unit(1.0, 2.0, 2.0),
        unit(-0.4, 0.1, 1.3),
        unit(0.7, -0.9, 0.2),
        unit(0.9, 2.1, 2.3),
        unit(-3.0, 0.5, -0.6),
    ];
    let points = [
        p(300.1, 200.3, 100.7),
        p(-12.9, 1.7e4, 3.3),
        p(0.3, -0.01, 88.8),
    ];
    let mut usual = 0;
    for a in normals {
        for b in normals {
            for c in normals {
                let det = a.triple_product(*b, *c);
                if det.abs() < 1.0 / 16.0 {
                    continue;
                }
                usual += 1;
                let [o1, o2, o3] = points;
                let work = (o1.to_vec().dot(*a) * b.cross(*c))
                    + (o2.to_vec().dot(*b) * c.cross(*a))
                    + (o3.to_vec().dot(*c) * a.cross(*b));
                let want = work / det;
                let planes = [Plane::new(o1, a), Plane::new(o2, b), Plane::new(o3, c)];
                let [x, y, z] = &planes;
                let q = intersect_three_planes(x, y, z).expect("the planes meet");
                let bits = [q.x, q.y, q.z].map(f64::to_bits);
                assert_eq!(bits, [want.x, want.y, want.z].map(f64::to_bits));
                for plane in planes {
                    let size = q.to_vec().length() + plane.point.to_vec().length();
                    assert!(plane.distance_to(q) <= 16.0 * f64::EPSILON * size);
                }
            }
        }
    }
    assert!(usual >= 24, "{usual} triples are usual");
}

/// The planes of a box at any size, in any order and with the normals of either side, meet in
/// the coordinates of its corner without rounding.
#[test]
fn axis_planes_meet_in_their_coordinates_exactly() {
    let corner = p(0.1, -1e6 / 3.0, 7e-9);
    let a = Plane::new(p(corner.x, 50.3, 1e8), UnitVec3::X);
    let b = Plane::new(p(70.7, corner.y, -80.1), unit(0.0, -1.0, 0.0));
    let c = Plane::new(p(-9e5, 0.3, corner.z), UnitVec3::Z);
    for [x, y, z] in [
        [a, b, c],
        [a, c, b],
        [b, a, c],
        [b, c, a],
        [c, a, b],
        [c, b, a],
    ] {
        assert_eq!(intersect_three_planes(&x, &y, &z), Some(corner));
    }
}

#[test]
fn three_planes_with_a_common_direction_have_no_point() {
    // Two parallel planes.
    let a = Plane::new(Point3::ORIGIN, UnitVec3::X);
    let b = Plane::new(p(1.0, 0.0, 0.0), UnitVec3::X);
    let c = Plane::new(Point3::ORIGIN, UnitVec3::Y);
    assert!(intersect_three_planes(&a, &b, &c).is_none());
    // Three normals in one plane (a prism): triple product zero.
    let d = Plane::new(Point3::ORIGIN, unit(1.0, 1.0, 0.0));
    assert!(intersect_three_planes(&a, &c, &d).is_none());
}

#[test]
fn three_planes_refuse_a_triple_product_just_under_the_zero_tolerance() {
    // Normals X, Y and (a, 0.5e-12 scaled in) nearly in the XY plane: triple product is
    // the z component.
    let a = Plane::new(Point3::ORIGIN, UnitVec3::X);
    let b = Plane::new(Point3::ORIGIN, UnitVec3::Y);
    let tiny = Vec3::new(0.0, 0.0, 0.5 * EFF_ZERO) + v(1.0, 1.0, 0.0);
    let c = Plane::new(Point3::ORIGIN, tiny.normalized().unwrap());
    assert!(intersect_three_planes(&a, &b, &c).is_none());
    let big = Vec3::new(0.0, 0.0, 1e-3) + v(1.0, 1.0, 0.0);
    let c = Plane::new(Point3::ORIGIN, big.normalized().unwrap());
    assert!(intersect_three_planes(&a, &b, &c).is_some());
}

#[test]
fn three_planes_with_a_nan_refuse() {
    let a = Plane::new(Point3::ORIGIN, UnitVec3::X);
    let b = Plane::new(Point3::ORIGIN, UnitVec3::Y);
    let c = Plane::new(p(f64::NAN, 0.0, 0.0), UnitVec3::Z);
    assert!(intersect_three_planes(&a, &b, &c).is_none());
}

#[test]
fn two_planes_meet_in_the_cross_product_line() {
    let a = Plane::new(p(1.0, 5.0, 7.0), UnitVec3::X);
    let b = Plane::new(p(9.0, 2.0, -4.0), UnitVec3::Y);
    let Some(PlanesIntersection::Line { point, direction }) = intersect_two_planes(&a, &b) else {
        panic!("expected a line");
    };
    // Direction is n1 x n2 = X x Y = Z, exactly.
    assert_near(direction.x, 0.0);
    assert_near(direction.y, 0.0);
    assert_near(direction.z, 1.0);
    assert_near(point.x, 1.0);
    assert_near(point.y, 2.0);
}

#[test]
fn two_oblique_planes_meet_in_a_line_lying_on_both() {
    let n1 = unit(1.0, 2.0, -1.0);
    let n2 = unit(0.5, -1.0, 2.0);
    let a = Plane::new(p(1.0, 2.0, 3.0), n1);
    let b = Plane::new(p(-2.0, 0.5, 1.0), n2);
    let Some(PlanesIntersection::Line { point, direction }) = intersect_two_planes(&a, &b) else {
        panic!("expected a line");
    };
    assert_near(direction.length(), 1.0);
    assert!(direction.dot(*n1).abs() < 1e-12 && direction.dot(*n2).abs() < 1e-12);
    for t in [-3.0, 0.0, 10.0] {
        let q = point + t * *direction;
        assert!(a.distance_to(q) < 1e-11 && b.distance_to(q) < 1e-11);
    }
    // Swapping the planes reverses the direction and finds the same line.
    let Some(PlanesIntersection::Line {
        point: p2,
        direction: d2,
    }) = intersect_two_planes(&b, &a)
    else {
        panic!("expected a line");
    };
    assert!(direction.dot(*d2) < -1.0 + 1e-12);
    assert!(a.distance_to(p2) < 1e-11 && b.distance_to(p2) < 1e-11);
}

#[test]
fn parallel_planes_report_whether_they_coincide() {
    let a = Plane::new(Point3::ORIGIN, UnitVec3::Z);
    let apart = Plane::new(p(3.0, 4.0, 0.5), UnitVec3::Z);
    assert_eq!(
        intersect_two_planes(&a, &apart),
        Some(PlanesIntersection::Parallel { coincident: false })
    );
    // Same plane through a different point, with the normal reversed.
    let same = Plane::new(p(3.0, 4.0, 0.0), unit(0.0, 0.0, -1.0));
    assert_eq!(
        intersect_two_planes(&a, &same),
        Some(PlanesIntersection::Parallel { coincident: true })
    );
    assert_eq!(
        intersect_two_planes(&a, &a),
        Some(PlanesIntersection::Parallel { coincident: true })
    );
}

#[test]
fn coincidence_tolerance_is_absolute_near_the_origin_and_scales_with_distance() {
    let a = Plane::new(Point3::ORIGIN, UnitVec3::Z);
    let at = |dz: f64| Plane::new(p(0.0, 0.0, dz), UnitVec3::Z);
    // Within the zero tolerance: same plane. A hundred times it: not.
    assert_eq!(
        intersect_two_planes(&a, &at(0.1 * EFF_ZERO)),
        Some(PlanesIntersection::Parallel { coincident: true })
    );
    assert_eq!(
        intersect_two_planes(&a, &at(100.0 * EFF_ZERO)),
        Some(PlanesIntersection::Parallel { coincident: false })
    );
    // Far from the origin the same relative offset still coincides: the tolerance grows
    // with the coordinate size.
    let far = |dz: f64| Plane::new(p(1e6, 0.0, 1e6 + dz), UnitVec3::Z);
    let base = Plane::new(p(1e6, 0.0, 1e6), UnitVec3::Z);
    assert_eq!(
        intersect_two_planes(&base, &far(1e-8)),
        Some(PlanesIntersection::Parallel { coincident: true })
    );
    assert_eq!(
        intersect_two_planes(&base, &far(1e-3)),
        Some(PlanesIntersection::Parallel { coincident: false })
    );
}

#[test]
fn planes_with_a_nan_do_not_intersect() {
    let a = Plane::new(Point3::ORIGIN, UnitVec3::X);
    let b = Plane::new(p(f64::NAN, 0.0, 0.0), UnitVec3::Y);
    assert!(!matches!(
        intersect_two_planes(&a, &b),
        Some(PlanesIntersection::Line { .. })
    ));
}

#[test]
fn projection_to_a_plane_drops_the_normal_component() {
    let q = point_project_to_plane(p(1.0, 2.0, 3.0), Point3::ORIGIN, v(0.0, 0.0, 1.0)).unwrap();
    assert_pt(q, p(1.0, 2.0, 0.0));
    // The normal needs no unit length: only its direction counts.
    let q5 = point_project_to_plane(p(1.0, 2.0, 3.0), p(7.0, 7.0, 1.0), v(0.0, 0.0, 5.0)).unwrap();
    assert_pt(q5, p(1.0, 2.0, 1.0));
    // A point on the plane stays; a second projection changes nothing; the offset is
    // along the normal and equals the plane distance.
    let n = v(1.0, -2.0, 2.0);
    let origin = p(0.5, 0.5, 0.5);
    let pt = p(4.0, 1.0, -3.0);
    let q = point_project_to_plane(pt, origin, n).unwrap();
    assert!((q - origin).dot(n).abs() < 1e-12);
    assert_pt(point_project_to_plane(q, origin, n).unwrap(), q);
    let off = pt - q;
    assert_near(off.length(), (pt - origin).dot(n).abs() / n.length());
    assert!(off.cross(n).length() < 1e-12);
    // Reversing the normal gives the same foot.
    assert_pt(point_project_to_plane(pt, origin, -n).unwrap(), q);
}

#[test]
fn projection_refuses_a_zero_tiny_or_invalid_normal() {
    let pt = p(1.0, 2.0, 3.0);
    assert!(point_project_to_plane(pt, Point3::ORIGIN, Vec3::ZERO).is_none());
    // Length 1e-13: squared length 1e-26 is under the 1e-24 floor.
    assert!(point_project_to_plane(pt, Point3::ORIGIN, v(0.0, 0.0, 1e-13)).is_none());
    // Length 1e-11 is over it: projects.
    assert_pt(
        point_project_to_plane(pt, Point3::ORIGIN, v(0.0, 0.0, 1e-11)).unwrap(),
        p(1.0, 2.0, 0.0),
    );
    assert!(point_project_to_plane(pt, Point3::ORIGIN, v(f64::NAN, 0.0, 1.0)).is_none());
    assert!(
        point_project_to_plane(p(f64::NAN, 0.0, 0.0), Point3::ORIGIN, v(0.0, 0.0, 1.0)).is_none()
    );
}

#[test]
fn projection_survives_a_normal_whose_square_overflows() {
    let q = point_project_to_plane(p(1.0, 2.0, 3.0), Point3::ORIGIN, v(0.0, 0.0, 1e200)).unwrap();
    assert_pt(q, p(1.0, 2.0, 0.0));
    let q = point_project_to_plane(p(1.0, 2.0, 3.0), Point3::ORIGIN, v(1e200, 1e200, 0.0)).unwrap();
    // Plane x + y = 0: (1,2,3) goes to (-0.5, 0.5, 3).
    assert_pt(q, p(-0.5, 0.5, 3.0));
}

// ---------------------------------------------------------------- lines

#[test]
fn line_closest_point_is_the_parameter_of_the_foot() {
    assert_near(
        line_closest_point(Point3::ORIGIN, v(1.0, 0.0, 0.0), p(3.0, 4.0, 5.0)).unwrap(),
        3.0,
    );
    // Doubling the direction halves the parameter.
    assert_near(
        line_closest_point(Point3::ORIGIN, v(2.0, 0.0, 0.0), p(3.0, 4.0, 5.0)).unwrap(),
        1.5,
    );
    // A reversed direction negates it.
    assert_near(
        line_closest_point(Point3::ORIGIN, v(-1.0, 0.0, 0.0), p(3.0, 4.0, 5.0)).unwrap(),
        -3.0,
    );
    // A point on the line is recovered exactly: start + t d.
    let (s, d) = (p(1.0, -2.0, 0.5), v(2.0, 1.0, -3.0));
    let t = line_closest_point(s, d, s + 1.75 * d).unwrap();
    assert_near(t, 1.75);
}

#[test]
fn line_closest_point_refuses_a_zero_or_invalid_direction() {
    let q = p(1.0, 1.0, 1.0);
    assert!(line_closest_point(Point3::ORIGIN, Vec3::ZERO, q).is_none());
    assert!(line_closest_point(Point3::ORIGIN, v(1e-13, 0.0, 0.0), q).is_none());
    assert!(line_closest_point(Point3::ORIGIN, v(f64::NAN, 0.0, 0.0), q).is_none());
    assert!(line_closest_point(Point3::ORIGIN, v(f64::INFINITY, 0.0, 0.0), q).is_none());
    // 1e-11 is over the floor.
    assert_near(
        line_closest_point(Point3::ORIGIN, v(1e-11, 0.0, 0.0), p(1e-11, 5.0, 0.0)).unwrap(),
        1.0,
    );
}

#[test]
fn line_closest_point_survives_a_direction_whose_square_overflows() {
    let t = line_closest_point(Point3::ORIGIN, v(1e200, 0.0, 0.0), p(5e199, 3.0, 0.0)).unwrap();
    assert!(near(t, 0.5, 1e-12));
}

#[test]
fn line_point_distance_is_the_perpendicular_distance_and_the_parameter() {
    let (d, t) = line_point_distance(Point3::ORIGIN, v(1.0, 0.0, 0.0), p(3.0, 4.0, 0.0)).unwrap();
    assert_near(d, 4.0);
    assert_near(t, 3.0);
    // A point on the line is at distance zero.
    let (d, t) = line_point_distance(p(1.0, 1.0, 1.0), v(1.0, 2.0, 2.0), p(4.0, 7.0, 7.0)).unwrap();
    assert!(d < 1e-12);
    assert_near(t, 3.0);
    // Distance from a 3-4-5 setup in 3D: line along (1,2,2)/3, point at (0,0,0) from (3,0,0)
    // Pythagoras: |p-s|^2 = 9, projection length 1, so distance sqrt(8).
    let (d, _) = line_point_distance(p(3.0, 0.0, 0.0), v(1.0, 2.0, 2.0), Point3::ORIGIN).unwrap();
    assert_near(d, 8f64.sqrt());
    // Scaling the direction changes the parameter, never the distance.
    let (d2, t2) =
        line_point_distance(p(3.0, 0.0, 0.0), v(10.0, 20.0, 20.0), Point3::ORIGIN).unwrap();
    assert_near(d2, 8f64.sqrt());
    let (_, t1) = line_point_distance(p(3.0, 0.0, 0.0), v(1.0, 2.0, 2.0), Point3::ORIGIN).unwrap();
    assert_near(t2 * 10.0, t1);
}

#[test]
fn line_point_distance_refuses_a_zero_direction_and_handles_huge_offsets() {
    assert!(line_point_distance(Point3::ORIGIN, Vec3::ZERO, p(1.0, 0.0, 0.0)).is_none());
    // The offset squared overflows, the distance itself does not.
    let (d, _) =
        line_point_distance(Point3::ORIGIN, v(1.0, 0.0, 0.0), p(0.0, 1e200, 1e200)).unwrap();
    assert!(near(d, 2f64.sqrt() * 1e200, 1e-12));
}

#[test]
fn skew_lines_have_the_closest_points_of_the_common_perpendicular() {
    // L1: x axis. L2: through (2,-3,1) along y. Common perpendicular is x=2,z in [0,1];
    // feet at L1 t=2 and L2 s=3.
    let (t, s) = line_line_closest_point(
        Point3::ORIGIN,
        v(1.0, 0.0, 0.0),
        p(2.0, -3.0, 1.0),
        v(0.0, 1.0, 0.0),
    )
    .unwrap();
    assert_near(t, 2.0);
    assert_near(s, 3.0);
    // Rescaled directions rescale the parameters inversely.
    let (t, s) = line_line_closest_point(
        Point3::ORIGIN,
        v(4.0, 0.0, 0.0),
        p(2.0, -3.0, 1.0),
        v(0.0, -2.0, 0.0),
    )
    .unwrap();
    assert_near(t, 0.5);
    assert_near(s, -1.5);
}

#[test]
fn general_skew_lines_are_joined_by_a_segment_perpendicular_to_both() {
    let (p1, d1) = (p(0.3, -1.0, 2.0), v(1.0, 2.0, -0.5));
    let (p2, d2) = (p(-2.0, 0.5, 1.0), v(-1.0, 0.4, 3.0));
    let (t, s) = line_line_closest_point(p1, d1, p2, d2).unwrap();
    let gap = (p1 + t * d1) - (p2 + s * d2);
    assert!(gap.dot(d1).abs() < 1e-11 && gap.dot(d2).abs() < 1e-11);
    // Swapping the lines swaps the parameters.
    let (s2, t2) = line_line_closest_point(p2, d2, p1, d1).unwrap();
    assert_near(t, t2);
    assert_near(s, s2);
}

#[test]
fn crossing_lines_give_the_crossing_parameters() {
    // x axis and the line through (3,-1,0) along (1,1,0) cross at (4,0,0).
    let (t, s) = line_line_closest_point(
        Point3::ORIGIN,
        v(1.0, 0.0, 0.0),
        p(3.0, -1.0, 0.0),
        v(1.0, 1.0, 0.0),
    )
    .unwrap();
    assert_near(t, 4.0);
    assert_near(s, 1.0);
}

#[test]
fn parallel_and_zero_direction_lines_have_no_unique_closest_pair() {
    let o = Point3::ORIGIN;
    let q = p(0.0, 1.0, 0.0);
    assert!(line_line_closest_point(o, v(1.0, 0.0, 0.0), q, v(1.0, 0.0, 0.0)).is_none());
    assert!(line_line_closest_point(o, v(1.0, 0.0, 0.0), q, v(-3.0, 0.0, 0.0)).is_none());
    assert!(line_line_closest_point(o, v(1.0, 0.0, 0.0), q, Vec3::ZERO).is_none());
    assert!(line_line_closest_point(o, Vec3::ZERO, q, v(0.0, 1.0, 0.0)).is_none());
    assert!(line_line_closest_point(o, v(f64::NAN, 0.0, 0.0), q, v(0.0, 1.0, 0.0)).is_none());
    // Directions 1e-13 apart in angle are parallel to the tolerance.
    assert!(line_line_closest_point(o, v(1.0, 0.0, 0.0), q, v(1.0, 1e-13, 0.0)).is_none());
    assert!(line_line_closest_point(o, v(1.0, 0.0, 0.0), q, v(1.0, 1e-6, 0.0)).is_some());
}

#[test]
fn a_line_meets_a_plane_where_the_signed_offset_vanishes() {
    // z = 1 plane, line up the z axis from z = -5 at speed 2: t = 3.
    let t = line_plane_intersect(
        p(0.0, 0.0, -5.0),
        v(0.0, 0.0, 2.0),
        p(7.0, 7.0, 1.0),
        v(0.0, 0.0, 1.0),
    )
    .unwrap();
    assert_near(t, 3.0);
    // The hit lies on the plane for an oblique pair, and a non-unit normal gives the same t.
    let (lp, ld) = (p(1.0, 2.0, 3.0), v(0.5, -1.0, 2.0));
    let (pp, pn) = (p(-1.0, 0.0, 4.0), v(1.0, 2.0, 3.0));
    let t = line_plane_intersect(lp, ld, pp, pn).unwrap();
    assert!(((lp + t * ld) - pp).dot(pn).abs() < 1e-11);
    assert_near(line_plane_intersect(lp, ld, pp, 7.0 * pn).unwrap(), t);
    // Flipping the normal does not move the hit.
    assert_near(line_plane_intersect(lp, ld, pp, -pn).unwrap(), t);
    // Starting on the plane gives zero.
    assert_near(line_plane_intersect(pp, ld, pp, pn).unwrap(), 0.0);
}

#[test]
fn a_line_parallel_to_a_plane_has_no_hit_even_inside_it() {
    let pp = p(0.0, 0.0, 1.0);
    let n = v(0.0, 0.0, 1.0);
    assert!(line_plane_intersect(p(0.0, 0.0, 5.0), v(1.0, 0.0, 0.0), pp, n).is_none());
    assert!(line_plane_intersect(pp, v(1.0, 1.0, 0.0), pp, n).is_none());
    // Zero line direction or zero normal.
    assert!(line_plane_intersect(Point3::ORIGIN, Vec3::ZERO, pp, n).is_none());
    assert!(line_plane_intersect(Point3::ORIGIN, v(0.0, 0.0, 1.0), pp, Vec3::ZERO).is_none());
    assert!(line_plane_intersect(Point3::ORIGIN, v(0.0, 0.0, f64::NAN), pp, n).is_none());
}

#[test]
fn parallel_test_of_line_and_plane_is_a_tolerance_on_the_slope() {
    let n = v(0.0, 0.0, 1.0);
    let pp = p(0.0, 0.0, 1.0);
    // Slope 1e-14 is under tol = 1e-12 * 1 + 1e-24, slope 1e-3 is over it.
    assert!(line_plane_intersect(Point3::ORIGIN, v(1.0, 0.0, 1e-14), pp, n).is_none());
    assert_near(
        line_plane_intersect(Point3::ORIGIN, v(1.0, 0.0, 1e-3), pp, n).unwrap(),
        1e3,
    );
}

#[test]
fn line_plane_uv_solves_the_three_unknown_system() {
    // Line from the origin along (1,1,1); plane through (0,0,1) spanned by X and 2Y.
    // (t,t,t) = (u, 2v, 1) gives t = 1, u = 1, v = 1/2.
    let (t, u, w) = line_plane_intersect_uv(
        Point3::ORIGIN,
        v(1.0, 1.0, 1.0),
        p(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 2.0, 0.0),
    )
    .unwrap();
    assert_near(t, 1.0);
    assert_near(u, 1.0);
    assert_near(w, 0.5);
}

#[test]
fn line_plane_uv_round_trips_a_chosen_hit() {
    let (pp, su, sv) = (p(1.0, -2.0, 0.5), v(1.0, 0.2, -0.3), v(-0.4, 1.5, 0.6));
    let (u0, v0, t0) = (0.7, -1.3, 2.5);
    let hit = pp + u0 * su + v0 * sv;
    let ld = v(0.3, -0.8, 1.1);
    let lp = hit - t0 * ld;
    let (t, u, w) = line_plane_intersect_uv(lp, ld, pp, su, sv).unwrap();
    assert_near(t, t0);
    assert_near(u, u0);
    assert_near(w, v0);
    // Swapping the spanning vectors swaps u and v.
    let (t2, u2, w2) = line_plane_intersect_uv(lp, ld, pp, sv, su).unwrap();
    assert_near(t2, t0);
    assert_near(u2, v0);
    assert_near(w2, u0);
    // Agrees with the normal-form hit.
    let tn = line_plane_intersect(lp, ld, pp, su.cross(sv)).unwrap();
    assert_near(tn, t0);
}

#[test]
fn line_plane_uv_refuses_parallel_and_degenerate_input() {
    let (pp, su, sv) = (p(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let o = Point3::ORIGIN;
    assert!(line_plane_intersect_uv(o, v(1.0, 1.0, 0.0), pp, su, sv).is_none());
    assert!(line_plane_intersect_uv(o, Vec3::ZERO, pp, su, sv).is_none());
    assert!(line_plane_intersect_uv(o, v(0.0, 0.0, 1.0), pp, Vec3::ZERO, sv).is_none());
    assert!(line_plane_intersect_uv(o, v(0.0, 0.0, 1.0), pp, su, Vec3::ZERO).is_none());
    // Collinear spanning vectors have a zero normal.
    assert!(line_plane_intersect_uv(o, v(0.0, 0.0, 1.0), pp, su, 2.0 * su).is_none());
    assert!(line_plane_intersect_uv(o, v(0.0, 0.0, f64::NAN), pp, su, sv).is_none());
}

#[test]
fn segment_distance_is_to_the_nearest_point_of_the_closed_segment() {
    let (a, b) = (Point3::ORIGIN, p(2.0, 0.0, 0.0));
    // Beside the middle: perpendicular distance, parameter 1/2.
    let (d, t) = segment_point_distance(a, b, p(1.0, 1.0, 0.0));
    assert_near(d, 1.0);
    assert_near(t, 0.5);
    // Past the start: distance to the start, parameter clamped to 0 (3-4-5).
    let (d, t) = segment_point_distance(a, b, p(-3.0, 4.0, 0.0));
    assert_near(d, 5.0);
    assert_near(t, 0.0);
    // Past the end: distance to the end, parameter 1.
    let (d, t) = segment_point_distance(a, b, p(5.0, 0.0, 4.0));
    assert_near(d, 5.0);
    assert_near(t, 1.0);
    // At the ends and on the segment.
    assert_eq!(segment_point_distance(a, b, a), (0.0, 0.0));
    assert_eq!(segment_point_distance(a, b, b), (0.0, 1.0));
    let (d, t) = segment_point_distance(a, b, p(0.5, 0.0, 0.0));
    assert!(d < 1e-15);
    assert_near(t, 0.25);
    // Reversing the segment mirrors the parameter and keeps the distance.
    let (dr, tr) = segment_point_distance(b, a, p(1.0, 1.0, 0.0));
    assert_near(dr, 1.0);
    assert_near(tr, 0.5);
    let (dr, tr) = segment_point_distance(b, a, p(-3.0, 4.0, 0.0));
    assert_near(dr, 5.0);
    assert_near(tr, 1.0);
}

#[test]
fn a_zero_length_segment_is_its_point() {
    let a = p(1.0, 2.0, 3.0);
    let (d, t) = segment_point_distance(a, a, p(4.0, 6.0, 3.0));
    assert_near(d, 5.0);
    assert_eq!(t, 0.0);
    // A segment just under the length floor is also a point; the parameter is zero.
    let (d, t) = segment_point_distance(a, a + v(1e-13, 0.0, 0.0), p(4.0, 6.0, 3.0));
    assert!(near(d, 5.0, 1e-9));
    assert_eq!(t, 0.0);
}

#[test]
fn a_segment_with_a_nan_end_gives_a_nan_distance() {
    let (d, _) = segment_point_distance(Point3::ORIGIN, p(f64::NAN, 0.0, 0.0), p(1.0, 0.0, 0.0));
    assert!(d.is_nan());
}

#[test]
fn angle_to_perpendicular_is_zero_while_the_point_is_abeam_of_the_segment() {
    let (a, b) = (Point3::ORIGIN, p(2.0, 0.0, 0.0));
    assert_eq!(
        segment_point_angle_to_perp(a, b, p(1.0, 7.0, 0.0)),
        (0.0, 0.5)
    );
    // The ends are inside the closed range.
    assert_eq!(
        segment_point_angle_to_perp(a, b, p(0.0, 3.0, 0.0)),
        (0.0, 0.0)
    );
    assert_eq!(
        segment_point_angle_to_perp(a, b, p(2.0, 3.0, 0.0)),
        (0.0, 1.0)
    );
    // Zero-length segment: parameter 0 is in range.
    assert_eq!(
        segment_point_angle_to_perp(a, a, p(1.0, 1.0, 1.0)),
        (0.0, 0.0)
    );
}

#[test]
fn angle_to_perpendicular_past_an_end_is_the_departure_from_a_right_angle() {
    let (a, b) = (Point3::ORIGIN, p(2.0, 0.0, 0.0));
    // Past the end by (1, 1): the join from the end makes 45 degrees with the segment, so
    // it is 45 degrees short of perpendicular.
    let (ang, t) = segment_point_angle_to_perp(a, b, p(3.0, 1.0, 0.0));
    assert!((ang - FRAC_PI_4).abs() < 1e-12);
    assert_eq!(t, 1.0);
    // Before the start by (-1, 1): the join makes 135 degrees, 45 beyond perpendicular.
    let (ang, t) = segment_point_angle_to_perp(a, b, p(-1.0, 1.0, 0.0));
    assert!((ang - FRAC_PI_4).abs() < 1e-12);
    assert_eq!(t, 0.0);
    // Dead ahead on the line: 0 degrees to the segment, a quarter turn from perpendicular.
    let (ang, _) = segment_point_angle_to_perp(a, b, p(3.0, 0.0, 0.0));
    assert!((ang - FRAC_PI_2).abs() < 1e-12);
    // Dead behind: 180 degrees, again a quarter turn from perpendicular.
    let (ang, _) = segment_point_angle_to_perp(a, b, p(-1.0, 0.0, 0.0));
    assert!((ang - FRAC_PI_2).abs() < 1e-12);
    // Out of the xy plane the angle is the same as in it.
    let (ang, _) = segment_point_angle_to_perp(a, b, p(3.0, 0.0, 1.0));
    assert!((ang - FRAC_PI_4).abs() < 1e-12);
}

#[test]
fn angle_to_perpendicular_at_the_end_itself_is_zero() {
    // The point coincides with the clamped foot only when it is on the end; a point on the
    // end is in range anyway. A point a hair past the end along the line is a quarter turn.
    let (a, b) = (Point3::ORIGIN, p(2.0, 0.0, 0.0));
    assert_eq!(segment_point_angle_to_perp(a, b, b).0, 0.0);
    let (ang, _) = segment_point_angle_to_perp(a, b, p(2.0 + 1e-3, 0.0, 0.0));
    assert!((ang - FRAC_PI_2).abs() < 1e-9);
}

// ---------------------------------------------------------------- polygons

#[test]
fn polygon_area_is_signed_by_the_winding_about_the_normal() {
    let sq = [
        p(0.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(2.0, 3.0, 0.0),
        p(0.0, 3.0, 0.0),
    ];
    assert_near(polygon_area(&sq, UnitVec3::Z), 6.0);
    assert_near(polygon_area(&sq, unit(0.0, 0.0, -1.0)), -6.0);
    let mut rev = sq;
    rev.reverse();
    assert_near(polygon_area(&rev, UnitVec3::Z), -6.0);
    // Starting the loop elsewhere changes nothing.
    let rot = [sq[2], sq[3], sq[0], sq[1]];
    assert_near(polygon_area(&rot, UnitVec3::Z), 6.0);
}

/// A 24-gon of radius 2e-4 at (1e5, -2e5, 5e4) keeps its area and its sign (the pin's
/// `polygon_area_tiny_loop_far_from_origin`, #31951; upstream's origin-relative sum flipped it).
#[test]
fn a_tiny_polygon_far_from_the_origin_keeps_its_area_and_sign() {
    let n = 24_u32;
    let r = 0.0002_f64;
    let centre = v(100_000.0, -200_000.0, 50_000.0);
    let step = 2.0 * PI / f64::from(n);
    let pts: Vec<Point3> = (0..n)
        .map(|i| {
            let a = step * f64::from(i);
            p(0.0, 0.0, 0.0) + centre + v(r * cos(a), r * sin(a), 0.0)
        })
        .collect();
    let want = 0.5 * f64::from(n) * r * r * sin(step);
    let up = polygon_area(&pts, UnitVec3::Z);
    let down = polygon_area(&pts, unit(0.0, 0.0, -1.0));
    assert!(
        up > 0.0 && (up - want).abs() < 1e-6 * want,
        "{up:e} vs {want:e}"
    );
    assert!(
        down < 0.0 && (down + want).abs() < 1e-6 * want,
        "{down:e} vs {want:e}"
    );
}

#[test]
fn polygon_area_does_not_depend_on_where_the_polygon_sits() {
    let tri = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), p(0.0, 3.0, 0.0)];
    assert_near(polygon_area(&tri, UnitVec3::Z), 6.0);
    // Translated along the normal and sideways: same area.
    let moved = tri.map(|q| q + v(100.0, -50.0, 7.0));
    assert!(near(polygon_area(&moved, UnitVec3::Z), 6.0, 1e-10));
    // A square in the plane x = 5 seen with normal +X (counterclockwise about X: y then z).
    let sq = [
        p(5.0, 0.0, 0.0),
        p(5.0, 1.0, 0.0),
        p(5.0, 1.0, 1.0),
        p(5.0, 0.0, 1.0),
    ];
    assert_near(polygon_area(&sq, UnitVec3::X), 1.0);
    // The same square seen along an oblique normal: its area is projected, A * cos(angle).
    let n = unit(1.0, 1.0, 0.0);
    assert!(near(polygon_area(&sq, n), 1.0 / 2f64.sqrt(), 1e-12));
    // Concave (L-shaped) polygon: 3 unit squares.
    let l = [
        p(0.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(2.0, 1.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(1.0, 2.0, 0.0),
        p(0.0, 2.0, 0.0),
    ];
    assert_near(polygon_area(&l, UnitVec3::Z), 3.0);
}

#[test]
fn polygon_area_of_too_few_points_is_zero() {
    assert_eq!(polygon_area(&[], UnitVec3::Z), 0.0);
    assert_eq!(polygon_area(&[p(1.0, 2.0, 3.0)], UnitVec3::Z), 0.0);
    assert_eq!(
        polygon_area(&[p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0)], UnitVec3::Z),
        0.0
    );
    // A regular polygon's area on the unit circle: n/2 sin(2 pi / n).
    for n in [3usize, 5, 12, 360] {
        #[allow(clippy::cast_precision_loss)]
        let nf = n as f64;
        let pts: Vec<Point3> = (0..n)
            .map(|i| {
                let a = 2.0 * PI * (i as f64) / nf;
                p(cos(a), sin(a), 0.0)
            })
            .collect();
        assert!(near(
            polygon_area(&pts, UnitVec3::Z),
            nf / 2.0 * sin(2.0 * PI / nf),
            1e-12
        ));
    }
}

#[test]
fn triangle_area_squared_is_a_quarter_of_the_squared_cross_product() {
    // Legs 3 and 4 at a right angle: area 6, squared 36.
    assert_near(
        triangle_area_squared(p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0), p(0.0, 4.0, 0.0)),
        36.0,
    );
    // Heron on a 13-14-15 triangle: area 84. Place base 14 on x, apex at (5, 12).
    assert_near(
        triangle_area_squared(p(0.0, 0.0, 0.0), p(14.0, 0.0, 0.0), p(5.0, 12.0, 0.0)),
        84.0 * 84.0,
    );
    // The same triangle with its axes permuted (an isometry): unchanged.
    assert_near(
        triangle_area_squared(p(0.0, 0.0, 0.0), p(0.0, 14.0, 0.0), p(0.0, 5.0, 12.0)),
        84.0 * 84.0,
    );
}

#[test]
fn triangle_area_squared_invariants() {
    let (a, b, c) = (p(0.5, -1.0, 2.0), p(3.0, 0.5, -1.0), p(-1.0, 2.0, 0.25));
    let area2 = triangle_area_squared(a, b, c);
    assert!(area2 > 0.0);
    // Vertex order and translation do not matter.
    for (x, y, z) in [(b, c, a), (c, a, b), (b, a, c), (a, c, b), (c, b, a)] {
        assert!(near(triangle_area_squared(x, y, z), area2, 1e-12));
    }
    let shift = v(10.0, -20.0, 30.0);
    assert!(near(
        triangle_area_squared(a + shift, b + shift, c + shift),
        area2,
        1e-10
    ));
    // Scaling lengths by k scales the squared area by k^4.
    let sc = |q: Point3| (2.0 * q.to_vec()).to_point();
    assert!(near(
        triangle_area_squared(sc(a), sc(b), sc(c)),
        16.0 * area2,
        1e-12
    ));
    // Consistency with the signed polygon area about the true normal.
    let n = (b - a).cross(c - a).normalized().unwrap();
    let signed = polygon_area(&[a, b, c], n);
    assert!(near(signed * signed, area2, 1e-12));
}

#[test]
fn triangle_area_squared_of_a_degenerate_triangle_is_zero() {
    let a = p(1.0, 2.0, 3.0);
    assert_eq!(triangle_area_squared(a, a, a), 0.0);
    assert_eq!(triangle_area_squared(a, a, p(7.0, 8.0, 9.0)), 0.0);
    // Collinear along (1,2,3).
    assert_eq!(
        triangle_area_squared(p(0.0, 0.0, 0.0), p(1.0, 2.0, 3.0), p(2.0, 4.0, 6.0)),
        0.0
    );
}

#[test]
fn triangle_decomposition_places_the_apex_over_the_base() {
    // 3-4-5: base 4, legs 3 (left) and 5 (right): the right angle is at the left end.
    let (off, h) = triangle_decomposition(4.0, 3.0, 5.0).unwrap();
    assert!(off.abs() < 1e-12);
    assert_near(h, 3.0);
    // Mirror: left leg 5, right leg 3: foot at the right end.
    let (off, h) = triangle_decomposition(4.0, 5.0, 3.0).unwrap();
    assert_near(off, 4.0);
    assert_near(h, 3.0);
    // Isosceles 5-5 over base 6: foot in the middle, height 4.
    let (off, h) = triangle_decomposition(6.0, 5.0, 5.0).unwrap();
    assert_near(off, 3.0);
    assert_near(h, 4.0);
}

#[test]
fn triangle_decomposition_round_trips_chosen_apexes_including_outside_the_base() {
    let base = 5.0;
    for (x, y) in [(1.3, 2.1), (4.9, 0.7), (-1.0, 2.0), (7.5, 3.0), (2.5, 1e-3)] {
        let left = hypot(x, y);
        let right = hypot(base - x, y);
        let (off, h) = triangle_decomposition(base, left, right).unwrap();
        assert!(near(off, x, 1e-10), "{off} vs {x}");
        assert!(near(h, y, 1e-10), "{h} vs {y}");
    }
}

#[test]
fn triangle_decomposition_refuses_what_is_not_a_triangle() {
    assert!(triangle_decomposition(0.0, 1.0, 1.0).is_none());
    assert!(triangle_decomposition(1e-13, 1.0, 1.0).is_none());
    // Legs shorter than the base.
    assert!(triangle_decomposition(5.0, 2.0, 2.0).is_none());
    // Legs exactly the base long: flat, refused (the tolerance wants a hair more).
    assert!(triangle_decomposition(5.0, 2.0, 3.0).is_none());
    assert!(triangle_decomposition(1.0, 0.5, 0.5).is_none());
    // One leg longer than the other two together.
    assert!(triangle_decomposition(1.0, 10.0, 1.0).is_none());
    assert!(triangle_decomposition(f64::NAN, 1.0, 1.0).is_none());
    assert!(triangle_decomposition(1.0, f64::NAN, 1.0).is_none());
}

#[test]
fn triangle_decomposition_accepts_a_sliver_just_over_the_flat_limit() {
    // Isosceles with legs 1 + 5e-7 over base 2: height sqrt((1+e)^2 - 1) ~ sqrt(2e) = 1e-3.
    let e = 5e-7;
    let (off, h) = triangle_decomposition(2.0, 1.0 + e, 1.0 + e).unwrap();
    assert_near(off, 1.0);
    assert!((h - (2.0 * e + e * e).sqrt()).abs() < 1e-9);
}

#[test]
fn triangle_decomposition_scales_with_the_triangle() {
    // A triangle too big for the squares of its sides to fit in a double.
    let k = 1e160;
    let (x, y) = (1.3, 2.1);
    let base = 5.0 * k;
    let left = hypot(x, y) * k;
    let right = hypot(5.0 - x, y) * k;
    let (off, h) = triangle_decomposition(base, left, right).unwrap();
    assert!(near(off / k, x, 1e-10) && near(h / k, y, 1e-10));
    // A base under the absolute zero tolerance is no base, however well the rest scales.
    let k = 1e-100;
    assert!(triangle_decomposition(5.0 * k, hypot(x, y) * k, hypot(5.0 - x, y) * k).is_none());
}

#[test]
fn parallelogram_diagonals_for_a_rectangle() {
    // Base along x, side along y: height 2 between top and bottom, width 3 between sides.
    let (d1, d2) =
        parallelogram_cross_vectors(v(5.0, 0.0, 0.0), v(0.0, 7.0, 0.0), 2.0, 3.0).unwrap();
    assert!((d1 - v(3.0, 2.0, 0.0)).length() < 1e-12);
    assert!((d2 - v(-3.0, 2.0, 0.0)).length() < 1e-12);
}

#[test]
fn parallelogram_diagonals_for_a_skewed_cell() {
    // Side at 45 degrees: sin = 1/sqrt 2, so the slanted side is h*sqrt2 long and the
    // base w*sqrt2.
    let (h, w) = (2.0, 3.0);
    let (d1, d2) = parallelogram_cross_vectors(v(1.0, 0.0, 0.0), v(1.0, 1.0, 0.0), h, w).unwrap();
    let s2 = 2f64.sqrt();
    let base_len = w * s2;
    let side = v(1.0, 1.0, 0.0) / s2 * (h * s2);
    assert!((d1 - (v(base_len, 0.0, 0.0) + side)).length() < 1e-12);
    assert!((d2 - (side - v(base_len, 0.0, 0.0))).length() < 1e-12);
    // The diagonals span twice the area base * height = (w / sin) * h.
    let area = w * s2 * h;
    assert!(near(d1.cross(d2).length(), 2.0 * area, 1e-12));
    // Height measured perpendicular to the base is the side's y component.
    assert_near((d1 + d2).y / 2.0, h);
}

#[test]
fn parallelogram_diagonals_ignore_the_input_lengths_and_reject_parallel_sides() {
    let a = parallelogram_cross_vectors(v(1.0, 0.0, 0.0), v(0.3, 0.8, 0.0), 1.0, 2.0).unwrap();
    let b = parallelogram_cross_vectors(v(9.0, 0.0, 0.0), v(0.03, 0.08, 0.0), 1.0, 2.0).unwrap();
    assert!((a.0 - b.0).length() < 1e-12 && (a.1 - b.1).length() < 1e-12);
    assert!(parallelogram_cross_vectors(v(1.0, 0.0, 0.0), v(-2.0, 0.0, 0.0), 1.0, 1.0).is_none());
    assert!(parallelogram_cross_vectors(Vec3::ZERO, v(0.0, 1.0, 0.0), 1.0, 1.0).is_none());
    assert!(parallelogram_cross_vectors(v(1.0, 0.0, 0.0), Vec3::ZERO, 1.0, 1.0).is_none());
    assert!(
        parallelogram_cross_vectors(v(f64::NAN, 0.0, 0.0), v(0.0, 1.0, 0.0), 1.0, 1.0).is_none()
    );
    assert!(
        parallelogram_cross_vectors(v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), f64::NAN, 1.0).is_none()
    );
    // Zero height and width collapse to the zero vectors, not a failure.
    let (d1, d2) =
        parallelogram_cross_vectors(v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), 0.0, 0.0).unwrap();
    assert_eq!((d1, d2), (Vec3::ZERO, Vec3::ZERO));
}

// ---------------------------------------------------------------- fits

#[test]
fn point_fit_of_nothing_or_one_point() {
    let f = best_fit_point(&[], 1e-6);
    assert_eq!(f.set_type, PointSetType::Void);
    assert_eq!((f.center, f.max_gap), (Point3::ORIGIN, 0.0));
    let f = best_fit_point(&[p(1.0, 2.0, 3.0)], 0.0);
    assert_eq!(f.set_type, PointSetType::PointSized);
    assert_eq!((f.center, f.max_gap), (p(1.0, 2.0, 3.0), 0.0));
}

#[test]
fn point_fit_is_the_centroid_with_the_farthest_distance() {
    // The corners of the unit cube: centroid (1/2,1/2,1/2), every corner sqrt(3)/2 away.
    let mut cube = Vec::new();
    for i in 0..8u32 {
        cube.push(p(
            f64::from(i & 1),
            f64::from((i >> 1) & 1),
            f64::from((i >> 2) & 1),
        ));
    }
    let f = best_fit_point(&cube, 0.1);
    assert_eq!(f.set_type, PointSetType::Scattered);
    assert_pt(f.center, p(0.5, 0.5, 0.5));
    assert_near(f.max_gap, 3f64.sqrt() / 2.0);
    // Order does not matter.
    cube.reverse();
    let g = best_fit_point(&cube, 0.1);
    assert_pt(g.center, f.center);
    assert_near(g.max_gap, f.max_gap);
    // Two points: the midpoint, half the separation.
    let f = best_fit_point(&[p(0.0, 0.0, 0.0), p(6.0, 8.0, 0.0)], 1.0);
    assert_pt(f.center, p(3.0, 4.0, 0.0));
    assert_near(f.max_gap, 5.0);
}

#[test]
fn point_fit_tolerance_is_inclusive() {
    let pts = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0)];
    // max gap is exactly 1.
    assert_eq!(best_fit_point(&pts, 1.0).set_type, PointSetType::PointSized);
    assert_eq!(
        best_fit_point(&pts, 1.0 - 1e-9).set_type,
        PointSetType::Scattered
    );
    assert_eq!(
        best_fit_point(&pts, 1.0 + 1e-9).set_type,
        PointSetType::PointSized
    );
    // Coincident points are a point at any non-negative tolerance.
    let same = [p(1.0, 1.0, 1.0); 5];
    let f = best_fit_point(&same, 0.0);
    assert_eq!(f.set_type, PointSetType::PointSized);
    assert_pt(f.center, p(1.0, 1.0, 1.0));
}

#[test]
fn line_fit_of_degenerate_sets_has_no_direction() {
    let f = best_fit_line(&[], 1e-6).unwrap();
    assert_eq!(f.set_type, PointSetType::Void);
    assert!(f.direction.is_none());
    let f = best_fit_line(&[p(1.0, 2.0, 3.0)], 1e-6).unwrap();
    assert_eq!(f.set_type, PointSetType::PointSized);
    assert!(f.direction.is_none());
    assert_eq!(f.max_line_gap, 0.0);
    // Points clustered inside the tolerance count as one point; the gap to the centroid
    // is kept.
    let f = best_fit_line(&[p(0.0, 0.0, 0.0), p(1e-9, 0.0, 0.0)], 1e-6).unwrap();
    assert_eq!(f.set_type, PointSetType::PointSized);
    assert!(f.direction.is_none());
    assert_near(f.max_centroid_gap, 0.5e-9);
}

#[test]
fn line_fit_recovers_the_line_the_points_were_taken_from() {
    let origin = p(1.0, 2.0, 3.0);
    let dir = unit(1.0, 2.0, 2.0);
    let pts: Vec<Point3> = [-2.0, -1.0, 0.0, 1.0, 2.0]
        .iter()
        .map(|&t| origin + t * *dir)
        .collect();
    let f = best_fit_line(&pts, 1e-9).unwrap();
    assert_eq!(f.set_type, PointSetType::Linear);
    assert_pt(f.point, origin);
    assert!(f.direction.unwrap().dot(*dir).abs() > 1.0 - 1e-12);
    assert!(f.max_line_gap < 1e-12);
    assert_near(f.max_centroid_gap, 2.0);
    // Two points make a line through them.
    let f = best_fit_line(&[p(0.0, 0.0, 0.0), p(0.0, 3.0, 4.0)], 1e-9).unwrap();
    assert_eq!(f.set_type, PointSetType::Linear);
    assert!(f.direction.unwrap().dot(unit(0.0, 3.0, 4.0).as_vec()).abs() > 1.0 - 1e-12);
}

#[test]
fn line_fit_of_a_rectangle_runs_along_its_long_side() {
    // Corners (+-2, +-1/2): the principal axis is x, every point is 1/2 from it.
    let pts = [
        p(-2.0, -0.5, 0.0),
        p(2.0, -0.5, 0.0),
        p(2.0, 0.5, 0.0),
        p(-2.0, 0.5, 0.0),
    ];
    let f = best_fit_line(&pts, 0.1).unwrap();
    assert_eq!(f.set_type, PointSetType::Scattered);
    assert_pt(f.point, Point3::ORIGIN);
    assert!(f.direction.unwrap().x.abs() > 1.0 - 1e-12);
    assert_near(f.max_line_gap, 0.5);
    // With a tolerance at the gap it is accepted as a line (inclusive); just under, not.
    assert_eq!(
        best_fit_line(&pts, 0.5 + 1e-9).unwrap().set_type,
        PointSetType::Linear
    );
    assert_eq!(
        best_fit_line(&pts, 0.5 - 1e-9).unwrap().set_type,
        PointSetType::Scattered
    );
}

#[test]
fn line_fit_does_not_depend_on_the_order_of_the_points() {
    let mut pts = vec![
        p(0.0, 0.0, 0.0),
        p(4.0, 1.0, 0.5),
        p(8.0, 2.1, 1.0),
        p(12.0, 2.9, 1.6),
        p(16.0, 4.0, 2.0),
    ];
    let a = best_fit_line(&pts, 0.5).unwrap();
    pts.reverse();
    pts.swap(1, 3);
    let b = best_fit_line(&pts, 0.5).unwrap();
    assert_eq!(a.set_type, b.set_type);
    assert_pt(a.point, b.point);
    assert!(a.direction.unwrap().dot(*b.direction.unwrap()).abs() > 1.0 - 1e-12);
    assert_near(a.max_line_gap, b.max_line_gap);
}

#[test]
fn plane_fit_of_degenerate_sets_matches_the_line_fit() {
    assert_eq!(
        best_fit_plane(&[], 1e-6).unwrap().set_type,
        PointSetType::Void
    );
    let f = best_fit_plane(&[p(1.0, 1.0, 1.0)], 1e-6).unwrap();
    assert_eq!(f.set_type, PointSetType::PointSized);
    assert!(f.direction.is_none());
    // Collinear points are a line, not a plane; the direction is the line's.
    let pts = [
        p(0.0, 0.0, 0.0),
        p(1.0, 1.0, 1.0),
        p(2.0, 2.0, 2.0),
        p(3.0, 3.0, 3.0),
    ];
    let f = best_fit_plane(&pts, 1e-9).unwrap();
    assert_eq!(f.set_type, PointSetType::Linear);
    assert!(f.direction.unwrap().dot(unit(1.0, 1.0, 1.0).as_vec()).abs() > 1.0 - 1e-12);
    assert!(f.max_plane_gap < 1e-12);
}

#[test]
fn plane_fit_finds_the_plane_the_points_lie_in() {
    // A square plus its centre in z = 2.
    let pts = [
        p(0.0, 0.0, 2.0),
        p(1.0, 0.0, 2.0),
        p(1.0, 1.0, 2.0),
        p(0.0, 1.0, 2.0),
        p(0.5, 0.5, 2.0),
    ];
    let f = best_fit_plane(&pts, 1e-9).unwrap();
    assert_eq!(f.set_type, PointSetType::Planar);
    assert_pt(f.point, p(0.5, 0.5, 2.0));
    assert!(f.direction.unwrap().z.abs() > 1.0 - 1e-12);
    assert!(f.max_plane_gap < 1e-12);
    // A tilted plane through a chosen point with a chosen normal: points built from two
    // in-plane directions.
    let n = unit(1.0, -2.0, 2.0);
    let (e1, e2) = (
        n.cross(Vec3::X).normalized().unwrap(),
        n.cross(*n.cross(Vec3::X).normalized().unwrap())
            .normalized()
            .unwrap(),
    );
    let c = p(5.0, -3.0, 1.0);
    let pts: Vec<Point3> = [
        (-2.0, -1.0),
        (2.0, -1.0),
        (2.0, 1.0),
        (-2.0, 1.0),
        (0.0, 0.0),
        (1.0, 0.5),
    ]
    .iter()
    .map(|&(a, b)| c + a * *e1 + b * *e2)
    .collect();
    let f = best_fit_plane(&pts, 1e-9).unwrap();
    assert_eq!(f.set_type, PointSetType::Planar);
    assert!(f.direction.unwrap().dot(*n).abs() > 1.0 - 1e-12);
    assert!(f.max_plane_gap < 1e-12);
    for q in &pts {
        assert!(((*q - f.point).dot(*f.direction.unwrap())).abs() < 1e-12);
    }
}

#[test]
fn plane_fit_gap_is_the_largest_offset_and_the_tolerance_is_inclusive() {
    // A saddle: (1,1,h), (-1,-1,h), (1,-1,-h), (-1,1,-h). Centroid is the origin, the
    // scatter matrix is diag(4, 4, 4 h^2) so the normal is z and every gap is h.
    let h = 0.25;
    let pts = [
        p(1.0, 1.0, h),
        p(-1.0, -1.0, h),
        p(1.0, -1.0, -h),
        p(-1.0, 1.0, -h),
    ];
    let f = best_fit_plane(&pts, 0.1).unwrap();
    assert_eq!(f.set_type, PointSetType::Scattered);
    assert!(f.direction.unwrap().z.abs() > 1.0 - 1e-12);
    assert_near(f.max_plane_gap, h);
    assert_near(f.max_centroid_gap, (2.0 + h * h).sqrt());
    assert_eq!(
        best_fit_plane(&pts, h).unwrap().set_type,
        PointSetType::Planar
    );
    assert_eq!(
        best_fit_plane(&pts, h - 1e-9).unwrap().set_type,
        PointSetType::Scattered
    );
}

#[test]
fn plane_fit_does_not_depend_on_the_order_of_the_points() {
    let mut pts = vec![
        p(0.0, 0.0, 0.01),
        p(3.0, 0.0, -0.02),
        p(3.0, 2.0, 0.015),
        p(0.0, 2.0, -0.01),
        p(1.5, 1.0, 0.0),
    ];
    let a = best_fit_plane(&pts, 0.1).unwrap();
    pts.reverse();
    let b = best_fit_plane(&pts, 0.1).unwrap();
    assert_eq!(a.set_type, PointSetType::Planar);
    assert_eq!(a.set_type, b.set_type);
    assert_pt(a.point, b.point);
    assert!(a.direction.unwrap().dot(*b.direction.unwrap()).abs() > 1.0 - 1e-12);
    assert_near(a.max_plane_gap, b.max_plane_gap);
}

#[test]
fn fits_are_unchanged_by_moving_the_whole_set() {
    let pts = [
        p(0.0, 0.0, 0.0),
        p(4.0, 0.0, 0.1),
        p(4.0, 2.0, 0.0),
        p(0.0, 2.0, -0.1),
    ];
    let shift = v(1000.0, -2000.0, 500.0);
    let moved: Vec<Point3> = pts.iter().map(|&q| q + shift).collect();
    let a = best_fit_plane(&pts, 0.5).unwrap();
    let b = best_fit_plane(&moved, 0.5).unwrap();
    assert_eq!(a.set_type, b.set_type);
    assert_pt(b.point, a.point + shift);
    assert!(a.direction.unwrap().dot(*b.direction.unwrap()).abs() > 1.0 - 1e-9);
    assert!((a.max_plane_gap - b.max_plane_gap).abs() < 1e-9);
}

#[test]
fn collinear_points_along_each_axis_fit_a_line_and_a_degenerate_plane() {
    for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
        let pts = [
            (-3.0 * axis).to_point(),
            Point3::ORIGIN,
            (3.0 * axis).to_point(),
        ];
        let line = best_fit_line(&pts, 1e-6).unwrap();
        assert_eq!(line.set_type, PointSetType::Linear);
        assert!(line.direction.unwrap().dot(axis).abs() > 1.0 - 1e-12);
        assert!(line.max_line_gap <= 1e-15);
        let plane = best_fit_plane(&pts, 1e-6).unwrap();
        assert_eq!(plane.set_type, PointSetType::Linear);
        assert!(plane.direction.unwrap().dot(axis).abs() > 1.0 - 1e-12);
    }
}

/// Points of the plane `x - 2 y + 2 z = 0`, `s` times whole numbers. All sums are exact when
/// `s` is a power of two.
fn tilted_rectangle(s: f64) -> [Point3; 4] {
    // a (2, 1, 0) + b (-2, 4, 5), the two directions square to each other and to the normal
    [(-4.0, -1.0), (4.0, -1.0), (4.0, 1.0), (-4.0, 1.0)]
        .map(|(a, b)| p((2.0 * a - 2.0 * b) * s, (a + 4.0 * b) * s, 5.0 * b * s))
}

#[test]
fn plane_fit_of_a_small_set_finds_its_plane() {
    let n = unit(1.0, -2.0, 2.0);
    // down to a trace near the least normal number
    for k in [10, 20, 30, 100, 400, 500, 515] {
        let f = best_fit_plane(&tilted_rectangle(powi(0.5, k)), 0.0).unwrap();
        let sine = f.direction.unwrap().cross(*n).length();
        assert!(sine < 1e-12, "2^-{k}: {sine}");
    }
}

#[test]
fn line_fit_of_a_small_set_finds_its_line() {
    let d = unit(1.0, 2.0, 3.0);
    for k in [10, 20, 30, 100, 400, 500, 515] {
        let s = powi(0.5, k);
        let pts = [-3.0, -1.0, 1.0, 3.0].map(|t| (t * s * v(1.0, 2.0, 3.0)).to_point());
        let f = best_fit_line(&pts, 0.0).unwrap();
        let sine = f.direction.unwrap().cross(*d).length();
        assert!(sine < 1e-12, "2^-{k}: {sine}");
    }
}

#[test]
fn fits_of_an_ordinary_set_keep_their_bits() {
    // The trace of the scatter matrix is above 1: the eigen solve gets the matrix as it is.
    let pts = [
        p(0.0, 0.0, 0.0),
        p(40.0, 1.0, 0.1),
        p(41.0, 20.0, 0.0),
        p(-1.0, 22.0, -0.1),
    ];
    let bits = |u: Option<UnitVec3>| u.unwrap().to_array().map(f64::to_bits);
    let line = best_fit_line(&pts, 0.01).unwrap();
    let plane = best_fit_plane(&pts, 0.01).unwrap();
    // The bits before the repair for small sets.
    assert_eq!(
        bits(line.direction),
        [
            0x3fef_feb9_bbf5_dc2e,
            0xbf91_e2c5_8dbd_67f0,
            0x3f64_23c1_11b8_aea6
        ]
    );
    assert_eq!(
        bits(plane.direction),
        [
            0xbf63_7305_ceab_03ee,
            0x3f73_d725_4386_471c,
            0x3fef_ffe1_7c91_cdfa
        ]
    );
}
