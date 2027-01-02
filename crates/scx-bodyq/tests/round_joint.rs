// Written for solidcorex. Apache-2.0.
//! Curved joints between a flat wall's mid-sheet and a round wall's (#24166): where a plane
//! meets a cylinder, an ellipse read in a sheet's frame as four exact quarters, points carried
//! along an axis and onto a cylinder, a circle's farthest reach from a plane, and the regions
//! and coverage a circle joint is made with. The pin's tests, with its zone tolerance (1e-5)
//! as the coincidence.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_bodyq::{
    BodyqError, BodyqRefusal, BodyqUnsupported, CircleJoints, Conic2, Coverage, Ellipse3,
    JointCircle, Near, OutwardPlane, PlaneCylinder, along_axis_to_plane, area_left, band_coverage,
    circle_joint_bands, circle_off_plane, circle_on_plane, ellipse_in_frame, join_on_circles,
    onto_cylinder, plane_meets_cylinder,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn plane(point: Point3, outward: Vec3) -> OutwardPlane {
    OutwardPlane { point, outward }
}

/// The pin's zone tolerance, 1e-5, held over `reach`.
fn near(reach: f64) -> Near {
    Near::new(mm(1e-5), mm(reach)).unwrap()
}

/// The frame at `origin` with unit axes `x` and `y` at right angles.
fn frame(origin: Point3, x: Vec3, y: Vec3) -> Frame {
    let f = Frame::new(origin, x.cross(y), x).unwrap();
    assert!((*f.x() - x).length() < 1e-15 && (*f.y() - y).length() < 1e-15);
    f
}

/// How far `q` lies from the z axis.
fn off_z(q: Point3) -> f64 {
    fmath::hypot(q.x, q.y)
}

fn meets(pl: &OutwardPlane, at: Point3, axis: Vec3, r: f64, n: &Near) -> PlaneCylinder {
    plane_meets_cylinder(pl, at, axis, mm(r), n).unwrap()
}

fn ellipse_of(m: PlaneCylinder) -> (Ellipse3, bool, bool) {
    match m {
        PlaneCylinder::Ellipse {
            ellipse,
            square,
            tilted,
        } => (ellipse, square, tilted),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_plane_square_to_a_cylinder_meets_it_in_a_circle_of_its_radius() {
    // A tube's halfway cylinder (radius 9 about z) and a plate's halfway plane z = 2.
    let pl = plane(p(5.0, 7.0, 2.0), v(0.0, 0.0, -1.0));
    let (e, square, tilted) = ellipse_of(meets(
        &pl,
        p(0.0, 0.0, -30.0),
        v(0.0, 0.0, 3.0),
        9.0,
        &near(100.0),
    ));
    assert!(square && !tilted);
    assert!((e.centre - p(0.0, 0.0, 2.0)).length() < 1e-12, "{e:?}");
    assert!((e.major.length() - 9.0).abs() < 1e-12 && (e.minor.length() - 9.0).abs() < 1e-12);
    assert!(e.major.dot(e.minor).abs() < 1e-12);
    assert!(e.major.z.abs() < 1e-12 && e.minor.z.abs() < 1e-12);
}

#[test]
fn a_tilted_plane_meets_a_cylinder_in_an_ellipse_of_radius_over_cosine() {
    // A bore of radius 3 along z through the plane tilted 30 degrees about y through (0, 0, 1).
    let (s, c) = (0.5, 3f64.sqrt() / 2.0);
    let tilted = plane(p(0.0, 0.0, 1.0), v(s, 0.0, c));
    let (e, square, _) = ellipse_of(meets(
        &tilted,
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        3.0,
        &near(100.0),
    ));
    assert!(!square);
    assert!((e.centre - p(0.0, 0.0, 1.0)).length() < 1e-12);
    assert!((e.minor.length() - 3.0).abs() < 1e-12);
    assert!((e.major.length() - 3.0 / c).abs() < 1e-12);
    // Every point of it lies on the cylinder and in the plane.
    for i in 0..16 {
        let t = f64::from(i) * TAU / 16.0;
        let q = e.centre + e.major * fmath::cos(t) + e.minor * fmath::sin(t);
        assert!((off_z(q) - 3.0).abs() < 1e-12, "{q:?}");
        assert!(
            q.distance_along(tilted.point, tilted.outward).abs() < 1e-12,
            "{q:?}"
        );
    }
}

#[test]
fn a_plane_along_the_axis_meets_a_cylinder_in_two_lines_one_or_none() {
    // A rib's halfway plane x = 0 and a tube's halfway cylinder of radius 9 about z: the lines
    // along z through (0, 9) and (0, -9). x = 9 touches it; x = 10 misses it.
    let n = near(100.0);
    let rib = plane(p(0.0, 4.0, 0.0), v(1.0, 0.0, 0.0));
    let PlaneCylinder::Lines(lines) = meets(&rib, p(0.0, 0.0, 5.0), v(0.0, 0.0, -1.0), 9.0, &n)
    else {
        panic!("no lines");
    };
    let mut ys: Vec<f64> = lines.iter().map(|l| l.point.y).collect();
    ys.sort_by(f64::total_cmp);
    assert!(
        (ys[0] + 9.0).abs() < 1e-12 && (ys[1] - 9.0).abs() < 1e-12,
        "{lines:?}"
    );
    assert!(
        lines
            .iter()
            .all(|l| l.point.x.abs() < 1e-12 && l.direction.z.abs() > 1.0 - 1e-12)
    );
    let touching = plane(p(9.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    assert!(matches!(
        meets(&touching, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 9.0, &n),
        PlaneCylinder::Lines(l) if l.len() == 1
    ));
    let apart = plane(p(10.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    assert_eq!(
        meets(&apart, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 9.0, &n),
        PlaneCylinder::Misses
    );
    // Nonsense is refused.
    let refused = |r| Some(BodyqError::Refused(r));
    assert_eq!(
        plane_meets_cylinder(&rib, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), mm(0.0), &n).err(),
        refused(BodyqRefusal::NotPositive)
    );
    assert_eq!(
        plane_meets_cylinder(&rib, p(f64::NAN, 0.0, 0.0), v(0.0, 0.0, 1.0), mm(1.0), &n).err(),
        refused(BodyqRefusal::NotFinite)
    );
}

/// The rational quadratic arc's point at `t`.
fn conic_at(q: &Conic2, t: f64) -> Point2 {
    let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * q.w, t * t);
    let d = b0 + b1 + b2;
    Point2::new(
        (b0 * q.a.x + b1 * q.apex.x + b2 * q.b.x) / d,
        (b0 * q.a.y + b1 * q.apex.y + b2 * q.b.y) / d,
    )
}

#[test]
fn an_ellipse_reads_in_a_frame_as_four_exact_quarters_counter_clockwise() {
    // The tilted bore's ellipse (semi-axes 3 / cos 30 along x', 3 along y) read in the frame of
    // the plane z = 1 with axes x and -y (so the minor axis turns clockwise there): dropped
    // onto it, a circle of 3.
    let (s, c) = (0.5, 3f64.sqrt() / 2.0);
    let tilted = plane(p(0.0, 0.0, 1.0), v(s, 0.0, c));
    let (e, _, _) = ellipse_of(meets(
        &tilted,
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        3.0,
        &near(100.0),
    ));
    let f = frame(p(1.0, 2.0, 1.0), v(1.0, 0.0, 0.0), v(0.0, -1.0, 0.0));
    let quarters = ellipse_in_frame(&f, &e).unwrap();
    // Closed, each quarter ending where the next starts.
    for k in 0..4 {
        assert_eq!(quarters[k].b, quarters[(k + 1) % 4].a);
    }
    // Every point lies 3 from the centre, (-1, 2) in the frame.
    for q in &quarters {
        for i in 0..=8 {
            let x = conic_at(q, f64::from(i) / 8.0);
            let r = fmath::hypot(x.x + 1.0, x.y - 2.0);
            assert!((r - 3.0).abs() < 1e-12, "{q:?} {x:?}");
        }
    }
    // Counter-clockwise: the shoelace sum of the quarters' ends is positive.
    let turn: f64 = quarters.iter().map(|q| q.a.x * q.b.y - q.b.x * q.a.y).sum();
    assert!(turn > 0.0);
    // In the tilted plane's own frame, it is the ellipse itself.
    let own = frame(p(0.0, 0.0, 1.0), v(c, 0.0, -s), v(0.0, 1.0, 0.0));
    let (a, b) = (3.0 / c, 3.0);
    for q in &ellipse_in_frame(&own, &e).unwrap() {
        let x = conic_at(q, 0.25);
        assert!(
            (x.x * x.x / (a * a) + x.y * x.y / (b * b) - 1.0).abs() < 1e-12,
            "{x:?}"
        );
    }
    // Edge-on to the frame's plane: refused.
    let side = frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    let flat = Ellipse3 {
        centre: p(0.0, 0.0, 0.0),
        major: v(0.0, 2.0, 0.0),
        minor: v(0.0, 0.0, 0.0),
    };
    assert_eq!(
        ellipse_in_frame(&side, &flat).err(),
        Some(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}

#[test]
fn a_point_is_read_along_the_axis_to_a_plane_and_moved_onto_a_cylinder() {
    let n = near(100.0);
    // The tube's end at z = 4 and the plate's halfway plane z = 2: 2 back along +z.
    let half = plane(p(30.0, -30.0, 2.0), v(0.0, 0.0, 1.0));
    let d = along_axis_to_plane(&half, p(10.0, 0.0, 4.0), v(0.0, 0.0, 5.0), &n).unwrap();
    assert!(d.is_some_and(|d| (d.mm() + 2.0).abs() < 1e-12), "{d:?}");
    // An axis along the plane never reaches it.
    assert_eq!(
        along_axis_to_plane(&half, p(10.0, 0.0, 4.0), v(1.0, 0.0, 0.0), &n).unwrap(),
        None
    );
    // (6, 8, 4) is 10 from the z axis: on radius 9 it is (5.4, 7.2, 4).
    let q = onto_cylinder(
        p(0.0, 0.0, -7.0),
        v(0.0, 0.0, 2.0),
        mm(9.0),
        p(6.0, 8.0, 4.0),
    )
    .unwrap();
    assert!((q - p(5.4, 7.2, 4.0)).length() < 1e-12, "{q:?}");
    assert_eq!(
        onto_cylinder(
            p(0.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
            mm(9.0),
            p(0.0, 0.0, 4.0)
        )
        .err(),
        Some(BodyqError::Refused(BodyqRefusal::OnAxis))
    );
    assert!(
        onto_cylinder(
            p(0.0, 0.0, 0.0),
            v(0.0, 0.0, 1.0),
            mm(-1.0),
            p(1.0, 0.0, 4.0)
        )
        .is_err()
    );
}

#[test]
fn an_axis_along_the_plane_is_judged_over_the_reach() {
    // The pin turned away an axis within its half degree of the plane. Here an axis stays along
    // the plane while it keeps within coincidence (1e-5) of it over the reach.
    let half = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0));
    let slope = |t: f64| v(fmath::cos(t), 0.0, fmath::sin(t));
    let at = p(0.0, 0.0, 4.0);
    assert_eq!(
        along_axis_to_plane(&half, at, slope(0.5e-7), &near(100.0)).unwrap(),
        None
    );
    let d = along_axis_to_plane(&half, at, slope(2e-7), &near(100.0))
        .unwrap()
        .unwrap();
    assert!(
        (d.mm() + 2.0 / fmath::sin(2e-7)).abs() < 1e-3 * d.mm().abs(),
        "{d:?}"
    );
    // The same small tilt leaves the plane's direction over a metre: it reaches the plane.
    assert!(
        along_axis_to_plane(&half, at, slope(0.5e-7), &near(1000.0))
            .unwrap()
            .is_some()
    );
}

#[test]
fn a_plane_tilted_by_a_hair_still_meets_a_cylinder_in_its_exact_ellipse() {
    // The plane through the origin with normal (20, 0, 1) / sqrt 401 is tilted about 2.9
    // degrees off the z axis: not along it however long the reach, so no lines. The radius-1
    // cylinder about z meets it in the ellipse of semi-axes 1 and sqrt 401.
    let n = near(1e6);
    let rib = plane(p(0.0, 0.0, 0.0), v(20.0, 0.0, 1.0));
    let (e, square, _) = ellipse_of(meets(&rib, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 1.0, &n));
    assert!(!square);
    assert!((e.minor.length() - 1.0).abs() < 1e-12, "{e:?}");
    assert!(
        (e.major.length() - 401f64.sqrt()).abs() < 401f64.sqrt() * 1e-12,
        "{e:?}"
    );
    let un = rib.outward * (1.0 / rib.outward.length());
    for q in [
        e.centre + e.major,
        e.centre - e.major,
        e.centre + e.minor,
        e.centre - e.minor,
    ] {
        assert!((off_z(q) - 1.0).abs() < 1e-12, "{q:?}");
        assert!(q.distance_along(rib.point, un).abs() < 1e-12, "{q:?}");
    }
    // A cut 1 in 20 off square to a radius-10 cylinder is the ellipse of semi-axes 10 and
    // 10 sqrt 401 / 20, no circle of 10.
    let skew = plane(p(0.0, 0.0, 2.0), v(0.0, 1.0, 20.0));
    let (e, square, _) = ellipse_of(meets(&skew, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 10.0, &n));
    assert!(!square);
    assert!((e.minor.length() - 10.0).abs() < 1e-12, "{e:?}");
    assert!(
        (e.major.length() - 401f64.sqrt() / 2.0).abs() < 1e-12,
        "{e:?}"
    );
    // 1 in 10^6 off square: r tan t = 9e-6 for radius 9, within coincidence 1e-5: a circle,
    // and tilted.
    let nearly = plane(p(0.0, 0.0, 2.0), v(0.0, 1e-6, 1.0));
    let (_, square, tilted) =
        ellipse_of(meets(&nearly, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 9.0, &n));
    assert!(square && tilted);
}

#[test]
fn a_slight_tilt_is_no_circle_when_the_rim_leaves_the_plane() {
    // A radius-9 cylinder about z and a plane of slope 1 in 10^4: the semi-axes differ by about
    // 4.5e-8, but the circle of 9 square to z leaves the plane by up to 9e-4: no circle.
    let n = near(100.0);
    let slope = plane(p(0.0, 0.0, 2.0), v(0.0, 1e-4, 1.0));
    let (e, square, tilted) =
        ellipse_of(meets(&slope, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 9.0, &n));
    assert!(!square && tilted, "{e:?}");
    assert!(e.major.length() - 9.0 < 1e-7, "{e:?}");
    // A radius-1 bore tilted 1 in 4096: r tan t = 1/4096 is past coincidence.
    let bore = plane(p(0.0, 0.0, 2.0), v(0.0, 1.0, 4096.0));
    let (_, square, tilted) = ellipse_of(meets(&bore, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 1.0, &n));
    assert!(!square && tilted);
}

#[test]
fn a_square_cut_of_a_huge_radius_is_square() {
    // r = 1e155 (r^2 overflows): the plane z = 2 square to z meets it in the circle of r.
    let n = near(100.0);
    let floor = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0));
    let (e, square, tilted) =
        ellipse_of(meets(&floor, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 1e155, &n));
    assert!(square && !tilted, "{e:?}");
    assert!(e.major.is_finite() && e.minor.is_finite());
    assert_eq!(e.centre, p(0.0, 0.0, 2.0));
    // Slanted 1 in 20 at that radius: r tan t = 5e153, no circle.
    let skew = plane(p(0.0, 0.0, 2.0), v(0.0, 1.0, 20.0));
    let (_, square, tilted) =
        ellipse_of(meets(&skew, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 1e155, &n));
    assert!(!square && tilted);
}

#[test]
fn an_ellipse_its_quarters_cannot_place_is_refused() {
    // A unit circle about (2^54, 0, 0), read in a frame at the origin: 2^54 +- 1 rounds to
    // 2^54, so every end would have x = 2^54. In a frame centred on it, the unit circle.
    let far = fmath::powi(2.0, 54);
    let circle = Ellipse3 {
        centre: p(far, 0.0, 0.0),
        major: v(1.0, 0.0, 0.0),
        minor: v(0.0, 1.0, 0.0),
    };
    let at = |x: f64| frame(p(x, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    assert_eq!(
        ellipse_in_frame(&at(0.0), &circle).err(),
        Some(BodyqError::Refused(BodyqRefusal::FrameTooFar))
    );
    let q = ellipse_in_frame(&at(far), &circle).unwrap();
    assert_eq!(q[0].a, Point2::new(1.0, 0.0));
    assert_eq!(q[0].apex, Point2::new(1.0, 1.0));
    assert_eq!(q[0].b, Point2::new(0.0, 1.0));
    assert_eq!(q[2].a, Point2::new(-1.0, 0.0));
    assert_eq!(q[0].w, FRAC_1_SQRT_2);
}

#[test]
fn a_huge_radius_gives_finite_lines_along_the_axis() {
    let n = near(100.0);
    let rib = plane(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    for r in [1e155, 9.0] {
        let PlaneCylinder::Lines(lines) = meets(&rib, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), r, &n)
        else {
            panic!("no lines");
        };
        let mut ys: Vec<f64> = lines.iter().map(|l| l.point.y).collect();
        ys.sort_by(f64::total_cmp);
        assert_eq!(ys, vec![-r, r], "{lines:?}");
        assert!(
            lines
                .iter()
                .all(|l| l.point.is_finite() && l.point.x == 0.0)
        );
    }
}

#[test]
fn an_ellipse_far_from_the_origin_reads_as_the_same_quarters() {
    let far = fmath::powi(2.0, 53);
    let at = |x: f64| {
        let circle = Ellipse3 {
            centre: p(x, 0.0, 0.0),
            major: v(1.0, 0.0, 0.0),
            minor: v(0.0, 1.0, 0.0),
        };
        ellipse_in_frame(
            &frame(p(x, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
            &circle,
        )
        .unwrap()
    };
    let (home, far_off) = (at(0.0), at(far));
    assert_eq!(home, far_off);
    assert_eq!(far_off[0].a, Point2::new(1.0, 0.0));
    assert_eq!(far_off[0].b, Point2::new(0.0, 1.0));
    assert_eq!(far_off[0].apex, Point2::new(1.0, 1.0));
}

#[test]
fn a_distance_along_the_axis_too_large_to_represent_is_refused() {
    let n = near(100.0);
    let high = plane(p(0.0, 0.0, 1e308), v(0.0, 0.0, 1.0));
    let low = p(0.0, 0.0, -1e308);
    assert_eq!(
        along_axis_to_plane(&high, low, v(0.0, 0.0, 1.0), &n).err(),
        Some(BodyqError::Refused(BodyqRefusal::OutOfRange))
    );
    assert_eq!(
        along_axis_to_plane(&high, low, v(1.0, 0.0, 0.0), &n).unwrap(),
        None
    );
    assert_eq!(
        along_axis_to_plane(&high, p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), &n).unwrap(),
        Some(mm(1e308))
    );
}

#[test]
fn an_ellipse_whose_centre_would_miss_the_plane_is_refused() {
    // The plane z = 1 square to z, the axis through (0, 0, -1e16): the travel 1e16 + 1 rounds
    // to 1e16 and the centre would land 1 off the plane. Through the origin, or 1e6 below it,
    // the centre is (0, 0, 1) exactly, square.
    let n = near(100.0);
    let floor = plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0));
    assert_eq!(
        plane_meets_cylinder(&floor, p(0.0, 0.0, -1e16), v(0.0, 0.0, 1.0), mm(9.0), &n).err(),
        Some(BodyqError::Refused(BodyqRefusal::OutOfRange))
    );
    for z in [0.0, -1e6] {
        let (e, square, tilted) =
            ellipse_of(meets(&floor, p(0.0, 0.0, z), v(0.0, 0.0, 1.0), 9.0, &n));
        assert_eq!(e.centre, p(0.0, 0.0, 1.0));
        assert!(square && !tilted);
    }
}

#[test]
fn a_tilted_circle_is_bounded_whole_not_at_points_on_it() {
    // The unit circle about the origin in the frame x = (2, 1, 2) / 3, y = (-2, 2, 1) / 3
    // against z = 0: at most sqrt 5 / 3 off it, at 26.6 degrees, between the points at 0 and
    // 45 degrees (2 / 3 and sqrt 2 / 2 off). Eight points all lie within 0.72; the circle
    // does not.
    let floor = plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    let (x, y) = (
        v(2.0, 1.0, 2.0) * (1.0 / 3.0),
        v(-2.0, 2.0, 1.0) * (1.0 / 3.0),
    );
    let o = p(0.0, 0.0, 0.0);
    let off = circle_off_plane(&floor, o, x, y, mm(1.0)).unwrap().mm();
    let expected = 5f64.sqrt() / 3.0;
    assert!((off - expected).abs() < 1e-15, "{off} against {expected}");
    let h = FRAC_1_SQRT_2;
    let sampled = [
        (1.0, 0.0),
        (h, h),
        (0.0, 1.0),
        (-h, h),
        (-1.0, 0.0),
        (-h, -h),
        (0.0, -1.0),
        (h, -h),
    ]
    .iter()
    .map(|&(c, s)| (x * c + y * s).z.abs())
    .fold(0.0, f64::max);
    assert!((sampled - h).abs() < 1e-15, "{sampled}");
    let tight = Near::new(mm(0.72), mm(1.0)).unwrap();
    assert!(sampled <= 0.72 && off > 0.72);
    assert!(!circle_on_plane(&floor, o, x, y, mm(1.0), &tight).unwrap());
    let loose = Near::new(mm(0.75), mm(1.0)).unwrap();
    assert!(circle_on_plane(&floor, o, x, y, mm(1.0), &loose).unwrap());
    // The centre 0.01 off the plane adds 0.01; radius 9 scales the tilt's part.
    let off = circle_off_plane(&floor, p(5.0, -3.0, 0.01), x, y, mm(9.0))
        .unwrap()
        .mm();
    assert!((off - (0.01 + 3.0 * 5f64.sqrt())).abs() < 1e-13, "{off}");
}

#[test]
fn a_circle_in_the_plane_is_zero_off_it_and_bad_input_is_refused() {
    let (x, y) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let c = p(3.0, 4.0, 2.0);
    for out in [1.0, -1.0] {
        let half = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, out));
        assert_eq!(circle_off_plane(&half, c, x, y, mm(9.0)).unwrap().mm(), 0.0);
        assert!(circle_on_plane(&half, c, x, y, mm(9.0), &near(100.0)).unwrap());
    }
    let half = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0));
    for r in [f64::NAN, f64::INFINITY, -1.0] {
        assert!(circle_off_plane(&half, c, x, y, mm(r)).is_err(), "{r}");
    }
    assert_eq!(
        circle_off_plane(&half, c, x, x, mm(1.0)).err(),
        Some(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    let flat = plane(p(0.0, 0.0, 2.0), v(0.0, 0.0, 0.0));
    assert!(circle_off_plane(&flat, c, x, y, mm(1.0)).is_err());
}

#[test]
fn a_point_is_moved_onto_a_cylinder_whatever_point_of_the_axis_is_given() {
    for z in [0.0, -1e16] {
        let q = onto_cylinder(p(0.0, 0.0, z), v(0.0, 0.0, 1.0), mm(9.0), p(6.0, 8.0, 1.0)).unwrap();
        assert!((q - p(5.4, 7.2, 1.0)).length() < 1e-12, "{z}: {q:?}");
        assert_eq!(q.z, 1.0, "{z}: {q:?}");
    }
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

/// A tube of radii 8 and 10 on a plate, joined on its halfway radius 9 about (3, -4).
fn tube_circle() -> JointCircle {
    JointCircle {
        centre: Point2::new(3.0, -4.0),
        radius: mm(9.0),
        inner: mm(8.0),
        outer: mm(10.0),
    }
}

#[test]
fn a_tubes_joint_bands_are_exact_circles_of_the_walls_radii() {
    let b = circle_joint_bands(&tube_circle(), res()).unwrap();
    let close = |r: &Region, want: f64| (r.area() - want).abs() <= want * 1e-12;
    // Discs of 10, 9 and 8; the rim 8..9; the foot 8..10; outside 10..12; inside 6..8.
    assert!(close(&b.outer_disc, 100.0 * PI), "{b:?}");
    assert!(close(&b.joint_disc, 81.0 * PI), "{b:?}");
    assert!(close(&b.inner_disc, 64.0 * PI), "{b:?}");
    assert!(close(b.rim.as_ref().unwrap(), 17.0 * PI), "{b:?}");
    assert!(close(&b.foot, 36.0 * PI), "{b:?}");
    assert!(close(&b.outside, 44.0 * PI), "{b:?}");
    assert!(close(&b.inside, 28.0 * PI), "{b:?}");
    // Each a whole circle about the centre; holes clockwise.
    let Segment::Circle { centre, sense, .. } = b.outside.holes()[0].segments()[0] else {
        panic!("{b:?}")
    };
    assert_eq!((centre, sense), (Point2::new(3.0, -4.0), Sense::Reversed));
    // A bore narrower than the wall is thick: its whole disc is the band inside it.
    let narrow = JointCircle {
        centre: Point2::new(0.0, 0.0),
        radius: mm(2.0),
        inner: mm(1.0),
        outer: mm(3.0),
    };
    let b = circle_joint_bands(&narrow, res()).unwrap();
    assert!(b.inside.holes().is_empty() && close(&b.inside, PI), "{b:?}");
    // The joint on the inner radius: no rim.
    let flush = JointCircle {
        radius: mm(8.0),
        ..tube_circle()
    };
    assert_eq!(circle_joint_bands(&flush, res()).unwrap().rim, None);
}

#[test]
fn nonsense_joint_circles_are_refused() {
    let c = tube_circle();
    for bad in [
        JointCircle {
            radius: mm(f64::NAN),
            ..c
        },
        JointCircle {
            centre: Point2::new(f64::INFINITY, 0.0),
            ..c
        },
        JointCircle {
            inner: mm(0.0),
            ..c
        },
        JointCircle {
            radius: mm(11.0),
            ..c
        },
        JointCircle {
            inner: mm(10.0),
            radius: mm(10.0),
            ..c
        },
        JointCircle {
            outer: mm(1e308),
            radius: mm(1e308),
            ..c
        },
    ] {
        assert!(circle_joint_bands(&bad, res()).is_err(), "{bad:?}");
    }
}

/// The ring from 10 to `to` about the tube's centre.
fn ring_to(to: f64) -> Region {
    let c = tube_circle().centre;
    Region::new(
        vec![Segment::circle(c, to, Sense::Forward)],
        vec![vec![Segment::circle(c, 10.0, Sense::Reversed)]],
        res(),
    )
    .unwrap()
}

#[test]
fn a_band_is_covered_whole_in_part_or_not_at_all() {
    let n = near(100.0);
    let b = circle_joint_bands(&tube_circle(), res()).unwrap();
    // All of the ring outside the wall; half its width (10..11); nothing; a sliver of area
    // 5e-15 against coincidence 1e-5 (1e-10 of area) is nothing.
    let whole = band_coverage(core::slice::from_ref(&b.outside), &b.outside, &n).unwrap();
    assert_eq!(whole, Coverage::Whole);
    assert_eq!(
        band_coverage(&[ring_to(11.0)], &b.outside, &n).unwrap(),
        Coverage::Part
    );
    assert_eq!(band_coverage(&[], &b.outside, &n).unwrap(), Coverage::Clear);
    let pts = [
        Point2::new(0.0, 0.0),
        Point2::new(1e-7, 0.0),
        Point2::new(1e-7, 1e-7),
    ];
    let sliver = Region::new(
        (0..3)
            .map(|k| Segment::line(pts[k], pts[(k + 1) % 3]))
            .collect(),
        Vec::new(),
        res(),
    )
    .unwrap();
    assert_eq!(
        band_coverage(core::slice::from_ref(&sliver), &b.outside, &n).unwrap(),
        Coverage::Clear
    );
    // What is left filled over: the disc of 10 counts, the sliver does not.
    let left = area_left(core::slice::from_ref(&b.outer_disc), &n);
    assert!((left - 100.0 * PI).abs() < 1e-10, "{left}");
    assert_eq!(area_left(core::slice::from_ref(&sliver), &n), 0.0);
}

#[test]
fn a_band_is_whole_only_within_coincidence_times_its_perimeter() {
    // The ring 10..12, perimeter 44 pi. At coincidence 1e-6 the allowance is 44 pi 1e-6 (about
    // 1.382e-4). Covered to 12 - d, the sheet misses pi d (24 - d): d = 1.7e-6 misses about
    // 1.282e-4, whole; d = 2e-6 about 1.508e-4, part. At 1e-7, a tenth of both.
    let b = circle_joint_bands(&tube_circle(), res()).unwrap();
    for (tol, under, over) in [(1e-6, 1.7e-6, 2e-6), (1e-7, 1.7e-7, 2e-7)] {
        let n = Near::new(mm(tol), mm(100.0)).unwrap();
        assert_eq!(
            band_coverage(core::slice::from_ref(&b.outside), &b.outside, &n).unwrap(),
            Coverage::Whole
        );
        assert_eq!(
            band_coverage(&[ring_to(12.0 - under)], &b.outside, &n).unwrap(),
            Coverage::Whole
        );
        assert_eq!(
            band_coverage(&[ring_to(12.0 - over)], &b.outside, &n).unwrap(),
            Coverage::Part
        );
    }
}

/// A clockwise circle of `r` about `c`: a hole.
fn hole(c: Point2, r: f64) -> Vec<Segment> {
    vec![Segment::circle(c, r, Sense::Reversed)]
}

fn disc(c: Point2, r: f64, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(vec![Segment::circle(c, r, Sense::Forward)], holes, res()).unwrap()
}

/// The square of half side `half` about the origin.
fn square(half: f64, holes: Vec<Vec<Segment>>) -> Region {
    let pts = [
        Point2::new(-half, -half),
        Point2::new(half, -half),
        Point2::new(half, half),
        Point2::new(-half, half),
    ];
    let outer = (0..4)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % 4]))
        .collect();
    Region::new(outer, holes, res()).unwrap()
}

fn total(regions: &[Region]) -> f64 {
    regions.iter().map(Region::area).sum()
}

/// A tube of radii 8 and 10 about `c`, joined on its halfway radius 9.
fn tube(c: Point2) -> JointCircle {
    JointCircle {
        centre: c,
        ..tube_circle()
    }
}

/// [`join_on_circles`] at the pin's tests' tolerance, 1e-6.
fn join(
    shared: &[Region],
    filled: &[Region],
    filled_over: f64,
    circles: &[JointCircle],
) -> Result<CircleJoints, BodyqError> {
    let n = Near::new(mm(1e-6), mm(100.0)).unwrap();
    join_on_circles(
        shared,
        filled,
        filled_over,
        circles,
        res(),
        &n,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The pin's `a_plates_sheet_is_ended_on_the_circle_of_the_tube_it_carries`: a plate's sheet
/// 60 x 60 with the bore's hole (radius 8), 3600 - 64 pi, filled over the tube's foot (radii 8
/// to 10, 36 pi). Joined on radius 9: 3600 - 81 pi, one hole, the foot the joint's.
#[test]
fn a_plates_sheet_is_ended_on_the_circle_of_the_tube_it_carries() {
    let o = Point2::new(0.0, 0.0);
    let foot = disc(o, 10.0, vec![hole(o, 8.0)]);
    let plate = square(30.0, vec![hole(o, 8.0)]);
    let made = join(&[plate], &[foot], 36.0 * PI, &[tube(o)]).unwrap();
    assert_eq!(
        (made.joined.as_slice(), made.partial.as_slice()),
        (&[0][..], &[][..])
    );
    assert_eq!(made.shared.len(), 1, "{made:?}");
    assert_eq!(made.shared[0].holes().len(), 1, "{made:?}");
    let a = total(&made.shared);
    assert!((a - (3600.0 - 81.0 * PI)).abs() < 1e-9, "{a}");
    assert_eq!(made.filled_over, 0.0, "{made:?}");
    assert_eq!(made.basis, None);
}

/// The pin's `a_cups_floor_reaches_out_to_the_circle_and_keeps_its_own_holes`: a floor of
/// radius 18 (the bore) with a hole of radius 2 at (8, 0), in a wall of radii 18 and 20 joined
/// on 19. The floor gains the rim 18..19 and its hole stays open: 361 pi - 4 pi.
#[test]
fn a_cups_floor_reaches_out_to_the_circle_and_keeps_its_own_holes() {
    let o = Point2::new(0.0, 0.0);
    let floor = disc(o, 18.0, vec![hole(Point2::new(8.0, 0.0), 2.0)]);
    let wall = JointCircle {
        centre: o,
        radius: mm(19.0),
        inner: mm(18.0),
        outer: mm(20.0),
    };
    let made = join(&[floor], &[], 0.0, &[wall]).unwrap();
    assert_eq!(made.joined, vec![0], "{made:?}");
    let a = total(&made.shared);
    assert!((a - 357.0 * PI).abs() < 1e-9, "{a}");
    assert_eq!(made.shared[0].holes().len(), 1, "{made:?}");
}

/// The pin's `joining_one_cups_floor_keeps_the_other_floor_and_joins_it_too`: two floors of
/// radius 18 about (0, 0) and (100, 0), each in a wall of radii 18 and 20 joined on 19. Both
/// are kept and joined, each reaching out to 19: 361 pi each.
#[test]
fn joining_one_cups_floor_keeps_the_other_floor_and_joins_it_too() {
    let (a, b) = (Point2::new(0.0, 0.0), Point2::new(100.0, 0.0));
    let wall = |c: Point2| JointCircle {
        centre: c,
        radius: mm(19.0),
        inner: mm(18.0),
        outer: mm(20.0),
    };
    let floors = [disc(a, 18.0, vec![]), disc(b, 18.0, vec![])];
    let made = join(&floors, &[], 0.0, &[wall(a), wall(b)]).unwrap();
    assert_eq!(
        (made.joined.as_slice(), made.partial.as_slice()),
        (&[0, 1][..], &[][..]),
        "{made:?}"
    );
    assert_eq!(made.shared.len(), 2, "{made:?}");
    for r in &made.shared {
        let one = r.area();
        assert!((one - 361.0 * PI).abs() < 1e-9, "{one}");
    }
}

/// The pin's `a_tube_at_a_plates_edge_is_partial_and_the_sheet_keeps_its_edge`: the tube at
/// (19, 0), whose ring a wall thickness outside it (10 to 12) runs past the plate's edge
/// x = 30. Not joined: partial, the sheet as it was (3600 - 64 pi), the filled-over area as
/// given. A circle the sheet does not touch (at (100, 0)) is neither. Radii out of order are
/// refused.
#[test]
fn a_tube_at_a_plates_edge_is_partial_and_the_sheet_keeps_its_edge() {
    let c = Point2::new(19.0, 0.0);
    let plate = square(30.0, vec![hole(c, 8.0)]);
    let made = join(
        &[plate],
        &[],
        5.0,
        &[tube(c), tube(Point2::new(100.0, 0.0))],
    )
    .unwrap();
    assert_eq!((made.joined.len(), made.partial.as_slice()), (0, &[0][..]));
    let a = total(&made.shared);
    assert!((a - (3600.0 - 64.0 * PI)).abs() < 1e-9, "{a}");
    assert_eq!(made.filled_over, 5.0);
    let bad = JointCircle {
        inner: mm(12.0),
        ..tube(c)
    };
    assert!(join(&[square(30.0, vec![])], &[], 0.0, &[bad]).is_err());
}

/// A sheet whose tip runs 1.5 resolutions past the circle a wall thickness outside the tube. The
/// circle's stretch inside the tip is nowhere clear of the tip's sides, so what the sheet covers
/// there cannot be decided. Such a sheet is valid: the joint is not supported.
#[test]
fn a_joint_whose_boolean_is_undecided_is_not_supported() {
    let c = Point2::new(3.0, -4.0);
    let (out, across) = (Vec2::new(0.6, 0.8), Vec2::new(-0.8, 0.6));
    let past = 1.5 * res().zone().mm();
    let at = |r: f64, t: f64| c + out * r + across * t;
    let tip = 12.0 - past;
    let pts = [
        at(tip, 0.0),
        at(tip + 6.0, 3.0),
        at(tip + 10.0, 3.0),
        at(tip + 10.0, -3.0),
        at(tip + 6.0, -3.0),
    ];
    let outer = (0..5)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % 5]))
        .collect();
    let sheet = Region::new(outer, vec![], res()).unwrap();
    let e = join(&[sheet], &[], 0.0, &[tube(c)]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
    assert_eq!(
        e,
        BodyqError::Unsupported(BodyqUnsupported::Joint { circle: 0 })
    );
}

/// A plate with the tube's bore (radius 8) and a hole of radius 0.5 that touches the circle a wall
/// thickness outside the tube (radius 12) from inside, in three directions. What the plate covers
/// of the band beside the tube touches itself there. Along the axes the touch is exact and found as
/// one. In the slanted direction the hole's centre is rounded, and whether the two touch is not
/// decided. Neither is a fault of the sheet.
#[test]
fn a_joint_where_the_sheet_touches_itself_is_not_supported() {
    let c = Point2::new(3.0, -4.0);
    let pinched = BodyqUnsupported::JointPinched { circle: 0 };
    let undecided = BodyqUnsupported::Joint { circle: 0 };
    for (out, cause) in [
        ((1.0, 0.0), pinched),
        ((0.0, 1.0), pinched),
        ((0.6, 0.8), undecided),
    ] {
        let beside = c + Vec2::new(out.0, out.1) * 11.5;
        let plate = square(30.0, vec![hole(c, 8.0), hole(beside, 0.5)]);
        let e = join(&[plate], &[], 0.0, &[tube(c)]).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{out:?}: {e:?}");
        assert_eq!(e, BodyqError::Unsupported(cause), "{out:?}");
    }
}
