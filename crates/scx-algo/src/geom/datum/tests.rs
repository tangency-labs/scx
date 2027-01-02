// Written for solidcorex. Apache-2.0.
//! Tests of the free constructions, ported from the pin's `geom/datum/tests.rs`: each closed
//! form is a plane, line or point worked out by hand, and each refusal is its typed
//! [`DatumError`].

mod nearest;

use super::*;
use scx_base::hash::Rng;
use scx_num::fmath;
use scx_num::rational::Rational;
use scx_num::tol::MODEL_SIZE_ESTIMATE;

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

const X: Vec3 = Vec3::X;
const Y: Vec3 = Vec3::Y;
const Z: Vec3 = Vec3::Z;
const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// Asserts each component of `actual` is within `eps` of `expected`.
fn assert_close(actual: Vec3, expected: Vec3, eps: f64) {
    for (a, e) in actual.to_array().into_iter().zip(expected.to_array()) {
        assert!(
            (a - e).abs() <= eps,
            "{actual:?} is not {expected:?} within {eps:e}"
        );
    }
}

fn assert_at(actual: Point3, expected: Point3, eps: f64) {
    assert_close(actual.to_vec(), expected.to_vec(), eps);
}

/// Asserts a construction refused with `want`.
fn assert_refuses<T: fmt::Debug>(result: Result<T>, want: DatumError) {
    let err = result.expect_err("the construction should refuse");
    assert_eq!(err, want);
}

fn tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE))
}

fn tight() -> Tolerances {
    Tolerances {
        linear: Length::from_mm(1e-9),
        reach: Length::from_mm(1e4),
    }
}

fn plane_xy() -> Frame {
    plane_from_axes(ORIGIN, X, Y).expect("the XY plane")
}

#[test]
fn two_slanted_planes_meet_in_their_line() {
    let tol = tol();
    let a = plane_from_normal(p(10.0, 0.0, 0.0), v(1.0, 1.0, 0.0)).expect("x+y=10");
    let b = plane_from_normal(p(0.0, 0.0, 6.0), v(0.0, 1.0, 1.0)).expect("y+z=6");
    let l = planes_meet(&a, &b, &tol).expect("two slanted planes meet");
    let s = 3f64.sqrt();
    assert_close(*l.direction, v(1.0 / s, -1.0 / s, 1.0 / s), 1e-15);
    let on_line = off_line(l.origin, *l.direction, p(10.0, 0.0, 6.0)).expect("a distance");
    assert!(on_line < 1e-12, "(10,0,6) is {on_line:e} off the line");
    assert!(a.z().dot(l.origin - a.origin()).abs() < 1e-12);
    assert!(b.z().dot(l.origin - b.origin()).abs() < 1e-12);
}

#[test]
fn parallel_planes_refuse() {
    let tol = tol();
    let z20 = plane_from_normal(p(0.0, 0.0, 20.0), Z).expect("z=20");
    assert_refuses(
        planes_meet(&plane_xy(), &z20, &tol),
        DatumError::ParallelPlanes,
    );
}

#[test]
fn planes_a_little_apart_still_meet() {
    let tol = tol();
    let xy = plane_xy();
    // The plane through the origin with its normal turned 0.4 degrees about X.
    let turn = 0.4f64.to_radians();
    let tilted =
        plane_from_normal(ORIGIN, v(0.0, -fmath::sin(turn), fmath::cos(turn))).expect("tilted");
    let l = planes_meet(&xy, &tilted, &tol).expect("0.4 degrees apart still meet");
    assert_close(*l.direction, v(1.0, 0.0, 0.0), 1e-15);
    assert!(l.origin.z.abs() < 1e-12);
    // A turn of 1e-8 rad moves a point 50 mm away by 5e-7 mm, inside the linear tolerance.
    let sliver = plane_from_normal(ORIGIN, v(0.0, -1e-8, 1.0)).expect("sliver");
    assert_refuses(planes_meet(&xy, &sliver, &tol), DatumError::ParallelPlanes);
}

#[test]
fn extent_reads_the_box_and_the_reach() {
    let tol = tol();
    let box_extent = extent(&[ORIGIN, p(3.0, 4.0, 0.0)], &tol);
    assert!((box_extent - (5.0 + tol.reach.mm())).abs() < 1e-12);
    let none = extent(&[], &tol);
    assert!((none - (tol.linear.mm() + tol.reach.mm())).abs() < 1e-12);
}

#[test]
fn three_slanted_planes_meet_at_6_4_2() {
    let tol = tol();
    let a = plane_from_normal(p(10.0, 0.0, 0.0), v(1.0, 1.0, 0.0)).expect("x+y=10");
    let b = plane_from_normal(p(0.0, 0.0, 6.0), v(0.0, 1.0, 1.0)).expect("y+z=6");
    let c = plane_from_normal(p(8.0, 0.0, 0.0), v(1.0, 0.0, 1.0)).expect("x+z=8");
    let q = three_planes(&a, &b, &c, &tol).expect("three slanted planes meet");
    assert_at(q, p(6.0, 4.0, 2.0), 1e-12);
}

#[test]
fn three_planes_through_one_line_refuse() {
    let tol = tol();
    let xz = plane_from_normal(ORIGIN, Y).expect("XZ");
    let yz = plane_from_normal(ORIGIN, X).expect("YZ");
    let diag = plane_from_normal(ORIGIN, v(1.0, -1.0, 0.0)).expect("x=y");
    assert_refuses(
        three_planes(&xz, &yz, &diag, &tol),
        DatumError::ParallelLines,
    );
}

#[test]
fn three_planes_two_parallel_refuse() {
    let tol = tol();
    let z5 = plane_from_normal(p(0.0, 0.0, 5.0), Z).expect("z=5");
    let yz = plane_from_normal(ORIGIN, X).expect("YZ");
    assert_refuses(
        three_planes(&plane_xy(), &z5, &yz, &tol),
        DatumError::ParallelPlanes,
    );
}

#[test]
fn a_line_meets_a_plane() {
    let tol = tol();
    let axis = Line::new(ORIGIN, Z).expect("Z axis");
    let z7 = plane_from_normal(p(0.0, 0.0, 7.0), Z).expect("z=7");
    let q = line_meets_plane(&axis, &z7, &tol).expect("the axis meets z=7");
    assert_at(q, p(0.0, 0.0, 7.0), 1e-12);
}

#[test]
fn a_line_parallel_to_a_plane_refuses() {
    let tol = tol();
    let x_axis = Line::new(ORIGIN, X).expect("X axis");
    let y10 = plane_from_normal(p(0.0, 10.0, 0.0), Y).expect("y=10");
    assert_refuses(
        line_meets_plane(&x_axis, &y10, &tol),
        DatumError::LineParallelToPlane,
    );
}

#[test]
fn skew_lines_give_their_midpoint_and_gap() {
    let tol = tol();
    let x_axis = Line::new(ORIGIN, X).expect("X axis");
    let y_line = Line::new(p(0.0, 5.0, 3.0), Y).expect("the Y line");
    let (mid, gap) = lines_closest(&x_axis, &y_line, &tol).expect("skew lines");
    assert_at(mid, p(0.0, 0.0, 1.5), 1e-12);
    assert!((gap - 3.0).abs() < 1e-12);
}

#[test]
fn parallel_lines_refuse() {
    let tol = tol();
    let a = Line::new(ORIGIN, X).expect("X axis");
    let b = Line::new(p(0.0, 30.0, 0.0), X).expect("X line at y=30");
    assert_refuses(lines_closest(&a, &b, &tol), DatumError::ParallelLines);
}

#[test]
fn skew_edges_span_no_plane() {
    let tol = tol();
    let along_x = Line::new(ORIGIN, X).expect("along X");
    let along_y = Line::new(p(40.0, 0.0, 20.0), Y).expect("along Y");
    assert_refuses(
        plane_through_lines(&along_x, &along_y, &tol),
        DatumError::NotCoplanar,
    );
}

#[test]
fn two_edges_through_a_corner_give_their_plane() {
    let tol = tol();
    let along_x = Line::new(ORIGIN, X).expect("along X");
    let along_y = Line::new(ORIGIN, Y).expect("along Y");
    let q = plane_through_lines(&along_x, &along_y, &tol).expect("two edges through a corner");
    assert_close(*q.z(), Z, 1e-15);
    assert_close(*q.x(), X, 1e-15);
    assert_at(q.origin(), ORIGIN, 1e-12);
}

/// Parallel edges that are distinct lines span the plane through both (not in the pin's
/// tests: the branch of `plane_through_lines` for parallel edges).
#[test]
fn parallel_edges_span_their_plane_and_one_line_refuses() {
    let tol = tol();
    let a = Line::new(ORIGIN, X).expect("along X");
    let b = Line::new(p(5.0, 3.0, 0.0), X).expect("along X at y=3");
    let q = plane_through_lines(&a, &b, &tol).expect("parallel distinct edges");
    assert_close(*q.z(), Z, 1e-15);
    assert_close(*q.x(), X, 1e-15);
    let same = Line::new(p(9.0, 0.0, 0.0), -X).expect("the X axis again");
    assert_refuses(
        plane_through_lines(&a, &same, &tol),
        DatumError::CollinearPoints,
    );
}

#[test]
fn three_box_corners_give_their_plane() {
    let tol = tol();
    let q = plane_through_points(
        p(0.0, 0.0, 20.0),
        p(40.0, 0.0, 20.0),
        p(40.0, 30.0, 0.0),
        &tol,
    )
    .expect("three box corners");
    let s = 13f64.sqrt();
    assert_close(*q.z(), v(0.0, 2.0 / s, 3.0 / s), 1e-15);
    assert_close(*q.x(), X, 1e-15);
    assert_at(q.origin(), p(0.0, 0.0, 20.0), 1e-12);
    assert!(q.z().dot(p(0.0, 30.0, 0.0) - q.origin()).abs() < 1e-12);
}

#[test]
fn collinear_points_refuse() {
    let tol = tol();
    let a = p(0.0, 0.0, 0.0);
    let b = p(10.0, 10.0, 10.0);
    let c = p(20.0, 20.0, 20.0);
    assert_refuses(
        plane_through_points(a, b, c, &tol),
        DatumError::CollinearPoints,
    );
}

#[test]
fn coincident_points_refuse() {
    let tol = tol();
    let a = p(1.0, 2.0, 3.0);
    let c = p(4.0, 5.0, 6.0);
    assert_refuses(
        plane_through_points(a, a, c, &tol),
        DatumError::CoincidentPoints,
    );
    assert_refuses(
        line_through_points(a, a, &tol),
        DatumError::CoincidentPoints,
    );
    let l = line_through_points(a, c, &tol).expect("two points apart");
    assert_close(*l.direction, v(1.0, 1.0, 1.0) / 3f64.sqrt(), 1e-15);
}

#[test]
fn a_point_on_the_axis_refuses() {
    let tol = tol();
    let z_axis = Line::new(ORIGIN, Z).expect("Z axis");
    assert_refuses(
        plane_through_line_and_point(&z_axis, p(0.0, 0.0, 50.0), &tol),
        DatumError::PointOnAxis,
    );
    let q = plane_through_line_and_point(&z_axis, p(5.0, 0.0, 0.0), &tol).expect("off the axis");
    assert_close(*q.z(), Y, 1e-15);
}

#[test]
fn the_midplane_of_a_plane_with_itself_is_the_plane() {
    let tol = tol();
    let xy = plane_xy();
    let m = midplane(&xy, &xy, &tol).expect("a plane with itself");
    assert_at(m.origin(), ORIGIN, 1e-12);
    assert_close(*m.z(), Z, 1e-15);
    assert_close(*m.x(), X, 1e-15);
}

#[test]
fn the_midplane_of_parallel_planes_is_half_way() {
    let tol = tol();
    let z10 = plane_from_normal(p(0.0, 0.0, 10.0), Z).expect("z=10");
    let m = midplane(&plane_xy(), &z10, &tol).expect("parallel planes");
    assert_at(m.origin(), p(0.0, 0.0, 5.0), 1e-12);
    assert_close(*m.z(), Z, 1e-15);
    assert_close(*m.x(), X, 1e-15);
}

#[test]
fn the_midplane_of_meeting_planes_bisects() {
    let tol = tol();
    let xz = plane_from_normal(ORIGIN, Y).expect("XZ");
    let m = midplane(&plane_xy(), &xz, &tol).expect("meeting planes");
    let s = 2f64.sqrt();
    assert_close(*m.z(), v(0.0, -1.0 / s, 1.0 / s), 1e-15);
    assert!(
        (m.x().dot(X).abs() - 1.0).abs() < 1e-15,
        "x is {:?}, not along X",
        m.x()
    );
    assert!(m.z().dot(*m.x()).abs() < 1e-15);
}

#[test]
fn a_perpendicular_plane_through_a_diagonal() {
    let tol = tol();
    let diagonal = Line::new(ORIGIN, v(1.0, 1.0, 0.0)).expect("the diagonal");
    let q = plane_perpendicular_through_line(&plane_xy(), &diagonal, &tol).expect("square plane");
    let s = 2f64.sqrt();
    assert_close(*q.z(), v(1.0 / s, -1.0 / s, 0.0), 1e-15);
    assert_close(*q.x(), v(1.0 / s, 1.0 / s, 0.0), 1e-15);
}

#[test]
fn a_line_square_to_the_plane_refuses() {
    let tol = tol();
    let z_axis = Line::new(ORIGIN, Z).expect("Z axis");
    assert_refuses(
        plane_perpendicular_through_line(&plane_xy(), &z_axis, &tol),
        DatumError::LineSquareToPlane,
    );
}

/// The plane square to a line through a point (not in the pin's tests).
#[test]
fn a_plane_square_to_a_line() {
    let l = Line::new(ORIGIN, v(0.0, 3.0, 4.0)).expect("a line");
    let q = plane_square_to_line(&l, p(1.0, 2.0, 3.0)).expect("square to the line");
    assert_close(*q.z(), v(0.0, 0.6, 0.8), 1e-15);
    assert_at(q.origin(), p(1.0, 2.0, 3.0), 0.0);
    assert!(q.x().dot(*q.z()).abs() < 1e-15);
}

#[test]
fn xy_turned_30_degrees_about_x() {
    let turned = plane_at_angle(
        &plane_xy(),
        &Line::new(ORIGIN, X).expect("X"),
        core::f64::consts::FRAC_PI_6,
    )
    .expect("a turn about X");
    assert_close(*turned.z(), v(0.0, -0.5, 3f64.sqrt() / 2.0), 1e-15);
}

#[test]
fn xy_turned_about_its_own_normal_is_xy() {
    let turned =
        plane_at_angle(&plane_xy(), &Line::new(ORIGIN, Z).expect("Z"), 0.3).expect("about Z");
    assert_close(*turned.z(), Z, 1e-15);
}

#[test]
fn a_turn_is_about_the_world_axis() {
    let q = plane_new(ORIGIN, Y, X).expect("normal Y, x X");
    let turned = plane_at_angle(
        &q,
        &Line::new(ORIGIN, Z).expect("Z"),
        core::f64::consts::FRAC_PI_2,
    )
    .expect("a quarter turn about Z");
    assert_close(*turned.z(), v(-1.0, 0.0, 0.0), 1e-15);
    assert_close(*turned.x(), Y, 1e-15);
}

/// The origin turns about the axis line, not about the world origin (not in the pin's
/// tests).
#[test]
fn a_turn_moves_the_origin_about_the_axis_line() {
    let base = plane_new(p(2.0, 0.0, 0.0), Z, X).expect("z=0 at (2,0,0)");
    let axis = Line::new(p(1.0, 0.0, 0.0), Z).expect("the line x=1 along Z");
    let turned = plane_at_angle(&base, &axis, core::f64::consts::FRAC_PI_2).expect("a turn");
    assert_at(turned.origin(), p(1.0, 1.0, 0.0), 1e-15);
    assert_refuses(
        plane_at_angle(&base, &axis, f64::NAN),
        DatumError::NotFinite,
    );
}

#[test]
fn constructors_make_unit_frames() {
    let q = plane_new(ORIGIN, v(0.0, 0.0, 2.0), v(3.0, 0.0, 1.0)).expect("a frame");
    assert_close(*q.z(), Z, 1e-15);
    assert_close(*q.x(), X, 1e-15);
    let along = plane_new(ORIGIN, Z, v(0.0, 0.0, 4.0));
    assert_refuses(along, DatumError::NoDirection);
    assert_refuses(Line::new(ORIGIN, Vec3::ZERO), DatumError::NoDirection);
    let from_axes = plane_from_axes(ORIGIN, X, -Z).expect("X and -Z");
    assert_close(*from_axes.z(), Y, 1e-15);
    // y is normal × x
    assert_close(*from_axes.y(), -Z, 1e-15);
}

// ---- parallel directions, whose cross product is only rounding ----------------------------

/// A random vector with coordinates in -1..1.
fn random(rng: &mut Rng) -> Vec3 {
    Vec3::from_array([0; 3].map(|_| rng.next_signed_unit()))
}

/// A random vector and its multiple by 0.5 to 3 or -0.5 to -3, each coordinate rounded.
fn parallel_pair(rng: &mut Rng) -> (Vec3, Vec3) {
    let a = random(rng);
    let s = 0.5 + 2.5 * rng.next_f64();
    let s = if rng.next_signed_unit() < 0.0 { -s } else { s };
    (a, a * s)
}

/// Tolerances so fine that only the rounding can make two directions parallel.
fn finest() -> Tolerances {
    Tolerances {
        linear: Length::from_mm(1e-30),
        reach: Length::from_mm(1.0),
    }
}

#[test]
fn parallel_axes_give_no_plane_at_any_length() {
    let x = v(-0.9999999909667587, 0.6255813452226344, 0.7823057971862561);
    let y = v(-1.9519687249295676, 1.2211152318045777, 1.527036463232754);
    assert_refuses(plane_from_axes(ORIGIN, x, y), DatumError::NoDirection);
    assert_refuses(plane_new(ORIGIN, x, y), DatumError::NoDirection);

    let mut rng = Rng::new(0xda70);
    for _ in 0..20_000 {
        let (a, b) = parallel_pair(&mut rng);
        for (s, t) in [(1.0, 1.0), (1e-300, 1e300), (5e307, 1e-290)] {
            // each scale rounds the coordinates again, so the multiple is made last
            let (long, short) = (a * s, a * t);
            for (a, b) in [(a, b), (long, long * 0.7), (short, short * 0.7)] {
                assert_refuses(plane_from_axes(ORIGIN, a, b), DatumError::NoDirection);
                assert_refuses(plane_new(ORIGIN, a, b), DatumError::NoDirection);
            }
        }
    }
}

#[test]
fn axes_of_any_length_and_a_small_angle_give_their_plane() {
    for (x, y) in [
        (v(1e-300, 0.0, 0.0), v(0.0, 1e-300, 0.0)),
        (v(5e-324, 0.0, 0.0), v(0.0, 5e-324, 0.0)),
        (v(1e308, 0.0, 0.0), v(0.0, 1e308, 0.0)),
        (v(1e308, 0.0, 0.0), v(0.0, 1e-300, 0.0)),
        // a product of these coordinates has no rounding, however small the angle is
        (X, v(1.0, 1e-300, 0.0)),
        (X, v(1e10, 1e-10, 0.0)),
        (X, v(1.0, 5e-324, 0.0)),
        (X, v(1e308, 1e-20, 0.0)),
        (v(1e308, 0.0, 0.0), v(1e308, 1e-160, 0.0)),
        (v(5e-324, 0.0, 0.0), v(1e308, 5e-324, 0.0)),
    ] {
        for y in [y, v(-y.x, y.y, 0.0)] {
            let f = plane_from_axes(ORIGIN, x, y).expect("two axes");
            assert_eq!((*f.x(), *f.z()), (X, Z), "{x:?} {y:?}");
            let f = plane_new(ORIGIN, x, y).expect("a normal and an axis");
            assert_eq!((*f.x(), *f.z()), (Y, X), "{x:?} {y:?}");
            // the other way round, where the tilt is in the vector that is made unit
            let along = *unit_or_no_direction(y).expect("an axis");
            let f = plane_from_axes(ORIGIN, y, x).expect("two axes");
            assert_eq!((*f.x(), *f.z()), (along, -Z), "{x:?} {y:?}");
            let f = plane_new(ORIGIN, y, x).expect("a normal and an axis");
            assert_eq!((*f.y(), *f.z()), (-Z, along), "{x:?} {y:?}");
        }
    }
    // the products of these coordinates are past the range of `f64`
    let (x, y) = (v(1e308, 1e308, 0.0), v(-1.7e308, 1.7e308, 1.7e308));
    let f = plane_from_axes(ORIGIN, x, y).expect("two long axes");
    assert_close(*f.z(), v(1.0, -1.0, 2.0) / 6f64.sqrt(), 1e-15);
    let f = plane_new(ORIGIN, x, y).expect("a long normal and a long axis");
    assert_close(*f.x(), v(-1.0, 1.0, 1.0) / 3f64.sqrt(), 1e-15);
}

/// Two axes with a small coordinate each, below every `f64` once the axis is made unit: the
/// numbers as given say which leans further, along any two axes and with either sign.
#[test]
fn axes_whose_tilt_a_unit_vector_loses_give_their_plane() {
    // `k` of the tilt along `i` and `j`, and a third coordinate as long as the first or none
    let axis = |i: usize, j: usize, long: [f64; 2], k: f64| {
        Vec3::from_array([0, 1, 2].map(|at| {
            if at == i {
                long[0] * 1e308
            } else if at == j {
                k * 1e-20
            } else {
                long[1] * 1e308
            }
        }))
    };
    for (i, j) in [(0, 1), (1, 0), (1, 2), (2, 1), (2, 0), (0, 2)] {
        for long in [[1.0, 0.0], [-1.0, 0.0], [1.0, 1.0], [1.0, -0.5]] {
            for (k, l) in [(2.0, 1.0), (-2.0, -1.0), (1.0, -1.0)] {
                let (a, b) = (axis(i, j, long, k), axis(i, j, long, l));
                assert_refuses(plane_from_axes(ORIGIN, a, a), DatumError::NoDirection);
                assert_refuses(plane_new(ORIGIN, a, a), DatumError::NoDirection);
                let (want, _) = exact_cross(a, b).expect("two axes");
                for (a, b, want) in [(a, b, want), (b, a, -want), (a, -b, -want)] {
                    let f = plane_from_axes(ORIGIN, a, b).expect("two axes");
                    assert_close(*f.z(), want, 1e-15);
                    let f = plane_new(ORIGIN, a, b).expect("a normal and an axis");
                    assert_close(*f.y(), want, 1e-15);
                }
            }
        }
    }
    let (a, b) = (v(1e308, 2e-20, 0.0), v(1e308, 1e-20, 0.0));
    for (a, b, up) in [(a, b, -Z), (b, a, Z)] {
        assert_eq!(*plane_from_axes(ORIGIN, a, b).expect("two axes").z(), up);
        assert_eq!(*plane_new(ORIGIN, a, b).expect("two axes").y(), up);
        // three points hold them, and a line only the unit vector, which lost the tilt
        let (p, q) = (a.to_point(), b.to_point());
        let f = plane_through_points(ORIGIN, p, q, &finest());
        assert_eq!(f.map(|f| *f.z()), Ok(up));
        let l = Line::new(ORIGIN, a).expect("a line");
        assert_refuses(
            plane_through_line_and_point(&l, q, &finest()),
            DatumError::PointOnAxis,
        );
    }
}

/// Two directions a few units in the last place apart, neither a rounded multiple of the other:
/// the numbers as given say on which side the second lies, also where the unit vectors do not.
#[test]
fn axes_that_are_no_rounded_multiple_give_their_plane() {
    for k in 1..=8 {
        let y = v(1.0, 1.0 + f64::from(k) * f64::EPSILON, 0.0);
        for (s, t) in [(1.0, 1.0), (-1.0, 1.0), (1e300, 1e-300), (1.0, -3.0)] {
            let (a, b) = (v(1.0, 1.0, 0.0) * s, y * t);
            let up = if s * t < 0.0 { -Z } else { Z };
            // times 1e300, 1e-300 or 3 each of the two rounds again, and not to a multiple
            // from 4 units on
            if k < 4 && t.abs() != 1.0 {
                continue;
            }
            for (a, b, up) in [(a, b, up), (b, a, -up)] {
                let f = plane_from_axes(ORIGIN, a, b).expect("two axes");
                assert_eq!(*f.z(), up, "{a:?} {b:?}");
                let f = plane_new(ORIGIN, a, b).expect("a normal and an axis");
                assert_close(*f.y(), up, 1e-15);
                let points = [ORIGIN, (a * 1e9).to_point(), (b * 1e9).to_point()];
                if s.abs() == 1.0 && k >= 4 {
                    let [o, a, b] = points;
                    let f = plane_through_points(o, a, b, &finest()).expect("three points");
                    assert_eq!(*f.z(), up, "{a:?} {b:?}");
                }
            }
        }
    }
}

/// Two skew lines a unit apart whose tilt `f64` cannot tell, over a reach where it carries one
/// 44 tolerances off a plane through the other: not parallel, and no plane holds both.
#[test]
fn a_tilt_that_rounding_hides_makes_no_lines_parallel() {
    let tol = Tolerances {
        linear: Length::from_mm(1e-5),
        reach: Length::from_mm(1e12),
    };
    let tilted = v(1.0, 1.0 + 4.0 * f64::EPSILON, 0.0);
    for s in [1.0, -1.0] {
        let l = Line::new(ORIGIN, v(1.0, 1.0, 0.0)).expect("a line");
        let m = Line::new(p(0.0, 0.0, 1.0), tilted * s).expect("a line");
        let a = plane_from_normal(l.origin, *l.direction).expect("a plane");
        let b = plane_from_normal(m.origin, *m.direction).expect("a plane");
        for (l, m, a, b) in [(&l, &m, &a, &b), (&m, &l, &b, &a)] {
            assert_refuses(plane_through_lines(l, m, &tol), DatumError::ParallelLines);
            assert_refuses(lines_closest(l, m, &tol), DatumError::ParallelLines);
            assert_refuses(planes_meet(a, b, &tol), DatumError::ParallelPlanes);
            // the bisector needs no line: as far from both planes, on the right side of each
            let half = midplane(a, b, &tol).expect("a bisector");
            let [from_a, from_b] = [a, b].map(|q| (half.origin() - q.origin()).dot(*q.z()));
            assert!((from_a + s * from_b).abs() < 1e-15, "{from_a:e} {from_b:e}");
            let bisector = (*a.z() + *b.z() * s) * 0.5;
            assert_close(*half.z(), bisector, 2e-16);
            // over a metre the tilt is far within the tolerance
            let near = Tolerances {
                reach: Length::from_mm(1e3),
                ..tol
            };
            plane_through_lines(l, m, &near).expect("parallel lines");
            midplane(a, b, &near).expect("parallel planes");
        }
    }
}

/// The unit direction of `a × b` and the sine of the angle between them, from the exact product;
/// `None` when it is zero.
fn exact_cross(a: Vec3, b: Vec3) -> Option<(Vec3, f64)> {
    let [a_exact, b_exact] =
        [a, b].map(|w| w.map(|c| Rational::from_f64(c).expect("a finite number")));
    let minor = |p: &Rational, q: &Rational, r: &Rational, s: &Rational| {
        let (pq, rs) = (p.try_mul(q), r.try_mul(s));
        let minor = pq.expect("a product").try_sub(&rs.expect("a product"));
        minor.expect("a difference").to_f64_approx()
    };
    let (p, q) = (&a_exact, &b_exact);
    let cross = Vec3::new(
        minor(&p.y, &q.z, &p.z, &q.y),
        minor(&p.z, &q.x, &p.x, &q.z),
        minor(&p.x, &q.y, &p.y, &q.x),
    );
    let (length, unit) = cross.length_and_unit()?;
    Some((*unit, length / (a.length() * b.length())))
}

/// What [`plane_from_axes`] states: it refuses no sine above that of a rounded multiple, and the
/// normal (or the x axis of [`plane_new`]) is that of the axes as given, to 1e-6 at any angle.
#[test]
fn a_small_angle_gives_the_plane_of_the_axes_as_given() {
    let mut rng = Rng::new(0xda71);
    let (mut taken, mut refused) = (0, 0);
    for i in 0..30_000 {
        let a = random(&mut rng);
        let off = random(&mut rng) * fmath::powi(10.0, -(i % 17));
        let b = a * (0.5 + 2.5 * rng.next_f64()) + off;
        let Some((want, sine)) = exact_cross(a, b) else {
            continue;
        };
        // the last roundings of the unit axes come on top; at a small sine the product is exact
        let error = if sine < 1e-12 {
            0.0
        } else {
            (6.5e-16 / sine).min(1e-6)
        } + 1e-15;
        match (plane_from_axes(ORIGIN, a, b), plane_new(ORIGIN, a, b)) {
            (Ok(axes), Ok(normal)) => {
                taken += 1;
                let z = *axes.z();
                assert!(want.cross(z).length() <= error, "{a:?} {b:?}: {sine:e}");
                // x of `plane_new` is `want × a`, so its y, `a × x`, is `want`
                let y = *normal.y();
                assert!(want.cross(y).length() <= error, "{a:?} {b:?}: {sine:e}");
                assert!(want.dot(z) > 0.0 && want.dot(y) > 0.0, "{a:?} {b:?}");
            }
            (axes, normal) => {
                refused += 1;
                assert_refuses(axes, DatumError::NoDirection);
                assert_refuses(normal, DatumError::NoDirection);
                assert!(sine <= f64::EPSILON / 2.0, "{a:?} {b:?}: {sine:e}");
            }
        }
    }
    assert!(taken > 25_000 && refused > 100, "{taken} {refused}");
}

/// Where the tolerance over the extent is finer than the rounding of a direction, directions
/// that were parallel before it are refused by each construction that takes their cross product.
#[test]
fn directions_that_rounding_parts_are_refused_at_the_finest_tolerance() {
    let tol = finest();
    let mut rng = Rng::new(0xda72);
    for _ in 0..5_000 {
        let (a, b) = parallel_pair(&mut rng);
        let at = random(&mut rng).to_point();
        let (l, m) = (
            Line::new(ORIGIN, a).expect("a line"),
            Line::new(at, b).expect("a line"),
        );
        let (p, q) = (
            plane_from_normal(ORIGIN, a).expect("a plane"),
            plane_from_normal(at, b).expect("a plane"),
        );
        assert_refuses(planes_meet(&p, &q, &tol), DatumError::ParallelPlanes);
        assert_refuses(three_planes(&p, &q, &p, &tol), DatumError::ParallelPlanes);
        assert_refuses(lines_closest(&l, &m, &tol), DatumError::ParallelLines);
        assert_refuses(
            plane_perpendicular_through_line(&p, &m, &tol),
            DatumError::LineSquareToPlane,
        );
        // a bisector there is for any two planes
        let half = midplane(&p, &q, &tol).expect("two planes have a bisector");
        assert_close(*half.z(), *p.z(), 1e-15);
        let mid = at.to_vec().dot(*p.z()) * 0.5;
        assert!((half.origin().to_vec().dot(*p.z()) - mid).abs() < 1e-14);
        // the tolerance does not call the lines parallel unless they are so to the bit
        let both = plane_through_lines(&l, &m, &tol);
        if l.direction.cross(*m.direction) == Vec3::ZERO {
            let both = both.expect("two parallel lines");
            assert!(both.z().dot(at.to_vec()).abs() < 1e-14, "{a:?} {at:?}");
        } else {
            assert_refuses(both, DatumError::ParallelLines);
        }
    }
}

#[test]
fn points_on_one_line_are_collinear_at_the_finest_tolerance() {
    let tol = finest();
    let mut rng = Rng::new(0xda73);
    for _ in 0..5_000 {
        let (a, b) = parallel_pair(&mut rng);
        let l = Line::new(ORIGIN, a).expect("a line");
        let on = Line::new(b.to_point(), a).expect("a line");
        assert_refuses(
            plane_through_points(ORIGIN, a.to_point(), b.to_point(), &tol),
            DatumError::CollinearPoints,
        );
        assert_refuses(
            plane_through_line_and_point(&l, b.to_point(), &tol),
            DatumError::PointOnAxis,
        );
        assert_refuses(
            plane_through_lines(&l, &on, &tol),
            DatumError::CollinearPoints,
        );
    }
}

#[test]
fn a_straight_path_turns_in_no_plane_at_the_finest_tolerance() {
    let tol = finest();
    let mut rng = Rng::new(0xda74);
    for _ in 0..2_000 {
        let a = random(&mut rng);
        let directions = path_directions(|_| Some(a * (0.5 + rng.next_f64())));
        assert_refuses(
            plane_along_path(ORIGIN, X, &[], &directions, &tol),
            DatumError::NoDirection,
        );
        // a path that turns about `a`, where it runs along `a`
        let u = *a.any_perp();
        let w = a.cross(u) / a.length();
        let round = path_directions(|s| Some(u * (1.0 - s) + w * s));
        let axis = round
            .iter()
            .zip(round.iter().skip(1))
            .fold(Vec3::ZERO, |sum, (p, q)| sum + p.cross(**q));
        assert_refuses(
            plane_along_path(ORIGIN, axis * 0.7, &[], &round, &tol),
            DatumError::LineSquareToPlane,
        );
    }
}

/// A straight part before a small turn, sampled many times, does not hide the turn.
#[test]
fn a_long_straight_part_does_not_hide_a_small_turn() {
    let [a, b] = [1.0, 1.0 + 2e-14].map(|y| v(1.0, y, 0.0).normalized().expect("a direction"));
    let plane = |straight: usize| {
        let mut directions = vec![a; straight];
        directions.push(b);
        plane_along_path(ORIGIN, *a, &[], &directions, &finest()).expect("a turn")
    };
    assert_eq!(plane(32), plane(1));
}

#[test]
fn centroid_of_two_points() {
    let c = centroid(&[ORIGIN, p(2.0, 4.0, 6.0)]).expect("two points");
    assert_at(c, p(1.0, 2.0, 3.0), 1e-12);
    assert_refuses(centroid(&[ORIGIN]), DatumError::TooFewPoints);
}

#[test]
fn nearest_point_ties_to_the_lowest_index() {
    let points = [p(1.0, 0.0, 0.0), p(-1.0, 0.0, 0.0), p(0.0, 5.0, 0.0)];
    let (index, distance) = nearest_point(&points, ORIGIN).expect("three points");
    assert_eq!(index, 0);
    assert!((distance - 1.0).abs() < 1e-15);
    assert_refuses(nearest_point(&[], ORIGIN), DatumError::NoPoints);
}

#[test]
fn a_non_finite_coordinate_is_refused() {
    let tol = tol();
    assert_refuses(
        line_through_points(p(f64::NAN, 0.0, 0.0), p(1.0, 0.0, 0.0), &tol),
        DatumError::NotFinite,
    );
    assert_eq!(DatumError::NotFinite.kind(), ErrorKind::Refused);
    assert_eq!(
        DatumError::ArcLengthNotSolved.kind(),
        ErrorKind::Unsupported
    );
}

/// The pin's `error/datum.rs` tests: each datum refusal has its kind. A
/// reference along the axis and a point behind a cone's apex have no datum (refused); an
/// arc length that does not solve is a valid input scx cannot certify (unsupported, where the
/// pin called all three degenerate). Every cause has its own stable name.
#[test]
fn each_datum_refusal_reads_back_with_its_kind_and_name() {
    for e in [
        DatumError::ReferenceAlongAxis,
        DatumError::BehindApex,
        DatumError::ParallelPlanes,
    ] {
        assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    }
    assert_eq!(
        DatumError::PastEnd { fraction: 1.5 }.kind(),
        ErrorKind::Refused
    );
    assert_eq!(DatumError::NotStraight.kind(), ErrorKind::Refused);
    let all = [
        DatumError::ParallelPlanes,
        DatumError::ParallelLines,
        DatumError::LineParallelToPlane,
        DatumError::LineSquareToPlane,
        DatumError::CoincidentPoints,
        DatumError::CollinearPoints,
        DatumError::PointOnAxis,
        DatumError::NotCoplanar,
        DatumError::NotStraight,
        DatumError::NotCircular,
        DatumError::NoAxis,
        DatumError::NoCentre,
        DatumError::NotAnalytic,
        DatumError::PastEnd { fraction: 2.0 },
        DatumError::ReferenceAlongAxis,
        DatumError::BehindApex,
        DatumError::LengthBelowFloor {
            asked: 1e-9,
            floor: 1e-6,
        },
        DatumError::LengthNotEnclosed { asked: 1e-9 },
        DatumError::ArcLengthNotSolved,
        DatumError::NoDirection,
        DatumError::NoPoints,
        DatumError::ChainNotConnected { after: 1 },
        DatumError::NoPieces,
        DatumError::NotFinite,
        DatumError::TooFewPoints,
    ];
    let mut names: Vec<&str> = all.iter().map(DatumError::name).collect();
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), all.len());
    assert!(all.iter().all(|e| !e.to_string().is_empty()));
}

/// Three planes through the origin whose normals pass every tilt decision (no pair parallel,
/// the third not parallel to the first two's line) while their determinant is 7e-13: below
/// the kernel's `EFF_ZERO`, which a second decision in `intersect_three_planes` would refuse.
#[test]
fn three_planes_with_a_small_determinant_meet_in_the_origin() {
    let tol = tol();
    let a = plane_from_normal(ORIGIN, Z).expect("a");
    let b = plane_from_normal(ORIGIN, v(fmath::sin(1e-6), 0.0, fmath::cos(1e-6))).expect("b");
    let c = plane_from_normal(ORIGIN, v(1.0, 1e-6, 1.0)).expect("c");
    let q = three_planes(&a, &b, &c, &tol).expect("the planes meet in a point");
    assert_at(q, ORIGIN, 1e-12);
}

/// Tilts whose sine times the extent exceeds the linear tolerance are decided by the
/// tolerance alone: the kernel's own `EFF_ZERO_SQ` and `1e-12` cuts must not refuse them
/// again.
#[test]
fn planes_meet_where_the_tolerance_says_they_meet() {
    let tol = tight();
    let a = plane_xy();
    let b = plane_from_normal(ORIGIN, v(0.0, -5e-13, 1.0)).expect("b");
    let l = planes_meet(&a, &b, &tol).expect("a tilt of 5e-13 over 1e4 is past 1e-9");
    assert_close(*l.direction, X, 1e-12);
    assert_at(l.origin, ORIGIN, 1e-12);
}

/// Planes `5e-5` apart in angle and 300 from the origin: their line and their corner with a
/// third plane are on them to a few roundings. Cramer's rule was `1.5e-10` off.
#[test]
fn almost_parallel_planes_meet_on_both() {
    let tol = tight();
    let a = plane_from_normal(p(300.1, 200.3, 100.7), v(1.0, 2.0, 2.0)).expect("a");
    let b = plane_from_normal(p(300.6, 200.05, 100.7), v(1.0001, 1.9999, 2.0)).expect("b");
    let c = plane_from_normal(p(299.8, 200.0, 101.1), v(-0.4, 0.1, 1.3)).expect("c");
    let line = planes_meet(&a, &b, &tol).expect("the planes meet in a line");
    let corner = three_planes(&a, &b, &c, &tol).expect("the planes meet in a point");
    for (q, planes) in [(line.origin, &[a, b][..]), (corner, &[a, b, c][..])] {
        for f in planes {
            let off = f.z().dot(q - f.origin()).abs();
            let size = q.to_vec().length() + f.origin().to_vec().length();
            assert!(
                off <= 4.0 * f64::EPSILON * size,
                "{q:?} is {off:e} off {f:?}"
            );
        }
    }
}

#[test]
fn a_line_meets_a_plane_at_a_grazing_angle() {
    let tol = tight();
    let plane = plane_from_normal(p(0.0, 0.0, 1.0), Z).expect("z=1");
    let line = Line::new(ORIGIN, v(1.0, 0.0, 5e-13)).expect("a grazing line");
    let q = line_meets_plane(&line, &plane, &tol).expect("5e-13 over 1e4 is past 1e-9");
    assert!((q.z - 1.0).abs() < 1e-9, "{q:?}");
    assert!((q.x / 2e12 - 1.0).abs() < 1e-9, "{q:?}");
}

#[test]
fn a_plane_through_points_closer_than_the_kernels_zero_is_accepted() {
    let tol = tight();
    let q = plane_through_points(ORIGIN, p(2e-9, 0.0, 0.0), p(0.0, 2e-9, 0.0), &tol)
        .expect("points 2e-9 apart are past a tolerance of 1e-9");
    assert_close(*q.z(), Z, 1e-15);
    assert_close(*q.x(), X, 1e-15);
}

/// Two planes 10 apart with normals 1e-3 apart (same side) meet far away; the bisector
/// between them is the one that tends to the parallel midplane: here at x = 0 it is at
/// `z = 10 cos / (1 + cos)`, just under 5.
#[test]
fn the_midplane_of_nearly_parallel_planes_is_between_them() {
    let tol = tol();
    let theta = 1e-3f64;
    let b = plane_from_normal(
        p(0.0, 0.0, 10.0),
        v(fmath::sin(theta), 0.0, fmath::cos(theta)),
    )
    .expect("b");
    let m = midplane(&plane_xy(), &b, &tol).expect("the planes meet far away");
    let (o, n) = (m.origin(), *m.z());
    let z = o.z + n.x * o.x / n.z;
    let want = 10.0 * fmath::cos(theta) / (1.0 + fmath::cos(theta));
    assert!((z - want).abs() < 1e-7, "{z} is not {want}");
    assert!(n.z > 0.0 && n.x > 0.0, "{n:?}");
}

/// Planes whose normals face each other keep SolidCraft's rule: the normal is `na - nb`.
#[test]
fn the_midplane_of_facing_planes_is_na_minus_nb() {
    let tol = tol();
    let theta = 1e-3f64;
    let b = plane_from_normal(
        p(0.0, 0.0, 10.0),
        v(fmath::sin(theta), 0.0, -fmath::cos(theta)),
    )
    .expect("b");
    let m = midplane(&plane_xy(), &b, &tol).expect("the planes meet far away");
    let want = *(Z - *b.z()).normalized().expect("a direction");
    assert_close(*m.z(), want, 1e-15);
}

#[test]
fn a_plane_through_a_point_keeps_its_base_frame() {
    // a tilted base: normal (0, 0.6, 0.8), x along X, origin (1,2,3); through (4,5,6) the
    // origin moves (p - o) . n = 0.6 * 3 + 0.8 * 3 = 4.2 along the normal, to (1, 4.52, 6.36)
    let base = plane_new(p(1.0, 2.0, 3.0), v(0.0, 0.6, 0.8), v(1.0, 0.0, 0.0)).expect("base");
    let q = plane_through_point(&base, p(4.0, 5.0, 6.0)).expect("through a point");
    // the unitised normal, then the dot, the product and the sum on coordinates up to 6
    let rounding = gamma(12) * 6.0;
    assert!(
        (q.origin() - p(1.0, 4.52, 6.36)).length() <= rounding,
        "{:?}",
        q.origin()
    );
    assert_eq!((q.z(), q.x()), (base.z(), base.x()));
    assert_refuses(
        plane_through_point(&base, p(f64::NAN, 0.0, 0.0)),
        DatumError::NotFinite,
    );
}

/// Onto a line (the pin's `math` test): the top plane brought onto a line 30 degrees above it
/// through (1, 2, 3) along (0, cos 30, sin 30) tilts 30 degrees about X (its x axis stays) and
/// holds the line; onto a line it lies parallel to it only moves, its axes kept; a line square
/// to it, or within [`PLANE_ONTO_LINE_SQUARE_SIN`] of square, and numbers not finite are
/// refused.
#[test]
fn a_plane_brought_onto_a_line_tilts_the_least_and_holds_it() {
    let near = |a: Vec3, b: Vec3| (a - b).length() < 1e-12;
    let (c, s) = (
        fmath::cos(30f64.to_radians()),
        fmath::sin(30f64.to_radians()),
    );
    let (at, dir) = (p(1.0, 2.0, 3.0), v(0.0, c, s));
    let dir_unit = unit_or_no_direction(dir).expect("a direction");
    let top = Frame::WORLD;
    let f = plane_onto_line(&top, at, dir_unit).expect("a plane");
    let n = *f.z();
    assert!(near(*f.x(), X), "{:?}", f.x());
    assert!(near(*f.y(), dir), "{:?}", f.y());
    assert!((n.dot(Z) - c).abs() < 1e-12 && n.dot(dir).abs() < 1e-12);
    assert!((at - f.origin()).dot(n).abs() < 1e-12);
    assert!((at + dir * 7.0 - f.origin()).dot(n).abs() < 1e-12);

    let f = plane_onto_line(&top, p(0.0, 3.0, 2.0), unit_or_no_direction(X).expect("x"))
        .expect("a plane");
    assert_eq!((*f.x(), *f.y()), (X, Y));
    assert!(
        near(f.origin().to_vec(), v(0.0, 0.0, 2.0)),
        "{:?}",
        f.origin()
    );

    let tilt = 1e-8;
    let steep = v(0.0, tilt, (1.0 - tilt * tilt).sqrt());
    for d in [Z, -Z, steep] {
        let d = unit_or_no_direction(d).expect("a direction");
        assert_refuses(plane_onto_line(&top, at, d), DatumError::LineSquareToPlane);
    }
    assert_refuses(
        plane_onto_line(
            &top,
            p(f64::NAN, 0.0, 0.0),
            unit_or_no_direction(X).expect("x"),
        ),
        DatumError::NotFinite,
    );
}

// ---- a plane along a path (the pin's #26950 tests) ---------------------------------------

/// [`plane_along_path`] on the directions [`path_directions`] reads from `direction_at`.
fn along(
    origin: Point3,
    tangent: Vec3,
    walls: &[Vec3],
    direction_at: impl FnMut(f64) -> Option<Vec3>,
) -> Result<Frame> {
    plane_along_path(
        origin,
        tangent,
        walls,
        &path_directions(direction_at),
        &tol(),
    )
}

/// The direction `s` of the way round the unit circle in XY from (1, 0, 0): anticlockwise
/// about +Z, or clockwise.
fn round(s: f64, anticlockwise: bool) -> Vec3 {
    let (sin, cos) = fmath::sin_cos(core::f64::consts::TAU * s);
    if anticlockwise {
        v(-sin, cos, 0.0)
    } else {
        v(-sin, -cos, 0.0)
    }
}

#[test]
fn a_plane_along_a_circle_faces_out_whichever_way_round() {
    let ccw = along(p(1.0, 0.0, 0.0), Y, &[], |s| Some(round(s, true))).expect("anticlockwise");
    assert_close(*ccw.z(), X, 1e-12);
    assert_close(*ccw.x(), Y, 1e-12);
    let cw = along(p(1.0, 0.0, 0.0), -Y, &[], |s| Some(round(s, false))).expect("clockwise");
    assert_close(*cw.z(), X, 1e-12);
    assert_close(*cw.x(), -Y, 1e-12);
    // A quarter of the way round, at (0, 1, 0), running along -X.
    let quarter =
        along(p(0.0, 1.0, 0.0), -X, &[], |s| Some(round(s, true))).expect("a quarter round");
    assert_close(*quarter.z(), Y, 1e-12);
    assert_at(quarter.origin(), p(0.0, 1.0, 0.0), 0.0);
}

#[test]
fn a_plane_along_an_s_stands_square_to_the_plane_it_bends_in() {
    // y = sin 2πx for x from 0 to 1 bends one way and then the other as much: at its middle
    // (an inflection) the plane holds the tangent and stands square to XY.
    let tau = core::f64::consts::TAU;
    let tangent = v(1.0, -tau, 0.0);
    let f = along(p(0.5, 0.0, 0.0), tangent, &[], |s| {
        Some(v(1.0, tau * fmath::cos(tau * s), 0.0))
    })
    .expect("an S has a plane");
    let n = *f.z();
    assert!(n.z.abs() < 1e-12 && n.dot(tangent).abs() < 1e-12, "{f:?}");
}

#[test]
fn a_straight_path_has_no_plane_to_lie_in() {
    assert_refuses(along(ORIGIN, X, &[], |_| Some(X)), DatumError::NoDirection);
    assert_refuses(
        along(p(1.0, 0.0, 0.0), Vec3::ZERO, &[], |s| Some(round(s, true))),
        DatumError::NoDirection,
    );
    // A path with no direction anywhere reads none, and turns in no plane either.
    assert!(path_directions(|_| None).is_empty());
    assert_refuses(along(ORIGIN, X, &[], |_| None), DatumError::NoDirection);
    // A direction of no length is left out like none.
    assert!(path_directions(|_| Some(Vec3::ZERO)).is_empty());
}

#[test]
fn a_tangent_square_to_the_paths_plane_is_refused() {
    assert_refuses(
        along(p(1.0, 0.0, 0.0), Z, &[], |s| Some(round(s, true))),
        DatumError::LineSquareToPlane,
    );
}

#[test]
fn a_plane_along_a_path_refuses_a_coordinate_not_finite() {
    assert_refuses(
        along(p(f64::NAN, 0.0, 0.0), Y, &[], |s| Some(round(s, true))),
        DatumError::NotFinite,
    );
    assert_refuses(
        along(p(1.0, 0.0, 0.0), v(0.0, f64::INFINITY, 0.0), &[], |s| {
            Some(round(s, true))
        }),
        DatumError::NotFinite,
    );
}

#[test]
fn a_plane_along_a_holes_rim_faces_out_of_the_material() {
    // The circle as a hole's rim: the hole's wall faces in, towards the axis (-X at
    // (1, 0, 0)), so the plane against it faces in too. A face more than 60° from the plane's
    // normal (the part's top face, Z, or one 70° off) does not decide, nor does one not
    // finite.
    let hole = along(p(1.0, 0.0, 0.0), Y, &[Z, -X, v(f64::NAN, 0.0, 0.0)], |s| {
        Some(round(s, true))
    })
    .expect("a hole's rim");
    assert_close(*hole.z(), -X, 1e-12);
    let (s70, c70) = fmath::sin_cos(70f64.to_radians());
    let steep = along(p(1.0, 0.0, 0.0), Y, &[v(-c70, 0.0, s70)], |s| {
        Some(round(s, true))
    })
    .expect("a face far off");
    assert_close(*steep.z(), X, 1e-12);
    // Of two walls within 60°, the nearer to the normal decides: 50° out against 10° in.
    let (s50, c50) = fmath::sin_cos(50f64.to_radians());
    let (s10, c10) = fmath::sin_cos(10f64.to_radians());
    let two = along(
        p(1.0, 0.0, 0.0),
        Y,
        &[v(c50, 0.0, s50), v(-c10, 0.0, s10)],
        |s| Some(round(s, true)),
    )
    .expect("two walls");
    assert_close(*two.z(), -X, 1e-12);
}

/// The direction `s` of the way round a stadium (a 100 × 2 slot: straight sides along X at
/// y = ±1, half circles of radius 1 at x = ±50) from (-50, -1, 0), anticlockwise about +Z, by
/// length.
fn stadium(s: f64) -> Vec3 {
    let pi = core::f64::consts::PI;
    let l = s.clamp(0.0, 1.0) * (200.0 + 2.0 * pi);
    let arc = |a: f64| {
        let (sin, cos) = fmath::sin_cos(a);
        v(-sin, cos, 0.0)
    };
    if l < 100.0 {
        X
    } else if l < 100.0 + pi {
        arc(l - 100.0 - pi / 2.0)
    } else if l < 200.0 + pi {
        -X
    } else {
        arc(l - 200.0 - pi + pi / 2.0)
    }
}

#[test]
fn a_plane_along_a_slot_faces_out_though_an_end_turns_within_one_step() {
    // Each half circle (π long of 200 + 2π) turns half a turn within one of the first even
    // steps, which reads no way round until the step is halved.
    let ccw = along(p(0.0, -1.0, 0.0), X, &[], |s| Some(stadium(s))).expect("anticlockwise");
    assert_close(*ccw.z(), -Y, 1e-12);
    let cw = along(p(0.0, -1.0, 0.0), -X, &[], |s| Some(-stadium(1.0 - s))).expect("clockwise");
    assert_close(*cw.z(), -Y, 1e-12);
    // The halving stops at the read cap: never more than PATH_READS_MAX directions.
    assert!(path_directions(|s| Some(stadium(s))).len() <= PATH_READS_MAX);
}

#[test]
fn plane_nearest_points_matches_three_point_plane_exactly() {
    let tol = tol();
    let a = p(1.0, 2.0, 3.0);
    let b = p(5.0, 2.0, 3.0);
    let c = p(2.0, 6.0, 3.0);
    let exact = plane_through_points(a, b, c, &tol).expect("three points");
    let fitted = plane_nearest_points(&[a, b, c], &tol).expect("three-point fit");
    assert_eq!(fitted.frame, exact);
    assert_eq!(fitted.rms, 0.0);
    assert_eq!(fitted.largest, 0.0);

    assert_refuses(
        plane_nearest_points(&[a, a, c], &tol),
        DatumError::CoincidentPoints,
    );
    assert_refuses(
        plane_nearest_points(&[a, b, p(9.0, 2.0, 3.0)], &tol),
        DatumError::CollinearPoints,
    );
}

#[test]
fn plane_nearest_points_fits_noisy_points_and_reports_rms_and_largest() {
    let tol = tol();
    // Four corners of a 10 mm square with alternating ±0.1 mm Z noise.
    let square = [
        p(0.0, 0.0, 0.1),
        p(10.0, 0.0, -0.1),
        p(10.0, 10.0, 0.1),
        p(0.0, 10.0, -0.1),
    ];
    let fitted = plane_nearest_points(&square, &tol).expect("noisy square");
    assert_at(fitted.frame.origin(), p(5.0, 5.0, 0.0), 1e-12);
    assert_close(*fitted.frame.z(), Z, 1e-12);
    assert_close(*fitted.frame.x(), X, 1e-12);
    assert!((fitted.rms - 0.1).abs() < 1e-12, "rms={}", fitted.rms);
    assert!(
        (fitted.largest - 0.1).abs() < 1e-12,
        "largest={}",
        fitted.largest
    );

    // Adding the centroid on the plane lowers rms below largest.
    let with_center = [square[0], square[1], square[2], square[3], p(5.0, 5.0, 0.0)];
    let five = plane_nearest_points(&with_center, &tol).expect("five points");
    let want_rms = sqrt(4.0 * 0.01 / 5.0);
    assert_at(five.frame.origin(), p(5.0, 5.0, 0.0), 1e-12);
    assert_close(*five.frame.z(), Z, 1e-12);
    assert!(
        (five.largest - 0.1).abs() < 1e-12,
        "largest={}",
        five.largest
    );
    assert!(
        (five.rms - want_rms).abs() < 1e-12,
        "rms={} vs {want_rms}",
        five.rms
    );
    assert!(five.rms < five.largest);
}

#[test]
fn plane_nearest_points_skips_point_directly_above_first_and_tracks_winding() {
    let tol = tol();
    // Second point sits directly above the first (zero in-plane separation), so X must pick
    // the third point instead.
    let pts = [
        p(0.0, 0.0, 0.05),
        p(0.0, 0.0, -0.05),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
    ];
    let ccw = plane_nearest_points(&pts, &tol).expect("ccw");
    assert_close(*ccw.frame.z(), Z, 1e-12);
    assert_close(*ccw.frame.x(), X, 1e-12);

    // Mirroring Y reverses the winding, flipping the normal while keeping the same deviations.
    let cw_pts = pts.map(|q| p(q.x, -q.y, q.z));
    let cw = plane_nearest_points(&cw_pts, &tol).expect("cw");
    assert_close(*cw.frame.z(), -Z, 1e-12);
    assert_close(*cw.frame.x(), X, 1e-12);
    assert!((cw.rms - ccw.rms).abs() < 1e-12);
    assert!((cw.largest - ccw.largest).abs() < 1e-12);
}

#[test]
fn plane_nearest_points_frame_transforms_rigidly_under_rotation_and_translation() {
    use scx_num::math::Affine;

    let tol = tol();
    let base = [
        p(0.0, 0.0, 0.08),
        p(12.0, 0.0, -0.06),
        p(11.0, 9.0, 0.09),
        p(1.0, 8.0, -0.07),
        p(6.0, 4.0, -0.04),
    ];
    let expected = plane_nearest_points(&base, &tol).expect("base fit");

    for step in 0..24 {
        let angle = core::f64::consts::TAU * f64::from(step) / 24.0;
        let rx = Affine::rotation(ORIGIN, X, angle).expect("rx");
        let rz = Affine::rotation(ORIGIN, Z, 0.7 * angle + 0.3).expect("rz");
        let shift = Affine::translation(Vec3::new(15.0, -22.0, 7.5));
        let motion = shift * rz * rx;

        let moved = base.map(|q| motion.apply(q));
        let got = plane_nearest_points(&moved, &tol).expect("moved fit");

        assert_at(
            got.frame.origin(),
            motion.apply(expected.frame.origin()),
            1e-9,
        );
        assert_close(*got.frame.x(), motion.apply_vec(*expected.frame.x()), 1e-9);
        assert_close(*got.frame.y(), motion.apply_vec(*expected.frame.y()), 1e-9);
        assert_close(*got.frame.z(), motion.apply_vec(*expected.frame.z()), 1e-9);
        assert!((got.rms - expected.rms).abs() < 1e-9);
        assert!((got.largest - expected.largest).abs() < 1e-9);
    }
}

#[test]
fn plane_nearest_points_refuses_too_few_collinear_and_non_finite_inputs() {
    let tol = tol();
    assert_refuses(plane_nearest_points(&[], &tol), DatumError::TooFewPoints);
    assert_refuses(
        plane_nearest_points(&[ORIGIN], &tol),
        DatumError::TooFewPoints,
    );
    assert_refuses(
        plane_nearest_points(&[ORIGIN, p(1.0, 0.0, 0.0)], &tol),
        DatumError::TooFewPoints,
    );
    assert_refuses(
        plane_nearest_points(
            &[
                p(0.0, 0.0, 0.0),
                p(1.0, 2.0, 3.0),
                p(2.0, 4.0, 6.0),
                p(3.0, 6.0, 9.0),
            ],
            &tol,
        ),
        DatumError::CollinearPoints,
    );
    assert_refuses(
        plane_nearest_points(&[ORIGIN; 4], &tol),
        DatumError::CollinearPoints,
    );
    assert_refuses(
        plane_nearest_points(
            &[
                ORIGIN,
                p(1.0, 0.0, 0.0),
                p(0.0, 1.0, 0.0),
                p(f64::NAN, 1.0, 0.0),
            ],
            &tol,
        ),
        DatumError::NotFinite,
    );
    let bad_tol = Tolerances {
        linear: Length::from_mm(-1.0),
        reach: tol.reach,
    };
    let nan_tol = Tolerances {
        linear: Length::from_mm(f64::NAN),
        reach: tol.reach,
    };
    let tri = [ORIGIN, p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)];
    let quad = [ORIGIN, p(1.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(0.0, 1.0, 0.0)];
    for bad in [&bad_tol, &nan_tol] {
        assert_refuses(plane_nearest_points(&tri, bad), DatumError::NotFinite);
        assert_refuses(plane_nearest_points(&quad, bad), DatumError::NotFinite);
    }
}

#[test]
fn plane_nearest_points_handles_tiny_extents_accurately() {
    let tol = tight();
    let want_n = Vec3::new(-1.0, -1.0, 1.0)
        .normalized()
        .expect("unit")
        .as_vec();
    for s in [1e-6, 1e-5] {
        let pts = [
            p(0.0, 0.0, 0.0),
            p(s, 0.0, s),
            p(s, s, 2.0 * s),
            p(0.0, s, s),
        ];
        let fitted = plane_nearest_points(&pts, &tol).expect("tiny coplanar quad");
        assert_close(*fitted.frame.z(), want_n, 1e-12);
        assert!(fitted.rms < 1e-15, "s={s}: rms={}", fitted.rms);
        assert!(fitted.largest < 1e-15, "s={s}: largest={}", fitted.largest);
    }
}

#[test]
fn plane_nearest_points_resolves_tied_eigenvalues_rigidly() {
    use scx_num::math::Affine;

    let tol = tight();

    // 3-fold eigenvalue tie: regular tetrahedron (all three scatter eigenvalues equal 4).
    let tetra = [
        p(1.0, 1.0, 1.0),
        p(1.0, -1.0, -1.0),
        p(-1.0, 1.0, -1.0),
        p(-1.0, -1.0, 1.0),
    ];
    let base_tetra = plane_nearest_points(&tetra, &tol).expect("tetrahedron");
    assert!((base_tetra.rms - 1.0).abs() < 1e-12);
    // Cyclic coordinate permutation (x, y, z) -> (z, x, y), an exact proper rotation.
    let perm = Affine::from_axes(Y, Z, X, ORIGIN);
    let perm_pts = tetra.map(|q| perm.apply(q));
    let perm_fit = plane_nearest_points(&perm_pts, &tol).expect("permuted tetrahedron");
    assert_at(
        perm_fit.frame.origin(),
        perm.apply(base_tetra.frame.origin()),
        1e-12,
    );
    assert_close(
        *perm_fit.frame.x(),
        perm.apply_vec(*base_tetra.frame.x()),
        1e-12,
    );
    assert_close(
        *perm_fit.frame.y(),
        perm.apply_vec(*base_tetra.frame.y()),
        1e-12,
    );
    assert_close(
        *perm_fit.frame.z(),
        perm.apply_vec(*base_tetra.frame.z()),
        1e-12,
    );

    // 2-fold eigenvalue tie: elongated square prism (λ0 = λ1 = 8 < λ2 = 200).
    let prism = [
        p(1.0, 1.0, -5.0),
        p(-1.0, 1.0, -5.0),
        p(-1.0, -1.0, -5.0),
        p(1.0, -1.0, -5.0),
        p(1.0, 1.0, 5.0),
        p(-1.0, 1.0, 5.0),
        p(-1.0, -1.0, 5.0),
        p(1.0, -1.0, 5.0),
    ];
    let base_prism = plane_nearest_points(&prism, &tol).expect("prism");
    assert!((base_prism.rms - 1.0).abs() < 1e-12);

    for step in 0..24 {
        let angle = core::f64::consts::TAU * f64::from(step) / 24.0;
        let rx = Affine::rotation(ORIGIN, X, angle).expect("rx");
        let rz = Affine::rotation(ORIGIN, Z, 0.7 * angle + 0.3).expect("rz");
        let shift = Affine::translation(Vec3::new(-4.0, 9.0, 2.5));
        let motion = shift * rz * rx;

        for (pts, base) in [(&tetra[..], base_tetra), (&prism[..], base_prism)] {
            let moved: Vec<Point3> = pts.iter().map(|&q| motion.apply(q)).collect();
            let got = plane_nearest_points(&moved, &tol).expect("moved symmetric fit");
            assert_at(got.frame.origin(), motion.apply(base.frame.origin()), 1e-9);
            assert_close(*got.frame.x(), motion.apply_vec(*base.frame.x()), 1e-9);
            assert_close(*got.frame.y(), motion.apply_vec(*base.frame.y()), 1e-9);
            assert_close(*got.frame.z(), motion.apply_vec(*base.frame.z()), 1e-9);
            assert!((got.rms - base.rms).abs() < 1e-9);
            assert!((got.largest - base.largest).abs() < 1e-9);
        }
    }
}

#[test]
fn plane_nearest_points_handles_extreme_scales_without_overflow_or_underflow() {
    let tol = tight();
    let big = [
        p(1e155, 0.0, 0.0),
        p(-1e155, 0.0, 0.0),
        p(0.0, 1e155, 0.0),
        p(0.0, -1e155, 0.0),
    ];
    let fitted_big = plane_nearest_points(&big, &tol).expect("1e155 coplanar points");
    assert_close(*fitted_big.frame.z(), -Z, 1e-12);
    assert_eq!(fitted_big.rms, 0.0);
    assert_eq!(fitted_big.largest, 0.0);

    let zero_tol = Tolerances {
        linear: Length::from_mm(0.0),
        reach: tol.reach,
    };
    let tiny = [
        p(1e-170, 0.0, 0.0),
        p(-1e-170, 0.0, 0.0),
        p(0.0, 1e-170, 0.0),
        p(0.0, -1e-170, 0.0),
    ];
    let fitted_tiny = plane_nearest_points(&tiny, &zero_tol).expect("1e-170 coplanar points");
    assert_close(*fitted_tiny.frame.z(), -Z, 1e-12);
    assert_eq!(fitted_tiny.rms, 0.0);
    assert_eq!(fitted_tiny.largest, 0.0);
}

#[test]
fn plane_nearest_points_preserves_unique_minor_normal_on_slender_clouds() {
    use scx_num::math::Affine;

    let tol = tight();
    let slender = [
        p(1000.0, 0.01, 0.005),
        p(-1000.0, 0.01, -0.005),
        p(1000.0, -0.01, -0.005),
        p(-1000.0, -0.01, 0.005),
    ];
    let base = plane_nearest_points(&slender, &tol).expect("slender cloud");
    assert_close(*base.frame.z(), Z, 1e-12);
    assert!((base.rms - 0.005).abs() < 1e-12, "rms={}", base.rms);
    assert!(
        (base.largest - 0.005).abs() < 1e-12,
        "largest={}",
        base.largest
    );

    // Check rotated slender clouds keep the same unique least-squares normal and RMS.
    for step in 0..12 {
        let angle = core::f64::consts::TAU * f64::from(step) / 12.0;
        let rx = Affine::rotation(ORIGIN, X, angle).expect("rx");
        let rz = Affine::rotation(ORIGIN, Z, 0.6 * angle + 0.2).expect("rz");
        let motion = rz * rx;
        let moved = slender.map(|q| motion.apply(q));
        let got = plane_nearest_points(&moved, &tol).expect("rotated slender cloud");
        assert_close(*got.frame.z(), motion.apply_vec(*base.frame.z()), 1e-5);
        assert!(
            (got.rms - 0.005).abs() < 1e-9,
            "step={step} rms={}",
            got.rms
        );
    }
}

#[test]
fn plane_nearest_points_collinearity_is_equivariant_for_isotropic_clouds() {
    use scx_num::math::Affine;

    let tol = Tolerances {
        linear: Length::from_mm(2.9),
        reach: Length::from_mm(100.0),
    };
    let octa = [
        p(3.0, 0.0, 0.0),
        p(-3.0, 0.0, 0.0),
        p(0.0, 3.0, 0.0),
        p(0.0, -3.0, 0.0),
        p(0.0, 0.0, 3.0),
        p(0.0, 0.0, -3.0),
        ORIGIN,
        ORIGIN,
    ];
    let base = plane_nearest_points(&octa, &tol).expect("isotropic octahedron");
    let diag = Vec3::new(1.0, 1.0, 1.0).normalized().expect("unit");
    let half_turn = Affine::rotation(ORIGIN, *diag, core::f64::consts::PI).expect("half turn");
    let turned = octa.map(|q| half_turn.apply(q));
    let got = plane_nearest_points(&turned, &tol).expect("rotated isotropic octahedron");
    assert_close(*got.frame.z(), half_turn.apply_vec(*base.frame.z()), 1e-12);
    assert_close(*got.frame.x(), half_turn.apply_vec(*base.frame.x()), 1e-12);
}
