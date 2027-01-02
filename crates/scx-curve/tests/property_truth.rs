// Written for solidcorex. Apache-2.0.
//! Curve properties (research 88, curve port slice 5): the zeros of each property and the
//! extremes of each measure on lines, circles, ellipses and NURBS curves, against closed
//! forms. Ported from the pin's property tests where it had them (a straight spline's
//! projected maximum, the projected maximum being a maximum); the rest are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line, Measure, Property, PropertyError, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn xy() -> Frame {
    Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn circle(r: f64) -> Curve {
    Curve::Circle(Circle::new(xy(), Length::from_mm(r), Sense::Forward).unwrap())
}

fn ellipse(a: f64, b: f64) -> Curve {
    Curve::Ellipse(
        Ellipse::new(xy(), Length::from_mm(a), Length::from_mm(b), Sense::Forward).unwrap(),
    )
}

fn line(o: Point3, d: Vec3) -> Curve {
    Curve::Line(Line::new(o, d).unwrap())
}

/// The planar S-shaped cubic through (0,0), (1,1), (2,-1), (3,0): symmetric about its
/// middle, where it inflects.
fn s_cubic() -> Curve {
    let n = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    Curve::Nurbs(Arc::new(n))
}

fn zeros(c: &Curve, over: Extent1d, prop: Property, tol: f64) -> Vec<Zero> {
    c.property_zeros(over, prop, tol, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap()
}

/// The parameters of the answers, each a proved zero.
fn at(zs: &[Zero]) -> Vec<f64> {
    zs.iter()
        .map(|z| match z {
            Zero::At(t) => *t,
            other => panic!("not a proved zero: {other:?} in {zs:?}"),
        })
        .collect()
}

fn close(got: &[f64], want: &[f64], tol: f64) {
    assert_eq!(got.len(), want.len(), "{got:?} against {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= tol, "{got:?} against {want:?}");
    }
}

#[test]
fn a_circle_crosses_a_plane_twice() {
    let plane = Property::Plane {
        origin: p(0.5, 0.0, 0.0),
        normal: UnitVec3::X,
    };
    let zs = zeros(&circle(1.0), ext(0.0, TAU), plane, 1e-9);
    close(&at(&zs), &[FRAC_PI_3, TAU - FRAC_PI_3], 1e-14);
}

#[test]
fn a_plane_touching_a_circle_is_a_short_stretch_within_the_tolerance() {
    // x = 1 touches the unit circle at t = 0: 1 - cos t is within 1e-10 for |t| up to about
    // sqrt(2e-10).
    let plane = Property::Plane {
        origin: p(1.0, 0.0, 0.0),
        normal: UnitVec3::X,
    };
    let zs = zeros(&circle(1.0), ext(-1.0, 1.0), plane, 1e-10);
    assert_eq!(zs.len(), 1, "{zs:?}");
    let Zero::Along(e) = zs[0] else {
        panic!("{zs:?}")
    };
    let reach = (2e-10_f64).sqrt();
    assert!(
        e.min() < 0.0 && e.max() > 0.0 && e.min() >= -reach && e.max() <= reach,
        "{e:?}"
    );
}

#[test]
fn a_line_in_a_plane_lies_along_it_and_one_across_crosses_once() {
    let plane = Property::Plane {
        origin: p(0.0, 0.0, 2.0),
        normal: UnitVec3::Z,
    };
    let along = line(p(0.0, 0.0, 2.0), Vec3::new(1.0, 1.0, 0.0));
    let zs = zeros(&along, ext(-3.0, 5.0), plane, 1e-9);
    assert_eq!(zs, vec![Zero::Along(ext(-3.0, 5.0))]);
    let across = line(p(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 1.0));
    let zs = zeros(&across, ext(-3.0, 5.0), plane, 1e-9);
    // the point at t is the origin plus t times the direction
    close(&at(&zs), &[2.0], 1e-14);
}

/// A straight degree-2 span in the plane `x = 55` but for rounding (its height falls from
/// 5.7e-14 to 0 along it, so its slope never holds 0) lies along the plane: within the
/// tolerance comes before monotone, which read it as one crossing at its start (from the
/// surface area's extrusion-and-plane case).
#[test]
fn a_span_in_a_plane_but_for_rounding_lies_along_it() {
    let n = NurbsCurve::new(
        KnotVector::new(2, vec![2.0, 2.0, 2.0, 3.0, 3.0, 3.0]).unwrap(),
        vec![
            [55.000_000_000_000_06, 9.999_999_999_999_998, 9.5],
            [55.000_000_000_000_01, 20.0, 9.5],
            [55.0, 30.0, 9.5],
        ],
        None,
    )
    .unwrap();
    let plane = Property::Plane {
        origin: p(55.0, 10.0, 5.0),
        normal: UnitVec3::X,
    };
    let zs = zeros(
        &Curve::Nurbs(Arc::new(n)),
        ext(2.0, 3.0),
        plane,
        9.999_999e-6,
    );
    assert_eq!(zs, vec![Zero::Along(ext(2.0, 3.0))]);
}

/// Within the tolerance before monotone does not turn a steep crossing into a stretch:
/// a circle crossing a plane, and a line crossing it at a slant, at a coarse tolerance,
/// still cross at proved points (the pieces near a crossing are monotone and wider than
/// the tolerance across).
#[test]
fn a_steep_crossing_at_a_coarse_tolerance_stays_a_point() {
    let plane = Property::Plane {
        origin: p(0.5, 0.0, 0.0),
        normal: UnitVec3::X,
    };
    for tol in [1e-3, 1e-6, 1e-9] {
        let zs = zeros(&circle(1.0), ext(0.0, TAU), plane, tol);
        close(&at(&zs), &[FRAC_PI_3, TAU - FRAC_PI_3], 1e-14);
        let slant = line(p(0.0, 0.0, 0.0), Vec3::new(1.0, 1e-2, 0.0));
        let zs = zeros(&slant, ext(-3.0, 5.0), plane, tol);
        close(&at(&zs), &[0.5], 1e-14);
    }
}

#[test]
fn a_circles_extremes_along_an_axis_are_where_its_tangent_is_square_to_it() {
    let zs = zeros(
        &circle(2.0),
        ext(-1.0, 5.0),
        Property::Across(UnitVec3::X),
        1e-12,
    );
    close(&at(&zs), &[0.0, PI], 1e-14);
    let zs = zeros(
        &circle(2.0),
        ext(-1.0, 5.0),
        Property::Along(UnitVec3::X),
        1e-9,
    );
    close(&at(&zs), &[FRAC_PI_2, 3.0 * FRAC_PI_2], 1e-9);
}

#[test]
fn an_ellipses_feet_from_its_centre_are_its_vertices() {
    let zs = zeros(
        &ellipse(2.0, 1.0),
        ext(0.0, TAU),
        Property::Foot(p(0.0, 0.0, 0.0)),
        1e-12,
    );
    close(&at(&zs), &[0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2], 1e-13);
    // and from a point off the major axis's line, the distance from that line turns at the
    // same four places
    let line_foot = Property::LineFoot {
        at: p(5.0, 0.0, 0.0),
        dir: UnitVec3::X,
    };
    let zs = zeros(&ellipse(2.0, 1.0), ext(0.0, TAU), line_foot, 1e-12);
    close(&at(&zs), &[0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2], 1e-13);
}

#[test]
fn a_line_meets_a_sphere_and_a_cylinder_at_their_radius() {
    let l = line(p(-5.0, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let sphere = Property::Sphere {
        center: p(0.0, 0.0, 0.0),
        radius: 1.0,
    };
    let half = (1.0_f64 - 0.25).sqrt();
    close(
        &at(&zeros(&l, ext(0.0, 10.0), sphere, 1e-12)),
        &[5.0 - half, 5.0 + half],
        1e-13,
    );
    // a cylinder about z through the line's plane: the same two places
    let cylinder = Property::Cylinder {
        center: p(0.0, 0.0, 7.0),
        axis: UnitVec3::Z,
        radius: 1.0,
    };
    close(
        &at(&zeros(&l, ext(0.0, 10.0), cylinder, 1e-12)),
        &[5.0 - half, 5.0 + half],
        1e-13,
    );
}

#[test]
fn the_tangents_from_a_point_outside_a_circle_touch_it_at_a_third_of_a_half_turn() {
    let through = Property::TangentThrough {
        at: p(2.0, 0.0, 0.0),
        normal: UnitVec3::Z,
    };
    let zs = zeros(&circle(1.0), ext(-PI, PI), through, 1e-12);
    close(&at(&zs), &[-FRAC_PI_3, FRAC_PI_3], 1e-13);
}

#[test]
fn a_symmetric_s_cubic_inflects_at_its_middle() {
    // a zero of the slope of κ² proved, or the short stretch where κ is within 1e-9
    let zs = zeros(&s_cubic(), ext(0.0, 1.0), Property::Inflection, 1e-9);
    assert_eq!(zs.len(), 1, "{zs:?}");
    assert!(
        zs[0].start() <= 0.5 + 1e-9 && zs[0].end() >= 0.5 - 1e-9,
        "{zs:?}"
    );
    assert!(zs[0].end() - zs[0].start() <= 1e-8, "{zs:?}");
}

#[test]
fn an_ellipses_radius_of_curvature_passes_one_four_times() {
    // ρ(t) = (a² sin² t + b² cos² t)^{3/2} / (a b), from b²/a = 0.5 to a²/b = 4
    let (a, b) = (2.0_f64, 1.0_f64);
    let zs = zeros(&ellipse(a, b), ext(0.0, TAU), Property::Radius(1.0), 1e-12);
    // ρ = 1: a² sin² + b² cos² = (a b)^{2/3}
    let s2 = ((a * b).powf(2.0 / 3.0) - b * b) / (a * a - b * b);
    let t = s2.sqrt().asin();
    close(&at(&zs), &[t, PI - t, PI + t, TAU - t], 1e-12);
    // and its speed passes 1.5 at the same kind of places
    let zs = zeros(&ellipse(a, b), ext(0.0, TAU), Property::Speed(1.5), 1e-12);
    let t = ((1.5_f64 * 1.5 - b * b) / (a * a - b * b)).sqrt().asin();
    close(&at(&zs), &[t, PI - t, PI + t, TAU - t], 1e-12);
}

#[test]
fn a_line_has_its_speed_everywhere_and_no_radius() {
    let l = line(p(1.0, 2.0, 3.0), Vec3::new(0.0, 3.0, 4.0));
    assert_eq!(
        zeros(&l, ext(-2.0, 2.0), Property::Speed(5.0), 1e-12),
        vec![Zero::Along(ext(-2.0, 2.0))]
    );
    assert!(zeros(&l, ext(-2.0, 2.0), Property::Radius(1.0), 1e-12).is_empty());
}

#[test]
fn a_circles_silhouette_is_where_its_normal_is_square_to_the_view() {
    let zs = zeros(
        &circle(1.0),
        ext(-1.0, 5.0),
        Property::SilhouetteView(UnitVec3::X),
        1e-12,
    );
    close(&at(&zs), &[FRAC_PI_2, 3.0 * FRAC_PI_2], 1e-13);
    // seen along its axis every point is on the silhouette
    let zs = zeros(
        &circle(1.0),
        ext(-1.0, 5.0),
        Property::SilhouetteView(UnitVec3::Z),
        1e-12,
    );
    assert_eq!(zs, vec![Zero::Along(ext(-1.0, 5.0))]);
    // an eye at (3, 0, 0): the normal -C is square to C - eye where cos t = 1/3
    let eye = Property::SilhouetteEye(p(3.0, 0.0, 0.0));
    let t = (1.0_f64 / 3.0).acos();
    close(
        &at(&zeros(&circle(1.0), ext(-2.0, 5.0), eye, 1e-12)),
        &[-t, t],
        1e-13,
    );
}

#[test]
fn an_ellipses_extremes_of_curvature_and_speed_are_at_its_vertices() {
    let e = ellipse(2.0, 1.0);
    let over = ext(-1.0, 5.0);
    let (mut b, s) = (Budget::new(1 << 20), Stop::new());
    // κ from b/a² = 0.25 (at ±π/2) to a/b² = 2 (at 0, π)
    let most = e
        .greatest(over, Measure::Curvature, 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        (most.value - 2.0).abs() <= 1e-12 && (most.at.abs() < 1e-5 || (most.at - PI).abs() < 1e-5),
        "{most:?}"
    );
    let least = e
        .least(over, Measure::Curvature, 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        (least.value - 0.25).abs() <= 1e-12 && (least.at - FRAC_PI_2).abs() < 1e-5,
        "{least:?}"
    );
    // speed from b = 1 (at 0, π) to a = 2 (at ±π/2)
    let slow = e.least(over, Measure::Speed, 1e-12, &mut b, &s).unwrap();
    assert!((slow.value - 1.0).abs() <= 1e-12, "{slow:?}");
    let fast = e.greatest(over, Measure::Speed, 1e-12, &mut b, &s).unwrap();
    assert!((fast.value - 2.0).abs() <= 1e-12, "{fast:?}");
}

/// The pin's `projected_maximum_of_a_straight_spline_is_at_its_ends` and
/// `projected_maximum_is_a_maximum_of_the_projected_distance`: the greatest projected distance
/// of a straight piece is at an end; of an ellipse seen along its normal, at a major vertex.
#[test]
fn the_projected_distance_is_greatest_at_an_end_or_a_vertex() {
    let (mut b, s) = (Budget::new(1 << 20), Stop::new());
    let l = line(p(1.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0));
    let seen = Measure::ProjectedDistance {
        at: p(0.0, 0.0, 0.0),
        normal: UnitVec3::Z,
    };
    let far = l.greatest(ext(-1.0, 3.0), seen, 1e-12, &mut b, &s).unwrap();
    assert_eq!(far.at, 3.0);
    let near = l.least(ext(-1.0, 3.0), seen, 1e-12, &mut b, &s).unwrap();
    assert!((near.value - 0.5_f64.sqrt()).abs() <= 1e-12, "{near:?}");
    let far = ellipse(2.0, 1.0)
        .greatest(ext(-1.0, 1.0), seen, 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        (far.value - 2.0).abs() <= 1e-12 && far.at.abs() < 1e-5,
        "{far:?}"
    );
}

#[test]
fn the_part_of_a_circle_above_a_plane_is_between_its_crossings() {
    let c = circle(1.0);
    let up = c
        .above_plane(
            ext(-PI, PI),
            p(0.5, 0.0, 0.0),
            UnitVec3::X,
            1e-9,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(up.len(), 1, "{up:?}");
    assert!((up[0].min() + FRAC_PI_3).abs() < 1e-14 && (up[0].max() - FRAC_PI_3).abs() < 1e-14);
}

#[test]
fn a_nurbs_curves_crossings_are_proved_across_its_knots() {
    // the S-cubic split into four spans by knot insertion keeps its shape: the plane y = 0
    // cuts it at its ends and its middle
    let plane = Property::Plane {
        origin: p(0.0, 0.0, 0.0),
        normal: UnitVec3::Y,
    };
    let zs = zeros(&s_cubic(), ext(0.0, 1.0), plane, 1e-12);
    close(&at(&zs), &[0.0, 0.5, 1.0], 1e-14);
    let zs = zeros(
        &s_cubic(),
        ext(0.0, 1.0),
        Property::Across(unit(0.0, 1.0, 0.0)),
        1e-12,
    );
    // y(t) = 3t(1-t)(1-2t)·... symmetric: its extremes are where y' = 0, two of them
    assert_eq!(zs.len(), 2, "{zs:?}");
    assert!(
        (zs[0].start() + zs[1].start() - 1.0).abs() < 1e-12,
        "{zs:?}"
    );
}

#[test]
fn a_bad_range_or_tolerance_is_refused() {
    let c = circle(1.0);
    let (mut b, s) = (Budget::new(1000), Stop::new());
    let plane = Property::Plane {
        origin: p(0.0, 0.0, 0.0),
        normal: UnitVec3::X,
    };
    assert!(matches!(
        c.property_zeros(ext(0.0, 1.0), plane, 0.0, &mut b, &s),
        Err(PropertyError::Tolerance { .. })
    ));
    assert!(matches!(
        c.property_zeros(ext(1.0, 1.0), plane, 1e-9, &mut b, &s),
        Err(PropertyError::Range { .. })
    ));
    assert!(matches!(
        s_cubic().property_zeros(ext(-1.0, 1.0), plane, 1e-9, &mut b, &s),
        Err(PropertyError::Range { .. })
    ));
    assert!(matches!(
        c.property_zeros(ext(0.0, 1.0), Property::Speed(f64::NAN), 1e-9, &mut b, &s),
        Err(PropertyError::Tolerance { .. })
    ));
    // a budget of one piece runs out
    assert!(matches!(
        c.property_zeros(ext(0.0, TAU), plane, 1e-9, &mut Budget::new(1), &s),
        Err(PropertyError::Exhausted(_))
    ));
}

/// A piece enclosure costs `ceil((p + 1)^2 / 16)` units at degree `p` (PF2125: a unit's time
/// stays about the same at every degree). The S-cubic raised to degree 9 is the same curve, so
/// it crosses the plane at the same points; its search pays 7 units a piece, a cubic's 1.
#[test]
fn a_high_degree_piece_costs_more_units_and_finds_the_same_zeros() {
    let plane = Property::Plane {
        origin: p(1.5, 0.0, 0.0),
        normal: unit(1.0, 0.0, 0.0),
    };
    let Curve::Nurbs(n3) = s_cubic() else {
        unreachable!()
    };
    let n9 = Curve::Nurbs(Arc::new(n3.elevate(6).unwrap()));
    let n3 = Curve::Nurbs(n3);
    let run = |c: &Curve| {
        let mut b = Budget::new(1 << 20);
        let zs = c
            .property_zeros(ext(0.0, 1.0), plane, 1e-9, &mut b, &Stop::new())
            .unwrap();
        (at(&zs), b.used())
    };
    let ((z3, u3), (z9, u9)) = (run(&n3), run(&n9));
    close(&z9, &z3, 1e-9);
    assert!(u3 > 0 && u9 % 7 == 0, "{u3} {u9}");
    assert!(
        u9 >= 7 * u3 / 2,
        "degree 9 pays about 7 units a piece: {u3} {u9}"
    );
    // six units do not pay for one degree-9 piece
    assert!(matches!(
        n9.property_zeros(
            ext(0.0, 1.0),
            plane,
            1e-9,
            &mut Budget::new(6),
            &Stop::new()
        ),
        Err(PropertyError::Exhausted(_))
    ));
}

#[test]
fn a_circles_turn_about_its_axis_is_its_parameter_up_to_the_cut() {
    let (mut b, s) = (Budget::new(1 << 20), Stop::new());
    let c = circle(1.0);
    let turn = |ccw| Measure::Turn {
        origin: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        from: UnitVec3::X,
        ccw,
    };
    let least = c
        .least(ext(0.5, 2.5), turn(false), 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        (least.value - 0.5).abs() <= 1e-12 && least.at == 0.5,
        "{least:?}"
    );
    let most = c
        .greatest(ext(0.5, 2.5), turn(false), 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        (most.value - 2.5).abs() <= 1e-12 && most.at == 2.5,
        "{most:?}"
    );
    // past the half turn the directed turn jumps to -pi: its least is just past pi
    let least = c
        .least(ext(2.5, 4.0), turn(false), 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        least.value < -PI + 1e-9 && (least.at - PI).abs() < 1e-6,
        "{least:?}"
    );
    // counterclockwise, the cut is at 0: least 0 there, greatest just before it
    let least = c
        .least(ext(-1.0, 1.0), turn(true), 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        least.value.abs() <= 1e-12 && least.at.abs() < 1e-9,
        "{least:?}"
    );
    let most = c
        .greatest(ext(-1.0, 1.0), turn(true), 1e-12, &mut b, &s)
        .unwrap();
    assert!(most.value > TAU - 1e-9 && most.at.abs() < 1e-6, "{most:?}");
    // a turn from the axis itself is refused
    let along = Measure::Turn {
        origin: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        from: UnitVec3::Z,
        ccw: false,
    };
    assert!(matches!(
        c.least(ext(0.0, 1.0), along, 1e-12, &mut b, &s),
        Err(PropertyError::Tolerance { .. })
    ));
}

/// The line starts opposite `from`, where the turn is pi, and goes on past the cut, where it is
/// -pi and more. No number given is a -0: the frame's cross product makes one.
#[test]
fn a_line_from_the_half_turn_on_has_its_greatest_turn_there() {
    let (mut b, s) = (Budget::new(1 << 20), Stop::new());
    let turn = Measure::Turn {
        origin: p(0.0, 0.0, 0.0),
        axis: unit(0.0, -1.0, 0.0),
        from: unit(-1.0, 0.0, 0.0),
        ccw: false,
    };
    let c = line(p(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let most = c.greatest(ext(0.0, 1.0), turn, 1e-12, &mut b, &s).unwrap();
    assert_eq!((most.at, most.value), (0.0, PI));
    let least = c.least(ext(0.0, 1.0), turn, 1e-12, &mut b, &s).unwrap();
    assert!(least.value <= -PI + 1e-12 && least.at < 1e-11, "{least:?}");
}

/// The first double past pi is past the cut, though its turn rounds to -pi.
#[test]
fn an_arc_from_just_past_the_half_turn_has_its_greatest_turn_at_its_end() {
    let (mut b, s) = (Budget::new(1 << 20), Stop::new());
    let turn = Measure::Turn {
        origin: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        from: UnitVec3::X,
        ccw: false,
    };
    let most = circle(1.0)
        .greatest(ext(PI.next_up(), 4.0), turn, 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        most.at == 4.0 && (most.value - (4.0 - TAU)).abs() < 1e-12,
        "{most:?}"
    );
}

#[test]
fn a_circles_least_angle_to_a_plane_is_where_it_crosses_it() {
    let (mut b, s) = (Budget::new(1 << 20), Stop::new());
    let to_plane = Measure::AngleToPlane {
        origin: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        normal: unit(1.0, 1.0, 0.0),
    };
    // |cos(t - pi/4)| is least, 0, at 3 pi / 4
    let least = circle(2.0)
        .least(ext(0.0, 3.0), to_plane, 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        least.value <= 1e-12 && (least.at - 3.0 * PI / 4.0).abs() < 1e-11,
        "{least:?}"
    );
    let most = circle(2.0)
        .greatest(ext(0.0, 3.0), to_plane, 1e-12, &mut b, &s)
        .unwrap();
    assert!(
        (most.value - 1.0).abs() <= 1e-12 && (most.at - PI / 4.0).abs() < 1e-5,
        "{most:?}"
    );
}

#[test]
fn a_circle_in_the_xy_plane_is_square_to_x_or_y_at_its_quarter_turns() {
    let zs = circle(1.0)
        .across_axes_zeros(
            ext(-0.5, 5.0),
            1e-12,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    close(&at(&zs), &[0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2], 1e-14);
}

fn circles(c: &Curve, over: Extent1d) -> Vec<f64> {
    let zs = c
        .tangent_circles(
            over,
            p(0.0, 0.0, 0.0),
            UnitVec3::X,
            1e-12,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    zs.iter().map(|z| 0.5 * z.start() + 0.5 * z.end()).collect()
}

#[test]
fn circles_tangent_to_the_x_axis_at_the_origin_and_to_a_line() {
    // the line x = 3: the circles about (0, 3) and (0, -3) of radius 3 touch it at y = 3 and
    // y = -3, one on each branch of the pin's flip
    let l = line(p(3.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    close(&circles(&l, ext(-10.0, 10.0)), &[-3.0, 3.0], 1e-12);
}

#[test]
fn circles_tangent_to_the_x_axis_at_the_origin_and_to_a_circle() {
    // the unit circle about (0, 2): the circles about (0, 1/2) of radius 1/2 and about
    // (0, 3/2) of radius 3/2 touch it at (0, 1) and (0, 3)
    let frame = Frame::new(
        p(0.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
    close(
        &circles(&c, ext(0.0, TAU)),
        &[FRAC_PI_2, 3.0 * FRAC_PI_2],
        1e-9,
    );
}

/// A cubic Bézier piece on `[0, 1]` through its four control points.
fn bezier(pts: [[f64; 3]; 4]) -> Curve {
    let n = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        pts.to_vec(),
        None,
    )
    .unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// The pin's `minimum_radius_at_a_resolved_cusp_is_zero_in_both_directions` (#23671):
/// `(t², t³)` and the same curve run backwards stop at their cusp, where the radius of
/// curvature goes to zero: the greatest curvature is infinite there, answered at once. The
/// least curvature has no limit at the stop and is refused, as the pin's maximum radius is.
#[test]
fn the_greatest_curvature_at_a_resolved_cusp_is_infinite_either_way_round() {
    let third = 1.0 / 3.0;
    let forward = bezier([[0.0; 3], [0.0; 3], [third, 0.0, 0.0], [1.0, 1.0, 0.0]]);
    let reversed = bezier([[1.0, 1.0, 0.0], [third, 0.0, 0.0], [0.0; 3], [0.0; 3]]);
    for (c, end) in [(forward, 0.0), (reversed, 1.0)] {
        let (mut b, s) = (Budget::new(1 << 20), Stop::new());
        let most = c
            .greatest(ext(0.0, 1.0), Measure::Curvature, 1e-12, &mut b, &s)
            .unwrap();
        assert_eq!((most.at, most.value), (end, f64::INFINITY));
        let least = c.least(ext(0.0, 1.0), Measure::Curvature, 1e-12, &mut b, &s);
        assert_eq!(least, Err(PropertyError::Stationary { at: end }));
    }
}

/// Row PF7462: the parabola `(8 - 8 q^2, 10 q - 5 q^2)` held by `q = a s + k s^2`, `a + k = 1`, a
/// quartic, stops where `q' = a + 2 k s` is zero and turns back there: at `s = -1/3` for `a`
/// 0.4, at `s = -2` for `a` 0.8. The search finds the stop, to the length asked, in a few dozen
/// pieces, and proves there is none over a range that ends short of it. The parabola's own
/// curvature is finite at the stop, so the radius search has no answer to find there.
#[test]
fn a_curve_that_stops_and_turns_back_is_found_at_its_stop() {
    let held = |a: f64, k: f64| {
        let (q1, q2) = ([0.0, a, k, 0.0, 0.0], [0.0, 0.0, a * a, 2.0 * a * k, k * k]);
        // powers of s to Bernstein values: b_i = sum_j C(i, j) / C(4, j) c_j
        let choose = [
            [1.0, 0.0, 0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0, 0.0, 0.0],
            [1.0, 2.0, 1.0, 0.0, 0.0],
            [1.0, 3.0, 3.0, 1.0, 0.0],
            [1.0, 4.0, 6.0, 4.0, 1.0],
        ];
        let at = |c: [f64; 5], row: [f64; 5]| -> f64 {
            c.iter()
                .zip(row)
                .zip(choose[4])
                .map(|((c, r), last)| c * r / last)
                .sum()
        };
        let points = choose.map(|r| {
            [
                8.0 - 8.0 * at(q2, r),
                10.0 * at(q1, r) - 5.0 * at(q2, r),
                0.0,
            ]
        });
        let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
        let n = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
        Curve::Nurbs(Arc::new(n.extended(ext(-0.5, 1.5)).unwrap()))
    };
    let find = |c: &Curve, over: Extent1d| {
        let mut b = Budget::new(400);
        c.stop_within(over, 1e-5, &mut b, &Stop::new()).unwrap()
    };
    let early = held(0.4, 0.6);
    let at = find(&early, ext(-0.5, 1.5)).unwrap();
    // the parabola runs `|C_q| k (s + 1/3)^2` from its stop, `C_q` 10.7 long there: the piece
    // found holds the stop or lies beside it, and is short
    assert!((at + 1.0 / 3.0).abs() < 2e-3, "{at}");
    assert_eq!(find(&early, ext(-0.33, 1.5)), None);
    assert_eq!(find(&held(0.8, 0.2), ext(-0.5, 1.5)), None);
    assert_eq!(find(&ellipse(8.0, 5.0), ext(0.0, TAU)), None);
}

/// What [`Curve::stop_within`] answers is a candidate: a quadratic out to x = 1 and back over
/// two neighbouring parameters has no parameter between them to halve at, so the piece is
/// answered though the curve runs 2 mm over it, far past the 1e-5 asked.
#[test]
fn a_piece_with_no_parameter_inside_is_a_candidate_stop_however_long() {
    let (a, b) = (1.0_f64, 1.0_f64.next_up());
    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let points = vec![[0.0; 3], [2.0, 0.0, 0.0], [0.0; 3]];
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let mut budget = Budget::new(400);
    let found = c
        .stop_within(ext(a, b), 1e-5, &mut budget, &Stop::new())
        .unwrap();
    assert!(found.is_some_and(|t| t == a || t == b), "{found:?}");
}

/// The pin's `minimum_radius_at_an_undetermined_stationary_point_remains_a_refusal`
/// (#23671): `(t², 0)` stops with `C''` and `C'''` parallel, and `(t³, 0)` with `C''`
/// zero too; neither limit is decided by the derivatives, so both are refused by name,
/// without spending the budget.
#[test]
fn the_greatest_curvature_at_an_undetermined_stop_is_refused() {
    let third = 1.0 / 3.0;
    let straight = bezier([[0.0; 3], [0.0; 3], [third, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let stationary = bezier([[0.0; 3], [0.0; 3], [0.0; 3], [1.0, 0.0, 0.0]]);
    for c in [straight, stationary] {
        let (mut b, s) = (Budget::new(64), Stop::new());
        let most = c.greatest(ext(0.0, 1.0), Measure::Curvature, 1e-12, &mut b, &s);
        assert_eq!(most, Err(PropertyError::Stationary { at: 0.0 }));
    }
}

/// Row PF2665's semicircle (SolidCraft's `intersecting_a_semicircle`): a half circle meets the
/// plane through its ends at both ends. The float nearest pi or 2 pi is about 1.2e-16 or
/// 2.4e-16 times the radius off the plane, with the sign of the rest of the half, so the
/// search found no crossing at that end and left it out. An end within its float's rounding
/// of the plane is a zero; one a little farther off is not.
#[test]
fn a_half_circle_meets_the_plane_through_its_ends_at_both_ends() {
    for normal in [UnitVec3::Y, -UnitVec3::Y] {
        let plane = Property::Plane {
            origin: p(0.0, 0.0, 0.0),
            normal,
        };
        for (a, b) in [(0.0, PI), (PI, TAU)] {
            let zs = zeros(&circle(10.0), ext(a, b), plane, 1e-6);
            assert_eq!(zs, vec![Zero::At(a), Zero::At(b)], "{a} {b} {normal:?}");
        }
        let short = zeros(&circle(10.0), ext(PI, TAU - 1e-9), plane, 1e-6);
        assert_eq!(short, vec![Zero::At(PI)], "{normal:?}");
    }
}

fn sampled(c: &Curve, over: Extent1d, prop: Property, tol: f64) -> Vec<f64> {
    c.property_zeros_sampled(over, prop, tol, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap()
}

/// Row PF4258: the Sample arm's crossings (samples and Newton, the pin's local solve) are
/// the certified search's where the property changes sign: the ellipse's radius of
/// curvature passing 1 four times, and the speed 1.5 four times, each to rounding.
#[test]
fn an_ellipses_radius_crossings_sampled_are_the_proved_ones() {
    let (a, b) = (2.0_f64, 1.0_f64);
    let e = ellipse(a, b);
    for prop in [Property::Radius(1.0), Property::Speed(1.5)] {
        let proved = at(&zeros(&e, ext(0.0, TAU), prop, 1e-12));
        close(&sampled(&e, ext(0.0, TAU), prop, 1e-12), &proved, 1e-12);
    }
    let s2 = ((a * b).powf(2.0 / 3.0) - b * b) / (a * a - b * b);
    let t = s2.sqrt().asin();
    close(
        &sampled(&e, ext(0.0, TAU), Property::Radius(1.0), 1e-12),
        &[t, PI - t, PI + t, TAU - t],
        1e-12,
    );
}

/// Row PF4258: the sampled crossings are the proved ones where no guess lands on a zero (the
/// S-cubic cut by the plane y = 0.1, twice), and three guesses on zeros make the pin's Range
/// solution, the piece's ends: the S-cubic's zeros at its ends and middle (y = 0) read so, as
/// the pin's `local_solve_branch` reads them, and a line's speed, zero all along.
#[test]
fn sampled_crossings_hold_off_the_guesses_and_three_on_zeros_are_a_stretch() {
    let cut = |y: f64| Property::Plane {
        origin: p(0.0, y, 0.0),
        normal: UnitVec3::Y,
    };
    let proved = at(&zeros(&s_cubic(), ext(0.0, 1.0), cut(0.1), 1e-12));
    assert_eq!(proved.len(), 2, "{proved:?}");
    close(
        &sampled(&s_cubic(), ext(0.0, 1.0), cut(0.1), 1e-12),
        &proved,
        1e-14,
    );
    assert_eq!(
        sampled(&s_cubic(), ext(0.0, 1.0), cut(0.0), 1e-12),
        vec![0.0, 1.0]
    );
    let l = line(p(1.0, 2.0, 3.0), Vec3::new(0.0, 3.0, 4.0));
    assert_eq!(
        sampled(&l, ext(-2.0, 2.0), Property::Speed(5.0), 1e-12),
        vec![-2.0, 2.0]
    );
    assert!(sampled(&l, ext(-2.0, 2.0), Property::Radius(1.0), 1e-12).is_empty());
}

/// Row PF4333: a quadratic spline straight along x, turning its corner within one span `e`
/// long, then straight along y: its curvature jumps at the corner span's two knots, from 0
/// to about `1 / e` and back. `κ r` passes 1 at those knots, where no piece changes sign
/// inside itself; the sampled crossings are the two knots, read from both sides of each
/// break (the certified search, whose enclosures there hold no zero, reports neither).
#[test]
fn a_curvature_that_jumps_at_a_knot_crosses_there_when_sampled() {
    let e = 1e-3;
    let n = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 10.0, 10.0 + e, 20.0, 20.0, 20.0]).unwrap(),
        vec![
            [-10.0, 0.0, 0.0],
            [-e, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, e, 0.0],
            [0.0, 10.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let c = Curve::Nurbs(Arc::new(n));
    let got = sampled(&c, ext(0.0, 20.0), Property::Radius(1.0), 1e-9);
    assert_eq!(got, vec![10.0, 10.0 + e]);
}

/// Row PF14038: the sampled crossings of a spline are its shape's. A parabola with legs `a` at a
/// right angle has the radius `a` at two places in its span, symmetric about the middle; far from
/// the parameter 0 they are found too, to the spacing of the stored parameter, where that is
/// half the span or the whole of it.
#[test]
fn sampled_crossings_are_found_where_the_span_holds_few_floats() {
    let (a, h) = (6e-4, 2f64.powi(-12));
    let corner = |from: f64| {
        let (x, y) = (from + 1.0, from + 1.0 + h);
        let knots = [
            from,
            from,
            from,
            x,
            x,
            y,
            y,
            from + 2.0,
            from + 2.0,
            from + 2.0,
        ];
        let points = [
            [-10., 0., 0.],
            [-5., 0., 0.],
            [0., 0., 0.],
            [a, 0., 0.],
            [a, a, 0.],
            [a, 5., 0.],
            [a, 10., 0.],
        ];
        let knots = KnotVector::new(2, knots.to_vec()).unwrap();
        let c = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
        let over = ext(x, y);
        sampled(&Curve::Nurbs(Arc::new(c)), over, Property::Radius(a), 1e-9)
    };
    // the radius at the fraction `s` is `2 a (1 - 2 s + 2 s^2)^(3/2)`
    let off = (0.5 * (0.5_f64.powf(2.0 / 3.0) - 0.5)).sqrt();
    let want = [0.5 - off, 0.5 + off].map(|s| 1.0 + h * s);
    close(&corner(0.0), &want, 1e-12);
    for e in [30, 39, 40] {
        let from = 2f64.powi(e);
        let spacing = from.next_up() - from;
        let found = corner(from);
        assert!(!found.is_empty(), "none at 2^{e}");
        for (i, t) in want.iter().enumerate() {
            let near = found.iter().any(|f| ((f - from) - t).abs() <= spacing);
            assert!(near, "crossing {i} at 2^{e}: {found:?}");
        }
    }
}
