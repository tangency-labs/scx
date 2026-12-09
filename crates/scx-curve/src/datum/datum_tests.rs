// Written for solidcorex. Apache-2.0.
//! Tests of the curve datums, ported from the pin's `geom/datum/curve/tests.rs`: the pin's
//! `the_old_arc_length_solve_is_unchanged` and
//! `an_accuracy_that_is_not_a_positive_length_is_refused` test the arc-length solve itself,
//! not the datums, and stay with it.

use super::*;
use crate::{Circle, Ellipse, Line as LineCurve};
use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::vector3d::Vec3;
use scx_num::{Length, Resolution};
use scx_nurbs::{KnotVector, NurbsCurve};
use std::sync::Arc;

fn tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE))
}

fn with_linear(linear: f64) -> Tolerances {
    Tolerances {
        linear: Length::from_mm(linear),
        reach: tol().reach,
    }
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit() -> Extent1d {
    ext(0.0, 1.0)
}

fn ext(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).expect("an extent")
}

/// The pin's line label from `start` to `end`: the line through `start` along `end - start`,
/// over [0, 1].
fn segment(start: [f64; 3], end: [f64; 3]) -> Curve {
    let (a, b) = (p(start[0], start[1], start[2]), p(end[0], end[1], end[2]));
    Curve::Line(LineCurve::new(a, b - a).expect("a line"))
}

fn circle(centre: [f64; 3], radius: f64) -> Curve {
    let f = Frame::new(p(centre[0], centre[1], centre[2]), Vec3::Z, Vec3::X).expect("a frame");
    Curve::Circle(Circle::new(f, Length::from_mm(radius), Sense::Forward).expect("a circle"))
}

fn bezier_points() -> Vec<[f64; 3]> {
    vec![[0.0; 3], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [4.0, 0.0, 0.0]]
}

fn cubic_on(lo: f64, hi: f64, points: Vec<[f64; 3]>) -> Curve {
    let k = KnotVector::new(3, vec![lo, lo, lo, lo, hi, hi, hi, hi]).expect("knots");
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).expect("a cubic")))
}

fn cubic(points: Vec<[f64; 3]>) -> Curve {
    cubic_on(0.0, 1.0, points)
}

fn symmetric() -> Vec<[f64; 3]> {
    vec![
        [0.0; 3],
        [10.0, 10.0, 0.0],
        [30.0, 10.0, 0.0],
        [40.0, 0.0, 0.0],
    ]
}

/// A rational quadratic quarter of the ellipse of radii `rx`, `ry` in XY, from (`rx`, 0)
/// counter-clockwise to (0, `ry`): the weight `1/√2` at the middle control point makes a
/// quarter circle when the radii agree.
fn quarter_ellipse_nurbs(rx: f64, ry: f64) -> Curve {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).expect("knots");
    let n = NurbsCurve::new(
        k,
        vec![[rx, 0.0, 0.0], [rx, ry, 0.0], [0.0, ry, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .expect("a quarter");
    Curve::Nurbs(Arc::new(n))
}

#[test]
fn a_line_label_is_its_line() {
    let line = line_of(
        &segment([0.0, 30.0, 20.0], [40.0, 30.0, 20.0]),
        unit(),
        &tol(),
    )
    .expect("a line");
    assert_eq!(line.origin, p(0.0, 30.0, 20.0));
    assert_eq!(*line.direction, Vec3::X);
}

#[test]
fn a_degenerate_line_has_no_direction() {
    // scx's line has a direction, so the pin's coincident ends are a line over an extent
    // shorter than the tolerance
    let short = segment([5.0; 3], [5.0 + 1e-9, 5.0, 5.0]);
    assert_eq!(
        line_of(&short, unit(), &tol()),
        Err(DatumError::NoDirection)
    );
}

#[test]
fn a_circle_is_not_straight() {
    let edge = circle([60.0, 0.0, 10.0], 5.0);
    assert_eq!(
        line_of(&edge, ext(0.0, 1.0), &tol()),
        Err(DatumError::NotStraight)
    );
}

#[test]
fn a_spline_on_a_line_is_that_line() {
    let line = line_of(&cubic(bezier_points()), unit(), &tol()).expect("a line");
    assert_eq!(line.origin, p(0.0, 0.0, 0.0));
    assert_eq!(*line.direction, Vec3::X);
}

#[test]
fn a_spline_a_hair_off_its_chord_is_a_line_and_one_a_millimetre_off_is_not() {
    let hair = vec![[0.0; 3], [1.0, 1e-7, 0.0], [3.0, 0.0, 0.0], [4.0, 0.0, 0.0]];
    assert!(line_of(&cubic(hair), unit(), &tol()).is_ok());
    let off = vec![[0.0; 3], [1.0, 1e-3, 0.0], [3.0, 0.0, 0.0], [4.0, 0.0, 0.0]];
    assert_eq!(
        line_of(&cubic(off), unit(), &tol()),
        Err(DatumError::NotStraight)
    );
}

#[test]
fn a_rational_spline_on_a_line_is_that_line() {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).expect("knots");
    let n = NurbsCurve::new(k.clone(), bezier_points(), Some(vec![1.0, 2.0, 2.0, 1.0]))
        .expect("rational");
    let line = line_of(&Curve::Nurbs(Arc::new(n)), unit(), &tol()).expect("a line");
    assert_eq!(line.origin, p(0.0, 0.0, 0.0));
    assert_eq!(*line.direction, Vec3::X);
    // the pin refused a zero weight at the datum; scx's curve refuses it when it is built
    assert!(NurbsCurve::new(k, bezier_points(), Some(vec![1.0, 0.0, 1.0, 1.0])).is_err());
}

#[test]
fn a_circle_label_is_its_circle() {
    let label = circle_of(&circle([60.0, 0.0, 10.0], 5.0)).expect("a circle");
    assert_eq!(label.centre, p(60.0, 0.0, 10.0));
    assert_eq!(*label.axis, Vec3::Z);
    assert_eq!(label.radius, 5.0);
    let f = Frame::new(p(60.0, 0.0, 10.0), Vec3::Z, Vec3::X).expect("a frame");
    let oval = Ellipse::new(
        f,
        Length::from_mm(5.0),
        Length::from_mm(6.0),
        Sense::Forward,
    )
    .expect("an ellipse");
    assert_eq!(
        circle_of(&Curve::Ellipse(oval)),
        Err(DatumError::NotCircular)
    );
}

/// A reversed circle's axis runs against its frame's z (not in the pin's tests: the pin's
/// labels have no sense).
#[test]
fn a_reversed_circle_turns_its_axis() {
    let f = Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).expect("a frame");
    let c = Circle::new(f, Length::from_mm(2.0), Sense::Reversed).expect("a circle");
    assert_eq!(
        *circle_of(&Curve::Circle(c)).expect("a circle").axis,
        -Vec3::Z
    );
}

#[test]
fn a_rational_ellipse_is_not_circular() {
    assert_eq!(
        circle_of(&quarter_ellipse_nurbs(5.0, 3.0)),
        Err(DatumError::NotCircular)
    );
}

#[test]
fn a_straight_spline_is_not_circular() {
    assert_eq!(
        circle_of(&cubic(bezier_points())),
        Err(DatumError::NotCircular)
    );
}

#[test]
fn a_quarter_of_a_line() {
    let edge = segment([0.0; 3], [40.0, 0.0, 0.0]);
    let along = point_at_fraction(&edge, unit(), 0.25, &tol()).expect("a point");
    assert_eq!(along.point, p(10.0, 0.0, 0.0));
    assert_eq!(*along.tangent, Vec3::X);
}

#[test]
fn a_third_of_a_quarter_arc() {
    let edge = circle([0.0; 3], 10.0);
    let along = point_at_fraction(&edge, ext(0.0, FRAC_PI_2), 1.0 / 3.0, &tol()).expect("a point");
    let (c30, s30) = (3.0_f64.sqrt() / 2.0, 0.5);
    assert!((along.point - p(10.0 * c30, 5.0, 0.0)).length() < 1e-12);
    assert!((*along.tangent - Vec3::new(-s30, c30, 0.0)).length() < 1e-12);
}

#[test]
fn past_the_end_refuses() {
    let edge = segment([0.0; 3], [40.0, 0.0, 0.0]);
    assert_eq!(
        point_at_fraction(&edge, unit(), 1.5, &tol()),
        Err(DatumError::PastEnd { fraction: 1.5 })
    );
    assert!(matches!(
        point_at_fraction(&edge, unit(), -0.1, &tol()),
        Err(DatumError::PastEnd { .. })
    ));
    let nan = point_at_fraction(&edge, unit(), f64::NAN, &tol());
    assert_eq!(nan, Err(DatumError::NotFinite));
    assert_eq!(nan.map_err(|e| e.kind()), Err(ErrorKind::Refused));
}

#[test]
fn the_middle_of_a_symmetric_bezier() {
    let t = tol();
    let edge = cubic(symmetric());
    let along = point_at_fraction(&edge, unit(), 0.5, &t).expect("a point");
    assert!((along.point - p(20.0, 7.5, 0.0)).length() <= along.bound);
    assert!(along.bound <= t.linear.mm());
    assert!((*along.tangent - Vec3::X).length() < 1e-6);

    // A tolerance finer than the certified length can be is refused, not estimated, naming
    // the floor the brackets reach, as the pin.
    let refused = point_at_fraction(&edge, unit(), 0.5, &with_linear(1e-15));
    assert!(
        matches!(
            refused,
            Err(DatumError::LengthBelowFloor { asked, floor }) if asked == 1e-15 && floor > asked
        ),
        "{refused:?}"
    );
    assert_eq!(refused.map_err(|e| e.kind()), Err(ErrorKind::Unsupported));
}

#[test]
fn a_third_of_a_rational_quarter_circle_is_inside_its_enclosure() {
    let t = tol();
    // the point a third of the way along the exact quarter circle is at the angle pi/6,
    // whatever the parameterisation of its rational form
    let edge = quarter_ellipse_nurbs(10.0, 10.0);
    let along = point_at_fraction(&edge, unit(), 1.0 / 3.0, &t).expect("a point");
    let (c30, s30) = (3.0_f64.sqrt() / 2.0, 0.5);
    let exact = p(10.0 * c30, 10.0 * s30, 0.0);
    // the bound is on the length along the curve: the chord is no longer than its arc
    assert!(
        (along.point - exact).length() <= along.bound,
        "{:?} is {:e} from {exact:?}, past {:e}",
        along.point,
        (along.point - exact).length(),
        along.bound
    );
    assert!(along.bound <= t.linear.mm(), "{:e}", along.bound);
    assert!((*along.tangent - Vec3::new(-s30, c30, 0.0)).length() < 1e-5);
    // a finer tolerance encloses the point tighter, and the exact one is still inside, as
    // the pin solves it (the parameter at a length on the rational form, asked half of 1e-6)
    let fine = with_linear(1e-6);
    let tight = point_at_fraction(&edge, unit(), 1.0 / 3.0, &fine).expect("a finer point");
    assert!((tight.point - exact).length() <= tight.bound);
    assert!(tight.bound <= fine.linear.mm(), "{:e}", tight.bound);
}

/// The length of the cubic Bezier of `points` from 0 to `t`, by Simpson's rule on 2^16 steps
/// (a reference of the test, accurate far below the tolerance it grades).
fn reference_length(points: &[[f64; 3]], t: f64) -> f64 {
    let speed = |u: f64| {
        let v = 1.0 - u;
        let mut d = [0.0f64; 3];
        for (i, c) in d.iter_mut().enumerate() {
            let q = |j: usize| points[j][i];
            *c =
                3.0 * (v * v * (q(1) - q(0)) + 2.0 * u * v * (q(2) - q(1)) + u * u * (q(3) - q(2)));
        }
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    };
    let n = 1 << 16;
    let h = t / f64::from(n);
    let mut sum = speed(0.0) + speed(t);
    for i in 1..n {
        let weight = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += weight * speed(h * f64::from(i));
    }
    sum * h / 3.0
}

#[test]
fn a_quarter_of_a_cubic_is_inside_its_enclosure() {
    let t = tol();
    let points = vec![
        [0.0; 3],
        [10.0, 25.0, 0.0],
        [30.0, -5.0, 0.0],
        [40.0, 10.0, 0.0],
    ];
    let edge = cubic(points.clone());
    let along = point_at_fraction(&edge, unit(), 0.25, &t).expect("a point");
    assert!(along.bound <= t.linear.mm(), "{:e}", along.bound);
    // the reference length of the whole, and the parameter at a quarter of it, enclosed by
    // the same solve with its own bound: the exact point is within both bounds of the datum's
    let whole = reference_length(&points, 1.0);
    let Ok(AtLength::Reached { param, bound }) =
        edge.parameter_at_length(unit(), 0.0, whole / 4.0, t.linear.mm() / 2.0)
    else {
        panic!("the quarter is reached");
    };
    // arcs bound the distance between the points on the curve (a chord is no longer)
    assert!((edge.point(param) - along.point).length() <= along.bound + bound);
    let got = reference_length(&points, param);
    assert!(
        (got - whole / 4.0).abs() <= bound,
        "{got} is not {} within {bound:e}",
        whole / 4.0
    );
}

#[test]
fn the_end_of_a_curve_is_the_fraction_one() {
    let t = tol();
    let end = point_at_fraction(&cubic(symmetric()), unit(), 1.0, &t).expect("the end");
    assert!((end.point - p(40.0, 0.0, 0.0)).length() <= end.bound);
    assert!(end.bound <= t.linear.mm(), "{:e}", end.bound);
    let arc = quarter_ellipse_nurbs(10.0, 10.0);
    let end = point_at_fraction(&arc, unit(), 1.0, &t).expect("the end");
    assert!((end.point - p(0.0, 10.0, 0.0)).length() <= end.bound);
    assert!(end.bound <= t.linear.mm(), "{:e}", end.bound);
    let start = point_at_fraction(&arc, unit(), 0.0, &t).expect("the start");
    assert!((start.point - p(10.0, 0.0, 0.0)).length() <= start.bound);
}

#[test]
fn a_parameter_too_coarse_for_the_tolerance_is_not_solved() {
    // Knots at 1e9: neighbouring parameters are 1.2e-7 apart, and the curve moves 40 in 1,
    // so no parameter is within the tolerance's share of the length asked.
    let lo = 1e9;
    let points = bezier_points()
        .into_iter()
        .map(|[x, y, z]| [10.0 * x, 10.0 * y + x * x, z])
        .collect();
    let edge = cubic_on(lo, lo + 1.0, points);
    let refused = point_at_fraction(&edge, ext(lo, lo + 1.0), 0.5, &tol());
    assert_eq!(refused, Err(DatumError::ArcLengthNotSolved));
}

/// A symmetric cubic `scale` times the 40-long one: the point half way along it is its
/// middle.
fn long_cubic(scale: f64) -> Curve {
    cubic(
        symmetric()
            .into_iter()
            .map(|q| q.map(|c| c * scale))
            .collect(),
    )
}

#[test]
fn a_long_cubic_gives_its_middle_at_the_model_tolerance() {
    let t = tol();
    for scale in [10.0, 100.0] {
        let along = point_at_fraction(&long_cubic(scale), unit(), 0.5, &t).expect("a point");
        let middle = p(20.0 * scale, 7.5 * scale, 0.0);
        assert!(
            (along.point - middle).length() <= along.bound,
            "scale {scale}: {:?}",
            along.point
        );
        assert!(
            along.bound <= t.linear.mm(),
            "scale {scale}: {:e}",
            along.bound
        );
    }
}

/// A line of 10 along X, then the quarter arc of radius 10 that leaves it tangent, turning up
/// into Y: total length 10 + 5 pi. The arc runs from angle -pi/2 to 0 about (10, 10, 0).
fn line_then_arc() -> (Curve, Curve) {
    (
        segment([0.0; 3], [10.0, 0.0, 0.0]),
        circle([10.0, 10.0, 0.0], 10.0),
    )
}

/// The rounding of a unit tangent made of one angle's sine and cosine.
fn tangent_rounding() -> f64 {
    gamma(CIRCLE_ROUNDED_OPS)
}

#[test]
fn a_chain_point_is_on_the_piece_its_length_falls_in() {
    let t = tol();
    let (line, arc) = line_then_arc();
    let pieces = [(&line, unit()), (&arc, ext(-FRAC_PI_2, 0.0))];
    let total = 10.0 + 5.0 * PI;
    let radius = 10.0;
    // the arc's point and unit tangent `s` along it from the join
    let on_arc = |s: f64| {
        let a = s / radius;
        (
            p(
                10.0 + radius * fmath::sin(a),
                10.0 - radius * fmath::cos(a),
                0.0,
            ),
            Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
        )
    };
    let at = |fraction: f64| point_at_fraction_of_chain(&pieces, fraction, &t).expect("a point");
    // on the line: 5 along
    let a = at(5.0 / total);
    assert!((a.point - p(5.0, 0.0, 0.0)).length() <= a.bound);
    assert!((*a.tangent - Vec3::X).length() <= tangent_rounding());
    assert!(a.bound <= t.linear.mm());
    // at the join, and a hundredth either side of it
    let join = at(10.0 / total);
    assert!((join.point - p(10.0, 0.0, 0.0)).length() <= join.bound);
    let before = at(9.99 / total);
    assert!((before.point - p(9.99, 0.0, 0.0)).length() <= before.bound);
    let after = at(10.01 / total);
    let (q, d) = on_arc(0.01);
    assert!((after.point - q).length() <= after.bound);
    // the tangent turns by the arc's error over its radius, and its own rounding
    assert!((*after.tangent - d).length() <= after.bound / radius + tangent_rounding());
    // half way round the arc
    let b = at((10.0 + 2.5 * PI) / total);
    let (q, d) = on_arc(2.5 * PI);
    assert!((b.point - q).length() <= b.bound);
    assert!((*b.tangent - d).length() <= b.bound / radius + tangent_rounding());
    assert!((d - Vec3::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0)).length() <= tangent_rounding());
    // the ends
    let start = at(0.0);
    assert!(start.point.to_vec().length() <= start.bound);
    let end = at(1.0);
    assert!((end.point - p(20.0, 10.0, 0.0)).length() <= end.bound);
    // past the end
    assert_eq!(
        point_at_fraction_of_chain(&pieces, 1.5, &t),
        Err(DatumError::PastEnd { fraction: 1.5 })
    );
}

#[test]
fn a_chain_with_a_gap_is_refused_naming_the_piece() {
    let t = tol();
    let a = segment([0.0; 3], [10.0, 0.0, 0.0]);
    // starts 1 past where the first ends
    let b = segment([11.0, 0.0, 0.0], [21.0, 0.0, 0.0]);
    assert_eq!(
        point_at_fraction_of_chain(&[(&a, unit()), (&b, unit())], 0.5, &t),
        Err(DatumError::ChainNotConnected { after: 0 })
    );
    // the second piece running back to the first's start is not head to tail either
    let back = segment([0.0; 3], [0.0, 10.0, 0.0]);
    assert_eq!(
        point_at_fraction_of_chain(&[(&a, unit()), (&back, unit())], 0.5, &t),
        Err(DatumError::ChainNotConnected { after: 0 })
    );
}

#[test]
fn a_chain_of_a_cubic_and_a_line_is_within_its_bound() {
    let t = tol();
    // the symmetric cubic (its middle (20, 7.5, 0) at half its length), then a line of 40
    // along X from its end
    let curve = cubic(symmetric());
    let line = segment([40.0, 0.0, 0.0], [80.0, 0.0, 0.0]);
    // the cubic's length to within its bracket: the fraction of the chain at half the cubic
    // is then off by at most half the bracket's half-width along the chain
    let (lo, hi) = bracket(&curve, unit(), 1e-9).expect("a bracket");
    let (length, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    let fraction = 0.5 * length / (length + 40.0);
    let pieces = [(&curve, unit()), (&line, unit())];
    let a = point_at_fraction_of_chain(&pieces, fraction, &t).expect("a point");
    assert!((a.point - p(20.0, 7.5, 0.0)).length() <= a.bound + 0.5 * half);
    assert!(a.bound <= t.linear.mm());
    // a chain of one piece: the cubic's middle, within the chain's bound
    let single = point_at_fraction_of_chain(&pieces[..1], 0.5, &t).expect("a point");
    assert!((single.point - p(20.0, 7.5, 0.0)).length() <= single.bound);
}

#[test]
fn a_chain_too_short_or_too_fine_is_refused_by_variant() {
    // two lines of 2e-6 head to tail: 4e-6 in all, within the model's tolerance
    let a = segment([0.0; 3], [2e-6, 0.0, 0.0]);
    let b = segment([2e-6, 0.0, 0.0], [4e-6, 0.0, 0.0]);
    assert!(4e-6 <= tol().linear.mm());
    assert_eq!(
        point_at_fraction_of_chain(&[(&a, unit()), (&b, unit())], 0.5, &tol()),
        Err(DatumError::NoDirection)
    );

    // a line of 40, then the symmetric cubic, asked a tolerance its brackets cannot reach:
    // the chain refuses, naming the tolerance asked where it has a floor to give
    let line = segment([-40.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
    let curve = cubic(symmetric());
    let fine = with_linear(1e-15);
    let refused = point_at_fraction_of_chain(&[(&line, unit()), (&curve, unit())], 0.75, &fine);
    assert!(
        matches!(
            refused,
            Err(DatumError::LengthBelowFloor { asked, floor }) if asked == 1e-15 && floor > asked
        ),
        "{refused:?}"
    );
}

#[test]
fn an_empty_chain_is_refused() {
    assert_eq!(
        point_at_fraction_of_chain(&[], 0.5, &tol()),
        Err(DatumError::NoPieces)
    );
}

/// A cubic whose control points double back along its line is refused (not in the pin's
/// tests: `Curve::line_within` asks the points to run one way, where the pin's `straight` only
/// asked them to lie on the line).
#[test]
fn a_spline_doubling_back_on_its_line_is_not_straight() {
    let back = vec![[0.0; 3], [3.0, 0.0, 0.0], [1.0, 0.0, 0.0], [4.0, 0.0, 0.0]];
    assert_eq!(
        line_of(&cubic(back), unit(), &tol()),
        Err(DatumError::NotStraight)
    );
}

/// The pin's `a_plane_along_a_circle_read_through_ops_faces_out` (#26950): a plane along a
/// path whose directions are read from the curve itself, as a design's edge path is. A
/// quarter of the way round a circle of radius 10 in XY, anticlockwise, the plane faces out
/// of the circle.
#[test]
fn a_plane_along_a_circle_read_from_the_curve_faces_out() {
    use scx_algo::geom::datum::{path_directions, plane_along_path};
    let c = circle([0.0; 3], 10.0);
    let over = ext(0.0, core::f64::consts::TAU);
    let tol = tol();
    let directions = path_directions(|s| {
        point_at_fraction(&c, over, s, &tol)
            .ok()
            .map(|a| *a.tangent)
    });
    assert!(directions.len() > 16, "{directions:?}");
    let at = point_at_fraction(&c, over, 0.25, &tol).expect("a quarter round");
    let f = plane_along_path(at.point, *at.tangent, &[], &directions, &tol).expect("a plane");
    assert!((*f.z() - Vec3::Y).length() <= 1e-9, "{f:?}");
    assert!(
        (*f.x() - Vec3::new(-1.0, 0.0, 0.0)).length() <= 1e-9,
        "{f:?}"
    );
}
