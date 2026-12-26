// Written for solidcorex. Apache-2.0.
//! How a line or a circle, continued past its piece's ends, runs beside a point: the pin's tests
//! of `geom::datum::curve::beside` (#37372).
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use scx_algo::geom::datum::Tolerances;
use scx_curve::datum::beside;
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE))
}

/// The edge from (0, 0, 0) to (4, 0, 0) beside (7, 0.5, 0): its line passes 0.5 away, and the
/// point lies 3 past the end, whose distance is the root of 9.25. Beside (1, 0.5, 0) it is 0 past.
#[test]
fn a_line_runs_beside_a_point_past_its_end() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let edge = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), x).unwrap());
    let over = Extent1d::new(0.0, 4.0).unwrap();
    let at = Point3::new(7.0, 0.5, 0.0);
    let far = beside(&edge, over, at, 9.25_f64.sqrt(), &tol())
        .unwrap()
        .unwrap();
    assert!((far.tangent.as_vec() - x).length() < 1e-15);
    assert!((far.across - 0.5).abs() < 1e-14 && (far.past - 3.0).abs() < 1e-12);
    let at = Point3::new(1.0, 0.5, 0.0);
    let on = beside(&edge, over, at, 0.5, &tol()).unwrap().unwrap();
    assert!((on.across - 0.5).abs() < 1e-14 && on.past < 1e-6);
    let nan = beside(&edge, over, at, f64::NAN, &tol());
    assert!(nan.is_err());
}

/// The circle of radius 5 about the z axis at height 10, beside (0, 6, 10): 1 across, running
/// along x there. Its quarter from (5, 0, 10) to (0, 5, 10) left out, the other end of the piece
/// at (-5, 0, 10) is the root of 61 away: past the end. On the axis no direction is meant.
#[test]
fn a_circle_runs_beside_a_point_past_its_end() {
    let [x, z] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
    let frame = Frame::new(Point3::new(0.0, 0.0, 10.0), z, x).unwrap();
    let circle = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
    let edge = Curve::Circle(circle);
    let over = Extent1d::new(0.0, 2.0 * PI).unwrap();
    let at = Point3::new(0.0, 6.0, 10.0);
    let near = beside(&edge, over, at, 1.0, &tol()).unwrap().unwrap();
    assert!((near.tangent.as_vec() + x).length() < 1e-14);
    assert!((near.across - 1.0).abs() < 1e-14 && near.past < 1e-6);
    let far = beside(&edge, over, at, 61.0_f64.sqrt(), &tol())
        .unwrap()
        .unwrap();
    assert!((far.past - 60.0_f64.sqrt()).abs() < 1e-12);
    let axis = beside(&edge, over, Point3::new(0.0, 0.0, 10.0), 5.0, &tol()).unwrap();
    assert_eq!(axis, None);
}

#[test]
fn a_bent_spline_is_no_line_or_circle_beside_a_point() {
    let points = [[0.0, 0.0], [1.0, 2.0], [3.0, 2.0], [4.0, 0.0]].map(|[x, y]| [x, y, 0.0]);
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let bent = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
    let bent = Curve::Nurbs(std::sync::Arc::new(bent));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let at = Point3::new(2.0, 3.0, 0.0);
    assert_eq!(beside(&bent, over, at, 1.5, &tol()).unwrap(), None);
}
