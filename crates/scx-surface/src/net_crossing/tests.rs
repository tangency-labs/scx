// Written for solidcorex. Apache-2.0.
//! [`net_crossing`] against closed forms: a line through a cylinder written as NURBS.

use super::*;
use crate::Cylinder;
use scx_curve::Line;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

const R: f64 = 2.0;

fn net() -> NurbsSurface<3> {
    let world = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Cylinder::new(world, Length::from_mm(R), Sense::Forward)
        .unwrap()
        .to_nurbs(&Extent2d::from_bounds(0.0, -1.0, core::f64::consts::TAU * R, 1.0).unwrap())
        .unwrap()
}

/// The line's two crossings with the cylinder `x^2 + y^2 = R^2`, in closed form.
fn roots(o: Point3, d: Vec3) -> [f64; 2] {
    let a = d.x * d.x + d.y * d.y;
    let b = 2.0 * (o.x * d.x + o.y * d.y);
    let c = o.x * o.x + o.y * o.y - R * R;
    let q = (b * b - 4.0 * a * c).sqrt();
    [(-b - q) / (2.0 * a), (-b + q) / (2.0 * a)]
}

/// A line crossing the cylinder, started from each crossing's `t` moved by 1e-4 and a uv
/// a little off (as a hit read on a stand-in surface gives it): each start is refined to the
/// closed-form crossing, on the net, with a bound far under the start's error.
#[test]
fn a_line_through_a_nurbs_cylinder_is_refined_onto_it() {
    let net = net();
    let (o, d) = (Point3::new(-5.0, 0.3, -0.2), Vec3::new(1.0, 0.1, 0.05));
    let line = Curve::Line(Line::new(o, d).unwrap());
    let interval = Extent1d::new(0.0, 10.0).unwrap();
    for truth in roots(o, d) {
        let p = o + d * truth;
        let angle = scx_num::fmath::atan2(p.y, p.x).rem_euclid(core::f64::consts::TAU);
        let start = Point2::new(R * angle + 1e-3, p.z - 1e-3);
        let got = net_crossing(&line, interval, &net, truth + 1e-4, start).unwrap();
        assert!((got.t - truth).abs() <= 1e-12, "t {} want {truth}", got.t);
        let rho = scx_num::fmath::hypot(got.point.x, got.point.y);
        assert!((rho - R).abs() <= 1e-12, "off the net by {}", rho - R);
        assert!(got.point.distance(p) <= 1e-12, "{:?} want {p:?}", got.point);
        assert!(got.bound <= 1e-9, "bound {}", got.bound);
    }
}

/// A line tangent to the cylinder has no proved crossing (the system is singular there),
/// and one whose crossing lies past the curve's interval has none either.
#[test]
fn a_tangent_line_or_a_crossing_past_the_interval_is_not_answered() {
    let net = net();
    let tangent =
        Curve::Line(Line::new(Point3::new(R, -3.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
    let interval = Extent1d::new(0.0, 6.0).unwrap();
    assert_eq!(
        net_crossing(&tangent, interval, &net, 3.0, Point2::new(0.0, 0.0)),
        None
    );
    let (o, d) = (Point3::new(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let line = Curve::Line(Line::new(o, d).unwrap());
    // crossings at t = 3 and 7; the interval stops at 2.5
    let short = Extent1d::new(0.0, 2.5).unwrap();
    let start = Point2::new(R * core::f64::consts::PI, 0.0);
    assert_eq!(net_crossing(&line, short, &net, 2.5, start), None);
    assert!(net_crossing(&line, Extent1d::new(0.0, 4.0).unwrap(), &net, 2.9, start).is_some());
}
