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

/// A line tangent to the cylinder, started off the net, has no proved crossing (the system
/// is singular at the touch; started on the touch the start is answered as it stands, the
/// caller routing only crossing hits here), and one whose crossing lies past the curve's
/// interval has none either.
#[test]
fn a_tangent_line_or_a_crossing_past_the_interval_is_not_answered() {
    let net = net();
    let tangent =
        Curve::Line(Line::new(Point3::new(R, -3.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
    let interval = Extent1d::new(0.0, 6.0).unwrap();
    // Started a tenth short of the touch (off the net), the solve meets the singular root.
    assert_eq!(
        net_crossing(&tangent, interval, &net, 2.9, Point2::new(0.0, 0.0)),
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

/// A pie net: a degree-1 sheet over the triangle (0, 0, 0), (1, 0, 0), (0, 1, 0), its `u = 0`
/// row collapsed to the apex, where `S_v` vanishes and the solve's system is singular.
fn pie() -> NurbsSurface<3> {
    let k1 = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    NurbsSurface::new(
        k1(),
        k1(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// A line through a pie net's apex, started there (a hit a reading placed on the net, as at
/// a weld's pie corner): the start lies on the net, so it is the crossing, with its bound the
/// start's distance from the net (0 within its enclosure), though the solve has no footing at the apex. A start a
/// tenth off the net is not taken as it is.
#[test]
fn a_start_already_on_the_net_is_the_crossing_even_at_a_collapsed_row() {
    let net = pie();
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 1.0)).unwrap());
    let interval = Extent1d::new(0.0, 2.0).unwrap();
    let got = net_crossing(&line, interval, &net, 1.0, Point2::new(0.0, 0.5)).unwrap();
    assert_eq!(got.t, 1.0);
    assert_eq!(got.uv, Point2::new(0.0, 0.5));
    assert_eq!(got.point, Point3::new(0.0, 0.0, 0.0));
    assert!(got.bound <= 1e-15, "bound {}", got.bound);
    // The start past the interval is none of the curve's.
    assert_eq!(
        net_crossing(
            &line,
            Extent1d::new(0.0, 0.5).unwrap(),
            &net,
            1.0,
            Point2::new(0.0, 0.5)
        ),
        None
    );
    // Off the net by 0.1: the start is no crossing as it stands.
    let off = net_crossing(&line, interval, &net, 0.9, Point2::new(0.0, 0.5));
    assert!(off.is_none_or(|x| x.t != 0.9), "{off:?}");
}
