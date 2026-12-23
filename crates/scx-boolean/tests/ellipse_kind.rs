// Written for solidcorex. Apache-2.0.
//! A Boolean reads a NURBS face as a cylinder, cone or sphere only where its iso curves are
//! circles within the pin's scaled zero (row `PF5121`, Brett's `stacked_ovals`): the pin's
//! `Cone::is_nurb_surface_cone` and `Sphere::is_nurb_surface_sphere` require that before they
//! take a net as the analytic, and [`analytic_reading`] carries the test.
//!
//! **The ellipse sliver.** The ellipse `x = 10 cos t, y = 15 sin t` from `y = 0` to `y = 1`
//! (control points `(10, 0)`, `(10, 0.5005568)`, `(9.977753, 1)`, middle weight `cos(t1 / 2)`,
//! `t1 = asin(1 / 15)`) extruded 10 stays within 1.3e-6 of its circle of curvature, radius
//! 22.5, near the axis: inside the zone, so the zone's bound alone read it as a cylinder of
//! radius 22.475. Its legs differ by 6e-4, so it is no circular arc, and the pin keeps the net.
//!
//! **The arc sliver.** The circle of radius 22.5 through `(10, 0)` (centre `(-12.5, 0)`) over
//! the same height is a circular arc by its control points, and stays a cylinder of radius
//! 22.5.
//!
//! **The ellipsoid.** A sphere's octant of radius 5 stretched along its axis by `1 + 2e-7`
//! (1e-6 at the pole) has meridians that are no circles: it keeps its net, where the sphere's
//! octant reads as its sphere.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::analytic_reading;
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_surface::{Sphere, Surface};

/// What a Boolean writes a face over the whole of `net` as, where that is not the net.
fn read(net: NurbsSurface<3>) -> Option<Surface> {
    let whole = net.domain();
    read_over(net, whole)
}

/// What a Boolean writes a face on `net` whose region is `trim` as, where that is not the net.
fn read_over(net: NurbsSurface<3>, trim: Extent2d) -> Option<Surface> {
    let domain = net.domain();
    analytic_reading(
        &Surface::Nurbs(Arc::new(net)),
        Document::default().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .filter(|r| r.side_holds(domain, || Some(trim)))
    .map(|r| r.surface)
}

/// The rational quadratic from `p0` with corner `p1` to `p2`, middle weight `w`, in the
/// `z = 0` plane, extruded to `z = 10`: rows along u (two, degree 1), columns along v.
fn extruded(p: [[f64; 2]; 3], w: f64) -> NurbsSurface<3> {
    let at = |z: f64| p.map(|[x, y]| [x, y, z]);
    let points: Vec<[f64; 3]> = at(0.0).into_iter().chain(at(10.0)).collect();
    let weights = vec![1.0, w, 1.0, 1.0, w, 1.0];
    NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 3, points).unwrap(),
        Some(Net::new(2, 3, weights).unwrap()),
    )
    .unwrap()
}

#[test]
fn an_ellipse_sliver_near_its_axis_keeps_its_net() {
    let t1 = fmath::asin(1.0_f64 / 15.0);
    let p2 = [10.0 * fmath::cos(t1), 1.0];
    // the corner: where the tangent at p2, (-10 sin t1, 15 cos t1), meets x = 10
    let s = (10.0 - p2[0]) / (-10.0 * fmath::sin(t1));
    let p1 = [10.0, 1.0 + s * 15.0 * fmath::cos(t1)];
    assert!((p1[1] - 0.500_556_8).abs() < 1e-7, "{p1:?}");
    let net = extruded([[10.0, 0.0], p1, p2], fmath::cos(0.5 * t1));
    assert_eq!(read(net), None);
}

#[test]
fn a_circular_arc_sliver_is_still_its_cylinder() {
    let r = 22.5;
    let t1 = fmath::asin(1.0_f64 / r);
    let c = [-12.5, 0.0];
    let p2 = [c[0] + r * fmath::cos(t1), r * fmath::sin(t1)];
    let p1 = [10.0, r * fmath::tan(0.5 * t1)];
    let net = extruded([[10.0, 0.0], p1, p2], fmath::cos(0.5 * t1));
    match read(net) {
        Some(Surface::Cylinder(cyl)) => {
            assert!((cyl.radius().mm() - r).abs() < 1e-9, "{cyl:?}");
        }
        other => panic!("not the cylinder: {other:?}"),
    }
}

fn octant(r: f64) -> NurbsSurface<3> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Sphere::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    // u in turns (a quarter turn), v from the equator (0.5) to the pole
    let over = Extent2d::from_bounds(0.0, 0.5, 0.25, 1.0).unwrap();
    ball.to_nurbs(&over).unwrap()
}

/// `octant` with its pole's control points at `at(i)` for the `i`th of them, made again from its points
/// and weights: each stored product is the point times its weight, rounded.
fn octant_to(r: f64, at: impl Fn(usize) -> [f64; 3]) -> NurbsSurface<3> {
    let net = octant(r);
    let (rows, cols) = (net.points().nrows(), net.points().ncols());
    let points = net.points().points().iter().enumerate();
    let points = points
        .map(|(k, &p)| {
            if k % cols + 1 == cols {
                at(k / cols)
            } else {
                p
            }
        })
        .collect();
    NurbsSurface::new(
        net.knot_vector(ParamAxis::U).clone(),
        net.knot_vector(ParamAxis::V).clone(),
        Net::new(rows, cols, points).unwrap(),
        net.weights().cloned(),
    )
    .unwrap()
}

/// Whether the pole's row is one point as numbers, and whether it is one to rounding.
fn pole(n: &NurbsSurface<3>) -> [bool; 2] {
    [
        n.one_point_exactly(ParamAxis::U, n.domain().y_max()),
        n.boundary_collapsed(Boundary::VMax, 0.0).unwrap(),
    ]
}

fn is_ball(read: Option<&Surface>, r: f64) -> bool {
    matches!(read, Some(Surface::Sphere(s)) if (s.radius().mm() - r).abs() < 1e-9)
}

/// An octant whose pole is one point as numbers is its sphere, to the pole: a radius of 4 times any
/// weight is exact, so the stored ratios are equal.
#[test]
fn a_spheres_octant_is_its_sphere() {
    let net = octant_to(4.0, |_| [0.0, 0.0, 4.0]);
    assert_eq!(pole(&net), [true, true]);
    let read = read(net);
    assert!(is_ball(read.as_ref(), 4.0), "{read:?}");
}

/// Row `PF6664`: a Boolean writes a face as the sphere in the net's place, side and all, so a face that
/// reaches a pole beside which the net's side is not proved keeps its net. At a radius of 5 the pole's
/// control points are one point, and their products with the weights are rounded, so the stored ratios
/// differ; with the points on the far side of the axis the net does face the other way beside
/// the pole. A face that stops short of the pole is the sphere in both: its side is proved there.
#[test]
fn a_face_at_a_pole_that_is_a_point_by_rounding_keeps_its_net() {
    let e = 5.0 * f64::EPSILON;
    let own = octant_to(5.0, |_| [0.0, 0.0, 5.0]);
    let turned = octant_to(5.0, |i| match i {
        0 => [-e, 0.0, 5.0],
        1 => [-e, -e, 5.0],
        _ => [0.0, -e, 5.0],
    });
    for net in [own, turned] {
        assert_eq!(pole(&net), [false, true]);
        assert_eq!(read(net.clone()), None);
        let d = net.domain();
        let to = d.y_min() + 0.999 * (d.y_max() - d.y_min());
        let short = Extent2d::from_bounds(d.x_min(), d.y_min(), d.x_max(), to).unwrap();
        let read = read_over(net, short);
        assert!(is_ball(read.as_ref(), 5.0), "{read:?}");
    }
}

#[test]
fn an_ellipsoids_octant_within_the_zone_keeps_its_net() {
    let net = octant(5.0);
    let stretched = net.points().map(|&[x, y, z]| [x, y, z * (1.0 + 2e-7)]);
    let net = net.with_points(stretched).unwrap();
    assert_eq!(read(net), None);
}
