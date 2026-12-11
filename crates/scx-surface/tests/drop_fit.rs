// Written for solidcorex. Apache-2.0.
//! [`fit_drop`] (PF2963) against the closed-form foot: a circle dropped square onto a
//! cylinder (the pin's slot ends, `solidcore-ops/tests/trim.rs`), onto a sphere and onto a
//! ring torus, sampled densely: each fitted point within the approximation tolerance of the
//! exact foot of the source's point at the same parameter, and on the surface. A whole circle
//! drops to a closed curve that leaves and reaches its seam along one tangent. A curve through
//! a cylinder's axis and a cone are refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, TAU};

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Cone, CurveKind, Cylinder, DropFitError, Projected, Sphere, Surface, SurfaceKind, Torus,
    fit_drop,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn res() -> Resolution {
    Resolution::new(mm(1e-6)).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn world() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

fn circle(o: Point3, axis: Vec3, r: f64) -> Curve {
    Circle::new(Frame::new(o, axis, Vec3::X).unwrap(), mm(r), Sense::Forward)
        .unwrap()
        .into()
}

fn fit(c: &Curve, e: Extent1d, s: &Surface) -> Result<Projected, DropFitError> {
    fit_drop(c, e, s, res(), &mut Budget::unlimited(), &Stop::new())
}

/// The largest distance, over 2001 even parameters of `e`, between the fit's point and
/// `foot` of the source's point at the same parameter.
fn worst(c: &Curve, e: Extent1d, d: &Projected, foot: impl Fn(Point3) -> Point3) -> f64 {
    assert_eq!((d.extent, d.from), (e, e));
    (0..=2000)
        .map(|i| {
            let t = e.min() + e.length() * f64::from(i) / 2000.0;
            let image = d.curve.point(d.kept.unwrap().apply(t));
            (image - foot(c.point(t))).length()
        })
        .fold(0.0, f64::max)
}

/// The cylinder of radius `r` about z: the foot keeps the height and the angle.
fn cylinder_foot(r: f64) -> impl Fn(Point3) -> Point3 {
    move |q: Point3| {
        let rho = q.x.hypot(q.y);
        p(r * q.x / rho, r * q.y / rho, q.z)
    }
}

/// The pin's slot ends: half circles of radius 3 in the plane y = 20 (and 40), about z = 28,
/// dropped onto the cylinder of radius 10 about z. The drop lies within the approximation
/// tolerance of the exact foot at every sampled parameter.
#[test]
fn a_slot_end_drops_onto_a_cylinder_within_the_approximation_tolerance() {
    let s = Surface::Cylinder(Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap());
    let aim = res().approx().mm();
    for d in [20.0, 40.0] {
        let c = circle(p(0.0, d, 28.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
        let e = ext(0.0, PI);
        let dropped = fit(&c, e, &s).unwrap();
        let gap = worst(&c, e, &dropped, cylinder_foot(10.0));
        assert!(gap <= aim, "d {d}: {gap}");
    }
}

/// A whole circle drops to a closed curve: its ends meet, along one tangent.
#[test]
fn a_whole_circle_drops_to_a_closed_curve() {
    let s = Surface::Cylinder(Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap());
    let c = circle(p(0.0, 20.0, 20.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
    let e = ext(0.0, TAU);
    let dropped = fit(&c, e, &s).unwrap();
    assert!(worst(&c, e, &dropped, cylinder_foot(10.0)) <= res().approx().mm());
    let Curve::Nurbs(n) = &dropped.curve else {
        panic!("{:?}", dropped.curve)
    };
    let (a, b) = (n.domain().min(), n.domain().max());
    assert!((dropped.curve.point(a) - dropped.curve.point(b)).length() <= 1e-12);
    let start = dropped.curve.jet::<1>(a, Approach::Above).d[0];
    let end = dropped.curve.jet::<1>(b, Approach::Below).d[0];
    let turn = start.cross(end).length() / (start.length() * end.length());
    assert!(turn <= 1e-9, "{turn}");
}

/// Onto a sphere of radius 5: the foot is along the line from the centre.
#[test]
fn a_circle_drops_onto_a_sphere_along_its_radii() {
    let s = Surface::Sphere(Sphere::new(world(), mm(5.0), Sense::Forward).unwrap());
    let c = circle(p(1.0, 2.0, 7.0), Vec3::new(0.3, 0.0, 1.0), 4.0);
    let e = ext(0.0, TAU);
    let dropped = fit(&c, e, &s).unwrap();
    let foot = |q: Point3| {
        let k = 5.0 / (q - p(0.0, 0.0, 0.0)).length();
        p(q.x * k, q.y * k, q.z * k)
    };
    assert!(worst(&c, e, &dropped, foot) <= res().approx().mm());
}

/// Onto the ring torus of radii 5 and 2 about z: the foot is on the meridian circle of the
/// source point's half-plane, along the line from that circle's centre. Checked against the
/// torus's own implicit equation too: `(rho - 5)^2 + z^2 = 4` at every fitted point, within
/// the tolerance.
#[test]
fn a_line_drops_onto_a_ring_torus_on_its_meridians() {
    let s = Surface::Torus(Torus::new(world(), mm(5.0), mm(2.0), Sense::Forward).unwrap());
    let c: Curve = Line::new(p(-8.0, -3.0, 4.0), Vec3::new(16.0, 2.0, -1.0))
        .unwrap()
        .into();
    let e = ext(0.0, 1.0);
    let dropped = fit(&c, e, &s).unwrap();
    let foot = |q: Point3| {
        let rho = q.x.hypot(q.y);
        let centre = p(5.0 * q.x / rho, 5.0 * q.y / rho, 0.0);
        let d = q - centre;
        centre + d * (2.0 / d.length())
    };
    let aim = res().approx().mm();
    assert!(worst(&c, e, &dropped, foot) <= aim);
    for i in 0..=200 {
        let q = dropped.curve.point(f64::from(i) / 200.0);
        let off = ((q.x.hypot(q.y) - 5.0).hypot(q.z) - 2.0).abs();
        assert!(off <= aim, "{i}: {off}");
    }
}

/// A circle through the cylinder's axis has no single foot there; a cone takes no fit here.
#[test]
fn a_curve_through_the_axis_and_a_cone_are_refused() {
    let s = Surface::Cylinder(Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap());
    let through = circle(p(3.0, 0.0, 5.0), Vec3::new(0.0, 1.0, 0.0), 3.0);
    assert_eq!(
        fit(&through, ext(0.0, TAU), &s),
        Err(DropFitError::NoSingleFoot)
    );
    let cone = Surface::Cone(Cone::new(world(), mm(4.0), 0.3, Sense::Forward).unwrap());
    let c = circle(p(0.0, 20.0, 5.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
    assert_eq!(
        fit(&c, ext(0.0, PI), &cone),
        Err(DropFitError::NoFitter {
            curve: CurveKind::Circle,
            surface: SurfaceKind::Cone
        })
    );
}
