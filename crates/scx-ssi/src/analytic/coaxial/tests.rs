// Written for solidcorex. Apache-2.0.
//! Truth for the coaxial pairs: the answer does not depend on which surface is asked first
//! (PF2605). Two copies of one surface are one surface either way round; two surfaces that
//! really cross at a shared height cross there either way round.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cone, Cylinder, Sphere, Surface, Torus};

use super::super::{Intersection, intersect};

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn ext(u: [f64; 2], v: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap()
}

/// The frustum from radius `r0` at height `z` to `r1` a height `h` above, as
/// `scx_testkit`'s `made::cone` writes its wall (the pin's signed half angle).
fn frustum(z: f64, r0: f64, r1: f64, h: f64) -> Surface {
    let half = fmath::atan((r1 - r0) / h);
    Surface::Cone(Cone::new(up([0.0, 0.0, z]), mm(r0), half, Sense::Forward).unwrap())
}

/// What a closed form answered, with its count of pieces.
#[derive(Debug, PartialEq, Eq)]
enum Kind {
    General,
    Empty,
    Coincident(usize),
    Pieces(usize, usize),
    Mixed,
}

fn kind(x: &Closed<Intersection>) -> Kind {
    match x {
        Closed::Solved(Intersection::Empty) => Kind::Empty,
        Closed::Solved(Intersection::Coincident(o)) => Kind::Coincident(o.len()),
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            Kind::Pieces(curves.len(), points.len())
        }
        Closed::Solved(Intersection::Mixed { .. }) => Kind::Mixed,
        _ => Kind::General,
    }
}

/// Both orders, at the boolean's usual reach: the same answer, returned.
fn both_ways(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Kind {
    let t = Accuracy::new(mm(1e-7)).unwrap();
    let res = Resolution::new(mm(1e-9)).unwrap();
    let ab = kind(&intersect(a, ae, b, be, [t, t], res));
    let ba = kind(&intersect(b, be, a, ae, [t, t], res));
    assert_eq!(ab, ba, "the answer depends on the order");
    ab
}

/// PF2605: the ring's outer wall `rho = 14 - z / 5` from z -2 to 0, and the tab's from z 0
/// to 1, the same cone written from two frames (half angles 9e-16 apart): one cone either
/// way round, the long extent first or the short.
#[test]
fn two_copies_of_one_cone_met_at_a_height_are_one_cone_either_way_round() {
    let ring = frustum(-2.0, 14.4, 14.0, 2.0);
    let tab = frustum(0.0, 14.0, 13.8, 1.0);
    let (re, te) = (ext([0.0, 1.0], [0.0, 2.0]), ext([0.0, 0.1], [0.0, 1.0]));
    assert!(matches!(
        both_ways(&ring, &re, &tab, &te),
        Kind::Coincident(_)
    ));
    // Overlapping heights too.
    let te = ext([0.0, 0.1], [-1.0, 1.0]);
    assert!(matches!(
        both_ways(&ring, &re, &tab, &te),
        Kind::Coincident(_)
    ));
}

/// Two cones that really cross at the height their extents share (`rho = 14 - z / 5` below
/// z 0, `rho = 14 - 2 z / 5` above): the circle of radius 14 there, either way round.
#[test]
fn two_cones_crossing_where_their_extents_meet_cross_either_way_round() {
    let below = frustum(-2.0, 14.4, 14.0, 2.0);
    let above = frustum(0.0, 14.0, 13.6, 1.0);
    let (be, ae) = (ext([0.0, 1.0], [0.0, 2.0]), ext([0.0, 1.0], [0.0, 1.0]));
    assert_eq!(both_ways(&below, &be, &above, &ae), Kind::Pieces(1, 0));
}

/// A cone narrowing up from the top rim of a cylinder of its radius: a crease circle,
/// either way round.
#[test]
fn a_cone_on_a_cylinder_s_rim_creases_either_way_round() {
    let wall =
        Surface::Cylinder(Cylinder::new(up([0.0, 0.0, -2.0]), mm(14.0), Sense::Forward).unwrap());
    let cone = frustum(0.0, 14.0, 13.8, 1.0);
    let (we, ce) = (ext([0.0, 1.0], [0.0, 2.0]), ext([0.0, 1.0], [0.0, 1.0]));
    assert_eq!(both_ways(&wall, &we, &cone, &ce), Kind::Pieces(1, 0));
}

/// Copies of one cylinder, sphere and torus written from frames a rounding apart: one
/// surface either way round.
#[test]
fn copies_of_a_cylinder_a_sphere_and_a_torus_are_one_surface_either_way_round() {
    let cyl = |z: f64| {
        Surface::Cylinder(Cylinder::new(up([0.0, 0.0, z]), mm(14.0), Sense::Forward).unwrap())
    };
    let (le, se) = (ext([0.0, 1.0], [0.0, 2.0]), ext([0.0, 0.1], [0.0, 1.0]));
    assert!(matches!(
        both_ways(&cyl(-2.0), &le, &cyl(0.0), &se),
        Kind::Coincident(_)
    ));

    let ball =
        |x: f64| Surface::Sphere(Sphere::new(up([x, 0.0, 0.0]), mm(5.0), Sense::Forward).unwrap());
    let (we, pe) = (ext([0.0, 1.0], [0.0, 1.0]), ext([0.0, 0.2], [0.4, 0.6]));
    assert!(matches!(
        both_ways(&ball(0.0), &we, &ball(1e-13), &pe),
        Kind::Coincident(_)
    ));

    let ring = |z: f64| {
        Surface::Torus(Torus::new(up([0.0, 0.0, z]), mm(10.0), mm(2.0), Sense::Forward).unwrap())
    };
    let (we, pe) = (ext([0.0, 1.0], [0.0, 1.0]), ext([0.0, 0.2], [0.0, 0.3]));
    assert!(matches!(
        both_ways(&ring(0.0), &we, &ring(1e-13), &pe),
        Kind::Coincident(_)
    ));
}

/// PF2749: a cylinder snapped onto another's axis is one surface with it only where the
/// meridians stay one within the tolerance less the snap's move. A bore of radius `1.5 + e`
/// `d` off the axis of a radius 1.5 hole stands `d + e` from it on the far side: one surface
/// at `d = e = 4e-6` under a 1e-5 tolerance, but not at `6e-6` (1.2e-5 apart there), where
/// the two walls touch along one line (internally tangent: `d` is the radii's difference).
#[test]
fn a_cylinder_snapped_onto_an_axis_is_one_surface_only_within_the_tolerance_less_the_snap() {
    let t = Accuracy::new(mm(1e-5)).unwrap();
    let res = Resolution::new(mm(1e-9)).unwrap();
    let hole =
        Surface::Cylinder(Cylinder::new(up([0.0, 0.0, 0.0]), mm(1.5), Sense::Forward).unwrap());
    let he = ext([0.0, core::f64::consts::TAU * 1.5], [0.0, 1.0]);
    let bore = |d: f64| {
        let r = 1.5 + d;
        let s = Surface::Cylinder(Cylinder::new(up([d, 0.0, 0.0]), mm(r), Sense::Forward).unwrap());
        (s, ext([0.0, core::f64::consts::TAU * r], [0.0, 1.0]))
    };
    let ask = |d: f64| {
        let (b, be) = bore(d);
        let ab = kind(&intersect(&hole, &he, &b, &be, [t, t], res));
        let ba = kind(&intersect(&b, &be, &hole, &he, [t, t], res));
        assert_eq!(ab, ba, "{d}: the answer depends on the order");
        ab
    };
    assert!(matches!(ask(4e-6), Kind::Coincident(_)));
    for d in [6e-6, 8e-6] {
        let got = ask(d);
        assert!(
            !matches!(got, Kind::Coincident(_) | Kind::Mixed),
            "{d}: {got:?}"
        );
    }
}
