// Written for solidcorex. Apache-2.0.
//! Truth for the coaxial pairs: the answer does not depend on which surface is asked first
//! (PF2605). Two copies of one surface are one surface either way round; two surfaces that
//! really cross at a shared height cross there either way round.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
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

/// D138 (PF8382; PF3843 before PF5236): two coaxial frusta (`tan a = 3/10`, the inner `w` in from
/// the outer at every height) stand `w cos a` apart square to their walls: one surface under a
/// 1e-5 resolution where that is within it (`w` 1.04e-5, 9.96e-6 apart), two where it is past
/// (1.05e-5, 1.0057e-5 apart). Two cones to one apex the same at their base (`tan a = 1/2`:
/// 1.11e-5, 9.93e-6 apart; 1.13e-5, 1.011e-5 apart). Either way round.
#[test]
fn coaxial_cones_are_one_by_their_gap_square_to_the_walls() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let at = |a: &Surface, b: &Surface| {
        let e = ext([0.0, 1.0], [0.0, 10.0]);
        let ab = kind(&intersect(a, &e, b, &e, [t, t], res));
        assert_eq!(ab, kind(&intersect(b, &e, a, &e, [t, t], res)), "order");
        ab
    };
    let outer = frustum(0.0, 5.0, 2.0, 10.0);
    for (w, one) in [(9.9e-6, true), (1.04e-5, true), (1.05e-5, false)] {
        let inner = frustum(0.0, 5.0 - w, 2.0 - w, 10.0);
        assert_eq!(
            matches!(at(&outer, &inner), Kind::Coincident(_)),
            one,
            "frusta w {w:e}"
        );
    }
    let outer = frustum(0.0, 5.0, 0.0, 10.0);
    for (w, one) in [(1.01e-5, true), (1.11e-5, true), (1.13e-5, false)] {
        let inner = frustum(0.0, 5.0 - w, 0.0, 10.0);
        assert_eq!(
            matches!(at(&outer, &inner), Kind::Coincident(_)),
            one,
            "apex w {w:e}"
        );
    }
}

/// PF8381, D138: two coaxial cones of one slope are one within the resolution square to their
/// walls and apart past it, by one measure: answered at once at every gap, never handed to the
/// general intersector to look for a crossing that is not there.
#[test]
fn coaxial_cones_of_one_slope_are_one_or_apart_in_closed_form() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let e = ext([0.0, 1.0], [0.0, 3.0]);
    // slope (tan of the half angle); the gap square to the walls, in resolutions
    for k in [0.2_f64, 1.0, 3.0] {
        for (g, one) in [
            (0.5, true),
            (0.72, true),
            (0.99, true),
            (1.01, false),
            (1.5, false),
        ] {
            let w = g * 1e-5 * (1.0 + k * k).sqrt();
            let outer = frustum(0.0, 5.0, 5.0 + 3.0 * k, 3.0);
            let inner = frustum(0.0, 5.0 - w, 5.0 - w + 3.0 * k, 3.0);
            for (a, b) in [(&outer, &inner), (&inner, &outer)] {
                let got = intersect(a, &e, b, &e, [t, t], res);
                let right = match &got {
                    Closed::Solved(Intersection::Coincident(_)) => one,
                    Closed::Solved(Intersection::Empty) => !one,
                    _ => false,
                };
                assert!(right, "slope {k} gap {g}: {got:?}");
            }
        }
    }
}

/// D138: two coaxial cones of unequal slopes are one only where they stand within the resolution
/// at both ends of the heights they share, square to the walls.
#[test]
fn coaxial_cones_of_unequal_slopes_are_one_by_their_widest_gap() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let e = ext([0.0, 1.0], [0.0, 3.0]);
    let level = 1e-5 * 2.0_f64.sqrt();
    let outer = frustum(0.0, 5.0, 8.0, 3.0);
    // the gaps at the foot and at the top, in resolutions
    for (g, one) in [
        ([0.5, 0.99], true),
        ([0.99, 0.1], true),
        ([0.5, 1.01], false),
        ([1.01, 0.5], false),
    ] {
        let inner = frustum(0.0, 5.0 - g[0] * level, 8.0 - g[1] * level, 3.0);
        for (a, b) in [(&outer, &inner), (&inner, &outer)] {
            let got = intersect(a, &e, b, &e, [t, t], res);
            assert_eq!(
                matches!(got, Closed::Solved(Intersection::Coincident(_))),
                one,
                "{g:?}: {got:?}"
            );
        }
    }
}

/// PF8381 (review 1268M): two cones of one slope, 5, whose radii part by 2e-5, cross where the
/// second is turned 6e-7 rad about their shared origin: its walls at height 0.05 stand 1.08e-5
/// outside the first on one side and 5.08e-5 inside on the other. Snapped onto one axis the two
/// are parallel, 3.9e-6 apart square to the walls; that says nothing of the pair, whichever is
/// asked first. Ten times farther in, the turn does not reach across and they are apart.
#[test]
fn steep_cones_that_cross_by_a_tilt_are_not_answered_as_apart() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let e = ext([0.0, 1.0], [0.0, 0.1]);
    let half = fmath::atan(5.0);
    let at = |r: f64, tilt: f64| -> Surface {
        let (s, c) = fmath::sin_cos(tilt);
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(s, 0.0, c),
            Vec3::new(c, 0.0, -s),
        )
        .unwrap();
        Cone::new(frame, mm(r), half, Sense::Forward)
            .unwrap()
            .into()
    };
    let outer = at(10.0, 0.0);
    for (by, tilt, apart) in [(2e-5, 6e-7, false), (2e-4, 6e-7, true), (2e-4, 0.0, true)] {
        let inner = at(10.0 - by, tilt);
        let field = |x: f64, z: f64| x.abs() - 10.0 - 5.0 * z;
        let ends = [0.0, 0.5].map(|u| {
            let Surface::Cone(k) = &inner else {
                panic!("a cone");
            };
            let p = k.point(Point2::new(u, 0.05));
            field(p.x, p.z)
        });
        assert_eq!(ends[0] * ends[1] < 0.0, !apart, "{ends:?}");
        for (a, b) in [(&outer, &inner), (&inner, &outer)] {
            let got = intersect(a, &e, b, &e, [t, t], res);
            let empty = matches!(got, Closed::Solved(Intersection::Empty));
            assert_eq!(empty, apart, "by {by:e} tilt {tilt:e}: {got:?}");
        }
    }
}

/// PF3112: a line a hair into a circle, under a 1e-5 tolerance. A ball's circle (`contact`
/// false, the pin's `Sphere::intersect_with_cone`) is crossed twice where the crossings lie
/// more than the tolerance apart (3e-6 deep into radius 5: 1.1e-2 apart), and touched once
/// where they lie within it (1e-12 deep: 6.3e-6 apart); a torus's tube (`contact` true, the
/// pin's `revolved_contact_tol`) is touched once at any depth within the tolerance.
#[test]
fn a_line_a_hair_into_a_ball_s_circle_crosses_it_twice_and_a_tube_s_once() {
    use scx_num::vector2d::{Point2, Vec2};

    use super::super::Contact::{Tangent, Transversal};
    use super::{Meet, line_circle};

    let tol = 1e-5;
    let ask = |depth: f64, contact: bool| -> Vec<(Point2, super::super::Contact)> {
        let r = 5.0;
        let line = Point2::new(r - depth, 0.0);
        match line_circle(
            line,
            Vec2::new(0.0, 1.0),
            None,
            Point2::new(0.0, 0.0),
            r,
            contact,
            tol,
            tol,
        ) {
            Some(Meet::Points(p)) => p,
            _ => panic!("{depth} {contact}: no points"),
        }
    };
    let two = ask(3e-6, false);
    assert_eq!(two.len(), 2, "{two:?}");
    assert!(two.iter().all(|(_, c)| *c == Transversal));
    assert!((two[1].0.y - two[0].0.y - 2.0 * (2.0 * 5.0 * 3e-6f64).sqrt()).abs() < 1e-8);
    let one = ask(1e-12, false);
    assert!(matches!(one.as_slice(), [(_, Tangent)]), "{one:?}");
    let tube = ask(3e-6, true);
    assert!(matches!(tube.as_slice(), [(_, Tangent)]), "{tube:?}");
}
