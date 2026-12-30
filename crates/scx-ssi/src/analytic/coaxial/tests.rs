// Written for solidcorex. Apache-2.0.
//! Truth for the coaxial pairs: the answer does not depend on which surface is asked first
//! (PF2605). Two copies of one surface are one surface either way round; two surfaces that
//! really cross at a shared height cross there either way round.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_curve::Curve;
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cone, Cylinder, Sphere, Surface, Torus};

use super::super::{Intersection, Rims, intersect, intersect_rims};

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

/// PF11682: two round walls whose axes meet at height 0 and lean apart by `lean`. Over the one unit
/// of height both reach they stand up to `lean` apart, though the longer one runs 100 high: one
/// surface where that is within the 1e-5 resolution, over just that unit, and two walls where it is
/// not. The short wall below or beside the start of the long one shares a rim with it at the most. So
/// for walls that face each other, a post's and a hole's; two that face one way cross, as before.
#[test]
fn walls_that_lean_by_a_hair_are_one_over_the_heights_both_reach() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let r = 2.0;
    let round = core::f64::consts::TAU * r;
    let faced = |facing| Rims {
        facing,
        ..Rims::default()
    };
    let long =
        Surface::Cylinder(Cylinder::new(up([0.0, 0.0, 0.0]), mm(r), Sense::Forward).unwrap());
    let le = ext([0.0, round], [0.0, 100.0]);
    let short = |lean: f64, z: f64, dir: f64| {
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(lean * dir, 0.0, dir),
            Vec3::new(1.0, 0.0, -lean),
        )
        .unwrap();
        let s = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
        let v = if dir > 0.0 {
            [z, z + 1.0]
        } else {
            [-z - 1.0, -z]
        };
        (s, ext([0.0, round], v))
    };
    let ask = |lean: f64, z: f64, dir: f64| {
        let (s, se) = short(lean, z, dir);
        // (leaning 1e-6 or less, the short one moved onto the long one's axis moves by less than the
        // resolution, and the two were one already)
        let one_way = intersect_rims(&long, &le, &s, &se, [t, t], res, faced(false));
        assert!(
            lean < 2e-6 || !matches!(kind(&one_way), Kind::Coincident(_)),
            "{lean:e} {z}: one wall, though both face one way"
        );
        let ab = intersect_rims(&long, &le, &s, &se, [t, t], res, faced(true));
        let ba = intersect_rims(&s, &se, &long, &le, [t, t], res, faced(true));
        assert_eq!(
            kind(&ab),
            kind(&ba),
            "{lean:e} {z}: the answer depends on the order"
        );
        ab
    };
    for dir in [1.0, -1.0] {
        for lean in [1e-7, 1e-6, 5e-6, 9e-6, 9.9e-6] {
            let Closed::Solved(Intersection::Coincident(o)) = ask(lean, 0.0, dir) else {
                panic!("{lean:e}: not one wall");
            };
            // the whole of the short wall, and as much of the long one
            let area = |p: &[Point2]| {
                let next = p.iter().cycle().skip(1);
                let twice: f64 = p.iter().zip(next).map(|(a, b)| a.x * b.y - a.y * b.x).sum();
                0.5 * twice.abs()
            };
            let (on_long, on_short) = o.iter().fold((0.0, 0.0), |(p, q), o| {
                (p + area(&o.on_a), q + area(&o.on_b))
            });
            for got in [on_long, on_short] {
                assert!((got - round).abs() < 1e-3, "{lean:e}: {got} of {round}");
            }
        }
        // 1.2e-5 apart at the top of the stretch; the same lean ten up, 1.1e-5 apart all along it
        for (lean, z) in [(1.2e-5, 0.0), (1e-6, 10.0)] {
            assert!(
                !matches!(kind(&ask(lean, z, dir)), Kind::Coincident(_)),
                "{lean:e} from {z}: one wall"
            );
        }
        // end to end: a rim and no wall
        if let Closed::Solved(Intersection::Coincident(o)) = ask(9e-6, -1.0, dir) {
            panic!("end to end: {o:?}");
        }
    }
}

/// PF11682: how much of two walls that face each other is shared is counted on both, and without the
/// room their ends are given. A wall `long` high that leans 9e-6 beside one 100 high: their heights
/// slide by 1.8e-5 on a radius of 2, and with the resolution four times that is 1.12e-4.
#[test]
fn a_wall_too_short_to_tell_is_read_alike_in_both_orders() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let faced = Rims {
        facing: true,
        ..Rims::default()
    };
    let round = core::f64::consts::TAU * 2.0;
    let wall = |z: Vec3, x: Vec3| {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
        Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap())
    };
    let tall = wall(Vec3::Z, Vec3::X);
    let te = ext([0.0, round], [0.0, 100.0]);
    let low = wall(Vec3::new(9e-6, 0.0, 1.0), Vec3::new(1.0, 0.0, -9e-6));
    for (long, one) in [
        (6e-5, false),
        (9e-5, false),
        (1e-4, false),
        (1.1e-4, false),
        (1.2e-4, true),
        (1e-3, true),
    ] {
        let le = ext([0.0, round], [0.0, long]);
        let ab = intersect_rims(&tall, &te, &low, &le, [t, t], res, faced);
        let ba = intersect_rims(&low, &le, &tall, &te, [t, t], res, faced);
        for got in [ab, ba] {
            assert_eq!(
                matches!(kind(&got), Kind::Coincident(_)),
                one,
                "{long:e} long: {got:?}"
            );
        }
    }
}

/// A cylinder leaning `angle` about y through the origin, its own origin `out` down its axis, over a
/// whole turn and the heights `h` from the origin; `turned`, its axis runs the other way.
fn leaning(angle: f64, r: f64, out: f64, h: [f64; 2], turned: bool) -> (Surface, Extent2d) {
    let along = Vec3::new(fmath::sin(angle), 0.0, fmath::cos(angle));
    let zero = Point3::new(0.0, 0.0, 0.0);
    let n = Frame::new(zero, along, Vec3::Y).unwrap().z().as_vec();
    let (way, v) = if turned {
        (along * -1.0, [-(out + h[1]), -(out + h[0])])
    } else {
        (along, [out + h[0], out + h[1]])
    };
    let f = Frame::new(zero - n * out, way, Vec3::Y).unwrap();
    let s = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
    (s, ext([0.0, core::f64::consts::TAU * r], v))
}

/// The two at the resolution, in both orders, facing each other or not.
fn in_both_orders(
    a: &(Surface, Extent2d),
    b: &(Surface, Extent2d),
    facing: bool,
) -> [Closed<Intersection>; 2] {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let rims = Rims {
        facing,
        ..Rims::default()
    };
    [(a, b), (b, a)].map(|(p, q)| intersect_rims(&p.0, &p.1, &q.0, &q.1, [t, t], res, rims))
}

/// PF12137: two walls that face each other are one where they stay within the resolution over the
/// heights both have, and two where they do not, whichever comes first. One is 100 high, the other
/// `high` and leaning by `lean`, `wider` than the first; at its top the axes part by `lean * high`, and
/// that with the radii's difference is how far apart they stand. Three of them stand clear of each other
/// all round (the first was one wall in one order and none in the other), one crosses (one wall and no
/// answer).
#[test]
fn walls_that_face_each_other_are_one_or_not_whichever_comes_first() {
    for (lean, wider, high, one) in [
        (1e-6, 2e-6, 1.5, true),
        (1e-6, 3e-6, 5.0, true),
        (4e-6, 3e-6, 0.1, true),
        (1e-6, -8e-6, 1.5, true),
        (1e-6, 9e-6, 1.5, false),
        (1e-6, 1.2e-5, 1.5, false),
        (6e-6, 2e-6, 1.5, false),
        // clear all round, 9.5e-6 from each other at most, but sliding by 6e-5: their step stays
        (3e-5, 8e-6, 0.05, false),
    ] {
        for (angle, out, turned) in [
            (0.0, 0.0, false),
            (-0.25, 0.0, true),
            (-0.25, 65_536.0, false),
            (0.1, 4_294_967_296.0, false),
            (0.1, 8_589_934_592.0, true),
        ] {
            let tall = leaning(angle, 2.0, out, [0.0, 100.0], false);
            let low = leaning(angle + lean, 2.0 + wider, out, [0.0, high], turned);
            // (4e-6 slides walls of 2 by 8e-6, and 2^32 out an axis is stored to 5e-7 across and along:
            // with that the tenth's distance and slide pass the resolution, and it is clear)
            let one = one && !(high < 1.0 && out > 1e6);
            for got in in_both_orders(&tall, &low, true) {
                let what = format!(
                    "{lean:e}, {wider:e} wider, {high} high, at {angle}, {out} out: {got:?}"
                );
                assert_eq!(matches!(kind(&got), Kind::Coincident(_)), one, "{what}");
                if high < 1.0 && !one {
                    assert!(matches!(got, Closed::Solved(Intersection::Empty)), "{what}");
                }
            }
        }
    }
}

/// PF11682: short walls whose own origins lie far down their axes, a tenth high beside one 100 high. All
/// stand within 3.5e-6 of it and slide by 8e-6 at most, so they are one wall with it whether they cross
/// it (3e-7 wider) or stand clear of it all round, in both orders. From 2^33 out the axes, read by
/// taking a height that large off a place, seemed 1.9e-6 apart.
#[test]
fn a_short_wall_far_from_its_origin_is_one_with_the_wall_it_stands_by() {
    for (angle, lean, out, wider) in [
        (0.0, 4e-6, 0.0, 3e-6),
        (0.0, 4e-6, 0.0, 3e-7),
        (0.0, 4e-6, 200_000.0, 3e-6),
        (0.0, 4e-6, 200_000.0, 3e-7),
        (0.1, 1e-6, 4_294_967_296.0, 1e-6),
        (0.1, 1e-6, 4_294_967_296.0, 3e-6),
        (0.1, 1e-6, 8_589_934_592.0, 1e-6),
        (0.1, 1e-6, 8_589_934_592.0, 3e-6),
    ] {
        // (the upright wall of the first four keeps its origin at its foot)
        let far = if angle == 0.0 { 0.0 } else { out };
        let tall = leaning(angle, 2.0, far, [0.0, 100.0], false);
        let low = leaning(angle + lean, 2.0 + wider, out, [0.0, 0.1], false);
        for got in in_both_orders(&tall, &low, true) {
            assert!(
                matches!(kind(&got), Kind::Coincident(_)),
                "{lean:e}, {wider:e} wider, {out} out: {got:?}"
            );
        }
    }
}

/// PF12137: a lean that slides two walls farther than the resolution makes them one only where they are
/// proved to cross. A hole of radius 20 through a plate a tenth thick leans 3e-5, either way, on an
/// upright pin 100 long, and slides by 6e-4. The axes part by 3e-6 at its top, and by 2.982e-6 where both
/// walls stand all round. At 3.012e-6 wider and more every place of the hole's wall is outside the
/// pin, `(20 + d) cos(3e-5) - 0.1 sin(3e-5) > 20`, though by 1e-8 alone: they are not one wall. The pin
/// begins with the plate, or reaches through it.
#[test]
fn walls_that_slide_far_are_one_only_where_they_surely_cross() {
    for (wider, one) in [
        (2.98e-6, true),
        (3.012e-6, false),
        (3.020e-6, false),
        (3.035e-6, false),
        (3.040e-6, false),
        (4e-6, false),
    ] {
        for lean in [3e-5, -3e-5] {
            for pin in [[0.0, 100.0], [-50.0, 50.0]] {
                let tall = leaning(0.0, 20.0, 0.0, pin, false);
                for turned in [false, true] {
                    let low = leaning(lean, 20.0 + wider, 0.0, [0.0, 0.1], turned);
                    for got in in_both_orders(&tall, &low, true) {
                        assert_eq!(
                            matches!(kind(&got), Kind::Coincident(_)),
                            one,
                            "{lean:e}, {wider:e} wider, pin {pin:?}, turned {turned}: {got:?}"
                        );
                    }
                }
            }
        }
    }
}

/// PF12136: how far the axes part is read of the axes as stored, so origins far down them take
/// nothing from it: at 2^33 a height taken off a place rounds by 1.9e-6. Two walls 1.5 high whose axes
/// run side by side, `beside` apart: one within the resolution, not one past it, facing or not.
#[test]
fn how_far_axes_part_is_not_rounded_by_how_far_out_their_origins_are() {
    for out in [0.0, 8_589_934_592.0] {
        for (beside, one) in [(9.9e-6, true), (1.01e-5, false)] {
            let wall = |x: f64, long: f64| {
                let f = up([x, 0.0, -out]);
                let s = Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap());
                (
                    s,
                    ext([0.0, core::f64::consts::TAU * 2.0], [out, out + long]),
                )
            };
            let (a, b) = (wall(0.0, 1.5), wall(beside, 1.5));
            for facing in [false, true] {
                for got in in_both_orders(&a, &b, facing) {
                    assert_eq!(
                        matches!(kind(&got), Kind::Coincident(_)),
                        one,
                        "{beside:e} apart, {out} out: {got:?}"
                    );
                }
            }
        }
    }
}

/// PF12137: a short wall that stands clear inside a long one it leans in, farther from it than the
/// resolution on one side, is told clear whichever comes first.
#[test]
fn a_wall_clear_inside_another_is_clear_whichever_comes_first() {
    let long = leaning(1.3, 2.0, 0.0, [0.0, 100.0], false);
    let short = leaning(1.3 + 1e-7, 2.0 + 9e-6, 0.0, [40.0, 41.5], true);
    for got in in_both_orders(&long, &short, false) {
        assert!(
            matches!(got, Closed::Solved(Intersection::Empty)),
            "{got:?}"
        );
    }
}

/// PF11682: how far two walls that face each other may stand apart and still be one goes by their
/// size. A post in a hole as deep as half its radius, the hole leaning so that they stand `apart` at
/// its end: one wall at half the zone a part of that diameter is read at, two at 4e-6, though that is
/// within the resolution.
#[test]
fn small_walls_are_one_only_within_the_zone_of_their_size() {
    let t = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let faced = Rims {
        facing: true,
        ..Rims::default()
    };
    for (r, zone) in [(0.1, 1e-6), (0.01, 1e-6), (2e-3, 1e-7)] {
        let deep = 0.5 * r;
        let round = core::f64::consts::TAU * r;
        let post =
            Surface::Cylinder(Cylinder::new(up([0.0, 0.0, 0.0]), mm(r), Sense::Forward).unwrap());
        let pe = ext([0.0, round], [0.0, 1000.0 * r]);
        for (apart, one) in [(0.5 * zone, true), (4e-6, false)] {
            let lean = apart / deep;
            let f = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(lean, 0.0, 1.0),
                Vec3::new(1.0, 0.0, -lean),
            )
            .unwrap();
            let hole = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
            let he = ext([0.0, round], [0.0, deep]);
            let got = intersect_rims(&post, &pe, &hole, &he, [t, t], res, faced);
            assert_eq!(
                matches!(kind(&got), Kind::Coincident(_)),
                one,
                "radius {r}, {apart:e} apart: {got:?}"
            );
        }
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

/// PF10175: two walls on one axis or a little off it, one ending `g` below the other's start, are
/// a touch of no width or apart by their least distance, `sqrt(g^2 + max(e - d, 0)^2)` for radii
/// `e` and axes `d` apart, and never left to the general intersector: at the tolerance to a
/// rounding that took seconds, with the axes 3e-6 apart minutes. Either way round, and turned and
/// 1e4 out. A touch's place is within the tolerance on both walls.
#[test]
fn walls_that_end_about_the_tolerance_apart_touch_or_are_apart() {
    const TOL: f64 = 1e-5;
    let res = Resolution::new(mm(TOL)).unwrap();
    let r = 8.0;
    for (o, z) in [
        (Vec3::ZERO, Vec3::new(0.0, 0.0, 1.0)),
        (Vec3::new(1e4, -1e4, 1e4), Vec3::new(1.0, 2.0, 2.0) / 3.0),
    ] {
        let x = Vec3::new(2.0, 1.0, -2.0) / 3.0;
        let wall = |off: f64, up: f64, r: f64, h: f64| {
            let base = Frame::new(Point3::ORIGIN + o, z, x).unwrap();
            let at = base.origin() + *base.x() * off + *base.z() * up;
            let f = Frame::new(at, z, x).unwrap();
            let s = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
            (s, ext([0.0, core::f64::consts::TAU * r], [0.0, h]))
        };
        for g in [
            0.5e-5,
            0.8e-5,
            0.9999e-5,
            1e-5,
            1.000_000_5e-5,
            1.0001e-5,
            1.1e-5,
            1.3e-5,
            2e-5,
        ] {
            for d in [0.0, 1e-9, 3e-6, 6e-6] {
                for e in [0.0, 1e-9, 3e-6] {
                    let (a, ae) = wall(0.0, 0.0, r, 12.5 - g / 2.0);
                    let (b, be) = wall(d, 12.5 + g / 2.0, r + e, 12.5);
                    let tag = format!("g {g} d {d} e {e} at {o:?}");
                    let least = fmath::hypot(g, (e - d).max(0.0));
                    // (the walls as written, 1e4 out, are where they are to 1e-11)
                    let near = 1e-10;
                    for (s, se, t, te) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
                        match intersect(s, se, t, te, [Accuracy::ZERO; 2], res) {
                            Closed::Solved(Intersection::Empty) => {
                                assert!(least > TOL - near, "{tag}: apart at {least}");
                            }
                            Closed::Solved(Intersection::Coincident(met)) => {
                                assert!(least < TOL + near, "{tag}: a touch at {least}");
                                for (p, q) in met.iter().flat_map(|o| o.on_a.iter().zip(&o.on_b)) {
                                    let gap = s.point(*p).distance(t.point(*q));
                                    assert!(gap < TOL + near, "{tag}: a place at {gap}");
                                }
                                assert!(!met.iter().any(|o| o.has_width(s, TOL)), "{tag}");
                            }
                            other => panic!("{tag}: {other:?}"),
                        }
                    }
                }
            }
        }
    }
}

/// PF10175: the same two walls 2.6e10 out answer as at home, either way round. Their axes lean to
/// each other by 8e-5 and one starts just above the other's end. Read off places in space, where
/// numbers are 3.8e-6 apart, a pair whose walls cross was a touch and one 9.2e-6 apart was `Empty`.
/// Leaving a pair to the general intersector is no wrong answer.
#[test]
fn leaning_walls_far_out_keep_their_crossing_and_their_touch() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let t = 4e-5;
    let ask = |far: f64, e: f64, g: f64| {
        let wall = |t: f64, r: f64, v: [f64; 2]| {
            let (z, x) = (Vec3::new(t, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let f = Frame::new(Point3::new(far, 0.0, 0.0), z, x).unwrap();
            let s = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
            (s, ext([0.0, core::f64::consts::TAU * r], v))
        };
        let (a, ae) = wall(t, 1.0 + e, [0.23, 0.235]);
        let (b, be) = wall(-t, 1.0, [0.235 + g, 0.236]);
        let acc = [Accuracy::ZERO; 2];
        [
            kind(&intersect(&a, &ae, &b, &be, acc, res)),
            kind(&intersect(&b, &be, &a, &ae, acc, res)),
        ]
    };
    for far in [0.0, 25_769_803_776.0] {
        for got in ask(far, 18e-6, 70e-6) {
            let kept = matches!(got, Kind::Pieces(1.., _) | Kind::General);
            assert!(kept, "a crossing {far} out: {got:?}");
            assert!(far > 0.0 || got != Kind::General, "at home: {got:?}");
        }
        for got in ask(far, 28e-6, 80e-6) {
            let kept = matches!(got, Kind::Coincident(_) | Kind::General);
            assert!(kept, "9.2e-6 apart {far} out: {got:?}");
        }
    }
}

/// PF10175: a patch written so many turns round that one turn more is the same number is left
/// open by the least distance, not stepped through turn by turn.
#[test]
fn walls_written_past_the_last_turn_are_left_open() {
    let wall = |z: f64| {
        let s =
            Surface::Cylinder(Cylinder::new(up([0.0, 0.0, z]), mm(8.0), Sense::Forward).unwrap());
        let e = ext([0.0, core::f64::consts::TAU * 8.0], [0.0, 1.0]);
        let r = super::Revolution::of(&s, &e).unwrap();
        (s, r)
    };
    let ((a, ra), (b, mut rb)) = (wall(0.0), wall(1.0 + 1e-5));
    let near = |rb: &super::Revolution| super::Sides::new(&ra, rb, 1e-5, 0.0).nearest(&a, &b);
    assert!(near(&rb).is_some());
    rb.around = [1e17, 1e17 + 16.0];
    assert!(near(&rb).is_none());
}

/// PF10175: half a cone and the other half of a cylinder, their axes a hundredth apart both ways,
/// cross in two arcs inside both trims, where the cone's radius passes the cylinder's halfway up.
/// The radii at the foot, 0.5 apart, made that `Empty`. The general intersector may be asked.
#[test]
fn a_cone_and_a_cylinder_on_opposite_halves_keep_their_crossing() {
    use core::f64::consts::PI;
    let res = Resolution::new(mm(1e-5)).unwrap();
    let k = Cone::new(up([0.0; 3]), mm(1.5), fmath::atan(-1.0), Sense::Forward).unwrap();
    let c = Cylinder::new(up([0.01, 0.01, 0.0]), mm(1.0), Sense::Forward).unwrap();
    let half = |s: &Surface, u: [f64; 2]| {
        let at = |u: f64, v: f64| match s {
            Surface::Cone(k) => k.from_step(Point2::new(u, v)),
            Surface::Cylinder(k) => k.from_step(Point2::new(u, v)),
            _ => panic!("a wall"),
        };
        let (p, q) = (at(u[0], 0.0), at(u[1], 1.0));
        ext([p.x.min(q.x), p.x.max(q.x)], [p.y.min(q.y), p.y.max(q.y)])
    };
    // A place of the crossing on each side, by hand: on the cone at y > 0, on the cylinder below
    // its own axis, and off every end.
    for side in [-1.0, 1.0] {
        let y = 0.005_f64;
        let x = 0.01 + side * (1.0 - (y - 0.01) * (y - 0.01)).sqrt();
        let z = 1.5 - fmath::hypot(x, y);
        assert!(y > 0.0 && y < 0.01 && (z - 0.5).abs() < 0.02, "{x} {z}");
    }
    let (a, b) = (Surface::Cone(k), Surface::Cylinder(c));
    let (ae, be) = (half(&a, [0.0, PI]), half(&b, [PI, 2.0 * PI]));
    for (s, se, t, te) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
        let got = kind(&intersect(s, se, t, te, [Accuracy::ZERO; 2], res));
        let kept = matches!(got, Kind::Pieces(1.., _) | Kind::General);
        assert!(kept, "{got:?}");
    }
}

/// PF10175: a cone all but flat (`k` about 1e12, radii 1 to 3 over its piece) and a cylinder that
/// ends 5e-6 below it, 5e-5 off its axis: two places 5e-6 apart, and `Empty` by a foot rounded to a
/// height. Cones are left to the earlier readings.
#[test]
fn a_flat_cone_near_a_cylinders_end_is_not_told_apart() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let angle = fmath::atan(1e12);
    let k = fmath::tan(angle);
    let cone = Cone::new(up([0.0; 3]), mm(k + 1.0), angle, Sense::Forward).unwrap();
    let r = 1.114_307_812_5;
    let cylinder = Cylinder::new(up([-5e-5, 0.0, 0.0]), mm(r), Sense::Forward).unwrap();
    // The witness: a place of each at angle 0.
    let on_cone = cone.point(cone.from_step(Point2::new(0.0, -1.0 + 1029.0 * 0.5 * f64::EPSILON)));
    let on_wall = cylinder.point(cylinder.from_step(Point2::new(0.0, -1.000_005)));
    let near = on_cone.distance(on_wall);
    assert!(near < 0.95e-5, "{near}");
    let (a, b) = (Surface::Cone(cone), Surface::Cylinder(cylinder));
    let ae = ext([0.0, 1.0], [-1.0, -1.0 + 2.0 / k]);
    let be = ext([0.0, core::f64::consts::TAU * r], [-1.1, -1.000_005]);
    for (s, se, t, te) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
        let got = kind(&intersect(s, se, t, te, [Accuracy::ZERO; 2], res));
        assert!(got != Kind::Empty, "{got:?}");
    }
}

/// PF10961 (PR #1071): a post of radius 10 whose axis stands `d` off the axis of the wall it
/// crosses, a cone of 45 degrees (`rho + h = 26.25`) or a ball of radius 12. The crossing rises
/// and falls round the axis, and the circle given for it is off one of the walls: it states at
/// least how far, and no more than the offset asks for. How far out the two stand, along their
/// axis or square to it, changes nothing: a rounding of the place that is not theirs is not in it.
/// Two axes that are one give a circle that states nothing.
///
/// The distances are read of the circle's centre and radius from the walls' origins, whose
/// differences are exact: no place of a point enters them.
#[test]
fn a_circle_of_two_axes_that_differ_states_how_far_it_stands_off_the_walls() {
    let turn = core::f64::consts::TAU;
    let t = Accuracy::new(mm(1e-7)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let unit = |v: Vec3| v * (1.0 / v.length());
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let lean = (
        unit(Vec3::new(1.0, 2.0, 3.0)),
        unit(Vec3::new(3.0, 0.0, -1.0)),
    );
    let far = f64::from(1_u32 << 31);
    let at = Point3::new;
    // the axis, the seams' direction and the wall's origin; whether the post is shifted along the
    // seam or square to it
    let places = [
        ((z, x), at(0.0, 0.0, 0.0)),
        ((z, x), at(1e5, -7e4, 3e4)),
        ((z, x), at(0.0, far, 0.0)),
        ((y, x), at(0.0, far, 0.0)),
        ((y, x), at(50.0, far, 0.0)),
        ((y, x), at(-0.3, -far, 7.1)),
        (lean, at(0.0, 0.0, 0.0)),
        (lean, at(1e5, -7e4, 3e4)),
        (lean, Point3::ORIGIN + lean.0 * far),
    ];
    for ((z, x), o) in places {
        let round = f64::EPSILON * o.to_vec().length();
        for (d, along) in [0.0, 1e-9, 1e-7, 4e-6, 9e-6]
            .into_iter()
            .flat_map(|d| [(d, true), (d, false)])
        {
            let from = o + if along { x } else { z.cross(x) } * d;
            let post = Cylinder::new(Frame::new(from, z, x).unwrap(), mm(10.0), Sense::Forward);
            let post = Surface::Cylinder(post.unwrap());
            let pe = ext([0.0, turn * 10.0], [0.0, 17.0]);
            let foot = Frame::new(o, z, x).unwrap();
            let half = -core::f64::consts::FRAC_PI_4;
            let cone = Cone::new(foot, mm(26.25), half, Sense::Forward).unwrap();
            let ball = Sphere::new(foot, mm(12.0), Sense::Forward).unwrap();
            let walls = [
                (Surface::Cone(cone), ext([0.0, 1.0], [0.0, 17.0]), 1.0),
                (Surface::Sphere(ball), ext([0.0, 1.0], [0.0, 1.0]), 2.0),
            ];
            // how far the axes stand apart as stored
            let apart = z.cross(from - o).length();
            for (wall, we, most) in &walls {
                for (a, ae, b, be) in [(&post, &pe, wall, we), (wall, we, &post, &pe)] {
                    let tag = format!("{o:?} {z:?} {d:e} {along} {most}");
                    let Closed::Solved(Intersection::Pieces { curves, .. }) =
                        intersect(a, ae, b, be, [t, t], res)
                    else {
                        panic!("{tag}: no circle")
                    };
                    assert!(!curves.is_empty(), "{tag}");
                    for c in &curves {
                        let Curve::Circle(k) = &c.curve else {
                            panic!("{tag}: {:?}", c.curve)
                        };
                        let (f, r) = (k.frame(), k.radius().mm());
                        let off = |i: u32| {
                            let s = turn * f64::from(i) / 64.0;
                            let round =
                                f.x().as_vec() * fmath::cos(s) + f.y().as_vec() * fmath::sin(s);
                            let p = |c: Point3| (f.origin() - c) + round * r;
                            let split = |w: Vec3| {
                                let h = w.dot(z);
                                (h, (w - z * h).length())
                            };
                            let (h, rho) = split(p(o));
                            let wall = if *most > 1.0 {
                                p(o).length() - 12.0
                            } else {
                                (rho + h - 26.25) * core::f64::consts::FRAC_1_SQRT_2
                            };
                            wall.abs().max((split(p(from)).1 - 10.0).abs())
                        };
                        let off = (0..64).map(off).fold(0.0, f64::max);
                        let near = c.near.mm();
                        if near == 0.0 {
                            assert_eq!(c.on_surfaces, None, "{tag}");
                            // at most the spacing of the place, as of any closed form
                            assert!(off <= round.min(1e-8) + 1e-13, "{tag}: {off:e}");
                        } else {
                            assert_eq!(c.on_surfaces, Some(c.near), "{tag}");
                            assert!(off <= near + 1e-13, "{tag}: {off:e} past {near:e}");
                            assert!(apart > 0.0 || round > 1e-8, "{tag}: {near:e}");
                            assert!(near <= most * apart + round + 1e-12, "{tag}: {near:e}");
                        }
                        // the whole numbers of these heights are stored as they are
                        if *most == 1.0 && z == Vec3::Y {
                            assert!((near - d).abs() <= 1e-3 * d, "{tag}: {near:e}");
                        }
                        // so is the offset along X of a pair 2^31 out along Y
                        if *most == 1.0 && z == Vec3::Z && o.y > 1e9 && along && d > 1e-8 {
                            assert!((near - d).abs() <= 1e-3 * d, "{tag}: {near:e}");
                        }
                    }
                }
            }
        }
    }
}

/// PF10961 (PR #1071): a cone all but flat (a slope of 10000), its reference radius from 30 up to
/// 1e11 while the piece of it asked about has radii from 1 to 22, against a ball of radius 12 or a
/// post of radius 10 that stands `d` off its axis. The circle's radius is no reference radius less
/// a number as large: the circle stands on both walls to within what it states, and to within 1e-8
/// where it states nothing. Read from the reference circle it was 3.6e-5 off the ball at 1e11.
#[test]
fn a_circle_on_a_flat_cone_far_from_its_reference_circle_is_on_both_walls() {
    let turn = core::f64::consts::TAU;
    let t = Accuracy::new(mm(1e-7)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let half = fmath::atan(-10000.0);
    let k = -fmath::tan(half);
    for r in [30.0, 1e5, 1e9, 1e11] {
        let cone = Cone::new(up([0.0; 3]), mm(r), half, Sense::Forward).unwrap();
        let cone = Surface::Cone(cone);
        let ce = ext([0.0, 1.0], [(r - 22.0) / k, (r - 1.0) / k]);
        for d in [0.0, 1e-9, 1e-7] {
            let h = (r - 10.0) / k - 1.0;
            let ball = Sphere::new(up([d, 0.0, h]), mm(12.0), Sense::Forward).unwrap();
            let post = Cylinder::new(up([d, 0.0, h]), mm(10.0), Sense::Forward).unwrap();
            let others = [
                (Surface::Sphere(ball), ext([0.0, 1.0], [0.0, 1.0]), true),
                (
                    Surface::Cylinder(post),
                    ext([0.0, turn * 10.0], [0.0, 2.0]),
                    false,
                ),
            ];
            for (wall, we, is_ball) in &others {
                for (a, ae, b, be) in [(&cone, &ce, wall, we), (wall, we, &cone, &ce)] {
                    let tag = format!("{r:e} {d:e} {is_ball}");
                    let Closed::Solved(Intersection::Pieces { curves, .. }) =
                        intersect(a, ae, b, be, [t, t], res)
                    else {
                        panic!("{tag}: no circle")
                    };
                    assert!(!curves.is_empty(), "{tag}");
                    for c in &curves {
                        let Curve::Circle(circle) = &c.curve else {
                            panic!("{tag}: {:?}", c.curve)
                        };
                        let (o, radius) = (circle.frame().origin(), circle.radius().mm());
                        // the axes are parallel: the circle is farthest off a wall at +X or -X
                        let on_x = [o.x + radius, o.x - radius];
                        let other = on_x.map(|x| {
                            if *is_ball {
                                fmath::hypot(x - d, o.z - h) - 12.0
                            } else {
                                (x - d).abs() - 10.0
                            }
                        });
                        // the cone's own radius at that height, its products and sums exact
                        let (fall, lost) = two_prod(-k, o.z);
                        let (rho, rest) = two_sum(r, fall);
                        let on_cone =
                            on_x.map(|x| ((x.abs() - rho) - (rest + lost)) / fmath::hypot(1.0, k));
                        let off = other
                            .into_iter()
                            .chain(on_cone)
                            .fold(0.0, |m: f64, x| m.max(x.abs()));
                        let near = c.near.mm();
                        let stated = if near == 0.0 {
                            assert_eq!(c.on_surfaces, None, "{tag}");
                            1e-8
                        } else {
                            assert_eq!(c.on_surfaces, Some(c.near), "{tag}");
                            near
                        };
                        assert!(off <= stated + 1e-13, "{tag}: {off:e} past {near:e}");
                        assert!(near <= 2.0 * d + 1e-7, "{tag}: {near:e}");
                    }
                }
            }
        }
    }
}

/// PF10961 (PR #1071): a post of radius 10 through the top of a ball so large that its own radius
/// rounds. The circle states how far it may stand off the ball; where that is past the tolerance it
/// is not given, and the general route has the pair.
#[test]
fn a_circle_on_a_ball_too_large_to_place_it_is_left_to_the_general_route() {
    let turn = core::f64::consts::TAU;
    let t = Accuracy::new(mm(1e-7)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let post = Cylinder::new(up([0.0, 0.0, -1.0]), mm(10.0), Sense::Forward).unwrap();
    let post = Surface::Cylinder(post);
    let pe = ext([0.0, turn * 10.0], [0.0, 2.0]);
    for (r, given) in [(1e3, true), (1e9, true), (1e12, false)] {
        let ball = Sphere::new(up([0.0, 0.0, -r]), mm(r), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let be = ext([0.0, 1.0], [0.0, 1.0]);
        for (a, ae, b, be) in [(&post, &pe, &ball, &be), (&ball, &be, &post, &pe)] {
            match intersect(a, ae, b, be, [t, t], res) {
                Closed::Solved(Intersection::Pieces { curves, .. }) if given => {
                    assert!(!curves.is_empty(), "{r:e}");
                    for c in &curves {
                        let Curve::Circle(circle) = &c.curve else {
                            panic!("{r:e}: {:?}", c.curve)
                        };
                        // how far the ball's top falls at the post's wall, less the circle's height
                        let fall = 100.0 / (r + (r * r - 100.0).sqrt());
                        let off = (circle.frame().origin().z + fall).abs();
                        assert_eq!(circle.radius().mm(), 10.0, "{r:e}");
                        assert!(off <= c.near.mm().max(1e-8), "{r:e}: {off:e}");
                    }
                }
                Closed::General if !given => {}
                other => panic!("{r:e}: {other:?}"),
            }
        }
    }
}

/// The answers of [`intersect`] at the resolution 1e-5, `a` first and `b` first.
fn either_first(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> [Closed<Intersection>; 2] {
    let t = Accuracy::new(mm(1e-7)).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    [(a, b), (b, a)].map(|(a, b)| intersect(&a.0, &a.1, &b.0, &b.1, [t, t], res))
}

/// A post of radius 10 with its origin at height `o`, and a cone of `slope` at `at` of reference
/// radius `r`, each over its heights.
fn post_and_cone(
    (o, v): (f64, [f64; 2]),
    (at, r, slope, w): (f64, f64, f64, [f64; 2]),
) -> [(Surface, Extent2d); 2] {
    let post = Cylinder::new(up([0.0, 0.0, o]), mm(10.0), Sense::Forward).unwrap();
    let half = fmath::atan(slope);
    let cone = Cone::new(up([0.0, 0.0, at]), mm(r), half, Sense::Forward).unwrap();
    [
        (
            Surface::Cylinder(post),
            ext([0.0, core::f64::consts::TAU * 10.0], v),
        ),
        (Surface::Cone(cone), ext([0.0, 1.0], w)),
    ]
}

/// PF10961 (PR #1071): a post whose origin is 2^40 below a cone crosses it 1.5e-5 above the cone's
/// low end. In the post's heights that end rounds to the far side of the crossing, where the two
/// look apart all along: the crossing is not lost, but left to the general route. With the cone's
/// low end at 0.01 they are apart by 1e-2, which is proved however far the origins stand. Near by,
/// the same pair gives its circle.
#[test]
fn a_crossing_by_the_end_of_a_wall_far_from_its_origin_is_not_lost() {
    let far = f64::from(1_u32 << 20) * f64::from(1_u32 << 20);
    let e = f64::from(1_u32 << 15).recip();
    for (h, low, circles) in [
        (far, -1.5 * e, None),
        (far, 0.01, Some(0)),
        (0.0, -1.5 * e, Some(1)),
        (0.0, 0.01, Some(0)),
    ] {
        let [post, cone] =
            post_and_cone((-h, [h - 1.0, h + 1.0]), (0.0, 10.0 + e, 1.0, [low, 0.25]));
        for got in either_first(&post, &cone) {
            let right = match circles {
                None => Kind::General,
                Some(0) => Kind::Empty,
                Some(n) => Kind::Pieces(n, 0),
            };
            assert_eq!(kind(&got), right, "{h:e} {low:e}: {got:?}");
        }
    }
}

/// PF10961 (PR #1071): the two of the test above with both origins at 2^40. They cross where they
/// stand, but the circle's centre is stored 3.1e-5 off the crossing, past the tolerance: the
/// general route has the pair. Up to 2^31 the circle is given, on both walls to what it states.
#[test]
fn a_circle_whose_centre_is_stored_off_the_walls_is_not_given() {
    let big = f64::from(1_u32 << 20);
    let e = f64::from(1_u32 << 15).recip();
    for (h, given) in [
        (0.0, true),
        (big, true),
        (big * 2048.0, true),
        (big * big, false),
    ] {
        let [post, cone] = post_and_cone((h, [-1.0, 1.0]), (h, 10.0 + e, 1.0, [-1.0, 1.0]));
        for got in either_first(&post, &cone) {
            match got {
                Closed::Solved(Intersection::Pieces { curves, .. }) if given => {
                    assert_eq!(curves.len(), 1, "{h:e}");
                    let Curve::Circle(circle) = &curves[0].curve else {
                        panic!("{h:e}: {:?}", curves[0].curve)
                    };
                    let (z, r) = (circle.frame().origin().z - h, circle.radius().mm());
                    let off = ((r - (10.0 + e + z)) * core::f64::consts::FRAC_1_SQRT_2)
                        .abs()
                        .max((r - 10.0).abs());
                    assert!(off <= curves[0].near.mm().max(1e-8), "{h:e}: {off:e}");
                }
                Closed::General if !given => {}
                other => panic!("{h:e}: {other:?}"),
            }
        }
    }
}

/// PF10961 (PR #1071): walls all but parallel, whose crossing is far off in no known place. Apart by
/// more than the tolerance at both ends of the heights they share, they meet nowhere; where the
/// place of the crossing is not known to the tolerance and it may be on the walls, it is not lost.
#[test]
fn walls_all_but_parallel_are_apart_only_where_that_is_proved() {
    for (gap, slope) in [(1.5e-5, 1e-13), (1.5e-5, -1e-13), (-1.5e-5, 1e-13)] {
        let [post, cone] = post_and_cone((0.0, [0.0, 3.0]), (0.0, 10.0 + gap, slope, [0.0, 3.0]));
        for got in either_first(&post, &cone) {
            assert_eq!(kind(&got), Kind::Empty, "{gap:e} {slope:e}: {got:?}");
        }
    }
    // a crossing 1e-4 above the cone's low end, the post's origin 2^30 below; the slope of 1e-3
    // makes a height rounded there move the crossing by a thousand times as much as the walls
    let h = f64::from(1_u32 << 30);
    let [post, cone] = post_and_cone(
        (-h - 0.3, [h - 200.0, h + 200.0]),
        (0.0, 10.0, 1e-3, [-1e-4, 150.0]),
    );
    for got in either_first(&post, &cone) {
        assert!(
            matches!(kind(&got), Kind::General | Kind::Pieces(1, 0)),
            "{got:?}"
        );
    }
}

/// PF10961 (PR #1071): a post whose origin is 2^40 down its leaning axis, and a cone all but a
/// cylinder whose axis stands 2^-14 to the side. The difference of the two origins rounds that
/// shift away: read on one axis the walls look apart by 2.5e-5 all along, yet their circles cross
/// twice at every height. The pair is left to the general route. With no shift the axes are proved
/// one, and the walls apart.
#[test]
fn a_sideways_shift_lost_far_out_does_not_make_walls_apart() {
    let far = f64::from(1_u32 << 20) * f64::from(1_u32 << 20);
    let shift = f64::from(1_u32 << 14).recip();
    let (x, z) = (Vec3::new(0.8, -0.6, 0.0), Vec3::new(0.6, 0.8, 0.0));
    let at = |v: Vec3| Frame::from_axes(Point3::ORIGIN + v, x, z).unwrap();
    for (s, right) in [(shift, Kind::General), (0.0, Kind::Empty)] {
        let post = Cylinder::new(at(z * -far), mm(10.0), Sense::Forward).unwrap();
        let half = fmath::atan(1e-5);
        let cone = Cone::new(at(x * s), mm(10.0 + 0.5 * shift), half, Sense::Forward).unwrap();
        let post = (
            Surface::Cylinder(post),
            ext([0.0, core::f64::consts::TAU * 10.0], [far - 1.0, far + 1.0]),
        );
        let cone = (Surface::Cone(cone), ext([0.0, 1.0], [-0.5, 0.5]));
        for got in either_first(&post, &cone) {
            assert_eq!(kind(&got), right, "{s:e}: {got:?}");
        }
    }
}

/// PF12533: two circles a hair apart cross on both of them, whatever their size: at 5000 mm the
/// half-chord lost what of the centres' distance stood under the radius's last place, and the
/// crossings stood up to 1.8e-4 off both.
#[test]
fn large_circles_a_hair_apart_cross_on_both() {
    let depth = super::Depth::Zone {
        zone: 1e-5,
        moved: 0.0,
        copies: 0.0,
    };
    for r in [0.5, 12.0, 5000.0] {
        for (d, dr) in [(1.2e-5, 0.0), (1.5e-5, 0.0), (3e-5, 0.0), (3e-5, 1e-5)] {
            let (a, b) = (Point2::ORIGIN, Point2::new(d, 0.0));
            let met = super::circles(a, r, b, r + dr, 1e-5, 1e-5, depth);
            let Some(super::Meet::Points(at)) = met else {
                panic!("r {r} d {d} dr {dr}: no crossings")
            };
            assert_eq!(at.len(), 2, "r {r} d {d} dr {dr}");
            for (p, _) in at {
                let off = ((p - a).length() - r)
                    .abs()
                    .max(((p - b).length() - r - dr).abs());
                assert!(off <= 1e-15 * r + 1e-15, "r {r} d {d} dr {dr}: {off:e} off");
            }
        }
    }
}
