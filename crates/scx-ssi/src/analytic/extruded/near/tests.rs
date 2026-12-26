// Written for solidcorex. Apache-2.0.
//! Truth for the rulings near a plane: the wall `y = x^2 + gap + climb z`'s lowest ruling is
//! `gap + climb z` over `y = 0`, so the stretch within the tolerance ends at
//! `z = (tol - gap) / climb`; and a rod's lowest generator likewise.

#![allow(clippy::unwrap_used)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cone, Cylinder, Extrusion, Plane, Procedural, Surface};

use super::{PIECE_BUDGET, Sweep, on_sweep};
use crate::analytic::{NearRuling, near_rulings};

const TOL: f64 = 1e-5;

/// The plane `y = 0`.
fn floor() -> Plane {
    Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap())
}

/// The wall `y = x^2 + gap + climb z`, `|x| <= 1`, `z` in `[0, 1000]`: the extrusion and its net.
fn bowl(gap: f64, climb: f64) -> [(Surface, Extent2d); 2] {
    let points = vec![
        [-1.0, 1.0 + gap, 0.0],
        [0.0, gap - 1.0, 0.0],
        [1.0, 1.0 + gap, 0.0],
    ];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let (u, v) = (
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.0, 1000.0).unwrap(),
    );
    let e = Extrusion::new(&c, u, Vec3::new(0.0, climb, 1.0), v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1000.0).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
    [(s, over), (net, over)]
}

/// The rod of radius `r` whose lowest generator is `gap + climb z` over the floor, `z` in
/// `[0, 1000]`.
fn rod(r: f64, gap: f64, climb: f64) -> (Surface, Extent2d) {
    let axis = Vec3::new(0.0, climb, 1.0);
    let f = Frame::new(
        Point3::new(0.0, gap + r * axis.length(), 0.0),
        axis,
        Vec3::X,
    )
    .unwrap();
    let k = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, TAU * r, 1000.0 * axis.length()).unwrap();
    (Surface::Cylinder(k), over)
}

/// The one stretch of `s`, its `z` from `z0` to `z1`, its lowest ruling at `x = 0`.
fn one(s: &Surface, over: &Extent2d, [z0, z1]: [f64; 2], what: &str) -> NearRuling {
    let got = near_rulings(s, over, &floor(), TOL);
    assert_eq!(got.len(), 1, "{what}: {got:?}");
    let r = got[0];
    let ends = r.along.map(|v| s.point(r.uv(r.across[1], v)));
    let z = [ends[0].z.min(ends[1].z), ends[0].z.max(ends[1].z)];
    assert!(
        (z[0] - z0).abs() < 1e-3 && (z[1] - z1).abs() < 1e-3,
        "{what}: {z:?}"
    );
    assert!(ends.iter().all(|p| p.x.abs() < 1e-6), "{what}: {ends:?}");
    r
}

/// PF7300: the stretch of a leaning wall within the tolerance ends where its lowest ruling is the
/// tolerance off, and the wall reaches `sqrt(tol - gap)` to either side of it.
#[test]
fn a_leaning_wall_is_near_a_plane_over_a_part_of_its_length() {
    for (gap, climb, want) in [
        (0.0, 3e-8, [0.0, 1000.0 / 3.0]),
        (5e-6, 3e-8, [0.0, 500.0 / 3.0]),
        (9e-6, 1e-8, [0.0, 100.0]),
        (3e-5, -3e-8, [2000.0 / 3.0, 1000.0]),
        // from 5e-6 inside the plane to 1e-5 outside it
        (-5e-6, 3e-8, [0.0, 500.0]),
    ] {
        for (s, over) in bowl(gap, climb) {
            let r = one(&s, &over, want, &format!("bowl {gap} {climb}"));
            let least = if climb < 0.0 { 0.0 } else { gap.max(0.0) };
            let width = (TOL - least).sqrt();
            assert!((r.width - width).abs() < 1e-6, "{gap} {climb}: {}", r.width);
            // the rulings to either side are within the tolerance and apart from the lowest
            for across in [r.across[0], r.across[2]] {
                let x = s.point(r.uv(across, r.along[0])).x.abs();
                assert!(x > 0.1 * width && x < 0.9 * width, "{gap} {climb}: {x}");
            }
        }
        let (s, over) = rod(2.0, gap, climb);
        let r = one(&s, &over, want, &format!("rod {gap} {climb}"));
        assert!(
            r.width > 1e-3 && r.width < 1.5e-2,
            "{gap} {climb}: {}",
            r.width
        );
    }
}

/// None for a wall clear of the plane, one near it only over a spot (a lean of 1e-2: 1 um of
/// length), a rod whose extent leaves its lowest generator out, or a plane square to the rulings.
#[test]
fn a_wall_clear_of_the_plane_or_near_it_at_a_spot_has_no_stretch() {
    for (gap, climb) in [(1.1e-5, 3e-8), (1e-3, 0.0), (0.0, 1e-2)] {
        for (s, over) in bowl(gap, climb).into_iter().chain([rod(2.0, gap, climb)]) {
            let got = near_rulings(&s, &over, &floor(), TOL);
            assert!(got.is_empty(), "{gap} {climb}: {got:?}");
        }
    }
    let (s, whole) = rod(2.0, 0.0, 3e-8);
    let low = one(&s, &whole, [0.0, 1000.0 / 3.0], "whole").across[1];
    let turn = 2.0 * PI;
    let far = low + if low > turn { -turn } else { turn };
    let half = Extent2d::from_bounds(far - 1.0, 0.0, far + 1.0, 1000.0).unwrap();
    assert!(near_rulings(&s, &half, &floor(), TOL).is_empty());
    let end = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    assert!(near_rulings(&s, &whole, &end, TOL).is_empty());
}

/// None for a cone standing on the plane, read on its net: its rulings are no translates of one
/// another, so the net is no extrusion, though it is of degree one along them (a loft between two
/// circles; the survey of PF7300 found contacts said at such rims).
#[test]
fn a_cones_net_is_no_sweep() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let k = Cone::new(f, Length::from_mm(25.0), 0.98, Sense::Forward).unwrap();
    let s = Surface::Cone(k);
    let turn = s.domain().u.period().unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, turn, 10.0).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
    assert!(near_rulings(&net, &over, &floor(), TOL).is_empty());
}

/// None for an oblique wall standing on the plane by its rim, a whole circle: it is within the
/// tolerance of the plane 2e-5 up from the rim and all 40 across.
#[test]
fn a_slanted_wall_standing_on_its_rim_has_no_stretch() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let c = Circle::new(f, Length::from_mm(20.0), Sense::Forward).unwrap();
    let c = Curve::Circle(c);
    let u = Extent1d::new(0.0, TAU).unwrap();
    let v = Extent1d::new(0.0, 1.0).unwrap();
    let e = Extrusion::new(&c, u, Vec3::new(40.0, 32.0, 0.0), v).unwrap();
    let u = e.range();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
    for s in [s, net] {
        let got = near_rulings(&s, &over, &floor(), TOL);
        assert!(got.is_empty(), "{got:?}");
    }
}

/// PF8793: the plane square to a wall's rulings, at the wall's end and through its middle, has no
/// stretch of any, and no turn of the generator is looked for. Turned off the axes, the wall's
/// generator is flat over the plane but for rounding, and the search for its turns ran through its
/// whole budget. A leaning wall's turns are looked for as before.
#[test]
fn a_plane_square_to_a_turned_wall_asks_for_no_turn() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.45).unwrap();
    let points = vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]];
    let points = points.into_iter().map(|[x, y, z]| {
        let p = turn.apply(Point3::new(x, y, z));
        [p.x, p.y, p.z]
    });
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let generator = NurbsCurve::new(knots, points.collect(), None).unwrap();
    let sweep = Sweep {
        generator: &generator,
        along: turn.apply_vec(Vec3::Z),
        u: [0.0, 1.0],
        v: [0.0, 1000.0],
        v_at: 0.0,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        swapped: false,
        net: None,
    };
    let asked = |n: Vec3, p: Point3| {
        let mut budget = Budget::new(PIECE_BUDGET);
        let at = (turn.apply_vec(n), turn.apply(p));
        let got = on_sweep(&sweep, at, TOL, &mut budget).unwrap_or_default();
        (got.len(), budget.used())
    };
    for z in [0.0, 1000.0, 500.0, 5e-6] {
        let p = Point3::new(0.0, 0.0, z);
        assert_eq!(asked(Vec3::Z, p), (0, 0), "{z}");
        assert_eq!(asked(-Vec3::Z, p), (0, 0), "{z}");
    }
    let (found, work) = asked(Vec3::new(0.0, 1.0, 3e-8), Point3::ORIGIN);
    assert!(
        found == 1 && work > 0 && work < PIECE_BUDGET,
        "{found} {work}"
    );
}

/// The early answer holds only for a generator wider than a square wall is near the plane for: a
/// sliver of a wall, 1e-6 across, is within the tolerance over 2e-5 of its rulings, and is said.
#[test]
fn a_sliver_square_to_the_plane_is_still_read() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0, 0.0, 0.0], [1e-6, 0.0, 0.0]];
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let (u, v) = (
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(-1.0, 1.0).unwrap(),
    );
    let e = Extrusion::new(&c, u, Vec3::Z, v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let over = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    let got = near_rulings(&s, &over, &plane, TOL);
    assert_eq!(got.len(), 1, "{got:?}");
    let long = got[0].along[1] - got[0].along[0];
    assert!((long - 2.0 * TOL).abs() < 1e-12, "{long}");
}

/// Either side of each limit of the early answer, a straight generator `wide` across that rises by
/// `rise` over it, its rulings leaning so that they climb `sine` of their length: the search is run
/// up to the limit and not past it. The stretch is `2 TOL / sine` long, and is said where the wall
/// is under half as wide.
#[test]
fn the_early_answer_stops_at_its_limits() {
    for (wide, rise, sine, searched, said) in [
        // eight tolerances wide
        (8.1 * TOL, 0.0, 1.0, false, 0),
        (7.9 * TOL, 0.0, 1.0, true, 0),
        (0.9 * TOL, 0.0, 1.0, true, 1),
        // climbing `CLIMB` of its length
        (8.1 * TOL, 0.0, 0.61, false, 0),
        (8.1 * TOL, 0.0, 0.59, true, 0),
        (8.1 * TOL, 0.0, 0.1, true, 1),
        // heights a tolerance apart
        (1.0, 0.99 * TOL, 1.0, false, 0),
        (1.0, 1.01 * TOL, 1.0, true, 0),
    ] {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [wide, 0.0, rise]];
        let generator = NurbsCurve::new(knots, points, None).unwrap();
        let sweep = Sweep {
            generator: &generator,
            along: Vec3::new(0.0, f64::sqrt(1.0 - sine * sine), sine),
            u: [0.0, 1.0],
            v: [-1.0, 1.0],
            v_at: 0.0,
            off: 0.0,
            held: 0.0,
            read: 0.0,
            swapped: false,
            net: None,
        };
        let mut budget = Budget::new(PIECE_BUDGET);
        let got = on_sweep(&sweep, (Vec3::Z, Point3::ORIGIN), TOL, &mut budget);
        let what = format!("{wide:e} {rise:e} {sine}: {got:?}");
        assert_eq!(budget.used() > 0, searched, "{what}");
        assert_eq!(got.map_or(0, |g| g.len()), said, "{what}");
    }
}

/// Only the part of the generator asked for says how wide the wall is: a sliver 1e-6 across whose
/// generator goes on for 1 mm past its trim is searched, and its one stretch is said. The trim ends
/// at -2^-35, and from -2^20 the length of the range rounds to 2^20, so a place a whole such length
/// on is 0, out on the part cut off (t2 1283A).
#[test]
fn a_trimmed_slivers_long_rest_is_not_its_width() {
    let (a, b) = (-1_048_576.0, -1.0 / 34_359_738_368.0);
    assert_eq!(a + (b - a), 0.0);
    let knots = KnotVector::new(1, vec![a, a, b, 0.0, 0.0]).unwrap();
    let points = vec![[0.0, 0.0, 0.0], [1e-6, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let generator = NurbsCurve::new(knots, points, None).unwrap();
    let sweep = Sweep {
        generator: &generator,
        along: Vec3::Z,
        u: [a, b],
        v: [-1.0, 1.0],
        v_at: 0.0,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        swapped: false,
        net: None,
    };
    let mut budget = Budget::new(PIECE_BUDGET);
    let got = on_sweep(&sweep, (Vec3::Z, Point3::ORIGIN), TOL, &mut budget).unwrap();
    assert!(budget.used() > 0);
    assert_eq!(got.len(), 1, "{got:?}");
    let long = got[0].along[1] - got[0].along[0];
    assert!((long - 2.0 * TOL).abs() < 1e-12, "{long}");
}

/// Heights that are no numbers hold nothing: they are not passed over by the least and the
/// greatest of the others.
#[test]
fn heights_that_are_no_numbers_are_not_given() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let generator = NurbsCurve::new(knots, points, None).unwrap();
    let sweep = Sweep {
        generator: &generator,
        along: Vec3::Z,
        u: [0.0, 1.0],
        v: [-1.0, 1.0],
        v_at: 0.0,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        swapped: false,
        net: None,
    };
    let over = |z: f64| super::parallel::heights_over(&sweep, Vec3::Z, Point3::new(0.0, 0.0, z));
    assert!(over(0.0).is_some_and(|[lo, hi]| lo <= 0.0 && 0.0 <= hi && hi - lo < 1e-9));
    assert_eq!(over(f64::NAN), None);
    assert_eq!(over(f64::INFINITY), None);
}
