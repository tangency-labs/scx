// Written for solidcorex. Apache-2.0.
//! `Curve::proved_places` against curves whose meetings are known in closed form (research 88
//! `PF853`).
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Line, Place};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const REACH: f64 = 4e-5;

/// A little less than a turn: the curve stays open.
const TURN: f64 = std::f64::consts::TAU - 0.003;

fn e(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The part of space that the curves are turned and moved into.
fn home(turned: bool) -> Frame {
    if turned {
        let z = Vec3::new(1.0, 2.0, 2.0);
        Frame::new(Point3::new(31.0, -17.0, 9.0), z, Vec3::new(2.0, 1.0, -2.0)).unwrap()
    } else {
        Frame::WORLD
    }
}

fn at(f: &Frame, x: f64, y: f64) -> Point3 {
    f.origin() + f.x().as_vec() * x + f.y().as_vec() * y
}

fn line(f: &Frame, a: [f64; 2], b: [f64; 2]) -> Curve {
    let (p, q) = (at(f, a[0], a[1]), at(f, b[0], b[1]));
    Curve::Line(Line::new(p, q - p).unwrap())
}

fn circle(f: &Frame, x: f64, y: f64, r: f64) -> Curve {
    let g = Frame::new(at(f, x, y), f.z().as_vec(), f.x().as_vec()).unwrap();
    Curve::Circle(Circle::new(g, Length::from_mm(r), Sense::Forward).unwrap())
}

fn places(a: &Curve, over: Extent1d, b: &Curve, other: Extent1d) -> Option<Vec<Place>> {
    a.proved_places(over, b, other, REACH, &Stop::new())
        .unwrap()
}

#[test]
fn a_chord_crosses_a_circle_at_the_two_places_of_its_ends() {
    for turned in [false, true] {
        let f = home(turned);
        // y = 8 meets the circle of radius 10 at x = -6 and 6
        let (c, l) = (
            circle(&f, 0.0, 0.0, 10.0),
            line(&f, [-20.0, 8.0], [20.0, 8.0]),
        );
        let got = places(&l, e(0.0, 1.0), &c, e(0.0, TURN)).unwrap();
        assert_eq!(got.len(), 2, "{got:?}");
        let up = fmath::asin(0.8);
        for (p, (t, s)) in got
            .iter()
            .zip([(0.35, std::f64::consts::PI - up), (0.65, up)])
        {
            assert!(
                p.at[0].contains_value(t, 0.0) && p.at[0].length() < 1e-3,
                "{p:?}"
            );
            assert!(p.at[1].contains_value(s, 0.0) && !p.ends, "{p:?}");
        }
        // a chord that stays clear, by a hundred reaches and more
        for y in [10.004, 10.1, 30.0] {
            let l = line(&f, [-20.0, y], [20.0, y]);
            assert_eq!(
                places(&l, e(0.0, 1.0), &c, e(0.0, TURN)),
                Some(vec![]),
                "{y}"
            );
        }
    }
}

#[test]
fn curves_that_touch_or_run_together_are_not_proved() {
    for turned in [false, true] {
        let f = home(turned);
        let c = circle(&f, 0.0, 0.0, 10.0);
        // tangent, and crossing twice within the reach of one touch
        for y in [10.0, 10.0 - 1e-5, 10.0 + 1e-5] {
            let l = line(&f, [-20.0, y], [20.0, y]);
            assert_eq!(places(&l, e(0.0, 1.0), &c, e(0.0, TURN)), None, "{y}");
        }
        let (l, m) = (
            line(&f, [0.0, 0.0], [9.0, 0.0]),
            line(&f, [2.0, 0.0], [7.0, 0.0]),
        );
        assert_eq!(places(&l, e(0.0, 1.0), &m, e(0.0, 1.0)), None);
    }
}

#[test]
fn curves_that_share_an_end_meet_there_alone() {
    for turned in [false, true] {
        let f = home(turned);
        let l = line(&f, [-9.0, 0.0], [0.0, 0.0]);
        // run on smoothly: a line, and an arc tangent to it
        let on = line(&f, [0.0, 0.0], [5.0, 0.0]);
        let arc = circle(&f, 0.0, 10.0, 10.0);
        let quarter = e(-std::f64::consts::FRAC_PI_2, 0.0);
        for (c, over) in [(&on, e(0.0, 1.0)), (&arc, quarter)] {
            let got = places(&l, e(0.0, 1.0), c, over).unwrap();
            assert!(matches!(got[..], [p] if p.ends), "{got:?}");
        }
        // the same arc back along the line is a cusp, not proved
        let back = e(-3.0, -std::f64::consts::FRAC_PI_2);
        assert_eq!(places(&l, e(0.0, 1.0), &arc, back), None);
        // two half circles share both ends
        let pi = std::f64::consts::PI;
        let got = places(&arc, e(0.0, pi), &arc, e(pi, 2.0 * pi)).unwrap();
        assert!(matches!(got[..], [p, q] if p.ends && q.ends), "{got:?}");
    }
}

/// An arc whose parameter starts a rounding before a quarter turn leaves a hull piece of no
/// length there.
#[test]
fn an_arc_that_ends_a_rounding_past_a_quarter_turn_still_meets_at_its_end() {
    let half = std::f64::consts::FRAC_PI_2;
    for turned in [false, true] {
        let f = home(turned);
        let arc = circle(&f, 0.0, 10.0, 10.0);
        let l = line(&f, [-9.0, 0.0], [0.0, 0.0]);
        for over in [e(-half - 4e-16, 0.0), e(-half, 4e-16), e(-half, 0.5)] {
            let got = places(&l, e(0.0, 1.0), &arc, over).unwrap();
            assert!(matches!(got[..], [p] if p.ends), "{got:?}");
        }
        let cone = arc.tangent_cone(-half - 4e-16, 0.0).unwrap();
        assert!((cone.half_angle - 0.5 * half).abs() < 1e-9, "{cone:?}");
    }
}

/// A spline whose parameter starts a rounding before a knot it turns at leaves a hull piece
/// of no length there, as an arc does a rounding past a quarter turn (row `PF2521`: a blend
/// rail of `pt-062092aada2c187e` from -2.4e-19, its knot at 0, left a rail meeting unproved).
/// The piece is one point with the knot: the cone is the next piece's, and the end still meets
/// at its end.
#[test]
fn a_spline_that_starts_a_rounding_before_a_knot_still_meets_at_its_end() {
    for turned in [false, true] {
        let f = home(turned);
        // two legs turning a quarter at the knot 0: (-5, 5) to the origin, then to (5, 5)
        for degree in [1_usize, 3] {
            let leg = |from: [f64; 2], to: [f64; 2], k: usize| {
                let s = k as f64 / degree as f64;
                at(
                    &f,
                    from[0] + s * (to[0] - from[0]),
                    from[1] + s * (to[1] - from[1]),
                )
            };
            let mut points: Vec<[f64; 3]> = (0..=degree)
                .map(|k| leg([-5.0, 5.0], [0.0, 0.0], k))
                .map(|p| [p.x, p.y, p.z])
                .collect();
            points.extend(
                (1..=degree)
                    .map(|k| leg([0.0, 0.0], [5.0, 5.0], k))
                    .map(|p| [p.x, p.y, p.z]),
            );
            let mut knots = vec![-1.0; degree + 1];
            knots.extend(vec![0.0; degree]);
            knots.extend(vec![1.0; degree + 1]);
            let knots = KnotVector::new(degree, knots).unwrap();
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            for from in [-2.4e-19, -1e-19] {
                let cone = c.tangent_cone(from, 1.0).unwrap();
                assert!(
                    cone.half_angle < 1e-9,
                    "degree {degree} from {from:e}: {cone:?}"
                );
                let to = (at(&f, 1.0, 1.0) - f.origin()) * std::f64::consts::FRAC_1_SQRT_2;
                assert!(cone.axis.dot(to) > 1.0 - 1e-12, "{cone:?}");
                // a line ending at the origin from (-9, 0) meets it there only
                let l = line(&f, [-9.0, 0.0], [0.0, 0.0]);
                let got = places(&l, e(0.0, 1.0), &c, e(from, 1.0)).unwrap();
                assert!(matches!(got[..], [p] if p.ends), "degree {degree}: {got:?}");
            }
            // across the knot, the turn is in the cone: a quarter turn holds both legs
            let cone = c.tangent_cone(-0.5, 0.5).unwrap();
            assert!(
                (cone.half_angle - std::f64::consts::FRAC_PI_4).abs() < 1e-9,
                "{cone:?}"
            );
        }
    }
}

/// The same start a little farther before the knot, `1e-14` to `1e-12`: the end piece is longer
/// than its rounding and too short to tell its directions, which are read on a longer piece of
/// its own span (row `PF6126`: a window rim's round, whose rail started `9e-15` before its
/// joint's knot, owed a meeting that its twin's, started after it, had proved). A smooth knot
/// leaves the next piece's cone; a turn at the knot is still in it.
#[test]
fn a_spline_that_starts_just_before_a_knot_still_meets_at_its_end() {
    for turned in [false, true] {
        let f = home(turned);
        // a leg along x up to the knot 0 at the origin, then one turned by `turn`
        for turn in [0.0, 0.3] {
            let to = [5.0 * fmath::cos(turn), 5.0 * fmath::sin(turn)];
            let points: Vec<[f64; 3]> = (0..=6_i32)
                .map(|k| {
                    let s = f64::from(k - 3) / 3.0;
                    let p = if k < 3 {
                        at(&f, 5.0 * s, 0.0)
                    } else {
                        at(&f, s * to[0], s * to[1])
                    };
                    [p.x, p.y, p.z]
                })
                .collect();
            let mut knots = vec![-1.0; 4];
            knots.extend([0.0; 3]);
            knots.extend([1.0; 4]);
            let knots = KnotVector::new(3, knots).unwrap();
            let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            for off in [1e-15, 1e-14, 1e-13, 1e-12] {
                let cone = c.tangent_cone(-off, 1.0).unwrap();
                assert!(cone.half_angle < turn + 0.01, "{turn} {off:e}: {cone:?}");
                // a line that comes to the origin from the other side meets it at its end alone
                let l = line(&f, [0.0, -9.0], [0.0, 0.0]);
                let got = places(&l, e(0.0, 1.0), &c, e(-off, 1.0)).unwrap();
                assert!(matches!(got[..], [p] if p.ends), "{turn} {off:e}: {got:?}");
            }
        }
    }
}

/// The two end tangents bound an arc's tangents only below half a turn. A longer arc with a
/// hull piece of no length has no cone, as before they were used; nor has one within a seventh
/// of a radian of half a turn, where the rule stops.
#[test]
fn an_arc_s_end_tangents_are_its_cone_only_below_half_a_turn() {
    let pi = std::f64::consts::PI;
    for turned in [false, true] {
        let f = home(turned);
        let arc = circle(&f, 0.0, 10.0, 10.0);
        let from = -0.5 * pi - 4e-16;
        for long in [0.1, 1.7, 2.9, 2.999] {
            let cone = arc.tangent_cone(from, from + long).unwrap();
            assert!((cone.half_angle - 0.5 * long).abs() < 1e-9, "{long}");
        }
        for long in [3.001, pi - 1e-9, pi, pi + 1e-9, 3.5, 5.0, 2.0 * pi] {
            assert!(arc.tangent_cone(from, from + long).is_none(), "{long}");
        }
    }
}

#[test]
fn a_touch_is_proved_the_only_place() {
    let only = |a: &Curve, b: &Curve, p: Point3, reach: f64| {
        let (t, s) = (e(0.0, 1.0), e(0.0, TURN));
        a.meets_only_at(t, b, s, reach, p, 2e-5, &Stop::new())
            .unwrap()
    };
    for turned in [false, true] {
        let f = home(turned);
        let c = circle(&f, 0.0, 0.0, 10.0);
        let l = line(&f, [-20.0, 10.0], [20.0, 10.0]);
        let p = at(&f, 0.0, 10.0);
        assert!(only(&l, &c, p, 1e-13));
        // from a point found by search, off by less than the vertex's reach
        assert!(only(&l, &c, at(&f, 6e-7, 10.0), 1e-13));
        // within a wide reach the two run together past the vertex
        assert!(!only(&l, &c, p, 1e-9));
        // the wrong point, and two crossings a tenth apart
        assert!(!only(&l, &c, at(&f, 1.0, 10.0), 1e-13));
        let l = line(&f, [-20.0, 9.9999], [20.0, 9.9999]);
        assert!(!only(&l, &c, p, 1e-13));
    }
}

/// A spline that dips through a line and back between two points a 32nd apart, where the
/// ends of the stretch lie on one side of it.
#[test]
fn a_dip_between_samples_is_two_places() {
    let f = home(true);
    let n = 320;
    let dip = 163;
    // a degree 1 spline along y = 1, one control point at y = -1
    let points: Vec<[f64; 3]> = (0..=n)
        .map(|k| at(&f, f64::from(k) * 0.1, if k == dip { -1.0 } else { 1.0 }))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|k| f64::from(k) / f64::from(n)));
    knots.push(1.0);
    let knots = KnotVector::new(1, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let l = line(&f, [-5.0, 0.0], [40.0, 0.0]);
    let side = |t: f64| (c.point(t) - f.origin()).dot(f.y().as_vec());
    assert!((0..=32).all(|k| side(f64::from(k) / 32.0) > 0.0));
    let got = places(&c, e(0.0, 1.0), &l, e(0.0, 1.0)).unwrap();
    assert_eq!(got.len(), 2, "{got:?}");
    let (p, q) = (
        (f64::from(dip) - 0.5) / 320.0,
        (f64::from(dip) + 0.5) / 320.0,
    );
    assert!(got[0].at[0].contains_value(p, 0.0) && got[1].at[0].contains_value(q, 0.0));
}

#[test]
fn an_arc_s_crossings_of_a_plane_are_counted_only_where_proved() {
    for turned in [false, true] {
        let f = home(turned);
        let c = circle(&f, 0.0, 0.0, 10.0);
        let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
        let at = |d: f64| o + x * d;
        for n in [x, x * -3.0] {
            // the plane at 5 is crossed at the angles pi/3 and -pi/3, and the arc may turn
            // anywhere clear of it
            assert_eq!(c.plane_crossings(e(0.2, 1.5), at(5.0), n), Some(1));
            assert_eq!(c.plane_crossings(e(-0.5, 4.0), at(5.0), n), Some(1));
            assert_eq!(c.plane_crossings(e(1.2, 4.0), at(5.0), n), Some(0));
            assert_eq!(c.plane_crossings(e(-1.5, 1.5), at(5.0), n), None);
            // it touches the plane at 10 at its turn
            assert_eq!(c.plane_crossings(e(-0.2, 1.5), at(10.0), n), None);
        }
        // an arc that starts on the plane and turns later, as a rail does at a run-out
        let quarter = core::f64::consts::FRAC_PI_2;
        assert_eq!(c.plane_crossings(e(quarter, 3.6), o, x), Some(1));
        let l = line(&f, [0.0, 0.0], [3.0, 0.0]);
        assert_eq!(l.plane_crossings(e(0.0, 1.0), at(1.0), x), Some(1));
        assert_eq!(l.plane_crossings(e(0.0, 1.0), o, y), None);
    }
}

/// A crossing nearer square than two curves' parting angle is still one crossing of a plane
/// (row `PF2841`): the tangent cone clear of square proves it, as the rail of a round on a
/// sphere crosses the plane of the sphere's seam 0.036 rad off square. Two crossings either
/// side of the turn are not one.
#[test]
fn an_arc_crossing_a_plane_near_square_is_one_crossing() {
    for turned in [false, true] {
        let f = home(turned);
        let c = circle(&f, 0.0, 0.0, 10.0);
        let x = f.x().as_vec();
        // the plane square to x at 10 cos 0.03: crossed at +-0.03 rad, 0.03 rad off square
        let plane = f.origin() + x * (10.0 * fmath::cos(0.03));
        assert_eq!(c.plane_crossings(e(0.02, 0.04), plane, x), Some(1));
        assert_eq!(c.plane_crossings(e(-0.04, -0.02), plane, x), Some(1));
        assert_eq!(c.plane_crossings(e(-0.04, 0.04), plane, x), None);
    }
}
