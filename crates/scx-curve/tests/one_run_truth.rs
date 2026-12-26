// Written for solidcorex. Apache-2.0.
//! `Curve::one_run` (research 88, curve port slice 19, the pin's WR-647
//! `conic_parts` and `touch_is_alone`) on curves whose contacts are known in closed form, and `Curve::meetings`
//! proving a touch it used to only find. The pin's certificates have no unit tests of their
//! own; these are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// The unit circle about the origin in the xy plane.
fn circle() -> Curve {
    Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
}

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

#[test]
fn a_circle_bends_away_from_its_tangent_line() {
    // y = 1 touches the top, over any arc about it and over the whole turn
    let top = line(p(-2.0, 1.0), p(2.0, 1.0));
    let c = circle();
    assert!(top.one_run(ext(0.0, 1.0), &c, ext(FRAC_PI_4, 3.0 * FRAC_PI_4), 1e-6));
    assert!(top.one_run(ext(0.0, 1.0), &c, ext(0.1, 3.0), 1e-6));
    assert!(top.one_run(ext(0.0, 1.0), &c, ext(0.0, TAU), 1e-6));
    // and from the circle's side
    assert!(c.one_run(ext(0.0, TAU), &top, ext(0.0, 1.0), 1e-6));
}

#[test]
fn a_line_crosses_a_circle_once_or_twice() {
    // a line at a small angle through the circle near (1, 0)
    let l = line(p(0.5, -0.05), p(1.5, 0.05));
    let c = circle();
    assert!(c.one_run(ext(0.0, TAU), &l, ext(0.0, 1.0), 1e-6));
    // a chord through the middle: two crossings
    let chord = line(p(-2.0, 0.0), p(2.0, 0.0));
    assert!(!c.one_run(ext(0.0, TAU), &chord, ext(0.0, 1.0), 1e-6));
    assert!(c.one_run(ext(0.0, TAU), &chord, ext(0.6, 1.0), 1e-6));
}

#[test]
fn two_lines_meet_in_one_run() {
    let a = line(p(0.0, 0.0), p(1.0, 0.0));
    let b = line(p(0.0, 0.1), p(1.0, 0.0));
    assert!(a.one_run(ext(0.0, 1.0), &b, ext(0.0, 1.0), 1e-6));
    assert!(!a.one_run(ext(0.0, 1.0), &b, ext(1.0, 1.0), 1e-6));
}

#[test]
fn a_line_touching_a_circle_is_proved_one_meeting() {
    let top = line(p(-2.0, 1.0), p(2.0, 1.0));
    let c = circle();
    for (x, xo, y, yo) in [
        (&c, ext(0.0, TAU), &top, ext(0.0, 1.0)),
        (&top, ext(0.0, 1.0), &c, ext(0.0, TAU)),
    ] {
        let m = x
            .meetings(xo, y, yo, 1e-6, &mut Budget::new(1 << 20), &Stop::new())
            .unwrap();
        assert!(m.proved, "{m:?}");
        assert_eq!(m.meets.len(), 1, "{m:?}");
        let Meeting::Point { t, .. } = m.meets[0] else {
            panic!("{m:?}")
        };
        let on_circle = if std::ptr::eq(x, &c) { t[0] } else { t[1] };
        assert!((on_circle - FRAC_PI_2).abs() < 1e-2, "{m:?}");
    }
}

#[test]
fn bad_ranges_prove_nothing() {
    let c = circle();
    let l = line(p(0.0, 0.0), p(1.0, 1.0));
    assert!(!c.one_run(ext(0.0, TAU), &l, ext(0.0, 0.0), 1e-6));
    if let Some(e) = Extent1d::new(0.0, f64::INFINITY) {
        assert!(!c.one_run(ext(0.0, TAU), &l, e, 1e-6));
    }
}

/// The ellipse of half axes 2 (along x) and 1 about `(0, y)` in the xy plane.
fn ellipse_at(y: f64) -> Curve {
    let f = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    )
}

#[test]
fn two_ellipses_touching_are_one_touch() {
    // About the origin and about (0, 2): they touch at (0, 1), the second's bottom (3 pi / 2).
    let (a, b) = (ellipse_at(0.0), ellipse_at(2.0));
    let bottom = 3.0 * FRAC_PI_2;
    assert!(a.one_run(ext(0.0, TAU), &b, ext(bottom - 0.3, bottom + 0.3), 1e-6));
    assert!(b.one_run(
        ext(0.0, TAU),
        &a,
        ext(FRAC_PI_2 - 0.3, FRAC_PI_2 + 0.3),
        1e-6
    ));
    // Over a whole turn too, and not for a reach not above zero.
    assert!(a.one_run(ext(0.0, TAU), &b, ext(0.0, TAU), 1e-6));
    assert!(!a.one_run(ext(0.0, TAU), &b, ext(bottom - 0.3, bottom + 0.3), 0.0));
    // About (0, 1.5) the second crosses the first twice near its bottom, half a
    // millimetre inside it between.
    let c = ellipse_at(1.5);
    assert!(!a.one_run(ext(0.0, TAU), &c, ext(bottom - 0.8, bottom + 0.8), 1e-6));
    // The meetings prove the touch is their one meeting, at (0, 1).
    let m = a
        .meetings(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            1e-6,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    assert!(m.proved, "{m:?}");
    assert_eq!(m.meets.len(), 1, "{m:?}");
    let Meeting::Point { t, .. } = m.meets[0] else {
        panic!("{m:?}")
    };
    assert!(a.point(t[0]).distance(p(0.0, 1.0)) < 1e-6, "{m:?}");
}

/// The reach of the tests below, and the width of their curves' features in reaches: small
/// enough for all of a curve to be one place of the search.
const R: f64 = 1e-5;
const WIDTHS: [f64; 3] = [10.0, 30.0, 100.0];

/// A curve in the xy plane, its points `(k w, h)` in reaches moved up by `up`.
fn nurbs(knots: &[f64], w: f64, up: f64, points: &[(f64, f64)]) -> Curve {
    let points = points
        .iter()
        .map(|&(k, h)| [k * w * R, up + h * R, 0.0])
        .collect();
    let knots = KnotVector::new(2, knots.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// Two parabola bowls with a corner between them `peak` reaches high, their lowest points at
/// `-w` and `w`, at height nought.
fn bowls(w: f64, up: f64, peak: f64) -> Curve {
    nurbs(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        w,
        up,
        &[
            (-2.0, peak),
            (-1.0, -peak),
            (0.0, peak),
            (1.0, -peak),
            (2.0, peak),
        ],
    )
}

/// `a`'s meetings with `b` found from either: how many, and whether proved.
fn both_ways(a: &Curve, ao: Extent1d, b: &Curve, bo: Extent1d) -> [(usize, bool); 2] {
    [(a, ao, b, bo), (b, bo, a, ao)].map(|(x, xo, y, yo)| {
        let m = x
            .meetings(xo, y, yo, R, &mut Budget::new(1 << 20), &Stop::new())
            .unwrap();
        (m.meets.len(), m.proved)
    })
}

#[test]
fn two_bowls_with_a_corner_between_them_are_not_one_touch() {
    // Row PF8438: each bowl touches the line, or the circle's top, and between them the curve
    // rises to twice the reach. Its second derivative has one sign in each span, and at the
    // knot between them the slope goes back from rising to falling.
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    let c = circle();
    for w in WIDTHS {
        let b = bowls(w, 0.0, 2.0);
        assert!(!axis.one_run(ext(0.0, 1.0), &b, ext(0.0, 2.0), R), "{w}");
        assert!(axis.one_run(ext(0.0, 1.0), &b, ext(0.0, 1.0), R), "{w}");
        for (count, proved) in both_ways(&b, ext(0.0, 2.0), &axis, ext(0.0, 1.0)) {
            assert!(count == 2 || !proved, "{w}: {count} {proved}");
        }
        let on_top = bowls(w, 1.0, 2.0);
        assert!(!c.one_run(ext(0.0, TAU), &on_top, ext(0.0, 2.0), R), "{w}");
        assert!(c.one_run(ext(0.0, TAU), &on_top, ext(0.0, 1.0), R), "{w}");
        for (count, proved) in both_ways(&on_top, ext(0.0, 2.0), &c, ext(0.0, TAU)) {
            assert!(count == 2 || !proved, "{w}: {count} {proved}");
        }
    }
}

#[test]
fn a_corner_that_leaves_one_run_is_still_one_touch() {
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    let c = circle();
    for w in WIDTHS {
        // a peak half the reach high: the curve is within the reach all the way between
        assert!(
            axis.one_run(ext(0.0, 1.0), &bowls(w, 0.0, 0.5), ext(0.0, 2.0), R),
            "{w}"
        );
        assert!(
            c.one_run(ext(0.0, TAU), &bowls(w, 1.0, 0.5), ext(0.0, 2.0), R),
            "{w}"
        );
        // a corner on the line, the curve falling to it and rising from it
        let vee = nurbs(
            &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            w,
            0.0,
            &[(-2.0, 6.0), (-1.0, 2.0), (0.0, 0.0), (1.0, 2.0), (2.0, 6.0)],
        );
        assert!(axis.one_run(ext(0.0, 1.0), &vee, ext(0.0, 2.0), R), "{w}");
        assert_eq!(
            both_ways(&vee, ext(0.0, 2.0), &axis, ext(0.0, 1.0)),
            [(1, true); 2],
            "{w}"
        );
    }
}

#[test]
fn a_bowl_that_dips_through_the_line_is_not_one_touch() {
    // y = 3 ((x / w)² − 1) reaches, x from -2 w to 2 w: it crosses y = 0 at -w and w, and is
    // three reaches below it between them. One sign of its second derivative, two meetings.
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    for w in WIDTHS {
        let b = nurbs(
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            w,
            0.0,
            &[(-2.0, 9.0), (0.0, -15.0), (2.0, 9.0)],
        );
        assert!(!axis.one_run(ext(0.0, 1.0), &b, ext(0.0, 1.0), R), "{w}");
        // from its lowest point on, and from beside it, it crosses once
        assert!(axis.one_run(ext(0.0, 1.0), &b, ext(0.5, 1.0), R), "{w}");
        assert!(axis.one_run(ext(0.0, 1.0), &b, ext(0.4, 1.0), R), "{w}");
        for (count, proved) in both_ways(&b, ext(0.0, 1.0), &axis, ext(0.0, 1.0)) {
            assert!(count == 2 || !proved, "{w}: {count} {proved}");
        }
    }
}

#[test]
fn a_nurbs_circle_touched_at_a_joint_of_its_arcs_keeps_its_proof() {
    // The unit circle turned by `turn`, as four quarter arcs, the second four times as long in
    // its parameter as the first: its slope jumps in length at each joint and keeps its
    // direction. The line, and a circle of radius 2 from outside, touch it at the
    // joint at parameter 1.
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for turn in [0.0, 0.3, 1.1, 2.5] {
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        let at = |x: f64, y: f64| [x * cos - y * sin, x * sin + y * cos, 0.0];
        let points = vec![
            at(1.0, 0.0),
            at(1.0, 1.0),
            at(0.0, 1.0),
            at(-1.0, 1.0),
            at(-1.0, 0.0),
            at(-1.0, -1.0),
            at(0.0, -1.0),
            at(1.0, -1.0),
            at(1.0, 0.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 5.0, 5.0, 6.0, 6.0, 7.0, 7.0, 7.0];
        let weights = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
        let c = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap(),
        ));
        let to = |[x, y, _]: [f64; 3]| p(x, y);
        let tangent = line(to(at(-1.0, 1.0)), to(at(1.0, 1.0)));
        let big = {
            let f = Frame::new(to(at(0.0, 3.0)), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap())
        };
        for reach in [1e-6, R] {
            assert!(
                tangent.one_run(ext(0.0, 1.0), &c, ext(0.8, 1.8), reach),
                "{turn} {reach}"
            );
            assert!(
                big.one_run(ext(0.0, TAU), &c, ext(0.98, 1.08), reach),
                "{turn} {reach}"
            );
        }
        assert_eq!(
            both_ways(&c, ext(0.0, 7.0), &tangent, ext(0.0, 1.0)),
            [(1, true); 2],
            "{turn}"
        );
    }
}

/// The cubic over `[-e, e]` whose coordinates in reaches are the polynomials with the blossoms
/// `f`, moved by `to`.
fn cubic(
    e: f64,
    f: &dyn Fn(f64, f64, f64) -> [f64; 3],
    to: &dyn Fn([f64; 3]) -> [f64; 3],
) -> Curve {
    let points = [[-e, -e, -e], [-e, -e, e], [-e, e, e], [e, e, e]]
        .iter()
        .map(|&[a, b, c]| to(f(a, b, c).map(|x| x * R)))
        .collect();
    let k = KnotVector::new(3, vec![-e, -e, -e, -e, e, e, e, e]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
}

#[test]
fn a_curve_that_leaves_to_the_side_and_comes_back_is_not_one_run() {
    // x = w s, y = s² / 4, z = 10 (s³ − s) reaches: at s = -1, 0 and 1 within a quarter of a
    // reach of the x axis, and 3.8 reaches beside it between. Its y alone is one shallow bowl.
    // The same about the circle's top, z across the circle's plane.
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    let c = circle();
    let over = ext(-1.2, 1.2);
    for w in WIDTHS {
        let f = |a: f64, b: f64, c: f64| {
            let x = (a + b + c) / 3.0;
            let y = (a * b + b * c + c * a) / 12.0;
            [w * x, y, 10.0 * (a * b * c - x)]
        };
        let s = cubic(1.2, &f, &|q| q);
        assert!(!axis.one_run(ext(0.0, 1.0), &s, over, R), "{w}");
        for (count, proved) in both_ways(&s, over, &axis, ext(0.0, 1.0)) {
            assert!(count == 3 || !proved, "{w}: {count} {proved}");
        }
        let s = cubic(1.2, &f, &|[x, y, z]| [x, 1.0 + y, z]);
        assert!(!c.one_run(ext(0.0, TAU), &s, over, R), "{w}");
        for (count, proved) in both_ways(&s, over, &c, ext(0.0, TAU)) {
            assert!(count == 3 || !proved, "{w}: {count} {proved}");
        }
    }
}

#[test]
fn a_curve_that_rounds_an_end_of_the_line_is_not_one_run() {
    // x = 5 − 20 s², y = s² / 5, z = 0 reaches: along the x axis past its end at 0, and back
    let f = |a: f64, b: f64, c: f64| {
        let q = (a * b + b * c + c * a) / 3.0;
        [5.0 - 20.0 * q, 0.2 * q + 0.01 * a * b * c, 0.0]
    };
    let s = cubic(1.0, &f, &|q| q);
    let (whole, half) = (ext(-1.0, 1.0), ext(0.1, 1.0));
    let axis = line(p(-1.0, 0.0), p(0.0, 0.0));
    assert!(!axis.one_run(ext(0.0, 1.0), &s, whole, R));
    assert!(axis.one_run(ext(0.0, 1.0), &s, half, R));
    // a line that runs on past it has no end there
    let long = line(p(-1.0, 0.0), p(1.0, 0.0));
    assert!(long.one_run(ext(0.0, 1.0), &s, whole, R));
}

#[test]
fn a_touch_in_a_leaning_plane_keeps_its_proof() {
    // The circle of radius 1 in a plane along no axis, and its tangent at 0.7.
    let f = Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap();
    let c = Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let j = c.jet::<1>(0.7, Approach::Above);
    let tangent = line(j.point - j.d[0], j.point + j.d[0]);
    assert_eq!(
        both_ways(&c, ext(0.0, TAU), &tangent, ext(0.0, 1.0)),
        [(1, true); 2]
    );
}

#[test]
fn a_circle_touching_another_from_within_is_one_run() {
    // the unit circle and the circle of radius 2 about (0, -1): the quadratic of the greater
    // along the lesser is greatest, nought, at (0, 1), and the lesser's along the greater least
    let c = circle();
    let f = Frame::new(p(0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let big = Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap());
    let (whole, near) = (ext(0.0, TAU), ext(FRAC_PI_2 - 0.05, FRAC_PI_2 + 0.05));
    assert!(big.one_run(whole, &c, near, R));
    assert!(c.one_run(whole, &big, near, R));
    assert_eq!(both_ways(&c, whole, &big, whole), [(1, true); 2]);
}

/// The curve over `[-1, 1]` whose coordinates in reaches have the blossoms `f`, of degree 2.
fn quadratic(f: &dyn Fn(f64, f64) -> [f64; 3]) -> Curve {
    let points = [[-1.0, -1.0], [-1.0, 1.0], [1.0, 1.0]]
        .iter()
        .map(|&[a, b]| f(a, b).map(|x| x * R))
        .collect();
    let k = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
}

#[test]
fn a_chord_between_the_ends_of_an_arc_meets_it_twice() {
    // The circle over [a, 2 pi - a] and the chord between its ends, across the sector left
    // out: half way the nearest point of the arc is an end, sin(a) = 200 reaches away. The
    // same arc run the other way, and an ellipse's.
    let a = 0.002;
    let arc = ext(a, TAU - a);
    let (x, y) = (fmath::cos(a), fmath::sin(a));
    let back =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Reversed).unwrap());
    let chord = line(p(x, -y), p(x, y));
    let one = ext(0.0, 1.0);
    for c in [circle(), back] {
        assert!(!c.one_run(arc, &chord, one, R));
        assert!(!chord.one_run(one, &c, arc, R));
        // each end alone, from either side
        assert!(c.one_run(arc, &chord, ext(0.0, 0.5), R));
        assert!(c.one_run(arc, &chord, ext(0.5, 1.0), R));
        assert!(chord.one_run(one, &c, ext(a, PI), R));
        // the whole turn runs beside the chord within the reach
        assert!(c.one_run(ext(0.0, TAU), &chord, one, R));
        for (count, proved) in both_ways(&c, arc, &chord, one) {
            assert!(count == 2 || !proved, "{count} {proved}");
        }
    }
    let e = ellipse_at(0.0);
    let chord = line(p(2.0 * x, -y), p(2.0 * x, y));
    assert!(!e.one_run(arc, &chord, one, R));
    assert!(!chord.one_run(one, &e, arc, R));
    assert!(e.one_run(arc, &chord, ext(0.0, 0.5), R));
    for (count, proved) in both_ways(&e, arc, &chord, one) {
        assert!(count == 2 || !proved, "{count} {proved}");
    }
}

#[test]
fn a_curve_all_past_the_end_of_a_line_can_meet_it_twice() {
    // (5 - 4.8 s², 0.2 s² + 0.05 s, 0) reaches: both ends within the reach of the line's end at
    // the origin, the middle five reaches past it, all of it on the far side
    let s = quadratic(&|a, b| [5.0 - 4.8 * a * b, 0.2 * a * b + 0.025 * (a + b), 0.0]);
    let (axis, one) = (line(p(-1.0, 0.0), p(0.0, 0.0)), ext(0.0, 1.0));
    let whole = ext(-1.0, 1.0);
    assert!(!axis.one_run(one, &s, whole, R));
    assert!(axis.one_run(one, &s, ext(0.0, 1.0), R));
    assert!(axis.one_run(one, &s, ext(-1.0, 0.0), R));
    for (count, proved) in both_ways(&s, whole, &axis, one) {
        assert!(count == 2 || !proved, "{count} {proved}");
    }
    // a line shorter than the reach is no closed curve
    let short = line(p(-0.5 * R, 0.0), p(0.0, 0.0));
    assert!(!short.one_run(one, &s, whole, R));
}

#[test]
fn a_curve_past_the_reach_only_by_two_directions_together_is_not_one_run() {
    // (20 s, 0.9 (s² - 1), 0.8 + 0.05 s) reaches along the x axis: within the reach in y and in
    // z alone all along, and sqrt(1.45) reaches away half way
    let s = quadratic(&|a, b| [10.0 * (a + b), 0.9 * (a * b - 1.0), 0.8 + 0.025 * (a + b)]);
    let (axis, one) = (line(p(-1.0, 0.0), p(1.0, 0.0)), ext(0.0, 1.0));
    let whole = ext(-1.0, 1.0);
    assert!(!axis.one_run(one, &s, whole, R));
    // the greatest distance is under 1.3 reaches: one run at that
    assert!(axis.one_run(one, &s, whole, 1.3 * R));
    for (count, proved) in both_ways(&s, whole, &axis, one) {
        assert!(count == 2 || !proved, "{count} {proved}");
    }
}

#[test]
fn a_line_that_touches_an_arc_at_its_end_is_one_run() {
    // y = 1 and the circle from its top on, and up to it: the nearest point goes from the arc
    // to its end within the run
    let (top, one) = (line(p(-2.0, 1.0), p(2.0, 1.0)), ext(0.0, 1.0));
    for arc in [ext(FRAC_PI_2, 3.0), ext(0.1, FRAC_PI_2)] {
        assert!(circle().one_run(arc, &top, one, R), "{arc:?}");
        assert!(top.one_run(one, &circle(), arc, R), "{arc:?}");
    }
}

#[test]
fn what_is_proved_one_run_is_one_run_at_many_points() {
    // Quadratics of many shapes near the end of the x axis at the origin, and near the end of
    // an arc of the ellipse and of the circle there, each arc leaving the origin upwards. The distance is worked out apart from the certificate: to the
    // segment in closed form, to an arc from its nearest of many points.
    const STEPS: u32 = 400;
    let one = ext(0.0, 1.0);
    let axis = line(p(-1.0, 0.0), p(0.0, 0.0));
    let to_axis = |q: Point3| Vec3::new(q.x.max(0.0), q.y, q.z).length();
    // about (-2, 0) with half axes 2 and 1, and about (-1, 0) with radius 1: up from the origin
    let round = |a: f64| {
        let f = Frame::new(p(-a, 0.0), Vec3::Z, Vec3::X).unwrap();
        Curve::Ellipse(
            Ellipse::new(f, Length::from_mm(a), Length::from_mm(1.0), Sense::Forward).unwrap(),
        )
    };
    let arc = ext(0.0, 1.0);
    let to_arc = |c: &Curve, q: Point3| {
        (0..=STEPS)
            .map(|i| {
                c.point(f64::from(i) * 60.0 * R / f64::from(STEPS))
                    .distance(q)
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (mut proved, mut two) = ([0, 0], 0);
    let mut shapes = Vec::new();
    for x0 in [-3.0, 0.4, 5.0] {
        for x1 in [0.1, 6.0] {
            for x2 in [-4.8, 0.2] {
                for y0 in [-1.2, 0.3] {
                    for y1 in [0.1, 3.0] {
                        for y2 in [-3.0, 0.2, 2.0] {
                            for z in [0.0, 0.7] {
                                shapes.push([x0, x1, x2, y0, y1, y2, z]);
                            }
                        }
                    }
                }
            }
        }
    }
    for shape @ [x0, x1, x2, y0, y1, y2, z] in shapes {
        let s = quadratic(&|a, b| {
            let (m, q) = ((a + b) / 2.0, a * b);
            [
                x0 + x1 * m + x2 * q,
                y0 + y1 * m + y2 * q,
                z * (1.0 - 0.5 * q),
            ]
        });
        for (k, c) in [&axis, &round(2.0), &round(1.0)].into_iter().enumerate() {
            let gap = |i: u32| {
                let q = s.point(-1.0 + 2.0 * f64::from(i) / f64::from(STEPS));
                if k == 0 { to_axis(q) } else { to_arc(c, q) }
            };
            // the runs surely apart: a point well past the reach between two well within
            let (mut runs, mut out) = (0, true);
            for i in 0..=STEPS {
                let g = gap(i);
                if g < 0.97 * R && out {
                    runs += 1;
                    out = false;
                } else if g > 1.03 * R {
                    out = true;
                }
            }
            let over = if k == 0 { one } else { arc };
            let said = c.one_run(over, &s, ext(-1.0, 1.0), R);
            assert!(!said || runs <= 1, "{k} {shape:?}: {runs} runs");
            if runs > 1 {
                two += 1;
            } else {
                proved[usize::from(said)] += 1;
            }
        }
    }
    // most of the single runs are proved, and the shapes hold double ones
    assert!(proved[1] > 9 * proved[0] && two > 30, "{proved:?} {two}");
}

/// The NURBS line from `a` to `b` over `[from, to]`.
fn nurbs_line(from: f64, to: f64, a: Point3, b: Point3, weight: Option<f64>) -> Curve {
    let k = KnotVector::new(1, vec![from, from, to, to]).unwrap();
    let points = vec![[a.x, a.y, a.z], [b.x, b.y, b.z]];
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, points, weight.map(|w| vec![w, w])).unwrap(),
    ))
}

#[test]
fn a_nurbs_line_far_past_its_knots_proves_nothing() {
    // Knots [B, B + 3], B = 2^40, from x = p, the double nearest B / 3, to p + 1. Run on to 0 it
    // is at x = p - B / 3 = -1 / 49152, where its slope rounded gives 0. The other curve,
    // x = -2^-16, y = 16 R t (1 - t), leaves the line and comes back, four reaches off between.
    let b = 1_099_511_627_776.0;
    let x = b / 3.0;
    let l = nurbs_line(b, b + 3.0, p(x, 0.0), p(x + 1.0, 0.0), None);
    let at = -1.0 / 65536.0;
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[at, 0.0, 0.0], [at, 8.0 * R, 0.0], [at, 0.0, 0.0]];
    let s = Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()));
    let one = ext(0.0, 1.0);
    assert!(!l.one_run(one, &s, one, R));
    // and a little past the knots
    let near = nurbs_line(0.0, 1.0, p(0.0, 0.0), p(1.0, 0.0), None);
    assert!(!near.one_run(ext(-0.5, 1.0), &s, one, R));
}

#[test]
fn a_nurbs_line_within_its_knots_is_read_as_the_line_it_is() {
    let c = circle();
    let whole = ext(0.0, TAU);
    for (from, to) in [(0.0, 1.0), (-3.0, 4.0), (1e6, 1e6 + 3.0)] {
        for weight in [None, Some(0.3)] {
            let long = to - from;
            // y = 1 touches the circle's top once
            let top = nurbs_line(from, to, p(-2.0, 1.0), p(2.0, 1.0), weight);
            for over in [ext(from, to), ext(from + 0.25 * long, to)] {
                assert!(top.one_run(over, &c, whole, R), "{from} {weight:?}");
                assert!(c.one_run(whole, &top, over, R), "{from} {weight:?}");
            }
            // y = 0 crosses it twice, and its half from the middle on once
            let chord = nurbs_line(from, to, p(-2.0, 0.0), p(2.0, 0.0), weight);
            let turn = ext(-FRAC_PI_2, 1.5 * PI);
            assert!(!chord.one_run(ext(from, to), &c, turn, R));
            let half = ext(from + 0.5 * long, to);
            assert!(chord.one_run(half, &c, turn, R), "{from} {weight:?}");
        }
    }
}
