// Written for solidcorex. Apache-2.0.
//! Where a planar curve touches a line or a circle ([`scx_curve::touch`]), against closed forms,
//! on turned, moved and far copies, and against a dense walk of random curves.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::touch::{NearestTouch, NoTouch, Partner, Touch, TouchPick, TouchTolerance};
use scx_curve::{Circle2, Curve2, Ellipse2, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};

const TOL: TouchTolerance = TouchTolerance {
    length: 1e-6,
    kink: 1e-6,
};

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn spline(degree: usize, knots: &[f64], points: &[[f64; 2]], weights: Option<&[f64]>) -> Curve2 {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsCurve::new(knots, points.to_vec(), weights.map(<[f64]>::to_vec))
        .unwrap()
        .into()
}

/// One Bezier piece over `[0, 1]`.
fn bezier(points: &[[f64; 2]]) -> Curve2 {
    let n = points.len();
    let knots: Vec<f64> = [vec![0.0; n], vec![1.0; n]].concat();
    spline(n - 1, &knots, points, None)
}

fn line(x: f64, y: f64, angle: f64) -> Partner {
    Partner::Line {
        at: pt(x, y),
        along: UnitVec2::from_angle(angle).unwrap(),
    }
}

fn circle(x: f64, y: f64, radius: f64) -> Partner {
    Partner::Circle {
        centre: pt(x, y),
        radius,
    }
}

fn all(c: &Curve2, over: Extent1d, partner: Partner) -> Vec<Touch> {
    c.touches(over, partner, TOL, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap()
        .found
}

fn pick(c: &Curve2, partner: Partner, pick: TouchPick) -> Result<NearestTouch, NoTouch> {
    let mut budget = Budget::new(1 << 20);
    c.nearest_touch(ext(0.0, 1.0), partner, pick, TOL, &mut budget, &Stop::new())
}

fn near(x: f64, y: f64) -> TouchPick {
    TouchPick::Near {
        guess: pt(x, y),
        reach: f64::INFINITY,
    }
}

/// An S: `y = 36 t (t - 1/2) (t - 1)`, `x = 6 t`, highest at `t = 1/2 - 1/sqrt(12)` with
/// `y = sqrt(3)`, lowest as far below on the other side.
const S: [[f64; 2]; 4] = [[0.0, 0.0], [2.0, 6.0], [4.0, -6.0], [6.0, 0.0]];

fn high() -> f64 {
    0.5 - 1.0 / 12.0_f64.sqrt()
}

#[test]
fn an_s_touches_a_level_line_at_its_top_and_its_bottom() {
    let found = all(&bezier(&S), ext(0.0, 1.0), line(-3.0, 1.0, 0.0));
    let r3 = 3.0_f64.sqrt();
    assert_eq!(found.len(), 2, "{found:?}");
    for (t, (at, y)) in found.iter().zip([(high(), r3), (1.0 - high(), -r3)]) {
        assert!((t.at - at).abs() < 1e-12, "{t:?}");
        assert!((t.gap - (y - 1.0)).abs() < 1e-12);
        assert!((t.on_partner - (6.0 * at + 3.0)).abs() < 1e-11);
        assert!(t.turns && !t.tangent && t.over == [t.at, t.at]);
    }
    let guess = pick(&bezier(&S), line(-3.0, 1.0, 0.0), near(5.0, 0.0)).unwrap();
    assert_eq!((guess.touch, guess.tied), (found[1], vec![]));
    let least = pick(&bezier(&S), line(-3.0, 1.0, 0.0), TouchPick::LeastGap).unwrap();
    assert_eq!((least.touch, least.tied), (found[0], vec![]));
}

#[test]
fn equally_good_places_are_all_given_whichever_way_the_figure_is_turned() {
    // the line through the middle of the S: both turns are sqrt(3) from it
    for (turn, dx, dy) in [
        (0.0, 0.0, 0.0),
        (0.7, 13.0, -4.0),
        (2.9, 1e6, -1e6),
        (-1.3, -3.7e5, 8.1e5),
    ] {
        let place = |p: [f64; 2]| {
            let v = Vec2::new(p[0], p[1]).rotate(turn) + Vec2::new(dx, dy);
            [v.x, v.y]
        };
        let c = bezier(&S.map(place));
        let [x, y] = place([0.0, 0.0]);
        let best = pick(&c, line(x, y, turn), TouchPick::LeastGap).unwrap();
        assert_eq!(best.tied.len(), 1, "{best:?}");
        assert!((best.touch.at - high()).abs() < 1e-8, "{best:?}");
        assert!((best.tied[0].at - (1.0 - high())).abs() < 1e-8);
        assert!((best.touch.gap - 3.0_f64.sqrt()).abs() < 1e-8);
        let [gx, gy] = place([3.0, 0.0]);
        let halfway = pick(&c, line(x, y, turn), near(gx, gy)).unwrap();
        assert_eq!(halfway.tied.len(), 1, "as far from both");
        assert!((halfway.touch.at - high()).abs() < 1e-8);
    }
}

#[test]
fn a_tangent_line_is_told_from_one_a_little_off() {
    let top = 3.0_f64.sqrt();
    for (off, tangent) in [(0.0, true), (0.9e-6, true), (1.1e-6, false), (-0.5, false)] {
        let t = pick(&bezier(&S), line(0.0, top + off, 0.0), near(1.0, 2.0)).unwrap();
        assert_eq!(t.touch.tangent, tangent, "{off}");
        assert!((t.touch.gap + off).abs() < 1e-14);
    }
}

#[test]
fn an_arch_and_a_circle_over_it_touch_at_the_arch_s_top() {
    // y = 4 t (1 - t), x = 4 t - 2: a parabola of radius 2 at its top (0, 1)
    let arch = bezier(&[[-2.0, 0.0], [0.0, 2.0], [2.0, 0.0]]);
    let t = all(&arch, ext(0.0, 1.0), circle(0.0, 4.0, 3.0));
    // the distance from (0, 4): x^2 + (3 + x^2/4)^2 turns at x = 0 alone
    assert_eq!(t.len(), 1, "{t:?}");
    assert!((t[0].at - 0.5).abs() < 1e-12 && t[0].gap.abs() < 1e-12 && t[0].tangent);
    assert!((t[0].on_partner + FRAC_PI_2).abs() < 1e-12);
    // from (0, -2) inside: x^2 + (3 - x^2/4)^2, turning at 0 and where x^2 = 4 (the ends' x)
    let inside = all(&arch, ext(0.0, 1.0), circle(0.0, -2.0, 5.0));
    assert!(
        (inside
            .iter()
            .find(|t| (t.at - 0.5).abs() < 1e-9)
            .unwrap()
            .gap
            + 2.0)
            .abs()
            < 1e-12
    );
}

#[test]
fn a_curve_through_the_circle_s_centre_does_not_touch_there() {
    let straight = bezier(&[[-1.0, 0.0], [0.5, 0.0], [2.0, 0.0]]);
    assert_eq!(all(&straight, ext(0.0, 1.0), circle(0.0, 0.0, 0.5)), []);
    assert_eq!(
        pick(&straight, circle(0.0, 0.0, 0.5), TouchPick::LeastGap),
        Err(NoTouch::NeverTurns)
    );
}

#[test]
fn a_round_curve_s_turns_at_its_quarter_points_are_each_found_once() {
    let frame = Frame2::new(pt(3.0, 5.0), Vec2::X).unwrap();
    let mm = Length::from_mm;
    let round = Curve2::from(Circle2::new(frame, mm(2.0), Sense::Forward).unwrap());
    let oval = Curve2::from(Ellipse2::new(frame, mm(4.0), mm(2.0), Sense::Reversed).unwrap());
    for c in [round, oval] {
        for from in [0.0, 1.0, FRAC_PI_2, -PI] {
            let found = all(&c, ext(from, from + TAU), line(0.0, 0.0, 0.0));
            let mut gaps: Vec<f64> = found.iter().map(|t| t.gap).collect();
            gaps.sort_by(f64::total_cmp);
            assert_eq!(gaps.len(), 2, "{from}: {found:?}");
            assert!((gaps[0] - 3.0).abs() < 1e-12 && (gaps[1] - 7.0).abs() < 1e-12);
        }
    }
}

#[test]
fn a_rational_arc_touches_a_circle_beside_it_on_the_line_of_centres() {
    // a quarter of the unit circle; the circle about (3, 3) of radius 3
    let w = 0.5_f64.sqrt();
    let points = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let arc = spline(2, &knots, &points, Some(&[1.0, w, 1.0]));
    let t = pick(&arc, circle(3.0, 3.0, 3.0), TouchPick::LeastGap).unwrap();
    assert!(t.tied.is_empty() && t.touch.turns);
    assert!((t.touch.at - 0.5).abs() < 1e-12);
    assert!((t.touch.gap - (18.0_f64.sqrt() - 4.0)).abs() < 1e-12);
    assert!((t.touch.on_partner + 0.75 * PI).abs() < 1e-12);
}

/// A smooth curve level from `x = 1` to `x = 2`, rising to it and falling from it.
fn table() -> Curve2 {
    let points = [
        [0.0, -1.0],
        [0.5, 0.0],
        [1.0, 0.0],
        [1.5, 0.0],
        [2.0, 0.0],
        [2.5, 0.0],
        [3.0, -1.0],
    ];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    spline(2, &knots, &points, None)
}

#[test]
fn a_level_stretch_is_one_place_given_with_its_length() {
    let c = table();
    let found = all(&c, ext(0.0, 3.0), line(0.0, 0.25, 0.0));
    let [t] = found.as_slice() else {
        panic!("{found:?}")
    };
    assert!((t.gap + 0.25).abs() < 1e-6 && !t.turns);
    assert!((t.over[0] - 1.0).abs() < 1e-5 && (t.over[1] - 2.0).abs() < 1e-5);
    // the place nearest to a guess is the foot on the stretch, not its middle
    let near = |x: f64| {
        let pick = TouchPick::Near {
            guess: pt(x, 1.0),
            reach: 1.5,
        };
        let mut budget = Budget::new(1 << 20);
        c.nearest_touch(
            ext(0.0, 3.0),
            line(0.0, 0.25, 0.0),
            pick,
            TOL,
            &mut budget,
            &Stop::new(),
        )
    };
    assert!((near(1.2).unwrap().touch.point.x - 1.2).abs() < 1e-6);
    assert!((near(0.5).unwrap().touch.point.x - 1.0).abs() < 1e-5);
    let Err(NoTouch::OutOfReach { nearest, distance }) = near(9.0) else {
        panic!("out of reach")
    };
    assert!((nearest.point.x - 2.0).abs() < 1e-5);
    assert!((distance - 50.0_f64.sqrt()).abs() < 1e-5);
}

#[test]
fn an_inflection_along_the_line_is_a_touch_that_does_not_turn() {
    // y = (2 t - 1)^3, x = 2 t - 1
    let c = bezier(&[
        [-1.0, -1.0],
        [-1.0 / 3.0, 1.0],
        [1.0 / 3.0, -1.0],
        [1.0, 1.0],
    ]);
    let t = pick(&c, line(0.0, 0.0, 0.0), TouchPick::LeastGap).unwrap();
    assert!(t.tied.is_empty());
    assert!(t.touch.tangent && !t.touch.turns, "{t:?}");
    assert!((t.touch.at - 0.5).abs() < 1e-3);
}

#[test]
fn a_corner_and_an_end_are_no_touches_but_a_smooth_joint_is() {
    // two parabolas meeting at (1, 1), the second leaving at the angle given to the first
    let tent = |down: f64| {
        let points = [
            [0.0, 0.0],
            [0.5, 1.0],
            [1.0, 1.0],
            [1.5, 1.0 - down],
            [2.0, 0.0],
        ];
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
        spline(2, &knots, &points, None)
    };
    // smooth and level at the joint
    let smooth = all(&tent(0.0), ext(0.0, 2.0), line(0.0, 3.0, 0.0));
    assert_eq!(smooth.len(), 1, "{smooth:?}");
    assert!((smooth[0].point.x - 1.0).abs() < 1e-5 && (smooth[0].gap + 2.0).abs() < 1e-9);
    // a corner of 0.2 radians across a line that leans between its two sides
    let bent = tent(0.5 * 0.2_f64.tan());
    assert_eq!(all(&bent, ext(0.0, 2.0), line(0.0, 3.0, -0.1)), []);
    // read as smooth, it is the place where the gap turns
    let wide = TouchTolerance {
        length: 1e-6,
        kink: 0.3,
    };
    let found = bent
        .touches(
            ext(0.0, 2.0),
            line(0.0, 3.0, -0.1),
            wide,
            &mut Budget::new(1 << 16),
            &Stop::new(),
        )
        .unwrap()
        .found;
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].point, pt(1.0, 1.0));
    // a joint a hair from smooth, the line's way between the two tangents
    let hair = all(&tent(4e-7), ext(0.0, 2.0), line(0.0, 3.0, -4e-7));
    assert_eq!(hair.len(), 1, "{hair:?}");
    // a curve that ends climbing touches nothing level
    let climb = bezier(&[[0.0, 0.0], [1.0, 1.0], [2.0, 3.0]]);
    assert_eq!(all(&climb, ext(0.0, 1.0), line(0.0, 3.0, 0.0)), []);
}

#[test]
fn a_curve_that_stops_touches_only_what_it_runs_along() {
    // the cusp (t^2, t^3) about t = 0, written for s = (t + 1) / 2: it points along x
    let cusp = bezier(&[
        [1.0, -1.0],
        [-1.0 / 3.0, 1.0],
        [-1.0 / 3.0, -1.0],
        [1.0, 1.0],
    ]);
    let level = all(&cusp, ext(0.0, 1.0), line(0.0, 0.0, 0.0));
    assert_eq!(level.len(), 1, "{level:?}");
    assert!((level[0].at - 0.5).abs() < 1e-3 && level[0].tangent);
    // it turns back there from a line across it, but is square to it
    assert_eq!(all(&cusp, ext(0.0, 1.0), line(-1.0, 0.0, FRAC_PI_2)), []);
}

#[test]
fn inputs_that_mean_nothing_are_refused_by_name() {
    let c = bezier(&S);
    let least = TouchPick::LeastGap;
    for bad in [
        circle(0.0, 0.0, 0.0),
        circle(0.0, 0.0, -1.0),
        circle(0.0, 0.0, 1e-7),
        circle(0.0, 0.0, f64::NAN),
        circle(f64::INFINITY, 0.0, 1.0),
        line(f64::NAN, 0.0, 0.0),
    ] {
        assert_eq!(pick(&c, bad, least), Err(NoTouch::Partner), "{bad:?}");
    }
    for (x, reach) in [(f64::NAN, 1.0), (0.0, -1.0), (0.0, f64::NAN)] {
        let guess = pt(x, 0.0);
        let asked = TouchPick::Near { guess, reach };
        assert_eq!(pick(&c, line(0.0, 0.0, 0.0), asked), Err(NoTouch::Guess));
    }
    // a tolerance under the rounding of coordinates a million out
    let far = line(1e6, 1e6, 0.3);
    for (length, kink) in [
        (1e-9, 1e-6),
        (0.0, 1e-6),
        (f64::NAN, 1e-6),
        (1e-6, 2.0),
        (1e-6, -1.0),
    ] {
        let tol = TouchTolerance { length, kink };
        let e = c
            .touches(
                ext(0.0, 1.0),
                far,
                tol,
                &mut Budget::new(1 << 16),
                &Stop::new(),
            )
            .unwrap_err();
        assert!(matches!(e, NoTouch::Tolerance { least } if (1.4e-8..1.5e-8).contains(&least)));
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Refused, "touch_tolerance")
        );
    }
    let outside = c.touches(
        ext(0.0, 2.0),
        far,
        TOL,
        &mut Budget::new(1 << 16),
        &Stop::new(),
    );
    assert!(matches!(
        outside,
        Err(NoTouch::Search(PropertyError::Range { .. }))
    ));
}

#[test]
fn every_budget_short_of_the_work_and_a_set_stop_end_it() {
    let c = table();
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let pick = near(1.7, 2.0);
        let found = c.nearest_touch(
            ext(0.0, 3.0),
            circle(1.5, 5.0, 2.0),
            pick,
            TOL,
            &mut budget,
            stop,
        );
        (found, budget.used())
    };
    let (found, used) = run(1 << 20, &Stop::new());
    assert!(found.is_ok() && used < 2_000, "{used}");
    assert_eq!(run(used, &Stop::new()).0, found);
    for limit in 0..used {
        let e = run(limit, &Stop::new()).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(1 << 20, &stop).0.unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}

#[test]
fn no_turn_of_a_random_curve_is_left_out() {
    let mut seed = 0x9e37_79b9_u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as f64 / (1_u64 << 31) as f64
    };
    for round in 0..60 {
        let degree = 2 + round % 4;
        let count = degree + 1 + round % 5;
        let inner = count - degree;
        let mut knots = vec![0.0; degree];
        knots.extend((0..=inner).map(|i| i as f64 / inner as f64));
        knots.extend(vec![1.0; degree]);
        let points: Vec<[f64; 2]> = (0..count).map(|_| [20.0 * next(), 20.0 * next()]).collect();
        let c = spline(degree, &knots, &points, None);
        let partner = if round % 2 == 0 {
            line(10.0 * next(), 10.0 * next(), 6.0 * next())
        } else {
            circle(20.0 * next(), 20.0 * next(), 1.0 + 5.0 * next())
        };
        let gap = |t: f64| {
            let p = c.point(t);
            match partner {
                Partner::Line { at, along } => along.cross(p - at),
                Partner::Circle { centre, radius } => p.distance(centre) - radius,
            }
        };
        let found = all(&c, ext(0.0, 1.0), partner);
        let steps = 4_000;
        let at = |i: usize| i as f64 / steps as f64;
        for i in 1..steps {
            let [a, b, d] = [i - 1, i, i + 1].map(|i| gap(at(i)));
            if (b - a) * (d - b) < 0.0 {
                let near = found
                    .iter()
                    .any(|t| (at(i - 1)..=at(i + 1)).contains(&t.at));
                assert!(
                    near,
                    "round {round}: a turn at {} is missing: {found:?}",
                    at(i)
                );
            }
        }
    }
}

fn round(x: f64, y: f64, radius: f64, sense: Sense) -> Curve2 {
    let frame = Frame2::new(pt(x, y), Vec2::X).unwrap();
    Circle2::new(frame, Length::from_mm(radius), sense)
        .unwrap()
        .into()
}

fn pick_over(
    c: &Curve2,
    over: Extent1d,
    partner: Partner,
    pick: TouchPick,
) -> Result<NearestTouch, NoTouch> {
    let mut budget = Budget::new(1 << 20);
    c.nearest_touch(over, partner, pick, TOL, &mut budget, &Stop::new())
}

#[test]
fn a_circle_on_its_own_circle_touches_it_all_along() {
    let c = round(0.0, 0.0, 1.0, Sense::Forward);
    let back = round(0.0, 0.0, 1.0, Sense::Reversed);
    for (c, a, b) in [
        (&c, 0.0, TAU),
        (&back, 0.0, TAU),
        (&c, 1.0, 1.0 + TAU),
        (&c, -FRAC_PI_2, -FRAC_PI_2 + TAU),
        (&c, 0.3, 5.0),
        (&back, FRAC_PI_2, PI),
        (&c, 0.1, 0.2),
    ] {
        let over = ext(a, b);
        let partner = circle(0.0, 0.0, 1.0);
        let found = all(c, over, partner);
        assert_eq!(found.len(), 1, "[{a}, {b}]: {found:?}");
        assert_eq!(found[0].over, [a, b]);
        assert!(found[0].tangent && !found[0].turns);
        // whatever the place asked for, in every quarter and at the ends, it is found there
        for i in 0..=24 {
            let t = a + (b - a) * f64::from(i) / 24.0;
            let guess = c.point(t);
            let asked = TouchPick::Near { guess, reach: 0.01 };
            let near = pick_over(c, over, partner, asked).unwrap();
            assert!(near.touch.point.distance(guess) < 1e-9, "{t}: {near:?}");
            assert_eq!(near.tied, []);
        }
    }
}

/// A closed curve that is level on both sides of its seam, with a loop under it. The
/// level stretch runs over the seam.
#[test]
fn a_stretch_over_the_seam_is_two_parts_and_one_nearest_place() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    // level from (2, 0) to (3, 0), round below and back to (1, 0), level to (2, 0)
    let points = [
        [2.0, 0.0],
        [2.5, 0.0],
        [3.0, 0.0],
        [5.0, 0.0],
        [2.0, -3.0],
        [-1.0, 0.0],
        [1.0, 0.0],
        [1.5, 0.0],
        [2.0, 0.0],
    ];
    let c = spline(2, &knots, &points, None);
    let over = ext(0.0, 4.0);
    let found = all(&c, over, line(0.0, 0.0, 0.0));
    let level: Vec<_> = found.iter().filter(|t| t.over[0] < t.over[1]).collect();
    assert_eq!(level.len(), 2, "{found:?}");
    assert!(level[0].over[0] == 0.0 && level[1].over[1] == 4.0);
    let asked = TouchPick::Near {
        guess: pt(2.0, 0.1),
        reach: 1.0,
    };
    let at_seam = pick_over(&c, over, line(0.0, 0.0, 0.0), asked).unwrap();
    assert!(at_seam.touch.point.distance(pt(2.0, 0.0)) < 1e-6);
    assert_eq!(at_seam.tied, []);
}

#[test]
fn a_place_out_of_reach_is_no_answer_though_it_ties_with_one_in_reach() {
    let c = round(0.0, 0.0, 1.0, Sense::Forward);
    let over = ext(0.0, TAU);
    let axis = line(0.0, 0.0, 0.0);
    let asked = |reach: f64| {
        let guess = pt(0.0, -4e-7);
        pick_over(&c, over, axis, TouchPick::Near { guess, reach })
    };
    // the top is 1.0000004 away and the bottom 0.9999996: a tie, unless only one is in reach
    let one = asked(1.0).unwrap();
    assert!((one.touch.point.y + 1.0).abs() < 1e-12 && one.tied.is_empty());
    let two = asked(1.1).unwrap();
    assert!((two.touch.point.y - 1.0).abs() < 1e-12 && two.tied.len() == 1);
    let Err(NoTouch::OutOfReach { nearest, distance }) = asked(0.9) else {
        panic!("out of reach")
    };
    assert!((nearest.point.y + 1.0).abs() < 1e-12, "{nearest:?}");
    assert!((distance - (1.0 - 4e-7)).abs() < 1e-12);
}

#[test]
fn a_stop_loses_no_more_than_a_quarter_of_the_tolerance_wherever_the_parameter_is() {
    // out to (0, 0) along the axis and back, stopping there: level all along
    let there = |k: f64| {
        let knots = [k, k, k, k + 1.0, k + 1.0, k + 1.0];
        spline(2, &knots, &[[1.0, 0.0], [-1.0, 0.0], [1.0, 0.0]], None)
    };
    let ask = |k: f64, length: f64| {
        let tol = TouchTolerance { length, kink: 1e-6 };
        let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
        there(k).touches(
            ext(k, k + 1.0),
            line(0.0, 0.0, 0.0),
            tol,
            &mut budget,
            &stop,
        )
    };
    let two = |n: i32| 2.0_f64.powi(n);
    for (k, length) in [
        (0.0, 1e-6),
        (two(20), 1e-6),
        (-two(20), 1e-6),
        (two(32), 1e-4),
    ] {
        let found = ask(k, length).unwrap().found;
        assert_eq!(found.len(), 1, "{k}: {found:?}");
        assert_eq!(found[0].over, [k, k + 1.0], "{k}");
    }
    // so far out that the curve runs past the tolerance in one step of its parameter
    for k in [two(32), two(49), -two(49)] {
        let e = ask(k, 1e-6).unwrap_err();
        let NoTouch::Tolerance { least } = e else {
            panic!("{k}: {e:?}")
        };
        assert!(
            least > 1e-6 && least < 100.0 * (k.abs().next_up() - k.abs()),
            "{k}: {least}"
        );
        if least < 0.1 {
            assert_eq!(ask(k, least).unwrap().found.len(), 1, "{k}");
        }
    }
}

#[test]
fn a_long_spline_is_paid_for_before_it_is_copied() {
    // a zigzag of 20000 smooth pieces
    let n = 20_002_usize;
    let mut knots = vec![0.0; 2];
    knots.extend((0..n - 1).map(|i| i as f64));
    knots.extend([(n - 2) as f64; 2]);
    let points: Vec<[f64; 2]> = (0..n).map(|i| [i as f64, (i % 2) as f64]).collect();
    let c = spline(2, &knots, &points, None);
    let run = |over: Extent1d, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let found = c.touches(over, line(0.0, 5.0, 0.0), TOL, &mut budget, stop);
        (found, budget.used())
    };
    let go = Stop::new();
    // a short part of it costs the copy and the lists, and little more
    let part = ext(7000.0, 7004.0);
    let (found, used) = run(part, 1 << 24, &go);
    let blocks = 3 * (n as u64 / 64);
    assert!(!found.as_ref().unwrap().found.is_empty());
    assert!((blocks..blocks + 200).contains(&used), "{used}");
    assert_eq!(run(part, used, &go), (found, used));
    for limit in [0, 1, blocks / 4, blocks / 2 + 2, used - 1] {
        let (e, spent) = run(part, limit, &go);
        assert_eq!(e.unwrap_err().kind(), ErrorKind::Exhausted, "{limit}");
        // what is not paid for is counted, and not done
        assert!(spent <= limit + blocks, "{limit}: {spent}");
    }
    // the whole of it, short by one unit
    let whole = ext(0.0, (n - 2) as f64);
    let (found, used) = run(whole, 1 << 24, &go);
    // its first and last half pieces turn nowhere but where they meet the next
    assert!(found.unwrap().found.len() >= n - 4, "{used}");
    let late = run(whole, used - 1, &go).0.unwrap_err();
    assert_eq!(late.kind(), ErrorKind::Exhausted);
    // a stop that is set ends it at the first block
    let stop = Stop::new();
    stop.set();
    let (e, spent) = run(whole, 1 << 24, &stop);
    assert_eq!(e.unwrap_err().kind(), ErrorKind::Cancelled);
    assert!(spent <= 1);
}

/// A straight piece of degree one from `a` to `b`.
fn straight(a: [f64; 2], b: [f64; 2]) -> Curve2 {
    bezier(&[a, b])
}

const RADII: [f64; 5] = [1.0, 10.0, 1e4, 1e7, 1e-3];

#[test]
fn a_piece_along_a_radius_touches_no_circle_however_large_or_far() {
    let near = TouchPick::Near {
        guess: pt(0.0, 0.0),
        reach: f64::INFINITY,
    };
    for (a, b) in [(1e-3, 2e-3), (1.0, 2.0), (0.5e-3, 40.0), (3e3, 5e3)] {
        for radius in RADII {
            for (x, y) in [(1.0, 0.0), (0.6, 0.8), (-0.8, 0.6)] {
                let (p, q) = ([a * x, a * y], [b * x, b * y]);
                for c in [straight(p, q), straight(q, p)] {
                    let partner = circle(0.0, 0.0, radius);
                    assert_eq!(all(&c, ext(0.0, 1.0), partner), [], "{a} {b} {radius}");
                    for pick_it in [near, TouchPick::LeastGap] {
                        assert_eq!(pick(&c, partner, pick_it), Err(NoTouch::NeverTurns));
                    }
                }
            }
        }
    }
    // through the centre: nearest it there, and still no touch
    for radius in RADII {
        let c = straight([-3e-3, 0.0], [5e-3, 0.0]);
        assert_eq!(
            all(&c, ext(0.0, 1.0), circle(0.0, 0.0, radius)),
            [],
            "{radius}"
        );
    }
}

#[test]
fn a_piece_square_to_a_radius_touches_there_however_large_the_circle() {
    // along y from below the axis to above it, `away` from the centre: square to the radius at y = 0
    for (away, down, up) in [
        (1e-3, 1e-3, 2e-3),
        (2.0, 1.0, 3.0),
        (1e-4, 5.0, 7.0),
        (4e3, 9.0, 2.0),
    ] {
        for radius in RADII {
            for (p, q) in [([away, -down], [away, up]), ([away, up], [away, -down])] {
                let c = straight(p, q);
                let partner = circle(0.0, 0.0, radius);
                let found = all(&c, ext(0.0, 1.0), partner);
                assert_eq!(found.len(), 1, "{away} {radius}: {found:?}");
                let t = found[0];
                assert!(t.turns && t.over == [t.at, t.at], "{away} {radius}: {t:?}");
                assert!(
                    t.point.distance(pt(away, 0.0)) < 1e-9,
                    "{away} {radius}: {t:?}"
                );
                assert!((t.gap - (away - radius)).abs() < 1e-8);
                for asked in [near(away, 0.1), TouchPick::LeastGap] {
                    let one = pick(&c, partner, asked).unwrap();
                    assert_eq!((one.touch, one.tied), (t, vec![]));
                }
            }
        }
    }
}

#[test]
fn an_arc_about_the_centre_runs_along_a_circle_of_any_radius() {
    for own in [1e-2, 1.0, 50.0] {
        for radius in [1.0, 1e4] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let c = round(2.0, -1.0, own, sense);
                let found = all(&c, ext(0.2, 2.9), circle(2.0, -1.0, radius));
                assert_eq!(found.len(), 1, "{own} {radius}: {found:?}");
                assert_eq!(found[0].over, [0.2, 2.9]);
                // the nearest place to a point on it is that point
                let guess = c.point(1.1);
                let asked = TouchPick::Near { guess, reach: 1e-8 };
                let one = pick_over(&c, ext(0.2, 2.9), circle(2.0, -1.0, radius), asked).unwrap();
                assert!(one.touch.point.distance(guess) < 1e-8);
                // and to the centre all of it is as near
                let asked = TouchPick::Near {
                    guess: pt(2.0, -1.0),
                    reach: f64::INFINITY,
                };
                let one = pick_over(&c, ext(0.2, 2.9), circle(2.0, -1.0, radius), asked).unwrap();
                assert!((one.touch.point.distance(pt(2.0, -1.0)) - own).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn turns_at_all_distances_from_the_centre_are_each_found_once() {
    // a wave that comes in to the centre and goes out: against a dense walk of its distance
    let mut seed = 77_u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as f64 / (1_u64 << 31) as f64 - 0.5
    };
    for round in 0..40 {
        // control points at distances from thousandths to tens
        let points: Vec<[f64; 2]> = (0..7)
            .map(|i| {
                let far = 10.0_f64.powi((i * 5 + round) % 5 - 3);
                [far * 2.0 * next(), far * 2.0 * next()]
            })
            .collect();
        let knots = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
        let c = spline(3, &knots, &points, None);
        for radius in [0.02, 3.0, 1e6] {
            let found = all(&c, ext(0.0, 1.0), circle(0.0, 0.0, radius));
            let steps = 20_000;
            let at = |i: usize| i as f64 / steps as f64;
            let away = |i: usize| c.point(at(i)).to_vec().length();
            let turns: Vec<usize> = (1..steps)
                .filter(|&i| (away(i) - away(i - 1)) * (away(i + 1) - away(i)) < 0.0)
                .filter(|&i| away(i) > 1e-5)
                .collect();
            for &i in &turns {
                let there = |t: &&Touch| (at(i - 1)..=at(i + 1)).contains(&t.at);
                assert_eq!(
                    found.iter().filter(there).count(),
                    1,
                    "{round} {radius} {i}: {found:?}"
                );
            }
            // and none more, but for turns too close together for the walk
            for t in &found {
                let slow = turns
                    .iter()
                    .any(|&i| (at(i) - t.at).abs() < 3.0 / steps as f64);
                let u = c.tangent_dir(t.at, scx_nurbs::Approach::Above).unwrap();
                let lean = u.dot(t.point.to_vec()) / t.point.to_vec().length();
                assert!(
                    slow || lean.abs() < 1e-6,
                    "{round} {radius}: {t:?} leans {lean}"
                );
            }
        }
    }
}

/// A rational quadratic of `spans` even spans along the x axis that stops where it starts.
fn stops_at_its_start(spans: usize) -> Curve2 {
    let mut knots = vec![0.0; 3];
    knots.extend((1..spans).map(|i| i as f64));
    knots.extend([spans as f64; 3]);
    let points: Vec<[f64; 2]> = (0..spans + 2)
        .map(|i| [if i == 1 { 0.0 } else { i as f64 }, 0.0])
        .collect();
    let weights: Vec<f64> = (0..spans + 2)
        .map(|i| if i % 2 == 0 { 1.0 } else { 65.0 / 64.0 })
        .collect();
    spline(2, &knots, &points, Some(&weights))
}

#[test]
fn a_run_over_many_spans_is_paid_span_by_span() {
    let go = Stop::new();
    let ask = |spans: usize, partner: Partner, limit: u64, stop: &Stop| {
        let c = stops_at_its_start(spans);
        let mut budget = Budget::new(limit);
        let found = c.touches(ext(0.0, spans as f64), partner, TOL, &mut budget, stop);
        (found, budget.used())
    };
    for partner in [line(0.0, 1.0, 0.0), circle(-3.0, 1.0, 2.0)] {
        let mut last = 0;
        for spans in [16, 64, 256, 1024] {
            let (found, used) = ask(spans, partner, 1 << 24, &go);
            let found = found.unwrap().found;
            // each span is looked at by itself several times, and paid for
            assert!(used >= 3 * spans as u64, "{spans}: {used}");
            assert!(used < 60 * spans as u64 + 3_000, "{spans}: {used}");
            assert!(used > last, "{spans}: {used}");
            last = used;
            if matches!(partner, Partner::Line { .. }) {
                assert_eq!(found.len(), 1, "{found:?}");
                assert_eq!(found[0].over, [0.0, spans as f64]);
            }
            // a grant that ends anywhere in it ends it, a little past the grant at most
            for limit in (0..used).step_by(1 + used as usize / 60).chain([used - 1]) {
                let (e, spent) = ask(spans, partner, limit, &go);
                assert_eq!(
                    e.unwrap_err().kind(),
                    ErrorKind::Exhausted,
                    "{spans} {limit}"
                );
                assert!(
                    spent <= limit + 1 + spans as u64 / 32,
                    "{spans} {limit}: {spent}"
                );
            }
        }
    }
}

#[test]
fn a_stop_set_while_it_runs_ends_it_there() {
    let spans = 60_000;
    let c = stops_at_its_start(spans);
    let run = |stop: &Stop| {
        let mut budget = Budget::new(u64::MAX / 2);
        let over = ext(0.0, spans as f64);
        let found = c.touches(over, line(0.0, 1.0, 0.0), TOL, &mut budget, stop);
        (found, budget.used())
    };
    let (found, whole) = run(&Stop::new());
    assert!(found.is_ok());
    let stop = Stop::new();
    let (found, used) = std::thread::scope(|s| {
        let work = s.spawn(|| run(&stop));
        std::thread::sleep(std::time::Duration::from_millis(5));
        stop.set();
        work.join().unwrap()
    });
    assert_eq!(found.unwrap_err().kind(), ErrorKind::Cancelled);
    assert!(used < whole, "{used} of {whole}");
}

/// The answer at `guess` within `reach` on `c`, which lies on the level line at `y`.
fn along(c: &Curve2, y: f64, guess: Point2, reach: f64) -> Result<NearestTouch, NoTouch> {
    let asked = TouchPick::Near { guess, reach };
    pick_over(c, ext(0.0, 1.0), line(0.0, y, 0.0), asked)
}

/// How far out the level pieces of the next tests lie: the rounding there is up to a thousand times
/// the reach asked for.
const OUT: [f64; 5] = [0.0, 1.0, 1e4, 1e6, 1e7];

#[test]
fn a_guess_on_a_straight_stretch_is_within_any_reach_however_far_out() {
    for y in OUT {
        let c = straight([0.0, y], [1.0, y]);
        for x in [0.0, 0.125, 0.25, 0.375, 0.5, 0.75, 1.0] {
            for reach in [1e-9, 1e-12, 0.0] {
                let found = along(&c, y, pt(x, y), reach).unwrap();
                assert_eq!(found.touch.point, pt(x, y), "{y} {x} {reach}");
                assert_eq!(found.touch.over, [0.0, 1.0]);
                assert_eq!(found.tied, []);
            }
        }
    }
}

#[test]
fn a_foot_between_the_halvings_of_a_stretch_is_found_to_the_last_place() {
    for y in OUT {
        let c = straight([0.0, y], [1.0, y]);
        for x in [0.3, 0.1, 1.0 / 3.0, 0.7, 0.987_654_321, 1e-5] {
            let found = along(&c, y, pt(x, y), 1e-9).unwrap();
            let off = (found.touch.at - x).abs();
            assert!(off <= 1e-9, "{y} {x}: {off:e}");
            assert!(found.touch.point.distance(pt(x, y)) <= 1e-9);
        }
    }
}

#[test]
fn a_guess_beside_a_stretch_is_in_reach_from_its_distance_on() {
    // by powers of two, exact this far out: some within the rounding ball about the guess
    for y in OUT {
        let c = straight([0.0, y], [1.0, y]);
        for off in [2.0_f64.powi(-27), 2.0_f64.powi(-20), 2.0_f64.powi(-10)] {
            for off in [off, -off] {
                for x in [0.25, 0.375, 0.5] {
                    let guess = pt(x, y + off);
                    let found = along(&c, y, guess, off.abs()).unwrap();
                    let at = found.touch.point;
                    assert!(at.distance(guess) <= off.abs(), "{y} {x} {off:e}: {at:?}");
                    assert!((at.x - x).abs() < 1e-6, "{y} {x} {off:e}: {at:?}");
                    // out of it where the difference is more than the points' rounding
                    let margin = 32.0 * f64::EPSILON * (y + 1.0);
                    if off.abs() > 2.0 * margin {
                        let short = along(&c, y, guess, off.abs() - margin);
                        let Err(NoTouch::OutOfReach { distance, .. }) = short else {
                            panic!("{y} {x} {off:e}: {short:?}")
                        };
                        assert_eq!(distance, off.abs());
                    }
                }
            }
        }
    }
}

#[test]
fn a_stretch_that_turns_back_on_itself_is_near_on_both_ways() {
    // x = 2 t (1 - t): out to 1/2 and back
    for y in OUT {
        let c = bezier(&[[0.0, y], [1.0, y], [0.0, y]]);
        for x in [0.5, 0.375, 0.5 - 1e-10, 0.1] {
            let found = along(&c, y, pt(x, y), 1e-12).unwrap();
            assert!(
                found.touch.point.distance(pt(x, y)) <= 1e-12,
                "{y} {x}: {found:?}"
            );
        }
        let past = along(&c, y, pt(0.5 + 2.0_f64.powi(-30), y), 2.0_f64.powi(-31));
        assert!(matches!(past, Err(NoTouch::OutOfReach { distance, .. })
            if distance == 2.0_f64.powi(-30)));
    }
}

#[test]
fn a_foot_on_a_slanting_stretch_is_as_near_as_the_points_are_exact() {
    for out in [0.0, 1e4, 1e6] {
        let (a, along) = (pt(out, -out), Vec2::new(3.0, 4.0));
        let c = straight([a.x, a.y], [a.x + 3.0, a.y + 4.0]);
        let partner = Partner::Line {
            at: a,
            along: along.normalized().unwrap(),
        };
        for t in [0.25, 0.3, 0.6180] {
            let asked = TouchPick::Near {
                guess: a + along * t,
                reach: 4.0 * f64::EPSILON * out.max(4.0),
            };
            let found = pick_over(&c, ext(0.0, 1.0), partner, asked);
            assert!(found.is_ok(), "{out} {t}: {found:?}");
        }
    }
}

/// The answer on `c` for `guess`, the partner along its whole length.
fn on(c: &Curve2, partner: Partner, guess: Point2, reach: f64) -> Result<NearestTouch, NoTouch> {
    pick_over(c, ext(0.0, 1.0), partner, TouchPick::Near { guess, reach })
}

/// The straight piece from `a` by `d`, and the line it lies on.
fn sloped(a: Point2, d: Vec2) -> (Curve2, Partner) {
    let partner = Partner::Line {
        at: a,
        along: d.normalized().unwrap(),
    };
    (straight([a.x, a.y], [a.x + d.x, a.y + d.y]), partner)
}

#[test]
fn a_guess_taken_from_a_slanting_line_itself_is_in_any_reach() {
    let ways = [
        (1.0, 1.0),
        (1.0, -1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
        (3.0, 1.0),
        (1.0, -3.0),
        (1000.0, 1.0),
        (-1.0, 1000.0),
        (1.0, 0.001),
    ];
    for out in OUT {
        for start in [pt(0.0, out), pt(-out, 0.0), pt(out, -out)] {
            for (x, y) in ways {
                let (c, partner) = sloped(start, Vec2::new(x, y));
                for t in [0.0, 1e-5, 0.25, 1.0 / 3.0, 0.5, 0.618, 0.999_99, 1.0] {
                    for reach in [0.0, 1e-12] {
                        let guess = c.point(t);
                        let found = on(&c, partner, guess, reach);
                        let near = found.as_ref().map(|n| n.touch.point.distance(guess));
                        assert!(
                            near.is_ok_and(|d| d <= reach),
                            "{start:?} ({x}, {y}) {t} {reach:e}: {found:?}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_guess_beside_a_slanting_line_is_out_of_a_reach_a_little_short_of_it() {
    for out in OUT {
        for (x, y) in [(1.0, 1.0), (1.0, -1.0), (3.0, 1.0), (1000.0, 1.0)] {
            let d = Vec2::new(x, y);
            let (c, partner) = sloped(pt(0.0, out), d);
            let off = d.perp() * (1e-3 / d.length());
            let short = 64.0 * f64::EPSILON * (out + 1000.0);
            for t in [0.25, 1.0 / 3.0, 0.999] {
                for guess in [c.point(t) + off, c.point(t) - off] {
                    let miss = on(&c, partner, guess, 1e-3 - short);
                    let Err(NoTouch::OutOfReach { distance, .. }) = miss else {
                        panic!("{out} ({x}, {y}) {t}: {miss:?}")
                    };
                    assert!((distance - 1e-3).abs() <= short);
                    assert!(on(&c, partner, guess, 1e-3 + short).is_ok());
                }
            }
        }
    }
}

#[test]
fn a_reach_that_only_rounding_tells_from_the_distance_is_left_open() {
    let c = straight([0.0, 0.0], [1.0, 0.0]);
    let guess = pt(1.0 / 3.0, 1.0);
    let open = on(&c, line(0.0, 0.0, 0.0), guess, 1.0_f64.next_down());
    let Err(e @ NoTouch::Unsettled { distance, .. }) = open else {
        panic!("{open:?}")
    };
    assert_eq!(distance, 1.0);
    assert_eq!(e.name(), "touch_unsettled");
    assert!(on(&c, line(0.0, 0.0, 0.0), guess, 1.0).is_ok());
    let miss = on(&c, line(0.0, 0.0, 0.0), guess, 1.0 - 1e-14);
    assert!(matches!(miss, Err(NoTouch::OutOfReach { .. })), "{miss:?}");
}

#[test]
fn a_stretch_that_turns_twice_within_rounding_of_the_guess_is_near_on_every_way() {
    // x = s^3 - 3 e^2 s with s = t - 1/2: back over 4 e^3 between its stops at s = -e and e
    let mut missed = Vec::new();
    for e in [1e-3, 3e-3, 0.05] {
        let (c0, c1) = (1.5 * e * e - 0.125, 0.75 - 3.0 * e * e);
        let x = [c0, c0 + c1 / 3.0, c0 + 2.0 * c1 / 3.0 - 0.5, c0 + c1 - 0.5];
        for y in OUT {
            let c = bezier(&x.map(|x| [x, y]));
            for i in -40..=40 {
                let t = 0.5 + e * f64::from(i) / 10.0;
                for reach in [0.0, 1e-12] {
                    let found = along(&c, y, c.point(t), reach);
                    if let Err(why) = found {
                        missed.push(format!("{e} {y} {i} {reach:e}: {why}"));
                    }
                }
            }
        }
    }
    assert!(missed.is_empty(), "{} of 2430: {missed:#?}", missed.len());
}

#[test]
fn the_search_for_a_place_in_reach_is_paid_step_by_step() {
    let (c, partner) = sloped(pt(0.0, 1e6), Vec2::new(1.0, 1.0));
    let guess = c.point(1.0 / 3.0) + Vec2::new(1e-3, -1e-3);
    let pick = TouchPick::Near { guess, reach: 1e-3 };
    let run = |grant: u64| {
        let mut budget = Budget::new(grant);
        let over = ext(0.0, 1.0);
        let r = c.nearest_touch(over, partner, pick, TOL, &mut budget, &Stop::new());
        (r, budget.used())
    };
    let (miss, used) = run(1 << 20);
    assert!(matches!(miss, Err(NoTouch::OutOfReach { .. })), "{miss:?}");
    for grant in 0..used {
        let (short, _) = run(grant);
        assert!(
            matches!(short, Err(NoTouch::Search(PropertyError::Exhausted(_)))),
            "{grant} of {used}: {short:?}"
        );
    }
}

/// Guesses taken from the curve's own points, at random parameters: none is a miss.
#[test]
fn no_guess_taken_from_a_curve_along_its_partner_is_a_miss() {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let kinds = ["line", "rational arc", "circle"];
    let mut asked = [0_usize; 3];
    let mut missed = [[0_usize; 2]; 3];
    let mut most = [0_u64; 3];
    for i in 0..600 {
        let out = [0.0, 1.0, 1e3, 1e5, 1e6, 1e7][i % 6];
        let o = pt((2.0 * random() - 1.0) * out, (2.0 * random() - 1.0) * out);
        let size = 10.0_f64.powf(3.0 * random());
        let turn = TAU * random();
        let way = Vec2::new(turn.cos(), turn.sin());
        let quarter = || {
            let (u, v) = (way * size, way.perp() * size);
            let points = [o + u, o + u + v, o + v].map(|p| [p.x, p.y]);
            let weights = [1.0, 0.5_f64.sqrt(), 1.0];
            spline(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &points, Some(&weights))
        };
        for (kind, (c, partner)) in [
            sloped(o, way * size),
            (quarter(), circle(o.x, o.y, size)),
            (
                round(o.x, o.y, size, Sense::Forward),
                circle(o.x, o.y, size),
            ),
        ]
        .into_iter()
        .enumerate()
        {
            // an arc's way about its centre takes the search a hundred times as long to prove
            if kind > 0 && i / 6 % 20 != 0 {
                continue;
            }
            for _ in 0..4 {
                let guess = c.point(random());
                asked[kind] += 1;
                for (k, reach) in [0.0, 1e-12].into_iter().enumerate() {
                    let pick = TouchPick::Near { guess, reach };
                    let mut budget = Budget::new(1 << 20);
                    let over = ext(0.0, 1.0);
                    let r = c.nearest_touch(over, partner, pick, TOL, &mut budget, &Stop::new());
                    most[kind] = most[kind].max(budget.used());
                    if r.is_err() {
                        missed[kind][k] += 1;
                        if missed[kind][k] <= 3 {
                            println!("{} {o:?} {size} {guess:?} {reach:e}: {r:?}", kinds[kind]);
                        }
                    }
                }
            }
        }
    }
    println!("{kinds:?}: asked {asked:?}, missed at 0 and 1e-12 {missed:?}, most units {most:?}");
    assert_eq!(missed, [[0; 2]; 3]);
}

#[test]
fn a_piece_on_its_line_but_for_rounding_is_one_stretch() {
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    for i in 0..400 {
        let out = [0.0, 1.0, 1e3, 1e5, 1e7][i % 5];
        let o = pt((2.0 * random() - 1.0) * out, (2.0 * random() - 1.0) * out);
        let turn = TAU * random();
        let way = Vec2::new(turn.cos(), turn.sin()) * 10.0_f64.powf(3.0 * random());
        let (_, partner) = sloped(o, way);
        // even and uneven paces, of degree 1 to 3
        for shares in [&[0.0, 1.0][..], &[0.0, 0.3, 1.0], &[0.0, 0.2, 0.9, 1.0]] {
            let points: Vec<_> = shares.iter().map(|&f| o + way * f).collect();
            let c = bezier(&points.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>());
            let found = all(&c, ext(0.0, 1.0), partner);
            assert_eq!(found.len(), 1, "{o:?} {way:?} {shares:?}: {found:?}");
            assert_eq!(found[0].over, [0.0, 1.0]);
        }
    }
}

#[test]
fn an_arc_about_the_guess_is_as_near_all_along_however_large() {
    for r in [1.0, 30.0, 1e3] {
        for out in [0.0, 1e5, 1e7] {
            let c = round(out, -out, r, Sense::Forward);
            let partner = circle(out, -out, r);
            let ask = |reach: f64| {
                let guess = pt(out, -out);
                pick_over(&c, ext(0.0, 1.5), partner, TouchPick::Near { guess, reach })
            };
            let found = ask(f64::INFINITY).unwrap();
            assert!((found.touch.point.distance(pt(out, -out)) - r).abs() < 1e-6);
            assert_eq!(found.touch.over, [0.0, 1.5]);
            assert!(matches!(ask(0.5 * r), Err(NoTouch::OutOfReach { .. })));
        }
    }
}

/// Six runs of 1 along x, each a step of `h` above the last, moved to `o` and turned by `turn`;
/// upside down where `flip`, and run through backwards where `back`.
fn stairs(h: f64, o: Point2, turn: f64, flip: bool, back: bool) -> (Curve2, Partner) {
    let (x, y) = (
        Vec2::new(turn.cos(), turn.sin()),
        Vec2::new(-turn.sin(), turn.cos()),
    );
    let h = if flip { -h } else { h };
    let mut points: Vec<[f64; 2]> = (0..12)
        .map(|k| o + x * f64::from((k + 1) / 2) + y * (h * f64::from(k / 2)))
        .map(|p| [p.x, p.y])
        .collect();
    if back {
        points.reverse();
    }
    let mut knots = vec![0.0];
    knots.extend((0..12).map(f64::from));
    knots.push(11.0);
    let partner = Partner::Line {
        at: o,
        along: x.normalized().unwrap(),
    };
    (spline(1, &knots, &points, None), partner)
}

#[test]
fn runs_with_a_step_between_them_are_places_of_their_own_however_low_the_step() {
    let over = ext(0.0, 11.0);
    for (o, turn) in [
        (pt(0.0, 0.0), 0.0),
        (pt(0.0, 0.0), 0.7),
        (pt(300.0, -200.0), 2.5),
    ] {
        for h in [1e-9, 1e-7, 0.4e-6, 0.75e-6, 1.25e-6] {
            for (flip, back) in [(false, false), (true, false), (false, true), (true, true)] {
                let (c, partner) = stairs(h, o, turn, flip, back);
                let why = format!("{o:?} {turn} {h:e} {flip} {back}");
                let found = all(&c, over, partner);
                assert_eq!(found.len(), 6, "{why}: {found:?}");
                for (i, t) in found.iter().enumerate() {
                    let start = 2.0 * i as f64;
                    assert_eq!(t.over, [start, start + 1.0], "{why}");
                    assert_eq!(t.at, start + 0.5, "{why}");
                    let step = if back { 5 - i } else { i } as f64;
                    assert!((t.gap.abs() - step * h).abs() < 1e-12, "{why}: {t:?}");
                    assert_eq!(t.tangent, step * h <= 1e-6, "{why}: {t:?}");
                }
                // the run on the partner, and those as good within the tolerance
                let least = pick_over(&c, over, partner, TouchPick::LeastGap).unwrap();
                let good = found.iter().filter(|t| t.tangent).count();
                assert_eq!(1 + least.tied.len(), good, "{why}");
                assert!(least.touch.tangent && least.tied.iter().all(|t| t.tangent));
                assert!(
                    [least.touch]
                        .iter()
                        .chain(&least.tied)
                        .any(|t| t.gap.abs() < 1e-12)
                );
                // the middle of a step is on no run
                if h >= 0.4e-6 {
                    let guess = c.point(5.5);
                    let near =
                        |reach: f64| pick_over(&c, over, partner, TouchPick::Near { guess, reach });
                    let miss = near(0.0);
                    assert!(
                        matches!(miss, Err(NoTouch::OutOfReach { distance, .. })
                            if (distance - 0.5 * h).abs() < 1e-12),
                        "{why}: {miss:?}"
                    );
                    let t = near(h).unwrap().touch;
                    assert!(t.over[0] <= t.at && t.at <= t.over[1], "{why}: {t:?}");
                    assert!((t.at - t.at.round()).abs() < 1e-8, "{why}: {t:?}");
                }
            }
        }
    }
}

#[test]
fn a_step_between_two_stops_parts_the_runs_too() {
    // cubics that stop at both ends: along by 1, across by h, along by 1
    for h in [1e-7, 2e-7, 0.75e-6] {
        for flip in [1.0, -1.0] {
            let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, flip * h], [2.0, flip * h]];
            let mut points = vec![corners[0]];
            for w in corners.windows(2) {
                points.extend([w[0], w[1], w[1]]);
            }
            let knots = [
                0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0,
            ];
            let c = spline(3, &knots, &points, None);
            let found = all(&c, ext(0.0, 3.0), line(0.0, 0.0, 0.0));
            let runs: Vec<_> = found.iter().filter(|t| t.over[0] < t.over[1]).collect();
            assert_eq!(runs.len(), 2, "{h:e}: {found:?}");
            assert!(
                runs[0].over[1] <= 1.0 + 1e-12 && runs[1].over[0] >= 2.0 - 1e-12,
                "{found:?}"
            );
            for t in &found {
                assert!(
                    !(1.0 + 1e-12 < t.at && t.at < 2.0 - 1e-12),
                    "{h:e}: {found:?}"
                );
            }
        }
    }
}

#[test]
fn turns_a_little_apart_are_not_taken_together_one_after_the_other() {
    // a zigzag of smooth pieces that turns every 0.75 tolerances over 40 of them
    let n = 42_usize;
    let mut knots = vec![0.0; 2];
    knots.extend((0..n - 1).map(|i| i as f64));
    knots.extend([(n - 2) as f64; 2]);
    let points: Vec<_> = (0..n)
        .map(|i| [0.3e-6 * i as f64, 0.3e-6 * (i % 2) as f64])
        .collect();
    let c = spline(2, &knots, &points, None);
    let found = all(&c, ext(0.0, (n - 2) as f64), line(0.0, 1.0, 0.0));
    let first = found.first().unwrap().point;
    let last = found.last().unwrap().point;
    assert!(first.distance(last) > 10e-6, "{found:?}");
    for w in found.windows(2) {
        assert!(w[0].point.distance(w[1].point) < 2e-6, "{found:?}");
    }
}

#[test]
fn a_step_across_parts_the_runs_however_low_it_is_and_far_out_the_curve() {
    // with coordinates of 2e6 a change of 1e-9 in y is under four roundings of the largest
    for x in [0.0, 1e5, 1e6, 2e6, 1e7] {
        for h in [1e-12, 5e-11, 1e-9, 1e-8] {
            for (flip, back) in [(false, false), (true, false), (false, true), (true, true)] {
                let (c, partner) = stairs(h, pt(x, 0.0), 0.0, flip, back);
                let why = format!("{x:e} {h:e} {flip} {back}");
                let over = ext(0.0, 11.0);
                let found = all(&c, over, partner);
                let runs: Vec<_> = found.iter().map(|t| t.over).collect();
                let six: Vec<_> = (0..6)
                    .map(|i| 2.0 * f64::from(i))
                    .map(|t| [t, t + 1.0])
                    .collect();
                assert_eq!(runs, six, "{why}");
                let least = pick_over(&c, over, partner, TouchPick::LeastGap).unwrap();
                assert_eq!(least.touch, found[0], "{why}");
                assert_eq!(least.tied, found[1..], "{why}");
                for step in 0..5 {
                    let guess = c.point(2.0 * f64::from(step) + 1.5);
                    let near =
                        |reach| pick_over(&c, over, partner, TouchPick::Near { guess, reach });
                    let miss = near(0.0);
                    assert!(
                        matches!(miss, Err(NoTouch::OutOfReach { distance, .. })
                            if (distance - 0.5 * h).abs() < 1e-3 * h),
                        "{why}: {miss:?}"
                    );
                    let hit = near(h).unwrap();
                    for t in [hit.touch].iter().chain(&hit.tied) {
                        assert!(t.over[0] <= t.at && t.at <= t.over[1], "{why}: {t:?}");
                        assert!(six.contains(&t.over), "{why}: {t:?}");
                    }
                }
            }
        }
    }
}

/// Stairs of random size, place and way: no stretch and no pick is on a step.
#[test]
fn no_pick_on_random_stairs_is_on_a_step() {
    let mut seed = 0x6a09_e667_f3bc_c909_u64;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let (mut steps, mut missed, mut open) = (0, 0, [0, 0]);
    let over = ext(0.0, 11.0);
    for i in 0..120 {
        let out = [0.0, 1.0, 1e3, 1e5, 1e6, 1e7][i % 6];
        let o = pt((2.0 * random() - 1.0) * out, (2.0 * random() - 1.0) * out);
        let h = 10.0_f64.powf(-12.0 + 6.0 * random());
        let turn = if i / 6 % 2 == 0 { 0.0 } else { TAU * random() };
        let (c, partner) = stairs(h, o, turn, random() < 0.5, random() < 0.5);
        // a step that the rounding of its ends takes away altogether is none
        let is_step = |k: usize| c.point(2.0 * k as f64 + 1.0) != c.point(2.0 * k as f64 + 2.0);
        let on_step = |a: f64, b: f64| {
            (0..5).any(|k| is_step(k) && a < 2.0 * k as f64 + 2.0 && b > 2.0 * k as f64 + 1.0)
        };
        let why = format!("{o:?} {h:e} {turn}");
        let found = all(&c, over, partner);
        for t in &found {
            assert!(!on_step(t.over[0], t.over[1]), "{why}: {t:?}");
        }
        steps += (0..5).filter(|&k| is_step(k)).count();
        for k in 0..11 {
            let t = f64::from(k) + random();
            let guess = c.point(t);
            for reach in [0.0, 1e-12] {
                match pick_over(&c, over, partner, TouchPick::Near { guess, reach }) {
                    Ok(n) => {
                        for t in [n.touch].iter().chain(&n.tied) {
                            assert!(!on_step(t.at, t.at), "{why}: {t:?}");
                            assert!(t.point.distance(guess) <= reach);
                        }
                    }
                    // on a step lower than the rounding of its points that alone may decide
                    Err(NoTouch::Unsettled { .. }) => open[usize::from(on_step(t, t))] += 1,
                    Err(NoTouch::OutOfReach { .. }) => missed += usize::from(!on_step(t, t)),
                    Err(e) => panic!("{why}: {e:?}"),
                }
            }
        }
    }
    println!(
        "stairs: {steps} steps, {missed} guesses on a run missed, open on runs and steps {open:?}"
    );
    assert_eq!((missed, open[0]), (0, 0));
}

#[test]
fn a_stop_whose_way_is_not_proved_parts_a_stretch_and_a_guess_there_is_left_open() {
    // out along the axis and back, the way back a rounding of its height off: it turns round there
    // within that, and runs across for a moment
    let h = 1e-9;
    let c = bezier(&[[0.0, 0.0], [1.0, 0.0], [0.0, h]]);
    let found = all(&c, ext(0.0, 1.0), line(0.0, 0.0, 0.0));
    for t in found.iter().filter(|t| t.over[0] < t.over[1]) {
        assert!(!(t.over[0] < 0.5 && 0.5 < t.over[1]), "{found:?}");
    }
    let near = |t: f64| on(&c, line(0.0, 0.0, 0.0), c.point(t), 0.0);
    assert!(near(0.25).is_ok() && near(0.75).is_ok());
    // exactly straight, it is one stretch wherever it lies and whichever way it runs
    for (x, y) in [(1.0, 0.0), (1.0, 3.0), (-0.3, 0.7)] {
        for out in OUT {
            let (a, b) = ([out, -out], [out + x, y - out]);
            let c = bezier(&[a, b, a]);
            let partner = Partner::Line {
                at: pt(a[0], a[1]),
                along: Vec2::new(b[0] - a[0], b[1] - a[1]).normalized().unwrap(),
            };
            let found = all(&c, ext(0.0, 1.0), partner);
            assert_eq!(found.len(), 1, "{found:?}");
            assert_eq!(found[0].over, [0.0, 1.0]);
        }
    }
}

/// A level side that runs into a round corner is one touch wherever it lies: the rounding of its
/// points may put a turn a hair past the end of the side, which is part of it.
#[test]
fn a_side_with_a_round_corner_after_it_is_one_touch_wherever_it_lies() {
    let mut seed = 0x1f83_d9ab_fb41_bd6b_u64;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    for out in [0.0, 1e3, 1e6] {
        for _ in 0..100 {
            let o = pt((2.0 * random() - 1.0) * out, (2.0 * random() - 1.0) * out);
            let turn = TAU * random();
            let (u, w) = (Vec2::new(turn.cos(), turn.sin()), 10.0 * random() + 1.0);
            let q = |x: f64, y: f64| {
                let p = o + u * x + u.perp() * y;
                [p.x, p.y]
            };
            let points = [
                q(0.0, 0.0),
                q(0.5 * w, 0.0),
                q(w, 0.0),
                q(w + 1.0, 0.0),
                q(w + 1.0, 1.0),
                q(w + 1.0, 1.0 + 0.5 * w),
                q(w + 1.0, 1.0 + w),
            ];
            let c = spline(2, &knots, &points, None);
            let partner = Partner::Line {
                at: o,
                along: u.normalized().unwrap(),
            };
            let found = all(&c, ext(0.0, 3.0), partner);
            assert_eq!(found.len(), 1, "{o:?} {turn} {w}: {found:?}");
            assert!(found[0].over[0] == 0.0 && (found[0].over[1] - 1.0).abs() < 1e-5);
        }
    }
}

/// Homogeneous points a rounding apart in height that divide to one number: the curve comes to a
/// stop at 1/2 and turns there, across the line it runs along on both sides.
#[test]
fn a_turn_that_only_the_homogeneous_points_show_parts_a_stretch() {
    let a = f64::from(1 << 20) * 3.000_000_000_000_000_4;
    for (a, b) in [(a, a.next_up()), (a.next_up(), a), (a, a)] {
        assert_eq!(a / 3.0, b / 3.0);
        let points = vec![[0.0, a], [3.0, b], [0.0, b], [3.0, b], [0.0, a]];
        let mut knots = vec![0.0; 5];
        knots.extend([1.0; 5]);
        let knots = KnotVector::new(4, knots).unwrap();
        let c: Curve2 = NurbsCurve::from_homogeneous(knots, points, vec![3.0; 5])
            .unwrap()
            .into();
        let partner = line(0.0, a / 3.0, 0.0);
        let over = ext(0.0, 1.0);
        let found = all(&c, over, partner);
        let least = pick_over(&c, over, partner, TouchPick::LeastGap).unwrap();
        let guess = c.point(0.5);
        let near = pick_over(&c, over, partner, TouchPick::Near { guess, reach: 0.0 });
        if a == b {
            assert_eq!(found.len(), 1, "{found:?}");
            assert_eq!(found[0].over, [0.0, 1.0]);
            assert!(least.tied.is_empty() && near.is_ok(), "{near:?}");
            continue;
        }
        let picked = near
            .iter()
            .flat_map(|n| [n.touch].into_iter().chain(n.tied.clone()));
        let picked = picked.chain([least.touch]).chain(least.tied);
        for t in found.iter().copied().chain(picked) {
            let [from, to] = t.over;
            assert!(
                from == to || to < 0.5 - 1e-3 || from > 0.5 + 1e-3,
                "{t:?} of {found:?}"
            );
        }
        assert!(matches!(near, Err(NoTouch::Unsettled { .. })), "{near:?}");
    }
}

#[test]
fn a_step_lost_in_the_rounding_of_the_search_parts_the_runs() {
    // from a point a thousand away along the axis, on for a slanting step of 1e-13 by 1e-14, and on
    for rise in [1e-14, -1e-14] {
        let points = [
            [-1000.0, -1000.0],
            [-1.0, 0.0],
            [0.0, 0.0],
            [1e-13, rise],
            [1.0, rise],
        ];
        let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let c = spline(1, &knots, &points, None);
        let found = all(&c, ext(0.0, 4.0), line(0.0, 0.0, 0.0));
        let runs: Vec<_> = found.iter().map(|t| t.over).collect();
        assert_eq!(runs, [[1.0, 2.0], [3.0, 4.0]], "{found:?}");
    }
}

/// Two turns less than the tolerance apart with a slope between them, then a level side. The side is
/// a stretch, and nothing of the way before it is, wherever rounding puts the last turn.
#[test]
fn a_stretch_does_not_take_in_the_way_between_turns_before_it() {
    let mut seed = 0x9b05_688c_2b3e_6c1f_u64;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    for i in 0..300 {
        let out = [0.0, 1.0, 1e3][i % 3];
        let o = pt((2.0 * random() - 1.0) * out, (2.0 * random() - 1.0) * out);
        let turn = TAU * random();
        let u = Vec2::new(turn.cos(), turn.sin());
        let q = |x: f64, y: f64| {
            let p = o + u * x + u.perp() * y;
            [p.x, p.y]
        };
        let e = 1e-6;
        // an arch, a trough that ends level, the side
        let points = [
            q(0.0, 0.0),
            q(0.2 * e, 0.1 * e),
            q(0.4 * e, 0.0),
            q(0.5 * e, -0.05 * e),
            q(0.6 * e, -0.05 * e),
            q(0.5, -0.05 * e),
            q(1.0, -0.05 * e),
        ];
        let c = spline(2, &knots, &points, None);
        let partner = Partner::Line {
            at: o,
            along: u.normalized().unwrap(),
        };
        for t in all(&c, ext(0.0, 3.0), partner) {
            assert!(
                t.over[0] == t.over[1] || t.over[0] > 1.9,
                "{o:?} {turn}: {t:?}"
            );
        }
    }
}

/// Two runs with a bent piece of 1e-13 between them, on a curve that starts a thousand away: the
/// piece leans by a tenth all along, which is less than the rounding of its points there.
#[test]
fn a_bent_piece_lost_in_the_rounding_of_the_search_is_no_part_of_a_stretch() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let over = ext(0.0, 4.0);
    let axis = line(0.0, 0.0, 0.0);
    for (r, b) in [
        (1e-14, 1e-15),
        (-1e-14, 1e-15),
        (-1e-14, -1e-15),
        (0.0, 0.0),
    ] {
        let points = [
            [-1000.0, -1000.0],
            [-1.0, -500.0],
            [-1.0, 0.0],
            [-0.5, 0.0],
            [0.0, 0.0],
            [5e-14, 0.5 * r + b],
            [1e-13, r],
            [0.5, r],
            [1.0, r],
        ];
        let c = spline(2, &knots, &points, None);
        let found = all(&c, over, axis);
        let runs: Vec<_> = found.iter().map(|t| t.over).collect();
        let guess = c.point(2.5);
        let near = pick_over(&c, over, axis, TouchPick::Near { guess, reach: 0.0 });
        let least = pick_over(&c, over, axis, TouchPick::LeastGap).unwrap();
        if r == 0.0 {
            assert_eq!(runs, [[1.0, 4.0]], "{found:?}");
            assert_eq!(near.unwrap().touch.at, 2.5);
            assert_eq!(least.touch.at, 2.5);
            continue;
        }
        assert_eq!(runs, [[1.0, 2.0], [3.0, 4.0]], "{r} {b}: {found:?}");
        assert!(near.is_err(), "{near:?}");
        assert_eq!((least.touch, least.tied), (found[0], vec![found[1]]));
    }
}

/// Cubics that lean by less than half of what is level come as one stretch wherever they lie.
#[test]
fn a_nearly_level_cubic_is_one_stretch_wherever_it_lies() {
    for out in [0.0, 1e3, 1e6] {
        for (up, down) in [(0.5e-7, -0.5e-7), (0.7e-7, 0.7e-7), (-0.7e-7, 0.2e-7)] {
            let turn = 0.3_f64;
            let u = Vec2::new(turn.cos(), turn.sin());
            let o = pt(out, -0.7 * out);
            let points = [(0.0, 0.0), (3.0, up), (7.0, down), (10.0, 0.0)].map(|(x, y)| {
                let p = o + u * x + u.perp() * y;
                [p.x, p.y]
            });
            let partner = Partner::Line {
                at: o,
                along: u.normalized().unwrap(),
            };
            let found = all(&bezier(&points), ext(0.0, 1.0), partner);
            assert_eq!(found.len(), 1, "{out} {up} {down}: {found:?}");
            assert_eq!(found[0].over, [0.0, 1.0]);
        }
    }
}

/// Two level sides and between them a slow turn, on a curve that starts `h` away: `y = d/4 - 4 d
/// (s - 1/4)^2` and `x = 1000 s` over the second piece, for a parameter `1 + s`.
fn slow(h: f64, d: f64) -> Curve2 {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let sign = d.signum();
    let points = [
        [0.0, -h * sign],
        [0.0, -0.5 * h * sign],
        [0.0, 0.0],
        [500.0, d],
        [1000.0, -2.0 * d],
    ];
    spline(2, &knots, &points, None)
}

/// A slow turn is where the stored points put it, however far from them the curve starts: their
/// rounding less that start is nothing as a length, but moves the turn along the curve.
#[test]
fn a_slow_turn_is_where_the_stored_points_put_it() {
    let size = 2.0_f64.powi(-20) + 2.0_f64.powi(-44);
    for h in [1.0, 256.0, 1024.0, 2.0_f64.powi(20)] {
        for d in [size, -size] {
            let c = slow(h, d);
            // seen as it is, mirrored, and as the other axis
            for over in [ext(1.0, 2.0), ext(0.0, 2.0)] {
                let partner = line(0.0, 0.25 * d, 0.0);
                let guess = c.point(1.25);
                assert_eq!(guess, pt(250.0, 0.25 * d));
                for reach in [1e-6, 0.0] {
                    let near = pick_over(&c, over, partner, TouchPick::Near { guess, reach });
                    let near = near.unwrap_or_else(|e| panic!("{h} {d} {over:?}: {e:?}"));
                    assert!(near.touch.at == 1.25 && near.tied.is_empty(), "{near:?}");
                    let [from, to] = near.touch.within;
                    assert!(from <= 1.25 && 1.25 <= to && to - from < 1e-9, "{near:?}");
                }
                let turns = all(&c, over, partner);
                let there: Vec<_> = turns.iter().filter(|t| t.at > 1.0).collect();
                assert!(there.len() == 1 && there[0].turns, "{turns:?}");
            }
        }
    }
}

/// The bent piece of a rational curve far out, which leans all along: no place in it.
#[test]
fn a_bent_rational_piece_has_no_place_in_it() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let over = ext(0.0, 4.0);
    let axis = line(0.0, 0.0, 0.0);
    for far in [-1000.0, -1024.0] {
        for w in [0.5, 1.0, 2.0, 4.0] {
            for r in [1e-14, -1e-14, 0.0] {
                let points = [
                    [far, far],
                    [-1.0, 0.5 * far],
                    [-1.0, 0.0],
                    [-0.5, 0.0],
                    [0.0, 0.0],
                    [5e-14, 0.6 * r],
                    [1e-13, r],
                    [0.5, r],
                    [1.0, r],
                ];
                let weights = [1.0, 1.0, 1.0, 1.0, 1.0, w, 1.0, 1.0, 1.0];
                let c = spline(2, &knots, &points, Some(&weights));
                let found = all(&c, over, axis);
                let runs: Vec<_> = found.iter().map(|t| t.over).collect();
                if r == 0.0 {
                    assert_eq!(runs, [[1.0, 4.0]], "{far} {w}: {found:?}");
                } else {
                    assert_eq!(runs, [[1.0, 2.0], [3.0, 4.0]], "{far} {w} {r}: {found:?}");
                }
            }
        }
    }
}

/// A slow turn about a circle's centre: the piece is a little more bent than the circle, and even
/// about the centre's height, so the turn is in its middle. The curve starts far away, and the
/// centre's own last bits are lost less that start.
#[test]
fn a_slow_turn_about_a_centre_is_where_the_stored_centre_puts_it() {
    let (a, r) = (512.0, 1024.0);
    let x = 2.0_f64.powi(-43);
    for h in [1024.0, 2.0_f64.powi(20)] {
        for more in [2.0_f64.powi(-10), -2.0_f64.powi(-10), 2.0_f64.powi(-20)] {
            let sag = a * a / (2.0 * r) * (1.0 + more);
            let points = [
                [x - a, -h],
                [x - a, -0.5 * h],
                [x - a, r - sag],
                [x, r + sag],
                [x + a, r - sag],
            ];
            let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
            let c = spline(2, &knots, &points, None);
            let guess = c.point(1.5);
            let pick = TouchPick::Near { guess, reach: 1e-8 };
            let near = pick_over(&c, ext(1.0, 2.0), circle(x, 0.0, 900.0), pick);
            let near = near.unwrap_or_else(|e| panic!("{h} {more}: {e:?}"));
            assert!((near.touch.at - 1.5).abs() < 1e-11, "{h} {more}: {near:?}");
        }
    }
}

/// Where nothing is found, but the curve's way about a stop in reach is not proved, that is the
/// answer, and the list names the part.
#[test]
fn a_part_left_open_is_named_where_nothing_is_found() {
    let cusp = bezier(&[
        [1.0, -1.0],
        [-1.0 / 3.0, 1.0],
        [-1.0 / 3.0, -1.0],
        [1.0, 1.0],
    ]);
    let (over, across) = (ext(0.0, 1.0), line(-1.0, 0.0, FRAC_PI_2));
    let mut budget = Budget::new(1 << 20);
    let all = cusp.touches(over, across, TOL, &mut budget, &Stop::new());
    let all = all.unwrap();
    assert!(all.found.is_empty(), "{all:?}");
    assert!(
        all.open.iter().any(|[a, b]| *a <= 0.5 && 0.5 <= *b),
        "{all:?}"
    );
    let near = |guess: Point2, reach: f64| {
        pick_over(&cusp, over, across, TouchPick::Near { guess, reach }).unwrap_err()
    };
    assert_eq!(
        near(pt(0.0, 0.0), 1e-3),
        NoTouch::Unsettled {
            nearest: None,
            distance: f64::INFINITY
        }
    );
    // far from the stop there is none for certain
    assert_eq!(near(pt(1.0, 1.0), 0.5), NoTouch::NeverTurns);
}

/// Places taken as one are said to turn once only where that is proved of all of them: three turns
/// within the tolerance are no single one, though the gap has turned after them.
#[test]
fn turns_taken_as_one_place_are_not_said_to_be_one_turn() {
    // x = s u, y = s (u^4 - u^2 / 8) for u = 2 t - 1: the gap turns at u = -1/4, 0 and 1/4
    let tiny = 3.0 * 2.0_f64.powi(-21);
    let quartic = |s: f64| {
        let points = [
            [-1.0, 0.875],
            [-0.5, -1.0],
            [0.0, 25.0 / 24.0],
            [0.5, -1.0],
            [1.0, 0.875],
        ];
        points.map(|[x, y]| [s * x, s * y])
    };
    let axis = line(0.0, 0.0, 0.0);
    for s in [tiny, -tiny] {
        let found = all(&bezier(&quartic(s)), ext(0.0, 1.0), axis);
        assert!(found.len() == 1 && !found[0].turns, "{s}: {found:?}");
        let [from, to] = found[0].within;
        assert!(from <= 0.375 && 0.625 <= to, "{s}: {found:?}");
    }
    // twice as large the last stands alone, and is one
    let found = all(&bezier(&quartic(2.0 * tiny)), ext(0.0, 1.0), axis);
    let turns: Vec<_> = found.iter().map(|t| t.turns).collect();
    assert_eq!(turns, [false, true], "{found:?}");

    // closed by a wide loop, its seam at the middle turn
    let mut halves = [vec![], vec![]];
    let mut row = quartic(tiny).to_vec();
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        halves[0].push(a);
        halves[1].insert(0, b);
        let mid = |w: &[[f64; 2]]| [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])];
        row = row.windows(2).map(mid).collect();
    }
    let [before, after] = halves;
    let mut points = after;
    points.extend([[5.0, 5.0], [0.0, 9.0], [-5.0, 5.0]]);
    points.extend(before);
    let knots = [[0.0; 5].as_slice(), &[1.0; 4], &[2.0; 4], &[3.0; 5]].concat();
    let found = all(&spline(4, &knots, &points, None), ext(0.0, 3.0), axis);
    let at_seam: Vec<_> = found.iter().filter(|t| t.gap.abs() < 1e-3).collect();
    assert_eq!(at_seam.len(), 1, "{found:?}");
    let [from, to] = at_seam[0].within;
    assert!(from > 2.0 && to < 1.0 && !at_seam[0].turns, "{found:?}");

    // a single turn is one, inside a piece and at a smooth joint of two
    let arch = bezier(&[[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]]);
    let points = [[0.0, 0.0], [0.5, 0.5], [1.0, 0.5], [1.5, 0.5], [2.0, 0.0]];
    let two = spline(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0], &points, None);
    for (c, end) in [(arch, 1.0), (two, 2.0)] {
        let found = all(&c, ext(0.0, end), axis);
        assert!(found.len() == 1 && found[0].turns, "{found:?}");
        assert_eq!(found[0].at, 0.5 * end);
    }
}
