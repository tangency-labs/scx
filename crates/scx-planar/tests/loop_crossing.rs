// Written for solidcorex. Apache-2.0.
//! A closed loop proved to cross itself ([`loop_crossing`]), against closed forms: four lines
//! with their corners out of order, the square of concave arcs whose neighbours cross past the
//! sag `10 (sqrt 2 - 1)` in each form a side can have, a cubic that crosses itself, and what is
//! no crossing: a corner on a side, and the cusps between circles that touch.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{LoopCrossing, Segment, loop_crossing, loop_crossing_wider};

const RES: f64 = 1e-5;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn asked(segments: &[Segment]) -> LoopCrossing {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    loop_crossing(segments, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The two segments proved to cross, `None` where nothing is found; unresolved is neither.
fn found(segments: &[Segment]) -> Option<[usize; 2]> {
    match asked(segments) {
        LoopCrossing::NoneFound => None,
        LoopCrossing::Crosses { segments, .. } => Some(segments),
        other => panic!("{other:?}"),
    }
}

/// The loop turned by `t` about the origin and moved by (3, 7), each number rounded there.
fn turned(loop_: &[Segment], t: f64) -> Vec<Segment> {
    let (s, c) = fmath::sin_cos(t);
    let at = |q: Point2| p(3.0 + c * q.x - s * q.y, 7.0 + s * q.x + c * q.y);
    let moved = |side: &Segment| match *side {
        Segment::Line { start, end } => Segment::line(at(start), at(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(at(centre), at(start), at(end), sense),
        // What a conic of weight below 1 is held as.
        Segment::Ellipse {
            centre,
            major: m,
            ratio,
            start,
            end,
            sense,
        } => {
            let major = Vec2::new(c * m.x - s * m.y, s * m.x + c * m.y);
            Segment::ellipse(at(centre), major, ratio, [at(start), at(end)], sense)
        }
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(at(start), at(c1), at(c2), at(end)),
        Segment::Bezier(b) => {
            let q: Vec<Point2> = b.controls().iter().map(|&q| at(q)).collect();
            Segment::bezier(&q).unwrap()
        }
        _ => panic!("no such side here"),
    };
    loop_.iter().map(moved).collect()
}

/// The loop drawn the other way round.
fn reversed(loop_: &[Segment]) -> Vec<Segment> {
    loop_.iter().rev().map(Segment::reversed).collect()
}

fn lines(at: &[(f64, f64)]) -> Vec<Segment> {
    let to = at.iter().cycle().skip(1);
    let side = |(a, b): (&(f64, f64), &(f64, f64))| Segment::line(p(a.0, a.1), p(b.0, b.1));
    at.iter().zip(to).map(side).collect()
}

/// How a side of [`concave`] is written.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Form {
    Arc,
    /// The same arc as a rational quadratic.
    Conic,
    /// The cubic with the arc's ends, end tangents and middle.
    Cubic,
    /// That cubic at degree 5.
    Quintic,
}

const FORMS: [Form; 4] = [Form::Arc, Form::Conic, Form::Cubic, Form::Quintic];

/// The 20 x 20 square whose sides sag in by `sag` at their middles, each leaving its corner at
/// `2 atan(sag / 10)` to the side of the square. Neighbours are mirror images in the corner's
/// diagonal, so they cross exactly where that angle is past 45 degrees: `sag > 10 (sqrt 2 - 1)`.
fn concave(sag: f64, form: Form) -> Vec<Segment> {
    let r = (100.0 + sag * sag) / (2.0 * sag);
    let half = 2.0 * fmath::atan(sag / 10.0);
    let rise = 4.0 * sag / 3.0;
    let run = rise / fmath::tan(half);
    let turn = |k: usize, x: f64, y: f64| match k {
        0 => p(x, y),
        1 => p(-y, x),
        2 => p(-x, -y),
        _ => p(y, -x),
    };
    let side = |k: usize| {
        let (a, b) = (turn(k, -10.0, -10.0), turn(k, 10.0, -10.0));
        let (c, d) = (
            turn(k, -10.0 + run, -10.0 + rise),
            turn(k, 10.0 - run, -10.0 + rise),
        );
        match form {
            Form::Arc => Segment::arc(turn(k, 0.0, -10.0 + sag - r), a, b, Sense::Reversed),
            Form::Conic => {
                let apex = turn(k, 0.0, -10.0 + 10.0 * fmath::tan(half));
                Segment::conic(a, apex, b, fmath::cos(half)).unwrap()
            }
            Form::Cubic => Segment::cubic(a, c, d, b),
            Form::Quintic => {
                let up = |q: &[Point2]| {
                    let n = q.len() as f64;
                    let mut out = vec![q[0]];
                    for i in 1..q.len() {
                        let t = i as f64 / n;
                        out.push(q[i] + (q[i - 1] - q[i]) * t);
                    }
                    out.push(q[q.len() - 1]);
                    out
                };
                Segment::bezier(&up(&up(&[a, c, d, b]))).unwrap()
            }
        }
    };
    (0..4).map(side).collect()
}

#[test]
fn lines_with_their_corners_out_of_order_cross() {
    let square = [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)];
    assert_eq!(found(&lines(&square)), None);
    // The second side and the fourth cross at (0, 10/3).
    let bow = [(-10.0, -10.0), (10.0, -10.0), (-5.0, 10.0), (5.0, 10.0)];
    assert_eq!(found(&lines(&bow)), Some([1, 3]));
}

/// Both sides of `10 (sqrt 2 - 1) = 4.142136`, in every form. Past it the neighbours cross at
/// `2 r sin(a)` from the corner, `a` the angle past the diagonal: 3.1e-4 at 4.1422, 0.0042 at
/// 4.143, 0.038 at 4.15 (all within the corner's reach, where a region lets them pass).
#[test]
fn neighbours_past_the_diagonal_cross_in_every_form() {
    for form in FORMS {
        for sag in [2.0, 4.1, 4.14, 4.142, 4.1421] {
            assert_eq!(found(&concave(sag, form)), None, "{form:?} at {sag}");
        }
        for sag in [4.1422, 4.143, 4.15, 4.16, 4.2, 5.0, 7.0] {
            let got = found(&concave(sag, form));
            assert_eq!(got, Some([0, 1]), "{form:?} at {sag}");
        }
    }
}

/// The same, turned and drawn the other way round. The strip between the sides at 4.1422 is
/// 3.1e-4 long and 3e-9 wide, a hundred thousand times what the turning rounds.
#[test]
fn turning_or_reversing_the_square_changes_nothing() {
    for form in FORMS {
        for k in 0..12 {
            let t = f64::from(k) * 0.55;
            for (sag, crosses) in [(4.142, false), (4.1422, true), (4.2, true)] {
                let square = turned(&concave(sag, form), t);
                let what = format!("{form:?} at {sag}, turned {t}");
                let first = crosses.then_some([0, 1]);
                assert_eq!(found(&square), first, "{what}");
                assert_eq!(found(&reversed(&square)), first, "{what}, reversed");
            }
        }
    }
}

/// The gap between three circles of radius 10 that touch, their centres turned by `t`, in two
/// forms; its three corners are cusps. `off` moves the first circle's centre, or the first
/// conic's middle point, by so much towards the second circle (away from it when negative), as
/// drawing it to a few digits does; the corners stay.
///
/// Then every number is rounded to `digits` decimals.
fn gap(t: f64, form: Form, off: f64, digits: Option<i32>) -> Vec<Segment> {
    let round = |q: Point2| {
        digits.map_or(q, |digits| {
            let k = fmath::powi(10.0, digits);
            p((q.x * k).round() / k, (q.y * k).round() / k)
        })
    };
    let centre = |i: usize| {
        let t = t + core::f64::consts::TAU / 3.0 * i as f64;
        let r = 20.0 / 3.0_f64.sqrt();
        p(3.0 + r * fmath::cos(t), 7.0 + r * fmath::sin(t))
    };
    let mid = |a: Point2, b: Point2| a + (b - a) * 0.5;
    let toward = (centre(1) - centre(0)) * (off / 20.0);
    // Arc `i` lies on circle `i`, between its touches with the one before and the one after.
    let side = |i: usize| {
        let c = centre(i);
        let (a, b) = (mid(c, centre((i + 2) % 3)), mid(c, centre((i + 1) % 3)));
        let (a, b) = (round(a), round(b));
        let by = if i == 0 { toward } else { toward * 0.0 };
        match form {
            Form::Arc => Segment::arc(round(c + by), a, b, Sense::Reversed),
            // The tangents at both ends pass through the middle of the gap.
            Form::Conic => {
                let apex = round(p(3.0, 7.0) + by);
                Segment::conic(a, apex, b, 3.0_f64.sqrt() / 2.0).unwrap()
            }
            _ => panic!("{form:?}"),
        }
    };
    (0..3).map(side).collect()
}

fn crosses(got: LoopCrossing) -> bool {
    matches!(got, LoopCrossing::Crosses { .. })
}

/// A cusp is a profile's corner, whichever side of touching its numbers fall. Two circles of
/// radius 10 drawn `d` too close cross `sqrt(10 d)` from where they touch, past the resolution
/// from `d` = 1e-11 on; closed at the corner, as here and in a loft, they cross within a few `d`
/// of it, as the conics do, which pass through it.
#[test]
fn a_cusp_drawn_either_side_of_touching_does_not_cross() {
    for form in [Form::Arc, Form::Conic] {
        for k in 0..24 {
            let t = f64::from(k) * 0.1;
            for d in [0.0, 1e-14, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6] {
                for off in [d, -d] {
                    let gap = gap(t, form, off, None);
                    for (gap, way) in [(reversed(&gap), "reversed"), (gap, "as drawn")] {
                        let got = asked(&gap);
                        assert!(!crosses(got), "{form:?} {t} off {off} {way}: {got:?}");
                    }
                }
            }
            for digits in 5..=14 {
                let got = asked(&gap(t, form, 0.0, Some(digits)));
                assert!(!crosses(got), "{form:?} {t}, {digits} digits: {got:?}");
            }
        }
    }
}

/// Two circles of radius 1000 that touch at the origin, each drawn 10 along from there and closed
/// by a line. The upper one's far end is off its circle by `d`, which tilts it at the cusp by
/// about `d / 10`, so as the loop is closed the two cross again about `100 d` from it, far past
/// the resolution (or part, for the other sign). The arc's two radii differ by `d`, and the strip
/// between the sides is thinner than that by far: unresolved, and no crossing.
#[test]
fn a_flat_cusp_drawn_to_a_few_digits_is_unresolved() {
    let r = 1000.0;
    let y = r - f64::sqrt(r * r - 100.0);
    let cusp = |d: f64| {
        let (o, up, down) = (p(0.0, 0.0), p(10.0, y + d), p(10.0, -y));
        vec![
            Segment::arc(p(0.0, r), up, o, Sense::Reversed),
            Segment::arc(p(0.0, -r), o, down, Sense::Reversed),
            Segment::line(down, up),
        ]
    };
    let mut unresolved = 0;
    for k in 0..12 {
        let t = f64::from(k) * 0.55;
        for d in [0.0, 1e-12, 1e-9, 3e-7, 1e-6, 3e-6] {
            for d in [d, -d] {
                let loop_ = turned(&cusp(d), t);
                for loop_ in [reversed(&loop_), loop_] {
                    match asked(&loop_) {
                        LoopCrossing::NoneFound => {}
                        LoopCrossing::Unresolved { at, .. } => {
                            // The corner, turned and moved.
                            let far = at.distance(p(3.0, 7.0));
                            assert!(far > RES && far < 400.0 * d.abs(), "{d} {t}: {far}");
                            unresolved += 1;
                        }
                        other => panic!("{d} {t}: {other:?}"),
                    }
                }
            }
        }
    }
    // One sign of the three largest, both ways round, at every turn.
    assert_eq!(unresolved, 12 * 2 * 3);
}

/// Joints left open by `gap` leave the sides unsure by as much. At 4.1422 the strip between
/// them is 3e-9 wide, so 1e-6 leaves the crossing unsettled, and it is said where; at 4.2 the
/// strip is 1e-3 wide and the crossing stands.
#[test]
fn an_open_joint_unsettles_only_a_shallow_crossing() {
    let open = |sag: f64, form: Form, gap: f64| {
        let mut square = concave(sag, form);
        // Outward along the side that starts at the corner.
        for (side, to) in square
            .iter_mut()
            .zip([(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)])
        {
            match side {
                Segment::Arc { end, .. }
                | Segment::Ellipse { end, .. }
                | Segment::Cubic { end, .. } => *end += Vec2::new(to.0, to.1) * gap,
                other => panic!("{other:?}"),
            }
        }
        square
    };
    for form in [Form::Arc, Form::Conic, Form::Cubic] {
        assert!(crosses(asked(&open(4.1422, form, 0.0))), "{form:?}");
        match asked(&open(4.1422, form, 1e-6)) {
            LoopCrossing::Unresolved {
                segments: [0, 1],
                at,
            } => assert!(at.distance(p(10.0, -10.0)) < 0.1, "{form:?}: {at:?}"),
            other => panic!("{form:?}: {other:?}"),
        }
        assert_eq!(found(&open(4.2, form, 1e-6)), Some([0, 1]), "{form:?}");
    }
}

/// The cubic turns past a half turn, so it is halved, at (7.5, 5); the line through that very
/// point crosses it there.
#[test]
fn a_crossing_where_a_cubic_is_halved_is_found() {
    let bulge = Segment::cubic(p(0.0, 0.0), p(10.0, -1.0), p(10.0, 11.0), p(0.0, 10.0));
    let to = |end: f64| {
        let at = [
            p(0.0, 10.0),
            p(5.0, 5.0),
            p(end, 5.0),
            p(end, -5.0),
            p(0.0, -5.0),
            p(0.0, 0.0),
        ];
        let lines = at.windows(2).map(|w| Segment::line(w[0], w[1]));
        [bulge].into_iter().chain(lines).collect::<Vec<_>>()
    };
    assert_eq!(found(&to(10.0)), Some([0, 2]));
}

/// The cubic `(1, 0), (-2, 3), (3, 3), (0, 0)`, closed by a line, crosses itself:
/// `x = 1 - 9 t + 24 t² - 16 t³`, `y = 9 t (1 - t)`, equal at `t` and `1 - t` where
/// `(1 - 2 t) (1 - 16 t (1 - t)) = 0`, so at `t = (1 -+ sqrt(3/4)) / 2`. With its controls
/// uncrossed it does not.
#[test]
fn a_cubic_that_crosses_itself_is_named_twice() {
    let closed = |c1: Point2, c2: Point2| {
        let (a, b) = (p(1.0, 0.0), p(0.0, 0.0));
        [Segment::cubic(a, c1, c2, b), Segment::line(b, a)]
    };
    let own = closed(p(-2.0, 3.0), p(3.0, 3.0));
    assert_eq!(found(&own), Some([0, 0]));
    let plain = closed(p(3.0, 3.0), p(-2.0, 3.0));
    assert_eq!(found(&plain), None);
}

/// A corner that lies on another side touches it and crosses nothing.
#[test]
fn a_corner_on_a_side_is_no_crossing() {
    let at = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (5.0, 0.0),
        (0.0, 10.0),
    ];
    assert_eq!(found(&lines(&at)), None);
}

#[test]
fn a_spent_budget_is_an_error() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    let mut none = Budget::new(0);
    let e = loop_crossing(&concave(4.2, Form::Cubic), res, &mut none, &Stop::new()).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
}

/// An arc from (1, 0) round the origin to `(1, end)`, its joint left open by at most 1e-5: the
/// line after it starts at `(1 + 6e-6, next)`. The box of lines closes the loop, its fifth
/// segment on `x = 0.25`, which the whole circle crosses at `y = -sqrt(15) / 4`.
fn hooked(arc: Segment, next: f64) -> Vec<Segment> {
    let at = [
        p(1.000_006, next),
        p(2.0, -0.1),
        p(2.0, -2.0),
        p(0.25, -2.0),
        p(0.25, 0.0),
        p(1.0, 0.0),
    ];
    let lines = at.windows(2).map(|w| Segment::line(w[0], w[1]));
    [arc].into_iter().chain(lines).collect()
}

/// The arcs about the origin from (1, 0) to `end`, as a circle's and as an ellipse's: of semi-axes
/// 1 and 0.8, and of 1 and 1.25 with its long axis up.
fn hooks(end: f64) -> [Segment; 3] {
    let (o, a, b) = (p(0.0, 0.0), p(1.0, 0.0), p(1.0, end));
    let round = Sense::Forward;
    [
        Segment::arc(o, a, b, round),
        Segment::ellipse(o, Vec2::new(1.0, 0.0), 0.8, [a, b], round),
        Segment::ellipse(o, Vec2::new(0.0, 1.25), 0.8, [a, b], round),
    ]
}

/// An arc of 2e-6 radians closed onto a point 4e-6 back over the ray it starts on is still that
/// short: it does not go round to the line at `x = 0.25` (a false refusal: read from its moved
/// end it went nearly all the way round).
#[test]
fn a_short_arc_closed_past_its_start_does_not_go_round() {
    for next in [-2e-6, 2e-6] {
        for (k, arc) in hooks(2e-6).into_iter().enumerate() {
            let hook = hooked(arc, next);
            assert!(hook[0].end().distance(hook[1].start()) < RES);
            for (hook, way) in [(reversed(&hook), "reversed"), (hook, "as drawn")] {
                assert_eq!(found(&hook), None, "arc {k}, next {next}, {way}");
            }
        }
    }
}

/// The arc that does go nearly all the way round, closed onto a point past its start, crosses
/// the line at `x = 0.25` still, both ways round.
#[test]
fn a_long_arc_closed_past_its_start_still_goes_round() {
    for next in [-2e-6, 2e-6] {
        for (k, arc) in hooks(-2e-6).into_iter().enumerate() {
            let what = format!("arc {k}, next {next}");
            let y = -[1.0, 0.8, 1.25][k] * 15.0_f64.sqrt() / 4.0;
            let hook = hooked(arc, next);
            for (hook, pair) in [(reversed(&hook), [1, 5]), (hook, [0, 4])] {
                match asked(&hook) {
                    LoopCrossing::Crosses { segments, at } => {
                        assert_eq!(segments, pair, "{what}");
                        assert!(at.distance(p(0.25, y)) < RES, "{what}: {at:?}");
                    }
                    other => panic!("{what}: {other:?}"),
                }
            }
        }
    }
}

/// An arc whose ends are on one ray from its centre to rounding is a hair long or a whole turn,
/// which its numbers do not tell: that search does not finish, and the others go on.
#[test]
fn an_arc_with_its_ends_on_one_ray_is_undecided() {
    let arc = Segment::arc(
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(1.000_006, 1e-17),
        Sense::Forward,
    );
    let hook = hooked(arc, 0.0);
    match asked(&hook) {
        LoopCrossing::Undecided { segments: [0, _] } | LoopCrossing::Unresolved { .. } => {}
        other => panic!("{other:?}"),
    }
    // The bow's crossing beside it is still named.
    let mut bow = hook;
    let last = bow.len() - 1;
    let at = [p(0.25, 0.0), p(3.0, -1.0), p(3.0, 1.0), p(1.0, 0.0)];
    bow.truncate(last);
    bow.extend(at.windows(2).map(|w| Segment::line(w[0], w[1])));
    assert!(crosses(asked(&bow)));
}

/// A curved side that touches the line `y = x / 9` at the corner (0, 0), each number rounded to
/// `digits` decimals: a conic of weight 0.9, or the cubic of `y = x / 9 + x^2 / 2000`. Closed at
/// (10, 10 / 9). With it, how far from the corner the rounded sides cross, 0 where they do not.
///
/// With `l` the control points' heights over the rounded line, the conic of weight `w` is on it
/// where `2 w (1 - t) l1 + t l2 = 0`, the cubic where
/// `3 (1 - t)^2 l1 + 3 t (1 - t) l2 + t^2 l3 = 0`.
fn rounded_cusp(form: Form, digits: i32) -> (Vec<Segment>, f64) {
    let k = fmath::powi(10.0, digits);
    let round = |x: f64, y: f64| p((x * k).round() / k, (y * k).round() / k);
    let m = 1.0 / 9.0;
    let (o, far) = (p(0.0, 0.0), round(10.0, 10.0 * m));
    let over = |q: Point2| q.y - q.x * far.y / 10.0;
    let (side, end, t) = match form {
        Form::Conic => {
            let w = 0.9;
            let (a, b) = (round(4.0, 4.0 * m), round(8.0, 8.0 * m + 0.026));
            let u = -2.0 * w * over(a) / over(b);
            (Segment::conic(o, a, b, w).unwrap(), b, u / (1.0 + u))
        }
        Form::Cubic => {
            let (a, b, c) = (
                round(3.0, 3.0 * m),
                round(6.0, 6.0 * m + 0.0135),
                round(9.0, 9.0 * m + 0.0405),
            );
            let (l1, l2, l3) = (3.0 * over(a), 3.0 * over(b), over(c));
            let u = ((l2 * l2 - 4.0 * l1 * l3).sqrt() - l2) / (2.0 * l3);
            (Segment::cubic(o, a, b, c), c, u / (1.0 + u))
        }
        _ => panic!("{form:?}"),
    };
    let at = side.point_at(t.max(0.0)).distance(o);
    (
        vec![side, Segment::line(end, far), Segment::line(far, o)],
        at,
    )
}

/// A conic and a cubic carry no redundant numbers, so a cusp rounded coarsely enough does cross
/// again past the resolution of its corner, by the numbers themselves: 2e-3 and 2e-4 from it at
/// 5 and 6 digits. From 8 digits on it crosses within 2e-6, and is a corner. Between, at 7, the
/// crossing is 2e-5 off and its strip 5e-14 wide, thinner than the sides are rounded: whichever
/// is answered, it is at that place.
#[test]
fn a_rounded_conic_or_cubic_cusp_crosses_only_past_its_corner() {
    for form in [Form::Conic, Form::Cubic] {
        for digits in 5..=14 {
            let (cusp, far) = rounded_cusp(form, digits);
            let what = format!("{form:?} to {digits} digits, crossing {far:.2e} off");
            assert_eq!(far > RES, digits <= 7, "{what}");
            for (cusp, way) in [(reversed(&cusp), "reversed"), (cusp, "as drawn")] {
                let place = match asked(&cusp) {
                    LoopCrossing::Crosses { segments, at } => {
                        assert_eq!(segments, [0, 2], "{what} {way}");
                        assert!(digits <= 7, "{what} {way}");
                        Some(at)
                    }
                    LoopCrossing::Unresolved { at, .. } => {
                        assert!(digits >= 7, "{what} {way}");
                        Some(at)
                    }
                    other => {
                        assert!(digits > 7, "{what} {way}: {other:?}");
                        None
                    }
                };
                if let (Some(at), true) = (place, digits <= 7) {
                    let off = at.distance(p(0.0, 0.0));
                    assert!((off - far).abs() < 0.1 * far + RES, "{what} {way}: {off}");
                }
            }
        }
    }
}

/// A stop is read before any pair is looked at.
#[test]
fn a_stop_is_an_error() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    let stop = Stop::new();
    stop.set();
    let square = concave(2.0, Form::Arc);
    let e = loop_crossing(&square, res, &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}

/// Arcs whose ends are on one ray from their centres to rounding, `n` of them, their centres
/// `step` apart: each is asked against every other, `n (n - 1) / 2` pairs.
fn unsettled(n: u32, step: f64) -> Vec<Segment> {
    let arc = |k: u32| {
        let c = p(f64::from(k) * step, 0.0);
        let to = p(c.x + 1.0 + 1.0 / 1024.0, 0.0);
        Segment::arc(c, p(c.x + 1.0, 0.0), to, Sense::Forward)
    };
    (0..n).map(arc).collect()
}

/// 100,000 arcs that must each be asked against every other, one on another and clear of each
/// other, are 5e9 pairs: a small budget ends the search having listed no more than it paid for.
#[test]
fn a_small_budget_ends_a_search_of_many_unsettled_arcs() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    assert_ne!(asked(&unsettled(3, 4.0)), LoopCrossing::NoneFound);
    for step in [0.0, 4.0] {
        let drawn = unsettled(100_000, step);
        for limit in [0, 1_000, 1_000_000] {
            let mut budget = Budget::new(limit);
            let e = loop_crossing(&drawn, res, &mut budget, &Stop::new()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{step} {limit}");
            assert_eq!(budget.used(), limit + 1, "{step} {limit}");
        }
    }
}

/// The same loops with no end to the budget are given up when the stop is set, whichever list is
/// being made then.
#[test]
fn a_stop_ends_a_search_of_many_unsettled_arcs() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    for step in [0.0, 4.0] {
        let drawn = unsettled(100_000, step);
        let stop = Stop::new();
        let e = std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(core::time::Duration::from_millis(300));
                stop.set();
            });
            loop_crossing(&drawn, res, &mut Budget::unlimited(), &stop).unwrap_err()
        });
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{step}");
    }
}

/// A segment with a coordinate no region takes is not looked at, which is said of it.
#[test]
fn a_segment_out_of_range_is_undecided() {
    let far = lines(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1e12), (0.0, 1.0)]);
    assert_eq!(asked(&far), LoopCrossing::Undecided { segments: [1, 1] });
}

/// A tip at the origin between a line along x and a cubic that leaves it on the wrong side by the
/// slope `e / 2`: `y = -3 e t + (3 + 6 e) t^2 - 3 e t^3`, back on the line near `t = e`, and
/// `0.75 e^2` below it on the way to `e^3`.
fn tip(e: f64) -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(12.0, 8.0)),
        Segment::line(p(12.0, 8.0), p(5.0, 3.0)),
        Segment::cubic(p(5.0, 3.0), p(3.0, 1.0), p(2.0, -e), p(0.0, 0.0)),
    ]
}

/// A crossing beside a joint is passed over where the strip between is thinner than the
/// resolution (6.75e-6 at `e` = 0.003) and named where it is wider (1.2e-5 at 0.004), wherever the
/// loop starts, whichever way it runs and wherever it lies. A thin strip at one joint does not
/// hide a wide one at the next.
#[test]
fn a_crossing_beside_a_joint_counts_from_the_resolution_on() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    let wider = |segments: &[Segment]| match loop_crossing_wider(
        segments,
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    {
        LoopCrossing::NoneFound => None,
        LoopCrossing::Crosses { segments, .. } => Some(segments),
        other => panic!("{other:?}"),
    };
    // a square whose right side dips below the bottom and is back on it 1.7e-5 before the joint,
    // up to 6e-5 below; all of the bottom's stretch lies within 0.85e-5 of one of its ends
    let dips = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::cubic(
            p(10.0, 0.0),
            p(10.006541277357988, -0.02),
            p(8.0, 5.0),
            p(10.0, 10.0),
        ),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let loops = [
        (tip(0.003), false),
        (tip(0.004), true),
        (tip(0.02), true),
        (dips, true),
    ];
    for (drawn_first, named) in loops {
        for t in [0.0, 0.6131, 2.0] {
            for start in 0..4 {
                for over in [false, true] {
                    let mut drawn = turned(&drawn_first, t);
                    drawn.rotate_left(start);
                    if over {
                        drawn.reverse();
                        drawn = drawn.iter().map(Segment::reversed).collect();
                    }
                    let what = format!("{drawn_first:?} {t} {start} {over}");
                    let two = found(&drawn);
                    assert!(two.is_some(), "{what}");
                    assert_eq!(wider(&drawn), two.filter(|_| named), "{what}");
                }
            }
        }
    }
    // the thin tip at the origin, and a wide one like it at (10, 0) turned half round
    let both = [
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::cubic(p(10.0, 0.0), p(8.0, -0.02), p(7.0, 1.0), p(5.0, 3.0)),
        Segment::cubic(p(5.0, 3.0), p(3.0, 1.0), p(2.0, -0.003), p(0.0, 0.0)),
    ];
    assert_eq!(wider(&both), Some([0, 1]));
    let thin_first = [both[2], both[0], both[1]];
    assert_eq!(found(&thin_first), Some([0, 1]));
    assert_eq!(wider(&thin_first), Some([1, 2]));
}

/// The answer turns on the width of the strip, not on how near the joint the two cross nor on the
/// side the loop starts with: a square whose right side leaves (10, 0) below the bottom by the
/// depth of its second pole `y` and is back on it `far` before the corner. The pole's x follows
/// from the root `t` of the cubic's height, `3 y (1 - t)^2 + 15 t (1 - t) + 10 t^2 = 0`. The strip
/// is 0.6e-6, 3.7e-6, 1.5e-5, 6e-5 and 2.4e-4 deep.
#[test]
fn a_crossing_as_near_a_joint_as_the_resolution_counts_by_its_strip() {
    let res = Resolution::new(Length::from_mm(RES)).unwrap();
    for (y, named) in [
        (-0.002, false),
        (-0.005, false),
        (-0.01, true),
        (-0.02, true),
        (-0.04, true),
    ] {
        for far in [
            1e-3, 1e-4, 2.3e-5, 1.7e-5, 1.2e-5, 1.05e-5, 1e-5, 0.95e-5, 0.9e-5, 0.7e-5, 0.5e-5,
        ] {
            let height =
                |t: f64| 3.0 * y * (1.0 - t) * (1.0 - t) + 15.0 * t * (1.0 - t) + 10.0 * t * t;
            let (mut lo, mut hi) = (0.0, 0.3);
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if height(mid) < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let (t, u) = (lo, 1.0 - lo);
            let rest = 10.0 * u * u * u + 24.0 * t * t * u + 10.0 * t * t * t;
            let x = (10.0 - far - rest) / (3.0 * t * u * u);
            let square = [
                Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
                Segment::cubic(p(10.0, 0.0), p(x, y), p(8.0, 5.0), p(10.0, 10.0)),
                Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
                Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
            ];
            for start in 0..4 {
                for over in [false, true] {
                    let mut drawn = square.to_vec();
                    drawn.rotate_left(start);
                    if over {
                        drawn.reverse();
                        drawn = drawn.iter().map(Segment::reversed).collect();
                    }
                    let got =
                        loop_crossing_wider(&drawn, res, &mut Budget::unlimited(), &Stop::new());
                    let crosses = matches!(got.unwrap(), LoopCrossing::Crosses { .. });
                    assert_eq!(
                        crosses, named,
                        "y {y}, far {far}, from {start}, over {over}"
                    );
                }
            }
        }
    }
}
