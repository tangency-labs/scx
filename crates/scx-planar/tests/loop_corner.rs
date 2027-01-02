// Written for solidcorex. Apache-2.0.
//! Where a loop's moved segments meet again (PF5074, research 107 slice S8): SolidCraft's
//! `cad_geom::loop_corner` tests, on scx's types.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::Seg2;
use scx_planar::loop_corner::{
    ArcOf, CornerEnd, MovedCornerError, MovedSide, Opening, arc_between, circles_cross,
    moved_corner, opening_corner,
};
use scx_planar::sketch_geom::Circle;

const O: Point2 = Point2::ORIGIN;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn circle(centre: Point2, radius: f64) -> Circle {
    Circle { centre, radius }
}

fn round(centre: Point2, radius: f64) -> MovedSide {
    MovedSide::Arc(circle(centre, radius))
}

fn line(a: Point2, b: Point2) -> MovedSide {
    MovedSide::Line { a, b }
}

fn near(a: Point2, b: Point2, tol: f64) {
    assert!(a.distance(b) < tol, "{a:?}, expected {b:?}");
}

/// A square corner turning left at the origin, the walls moved 1 to the right (outwards): the
/// incoming end goes to (0, -1) and the outgoing start to (1, 0). Round joins them by the
/// quarter arc of radius 1 about the corner; tangent runs y = -1 on and x = 1 back to (1, -1).
#[test]
fn an_opening_corner_is_closed_round_or_by_its_tangents() {
    let end = |along| CornerEnd { at: O, along };
    let (into, out) = (end(UnitVec2::X), end(UnitVec2::Y));
    let closed = opening_corner(into, out, 1.0, Opening::Round);
    assert_eq!((closed.end, closed.start), (p(0.0, -1.0), p(1.0, 0.0)));
    let [arc @ Seg2::Arc { radius, sweep, .. }] = closed.pieces() else {
        panic!("{closed:?}")
    };
    assert_eq!(*radius, 1.0);
    assert!((sweep - PI / 2.0).abs() < 1e-15);
    near(arc.start().unwrap(), closed.end, 1e-15);
    near(arc.end().unwrap(), closed.start, 1e-15);

    let flat = opening_corner(into, out, 1.0, Opening::Tangent);
    let met = p(1.0, -1.0);
    let runs = [
        Seg2::Line {
            a: flat.end,
            b: met,
        },
        Seg2::Line {
            a: met,
            b: flat.start,
        },
    ];
    assert_eq!(flat.pieces(), runs);

    // the other way round: turning right, moved to the left
    let closed = opening_corner(out, into, -1.0, Opening::Round);
    let [arc] = closed.pieces() else {
        panic!("{closed:?}")
    };
    near(arc.start().unwrap(), p(-1.0, 0.0), 1e-15);
    near(arc.end().unwrap(), p(0.0, 1.0), 1e-15);
    // end tangents that run on as one line are joined by one line
    let straight = opening_corner(into, into, 1.0, Opening::Tangent);
    assert_eq!(straight.pieces().len(), 1);
}

/// Walls straight back on each other, in four directions and moved to either side: the arc goes half
/// a turn round their end, the way `d` says, whatever the signs of the zeros in the directions, and
/// where a rounding has turned one of them a little either way.
#[test]
fn a_corner_straight_back_is_closed_round_the_walls_end() {
    for (x, y) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)] {
        for d in [1.0, -1.0, 2.5, -2.5] {
            for zeros in [[0.0, 0.0], [0.0, -0.0], [-0.0, 0.0], [-0.0, -0.0]] {
                let signed = |v: f64, zero: f64| if v == 0.0 { zero } else { v };
                let unit = |x: f64, y: f64, zero: f64| {
                    let way = Vec2::new(signed(x, zero), signed(y, zero));
                    way.normalized().expect("a direction")
                };
                round_the_end(unit(x, y, zeros[0]), unit(-x, -y, zeros[1]), d, 0.0);
            }
            for off in [1e-16, -1e-16, 1e-15, -1e-15, 1e-13, -1e-13] {
                let way = Vec2::new(x, y);
                let out = (-way + way.perp() * off).normalized().expect("a direction");
                round_the_end(way.normalized().expect("a direction"), out, d, off.abs());
            }
        }
    }
}

/// Checks the round corner at the origin between walls that run `into` it and back `out`, opposite
/// to within `off`.
fn round_the_end(into: UnitVec2, out: UnitVec2, d: f64, off: f64) {
    let end = |along| CornerEnd { at: O, along };
    let closed = opening_corner(end(into), end(out), d, Opening::Round);
    let case = format!("{into:?} {out:?} {d}: {closed:?}");
    let [arc @ Seg2::Arc { start, sweep, .. }] = closed.pieces() else {
        panic!("{case}")
    };
    if off == 0.0 {
        assert_eq!(*sweep, PI * d.signum(), "{case}");
    }
    assert!((sweep - PI * d.signum()).abs() <= 2.0 * off, "{case}");
    near(arc.start().unwrap(), closed.end, 1e-14);
    near(arc.end().unwrap(), closed.start, 1e-14);
    // half way round it is ahead of the walls, where the way in goes on
    let (sin, cos) = fmath::sin_cos(start + 0.5 * sweep);
    assert!(Vec2::new(cos, sin).dot(*into) > 0.999, "{case}");
}

/// Away from straight back the sweep is the turn itself, also just beside it.
#[test]
fn a_corner_nearly_straight_back_turns_by_what_is_left() {
    let end = |along| CornerEnd { at: O, along };
    for open in [1e-9, 1e-6, 1e-3, 0.3] {
        for side in [1.0, -1.0] {
            let out = UnitVec2::from_angle(side * (PI - open)).expect("a direction");
            let closed = opening_corner(end(UnitVec2::X), end(out), side, Opening::Round);
            let [Seg2::Arc { sweep, .. }] = closed.pieces() else {
                panic!("{closed:?}")
            };
            assert!((sweep - side * (PI - open)).abs() < 1e-14, "{sweep}");
        }
    }
}

/// Radii 1e6 and 0.002: the crossing lies on both circles within their rounding, whichever is
/// given first. The plain `(l^2 + r0^2 - r1^2) / 2l` was 0.001 off the small one.
#[test]
fn circles_of_very_different_radii_cross_on_both() {
    let (large, small) = (circle(p(-1e6, 0.0), 1e6), circle(p(0.0, -0.001), 0.002));
    let at = circles_cross(large, small, 0.0, O).expect("a crossing");
    assert!((at.distance(small.centre) - small.radius).abs() < 1e-12);
    assert!((at.distance(large.centre) - large.radius).abs() < 1e-9);
    assert_eq!(circles_cross(small, large, 0.0, O), Some(at));
    // the point itself, from the closed form in 60 digits
    near(at, p(-5.0e-13, 0.001), 1e-12);
}

/// Circles of one radius cross halfway between their centres, however near those are: at `l / 2`
/// and `sqrt(r^2 - l^2 / 4)`, which for 8192 and `l = 2^-14` is 8192 to the last bit.
#[test]
fn circles_of_one_radius_cross_halfway_between_near_centres() {
    let (r, l) = (8192.0, 1.0 / 16384.0);
    let (a, b) = (circle(O, r), circle(p(l, 0.0), r));
    for (c, d) in [(a, b), (b, a)] {
        for y in [r, -r] {
            let at = circles_cross(c, d, 1e-9, p(l / 2.0, y));
            assert_eq!(at, Some(p(l / 2.0, y)), "{c:?} {d:?}");
        }
    }
}

/// Radii 8192 and 8192 + 2^-16 about centres 2^-14 apart: `x = (l^2 + r0^2 - r1^2) / 2l`, all
/// powers of two, is -2047.999971389770507812 and `y = sqrt(r0^2 - x^2)` is 7931.86990041991921610.
/// The place along the centres is known to a rounding of the radius.
#[test]
fn circles_of_nearly_one_radius_cross_where_the_closed_form_says() {
    let (l, more) = (1.0 / 16384.0, 1.0 / 65536.0);
    let (a, b) = (circle(O, 8192.0), circle(p(l, 0.0), 8192.0 + more));
    let expected = p(-2_047.999_971_389_770_5, 7_931.869_900_419_919);
    for (c, d) in [(a, b), (b, a)] {
        let at = circles_cross(c, d, 1e-9, expected).expect("a crossing");
        near(at, expected, 4e-12);
    }
}

/// The two forms meet where the centres are the smaller radius apart: about `(0, 0)` and `(l, 0)`
/// with radii 3 and 4 the crossing is `((l^2 - 7) / 2l, ..)` on either side of `l = 3`.
#[test]
fn the_crossing_is_the_same_on_either_side_of_the_smaller_radius() {
    for l in [2.0, 3.0_f64.next_down(), 3.0, 3.0_f64.next_up(), 4.0] {
        let x = (l * l - 7.0) / (2.0 * l);
        let expected = p(x, (9.0 - x * x).sqrt());
        let (a, b) = (circle(O, 3.0), circle(p(l, 0.0), 4.0));
        for (c, d) in [(a, b), (b, a)] {
            near(
                circles_cross(c, d, 0.0, expected).expect("a crossing"),
                expected,
                4e-15,
            );
        }
    }
}

/// The allowance is on the centres' distance: circles of radius 1 and 2 touch at 1 and 3 apart.
#[test]
fn circles_touch_within_the_slack_on_their_centres_distance() {
    let cross = |l: f64| circles_cross(circle(O, 2.0), circle(p(l, 0.0), 1.0), 1e-9, O);
    let inner = cross(1.0 - 0.75e-9).expect("an inner touch");
    assert!((inner.distance(O) - 2.0).abs() < 1e-8, "{inner:?}");
    assert!(cross(3.0 + 0.75e-9).is_some());
    assert_eq!(cross(3.0 + 1.25e-9), None);
    assert_eq!(cross(1.0 - 1.25e-9), None);
    assert_eq!(cross(0.0), None, "concentric");
    assert_eq!(cross(f64::NAN), None);
}

/// A half disc of radius 11 on the x axis, its arc moved in to radius 10 and its diameter up to
/// y = 1: the corners go to x = ±sqrt(99), not to the old ends' (±10, 0).
#[test]
fn a_moved_arc_and_line_meet_where_circle_and_line_cross() {
    let (arc, diameter) = (round(O, 10.0), line(p(-11.0, 0.0), p(11.0, 0.0)));
    let x = 99_f64.sqrt();
    // the diameter's right is -y, so a move of -1 lifts it
    let at = moved_corner(arc, diameter, p(-11.0, 0.0), -1.0).expect("a corner");
    near(at, p(-x, 1.0), 1e-12);
    let at = moved_corner(diameter, arc, p(11.0, 0.0), -1.0).expect("a corner");
    near(at, p(x, 1.0), 1e-12);
    // circles of radius 5 about (0, 0) and (6, 0) cross at (3, ±4): the one nearest (3, 5)
    let at = moved_corner(round(O, 5.0), round(p(6.0, 0.0), 5.0), p(3.0, 5.0), 0.0);
    near(at.expect("a corner"), p(3.0, 4.0), 1e-12);
}

/// A line drawn from far away to a small circle keeps the circle's digits, along an axis and
/// along a diagonal.
#[test]
fn a_long_line_meets_a_small_circle_on_it() {
    let small = round(O, 0.0011);
    let along = (0.0011_f64 * 0.0011 - 0.0001 * 0.0001).sqrt();
    let far = line(p(-100_000.0, 0.0), p(0.001, 0.0));
    let at = moved_corner(far, small, p(0.001, 0.0), 0.0001).expect("a corner");
    near(at, p(along, -0.0001), 1e-12);
    let s = 0.000_707_106_781;
    let diagonal = line(p(-1e9, -1e9), p(s, s));
    let at = moved_corner(diagonal, small, p(s, s), 0.0001).expect("a corner");
    let u = FRAC_1_SQRT_2;
    let want = p(0.0001 * u + u * along, -0.0001 * u + u * along);
    near(at, want, 1e-15);
    // touching the circle, at its foot
    let at = moved_corner(far, small, p(0.001, 0.0), 0.0011).expect("a touch");
    assert!(at.x.abs() < 1e-9 && (at.y + 0.0011).abs() < 1e-15, "{at:?}");
}

/// An arc of radius 100 moved to 0.01 after a chord to its start moved the same: the line lands
/// 1e-14 off the circle by rounding, which is a touch.
#[test]
fn a_line_off_the_circle_by_rounding_alone_touches_it() {
    let chord = line(p(99.980_001_000_025, -0.9998), p(100.0, 0.0));
    let r = 100.0 - 99.99;
    let at = moved_corner(chord, round(O, r), p(100.0, 0.0), -99.99).expect("a touch");
    assert!((at.distance(O) - r).abs() < 1e-12, "{at:?}");
}

/// What has no such corner says why.
#[test]
fn sides_with_no_corner_are_refused_by_name() {
    let diameter = line(p(-11.0, 0.0), p(11.0, 0.0));
    let refused = |a, b, d| moved_corner(a, b, O, d);
    assert_eq!(
        refused(diameter, diameter, 1.0),
        Err(MovedCornerError::TwoLines)
    );
    assert_eq!(
        refused(round(O, 10.0), diameter, -20.0),
        Err(MovedCornerError::Apart)
    );
    assert_eq!(
        refused(round(O, 1.0), line(O, O), 0.0),
        Err(MovedCornerError::NoLength)
    );
    assert_eq!(
        refused(round(O, 1.0), round(p(5.0, 0.0), 1.0), 0.0),
        Err(MovedCornerError::Apart)
    );
    let nan = moved_corner(round(p(f64::NAN, 0.0), 1.0), diameter, O, 0.0);
    assert_eq!(nan, Err(MovedCornerError::Apart));
}

/// An arc of a turn less 0.4, cut to the short arc on its own side, is kept though its sweep
/// shrank by more than half a turn; the same points the other way round give the arc over the
/// other side, which is refused.
#[test]
fn a_long_arc_cut_much_shorter_is_kept_and_one_turned_round_is_not() {
    let arc = ArcOf {
        circle: circle(O, 0.11),
        start: 0.2,
        sweep: TAU - 0.4,
    };
    let (a, b) = (
        p(-0.089_334_22, 0.064_182_53),
        p(-0.089_334_22, -0.064_182_53),
    );
    let cut = arc_between(arc, a, b).expect("the shortened arc");
    // twice the angle of the points from the far side of the circle
    let want = 2.0 * fmath::atan(0.064_182_53 / 0.089_334_22);
    assert!((cut.sweep - want).abs() < 1e-12, "{cut:?}");
    assert_eq!(arc_between(arc, b, a), None);
}

/// The half circle cut between its circle's crossings with y = 1 keeps its turn, either way
/// round; a cut to one point keeps nothing.
#[test]
fn an_arc_cut_between_two_points_keeps_its_turn() {
    let x = 99_f64.sqrt();
    let (a, b) = (p(x, 1.0), p(-x, 1.0));
    let half = fmath::atan(1.0 / x);
    let arc = |start, sweep| ArcOf {
        circle: circle(O, 10.0),
        start,
        sweep,
    };
    let cut = arc_between(arc(0.0, PI), a, b).expect("an arc");
    assert!((cut.start - half).abs() < 1e-12);
    assert!((cut.sweep - (PI - 2.0 * half)).abs() < 1e-12);
    assert_eq!(cut.circle, circle(O, 10.0));
    let back = arc_between(arc(PI, -PI), b, a).expect("an arc");
    assert!((back.sweep + (PI - 2.0 * half)).abs() < 1e-12);
    assert_eq!(arc_between(arc(0.0, PI), a, a), None);
}

/// An arc past half a turn cut to a short piece of it is that piece, wherever on the arc it lies
/// and whichever way the arc turns.
#[test]
fn a_long_arc_cut_to_a_short_piece_is_that_piece() {
    let at = |t: f64| p(10.0 * fmath::cos(t), 10.0 * fmath::sin(t));
    let degrees = |d: f64| d * PI / 180.0;
    for from in [0.0, 100.0, 300.0] {
        for (a, b) in [(0.0, 40.0), (100.0, 140.0), (200.0, 240.0), (0.0, 240.0)] {
            for way in [1.0, -1.0] {
                let turned = |t: f64| degrees(from + way * t);
                let arc = ArcOf {
                    circle: circle(O, 10.0),
                    start: turned(0.0),
                    sweep: way * degrees(240.0),
                };
                let cut = arc_between(arc, at(turned(a)), at(turned(b)))
                    .unwrap_or_else(|| panic!("{a} to {b} from {from}, way {way}"));
                assert!((cut.sweep - way * degrees(b - a)).abs() < 1e-12, "{cut:?}");
            }
        }
    }
}

/// A cut whose ends passed each other keeps no arc, however little they did: not the rest of the
/// circle.
#[test]
fn an_arc_whose_cuts_passed_each_other_is_none() {
    let at = |d: f64| {
        p(
            10.0 * fmath::cos(d * PI / 180.0),
            10.0 * fmath::sin(d * PI / 180.0),
        )
    };
    let arc = ArcOf {
        circle: circle(O, 10.0),
        start: 0.0,
        sweep: 240.0 * PI / 180.0,
    };
    for (a, b) in [(121.0, 120.0), (20.0, 10.0), (230.0, 220.0), (200.0, 190.0)] {
        assert_eq!(arc_between(arc, at(a), at(b)), None, "{a} to {b}");
    }
}

/// An arc whose ends moved outward runs on to them.
#[test]
fn an_arc_runs_on_to_ends_past_its_own() {
    let at = |d: f64| {
        p(
            10.0 * fmath::cos(d * PI / 180.0),
            10.0 * fmath::sin(d * PI / 180.0),
        )
    };
    for whole in [90.0, 240.0] {
        let arc = ArcOf {
            circle: circle(O, 10.0),
            start: 0.0,
            sweep: whole * PI / 180.0,
        };
        let cut = arc_between(arc, at(-10.0), at(whole + 20.0)).expect("the longer arc");
        assert!(
            (cut.sweep - (whole + 30.0) * PI / 180.0).abs() < 1e-12,
            "{cut:?}"
        );
    }
}

/// The turns in an arc's start don't change its cut, however many they are.
#[test]
fn an_arc_starting_many_turns_on_is_cut_the_same() {
    let at = |t: f64| p(fmath::cos(t), fmath::sin(t));
    for start in [1e8, -1e8, 1000.0 * TAU, 33_554_432.0] {
        for sweep in [2.0, -2.0] {
            let arc = ArcOf {
                circle: circle(O, 1.0),
                start,
                sweep,
            };
            let (a, b) = (at(start + 0.25 * sweep), at(start + 0.75 * sweep));
            let cut = arc_between(arc, a, b).unwrap_or_else(|| panic!("{start} {sweep}"));
            assert!((cut.sweep - 0.5 * sweep).abs() < 1e-7, "{cut:?}");
        }
    }
}

/// A whole circle cut from its own start, or up to its own end, is that piece, though the end's
/// angle rounds to the other side of the start.
#[test]
fn a_whole_circle_cut_at_its_own_start_is_that_piece() {
    for k in 0..360_u32 {
        let start = f64::from(k) * PI / 180.0;
        let at = |t: f64| p(10.0 * fmath::cos(t), 10.0 * fmath::sin(t));
        for way in [1.0, -1.0] {
            let arc = ArcOf {
                circle: circle(O, 10.0),
                start,
                sweep: way * TAU,
            };
            for (from, to) in [(0.0, 1.0), (1.0, TAU), (0.0, 5.0), (5.0, TAU)] {
                let cut = arc_between(arc, at(start + way * from), at(start + way * to))
                    .unwrap_or_else(|| panic!("{k} degrees, way {way}, {from} to {to}"));
                assert!((cut.sweep - way * (to - from)).abs() < 1e-12, "{cut:?}");
            }
        }
    }
}

/// A whole circle that starts many turns on is cut at its own start and end too.
#[test]
fn a_whole_circle_starting_many_turns_on_is_cut_at_its_start() {
    let at = |t: f64| p(fmath::cos(t), fmath::sin(t));
    for start in [33_554_432.0, -33_554_432.0, 1e8] {
        for way in [1.0, -1.0] {
            let arc = ArcOf {
                circle: circle(O, 1.0),
                start,
                sweep: way * TAU,
            };
            let mid = at(start + way);
            let first = arc_between(arc, at(start), mid).expect("the piece from the start");
            assert!((first.sweep - way).abs() < 1e-7, "{first:?}");
            let last = arc_between(arc, mid, at(start)).expect("the piece up to the end");
            assert!((last.sweep - way * (TAU - 1.0)).abs() < 1e-7, "{last:?}");
        }
    }
}

/// A cut from the arc's own end back to a point on it is reversed, though the end's angle rounds
/// past the arc's; a cut up to that end is kept.
#[test]
fn a_cut_from_the_arcs_own_end_is_reversed() {
    let arc = ArcOf {
        circle: circle(O, 1.0),
        start: PI / 6.0,
        sweep: 4.0 * PI / 3.0,
    };
    let (end, on) = (p(0.0, -1.0), p(-1.0, 0.0));
    assert_eq!(arc_between(arc, end, on), None);
    let cut = arc_between(arc, on, end).expect("the piece up to the end");
    assert!((cut.sweep - PI / 2.0).abs() < 1e-12, "{cut:?}");
}

/// An arc just short of a whole circle keeps its start and its end apart.
#[test]
fn an_arc_just_short_of_a_circle_is_not_a_circle() {
    let arc = |short: f64| ArcOf {
        circle: circle(O, 1.0),
        start: 0.0,
        sweep: TAU - short,
    };
    let top = p(0.0, 1.0);
    assert_eq!(arc_between(arc(2e-10), p(1.0, -8e-10), top), None);
    assert_eq!(arc_between(arc(8e-10), top, p(1.0, 8e-10)), None);
}

/// A start moved out past the arc's own start runs on to it, though a large start angle rounds by
/// more than the arc lacks of a whole circle.
#[test]
fn an_arc_all_but_closed_runs_on_past_its_start() {
    let cut = |start: f64, short: f64| {
        let arc = ArcOf {
            circle: circle(O, 1.0),
            start,
            sweep: TAU - short,
        };
        arc_between(arc, p(1.0, 0.0), p(0.0, -1.0))
    };
    for short in [1e-8, 5e-8] {
        let cut = cut(10_000_000.0 * TAU, short).unwrap_or_else(|| panic!("short {short}"));
        assert!((cut.sweep - 1.5 * PI).abs() < 1e-12, "{cut:?}");
    }
}

/// A piece shorter than a large start angle's rounding, at a whole circle's start, is that piece.
#[test]
fn a_short_piece_at_a_whole_circles_start_is_that_piece() {
    let start = 33_554_432.0;
    // the start's own angle, its turns taken off exactly
    let from = fmath::atan2(fmath::sin(start), fmath::cos(start));
    let at = |t: f64| p(fmath::cos(from + t), fmath::sin(from + t));
    for way in [1.0, -1.0] {
        let arc = ArcOf {
            circle: circle(O, 1.0),
            start,
            sweep: way * TAU,
        };
        for (a, b) in [(1e-9, 5e-9), (0.0, 4e-9), (3e-9, 9e-9)] {
            let cut = arc_between(arc, at(way * a), at(way * b))
                .unwrap_or_else(|| panic!("way {way}, {a} to {b}"));
            assert!((cut.sweep - way * (b - a)).abs() < 1e-14, "{cut:?}");
        }
    }
}

/// What moves past the arc's other end keeps none of it, and points that passed each other keep
/// nothing however little they did; an end moved out may pass the middle of the gap, up to a whole
/// turn (the pin's `arc_between_keeps_asymmetric_sub_arcs_and_rejects_reversed_near_zero_cuts`).
#[test]
fn an_arc_keeps_nothing_of_a_cut_past_its_own_ends() {
    let at = |r: f64, d: f64| {
        p(
            r * fmath::cos(d * PI / 180.0),
            r * fmath::sin(d * PI / 180.0),
        )
    };
    let arc = |radius, degrees: f64| ArcOf {
        circle: circle(O, radius),
        start: 0.0,
        sweep: degrees * PI / 180.0,
    };
    let cut = |arc: ArcOf, a: f64, b: f64| {
        let r = arc.circle.radius;
        arc_between(arc, at(r, a), at(r, b)).map(|cut| cut.sweep * 180.0 / PI)
    };
    let quarter = arc(1.0, 90.0);
    assert!((cut(quarter, -15.0, 105.0).unwrap() - 120.0).abs() < 1e-10);
    for (a, b) in [(105.0, -15.0), (100.0, 130.0), (-60.0, -30.0), (30.0, 0.0)] {
        assert_eq!(cut(quarter, a, b), None, "{a} to {b}");
    }
    assert_eq!(cut(arc(1.0, 4.0 * 180.0 / PI), 6.0, 6.0 - 1e-10), None);
    // 350 degrees moved out by 0.1 beside lines to (0.4, 0): both ends end past the gap's middle
    let (before, after) = (arc(1.0, 350.0), arc(1.1, 350.0));
    let apex = p(0.4, 0.0);
    let (into, out) = (line(apex, at(1.0, 0.0)), line(at(1.0, 350.0), apex));
    let a = moved_corner(into, MovedSide::Arc(after.circle), at(1.0, 0.0), 0.1).unwrap();
    let b = moved_corner(MovedSide::Arc(after.circle), out, at(1.0, 350.0), 0.1).unwrap();
    let moved = arc_between(after, a, b).unwrap().sweep;
    assert!(
        (moved - 359.888_772_62 * PI / 180.0).abs() < 1e-6,
        "{moved}"
    );
    assert_eq!(arc_between(after, b, a), None);
    // more than a whole turn, and exactly one
    assert_eq!(cut(after, -6.0, -5.0), None);
    assert_eq!(cut(after, -5.0, -5.0), None);
    assert!(cut(before, 0.0, 355.0).is_some());
}

/// A point at the arc's own start or end counts as on it, on whichever side its angle rounds.
#[test]
fn an_arc_cut_at_its_own_ends_is_told_whatever_their_rounding() {
    for k in 0..360_u32 {
        let start = f64::from(k) * PI / 180.0;
        for way in [1.0, -1.0] {
            for whole in [1.0, 2.5, 4.0, 6.0] {
                let at = |t: f64| p(fmath::cos(start + way * t), fmath::sin(start + way * t));
                let arc = ArcOf {
                    circle: circle(O, 1.0),
                    start,
                    sweep: way * whole,
                };
                let sweep = |a: f64, b: f64| arc_between(arc, at(a), at(b)).map(|c| c.sweep * way);
                let near = |got: Option<f64>, want: f64| {
                    assert!(
                        (got.unwrap() - want).abs() < 1e-12,
                        "{k} {way} {whole}: {got:?}"
                    );
                };
                near(sweep(0.0, whole), whole);
                near(sweep(whole, whole + 0.1), 0.1);
                near(sweep(-0.1, 0.0), 0.1);
                assert_eq!(sweep(0.5, 0.0), None, "{k} {way} {whole}");
                assert_eq!(sweep(whole, 0.5), None, "{k} {way} {whole}");
            }
        }
    }
}

/// The arc's own ends are told as well on a circle far from the origin, of a small or a large
/// radius, and from a start many turns on.
#[test]
fn an_arc_far_from_the_origin_is_cut_at_its_own_ends() {
    for (centre, radius) in [
        (p(3e6, -7e6), 0.5),
        (p(-1e5, 2e4), 1e-2),
        (p(1e3, 1e3), 1e7),
        (p(0.0, 0.0), 1e9),
    ] {
        for k in 0..360_u32 {
            for turns in [0.0, 1e4, -1e7] {
                let start = f64::from(k) * PI / 180.0 + turns * TAU;
                let at = |t: f64| {
                    centre + Vec2::new(fmath::cos(start + t), fmath::sin(start + t)) * radius
                };
                let arc = |sweep| ArcOf {
                    circle: circle(centre, radius),
                    start,
                    sweep,
                };
                let near = |got: Option<ArcOf>, want: f64| {
                    let got = got.unwrap_or_else(|| panic!("{k} {turns} {radius}: none"));
                    assert!(
                        (got.sweep - want).abs() < 1e-7,
                        "{k} {turns} {radius}: {got:?}"
                    );
                };
                near(arc_between(arc(4.0), at(0.0), at(4.0)), 4.0);
                near(arc_between(arc(4.0), at(-0.1), at(0.0)), 0.1);
                assert_eq!(arc_between(arc(4.0), at(4.0), at(0.5)), None, "{k}");
                assert_eq!(arc_between(arc(4.0), at(0.5), at(0.0)), None, "{k}");
                near(arc_between(arc(TAU), at(0.0), at(1.0)), 1.0);
                near(arc_between(arc(TAU), at(1.0), at(0.0)), TAU - 1.0);
                let short = TAU - 1e-5;
                assert_eq!(arc_between(arc(short), at(short), at(1.0)), None, "{k}");
                assert_eq!(arc_between(arc(short), at(1.0), at(0.0)), None, "{k}");
            }
        }
    }
}
