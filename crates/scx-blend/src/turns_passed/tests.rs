// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
//! The strip between two rails round a tube of square section and perimeter 1 (`u` once round it,
//! `v` its height), whose rails are polylines in space and on the tube alike.

use scx_curve::{Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};
use std::sync::Arc;

use super::*;

const WITHIN: f64 = 2e-5;

/// The tube's point at `u` round it, at height `v`: corners at the quarters of `u`.
fn on_tube(u: f64, v: f64) -> [f64; 3] {
    let s = u.rem_euclid(1.0) * 4.0;
    let (x, y) = match s {
        s if s < 1.0 => (s, 0.0),
        s if s < 2.0 => (1.0, s - 1.0),
        s if s < 3.0 => (3.0 - s, 1.0),
        s => (0.0, 4.0 - s),
    };
    [0.25 * x, 0.25 * y, v]
}

/// The rail at `u = t` over `[0, end]` and height `h(t)`, straight between the places `at` and the
/// tube's corners, read the other way along where `turned`, `lift` turns on along `u`.
fn rail(h: &dyn Fn(f64) -> f64, end: f64, at: &[f64], turned: bool, lift: f64) -> FaceRail {
    let mut ts: Vec<f64> = (0..=1536)
        .map(|k| f64::from(k) / 1024.0)
        .chain(at.iter().copied())
        .filter(|&t| t < end)
        .chain([end])
        .collect();
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    let n = ts.len();
    let way = |t: f64| if turned { end - t } else { t };
    let mut knots: Vec<f64> = ts.iter().map(|&t| way(t)).collect();
    if turned {
        knots.reverse();
        ts.reverse();
    }
    knots.insert(0, knots[0]);
    knots.push(knots[n]);
    let knots = KnotVector::new(1, knots).unwrap();
    let curve = ts.iter().map(|&t| on_tube(t, h(t))).collect();
    let flat = ts.iter().map(|&t| [t + lift, h(t)]).collect();
    let on_support = NurbsCurve::new(knots.clone(), flat, None).unwrap();
    FaceRail {
        face: FaceId::from_raw(0),
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, curve, None).unwrap())),
        over: Extent1d::new(0.0, end).unwrap(),
        on_blend: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
        on_support: Curve2::Nurbs(Arc::new(on_support)),
        closed_form: true,
        bound: Some(0.0),
        pole: false,
    }
}

fn lapped(rails: [&FaceRail; 2]) -> bool {
    match lap(rails) {
        Some(Lap::Open) => panic!("not settled"),
        found => found == Some(Lap::Shown),
    }
}

fn lap(rails: [&FaceRail; 2]) -> Option<Lap> {
    laps(
        rails,
        ParamAxis::U,
        1.0,
        WITHIN,
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap()
}

/// Every way two rails of one strip may be read: either first, each either way along, the second
/// a turn or two off the first.
fn each_way(
    [low, high]: [&dyn Fn(f64) -> f64; 2],
    end: f64,
    at: &[f64],
    mut read: impl FnMut([&FaceRail; 2], &str),
) {
    for [one, two] in [[low, high], [high, low]] {
        for (a, b) in [(false, false), (false, true), (true, false), (true, true)] {
            for lift in [0.0, 1.0, -2.0] {
                let (ra, rb) = (rail(one, end, at, a, 0.0), rail(two, end, at, b, lift));
                read([&ra, &rb], &format!("end {end} turned {a} {b} lift {lift}"));
            }
        }
    }
}

/// Row `PF1992` (t2 1245D): a strip a turn and a half long that climbs a unit a turn stands almost
/// a unit from itself where it passes itself, and shares its rails' ends exactly. Read by where
/// each rail crosses a level, its last station had no crossing and it was said to lap. It is
/// apart whichever way the rails are read and whichever side of 1.5 the last bit puts the end.
#[test]
fn a_climbing_strip_longer_than_a_turn_is_apart_from_itself() {
    for end in [1.5, 1.5_f64.next_down(), 1.5_f64.next_up()] {
        let low = |t: f64| t - 0.01 * t * (end - t);
        let high = |t: f64| t + 0.01 * t * (end - t);
        each_way([&low, &high], end, &[], |rails, what| {
            assert!(!lapped(rails), "{what}");
        });
    }
}

/// Row `PF1992` (t2 1245D): the same strip with a dip of 1.2 on its last half turn, between two
/// neighbouring stations of the 32 it was read at: it crosses its first half turn there and
/// back, and every reading stood as before. It laps, whichever way the rails are read.
#[test]
fn a_strip_that_dips_across_itself_between_two_stations_laps() {
    let step = 0.5 / 32.0;
    let (mid, half) = (1.0 + 10.5 * step, 0.3 * step);
    let dip = |t: f64| 1.2 * (1.0 - (t - mid).abs() / half).max(0.0);
    for k in 0..=32 {
        assert_eq!(dip(1.0 + step * f64::from(k)), 0.0);
    }
    let low = |t: f64| t - 0.01 * t * (1.5 - t) - dip(t);
    let high = |t: f64| t + 0.01 * t * (1.5 - t) - dip(t);
    let at = [mid - half, mid, mid + half];
    each_way([&low, &high], 1.5, &at, |rails, what| {
        assert!(lapped(rails), "{what}");
    });
}

/// The room itself: a strip that climbs twice `WITHIN` a turn is told apart from itself all along the
/// stretch it runs beside itself, and one that climbs half of it is not.
#[test]
fn a_strip_beside_itself_is_told_apart_past_the_room() {
    for (climb, lap) in [(2.0 * WITHIN, false), (0.5 * WITHIN, true)] {
        let wide = 0.1 * WITHIN;
        let low = |t: f64| climb * t - wide * t * (1.0625 - t);
        let high = |t: f64| climb * t + wide * t * (1.0625 - t);
        each_way([&low, &high], 1.0625, &[], |rails, what| {
            assert_eq!(lapped(rails), lap, "{climb} {what}");
        });
    }
}

/// t2 1257M point 3: two short pieces side by side 1.04 of the room apart, across their run, each from
/// (0, 0) to (0.08, 0.08) of the room. Their boxes stand 0.927 apart and their diagonals are 0.113, which
/// was read as a meeting. They are apart; 0.96 of the room apart they meet; and within a thousandth of the
/// room neither is shown, and that is said.
#[test]
fn a_meeting_is_two_points_within_the_room() {
    let piece = |off: f64| {
        let by = off * WITHIN * core::f64::consts::FRAC_1_SQRT_2;
        let at = |t: f64| [0.08 * WITHIN * t - by, 0.08 * WITHIN * t + by, 0.0];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let curve = NurbsCurve::new(knots, vec![at(0.0), at(1.0)], None).unwrap();
        // one period on where it is the second
        let on = Line2::new(
            Point2::new(if off > 0.0 { 1.0 } else { 0.0 }, 0.0),
            Vec2::new(0.0, 1.0),
        )
        .unwrap();
        FaceRail {
            curve: Curve::Nurbs(Arc::new(curve)),
            on_support: Curve2::Line(on),
            ..rail(&|t| t, 1.0, &[], false, 0.0)
        }
    };
    let turn = Turn {
        axis: ParamAxis::U,
        half: 0.5,
        off: 0.0,
    };
    let read = |off: f64| {
        let pair = [&piece(0.0), &piece(off)];
        meet(
            pair,
            Some(turn),
            WITHIN,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    assert_eq!(read(1.04), Meeting::Apart);
    assert_eq!(read(0.96), Meeting::Met);
    assert_eq!(read(1.001), Meeting::Near);
}

/// t2 1259N: a strip `2^-44` short of a turn whose two ends stand exactly the room apart in height, and
/// `2^-44` aside. Its nearest points are farther apart than the room by less than its last bit, which
/// the rounded sum of squares loses, so it was said to lap. Neither is shown, whichever way it is read;
/// with the room a thousandth more, the ends themselves show it.
#[test]
fn ends_the_room_apart_to_the_last_bit_are_not_said_to_lap() {
    let end = 1.0 - scx_num::fmath::powi(2.0, -44);
    let up = |t: f64, w: f64| w * ((t - 0.25) / 0.5).clamp(0.0, 1.0);
    // below the first quarter's height and above the last's, the one rail's own at both ends
    let off = |t: f64| {
        if t < 0.25 {
            -t * (0.25 - t)
        } else if t > 0.75 {
            (t - 0.75) * (end - t)
        } else {
            0.01 * (t - 0.25) * (0.75 - t)
        }
    };
    for (w, want) in [(WITHIN, Lap::Open), (0.999 * WITHIN, Lap::Shown)] {
        let low = |t: f64| up(t, w);
        let high = |t: f64| up(t, w) + off(t);
        each_way([&low, &high], end, &[], |rails, what| {
            assert_eq!(lap(rails), Some(want), "{w} {what}");
        });
    }
}

/// A strip short of a turn is apart from itself, its tips 0.1 from each other round the tube; with
/// its tips on each other it laps, and one that comes back to its start without going round does
/// not.
#[test]
fn a_strips_tips_meet_only_a_turn_on() {
    let level = |by: f64, end: f64| move |t: f64| by * t * (end - t);
    for (end, lap) in [(0.9, false), (1.0, true)] {
        each_way(
            [&level(-0.1, end), &level(0.1, end)],
            end,
            &[],
            |rails, what| {
                assert_eq!(lapped(rails), lap, "{what}");
            },
        );
    }
}

/// The two halves of a loop round the tube share both ends and bound no strip: one goes half a turn
/// on from the end they share, the other half a turn back to the same place. A mitred elbow's
/// joint, split at its two tangent points, was refused as a strip whose tips lie on each other.
#[test]
fn two_rails_that_close_round_the_face_bound_no_strip() {
    let bow = |t: f64| 0.2 * t * (0.5 - t);
    for back in [false, true] {
        for lift in [0.0, 1.0, -2.0] {
            let on = rail(&bow, 0.5, &[], false, 0.0);
            // from the far end of `on` round to its start
            let mut rest = rail(&|t| -bow(t), 0.5, &[], back, lift + 0.5);
            let Curve::Nurbs(n) = &rest.curve else {
                panic!("a polyline");
            };
            // half a turn round the square tube is its half turn about the axis at (1/8, 1/8)
            let turned = n
                .points()
                .iter()
                .map(|p| [0.25 - p[0], 0.25 - p[1], p[2]])
                .collect();
            rest.curve = Curve::Nurbs(Arc::new(
                NurbsCurve::new(n.knot_vector().clone(), turned, None).unwrap(),
            ));
            assert!(!lapped([&on, &rest]), "{back} {lift}");
            assert!(!lapped([&rest, &on]), "{back} {lift}");
        }
    }
}

/// Two rails round the tube that nowhere come near have no crossing; that they run a turn, and
/// that they stand apart between any two places, is part of it.
#[test]
fn rails_round_the_face_are_uncrossed_only_where_they_stand_apart_all_along() {
    let round = |low: &dyn Fn(f64) -> f64, end: f64| {
        let (a, b) = (
            rail(low, end, &[0.3, 0.301, 0.302], false, 0.0),
            rail(&|_| 0.1, end, &[], true, 0.0),
        );
        let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
        apart_round([&a, &b], ParamAxis::U, 1.0, WITHIN, &mut budget, &stop).unwrap()
    };
    assert!(round(&|_| 0.0, 1.25));
    assert!(round(&|_| 0.0, 1.0));
    assert!(!round(&|_| 0.0, 0.9));
    // a peak across the other rail between 0.300 and 0.302
    let peak = |t: f64| 0.2 * (1.0 - (t - 0.301).abs() / 0.001).max(0.0);
    assert!(!round(&peak, 1.25));
}

/// The search is charged to the caller's budget and stops with it.
#[test]
fn the_search_ends_with_its_budget_and_its_stop() {
    let (low, high) = (|t: f64| t, |t: f64| t + 0.01 * t * (1.5 - t));
    let (a, b) = (
        rail(&low, 1.5, &[], false, 0.0),
        rail(&high, 1.5, &[], false, 0.0),
    );
    let read =
        |budget: &mut Budget, stop: &Stop| laps([&a, &b], ParamAxis::U, 1.0, WITHIN, budget, stop);
    let mut spent = Budget::new(5);
    assert!(matches!(
        read(&mut spent, &Stop::new()),
        Err(InsertError::Exhausted(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        read(&mut Budget::unlimited(), &stop),
        Err(InsertError::Stopped)
    ));
}
