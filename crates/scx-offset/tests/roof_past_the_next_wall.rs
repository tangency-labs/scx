// Written for solidcorex. Apache-2.0.
//! Offset Face on a wall, or on two faces of the roof, where the roof folds beside the corner of two walls
//! (#3960, #3961). A run of the roof that went on past its neighbour stood out there as a wedge or a fin, with a
//! clean check and no warning. A fin a few thousandths wide hardly changes the volume, so the corners are held too.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::PastEnd;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces, offset_faces_with};

use crate::wall_shows_past_a_fold::{Folds, Move, Way, body, by_hand};

const WAYS: [Way; 3] = [Way::PlanFirst, Way::SideFirst, Way::Wedge];
/// One resolution.
const HAIR: f64 = 1e-5;

/// A roof that falls by 0.2 from a resolution before or past the corner of the two walls on, and by 0.4 from x = 0.5.
const JUST_BEFORE: Folds = &[(-HAIR, -0.2), (0.5, -0.4)];
const AT_IT: Folds = &[(0.0, -0.2), (0.5, -0.4)];
const JUST_PAST: Folds = &[(HAIR, -0.2), (0.5, -0.4)];
/// Folds within a resolution of the corner of the two walls and a second time close behind it.
const CLOSE: [Folds; 7] = [
    &[(0.0, -0.2), (0.000_1, -0.4)],
    &[(HAIR, -0.2), (0.000_15, -0.4)],
    &[(-HAIR, -0.2), (0.000_3, -0.4)],
    &[(0.0, -0.2), (0.000_539, -0.4)],
    &[(0.0, -0.2), (0.000_54, -0.4)],
    &[(HAIR, -0.2), (0.000_7, -0.4)],
    &[(-HAIR, -0.2), (0.001_5, -0.4)],
];
/// Level, down from x = -2 on and less so from x = 1; and up in the same places.
const LESS: Folds = &[(-2.0, -0.4), (1.0, -0.1)];
const LESS_UP: Folds = &[(-2.0, 0.4), (1.0, 0.1)];
/// Down from the corner of the two walls on, up from x = 2, and less so from x = 3.
const GUTTER: Folds = &[(0.0, -0.2), (2.0, 0.3), (3.0, 0.1)];
/// Level, down from x = -3 and up from x = -1.
const VALLEY: Folds = &[(-3.0, -0.5), (-1.0, 0.5)];

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The one face that looks `out` of the bar and lies `far` along that way.
#[track_caller]
fn face(given: &Brep, pocket: bool, out: Vec3, far: f64) -> FaceId {
    let into = if pocket { -1.0 } else { 1.0 };
    let mut on = given.faces().filter(|f| {
        f.outward_flat().is_some_and(|(p, n)| {
            (n - out * into).length() < 1e-9 && (p.to_vec().dot(out) - far).abs() < 1e-9
        })
    });
    let one = on.next().unwrap().id();
    assert!(on.next().is_none());
    one
}

/// The volume after the move and its corners; `None` where it is refused as a change of the faces. The moved face runs on with the
/// next roof, as before there was a choice: to stop at the end of the one beside it leaves a lip over that.
#[track_caller]
fn offset(given: &Brep, asks: &[(FaceId, Length)], proofs: Proofs) -> Option<(f64, Vec<Vec3>)> {
    let asked =
        |cx: &mut Cx<'_>| offset_faces_with(given, asks, Join::Extend, PastEnd::AsBefore, cx);
    let made = match run(proofs, asked) {
        Ok(made) => made.body,
        Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) => return None,
        Err(e) => panic!("{e:?}"),
    };
    let full = run(proofs, |cx| {
        scx_check::check(&made, cx, scx_check::Scope::Full)
    });
    assert!(full.unwrap().is_clean());
    let to = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    let size = volume(&made, to, scratch, budget, &Stop::new()).unwrap();
    let corners = made.vertices().map(|v| v.point().to_vec()).collect();
    Some((size.value, corners))
}

/// Each corner has one of `right` within a resolution, and each of `right` one of the corners. The corners of the
/// block round a pocket are left out.
#[track_caller]
fn at_their_places(corners: &[Vec3], right: &[Vec3]) {
    let inner = |p: &&Vec3| (0.0..=10.0).contains(&p.y) && (-15.0..=10.0).contains(&p.x);
    let near = |p: &Vec3, all: &[Vec3]| all.iter().any(|q| (*p - *q).length() < 1.01 * HAIR);
    for p in corners.iter().filter(inner) {
        assert!(near(p, right), "{p:?} is no corner of {right:?}");
    }
    for p in right {
        assert!(near(p, corners), "{p:?} is missing in {corners:?}");
    }
}

/// The volume and the corners of a bar over y from 0 to `edge(x)` and z from 0 to `roof(x)`, x from -15 to 10. The
/// roof folds at `folds` and the edge at `turn`.
fn bar(
    folds: &[f64],
    turn: f64,
    roof: impl Fn(f64) -> f64,
    edge: impl Fn(f64) -> f64,
) -> (f64, Vec<Vec3>) {
    let v = Vec3::new;
    let mut corners = Vec::new();
    for x in [-15.0, turn, 10.0] {
        corners.extend([v(x, edge(x), 0.0), v(x, edge(x), roof(x))]);
    }
    for x in [-15.0, 10.0] {
        corners.extend([v(x, 0.0, 0.0), v(x, 0.0, roof(x))]);
    }
    for &x in folds {
        corners.extend([v(x, 0.0, roof(x)), v(x, edge(x), roof(x))]);
    }
    let mut at = [&[-15.0, turn, 10.0], folds].concat();
    at.sort_by(f64::total_cmp);
    // Between two of them the section is a polynomial of degree two: Simpson's rule is exact.
    let area = |x: f64| roof(x) * edge(x);
    let part = |w: &[f64]| {
        (w[1] - w[0]) / 6.0 * (area(w[0]) + 4.0 * area(0.5 * (w[0] + w[1])) + area(w[1]))
    };
    (at.windows(2).map(part).sum(), corners)
}

/// #3960. The fold and the corner of the walls are one corner of four faces there, a resolution long.
#[test]
fn a_wall_goes_out_past_a_fold_that_is_one_corner_with_its_end() {
    for (roof, fold) in [(JUST_BEFORE, -HAIR), (AT_IT, 0.0), (JUST_PAST, HAIR)] {
        for pocket in [false, true] {
            for out in [0.1, 0.2, 0.5, 1.0] {
                let it: Move = (pocket, -15.0, -0.12, roof, out);
                for way in WAYS {
                    let given = body(it, way);
                    let wall = face(&given, pocket, Vec3::Y, 8.0);
                    let by = Length::from_mm(if pocket { -out } else { out });
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let (size, corners) =
                            offset(&given, &[(wall, by)], proofs).expect("it is refused");
                        assert!((size - by_hand(it)).abs() < 2e-4, "{it:?} {way:?}: {size}");
                        let falls = |x: f64| 0.2 * (x.min(0.5) - fold).max(0.0);
                        let roof = |x: f64| 10.0 - falls(x) - 0.4 * (x - 0.5).max(0.0);
                        let edge = |x: f64| (8.0 + out).max(8.0 + 0.12 * x);
                        let (_, right) = bar(&[fold, 0.5], out / 0.12, roof, edge);
                        at_their_places(&corners, &right);
                    }
                }
            }
        }
    }
}

/// #4209. A second fold so close behind that corner that the wall passes it before it has gone 4 resolutions, for a next
/// wall that leans out by 0.12 up to 0.00054 past it, by 0.03 up to 0.0015. A wedge of up to 2.3 mm3 stayed there.
#[test]
fn a_second_fold_close_behind_the_first_leaves_no_wedge() {
    for roof in CLOSE {
        let [(first, _), (second, _)] = *roof else {
            panic!()
        };
        for (lean, pocket) in [(0.12, false), (0.12, true), (0.03, false), (0.03, true)] {
            let given = body((pocket, -15.0, -lean, roof, 0.0), Way::PlanFirst);
            let wall = face(&given, pocket, Vec3::Y, 8.0);
            for out in [0.001, 0.1, 0.25] {
                let it: Move = (pocket, -15.0, -lean, roof, out);
                let by = Length::from_mm(if pocket { -out } else { out });
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let Some((size, corners)) = offset(&given, &[(wall, by)], proofs) else {
                        // Beside the flatter one the first run is too low at its end to be told from the wall's.
                        assert!(lean < 0.1 && second < 0.000_35, "{it:?} is refused");
                        continue;
                    };
                    assert!((size - by_hand(it)).abs() < 1e-3, "{it:?}: {size}");
                    let falls = |x: f64| 0.2 * (x.min(second) - first).max(0.0);
                    let roof = |x: f64| 10.0 - falls(x) - 0.4 * (x - second).max(0.0);
                    let edge = |x: f64| (8.0 + out).max(8.0 + lean * x);
                    let (_, right) = bar(&[first, second], out / lean, roof, edge);
                    at_their_places(&corners, &right);
                }
            }
        }
    }
}

/// The same bar, out by 1: the work it says is what it takes, one unit less is too little, and a stop is one.
#[test]
fn such_a_move_is_paid_for_and_heard() {
    let given = body((false, -15.0, -0.12, CLOSE[3], 0.0), Way::PlanFirst);
    let asks = [(face(&given, false, Vec3::Y, 8.0), Length::from_mm(1.0))];
    let ask = |limit, halt: bool| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if halt {
            stop.set();
        }
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        offset_faces(&given, &asks, Join::Extend, cx).map(|made| made.report.work)
    };
    let work = ask(u64::MAX, false).unwrap();
    assert_eq!(ask(work, false).unwrap(), work);
    for less in [work - 1, work / 2, work / 4] {
        assert!(matches!(ask(less, false), Err(OffsetError::Exhausted)));
    }
    assert!(matches!(ask(u64::MAX, true), Err(OffsetError::Stopped)));
}

/// The wall goes out and the last run of the roof up. Where that uses up the run before it, the level one meets the
/// last one; and where the wall runs out past the end of the bar, nothing of it stands beside the next wall. The back of
/// the run used up, or of the one beside, stood there without a word.
#[test]
fn a_wall_and_the_last_run_of_a_roof_go_out_together() {
    let long = 1.01_f64.sqrt();
    for (roof, out, up, pocket) in [
        (LESS, 1.0, 1.0, false),
        (LESS, 1.0, 1.0, true),
        (LESS, 1.5, 1.5, false),
        (LESS, 0.5, 2.0, true),
        (LESS_UP, 2.0, 2.0, false),
    ] {
        let given = body((pocket, -15.0, 0.12, roof, 0.0), Way::PlanFirst);
        let by = |d: f64| Length::from_mm(if pocket { -d } else { d });
        let less = roof == LESS;
        let (tilt, foot) = if less { (-0.1, 8.9) } else { (0.1, 11.1) };
        let normal = Vec3::new(-tilt / long, 0.0, 1.0 / long);
        let last = face(&given, pocket, normal, foot / long);
        let wall = face(&given, pocket, Vec3::Y, 8.0);
        let mut asks = vec![(wall, by(out)), (last, by(up))];
        let end = |x: f64| foot + tilt * x + long * up;
        let edge = |x: f64| (8.0 + out).min(8.0 - 0.12 * x);
        let (size, right) = if less {
            let meet = (end(0.0) - 10.0) / 0.1;
            bar(&[meet], -out / 0.12, |x| end(x).min(10.0), edge)
        } else {
            // The level run goes up too, the one between stays.
            asks.push((face(&given, pocket, Vec3::Z, 10.0), by(out)));
            let middle = |x: f64| 10.8 + 0.4 * x;
            let folds = [3.0, (end(0.0) - 10.8) / 0.3];
            let (size, mut right) = bar(
                &folds,
                0.0,
                |x| if x < 3.0 { 12.0 } else { end(x).min(middle(x)) },
                edge,
            );
            // The two walls have no corner left between them.
            right.retain(|p| p.x != 0.0);
            (size, right)
        };
        let want = if pocket { 70000.0 - size } else { size };
        for _ in 0..2 {
            asks.reverse();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (size, corners) = offset(&given, &asks, proofs).expect("it is refused");
                assert!(
                    (size - want).abs() < 2e-6,
                    "{roof:?} {out}: {size} for {want}"
                );
                at_their_places(&corners, &right);
            }
        }
    }
}

/// A step up in the roof, and its upper tread goes down past the lower one as the wall comes in past the corner. The
/// riser comes back turned over and is meant to: the roof is level at 10 up to x = 1, comes back down to 6.2 and is
/// level from there.
#[test]
fn a_riser_comes_back_turned_over_as_the_wall_moves_too() {
    const STEP: Folds = &[(1.0, 3.0), (2.0, 0.0)];
    let given = body((true, -15.0, 0.12, STEP, 0.0), Way::PlanFirst);
    let wall = (face(&given, true, Vec3::Y, 8.0), Length::from_mm(1.7));
    let tread = (face(&given, true, Vec3::Z, 13.0), Length::from_mm(6.8));
    let section = 25.0 * 6.2 + 3.8 * (15.0 + 1.0 - 3.8 / 6.0);
    let want = 70000.0 - 6.3 * section;
    for asks in [[wall, tread], [tread, wall]] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (size, _) = offset(&given, &asks, proofs).expect("it is refused");
            assert!((size - want).abs() < 2e-6, "{size} for {want}");
        }
    }
}

/// #3961. The level run goes up by 1 and the falling one down by 1: they meet the rising one 0.04 before the corner of
/// the two walls. No fin of the falling one stands out past the wall there.
#[test]
fn two_runs_of_a_roof_that_go_opposite_ways_leave_no_fin() {
    let long = 1.04_f64.sqrt();
    let v = Vec3::new;
    // Where the level run, now at z = 11, comes to the falling one, z = 10 - 0.2 x - long; and that one to the rising
    // one, z = 9 + 0.3 x.
    let (first, second) = (-5.0 * (1.0 + long), (1.0 - long) / 0.5);
    let roof = |x: f64| {
        if x < first {
            11.0
        } else if x < second {
            10.0 - 0.2 * x - long
        } else {
            (9.0 + 0.3 * x).min(9.9 + 0.1 * (x - 3.0))
        }
    };
    let edge = |x: f64| 8.0 - 0.12 * x.max(0.0);
    let (size, right) = bar(&[first, second, 3.0], 0.0, roof, edge);
    for pocket in [false, true] {
        let want = if pocket { 70000.0 - size } else { size };
        let by = |d: f64| Length::from_mm(if pocket { -d } else { d });
        for way in WAYS {
            let given = body((pocket, -15.0, 0.12, GUTTER, 0.0), way);
            let level = face(&given, pocket, Vec3::Z, 10.0);
            let falling = v(0.2 / long, 0.0, 1.0 / long);
            let falling = face(&given, pocket, falling, 10.0 / long);
            let mut asks = [(level, by(1.0)), (falling, by(-1.0))];
            for _ in 0..2 {
                asks.reverse();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let (size, corners) = offset(&given, &asks, proofs).expect("it is refused");
                    assert!((size - want).abs() < 2e-6, "{way:?}: {size} for {want}");
                    at_their_places(&corners, &right);
                }
            }
        }
    }
}

/// The wall and the falling run of the roof go out together by `out`. The next wall and the rising run then come to
/// their new places over what was the falling run, and nothing of their backs stays there. It did, by 0.5 without a
/// warning.
#[test]
fn a_wall_and_a_run_of_the_roof_go_out_together() {
    let long = 1.25_f64.sqrt();
    for out in [0.5, 1.5] {
        let falls = |x: f64| 8.5 - 0.5 * x + long * out;
        let roof = |x: f64| falls(x).min(10.0).max(9.5 + 0.5 * x);
        let edge = |x: f64| (8.0 + out).min(8.0 - 0.12 * x);
        let folds = [2.0 * long * out - 3.0, long * out - 1.0];
        let (size, right) = bar(&folds, -out / 0.12, roof, edge);
        for pocket in [false, true] {
            let want = if pocket { 70000.0 - size } else { size };
            let by = Length::from_mm(if pocket { -out } else { out });
            for way in WAYS {
                let given = body((pocket, -15.0, 0.12, VALLEY, 0.0), way);
                let wall = face(&given, pocket, Vec3::Y, 8.0);
                let falling = Vec3::new(0.5 / long, 0.0, 1.0 / long);
                let falling = face(&given, pocket, falling, 8.5 / long);
                for asks in [[(wall, by), (falling, by)], [(falling, by), (wall, by)]] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let (size, corners) = offset(&given, &asks, proofs).expect("it is refused");
                        assert!((size - want).abs() < 2e-6, "{way:?}: {size} for {want}");
                        at_their_places(&corners, &right);
                    }
                }
            }
        }
    }
}
