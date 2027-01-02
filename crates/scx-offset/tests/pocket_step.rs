// Written for solidcorex. Apache-2.0.
//! Offset Face on one floor of a pocket with a step in it, past the other: the high one down (#5122), or the low one up
//! (#5127). The riser stays on its plane, so the step leans the other way. Beside a wall that slants across the step the
//! low floor was read as a chamfer round a post's foot on the riser, left hanging once the riser had turned over. And
//! past the riser's upper end the high floor was taken for the face that ends the low one's move, which it never meets.
//!
//! The pocket is open at the top of a block 35 x 20 x 20. By hand is the block less the integral over x of the pocket's
//! width times its depth, every face that does not move on its own plane.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, PastEnd};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, OffsetError, direct, offset_faces_with};

use crate::wall_shows_past_a_fold::{both, prism};

/// The fourth wall, as (x, y) from the left: slanted out across the step, and straight.
const SLANTED: &[[f64; 2]] = &[[-15.0, 6.5], [-2.0, 6.5], [3.0, 8.0], [10.0, 8.0]];
const STRAIGHT: &[[f64; 2]] = &[[-15.0, 8.0], [10.0, 8.0]];
/// The floor, as (x, z).
const FLOOR: [[f64; 2]; 4] = [[-15.0, 10.0], [-0.3, 10.0], [0.0, 8.5], [10.0, 8.5]];

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `line` as it is, or mirrored in the plane x = -2.5, which leaves the pocket's ends where they are; from the left.
fn placed(line: &[[f64; 2]], mirrored: bool) -> Vec<[f64; 2]> {
    if mirrored {
        line.iter().rev().map(|p| [-5.0 - p[0], p[1]]).collect()
    } else {
        line.to_vec()
    }
}

fn pocket(wall: &[[f64; 2]], mirrored: bool) -> Brep {
    stepped(wall, &FLOOR, mirrored)
}

fn stepped(wall: &[[f64; 2]], floor: &[[f64; 2]], mirrored: bool) -> Brep {
    let mut plan = vec![[-15.0, 0.0], [10.0, 0.0]];
    plan.extend(placed(wall, mirrored).iter().rev());
    let mut section = placed(floor, mirrored);
    section.extend([[10.0, 30.0], [-15.0, 30.0]]);
    let tool = both(
        &prism(&plan, Vec3::Z, [0.0, 30.0]),
        &prism(&section, -Vec3::Y, [-30.0, 10.0]),
        BooleanOp::Intersect,
    );
    let outline = [[-20.0, -5.0], [15.0, -5.0], [15.0, 15.0], [-20.0, 15.0]];
    both(
        &prism(&outline, Vec3::Z, [0.0, 20.0]),
        &tool,
        BooleanOp::Subtract,
    )
}

/// The flat face that looks up at the height `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    let it = b.faces().find(|f| {
        f.outward_flat()
            .is_some_and(|(p, n)| (n - Vec3::Z).length() < 1e-9 && (p.z - z).abs() < 1e-9)
    });
    it.unwrap().id()
}

fn size(b: &Brep) -> f64 {
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    let to = RelAccuracy::new(1e-12).unwrap();
    volume(b, to, scratch, budget, &Stop::new()).unwrap().value
}

/// The floor at `z` moved by `by` in the pocket and in its mirror image, on plane faces and their spline copies, by the
/// face offset under `past` and, where it stops, by the direct move: the volume `want`, as many faces and corners as
/// before, and a clean full check.
#[track_caller]
fn is_right(wall: &[[f64; 2]], (z, by): (f64, f64), past: &[PastEnd], want: f64) {
    for mirrored in [false, true] {
        let given = pocket(wall, mirrored);
        let floor = level(&given, z);
        let nets = scx_bodyq::nurbs_twin(&given, &[]).unwrap().body;
        for (kind, body) in [("planes", &given), ("nets", &nets)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{by}, mirrored {mirrored}, {kind}, {proofs:?}");
                let asks = [(floor, Length::from_mm(by))];
                let mut made: Vec<Result<Brep, OffsetError>> = Vec::new();
                for &past in past {
                    made.push(
                        run(proofs, |cx| {
                            offset_faces_with(body, &asks, Join::Extend, past, cx)
                        })
                        .map(|m| m.body),
                    );
                    if past == PastEnd::Stop {
                        let up = Motion::Translate(Vec3::Z * by);
                        made.push(
                            run(proofs, |cx| direct::move_faces(body, &[floor], up, cx))
                                .map(|m| m.body),
                        );
                    }
                }
                for (i, made) in made.into_iter().enumerate() {
                    let made = made.unwrap_or_else(|e| panic!("{what}, {i}: {e}"));
                    let v = size(&made);
                    assert!((v - want).abs() < 2e-6, "{what}, {i}: {v} for {want}");
                    let count = |b: &Brep| (b.faces().count(), b.vertices().count());
                    assert_eq!(count(&made), count(body), "{what}, {i}");
                    let full = run(proofs, |cx| {
                        scx_check::check(&made, cx, scx_check::Scope::Full)
                    });
                    assert!(full.unwrap().is_clean(), "{what}, {i}");
                }
            }
        }
    }
}

/// The high floor down past the low one, beside the slanted wall and the straight one.
#[test]
fn the_high_floor_goes_down_past_the_low_one() {
    let past = [PastEnd::Stop, PastEnd::AsBefore];
    for (by, slanted, straight) in [
        (-1.4, 11_977.177_902, 11_711.992),
        (-1.6, 11_957.557_898, 11_687.992),
        (-2.0, 11_918.147_25, 11_639.8),
        (-4.0, 11_717.656_25, 11_395.0),
    ] {
        is_right(SLANTED, (10.0, by), &past, slanted);
        is_right(STRAIGHT, (10.0, by), &past, straight);
    }
}

/// The low floor up past the high one. Beside the straight wall the volume is 12000 + 8 (10.3 e + 0.1 e²) for a floor `e`
/// above the high one, and below it with `e` negative.
#[test]
fn the_low_floor_goes_up_past_the_high_one() {
    let past = [PastEnd::Stop, PastEnd::AsBefore];
    for (by, slanted) in [
        (1.0, 12_192.292_25),
        (1.4, 12_224.430_362),
        (1.6, 12_240.583_658),
        (2.0, 12_273.058_25),
        (4.0, 12_438.766_25),
    ] {
        let e: f64 = by - 1.5;
        let straight = 12_000.0 + 8.0 * (10.3 * e + 0.1 * e * e);
        is_right(SLANTED, (8.5, by), &past, slanted);
        is_right(STRAIGHT, (8.5, by), &past, straight);
    }
}

/// Both floors in one call, each as far as the other, in both orders. Spline copies of this move are refused past level, as
/// they were.
#[test]
fn both_floors_go_past_each_other() {
    for (wall, by, want) in [
        (SLANTED, 0.8, 12_099.071_162),
        (SLANTED, 1.0, 12_095.605_75),
        (SLANTED, 2.0, 12_078.271_25),
        (STRAIGHT, 0.8, 11_848.12),
        (STRAIGHT, 1.0, 11_840.6),
        (STRAIGHT, 2.0, 11_803.0),
    ] {
        for mirrored in [false, true] {
            let given = pocket(wall, mirrored);
            let to = |z: f64, by: f64| (level(&given, z), Length::from_mm(by));
            let (high, low) = (to(10.0, -by), to(8.5, by));
            for asks in [[high, low], [low, high]] {
                for past in [PastEnd::Stop, PastEnd::AsBefore] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let made = run(proofs, |cx| {
                            offset_faces_with(&given, &asks, Join::Extend, past, cx)
                        });
                        let what = format!("{by}, mirrored {mirrored}, {past:?}, {proofs:?}");
                        let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).body;
                        let v = size(&made);
                        assert!((v - want).abs() < 2e-6, "{what}: {v} for {want}");
                        let full = run(proofs, |cx| {
                            scx_check::check(&made, cx, scx_check::Scope::Full)
                        });
                        assert!(full.unwrap().is_clean(), "{what}");
                    }
                }
            }
        }
    }
}

/// To cut through to the next face is another thing than to stop, and isn't built there: it is refused by name.
#[test]
fn the_low_floor_cuts_through_to_no_face() {
    let given = pocket(STRAIGHT, false);
    let asks = [(level(&given, 8.5), Length::from_mm(2.0))];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| {
            offset_faces_with(&given, &asks, Join::Extend, PastEnd::CutThrough, cx)
        });
        let refused = matches!(
            made,
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::PastFold {
                    way: PastEnd::CutThrough,
                    ..
                }
            ))))
        );
        assert!(refused, "{proofs:?}: {:?}", made.map(|m| size(&m.body)));
    }
}

/// Telling the step's low floor from a foot is paid for: the exact grant is enough, none smaller is, and a stop is a stop.
#[test]
fn looking_at_the_turned_riser_is_paid_for() {
    let given = pocket(SLANTED, false);
    let by = Motion::Translate(Vec3::Z * -2.0);
    let floor = level(&given, 10.0);
    let made = run(Proofs::Prove, |cx| {
        scx_local::move_faces_unread(&given, &[floor], by, cx)
    })
    .unwrap();
    let read = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let made = (&made.body, &made.changes);
        let found = scx_local::hanging_foot(&given, made, (&mut budget, stop));
        (found, budget.used())
    };
    let go = Stop::new();
    let (found, used) = read(u64::MAX, &go);
    assert_eq!(found.unwrap(), None);
    assert!(used > 0 && read(used, &go).0.is_ok());
    for limit in 0..used {
        let e = read(limit, &go).0.unwrap_err();
        assert!(
            e.spent() && !matches!(e, LocalError::Stopped),
            "{limit}: {e:?}"
        );
    }
    let halt = Stop::new();
    halt.set();
    assert!(matches!(read(used, &halt), (Err(LocalError::Stopped), 0)));
}

/// A riser that leans at 45 degrees, beside a fourth wall that has a fold in it. Where the floor that goes past the other
/// takes the riser's plane beyond that fold, in the high floor as in the low one, the move is refused. Short of it, it is right.
#[test]
fn a_riser_that_comes_past_a_fold_of_the_wall_is_not_run_on() {
    let wide = [[-15.0, 10.0], [-1.5, 10.0], [0.0, 8.5], [10.0, 8.5]];
    // the riser's upper edge at x = 7 - z: the wall folds at x = -2, which is reached with the low floor at 10.5
    let folds_at_2 = stepped(SLANTED, &wide, false);
    // the wall folds at x = -1, in the riser
    let steep: &[[f64; 2]] = &[[-15.0, 5.0], [-1.0, 5.0], [3.0, 12.0], [10.0, 12.0]];
    let in_riser = stepped(steep, &wide, false);
    for (given, z, by, want) in [
        (&folds_at_2, 8.5, 1.6, Some(12_241.429_45)),
        (&folds_at_2, 8.5, 2.0, Some(12_277.806_25)),
        (&folds_at_2, 8.5, 2.1, None),
        (&folds_at_2, 8.5, 4.0, None),
        (&in_riser, 10.0, -1.4, Some(11_845.554_042)),
        (&in_riser, 10.0, -1.6, None),
        (&in_riser, 10.0, -4.0, None),
    ] {
        let asks = [(level(given, z), Length::from_mm(by))];
        let nets = scx_bodyq::nurbs_twin(given, &[]).unwrap().body;
        for (kind, body) in [("planes", given), ("nets", &nets)] {
            // (the high floor's edge goes past the fold of the wall here, which moves no spline copy: 0.14.0 refuses it too)
            if kind == "nets" && by > -1.5 && z > 9.0 {
                continue;
            }
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = run(proofs, |cx| {
                    offset_faces_with(body, &asks, Join::Extend, PastEnd::Stop, cx)
                });
                let made = made.ok().map(|m| size(&m.body));
                let right = match (made, want) {
                    (Some(v), Some(want)) => (v - want).abs() < 2e-6,
                    (None, None) => true,
                    _ => false,
                };
                assert!(
                    right,
                    "{z} by {by}, {kind}, {proofs:?}: {made:?} for {want:?}"
                );
            }
        }
    }
}

/// A post that stands on the high floor, 0.7 from the riser. The low floor going up comes to lie over the high one up to the
/// post, 5 past it, and is refused where it would touch the post or reach into it.
#[test]
fn the_low_floor_runs_on_up_to_a_post_on_the_high_one() {
    let post = prism(
        &[[-3.0, 3.0], [-1.0, 3.0], [-1.0, 5.0], [-3.0, 5.0]],
        Vec3::Z,
        [5.0, 20.0],
    );
    let given = both(&pocket(STRAIGHT, false), &post, BooleanOp::Union);
    let low = level(&given, 8.5);
    for (by, clear) in [
        (2.0, true),
        (4.0, true),
        (5.0, false),
        (5.1, false),
        (7.0, false),
    ] {
        let e: f64 = by - 1.5;
        let want = 12_000.0 + 8.0 * (10.3 * e + 0.1 * e * e) + 4.0 * 10.0;
        let asks = [(low, Length::from_mm(by))];
        let made = run(Proofs::Prove, |cx| {
            offset_faces_with(&given, &asks, Join::Extend, PastEnd::Stop, cx)
        });
        match made {
            Ok(m) => {
                let v = size(&m.body);
                assert!(clear && (v - want).abs() < 2e-6, "{by}: {v} for {want}");
            }
            Err(e) => assert!(!clear, "{by}: {e}"),
        }
    }
}
