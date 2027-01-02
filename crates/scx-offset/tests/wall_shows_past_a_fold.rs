// Written for solidcorex. Apache-2.0.
//! Row PF11636: Offset Face on the wall of a pocket or bar whose roof folds, the wall next to it leaning.
//!
//! Past the fold the raw offset counts a piece at the two walls' edge wrong, and where nothing hides it the
//! body came back too small or too large with a clean check. Such a move is right or refused by name.
//!
//! Right is the integral over x of the height times the width: every face keeps its plane.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_local::{LocalError, LocalRefusal, MoveRefusal};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, PastEnd, offset_faces_with};
use scx_planar::{Region, Segment};

/// The moves here are those of a feature saved before there was a choice past an end: they keep their shape. What a new
/// move does there, `stops_at_an_end.rs` tells.
const BEFORE_D211: PastEnd = PastEnd::AsBefore;

/// Where the roof folds, and its slope from there on.
pub(crate) type Folds = &'static [(f64, f64)];
const BEFORE: Folds = &[(-1.5, 0.2)];
const BOTH: Folds = &[(-1.5, 0.2), (0.0, 0.4)];
/// Folds a thousandth and a ten-thousandth of a millimetre before the corner.
const NEAR: Folds = &[(-0.001, 0.2), (0.0, 0.4)];
const NEARER: Folds = &[(-0.0001, 0.2), (0.0, 0.4)];
/// A short ramp up, or down, and level again.
const RAMP: Folds = &[(-2.0, 0.5), (-1.0, 0.0)];
const DIP: Folds = &[(-2.0, -0.5), (-1.0, 0.0)];
/// Two folds close together: steeper up, and down and up.
const STEEPER: Folds = &[(-1.5, 0.2), (-1.49, 0.4)];
const NOTCH: Folds = &[(-1.5, -0.2), (-1.49, 0.3)];
/// The second fold at the corner of the two walls.
/// Two folds up, the second less steep: the first run of the roof lies above the last one gone on.
const LESS: Folds = &[(-2.0, 0.5), (-1.0, 0.25)];
/// Down from the corner of the two walls on, and up again.
const GUTTER: Folds = &[(0.0, -0.2), (2.0, 0.3)];
const CROWN: Folds = &[(-1.0, 0.2), (0.0, -0.2)];
const SHORT_CROWN: Folds = &[(-0.01, 0.2), (0.0, -0.2)];
const SHORT: Folds = &[(-0.01, 0.2), (0.0, 0.4)];
/// A fold at the corner of the two walls, another one before it.
const AT_CORNER: Folds = &[(-1.0, 0.2), (0.0, 0.4)];
const AT_TWO: Folds = &[(2.0, 0.2)];

/// Pocket or bar, where it starts, the next wall's fall, the roof, how far the wall y = 8 goes along y.
pub(crate) type Move = (bool, f64, f64, Folds, f64);

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

pub(crate) fn height(folds: &[(f64, f64)], x: f64) -> f64 {
    let ends = folds.iter().skip(1).map(|f| f.0).chain([f64::INFINITY]);
    let runs = folds.iter().zip(ends);
    10.0 + runs
        .map(|(&(a, slope), b)| slope * (x.min(b) - a).max(0.0))
        .sum::<f64>()
}

/// The outline swept along `way`, its first axis x.
pub(crate) fn prism(outline: &[[f64; 2]], way: Vec3, span: [f64; 2]) -> Brep {
    let pt = |i: usize| Point2::new(outline[i][0], outline[i][1]);
    let sides = (0..outline.len()).map(|i| Segment::line(pt(i), pt((i + 1) % outline.len())));
    let [from, to] = span.map(Length::from_mm);
    run(Proofs::Prove, |cx| {
        let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
        let at = Frame::new(Point3::new(0., 0., 0.), way, Vec3::X).unwrap();
        extrude(&region, &at, Span::new(from, to), cx).unwrap().body
    })
}

pub(crate) fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

/// How a bar is made: it changes the order of its faces and where their loops start.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Way {
    PlanFirst,
    SideFirst,
    /// The side view as one extrusion, the walls cut to the outline by another.
    Wedge,
}

pub(crate) fn body((pocket, from, fall, roof, _): Move, way: Way) -> Brep {
    let plan = [
        [from, 0.],
        [10., 0.],
        [10., 8. - 10. * fall],
        [0., 8.],
        [from, 8.],
    ];
    let mut side = vec![[-20., 0.], [12., 0.], [12., height(roof, 12.)]];
    side.extend(roof.iter().rev().map(|f| [f.0, height(roof, f.0)]));
    side.push([-20., height(roof, -20.)]);
    let [flat, up] = [Vec3::Z, -Vec3::Y];
    let bar = match way {
        Way::PlanFirst | Way::SideFirst => {
            let (plan, side) = (
                prism(&plan, flat, [-5., 60.]),
                prism(&side, up, [-60., 20.]),
            );
            match way {
                Way::SideFirst => both(&side, &plan, BooleanOp::Intersect),
                _ => both(&plan, &side, BooleanOp::Intersect),
            }
        }
        Way::Wedge => {
            let mut side = vec![[from, 0.], [10., 0.], [10., height(roof, 10.)]];
            side.extend(roof.iter().rev().map(|f| [f.0, height(roof, f.0)]));
            side.push([from, height(roof, from)]);
            let end = 8. - 11. * fall;
            let (deep, wedge) = if fall > 0. {
                (8., vec![[0., 8.], [11., end], [11., 9.], [0., 9.]])
            } else {
                let (a, b) = (from - 1., 20.);
                (15., vec![[a, 8.], [0., 8.], [11., end], [11., b], [a, b]])
            };
            both(
                &prism(&side, up, [-deep, 0.]),
                &prism(&wedge, flat, [-5., 60.]),
                BooleanOp::Subtract,
            )
        }
    };
    if !pocket {
        return bar;
    }
    let block = [[-15., -10.], [20., -10.], [20., 40.], [-15., 40.]];
    both(
        &prism(&block, Vec3::Z, [-10., 30.]),
        &bar,
        BooleanOp::Subtract,
    )
}

/// The volume after the move, by Simpson's rule: exact on each run, where height and width are linear.
pub(crate) fn by_hand((pocket, from, fall, roof, by): Move) -> f64 {
    let mut at = vec![from, 0.0, 10.0, -by / fall];
    at.extend(roof.iter().map(|f| f.0));
    at.retain(|x| (from..=10.0).contains(x));
    at.sort_by(f64::total_cmp);
    let across = |x: f64| {
        let (wall, next) = (8.0 + by, 8.0 - fall * x);
        height(roof, x)
            * if fall > 0.0 {
                wall.min(next)
            } else {
                wall.max(next)
            }
    };
    let run = |w: &[f64]| {
        let middle = across(0.5 * (w[0] + w[1]));
        (w[1] - w[0]) / 6.0 * (across(w[0]) + 4.0 * middle + across(w[1]))
    };
    let bar = at.windows(2).map(run).sum::<f64>();
    if pocket {
        35.0 * 50.0 * 40.0 - bar
    } else {
        bar
    }
}

/// The volume after the move, `None` where it is refused as a change of the faces, the same whichever way the
/// body is made. It stands at `at` in x, y and z.
#[track_caller]
fn moved(it: Move, at: f64) -> Option<f64> {
    let ways = [Way::PlanFirst, Way::SideFirst, Way::Wedge];
    let made = ways.map(|way| moved_from(&body(it, way), it, at, 0.0));
    let same = |b: Option<f64>| match (made[0], b) {
        (Some(a), Some(b)) => (a - b).abs() < 1e-4,
        (a, b) => a.is_none() && b.is_none(),
    };
    assert!(made.into_iter().all(same), "{it:?}: {made:?}");
    made[0]
}

/// The same of one body. Where `end` is not 0 the end wall goes along x by it in the same move.
#[track_caller]
fn moved_from(body: &Brep, it: Move, at: f64, end: f64) -> Option<f64> {
    told_from(body, it, at, end).map(|told| told.0)
}

/// The same, and whether a face is said to run on past an end.
#[track_caller]
fn told_from(body: &Brep, it: Move, at: f64, end: f64) -> Option<(f64, bool)> {
    let doc = Document::default();
    let mut draft = body.clone().edit();
    let there = Affine::translation(Vec3::new(at, at, at));
    draft.transform(&there, &doc).unwrap();
    let given = draft.finish(&doc).unwrap().0;
    let into = if it.0 { -1.0 } else { 1.0 };
    let wall = |out: Vec3, stands: Vec3| {
        let mut walls = given.faces().filter(|f| {
            f.outward_flat().is_some_and(|(p, n)| {
                let off = p.to_vec() - stands - Vec3::new(at, at, at);
                (n - out * into).length() < 1e-9 && off.dot(out).abs() < 1e-9
            })
        });
        let wall = walls.next().unwrap().id();
        assert!(walls.next().is_none());
        wall
    };
    let by = |d: f64| Length::from_mm(d * into);
    let mut asks = vec![(wall(Vec3::Y, Vec3::Y * 8.0), by(it.4))];
    if end != 0.0 {
        asks.push((wall(-Vec3::X, Vec3::X * it.1), by(-end)));
    }
    let made = [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let made = run(proofs, |cx| {
            offset_faces_with(&given, &asks, Join::Extend, BEFORE_D211, cx)
        });
        let made = match made {
            Ok(made) => made,
            Err(
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                | OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                    MoveRefusal::PassesEnd { .. },
                ))),
            ) => {
                return None;
            }
            Err(e) => panic!("{it:?}: {e:?}"),
        };
        let to = RelAccuracy::new(1e-12).unwrap();
        let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
        let size = volume(&made.body, to, scratch, budget, &Stop::new());
        let on = |w: &Warning| matches!(w.kind, WarningKind::EndRunsOn { .. });
        Some((size.unwrap().value, made.report.warnings.iter().any(on)))
    });
    assert_eq!(made[0].is_some(), made[1].is_some(), "{it:?}");
    made[1]
}

/// Moves that came back wrong and unsaid, by up to 44 mm3.
const SHOWN: [Move; 15] = [
    (false, -12.0, -0.12, BEFORE, -2.5),
    (true, -12.0, 0.12, BOTH, 0.3),
    (true, -12.0, 0.12, BOTH, 1.0),
    (true, -12.0, 0.12, BOTH, 2.5),
    (true, -12.0, 0.12, BOTH, 5.0),
    (true, -12.0, 0.12, BEFORE, 2.5),
    (true, -12.0, 0.12, BEFORE, 5.0),
    (true, -12.0, 0.3, BOTH, 1.0),
    (true, -12.0, 0.3, BOTH, 2.5),
    (true, -12.0, 0.3, BOTH, 5.0),
    (true, -12.0, 0.3, BEFORE, 5.0),
    (true, -15.0, 0.12, BOTH, 0.3),
    (true, -15.0, 0.12, BOTH, 1.0),
    (true, -15.0, 0.3, BOTH, 1.0),
    (true, -15.0, 0.3, BOTH, 2.5),
];

#[track_caller]
fn right_or_refused(it: Move, at: f64, off: f64) {
    if let Some(got) = moved(it, at) {
        let want = by_hand(it);
        assert!((got - want).abs() < off, "{it:?}: {got} for {want}");
    }
}

#[track_caller]
fn right(it: Move, at: f64, off: f64) {
    assert!(moved(it, at).is_some(), "{it:?} is refused");
    right_or_refused(it, at, off);
}

/// The edge that turns gives way to the one of the two faces that ended it (row PF12210).
#[test]
fn a_wall_past_the_fold_where_a_piece_would_show_is_right() {
    for it in SHOWN {
        right(it, 0.0, 1e-6);
    }
}

#[test]
fn a_wall_goes_past_the_fold_a_hundred_metres_out() {
    for (fall, by) in [(0.12, 1.0), (0.3, 2.5)] {
        right((true, -12.0, fall, BOTH, by), 100_000.0, 1e-4);
    }
}

#[test]
fn a_wall_goes_past_two_folds_close_together() {
    for by in [0.3, 2.5] {
        right((true, -12.0, 0.3, NEAR, by), 0.0, 1e-6);
        // Here two corners lie nearly together.
        right_or_refused((true, -12.0, 0.3, NEARER, by), 0.0, 1e-6);
    }
}

/// Short of the fold, and past one where the piece is hidden.
#[test]
fn a_wall_with_no_piece_that_shows_moves() {
    let short = [
        (true, -12.0, 0.3, BEFORE, 0.3),
        (true, -15.0, 0.3, BOTH, 0.1),
    ];
    let hidden = [
        (false, -15.0, 0.3, AT_TWO, -1.0),
        (false, -15.0, 0.3, AT_TWO, -2.5),
    ];
    for it in short.into_iter().chain(hidden) {
        let (got, want) = (moved(it, 0.0).unwrap(), by_hand(it));
        assert!((got - want).abs() < 1e-6, "{it:?}: {got} for {want}");
    }
}

/// The edge turns back past the ramp's other end too. Its piece, taken with the ramp's plane alone, reaches
/// under the level roof, where the ramp is not: nothing is wrong there, and the move is made.
#[test]
fn a_wall_moves_past_a_short_ramp() {
    for pocket in [false, true] {
        for by in [0.15, 0.4, 0.9] {
            for at in [0.0, 100.0] {
                let it = (pocket, -12.0, 0.25, RAMP, by);
                let (got, want) = (moved(it, at).unwrap(), by_hand(it));
                assert!((got - want).abs() < 1e-6, "{it:?}: {got} for {want}");
            }
        }
    }
}

/// The other way round the piece at the same edge shows.
#[test]
fn a_wall_moves_past_a_short_dip() {
    for pocket in [false, true] {
        right((pocket, -12.0, 0.25, DIP, 0.9), 0.0, 1e-6);
    }
}

/// Past the second of two close folds the first run of the roof takes over from the short one between them.
#[test]
fn a_wall_moves_past_two_close_folds() {
    for pocket in [false, true] {
        for (fall, by) in [
            (0.12, 1.0),
            (0.12, 2.5),
            (0.3, 1.0),
            (-0.12, -1.0),
            (-0.3, -1.0),
        ] {
            for roof in [STEEPER, NOTCH] {
                right((pocket, -12.0, fall, roof, by), 0.0, 1e-6);
            }
        }
    }
}

/// The second fold runs into the corner of the two walls, which parts as the wall moves.
#[test]
fn a_wall_past_a_fold_at_its_corner_is_right_or_refused() {
    for pocket in [false, true] {
        for (fall, by) in [
            (0.12, 0.3),
            (0.12, 5.0),
            (0.3, 1.0),
            (-0.12, -0.3),
            (-0.3, -1.0),
        ] {
            for roof in [BOTH, CROWN, SHORT_CROWN, SHORT] {
                right_or_refused((pocket, -12.0, fall, roof, by), 0.0, 1e-6);
            }
        }
    }
}

/// Whichever way the pocket's tool is made: it came back 1.58 mm3 too small.
#[test]
fn a_pockets_wall_goes_past_a_fold_at_its_corner() {
    for pocket in [false, true] {
        for by in [0.3, 1.0] {
            right((pocket, -12.0, 0.12, AT_CORNER, by), 0.0, 1e-6);
        }
    }
}

/// What is wrong past the second fold lies over the last run of the roof gone on, not under it.
#[test]
fn a_wall_goes_past_a_roof_that_levels_off() {
    for pocket in [false, true] {
        for (fall, by) in [(0.25, 0.9), (-0.25, -2.4)] {
            right((pocket, -12.0, fall, LESS, by), 0.0, 1e-6);
        }
    }
}

/// One wall out and another in: there the body as given says nothing of what may be there.
#[test]
fn a_wall_moves_past_a_short_ramp_as_the_end_wall_moves_in() {
    for pocket in [false, true] {
        for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
            for roof in [RAMP, DIP, LESS] {
                let it = (pocket, -12.0, 0.25, roof, 0.9);
                let want = by_hand((pocket, -11.5, 0.25, roof, 0.9));
                let got = moved_from(&body(it, way), it, 0.0, 0.5);
                let right = got.is_some_and(|got| (got - want).abs() < 1e-6);
                assert!(right, "{it:?}, {way:?}: {got:?} for {want}");
            }
        }
    }
}

/// The wall moves in along the next one, past the fold at 2: the edge that turns is the next wall's with the
/// roof, and a wedge of roof was left standing over the bar, of up to 112 mm3.
#[test]
fn a_wall_moves_in_past_a_fold_beside_the_next_wall() {
    for pocket in [false, true] {
        for by in [-7.9, -7.0, -6.5, -6.0, -2.0, -1.0, -0.2, -0.1, 0.3] {
            let it = (pocket, -15.0, 0.12, GUTTER, by);
            let (got, want) = (moved(it, 0.0).unwrap(), by_hand(it));
            assert!((got - want).abs() < 1e-6, "{it:?}: {got} for {want}");
        }
    }
}

/// The same where the next wall leans out and the wall moves out.
#[test]
fn a_wall_moves_out_past_a_fold_beside_the_next_wall() {
    const UP: Folds = &[(1.0, 1.2), (2.0, 0.0)];
    const HAIR: Folds = &[(0.0, -0.2), (0.003, 0.3)];
    for pocket in [false, true] {
        for (fall, roof, by) in [(-0.25, UP, 0.675), (-0.3, HAIR, 2.5)] {
            right((pocket, -12.0, fall, roof, by), 0.0, 1e-6);
        }
    }
}

/// What is left past the fold is as thick as the wall's way less the next wall's fall up to there. Thinner
/// than the resolution it is no piece of the body; thicker, the edge there gives way to the next.
#[test]
fn a_piece_thinner_than_the_resolution_refuses_no_move() {
    const LATE: Folds = &[(0.0, -0.2), (4.0, 0.5)];
    const SOON: Folds = &[(0.0, -0.2), (1.0, 0.3)];
    for pocket in [false, true] {
        // Side view first, walls that lean so little are refused for another reason.
        for (fall, by) in [(1e-6, -1.2e-5), (2e-6, -1.2e-5), (2e-6, -1.6e-5)] {
            let it = (pocket, -15.0, fall, LATE, by);
            let got = moved_from(&body(it, Way::PlanFirst), it, 0.0, 0.0).unwrap();
            let want = by_hand(it);
            assert!((got - want).abs() < 1e-4, "{it:?}: {got} for {want}");
        }
        for by in [-2e-5, -3e-5, -4e-5] {
            right((pocket, -15.0, 5e-6, SOON, by), 0.0, 1e-6);
        }
    }
}

/// A dip and a ramp a few hundredths of a micron high, from -2 to -1. The wall passes both ends: over the dip
/// a strip of it would be left, `h` high, and the bar 2.165 `h` too heavy.
#[test]
fn a_wall_past_a_dip_as_shallow_as_the_resolution_is_right_or_refused() {
    for h in [1.1e-5, 2e-5, 3.9e-5, 8.1e-5] {
        for (h, pocket) in [(h, false), (-h, false), (h, true), (-h, true)] {
            let roof: Folds = Box::leak(Box::new([(-2.0, -h), (-1.0, 0.0)]));
            // Out along a wall that leans in, and in along one that leans out.
            for (fall, by) in [(0.12, 0.9), (-0.12, -0.9)] {
                let it = (pocket, -15.0, fall, roof, by);
                right_or_refused(it, 0.0, 2e-6);
                assert!(by < 0.0 || moved(it, 0.0).is_some(), "{h}");
            }
        }
    }
}

/// A bar 25 x 8 x 10 whose roof falls by 0.2 from the corner of its walls and rises by 0.3 from x = 2 on. The next
/// wall leans by 0.12, so the moved one comes to that fold at 0.24: short of it, at it, past it, and far past it, where
/// a bar 1.5 wide is left under the whole roof.
#[test]
fn a_wall_goes_in_up_to_a_fold_and_past_it() {
    let far = (false, -15.0, 0.12, FALLS_AND_RISES, -6.5);
    assert!((by_hand(far) - 384.0).abs() < 1e-9);
    for pocket in [false, true] {
        for by in [-0.2, -0.24, -0.3, -6.5] {
            right((pocket, -15.0, 0.12, FALLS_AND_RISES, by), 0.0, 1e-6);
        }
    }
}

const FALLS_AND_RISES: Folds = &[(0.0, -0.2), (2.0, 0.3)];

/// The wall trims the whole roof, also what rises again behind the fold (D201). Under that part a lip would
/// stay, bounded by the falling slope run on. It goes, with the fold on either side of the corner; in the
/// pocket past a move of 2.4 too, where the corner of the walls leaves the block. A fold two hundred-thousandths of a
/// millimetre short of the corner is refused: two corners lie nearly together there.
#[test]
fn a_wall_that_goes_in_under_a_roof_that_rises_again_leaves_no_lip() {
    for x in [-0.1, -0.001, -2e-5, 2e-5, 1e-4, 0.001, 0.1] {
        let roof: Folds = Box::leak(Box::new([(x, -0.2), (2.0, 0.3)]));
        for pocket in [false, true] {
            for by in [-1.3, -2.0, -2.3, -2.41, -6.0, -6.5, -7.9] {
                let it = (pocket, -15.0, 0.12, roof, by);
                if x == 2e-5 {
                    assert!(moved(it, 0.0).is_none(), "{it:?}");
                } else {
                    right(it, 0.0, 1e-6);
                }
            }
            for by in [-0.2, 0.3] {
                let it = (pocket, -15.0, 0.12, roof, by);
                let (got, want) = (moved(it, 0.0).unwrap(), by_hand(it));
                assert!((got - want).abs() < 1e-6, "{it:?}: {got} for {want}");
            }
        }
    }
}

/// The wall goes in past all of the next wall, whose corner with it leaves the block at the side from 2.4 on, or
/// past a roof so steep that its plane run on leaves the block at the top. Behind both faces the wall's plane
/// came out of the block again and bounded a piece of stock out there, of 540 mm3 at 6 and 700 at 6.5.
#[test]
fn a_wall_that_goes_in_past_the_next_one_builds_nothing_outside_the_block() {
    const STEEP: Folds = &[(2e-5, -3.0), (2.0, 0.5)];
    const LATER: Folds = &[(0.1, -3.0), (2.0, 0.5)];
    const LEVEL: Folds = &[(2e-5, -3.0), (2.0, 0.0)];
    const HIGH: Folds = &[(-0.5, 6.0), (2.0, 1.0)];
    for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
        for roof in [STEEP, LATER, LEVEL] {
            for by in [-1.0, -2.0, -2.3, -2.6, -6.0, -6.5] {
                let it = (true, -15.0, 0.12, roof, by);
                let (got, want) = (moved_from(&body(it, way), it, 0.0, 0.0), by_hand(it));
                let right = got.map(|got| (got - want).abs() < 1e-6);
                // With the fold two zones from the corner it may be refused past the block's side.
                let may = roof[0].0 < 1e-4 && by < -2.4;
                assert!(
                    right == Some(true) || may && right.is_none(),
                    "{way:?} {it:?}: {got:?} for {want}"
                );
            }
        }
        for by in [-1.0_f64, -2.6, -6.5] {
            let it = (true, -15.0, 0.12, HIGH, by);
            // From x = 7 on that roof lies over the block's top, at 30.
            let over = |x: f64| (x - 7.0) * (8.0 + by).min(8.0 - 0.12 * x);
            let part =
                |a: f64, b: f64| (b - a) / 6.0 * (4.0 * over(0.5 * (a + b)) + over(a) + over(b));
            let bend = (-by / 0.12_f64).min(10.0);
            let out = part(7.0, bend) + part(bend, 10.0);
            let (got, want) = (moved_from(&body(it, way), it, 0.0, 0.0), by_hand(it) + out);
            assert!(
                got.is_some_and(|got| (got - want).abs() < 1e-6),
                "{way:?} {it:?}: {got:?} for {want}"
            );
        }
    }
}

/// The wall goes out over a step down in the roof, 7.6 deep, along a wall that leans out: the level roof runs on
/// over it (D188), and that is said, whichever way the body is made.
#[test]
fn a_wall_that_goes_out_over_a_step_runs_on_and_says_so() {
    const STEP: Folds = &[(0.1, -4.0), (2.0, 0.5)];
    // The lip over x from 0.1 on is 0.5 - 0.12 x wide and as high as the roof has come down.
    let lip = |x: f64| (0.5 - 0.12 * x) * (10.0 - height(STEP, x));
    let part = |a: f64, b: f64| (b - a) / 6.0 * (lip(a) + 4.0 * lip(0.5 * (a + b)) + lip(b));
    let lip = part(0.1, 2.0) + part(2.0, 0.5 / 0.12);
    for pocket in [false, true] {
        for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
            let it = (pocket, -15.0, -0.12, STEP, 0.5);
            let (got, said) = told_from(&body(it, way), it, 0.0, 0.0).unwrap();
            let want = by_hand(it) + if pocket { -lip } else { lip };
            assert!(
                (got - want).abs() < 1e-6 && said,
                "{way:?} {it:?}: {got} for {want}, {said}"
            );
        }
    }
}

/// The wall goes out past all of the next wall, 25 mm on for a wall that ends at 10, under a roof that rises
/// past its fold. The wall ran on there to the back of the next one, a fin of 480 mm3, without a warning.
#[test]
fn a_wall_that_goes_out_past_all_of_the_next_one_leaves_no_fin() {
    const RISES: Folds = &[(-0.5, 1.5), (2.0, 1.0)];
    for pocket in [false, true] {
        for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
            for by in [1.0, 1.5, 3.0] {
                let it = (pocket, -15.0, -0.12, RISES, by);
                let (got, want) = (moved_from(&body(it, way), it, 0.0, 0.0), by_hand(it));
                assert!(
                    got.is_some_and(|got| (got - want).abs() < 1e-6),
                    "{way:?} {it:?}: {got:?} for {want}"
                );
            }
        }
    }
}

/// `body` less the outline from `span[0]` to `span[1]` high.
fn less(body: &Brep, outline: &[[f64; 2]], span: [f64; 2]) -> Brep {
    both(body, &prism(outline, Vec3::Z, span), BooleanOp::Subtract)
}

/// A second cavity above the pocket, one side of it on the plane of the pocket's next wall. It has no part in
/// the move, on that plane or .01 off it: no fin is left, as without it.
#[test]
fn a_cavity_on_the_next_walls_plane_lets_no_fin_through() {
    const RISES: Folds = &[(-0.5, 1.5), (2.0, 1.0)];
    for [a, b] in [[-11.0, -8.0], [7.0, 10.0]] {
        for off in [0.0, 0.01] {
            let high = |x: f64| 8.0 + 0.12 * x + off;
            let outline = [[a, 4.0], [b, 4.0], [b, high(b)], [a, high(a)]];
            let size = 3.0 * (b - a) * (0.5 * (high(a) + high(b)) - 4.0);
            for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
                for by in [1.0, 1.5, 3.0] {
                    let it = (true, -15.0, -0.12, RISES, by);
                    let given = less(&body(it, way), &outline, [23.0, 26.0]);
                    let got = moved_from(&given, it, 0.0, 0.0);
                    let (got, want) = (got.unwrap(), by_hand(it) - size);
                    assert!(
                        (got - want).abs() < 1e-6,
                        "{way:?} {a} {off}: {got} for {want}"
                    );
                }
            }
        }
    }
}

/// Two bays in one block, their roofs and their next walls each on one plane. The wall of the first one moves:
/// the second one, which starts at 12, stays as it is. Moved in by 2 the wall ran on to 16.7 and left 12.6 mm3 of
/// stock standing in that bay.
#[test]
fn a_bay_on_the_same_planes_as_the_one_moved_stays_as_it_is() {
    const RISES: Folds = &[(-0.5, 1.5), (2.0, 1.0)];
    const STEEP: Folds = &[(2e-5, -3.0), (2.0, 0.5)];
    const LATER: Folds = &[(0.1, -3.0), (2.0, 0.5)];
    let moves = [
        (-0.12, RISES, 0.5),
        (-0.12, RISES, 1.0),
        (0.12, STEEP, -1.0),
        (0.12, STEEP, -1.4),
        (-0.12, RISES, 1.5),
        (-0.12, RISES, 3.0),
        (0.12, STEEP, -2.0),
        (0.12, STEEP, -6.0),
        (0.12, STEEP, -6.5),
        (0.12, LATER, -1.4),
        (0.12, LATER, -2.0),
        (0.12, LATER, -6.0),
        (0.12, LATER, -6.5),
    ];
    for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
        for (fall, roof, by) in moves {
            let it = (true, -15.0, fall, roof, by);
            let (a, b) = (12.0, 18.0);
            let next = |x: f64| 8.0 - fall * x;
            let plan = [[a, 3.0], [b, 3.0], [b, next(b)], [a, next(a)]];
            let side = [
                [a, 0.0],
                [b, 0.0],
                [b, height(roof, b)],
                [a, height(roof, a)],
            ];
            let bay = both(
                &prism(&plan, Vec3::Z, [-5.0, 60.0]),
                &prism(&side, -Vec3::Y, [-60.0, 20.0]),
                BooleanOp::Intersect,
            );
            let area = |x: f64| (next(x) - 3.0) * height(roof, x);
            let size = (b - a) / 6.0 * (area(a) + 4.0 * area(0.5 * (a + b)) + area(b));
            let given = both(&body(it, way), &bay, BooleanOp::Subtract);
            let got = moved_from(&given, it, 0.0, 0.0);
            let want = by_hand(it) - size;
            let right = got.map(|got| (got - want).abs() < 1e-6);
            // The fold two zones from the corner of the walls.
            let may = roof[0].0.abs() < 1e-4 && by < -1.4;
            assert!(
                right == Some(true) || may && right.is_none(),
                "{way:?} {it:?}: {got:?} for {want}"
            );
        }
    }
}

/// Beside the edges that close, features that have no part in it: a cavity with one side on the next wall's plane, a
/// block of its own, and a second bar, whose edges do not close. The move is right as without them.
#[test]
fn a_wall_goes_past_the_folds_beside_what_does_not_move() {
    for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
        for by in [-0.3, -1.0, -6.5] {
            let it = (true, -15.0, 0.12, FALLS_AND_RISES, by);
            let outline = [[-11., 4.], [-8., 4.], [-8., 8.96], [-11., 9.32]];
            let given = less(&body(it, way), &outline, [20.0, 23.0]);
            let got = moved_from(&given, it, 0.0, 0.0).unwrap();
            assert!((got - by_hand(it) + 46.26).abs() < 1e-6, "{it:?}: {got}");
            let it = (false, -15.0, 0.12, FALLS_AND_RISES, by);
            let apart = prism(&[[-3., 20.], [4., 20.], [4., 25.]], Vec3::Z, [2.0, 8.0]);
            let given = both(&body(it, way), &apart, BooleanOp::Union);
            let got = moved_from(&given, it, 0.0, 0.0).unwrap();
            assert!((got - by_hand(it) - 105.0).abs() < 1e-6, "{it:?}: {got}");
        }
    }
}

/// The roof rises to x = 2, falls to 3 and rises again. The falling run goes up and closes where the first and the third
/// meet, at x = 8, as the wall comes to that place: two edges that close at one corner, at the same part of the
/// move or one a little before the other.
#[test]
fn two_edges_close_at_one_corner_in_either_order() {
    const RIDGE: Folds = &[(0.0, 0.3), (2.0, -0.2), (3.0, 0.4)];
    for pocket in [false, true] {
        let into = if pocket { -1.0 } else { 1.0 };
        for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
            let given = body((pocket, -15.0, 0.12, RIDGE, 0.0), way);
            let find = |out: Vec3, stands: Vec3| {
                let mut on = given.faces().filter(|f| {
                    f.outward_flat().is_some_and(|(p, n)| {
                        let off = (p.to_vec() - stands).dot(out);
                        (n - out * into).length() < 1e-9 && off.abs() < 1e-9
                    })
                });
                on.next().unwrap().id()
            };
            let long = 1.04_f64.sqrt();
            let up = Vec3::new(0.2, 0.0, 1.0) / long;
            let wall = find(Vec3::Y, Vec3::Y * 8.0);
            let run = find(up, Vec3::new(2.0, 0.0, 10.6));
            // At .6 of the move, and the run a part `late` of that later or sooner.
            for late in [0.0, 1e-12, -1e-12, 1e-6, -1e-6, 1e-3, -1e-3] {
                let lift = 3.0 / 0.6 * (1.0 - late);
                let by = |d: f64| Length::from_mm(d * into);
                let mut asks = [(wall, by(-0.96 / 0.6)), (run, by(lift / long))];
                // The first run up to 8, the third from there on.
                let it = (
                    pocket,
                    -15.0,
                    0.12,
                    &[(0.0, 0.3), (8.0, 0.4)][..],
                    -0.96 / 0.6,
                );
                for _ in 0..2 {
                    asks.reverse();
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let made = run_offset(&given, &asks, proofs);
                        assert!(
                            (made - by_hand(it)).abs() < 1e-6,
                            "{way:?} {it:?} {late}: {made}"
                        );
                    }
                }
            }
        }
    }
}

/// A roof falls and rises again. Its rising run goes up, and the wall out with it or not: the falling run gets shorter,
/// closes, and from there on the rising one ends at the level roof before it (issue #3381).
#[test]
fn a_rising_run_goes_up_past_the_falling_one() {
    // The roof, how far its rising run goes and the wall, both square to themselves.
    const LONG: Folds = &[(-1.5, -0.2), (1.0, 0.3), (4.0, -0.1)];
    const SHORT: Folds = &[(2.0, -0.3), (3.5, 0.4), (8.0, 0.1)];
    let steep = f64::sqrt(1.09);
    let moves = [
        (LONG, 1.0, 1.0),
        (LONG, 1.19, 1.19),
        (LONG, 1.21, 1.21),
        (LONG, 1.5, 1.5),
        (LONG, 1.7, 1.7),
        (LONG, 3.0, 3.0),
        (LONG, 4.4, 4.4),
        (LONG, 20.0 / steep, 4.4),
        (SHORT, 0.9, 0.9),
        (SHORT, 1.0, 1.0),
        (SHORT, 1.3, 0.4),
        (SHORT, 2.2, 1.1),
    ];
    for (roof, up, out) in moves {
        let [(a, falls), (b, rises), (c, last)] = *roof else {
            panic!()
        };
        let lift = up * f64::sqrt(1.0 + rises * rises);
        // Where the risen run meets the falling one, the level one and the last.
        let falling = b - lift / (rises - falls);
        let level = b - (lift + height(roof, b) - 10.0) / rises;
        let end = c - lift / (rises - last);
        let after = if falling > a {
            vec![(a, falls), (falling, rises), (end, last)]
        } else {
            vec![(level, rises), (end, last)]
        };
        for pocket in [true, false] {
            let into = if pocket { -1.0 } else { 1.0 };
            // From 1.8 on the wall, an end of the bar, is used up on its way out: with a second face in the move
            // that is refused, as before.
            let used_up = !pocket && out > 1.8;
            // Made face by face as they close, and one of those steps is refused: not built yet, but no lump is left.
            let in_steps = up > 19.0;
            let want = by_hand((pocket, -15.0, 0.12, after.clone().leak(), out));
            for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
                let given = body((pocket, -15.0, 0.12, roof, 0.0), way);
                let find = |look: Vec3, stands: Vec3| {
                    let mut on = given.faces().filter(|f| {
                        f.outward_flat().is_some_and(|(p, n)| {
                            let off = (p.to_vec() - stands).dot(look);
                            (n - look * into).length() < 1e-9 && off.abs() < 1e-9
                        })
                    });
                    on.next().unwrap().id()
                };
                let look = Vec3::new(-rises, 0.0, 1.0) / f64::sqrt(1.0 + rises * rises);
                let rising = find(look, Vec3::new(b, 0.0, height(roof, b)));
                let by = |d: f64| Length::from_mm(d * into);
                let wall = find(Vec3::Y, Vec3::Y * 8.0);
                let mut asks = [(wall, by(out)), (rising, by(up))];
                for _ in 0..2 {
                    asks.reverse();
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        if used_up || in_steps {
                            let made = run(proofs, |cx| {
                                offset_faces_with(&given, &asks, Join::Extend, BEFORE_D211, cx)
                            });
                            assert!(
                                matches!(&made, Err(OffsetError::Unsupported(
                                    OffsetUnsupported::TopologyChanges { faces, .. }
                                )) if in_steps || *faces == [wall]),
                                "{way:?} {roof:?} up {up} out {out}"
                            );
                            continue;
                        }
                        let made = run_offset(&given, &asks, proofs);
                        assert!(
                            (made - want).abs() < 1e-6,
                            "{way:?} pocket {pocket} {roof:?} up {up} out {out}: {made} for {want}"
                        );
                    }
                }
            }
        }
    }
}

fn run_offset(body: &Brep, asks: &[(scx_brep::FaceId, Length)], proofs: Proofs) -> f64 {
    let made = run(proofs, |cx| {
        offset_faces_with(body, asks, Join::Extend, BEFORE_D211, cx)
    })
    .unwrap();
    let to = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(&made.body, to, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// `given` with a slab 1 mm high on the back of the block's top: a step that has nothing to do with the pocket.
fn with_a_step(given: &Brep) -> Brep {
    let slab = [[-15., 20.], [20., 20.], [20., 40.], [-15., 40.]];
    both(given, &prism(&slab, Vec3::Z, [30., 31.]), BooleanOp::Union)
}

/// The face of `given` that looks `out` at `far` along it.
fn faces_out(given: &Brep, out: Vec3, far: f64) -> scx_brep::FaceId {
    let mut on = given.faces().filter(|f| {
        f.outward_flat().is_some_and(|(p, n)| {
            (n - out).length() < 1e-9 && (p.to_vec().dot(out) - far).abs() < 1e-9
        })
    });
    on.next().unwrap().id()
}

#[test]
fn a_step_elsewhere_sinks_in_the_same_move() {
    // The riser of a step that sinks below its neighbour comes back turned over, and is right so. What closes at the
    // pocket's roof is asked as if the step were not there.
    let shallow: Folds = &[(-0.1, -0.2), (2.0, 0.3)];
    let hollow: Folds = &[(-1.5, -0.2), (1.0, 0.3), (4.0, -0.1)];
    let steep = f64::sqrt(1.09);
    // How far the wall goes out, the rising run up and the top of the step; less than nothing is in and down.
    for (roof, out, up, top, want) in [
        (shallow, -2.0, None, -1.4, 68185.206),
        (shallow, -1.3, None, -1.4, 68006.1467),
        (shallow, -2.0, None, -0.4, 68885.206),
        (shallow, -0.2, None, -1.4, 67_771.212_614_815),
        // The pocket alone gives 67897.6373 and 67850.3887.
        (hollow, 1.5, Some(1.5), -1.4, 67_617.637_274_5),
        (hollow, 1.5, Some(1.5), -0.4, 68_317.637_274_5),
        (hollow, 3.0, Some(3.0), -1.4, 67_570.388_68),
    ] {
        for way in [Way::PlanFirst, Way::SideFirst] {
            let given = with_a_step(&body((true, -15.0, 0.12, roof, 0.0), way));
            let mut asks = vec![
                (faces_out(&given, -Vec3::Y, -8.0), Length::from_mm(-out)),
                (faces_out(&given, Vec3::Z, 31.0), Length::from_mm(top)),
            ];
            if let Some(up) = up {
                let look = Vec3::new(0.3, 0.0, -1.0) / steep;
                let far = look.dot(Vec3::new(1.0, 0.0, height(roof, 1.0)));
                asks.push((faces_out(&given, look, far), Length::from_mm(-up)));
            }
            for _ in 0..2 {
                asks.reverse();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let made = run_offset(&given, &asks, proofs);
                    assert!(
                        (made - want).abs() < 2e-4,
                        "{way:?} {roof:?} out {out} up {up:?} top {top}: {made} for {want}"
                    );
                }
            }
        }
    }
}

/// The block less the pocket under the ceiling through `roof`, corners (x, z) from its open side on, its wall `out` past
/// y = 8 and the next wall leaning by `fall`.
fn left_over(roof: &[[f64; 2]], fall: f64, out: f64) -> f64 {
    let high = |x: f64| {
        let run = roof.windows(2).find(|w| x <= w[1][0]).unwrap();
        let [[a, low], [b, end]] = [run[0], run[1]];
        low + (end - low) * (x - a) / (b - a)
    };
    let across = |x: f64| high(x) * (8.0 + out).min(8.0 - fall * x);
    let mut at: Vec<f64> = roof.iter().map(|p| p[0]).collect();
    at.extend([-out / fall].iter().filter(|x| (-15.0..10.0).contains(*x)));
    at.sort_by(f64::total_cmp);
    let run = |w: &[f64]| {
        let middle = across(0.5 * (w[0] + w[1]));
        (w[1] - w[0]) / 6.0 * (across(w[0]) + 4.0 * middle + across(w[1]))
    };
    35.0 * 50.0 * 40.0 - at.windows(2).map(run).sum::<f64>()
}

/// The run of the pocket's ceiling through (`x`, `z`) with the slope `rise`.
fn ceiling(given: &Brep, x: f64, z: f64, rise: f64) -> scx_brep::FaceId {
    let look = Vec3::new(rise, 0.0, -1.0) / f64::sqrt(1.0 + rise * rise);
    faces_out(given, look, look.dot(Vec3::new(x, 0.0, z)))
}

/// A pocket's wall goes into the stock and a level run of its ceiling comes down, in one move (issue #3613). The next
/// wall leans by 0.15, so from 2.25 on it takes the moved one's place up to the open side. A lump of stock stood there
/// then, without a word. The same in two moves, whichever goes first; and with a slab elsewhere that goes up.
#[test]
fn a_wall_goes_out_as_a_ceiling_comes_down() {
    // A step down of the ceiling by a steep ramp, and a ridge in its place.
    const STEP: Folds = &[(-2.0, -2.5), (0.0, 0.0)];
    const RIDGE: Folds = &[(-4.0, 0.5), (-1.0, -0.5), (3.0, 0.0)];
    // The roof, how far the wall goes out and its first and last run come down, and the ceiling then.
    type Part = (Folds, f64, [f64; 2], &'static [[f64; 2]]);
    let moves: [Part; 8] = [
        (
            STEP,
            1.0,
            [0.0, 1.5],
            &[[-15., 10.], [-2., 10.], [0.6, 3.5], [10., 3.5]],
        ),
        (
            STEP,
            2.5,
            [0.0, 1.5],
            &[[-15., 10.], [-2., 10.], [0.6, 3.5], [10., 3.5]],
        ),
        (
            STEP,
            4.0,
            [0.0, 1.5],
            &[[-15., 10.], [-2., 10.], [0.6, 3.5], [10., 3.5]],
        ),
        (
            STEP,
            2.5,
            [2.0, 0.0],
            &[[-15., 8.], [-1.2, 8.], [0., 5.], [10., 5.]],
        ),
        (
            STEP,
            3.4,
            [2.0, 1.5],
            &[[-15., 8.], [-1.2, 8.], [0.6, 3.5], [10., 3.5]],
        ),
        (
            RIDGE,
            2.5,
            [0.0, 1.0],
            &[[-15., 10.], [-4., 10.], [-1., 11.5], [5., 8.5], [10., 8.5]],
        ),
        (
            RIDGE,
            3.4,
            [1.0, 0.0],
            &[[-15., 9.], [-6., 9.], [-1., 11.5], [3., 9.5], [10., 9.5]],
        ),
        (
            RIDGE,
            2.5,
            [0.0, 0.0],
            &[[-15., 10.], [-4., 10.], [-1., 11.5], [3., 9.5], [10., 9.5]],
        ),
    ];
    for (roof, out, down, after) in moves {
        let want = left_over(after, 0.15, out);
        let last = height(roof, 10.0);
        for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
            let given = body((true, -15.0, 0.15, roof, 0.0), way);
            let picks = |of: &Brep, wall: bool, runs: bool| {
                let at = [(-15.0, 10.0, down[0]), (10.0, last, down[1])];
                let at = at.into_iter().filter(|r| runs && r.2 != 0.0);
                let wall = wall.then(|| (faces_out(of, -Vec3::Y, -8.0), Length::from_mm(-out)));
                let runs = at.map(|(x, z, by)| (ceiling(of, x, z, 0.0), Length::from_mm(by)));
                wall.into_iter().chain(runs).collect::<Vec<_>>()
            };
            let what = format!("{way:?} {roof:?} wall {out} ceiling {down:?}");
            let mut asks = picks(&given, true, true);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for _ in 0..2 {
                    asks.reverse();
                    let is = clean_offset(&given, &asks, proofs);
                    assert!((is - want).abs() < 1e-6, "{what}: {is} for {want}");
                }
            }
            // One after the other.
            if down == [0.0; 2] {
                continue;
            }
            for wall in [true, false] {
                let first = picks(&given, wall, !wall);
                let first = run(Proofs::Sample, |cx| {
                    offset_faces_with(&given, &first, Join::Extend, BEFORE_D211, cx)
                });
                let first = first.unwrap().body;
                let is = clean_offset(&first, &picks(&first, !wall, wall), Proofs::Sample);
                assert!((is - want).abs() < 1e-6, "{what}, in two: {is} for {want}");
            }
        }
    }
}

/// The volume of `body` offset by `asks`, clean on the full check.
fn clean_offset(body: &Brep, asks: &[(scx_brep::FaceId, Length)], proofs: Proofs) -> f64 {
    let made = run(proofs, |cx| {
        offset_faces_with(body, asks, Join::Extend, BEFORE_D211, cx)
    })
    .unwrap();
    let full = |cx: &mut Cx<'_>| scx_check::check(&made.body, cx, scx_check::Scope::Full);
    assert!(run(proofs, full).unwrap().is_clean(), "{asks:?}");
    let to = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(&made.body, to, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// A slab elsewhere that goes up as the wall goes into the stock, and its ceiling down or not: a move both ways
/// too, and the pocket comes out as without it.
#[test]
fn a_slab_elsewhere_goes_up_as_the_wall_goes_out() {
    const STEP: Folds = &[(-2.0, -2.5), (0.0, 0.0)];
    for (down, after) in [
        (0.0, [[-15., 10.], [-2., 10.], [0., 5.], [10., 5.]]),
        (1.5, [[-15., 10.], [-2., 10.], [0.6, 3.5], [10., 3.5]]),
    ] {
        for out in [1.0, 2.5] {
            // The slab is 35 by 20 by 1.
            let want = left_over(&after, 0.15, out) + 700.0 * 1.6;
            for way in [Way::PlanFirst, Way::SideFirst] {
                let given = with_a_step(&body((true, -15.0, 0.15, STEP, 0.0), way));
                let mut asks = vec![
                    (faces_out(&given, -Vec3::Y, -8.0), Length::from_mm(-out)),
                    (faces_out(&given, Vec3::Z, 31.0), Length::from_mm(0.6)),
                ];
                if down > 0.0 {
                    asks.push((ceiling(&given, 10.0, 5.0, 0.0), Length::from_mm(down)));
                }
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let is = clean_offset(&given, &asks, proofs);
                    assert!(
                        (is - want).abs() < 1e-6,
                        "{way:?} {out} {down}: {is} for {want}"
                    );
                    asks.reverse();
                }
            }
        }
    }
}

/// The upper run comes down flush with the lower one as the wall goes past all of the next wall: two faces come onto
/// one plane, and when the edges there close is not read. That is refused; a hair short of flush it is built.
#[test]
fn a_ceiling_that_comes_down_flush_as_the_wall_is_used_up_leaves_no_lump() {
    const STEP: Folds = &[(-2.0, -2.5), (0.0, 0.0)];
    for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
        let given = body((true, -15.0, 0.15, STEP, 0.0), way);
        let asks = |down: f64| {
            [
                (faces_out(&given, -Vec3::Y, -8.0), Length::from_mm(-2.5)),
                (ceiling(&given, -15.0, 10.0, 0.0), Length::from_mm(down)),
            ]
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let flush = run(proofs, |cx| {
                offset_faces_with(&given, &asks(5.0), Join::Extend, BEFORE_D211, cx)
            });
            assert!(
                matches!(
                    &flush,
                    Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{way:?}"
            );
            let is = clean_offset(&given, &asks(4.9), proofs);
            // The ramp is left from z = 5.1 down to 5.
            let want = left_over(&[[-15., 5.1], [-0.04, 5.1], [0., 5.], [10., 5.]], 0.15, 2.5);
            assert!((is - want).abs() < 1e-6, "{way:?}: {is} for {want}");
        }
    }
}

/// The wall out by 1.5 as the ceiling comes down flush by 5: right. By a thousandth more a lump of 1.9e-8 mm3 stood on
/// the untouched top of the block, up to z = 30.0167, which the volume does not show: right, or refused by name.
#[test]
fn a_ceiling_that_comes_down_flush_leaves_the_top_of_the_block_flat() {
    const STEP: Folds = &[(-2.0, -2.5), (0.0, 0.0)];
    for way in [Way::PlanFirst, Way::SideFirst, Way::Wedge] {
        let given = body((true, -15.0, 0.15, STEP, 0.0), way);
        let (wall, down) = (
            faces_out(&given, -Vec3::Y, -8.0),
            ceiling(&given, -15.0, 10.0, 0.0),
        );
        for (out, order) in [(1.5, false), (1.5, true), (1.501, false), (1.501, true)] {
            let mut asks = [(wall, Length::from_mm(-out)), (down, Length::from_mm(5.0))];
            if order {
                asks.reverse();
            }
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = run(proofs, |cx| {
                    offset_faces_with(&given, &asks, Join::Extend, BEFORE_D211, cx)
                });
                let refused = matches!(
                    &made,
                    Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { .. }
                    ))
                );
                if out > 1.5 && refused {
                    continue;
                }
                let made = made.unwrap().body;
                let top = made.vertices().map(|v| v.point().z);
                let top = top.fold(f64::NEG_INFINITY, f64::max);
                assert!((top - 30.0).abs() < 1e-9, "{way:?} {out}: {top}");
                if out == 1.5 {
                    assert_eq!(made.faces().count(), 12, "{way:?}");
                }
                let is = clean_offset(&given, &asks, proofs);
                let want = left_over(&[[-15., 5.], [10., 5.]], 0.15, out);
                assert!((is - want).abs() < 1e-6, "{way:?} {out}: {is} for {want}");
            }
        }
    }
}
