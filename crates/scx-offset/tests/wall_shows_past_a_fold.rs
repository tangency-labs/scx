// Written for solidcorex. Apache-2.0.
//! Row PF11636: Offset Face on the wall of a pocket or bar whose roof folds, the wall next to it leaning.
//!
//! Past the fold the raw offset counts a piece at the two walls' edge wrong, and where nothing hides it the
//! body came back too small or too large with a clean check. Such a move is right or refused by name.
//!
//! Right is the integral over x of the height times the width: every face keeps its plane.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};

/// Where the roof folds, and its slope from there on.
pub(crate) type Folds = &'static [(f64, f64)];
const BEFORE: Folds = &[(-1.5, 0.2)];
const BOTH: Folds = &[(-1.5, 0.2), (0.0, 0.4)];
/// Folds a thousandth and a ten-thousandth of a millimetre before the corner.
const NEAR: Folds = &[(-0.001, 0.2), (0.0, 0.4)];
const NEARER: Folds = &[(-0.0001, 0.2), (0.0, 0.4)];
/// A short ramp down, and level again.
const DIP: Folds = &[(-2.0, -0.5), (-1.0, 0.0)];
/// Two folds close together: steeper up, and down and up.
const STEEPER: Folds = &[(-1.5, 0.2), (-1.49, 0.4)];
const NOTCH: Folds = &[(-1.5, -0.2), (-1.49, 0.3)];
/// The second fold at the corner of the two walls.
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
    let made = ways.map(|way| moved_from(&body(it, way), it, at));
    let same = |b: Option<f64>| match (made[0], b) {
        (Some(a), Some(b)) => (a - b).abs() < 1e-4,
        (a, b) => a.is_none() && b.is_none(),
    };
    assert!(made.into_iter().all(same), "{it:?}: {made:?}");
    made[0]
}

/// The wall of `given` that `it` moves.
#[track_caller]
pub(crate) fn wall_of(given: &Brep, it: Move, at: f64) -> FaceId {
    let out = if it.0 { -Vec3::Y } else { Vec3::Y };
    let mut walls = given.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(p, n)| (n - out).length() < 1e-9 && (p.y - at - 8.0).abs() < 1e-9)
    });
    let wall = walls.next().unwrap().id();
    assert!(walls.next().is_none());
    wall
}

#[track_caller]
pub(crate) fn moved_from(body: &Brep, it: Move, at: f64) -> Option<f64> {
    let doc = Document::default();
    let mut draft = body.clone().edit();
    let there = Affine::translation(Vec3::new(at, at, at));
    draft.transform(&there, &doc).unwrap();
    let given = draft.finish(&doc).unwrap().0;
    let wall = wall_of(&given, it, at);
    let by = Length::from_mm(if it.0 { -it.4 } else { it.4 });
    let made = [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let made = run(proofs, |cx| {
            offset_faces(&given, &[(wall, by)], Join::Extend, cx)
        });
        let made = match made {
            Ok(made) => made.body,
            Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) => {
                return None;
            }
            Err(e) => panic!("{it:?}: {e:?}"),
        };
        let to = RelAccuracy::new(1e-12).unwrap();
        let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
        let size = volume(&made, to, scratch, budget, &Stop::new());
        Some(size.unwrap().value)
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

#[test]
fn a_piece_that_shows_past_the_fold_is_right_or_refused() {
    for it in SHOWN {
        right_or_refused(it, 0.0, 1e-6);
    }
}

#[test]
fn a_piece_that_shows_is_seen_a_hundred_metres_out() {
    for (fall, by) in [(0.12, 1.0), (0.3, 2.5)] {
        right_or_refused((true, -12.0, fall, BOTH, by), 100_000.0, 1e-4);
    }
}

#[test]
fn a_piece_that_shows_is_seen_past_two_folds_close_together() {
    for roof in [NEAR, NEARER] {
        for by in [0.3, 2.5] {
            right_or_refused((true, -12.0, 0.3, roof, by), 0.0, 1e-6);
        }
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

#[test]
fn a_wall_past_a_short_dip_is_right_or_refused() {
    for pocket in [false, true] {
        right_or_refused((pocket, -12.0, 0.25, DIP, 0.9), 0.0, 1e-6);
    }
}

/// Past the second of two close folds the first run of the roof takes over from the short one between them.
#[test]
fn a_wall_past_two_close_folds_is_right_or_refused() {
    for pocket in [false, true] {
        for (fall, by) in [
            (0.12, 1.0),
            (0.12, 2.5),
            (0.3, 1.0),
            (-0.12, -1.0),
            (-0.3, -1.0),
        ] {
            for roof in [STEEPER, NOTCH] {
                right_or_refused((pocket, -12.0, fall, roof, by), 0.0, 1e-6);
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
fn a_pockets_wall_past_a_fold_at_its_corner_is_refused() {
    for pocket in [false, true] {
        for by in [0.3, 1.0] {
            assert!(moved((pocket, -12.0, 0.12, AT_CORNER, by), 0.0).is_none());
        }
    }
}
