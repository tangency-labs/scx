// Written for solidcorex. Apache-2.0.
//! Offset Face on one flat of a step that goes past the other (#4670): the low one up past the high one, or the high one
//! down past the low one. The riser stays on its plane, so the step leans the other way. A side wall that slants across
//! the step was read as a chamfer round a post's foot, and two faces moved at once as a change of the body's faces.
//!
//! The bar is the space between y = 0 and the side wall and between z = 0 and the top, x from -15 to 10. By hand is the
//! integral over x of its width times its height, every face that does not move on its own plane.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_boolean::{BooleanOp, Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::PastEnd;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces_with};
use scx_surface::{Plane, Surface};

use crate::wall_shows_past_a_fold::{both, prism};

/// An outline over x: the side wall as (x, y), or the top as (x, z).
type Line = [[f64; 2]];

/// The side wall that slants across the step.
const ACROSS: &Line = &[[-15.0, 8.0], [-2.0, 8.0], [3.0, 6.5], [10.0, 6.5]];
/// One that turns in at the riser's foot, and one that comes out up to it.
const IN: &Line = &[[-15.0, 8.0], [0.0, 8.0], [10.0, 6.5]];
const OUT: &Line = &[[-15.0, 6.5], [-2.0, 6.5], [0.0, 8.0], [10.0, 8.0]];
const LOW_STEP: &Line = &[[-15.0, 10.0], [-0.3, 10.0], [0.0, 8.5], [10.0, 8.5]];
const WIDER_STEP: &Line = &[[-15.0, 10.0], [-0.5, 10.0], [0.0, 8.5], [10.0, 8.5]];
const WIDEST_STEP: &Line = &[[-15.0, 10.0], [-2.0, 10.0], [0.0, 8.5], [10.0, 8.5]];
const DEEP_STEP: &Line = &[[-15.0, 10.0], [-1.0, 10.0], [1.0, 5.0], [10.0, 5.0]];

/// A stretch of the side wall or of the top, counted from the left.
#[derive(Debug, Clone, Copy)]
enum At {
    Side(usize),
    Top(usize),
}
use At::{Side, Top};

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn bar(side: &Line, top: &Line) -> Brep {
    let down_to_zero = |line: &Line| {
        let mut all = vec![[-15.0, 0.0], [10.0, 0.0]];
        all.extend(line.iter().rev());
        all
    };
    let plan = prism(&down_to_zero(side), Vec3::Z, [0.0, 30.0]);
    let section = prism(&down_to_zero(top), -Vec3::Y, [-30.0, 0.0]);
    both(&plan, &section, BooleanOp::Intersect)
}

/// The face of the bar at the stretch `at`, told by its plane.
fn face(given: &Brep, (side, top): (&Line, &Line), at: At) -> FaceId {
    let (line, i, up) = match at {
        Side(i) => (side, i, Vec3::Y),
        Top(i) => (top, i, Vec3::Z),
    };
    let ([x0, h0], [x1, h1]) = (line[i], line[i + 1]);
    let out = up * (x1 - x0) - Vec3::X * (h1 - h0);
    let out = out / out.length();
    let on = Vec3::X * x0 + up * h0;
    let it = given.faces().find(|f| {
        f.outward_flat().is_some_and(|(p, n)| {
            (n - out).length() < 1e-9 && (p.to_vec() - on).dot(n).abs() < 1e-9
        })
    });
    it.unwrap().id()
}

/// What the move of the stretches `picks` by `by` makes, its full check clean: the volume, the corners and the faces.
fn moved(
    (given, asks): (&Brep, &[(FaceId, Length)]),
    past: PastEnd,
    proofs: Proofs,
) -> Result<(f64, usize, usize), OffsetError> {
    let made = run(proofs, |cx| {
        offset_faces_with(given, asks, Join::Extend, past, cx)
    })?;
    let made = made.body;
    let full = run(proofs, |cx| {
        scx_check::check(&made, cx, scx_check::Scope::Full)
    });
    assert!(full.unwrap().is_clean());
    let to = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    let size = volume(&made, to, scratch, budget, &Stop::new()).unwrap();
    Ok((size.value, made.vertices().count(), made.faces().count()))
}

/// The bar with `picks` moved by `by` has the volume `want` and, as before the move, a corner at each end of each
/// stretch: on `copies`, flat faces stored as splines too.
#[track_caller]
fn is_right(
    (side, top): (&Line, &Line),
    (picks, by): (&[At], f64),
    (past, copies): (PastEnd, bool),
    want: f64,
) {
    let given = bar(side, top);
    let mut asks: Vec<_> = (picks.iter())
        .map(|&at| (face(&given, (side, top), at), Length::from_mm(by)))
        .collect();
    let corners = 2 * (side.len() + top.len());
    let faces = side.len() + top.len() + 2;
    let nets = scx_bodyq::nurbs_twin(&given, &[]).unwrap().body;
    let all = if copies {
        vec![&given, &nets]
    } else {
        vec![&given]
    };
    for (i, body) in all.into_iter().enumerate() {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for _ in 0..picks.len() {
                asks.reverse();
                let (size, v, f) = moved((body, &asks), past, proofs)
                    .unwrap_or_else(|e| panic!("{picks:?} by {by}, body {i}, {proofs:?}: {e}"));
                assert!(
                    (size - want).abs() < 2e-6,
                    "{picks:?} by {by}, body {i}: {size} for {want}"
                );
                assert_eq!((v, f), (corners, faces), "{picks:?} by {by}, body {i}");
            }
        }
    }
}

/// The low flat of the step up past the high one, beside a side wall that slants across it, by [`PastEnd::Stop`]
/// and by [`PastEnd::AsBefore`]. The high flat past the riser's end runs level with it and bounds it nowhere.
#[test]
fn the_low_flat_goes_up_past_the_high_one() {
    for (top, by, want) in [
        (LOW_STEP, 1.6, 1_864.365_842),
        (LOW_STEP, 2.0, 1_891.979_25),
        (LOW_STEP, 3.0, 1_962.067_25),
        (WIDER_STEP, 1.6, 1_864.521_339),
        (WIDER_STEP, 2.0, 1_892.859_028),
        (WIDER_STEP, 3.0, 1_965.481_25),
    ] {
        for past in [PastEnd::Stop, PastEnd::AsBefore] {
            is_right((ACROSS, top), (&[Top(2)], by), (past, true), want);
        }
    }
}

/// The high flat down past the low one, by [`PastEnd::Stop`] and by [`PastEnd::AsBefore`].
#[test]
fn the_high_flat_goes_down_past_the_low_one() {
    for (top, by, want) in [
        (LOW_STEP, -1.6, 1_566.927_602),
        (LOW_STEP, -2.0, 1_518.990_25),
        (LOW_STEP, -3.0, 1_398.116_75),
        (WIDER_STEP, -1.6, 1_566.922_672),
        (WIDER_STEP, -2.0, 1_518.867_361),
        (WIDER_STEP, -3.0, 1_397.018_75),
    ] {
        for past in [PastEnd::Stop, PastEnd::AsBefore] {
            is_right((ACROSS, top), (&[Top(0)], by), (past, true), want);
        }
    }
}

/// A flat of the step past the other and a stretch of the side wall, in one move and in both orders.
#[test]
fn a_flat_goes_past_the_other_as_a_side_wall_moves() {
    let as_before = PastEnd::AsBefore;
    let both = |picks: &[At], by, top, want, past| {
        is_right((ACROSS, top), (picks, by), (past, true), want);
    };
    for past in [PastEnd::Stop, as_before] {
        both(&[Side(0), Top(2)], 2.0, LOW_STEP, 2_085.312_583, past);
    }
    both(&[Side(2), Top(0)], -2.0, LOW_STEP, 1_456.656_917, as_before);
    both(
        &[Side(2), Top(0)],
        -2.0,
        LOW_STEP,
        1_456.656_917,
        PastEnd::Stop,
    );
    // Here the two moved faces come to meet past the riser, or past the slanted stretch of the side wall, which the move
    // turns over as well. On spline copies these are refused.
    for past in [PastEnd::Stop, as_before] {
        for (side, pick, top, want) in [
            (IN, 1, LOW_STEP, 1_295.132_156),
            (IN, 1, WIDEST_STEP, 1_294.290_756),
            (OUT, 2, LOW_STEP, 1_280.516_667),
            (OUT, 2, DEEP_STEP, 1_077.866_667),
        ] {
            let picks = [Side(pick), Top(0)];
            is_right((side, top), (&picks, -2.0), (past, false), want);
        }
    }
}

/// Here too a stretch is passed over by the one beside it, but its back goes on past the strip between the two: the raw
/// offset bounds there what is not there. Such a move is refused or right. The first was built 0.73 mm³ too large by 0.10.0.
#[test]
fn a_back_that_goes_on_past_the_two_levels_is_not_taken() {
    let roof: &Line = &[
        [-15.0, 10.0],
        [-3.0, 10.0],
        [2.0, 11.0],
        [6.0, 9.0],
        [10.0, 9.0],
    ];
    let ridge: &Line = &[[-15.0, 10.0], [0.0, 12.0], [10.0, 9.5]];
    let bay: &Line = &[[-15.0, 8.0], [-1.0, 8.0], [1.0, 6.0], [10.0, 6.0]];
    let step: &Line = &[[-15.0, 10.0], [-1.0, 10.0], [0.0, 8.5], [10.0, 8.5]];
    for (side, top, picks, want) in [
        (ACROSS, roof, [Side(2), Top(1)], 2_195.859_925),
        (ACROSS, WIDEST_STEP, [Side(1), Top(2)], 2_009.331_552),
        (bay, step, [Side(1), Top(2)], 1_894.063_636),
        (OUT, ridge, [Side(0), Top(0)], 2_476.611_19),
    ] {
        let given = bar(side, top);
        let mut asks = picks.map(|at| (face(&given, (side, top), at), Length::from_mm(2.0)));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for _ in 0..2 {
                asks.reverse();
                if let Ok((size, ..)) = moved((&given, &asks), PastEnd::AsBefore, proofs) {
                    assert!((size - want).abs() < 2e-6, "{picks:?}: {size} for {want}");
                }
            }
        }
    }
}

/// The side wall that slants across the step, or the riser, divided in two with no material moved: the same volume.
#[test]
fn a_step_with_its_wall_or_its_riser_divided_is_the_same_step() {
    let whole = bar(ACROSS, LOW_STEP);
    let (wall, riser) = (Side(1), Top(1));
    for (at, on, way) in [
        (wall, Point3::new(1.0, 0.0, 0.0), Vec3::X),
        (wall, Point3::new(0.0, 0.0, 9.2), Vec3::Z),
        (riser, Point3::new(0.0, 0.0, 9.2), Vec3::Z),
    ] {
        let aside = if way == Vec3::X { Vec3::Y } else { Vec3::X };
        let cut = Surface::Plane(Plane::new(Frame::new(on, way, aside).unwrap()));
        let pick = [face(&whole, (ACROSS, LOW_STEP), at)];
        let given = run(Proofs::Prove, |cx| {
            split_faces(&whole, &pick, &[Tool::Surface(&cut)], cx)
        });
        let given = given.unwrap().body;
        assert_eq!(given.faces().count(), whole.faces().count() + 1);
        let asks = [(
            face(&given, (ACROSS, LOW_STEP), Top(0)),
            Length::from_mm(-2.0),
        )];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (size, ..) = moved((&given, &asks), PastEnd::Stop, proofs).unwrap();
            assert!((size - 1_518.990_25).abs() < 2e-6, "{at:?}: {size}");
        }
    }
}

/// The low flat up past the high one, where the high one, the riser or the side wall is divided in two: the same volume.
#[test]
fn a_divided_step_is_passed_by_its_low_flat_too() {
    let whole = bar(ACROSS, LOW_STEP);
    for (at, on, way) in [
        (Top(0), Point3::new(-0.35, 0.0, 0.0), Vec3::X),
        (Top(0), Point3::new(0.0, 4.0, 0.0), Vec3::Y),
        (Top(1), Point3::new(0.0, 4.0, 0.0), Vec3::Y),
        (Top(1), Point3::new(0.0, 0.0, 9.2), Vec3::Z),
        (Side(1), Point3::new(-0.35, 0.0, 0.0), Vec3::X),
    ] {
        let aside = if way == Vec3::X { Vec3::Y } else { Vec3::X };
        let cut = Surface::Plane(Plane::new(Frame::new(on, way, aside).unwrap()));
        let pick = [face(&whole, (ACROSS, LOW_STEP), at)];
        let given = run(Proofs::Prove, |cx| {
            split_faces(&whole, &pick, &[Tool::Surface(&cut)], cx)
        });
        let given = given.unwrap().body;
        assert_eq!(given.faces().count(), whole.faces().count() + 1);
        let asks = [(
            face(&given, (ACROSS, LOW_STEP), Top(2)),
            Length::from_mm(2.0),
        )];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (size, ..) = moved((&given, &asks), PastEnd::Stop, proofs)
                .unwrap_or_else(|e| panic!("{at:?} {way:?}: {e}"));
            assert!((size - 1_891.979_25).abs() < 2e-6, "{at:?} {way:?}: {size}");
        }
    }
}
