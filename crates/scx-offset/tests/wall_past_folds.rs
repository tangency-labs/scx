// Written for solidcorex. Apache-2.0.
//! Offset Face and the direct move on a wall that passes several folds of the roof or the floor beside it (issue #2613, row
//! PF11636): the wall leaves the folds behind one after the other as its corner with the next wall goes along.
//!
//! In one go a lip stayed past the wall, up to 8 mm3 with no message that names it. The volumes are by hand:
//! every face keeps its plane, so the height times the width is integrated over x, or strip by strip over the
//! plan.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Budget;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use scx_offset::{Join, direct, offset_faces};

use crate::past_an_end::{mm, run};
use crate::wall_shows_past_a_fold::{
    Folds, Move, Way, body, both, by_hand, height, moved_from, prism,
};

/// Folds that end on the next wall, 1.2, 3, 5.5 and 7.5 along x from its corner with the one that moves.
const RISING: Folds = &[(1.2, 0.2), (3.0, 0.4)];
const FALLING: Folds = &[(1.2, -0.2), (3.0, -0.4), (5.5, -0.6)];
const STAIRS: Folds = &[(1.2, 0.4), (3.0, 0.0), (5.5, 0.4), (7.5, 0.0)];
const SAW: Folds = &[(1.2, 0.4), (3.0, -0.4), (5.5, 0.4), (7.5, -0.4)];

/// `body` turned about an axis through the origin.
fn turned(body: &Brep, axis: Vec3, angle: f64) -> Brep {
    let doc = Document::default();
    let mut draft = body.clone().edit();
    let turn = Affine::rotation(Point3::new(0., 0., 0.), axis, angle).unwrap();
    draft.transform(&turn, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The wall of `given` that `it` moves.
#[track_caller]
fn wall_of(given: &Brep, it: Move) -> FaceId {
    let out = if it.0 { -Vec3::Y } else { Vec3::Y };
    let mut walls = given.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(p, n)| (n - out).length() < 1e-9 && (p.y - 8.0).abs() < 1e-9)
    });
    let wall = walls.next().unwrap().id();
    assert!(walls.next().is_none());
    wall
}

/// What Offset Face makes of `it`, and the direct move the same: that has its own way past one fold, which no
/// wall here passes by more than `ONE`.
#[track_caller]
fn both_ways(given: &Brep, it: Move) -> Option<f64> {
    const ONE: f64 = 0.7;
    let offset = moved_from(given, it, 0.0, 0.0);
    if it.4.abs() < ONE {
        return offset;
    }
    let by = Motion::Offset(mm(if it.0 { -it.4 } else { it.4 }));
    let wall = wall_of(given, it);
    let made = run(Proofs::Prove, |cx| {
        direct::move_faces(given, &[wall], by, cx)
    });
    match (offset, made) {
        (Some(offset), Ok(made)) => {
            let got = run(Proofs::Prove, |cx| {
                let check = scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap();
                assert!(check.is_clean(), "{it:?}: {check:?}");
                let to = RelAccuracy::new(1e-12).unwrap();
                volume(
                    &made.body,
                    to,
                    cx.scratch,
                    &mut Budget::unlimited(),
                    cx.stop,
                )
                .unwrap()
            });
            assert!(
                (got.value - offset).abs() < 1e-6,
                "{it:?}: {got:?} and {offset}"
            );
        }
        (None, Err(_)) => {}
        (offset, made) => panic!("{it:?}: {offset:?} and {:?}", made.map(|_| ())),
    }
    offset
}

/// `it` moved, made in two ways, and turned over so that its roof is the floor.
#[track_caller]
fn made(it: Move) -> [Option<f64>; 3] {
    let given = body(it, Way::PlanFirst);
    let floor = turned(&given, Vec3::Y, PI);
    [given, body(it, Way::SideFirst), floor].map(|b| both_ways(&b, it))
}

#[track_caller]
fn right(it: Move) {
    let want = by_hand(it);
    for got in made(it) {
        let got = got.unwrap_or_else(|| panic!("{it:?}: refused"));
        assert!((got - want).abs() < 1e-6, "{it:?}: {got} for {want}");
    }
}

/// How far the wall goes for its corner to come `x` along the next wall, which leans by 0.3.
const PAST: [f64; 4] = [0.3 * 2.0, 0.3 * 4.2, 0.3 * 6.5, 0.3 * 8.5];

#[test]
fn a_wall_moved_in_past_several_folds_leaves_no_lip() {
    for roof in [RISING, FALLING, STAIRS, SAW] {
        for by in PAST.into_iter().take(roof.len()) {
            for pocket in [false, true] {
                right((pocket, -12.0, 0.3, roof, -by));
            }
        }
    }
}

/// The next wall leans the other way: the roof grows over the folds.
#[test]
fn a_wall_moved_out_past_several_folds_meets_the_roof_there() {
    for roof in [RISING, FALLING, STAIRS, SAW] {
        for by in PAST.into_iter().take(roof.len()) {
            for pocket in [false, true] {
                right((pocket, -12.0, -0.3, roof, by));
            }
        }
    }
}

#[test]
fn a_wall_goes_past_several_folds_a_hundred_metres_out() {
    for (fall, by) in [(0.3, -1.26), (-0.3, 1.26)] {
        for pocket in [false, true] {
            let it = (pocket, -12.0, fall, RISING, by);
            let got = moved_from(&body(it, Way::PlanFirst), it, 100_000.0, 0.0).unwrap();
            let want = by_hand(it);
            assert!((got - want).abs() < 1e-4, "{it:?}: {got} for {want}");
        }
    }
}

/// A bar over `plan` under a roof that starts at 10 and folds across the way `angle` from x.
fn under(plan: &[[f64; 2]], roof: &[(f64, f64)], angle: f64) -> Brep {
    let mut side = vec![[-40., 0.], [40., 0.], [40., height(roof, 40.)]];
    side.extend(roof.iter().rev().map(|f| [f.0, height(roof, f.0)]));
    side.push([-40., 10.]);
    let roofed = turned(&prism(&side, -Vec3::Y, [-60., 60.]), Vec3::Z, angle);
    both(
        &prism(plan, Vec3::Z, [-5., 60.]),
        &roofed,
        BooleanOp::Intersect,
    )
}

/// The roof is level as far as x + y = 9, climbs by 0.4 for each unit of x + y to 10, is level to 11 and climbs
/// again. The next wall is y = 8 - 0.3 x, which the folds meet at the heights 7.571, 7.143 and 6.714 of y. By
/// strips of the plan in fractions.
#[test]
fn a_wall_moved_past_folds_that_slant_to_it_leaves_no_lip() {
    let r = core::f64::consts::SQRT_2;
    let roof = [(9. / r, 0.4 * r), (10. / r, 0.), (11. / r, 0.4 * r)];
    let plan = [[-12., 0.], [10., 0.], [10., 5.], [0., 8.], [-12., 8.]];
    let bar = under(&plan, &roof, PI / 4.);
    for (by, want) in [
        (0.9, 15_783_151. / 10_500.),
        (1.8, 2_538_776. / 1_875.),
        (2.4, 2_322_647. / 1_875.),
    ] {
        let got = both_ways(&bar, (false, -12.0, 0.3, &[], -by)).unwrap();
        assert!((got - want).abs() < 1e-6, "{by}: {got} for {want}");
    }
}

/// Folds ten times the resolution apart come three times the resolution apart along the wall's way: no stage ends
/// between them.
#[test]
fn a_wall_moved_past_folds_too_close_to_part_is_right_or_refused() {
    const CLOSE: Folds = &[(1.2, 0.4), (1.2001, -0.2)];
    for pocket in [false, true] {
        let it = (pocket, -12.0, 0.3, CLOSE, -1.26);
        for got in made(it).into_iter().flatten() {
            assert!((got - by_hand(it)).abs() < 1e-6, "{it:?}: {got}");
        }
    }
}

/// A distance that is no number passes no fold, and one without end all of them: there is no last stage. Both are
/// refused by name, as with a roof that does not fold.
#[test]
fn a_wall_moved_by_no_finite_distance_past_folds_is_refused() {
    for by in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let it = (false, -12.0, 0.3, RISING, by);
        let given = body(it, Way::PlanFirst);
        let wall = wall_of(&given, it);
        let offset = run(Proofs::Prove, |cx| {
            offset_faces(&given, &[(wall, mm(by))], Join::Extend, cx)
        });
        let moved = run(Proofs::Prove, |cx| {
            direct::move_faces(&given, &[wall], Motion::Offset(mm(by)), cx)
        });
        for error in [offset.unwrap_err(), moved.unwrap_err()] {
            let error = format!("{error:?}");
            assert!(error.contains("NotFinite"), "{by}: {error}");
        }
    }
}

/// The outer wall of a U goes in past its web, and past two folds that run almost along it over both legs. The legs
/// come apart: the direct move refuses that by name, as it does under a level roof.
#[test]
fn a_direct_move_past_folds_that_parts_the_bar_is_refused_as_under_a_level_roof() {
    let plan = [
        [-12., 0.],
        [-8., 0.],
        [-8., 6.],
        [6., 6.],
        [6., 0.],
        [10., 0.],
        [10., 8.],
        [-12., 8.],
    ];
    for roof in [&[(4.2, 0.0)][..], &[(4.2, 0.2), (5.0, -0.1)]] {
        let bar = under(&plan, roof, 88_f64.to_radians());
        let it = (false, -12.0, 0.0, RISING, -4.5);
        let wall = wall_of(&bar, it);
        let made = run(Proofs::Prove, |cx| {
            direct::move_faces(&bar, &[wall], Motion::Offset(mm(it.4)), cx)
        });
        let error = format!("{:?}", made.map(|_| ()).unwrap_err());
        assert!(error.contains("Separates"), "{roof:?}: {error}");
    }
}

/// The wall goes in through the whole bar: what is said of that does not hang on the folds it passes first.
#[test]
fn a_wall_moved_past_folds_and_through_the_bar_leaves_no_solid() {
    let name = |roof: Folds| {
        let it = (false, -12.0, 0.3, roof, -9.0);
        let given = body(it, Way::PlanFirst);
        let wall = wall_of(&given, it);
        let made = run(Proofs::Prove, |cx| {
            offset_faces(&given, &[(wall, mm(it.4))], Join::Extend, cx)
        });
        made.map(|_| ()).unwrap_err().name()
    };
    assert_eq!(name(RISING), name(&[]));
}

/// A sloping top raised past both ends of the wall beside it leaves the top over that wall standing: it is no fold. All
/// walls are upright, so 4 up adds 4 times the plan of 10 x 12.
#[test]
fn a_top_raised_past_the_one_beside_it_leaves_that_standing() {
    let low = prism(
        &[[0., 0.], [10., 0.], [10., 31.], [0., 30.]],
        -Vec3::Y,
        [-12., 0.],
    );
    let high = prism(
        &[[0., 0.], [12., 0.], [12., 32.8], [0., 31.]],
        -Vec3::Y,
        [-9., 0.],
    );
    let body = both(&low, &turned(&high, Vec3::Z, PI / 2.), BooleanOp::Union);
    let up = Vec3::new(-0.1, 0., 1.).normalized().unwrap().as_vec();
    let mut tops = body.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(_, n)| (n - up).length() < 1e-9)
    });
    let top = tops.next().unwrap().id();
    assert!(tops.next().is_none());
    let size = |b: &Brep| {
        let to = RelAccuracy::new(1e-12).unwrap();
        run(Proofs::Prove, |cx| {
            volume(b, to, cx.scratch, &mut Budget::unlimited(), cx.stop)
                .unwrap()
                .value
        })
    };
    let by = mm(4. * up.z);
    let offset = run(Proofs::Prove, |cx| {
        offset_faces(&body, &[(top, by)], Join::Extend, cx)
    });
    let moved = run(Proofs::Prove, |cx| {
        direct::move_faces(&body, &[top], Motion::Offset(by), cx)
    });
    for made in [offset.unwrap().body, moved.unwrap().body] {
        let more = size(&made) - size(&body);
        assert!((more - 480.).abs() < 1e-6, "{more}");
    }
}
