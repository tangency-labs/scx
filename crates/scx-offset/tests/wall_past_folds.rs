// Written for solidcorex. Apache-2.0.
//! The direct move of a wall that goes in past several folds of the roof or the floor beside it (issue #2613, row
//! PF11566): the wall leaves the folds behind one after the other as its corner with the next wall goes along.
//!
//! In one go a lip could stay past the wall, of up to 37 mm3. The volumes are by hand: every face keeps its plane, so
//! the height times the width is integrated over x, or strip by strip over the plan. What Offset Face makes of such
//! walls is in `wall_shows_past_a_fold.rs`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::Budget;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use scx_offset::{PastEnd, direct};

use crate::past_an_end::{mm, run};
use crate::wall_shows_past_a_fold::{Folds, Move, Way, body, both, by_hand, height, prism};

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

/// The wall of `given` that `it` moves; the body stands at `at` in x, y and z.
#[track_caller]
fn wall_of(given: &Brep, it: Move, at: f64) -> FaceId {
    let out = if it.0 { -Vec3::Y } else { Vec3::Y };
    let mut walls = given.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(p, n)| (n - out).length() < 1e-9 && (p.y - at - 8.0).abs() < 1e-9)
    });
    let wall = walls.next().unwrap().id();
    assert!(walls.next().is_none());
    wall
}

/// The volume the direct move makes of `it`, with a full check of the body: of a feature saved before there was a choice
/// past an end. What a new one does there is in `stops_at_an_end.rs`.
#[track_caller]
fn moved(given: &Brep, it: Move, at: f64) -> f64 {
    let by = Motion::Offset(mm(if it.0 { -it.4 } else { it.4 }));
    let wall = wall_of(given, it, at);
    let made = run(Proofs::Prove, |cx| {
        direct::move_faces_with(given, &[wall], by, PastEnd::AsBefore, cx)
    });
    let made = made.unwrap_or_else(|e| panic!("{it:?}: {e:?}"));
    run(Proofs::Prove, |cx| {
        let check = scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{it:?}: {check:?}");
        let to = RelAccuracy::new(1e-12).unwrap();
        let budget = &mut Budget::unlimited();
        volume(&made.body, to, cx.scratch, budget, cx.stop)
            .unwrap()
            .value
    })
}

/// `it` moved, made in two ways, and turned over so that its roof is the floor.
#[track_caller]
fn made(it: Move) -> [f64; 3] {
    let given = body(it, Way::PlanFirst);
    let floor = turned(&given, Vec3::Y, PI);
    [given, body(it, Way::SideFirst), floor].map(|b| moved(&b, it, 0.0))
}

#[track_caller]
fn right(it: Move) {
    let want = by_hand(it);
    for got in made(it) {
        assert!((got - want).abs() < 1e-6, "{it:?}: {got} for {want}");
    }
}

/// How far the wall goes for its corner to come past the second fold, the third and the fourth: the next wall leans by 0.3.
const PAST: [f64; 3] = [0.3 * 4.2, 0.3 * 6.5, 0.3 * 8.5];

#[test]
fn a_wall_moved_in_past_several_folds_leaves_no_lip() {
    for roof in [RISING, FALLING, STAIRS, SAW] {
        for by in PAST.into_iter().take(roof.len() - 1) {
            for pocket in [false, true] {
                right((pocket, -12.0, 0.3, roof, -by));
            }
        }
    }
}

/// The wall ends past the last of several folds by 1.5 to 10 times the resolution. In one go the lip stayed there too:
/// pockets came out up to 1.8 mm3 too small with no warning, and bars were refused.
#[test]
fn a_wall_that_ends_just_past_the_last_of_several_folds_leaves_no_lip() {
    for past in [1.5e-5, 2.1e-5, 1e-4] {
        for (roof, last) in [(RISING, 3.0), (STAIRS, 5.5), (SAW, 7.5)] {
            for pocket in [false, true] {
                right((pocket, -12.0, 0.3, roof, -(0.3 * last + past)));
            }
        }
    }
}

/// A pocket under a ceiling that falls less and less and rises again came out too small, with no warning.
#[test]
fn a_wall_moved_in_past_several_folds_of_a_valley_is_right() {
    const VALLEY: Folds = &[(-19.0, -0.3), (1.2, -0.1), (3.0, 0.1), (5.5, 0.3)];
    right((true, -12.0, 0.3, VALLEY, -PAST[0]));
}

#[test]
fn a_wall_goes_past_several_folds_a_hundred_metres_out() {
    const FAR: f64 = 100_000.0;
    for pocket in [false, true] {
        let it = (pocket, -12.0, 0.3, RISING, -PAST[0]);
        let doc = Document::default();
        let mut draft = body(it, Way::PlanFirst).edit();
        let there = Affine::translation(Vec3::new(FAR, FAR, FAR));
        draft.transform(&there, &doc).unwrap();
        let given = draft.finish(&doc).unwrap().0;
        let (got, want) = (moved(&given, it, FAR), by_hand(it));
        assert!((got - want).abs() < 1e-4, "{it:?}: {got} for {want}");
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
        let got = moved(&bar, (false, -12.0, 0.3, &[], -by), 0.0);
        assert!((got - want).abs() < 1e-6, "{by}: {got} for {want}");
    }
}

/// A distance that is no number passes no fold, and one without end all of them: there is no last stage. The search
/// for one ran until the stack was full. The move is refused, as under a roof that does not fold.
#[test]
fn a_wall_moved_by_no_finite_distance_past_folds_is_refused() {
    for by in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let it = (false, -12.0, 0.3, RISING, by);
        let given = body(it, Way::PlanFirst);
        let wall = wall_of(&given, it, 0.0);
        let made = run(Proofs::Prove, |cx| {
            direct::move_faces(&given, &[wall], Motion::Offset(mm(by)), cx)
        });
        let kind = made.map(|_| ()).unwrap_err().kind();
        let named = matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported);
        assert!(named, "{by}: {kind:?}");
    }
}

/// The work of all stages is reported, and one unit less runs out. The check at the end shares what is left between pairs
/// of faces, so the least budget may be a few units more.
#[test]
fn a_move_past_several_folds_costs_what_it_reports() {
    let it = (false, -12.0, 0.3, RISING, -PAST[0]);
    let given = body(it, Way::PlanFirst);
    let wall = wall_of(&given, it, 0.0);
    let on = |limit: u64| {
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(limit);
        direct::move_faces(
            &given,
            &[wall],
            Motion::Offset(mm(it.4)),
            &mut plain.cx(&doc),
        )
        .map(|m| m.report.work)
        .map_err(|e| e.kind())
    };
    let work = on(u64::MAX).unwrap();
    for limit in [0, work / 4, work / 2, work - 1] {
        assert_eq!(on(limit), Err(ErrorKind::Exhausted), "{limit} of {work}");
    }
    assert!((work..work + 256).any(|limit| on(limit) == Ok(work)));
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
        let wall = wall_of(&bar, it, 0.0);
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
        let wall = wall_of(&given, it, 0.0);
        let made = run(Proofs::Prove, |cx| {
            direct::move_faces(&given, &[wall], Motion::Offset(mm(it.4)), cx)
        });
        made.map(|_| ()).unwrap_err().name()
    };
    assert_eq!(name(RISING), name(&[]));
}

/// Three columns in a row, each under a sloping top of its own. The middle one is raised past the one on its right and
/// along the one on its left: those are treads, not folds, and stay. All walls are upright, so 6.1 up adds 6.1
/// times the plan of 10 x 12.
#[test]
fn a_top_raised_past_the_tops_beside_it_leaves_those_standing() {
    // The column from `from` to `to` along x under z = a + b x + c y.
    let column = |[from, to]: [f64; 2], [a, b, c]: [f64; 3]| {
        let slope = fmath::hypot(b, c);
        let plan = [[from, 0.], [to, 0.], [to, 12.], [from, 12.]];
        under(&plan, &[((10. - a) / slope, slope)], fmath::atan2(c, b))
    };
    let middle = column([0., 10.], [11.5, 0.1, 0.]);
    let left = column([-9., 0.], [16.5, -0.3, 0.2]);
    let right = column([10., 21.], [15.5, -0.1, -0.1]);
    let row = both(&middle, &left, BooleanOp::Union);
    let row = both(&row, &right, BooleanOp::Union);
    let up = Vec3::new(-0.1, 0., 1.).normalized().unwrap().as_vec();
    let mut tops = row.faces().filter(|f| {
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
    let by = Motion::Offset(mm(6.1 * up.z));
    let made = run(Proofs::Prove, |cx| direct::move_faces(&row, &[top], by, cx));
    let more = size(&made.unwrap().body) - size(&row);
    assert!((more - 732.).abs() < 1e-6, "{more}");
}
