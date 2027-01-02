// Written for solidcorex. Apache-2.0.
//! The floor of a hollow raised past the lowest place of a rim that a chamfer, a round or a cove leads down to
//! (row PF12012). It goes the full way with the outline it has (Brett's D211), so that beside a round wall a wedge of
//! it stands outside over the slope. The slope is named by `EndRunsOn`, whoever made the body. Below the rim nothing
//! is said. What closes a groove across the hollow stands over the groove's sides, and is said too. Between flat walls
//! square to a chamfer the floor ends on the chamfer, as before.
//!
//! **Truth.** By hand: a floor of area `a` raised by `h` in its hollow adds `a h`. One 12 long and
//! 12 wide, the last `d` of it under the plane of a chamfer at 45 degrees, adds `6 d^2` less.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::fmath::{asin, powi};
use scx_offset::{Join, OffsetError, PastEnd, direct, offset_faces, offset_faces_with};

use crate::sc_b12::{
    block, chamfer, common, cut, cylinder, extrude_in, face_at, fillet, frame, mm, polygon, rel,
    sound, union, vol, with_cx,
};

/// A block 40 x 40 x 20 from the origin.
fn part() -> Brep {
    block([0.0; 3], [40.0, 40.0, 20.0])
}

/// The block with its top edge at x = 40 chamfered by 10.
fn bevelled() -> Brep {
    chamfer(&part(), &[[40.0, 20.0, 20.0]], 10.0)
}

/// The block with that edge rounded by 10.
fn rounded() -> Brep {
    fillet(&part(), &[[40.0, 20.0, 20.0]], 10.0)
}

/// The block hollowed along that edge by a cove of 10 about the line where top and side met.
fn coved() -> Brep {
    cut(
        &part(),
        &cylinder([40.0, -1.0, 20.0], [0.0, 1.0, 0.0], 10.0, 42.0),
    )
}

/// `b` with a pocket 12 long to x = 36, from `y0` to `y1`, its floor at 6.
fn pocket(b: &Brep, [y0, y1]: [f64; 2]) -> Brep {
    cut(b, &block([24.0, y0, 6.0], [12.0, y1 - y0, 30.0]))
}

/// `b` with a hole of radius 5 about (`x`, `y`), its floor at 6.
fn hole(b: &Brep, [x, y]: [f64; 2]) -> Brep {
    cut(b, &cylinder([x, y, 6.0], [0.0, 0.0, 1.0], 5.0, 30.0))
}

type Raised = Result<(Brep, Vec<Warning>), OffsetError>;

/// `b`'s floor at `at` raised by `h`, by Offset Face and by the direct move, in both proof modes.
fn raised(b: &Brep, at: [f64; 3], h: f64) -> Vec<(String, Raised)> {
    let floor = face_at(b, at);
    let mut made = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let by = offset_faces(b, &[(floor, mm(h))], Join::Extend, &mut cx);
        made.push((
            format!("offset by {h}, {proofs:?}"),
            by.map(|d| (d.body, d.report.warnings)),
        ));
        let by = direct::move_faces(b, &[floor], Motion::Offset(mm(h)), &mut cx);
        made.push((
            format!("moved by {h}, {proofs:?}"),
            by.map(|d| (d.body, d.report.warnings)),
        ));
    }
    made
}

/// The faces of `b` that its floor at `at` is said to stand out over.
fn passed(b: &Brep, at: [f64; 3], said: &[Warning]) -> Vec<FaceId> {
    let floor = Entity::Face(face_at(b, at));
    let of = |w: &Warning| match w.kind {
        WarningKind::EndRunsOn { beside } if w.entity == floor => Some(beside),
        WarningKind::StoppedAtEnd { past, .. } if w.entity == floor => Some(past),
        _ => None,
    };
    said.iter().filter_map(of).collect()
}

/// `b` with its floor raised by `h` has `more` than before, and the floor is said to stand out over the faces at
/// `over` and no other.
fn stands_over(what: &str, b: &Brep, at: [f64; 3], (h, more): (f64, f64), over: &[[f64; 3]]) {
    let mut want: Vec<FaceId> = over.iter().map(|&p| face_at(b, p)).collect();
    want.sort_unstable();
    for (how, made) in raised(b, at, h) {
        let (made, said) = made.unwrap_or_else(|e| panic!("{what} {how}: {e:?}"));
        let (got, volume) = (vol(&made), vol(b) + more);
        assert!(rel(got, volume) < 1e-9, "{what} {how}: {got} for {volume}");
        sound(&format!("{what} {how}"), &made);
        assert_eq!(passed(b, at, &said), want, "{what} {how}: {said:?}");
    }
}

/// `b` with its floor raised by `h` has `more` than before, and stands out nowhere.
fn builds(what: &str, b: &Brep, at: [f64; 3], h: f64, more: f64) {
    stands_over(what, b, at, (h, more), &[]);
}

/// On the chamfer, the round and the cove, clear of the hollows.
const BEVEL: [f64; 3] = [35.0, 3.0, 15.0];
const ROUND: [f64; 3] = [36.0, 3.0, 18.0];
const COVE: [f64; 3] = [34.0, 3.0, 12.0];

/// `b` with every face on its exact spline image.
fn splined(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// A round hole of radius 5 under a chamfer, a round and a cove: its rim is lowest at 13, at `10 + 51^(1/2)` and at
/// `20 - 91^(1/2)`. Past that the floor stands out over the slope with its whole outline.
#[test]
fn a_holes_floor_past_its_rim_stands_out_over_the_slope_and_says_so() {
    let (at, a) = ([32.0, 20.0, 6.0], 25.0 * PI);
    for (what, all, over, below, past) in [
        ("chamfer", bevelled(), BEVEL, [1.0, 6.9], [7.1, 10.0, 13.9]),
        ("round", rounded(), ROUND, [1.0, 11.0], [11.3, 12.0, 13.9]),
        ("cove", coved(), COVE, [1.0, 4.4], [4.6, 10.0, 13.9]),
    ] {
        let b = hole(&all, [32.0, 20.0]);
        for h in below {
            builds(what, &b, at, h, a * h);
        }
        for h in past {
            stands_over(what, &b, at, (h, a * h), &[over]);
        }
    }
}

/// Under the chamfer the floor raised by 14 comes level with the block's top and is one face with it.
#[test]
fn a_floor_level_with_the_top_says_so_too() {
    let (b, at) = (hole(&bevelled(), [32.0, 20.0]), [32.0, 20.0, 6.0]);
    stands_over("level", &b, at, (14.0, 350.0 * PI), &[BEVEL]);
}

/// The same hole with every face on its spline image gets the same answer.
#[test]
fn a_spline_copy_of_the_hole_says_the_same() {
    let (at, a) = ([32.0, 20.0, 6.0], 25.0 * PI);
    let b = splined(&hole(&bevelled(), [32.0, 20.0]));
    builds("spline copy", &b, at, 6.9, a * 6.9);
    stands_over("spline copy", &b, at, (10.0, a * 10.0), &[BEVEL]);
}

/// A slope that ends in a shelf at 14: the hole's floor raised level with the shelf stands over nothing.
#[test]
fn a_floor_level_with_the_shelf_a_slope_ends_in_is_right_and_says_nothing() {
    let v = polygon(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 14.0],
        [34.0, 14.0],
        [28.0, 20.0],
        [0.0, 20.0],
    ]);
    let along = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = hole(&extrude_in(&along, v, vec![], -40.0, 0.0), [32.0, 20.0]);
    builds("shelf", &b, [32.0, 20.0, 6.0], 8.0, 200.0 * PI);
}

/// A round groove of radius 8 across the hole comes up again on its other side: the raised floor closes it with a
/// dam at each side.
#[test]
fn a_floor_raised_past_a_round_grooves_bottom_leaves_a_dam() {
    let groove = cylinder([-1.0, 20.0, 20.0], [1.0, 0.0, 0.0], 8.0, 42.0);
    let b = cut(
        &cut(&part(), &groove),
        &cylinder([20.0, 20.0, 6.0], [0.0, 0.0, 1.0], 10.0, 30.0),
    );
    let (at, a) = ([20.0, 20.0, 6.0], 100.0 * PI);
    builds("round groove", &b, at, 5.0, a * 5.0);
    for h in [8.0, 12.0] {
        stands_over(
            "round groove",
            &b,
            at,
            (h, a * h),
            &[[3.0, 20.0, 12.0], [37.0, 20.0, 12.0]],
        );
    }
}

/// `b` with a slot 10 wide from its side x = 0 to a round end about x = 32, its floor at 6.
fn slotted(b: &Brep) -> Brep {
    let slot = block([-1.0, 15.0, 6.0], [33.0, 10.0, 30.0]);
    cut(&hole(b, [32.0, 20.0]), &slot)
}

/// A slot with a round end under the slope, open at the side x = 0. From 12 up the rim's end is between its flat
/// walls, the round one past it whole.
#[test]
fn a_round_ended_slots_floor_past_the_rim_says_so() {
    let (at, floor) = ([20.0, 20.0, 6.0], 320.0 + 12.5 * PI);
    let b = slotted(&bevelled());
    for h in [1.0, 6.9] {
        builds("slot", &b, at, h, floor * h);
    }
    for h in [7.1, 9.0, 11.0, 13.0, 13.9] {
        stands_over("slot", &b, at, (h, floor * h), &[BEVEL]);
    }
    let b = slotted(&rounded());
    builds("slot, round", &b, at, 11.0, floor * 11.0);
    for h in [11.3, 13.0, 13.9] {
        stands_over("slot, round", &b, at, (h, floor * h), &[ROUND]);
    }
}

/// A round hole where two chamfers of 10 meet: its rim is lowest at 13, on each of them.
#[test]
fn a_holes_floor_past_the_rim_two_chamfers_lead_down_to_names_both() {
    let all = chamfer(&part(), &[[40.0, 20.0, 20.0], [20.0, 40.0, 20.0]], 10.0);
    let (b, at) = (hole(&all, [32.0, 32.0]), [32.0, 32.0, 6.0]);
    for h in [1.0, 6.9] {
        builds("two chamfers", &b, at, h, 25.0 * PI * h);
    }
    for h in [7.1, 8.0, 10.0] {
        let over = [BEVEL, [3.0, 35.0, 15.0]];
        stands_over("two chamfers", &b, at, (h, 25.0 * PI * h), &over);
    }
}

/// A step from 20 down to 14 at x = 32, and a round hole across it. Past 14 the floor stands on the lower level with half
/// its outline.
#[test]
fn a_floor_past_the_lower_level_of_a_step_says_so() {
    let lower = block([32.0, -1.0, 14.0], [9.0, 42.0, 7.0]);
    let (at, a) = ([32.0, 20.0, 6.0], 25.0 * PI);
    let b = hole(&cut(&part(), &lower), [32.0, 20.0]);
    builds("step", &b, at, 7.9, a * 7.9);
    for h in [8.1, 11.0, 13.9] {
        stands_over("step", &b, at, (h, a * h), &[[38.0, 3.0, 14.0]]);
    }
}

/// A hole with a flat side at x = 30, under a slope that falls at 45 degrees both ways from a ridge at x = 32 and 18 high.
/// Past 16 the whole flat side is used up, and what the replacement makes there is a round floor: refused.
#[test]
fn a_floor_that_would_grow_past_a_flat_side_is_refused() {
    let v = polygon(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [32.0, 18.0],
        [24.0, 10.0],
        [0.0, 10.0],
    ]);
    let along = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let all = extrude_in(&along, v, vec![], -40.0, 0.0);
    let kept = block([20.0, 0.0, 6.0], [10.0, 40.0, 30.0]);
    let round = cylinder([32.0, 20.0, 6.0], [0.0, 0.0, 1.0], 5.0, 30.0);
    let b = cut(&all, &cut(&round, &kept));
    let at = [32.0, 20.0, 6.0];
    for (how, made) in raised(&b, at, 11.0) {
        match made {
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::PastRim { faces, .. },
            )))) => assert_eq!(faces, [face_at(&b, at)], "{how}"),
            Ok((b, said)) => panic!("{how}: built, {} {said:?}", vol(&b)),
            Err(e) => panic!("{how}: {e:?}"),
        }
    }
}

/// The hole with a deeper square one in its floor: that is no side the hollow is open to.
#[test]
fn a_floor_with_a_deeper_hole_in_it_says_so() {
    let deep = block([30.5, 18.5, 2.0], [3.0, 3.0, 10.0]);
    let (b, at) = (
        cut(&hole(&bevelled(), [32.0, 20.0]), &deep),
        [28.5, 20.0, 6.0],
    );
    let area = 25.0 * PI - 9.0;
    builds("stepped hole", &b, at, 6.9, area * 6.9);
    stands_over("stepped hole", &b, at, (9.0, area * 9.0), &[BEVEL]);
}

/// The half of the hole past x = 32 only down to 10. The floor of the other half goes up past that ledge and keeps its
/// own outline: it stands out over the ledge.
#[test]
fn a_floor_past_a_ledge_in_its_hole_says_so() {
    let ledge = common(
        &cylinder([32.0, 20.0, 5.0], [0.0, 0.0, 1.0], 5.0, 5.0),
        &block([32.0, 0.0, 5.0], [8.0, 40.0, 5.0]),
    );
    let b = union(&hole(&bevelled(), [32.0, 20.0]), &ledge);
    let (at, more) = ([29.0, 20.0, 6.0], 112.5 * PI);
    stands_over("ledge", &b, at, (9.0, more), &[[34.0, 20.0, 10.0]]);
}

/// A square pocket turned by 45 degrees, its corners 6 from the middle: flat walls aslant to a round of 4, whose rim is
/// lowest at `16 + 12^(1/2)`.
#[test]
fn flat_walls_aslant_to_a_round_say_so_too() {
    let all = fillet(&part(), &[[40.0, 20.0, 20.0]], 4.0);
    let square = polygon(&[[38.0, 20.0], [32.0, 26.0], [26.0, 20.0], [32.0, 14.0]]);
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let b = cut(&all, &extrude_in(&up, square, vec![], 6.0, 45.0));
    let at = [32.0, 20.0, 6.0];
    builds("aslant", &b, at, 13.4, 72.0 * 13.4);
    for h in [13.6, 13.8] {
        stands_over(
            "aslant",
            &b,
            at,
            (h, 72.0 * h),
            &[[39.0, 3.0, 16.0 + 7.0_f64.sqrt()]],
        );
    }
}

/// Flat walls: the far wall ends on the chamfer at 14, 8 over the floor. Past that the floor stops on the far wall's
/// plane, as a round hole's does on its wall, and what stands out over the chamfer is said (Brett's D211). In a saved feature
/// it ends on the chamfer's plane, in the hollow and out of it, as before.
#[test]
fn a_pockets_floor_past_the_rim_stops_over_the_chamfer() {
    let (b, at) = (pocket(&bevelled(), [14.0, 26.0]), [30.0, 20.0, 6.0]);
    for h in [1.0, 7.9] {
        builds("pocket", &b, at, h, 144.0 * h);
    }
    for h in [8.1, 9.0, 12.0, 13.9] {
        stands_over("pocket", &b, at, (h, 144.0 * h), &[BEVEL]);
    }
    // Out over the top as well it would stand past two ends, and is refused.
    for (how, made) in raised(&b, at, 16.0) {
        let e = made.map(|_| ()).unwrap_err();
        assert!(format!("{e:?}").contains("PassesEnd"), "{how}: {e:?}");
    }
    for h in [1.0, 7.9, 8.1, 9.0, 12.0, 13.9, 16.0] {
        let past = (h - 8.0_f64).max(0.0);
        let by = [(face_at(&b, at), mm(h))];
        let before = PastEnd::AsBefore;
        let made = with_cx(|cx| offset_faces_with(&b, &by, Join::Extend, before, cx)).unwrap();
        let (got, volume) = (vol(&made.body), vol(&b) + 144.0 * h - 6.0 * past * past);
        assert!(
            rel(got, volume) < 1e-9,
            "as before by {h}: {got} for {volume}"
        );
    }
}

/// A round hole across a groove 10 wide and 5 deep, its sides sloping to a fold at 15: the raised floor
/// closes the groove with a dam at each side, as it does the end of a bore. Of the groove `g` is in
/// the hole, four times the integral of `(5 - y) (r^2 - y^2)^(1/2)` from 0 to 5 at a radius `r` of 10.
#[test]
fn a_floor_raised_past_a_grooves_fold_leaves_a_dam() {
    let v = polygon(&[
        [15.0, 21.0],
        [15.0, 20.0],
        [20.0, 15.0],
        [25.0, 20.0],
        [25.0, 21.0],
    ]);
    let along = frame([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let groove = extrude_in(&along, v, vec![], 0.0, 42.0);
    let hole = cylinder([20.0, 20.0, 6.0], [0.0, 0.0, 1.0], 10.0, 30.0);
    let b = cut(&cut(&part(), &groove), &hole);
    let at = [20.0, 20.0, 6.0];
    let half = 75.0_f64.sqrt();
    let g = 4.0 * (2.5 * (5.0 * half + 100.0 * asin(0.5)) + (powi(half, 3) - 1000.0) / 3.0);
    let volume = |z: f64| 32000.0 - (25.0 * 40.0 - g) - 100.0 * PI * (20.0 - z);
    assert!(
        rel(vol(&b), volume(6.0)) < 1e-10,
        "{} {}",
        vol(&b),
        volume(6.0)
    );
    builds("groove", &b, at, 5.0, 500.0 * PI);
    for h in [10.0, 12.0] {
        // The hole parts each side of the groove in two.
        let over = [3.0, 37.0].map(|x| [[x, 17.0, 18.0], [x, 23.0, 18.0]]);
        stands_over("groove", &b, at, (h, 100.0 * PI * h), over.as_flattened());
    }
}

/// A bar along y of the section `[x, z]`, 40 long.
fn bar(section: &[[f64; 2]]) -> Brep {
    let along = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&along, polygon(section), vec![], -40.0, 0.0)
}

/// A bar 40 wide with a wall `x = x0 - a (z - 16)` from a level at 12 up to its top at 20.
fn steep(x0: f64, a: f64) -> Brep {
    bar(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 12.0],
        [x0 + 4.0 * a, 12.0],
        [x0 - 4.0 * a, 20.0],
        [0.0, 20.0],
    ])
}

/// A slope a thousandth off upright that the hole reaches at 16. The floor at 17 is out over it by 1e-3, at 18 by
/// 2e-3, a hundred times the resolution and more: said on both sides of a thousandth, and of a spline copy.
#[test]
fn a_floor_out_over_a_very_steep_slope_says_so() {
    let (at, a) = ([32.0, 20.0, 6.0], 25.0 * PI);
    for lean in [0.00101, 0.00099] {
        let b = hole(&steep(37.0, lean), [32.0, 20.0]);
        let over = [[37.0 + 3.0 * lean, 3.0, 13.0]];
        builds("steep", &b, at, 9.9, a * 9.9);
        for h in [11.0, 12.0] {
            stands_over("steep", &b, at, (h, a * h), &over);
            stands_over("steep spline", &splined(&b), at, (h, a * h), &over);
        }
    }
}

/// The hole across a wall over a level at 12. The floor at 18 is out over the level. An upright wall is not under it, nor
/// one that leans out by 6e-6 between the level and the floor, less than the resolution. One that leans out by 2.4e-5 is.
#[test]
fn an_upright_wall_is_not_under_the_floor() {
    let (at, a) = ([32.0, 20.0, 6.0], 25.0 * PI);
    let level = [38.0, 3.0, 12.0];
    for (lean, under) in [(0.0, false), (1e-6, false), (4e-6, true)] {
        let b = hole(&steep(36.0, lean), [32.0, 20.0]);
        // The hole parts the wall in two.
        let all = [level, [36.0, 3.0, 16.0], [36.0, 37.0, 16.0]];
        let over = if under { &all[..] } else { &all[..1] };
        for h in [11.0, 12.0] {
            stands_over("wall", &b, at, (h, a * h), over);
        }
    }
}

/// A round hole under a ridge at 18. Level with the ridge its floor has come out whole and stands on both slopes, `4 * 5^3 / 3`
/// over them: said as a hair lower.
#[test]
fn a_floor_come_out_whole_on_a_ridge_says_so() {
    let ridge = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [32.0, 18.0],
        [24.0, 10.0],
        [0.0, 10.0],
    ];
    let (b, at) = (hole(&bar(&ridge), [32.0, 20.0]), [32.0, 20.0, 6.0]);
    let over = [[36.0, 3.0, 14.0], [28.0, 3.0, 14.0]];
    for h in [11.99, 12.0] {
        stands_over("ridge", &b, at, (h, 25.0 * PI * h), &over);
    }
}

/// A square hollow, its corners 6 from the middle, in a top that falls by a fifth: its rim goes from 12.4 to 14.8. Come out
/// whole there, a hair higher and well above, its floor stands over the slope as before.
#[test]
fn a_floor_well_above_a_slope_still_says_so() {
    let all = bar(&[[0.0, 0.0], [40.0, 0.0], [40.0, 12.0], [0.0, 20.0]]);
    let square = polygon(&[[38.0, 20.0], [32.0, 26.0], [26.0, 20.0], [32.0, 14.0]]);
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let b = cut(&all, &extrude_in(&up, square, vec![], 6.0, 45.0));
    let (at, floor) = ([32.0, 20.0, 6.0], face_at(&b, [32.0, 20.0, 6.0]));
    let slope = face_at(&b, [10.0, 3.0, 18.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for h in [8.8, 8.8001, 9.0, 14.0, 24.0] {
            let settings = Settings::new().with_proofs(proofs);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = offset_faces(&b, &[(floor, mm(h))], Join::Extend, &mut cx).unwrap();
            let volume = vol(&b) + 72.0 * h;
            assert!(rel(vol(&made.body), volume) < 1e-9, "{h} {proofs:?}");
            sound(&format!("{h} {proofs:?}"), &made.body);
            assert_eq!(passed(&b, at, &made.report.warnings), [slope], "{h}");
        }
    }
}

/// Come out whole over a step, the floor still stands out over the lower level. The upper one it has climbed.
#[test]
fn a_floor_come_out_whole_over_a_step_names_the_lower_level() {
    let lower = block([32.0, -1.0, 14.0], [9.0, 42.0, 7.0]);
    let b = pocket(&cut(&part(), &lower), [14.0, 26.0]);
    for h in [14.1, 18.0] {
        let over = [[38.0, 3.0, 14.0]];
        stands_over("step", &b, [30.0, 20.0, 6.0], (h, 144.0 * h), &over);
    }
}

/// A level rim is climbed as one: the block's top, and the foot of a pit wider than the hole, its side a cone.
#[test]
fn a_floor_come_out_whole_on_a_level_rim_says_nothing() {
    let at = [32.0, 20.0, 6.0];
    let (b, h) = (hole(&part(), [32.0, 20.0]), 16.0);
    let floor = face_at(&b, at);
    let tool = cylinder([32.0, 20.0, 14.0], [0.0, 0.0, 1.0], 11.0, 7.0);
    let pit = chamfer(&tool, &[[43.0, 20.0, 14.0]], 5.0);
    let wide = hole(
        &cut(&block([0.0; 3], [50.0, 40.0, 20.0]), &pit),
        [32.0, 20.0],
    );
    for (what, b, floor) in [("block", &b, floor), ("pit", &wide, face_at(&wide, at))] {
        let settings = Settings::new();
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = direct::move_faces(b, &[floor], Motion::Offset(mm(h)), &mut cx).unwrap();
        let volume = vol(b) + 25.0 * PI * h;
        assert!(rel(vol(&made.body), volume) < 1e-9, "{what}");
        assert_eq!(passed(b, at, &made.report.warnings), [], "{what}");
    }
}
