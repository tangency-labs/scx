// Written for solidcorex. Apache-2.0.
//! The floor of a hollow raised past the lowest place of a rim that a chamfer or a round leads down to
//! (row PF12012). Beside a round wall the part of the raised floor past the rim stood outside the
//! chamfer as a wedge, on a clean body and unsaid. It is refused by name. Below the rim the move is
//! made, and so is the dam a floor leaves across a groove. Beside flat walls the floor ends on the
//! chamfer, as before. A floor level with the block's top leaves nothing of the hollow, and is refused
//! the same where the rim slopes.
//!
//! **Truth.** By hand: a floor of area `a` raised by `h` in its hollow adds `a h`. One 12 long and
//! 12 wide, the last `d` of it under the plane of a chamfer at 45 degrees, adds `6 d^2` less.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::fmath::{asin, powi};
use scx_offset::{Join, OffsetError, direct, offset_faces};

use crate::sc_b12::{
    block, chamfer, cut, cylinder, extrude_in, face_at, fillet, frame, mm, polygon, rel, sound, vol,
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

/// `b`'s floor at `at` raised by `h`, by Offset Face and by the direct move, in both proof modes.
fn raised(b: &Brep, at: [f64; 3], h: f64) -> Vec<(String, Result<Brep, OffsetError>)> {
    let floor = face_at(b, at);
    let mut made = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let by = offset_faces(b, &[(floor, mm(h))], Join::Extend, &mut cx).map(|d| d.body);
        made.push((format!("offset by {h}, {proofs:?}"), by));
        let to = Motion::Offset(mm(h));
        let by = direct::move_faces(b, &[floor], to, &mut cx).map(|d| d.body);
        made.push((format!("moved by {h}, {proofs:?}"), by));
    }
    made
}

/// `b` with its floor raised by `h` has `more` than before.
fn builds(what: &str, b: &Brep, at: [f64; 3], h: f64, more: f64) {
    for (how, made) in raised(b, at, h) {
        let made = made.unwrap_or_else(|e| panic!("{what} {how}: {e:?}"));
        let (got, want) = (vol(&made), vol(b) + more);
        assert!(rel(got, want) < 1e-9, "{what} {how}: {got} for {want}");
        sound(&format!("{what} {how}"), &made);
    }
}

/// Refused with the moved floor named.
fn refused(what: &str, b: &Brep, at: [f64; 3], h: f64) {
    for (how, made) in raised(b, at, h) {
        match made {
            Ok(b) => panic!("{what} {how}: built, {}", vol(&b)),
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::PastRim { faces, .. },
            )))) => assert_eq!(faces, [face_at(b, at)], "{what} {how}"),
            Err(e) => panic!("{what} {how}: {e:?}"),
        }
    }
}

/// A round hole of radius 5 under one chamfer: its rim is lowest at 13, 7 over the floor. On the rim
/// itself the move is right or refused.
#[test]
fn a_holes_floor_past_the_rim_a_chamfer_leads_down_to_is_refused() {
    let (b, at) = (hole(&bevelled(), [32.0, 20.0]), [32.0, 20.0, 6.0]);
    for h in [1.0, 6.9] {
        builds("chamfer", &b, at, h, 25.0 * PI * h);
    }
    for (how, made) in raised(&b, at, 7.0) {
        if let Ok(made) = made {
            assert!(rel(vol(&made), vol(&b) + 175.0 * PI) < 1e-9, "{how}");
        }
    }
    // At 14 it is level with the top.
    for h in [7.1, 8.0, 10.0, 13.0, 13.9, 14.0] {
        refused("chamfer", &b, at, h);
    }
}

/// The same under a round of 10: the rim is lowest at `10 + 51^(1/2)`, 11.14 over the floor.
#[test]
fn a_holes_floor_past_the_rim_a_round_leads_down_to_is_refused() {
    let (b, at) = (hole(&rounded(), [32.0, 20.0]), [32.0, 20.0, 6.0]);
    for h in [1.0, 11.0] {
        builds("round", &b, at, h, 25.0 * PI * h);
    }
    for h in [11.3, 12.0, 13.0, 13.9] {
        refused("round", &b, at, h);
    }
    for (how, made) in raised(&b, at, 14.0) {
        assert!(made.is_err(), "round {how}: built");
    }
}

/// The same under a cove of 10, hollow about the line where the block's top and side met: `20 - (100 - 9)^(1/2)`
/// at its lowest, 4.46 over the floor.
#[test]
fn a_holes_floor_past_the_rim_a_cove_leads_down_to_is_refused() {
    let (b, at) = (hole(&coved(), [32.0, 20.0]), [32.0, 20.0, 6.0]);
    for h in [1.0, 4.4] {
        builds("cove", &b, at, h, 25.0 * PI * h);
    }
    for h in [4.6, 6.0, 10.0, 13.0, 13.9, 14.0] {
        refused("cove", &b, at, h);
    }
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
    for h in [5.0, 8.0, 12.0] {
        builds("round groove", &b, [20.0, 20.0, 6.0], h, 100.0 * PI * h);
    }
}

/// `b` with a slot 10 wide from its side x = 0 to a round end about x = 32, its floor at 6.
fn slotted(b: &Brep) -> Brep {
    let slot = block([-1.0, 15.0, 6.0], [33.0, 10.0, 30.0]);
    cut(&hole(b, [32.0, 20.0]), &slot)
}

/// A slot with a round end under the chamfer, open at the side x = 0. From 12 up the rim's end is between its flat
/// walls, the round one past it whole.
#[test]
fn a_round_ended_slots_floor_past_the_rim_is_refused() {
    let b = slotted(&bevelled());
    let (at, floor) = ([20.0, 20.0, 6.0], 320.0 + 12.5 * PI);
    for h in [1.0, 6.9] {
        builds("slot", &b, at, h, floor * h);
    }
    for h in [7.1, 9.0, 11.0, 13.0, 13.9, 14.0] {
        refused("slot", &b, at, h);
    }
    let b = slotted(&rounded());
    builds("slot, round", &b, at, 11.0, floor * 11.0);
    for h in [11.3, 13.0, 13.9, 14.0] {
        refused("slot, round", &b, at, h);
    }
    refused("slot, cove", &slotted(&coved()), at, 14.0);
}

/// A round hole where two chamfers of 10 meet: its rim is lowest at 13, on each of them.
#[test]
fn a_holes_floor_past_the_rim_two_chamfers_lead_down_to_is_refused() {
    let all = chamfer(&part(), &[[40.0, 20.0, 20.0], [20.0, 40.0, 20.0]], 10.0);
    let (b, at) = (hole(&all, [32.0, 32.0]), [32.0, 32.0, 6.0]);
    for h in [1.0, 6.9] {
        builds("two chamfers", &b, at, h, 25.0 * PI * h);
    }
    for h in [7.1, 8.0, 10.0] {
        refused("two chamfers", &b, at, h);
    }
}

/// Flat walls: the far wall ends on the chamfer at 14, 8 over the floor. Past that the floor ends on the
/// chamfer's plane, in the hollow and out of it.
#[test]
fn a_pockets_floor_past_the_rim_ends_on_the_chamfer() {
    let (b, at) = (pocket(&bevelled(), [14.0, 26.0]), [30.0, 20.0, 6.0]);
    for h in [1.0, 7.9, 8.1, 9.0, 12.0, 13.9, 16.0] {
        let past = (h - 8.0_f64).max(0.0);
        builds("pocket", &b, at, h, 144.0 * h - 6.0 * past * past);
    }
}

/// The pocket under the round and under the cove, raised level with the block's top, where they start: filled, or
/// refused.
#[test]
fn a_pockets_floor_raised_to_where_the_round_starts_leaves_no_wedge() {
    for all in [rounded(), coved()] {
        for (how, made) in raised(&pocket(&all, [14.0, 26.0]), [30.0, 20.0, 6.0], 14.0) {
            if let Ok(made) = made {
                assert!(rel(vol(&made), vol(&all)) < 1e-9, "{how}: {}", vol(&made));
            }
        }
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
    for h in [5.0, 10.0, 12.0] {
        builds("groove", &b, at, h, 100.0 * PI * h);
    }
}
