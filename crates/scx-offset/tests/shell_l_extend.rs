// Written for solidcorex. Apache-2.0.
//! An L prism shelled inward with extended joins (row PF6299, SolidCraft peer APP-2; design
//! review zzRG): the outline (0,0) (40,0) (40,15) (w2,15) (w2,30) (0,30) extruded from z 0 to
//! 20, legs 15 and `w2` wide, shelled closed and open at its top (the face z = 20).
//!
//! Extending the walls of the reentrant edge puts the cavity's inner corner at (w2-t, 15-t):
//! its section is the union of [t,40-t] x [t,15-t] and [t,w2-t] x [t,30-t], and its height is
//! 20-2t closed, 20-t open (closed forms below). With `w2 = 15` both legs close together at
//! t = 7.5, the meeting thickness; the cavity's full signed width is w = 15 - 2t. One
//! behaviour by w and the zone Z (PF6010):
//! - w >= Z (at +Z too): the shell builds, Full clean, its volume the closed form's;
//! - -Z < w < Z where the whole cavity holds no ball of diameter Z: the walls meet and the
//!   cavity is gone: the body returned (16500 mm^3) with `PickNotHonoured { ShellWallsMeet }`
//!   on the open face, one `CavityGone` on the solid region with none open. Neither leg alone
//!   decides it (zzRN): a ball straddles the two at their elbow, its radius `r` from the
//!   strips' width solving `r = sqrt 2 (w - r)`, so the cavity is gone only for
//!   `w < (2 + sqrt 2) Z / 4` (0.853553 Z); from there to Z it survives (built, or refused
//!   by name, never the body returned);
//! - w <= -Z (at -Z, at 8, at 8.8): refused `WallTooThin { face: None, room, asked, Room }`,
//!   the room two zones short of the meeting thickness (every room offered builds, zzJN Q2),
//!   not the room test's `NoRoom` (its sampled `deepest` is the inscribed ball's 8.787 of a
//!   rounded corner, not the extended walls').
//!
//! The whole cavity is measured before it is declared gone (zzRG 3): with a wider second leg
//! (`w2 = 20`) the first leg's closure leaves the second's cavity, and the shell builds it.
//!
//! Before PF6299 every wall from 7.5 to 8.78 was refused `NoSolid` (the offset of a body of
//! planes that is no convex solid was not measured), and 8.8 and 9 `NoRoom`.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Done, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_num::error::ErrorKind;
use scx_offset::{Join, OffsetError, Shelled, WallLimit, shell};

use crate::sc_b11::{extrude_xy, face_at, mm, polygon, rel, sound, vol, with_cx};

/// The L prism, its second leg `w2` wide.
fn l_prism(w2: f64) -> Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 15.0],
            [w2, 15.0],
            [w2, 30.0],
            [0.0, 30.0],
        ]),
        0.0,
        20.0,
    )
}

/// The open faces: the top, or none.
fn opened(b: &Brep, open: bool) -> Vec<FaceId> {
    if open {
        vec![face_at(b, [5.0, 5.0, 20.0])]
    } else {
        Vec::new()
    }
}

fn shelled(b: &Brep, open: bool, t: f64) -> Result<Done<Shelled>, OffsetError> {
    let faces = opened(b, open);
    with_cx(|cx| shell(b, &faces, mm(-t), Join::Extend, cx))
}

/// The closed-form volume of the cavity of the L prism (second leg `w2 >= 15`) shelled `t`:
/// the union of the legs' moved rectangles (their overlap counted once), times its height.
fn cavity(w2: f64, t: f64, open: bool) -> f64 {
    let pos = |x: f64| x.max(0.0);
    let first = pos(40.0 - 2.0 * t) * pos(15.0 - 2.0 * t);
    let second = pos(w2 - 2.0 * t) * pos(30.0 - 2.0 * t);
    let overlap = pos(w2 - 2.0 * t) * pos(15.0 - 2.0 * t);
    let height = if open { 20.0 - t } else { 20.0 - 2.0 * t };
    (first + second - overlap) * pos(height)
}

/// The body less the closed-form cavity, Full clean.
fn builds(case: &str, w2: f64, open: bool, t: f64) {
    let b = l_prism(w2);
    let made = shelled(&b, open, t).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &made.body);
    let want = vol(&b) - cavity(w2, t, open);
    assert!(
        rel(vol(&made.body), want) < 1e-9,
        "{case}: {} vs {want}",
        vol(&made.body)
    );
}

/// The body returned whole (16500 mm^3, every face kept), warned on the open face, or on the
/// solid region with none open.
fn gone(case: &str, open: bool, t: f64) {
    let b = l_prism(15.0);
    let made = shelled(&b, open, t).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let want: Vec<Warning> = if open {
        vec![Warning {
            entity: Entity::Face(face_at(&b, [5.0, 5.0, 20.0])),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::ShellWallsMeet,
            },
        }]
    } else {
        vec![Warning {
            entity: Entity::Region(b.regions().find(|r| r.is_solid()).unwrap().id()),
            kind: WarningKind::CavityGone,
        }]
    };
    let warned: Vec<Warning> = made
        .report
        .warnings
        .iter()
        .filter(|w| !matches!(w.kind, WarningKind::Sampled { .. }))
        .copied()
        .collect();
    assert_eq!(warned, want, "{case}");
    assert_eq!(made.body.faces().count(), b.faces().count(), "{case}");
    assert!((vol(&made.body) - 16500.0).abs() < 1e-9, "{case}");
}

/// Refused `WallTooThin` with no face, the room two zones short of the meeting thickness
/// 7.5 and the wall asked; the shell at that room builds the closed form's cavity.
fn crossed(case: &str, open: bool, t: f64) {
    let b = l_prism(15.0);
    let zone = b.resolution().zone().mm();
    let e = shelled(&b, open, t)
        .err()
        .unwrap_or_else(|| panic!("{case}: built"));
    assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e:?}");
    let OffsetError::WallTooThin {
        face: None,
        room,
        asked,
        limit: WallLimit::Room,
    } = e
    else {
        panic!("{case}: {e:?}");
    };
    assert!(
        (room.mm() - (7.5 - 2.0 * zone)).abs() <= 1e-12,
        "{case}: {room:?}"
    );
    assert_eq!(asked.mm(), t, "{case}");
    builds(&format!("{case} room"), 15.0, open, room.mm());
}

/// The walls whose width `w = 15 - 2t` is the zone `w0` (`+Z` or `-Z`) or just past it into
/// the band: `7.5 - t` and `w0 / 2` are compared exactly (both doubles, the difference exact
/// by Sterbenz).
fn edges(zone: f64) -> (f64, f64) {
    let mut plus = 7.5 - zone / 2.0;
    while 7.5 - plus < zone / 2.0 {
        plus = plus.next_down();
    }
    while 7.5 - plus.next_up() >= zone / 2.0 {
        plus = plus.next_up();
    }
    let mut minus = 7.5 + zone / 2.0;
    while minus - 7.5 < zone / 2.0 {
        minus = minus.next_up();
    }
    while minus.next_down() - 7.5 >= zone / 2.0 {
        minus = minus.next_down();
    }
    (plus, minus)
}

#[test]
fn a_wall_under_the_meeting_builds() {
    for open in [false, true] {
        builds(&format!("7.4 open {open}"), 15.0, open, 7.4);
    }
    // the peer's volumes
    assert!((cavity(15.0, 7.4, false) - 41.808).abs() < 1e-9);
    assert!((cavity(15.0, 7.4, true) - 101.304).abs() < 1e-9);
}

#[test]
fn the_band_edges_build_and_refuse() {
    let zone = l_prism(15.0).resolution().zone().mm();
    let (plus, minus) = edges(zone);
    for open in [false, true] {
        // w = +Z: the surviving cavity's route, not gone. A cavity one zone thick is inside
        // the margin a room offered keeps clear (`room`: two zones short of the meeting): its
        // walls' gate leaves the two faces one zone apart undecided on its budget, so it is
        // refused by that name (today), never a defect nor the body returned; where it
        // builds, it builds the closed form. Two zones on, it builds.
        let case = format!("+Z ({plus}) open {open}");
        match shelled(&l_prism(15.0), open, plus) {
            Err(OffsetError::FacesUndecided { .. }) => {}
            Ok(made) if made.report.warnings.is_empty() => builds(&case, 15.0, open, plus),
            other => panic!("{case}: {:?}", other.map(|d| d.report)),
        }
        builds(&format!("+2Z open {open}"), 15.0, open, 7.5 - zone);
        // w = -Z: refused naming the room
        crossed(&format!("-Z ({minus}) open {open}"), open, minus);
    }
}

#[test]
fn walls_within_the_zone_of_the_meeting_are_gone() {
    let zone = l_prism(15.0).resolution().zone().mm();
    let (_, minus) = edges(zone);
    for open in [false, true] {
        for t in [
            7.5 - 0.4 * zone,
            7.5 - zone / 4.0,
            7.5,
            7.5 + zone / 4.0,
            minus.next_down(),
        ] {
            gone(&format!("{t} open {open}"), open, t);
        }
    }
}

#[test]
fn walls_past_the_meeting_name_its_room() {
    for open in [false, true] {
        for t in [8.0, 8.8, 9.0] {
            crossed(&format!("{t} open {open}"), open, t);
        }
    }
}

#[test]
fn a_wider_second_leg_survives_the_first_legs_closure() {
    // at 8 the first leg (15 wide) has closed; the second (20 wide) keeps [8,12] x [8,22]
    assert!((cavity(20.0, 8.0, false) - 224.0).abs() < 1e-9);
    assert!((cavity(20.0, 8.0, true) - 672.0).abs() < 1e-9);
    for open in [false, true] {
        builds(&format!("w2 20 at 8 open {open}"), 20.0, open, 8.0);
    }
}

/// Not gone: built (the closed form), or refused by name; never the body returned.
fn kept(case: &str, open: bool, t: f64) {
    match shelled(&l_prism(15.0), open, t) {
        Ok(made) => {
            let case = format!("{case}: {:?}", made.report);
            assert!(made.report.warnings.is_empty(), "{case}");
            builds(&case, 15.0, open, t);
        }
        Err(e) => assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e:?}"),
    }
}

/// zzRN: the strips of width `w` either side of the elbow each hold no ball of diameter Z
/// under w = Z, but the elbow holds one from `w = (2 + sqrt 2) Z / 4` (0.853553 Z): a ball
/// at (0.52 Z, 0.52 Z) from the cavity's outer corner at w = 0.9 Z has diameter 1.04 Z. Gone
/// at 0.8 Z and 0.85 Z, kept at 0.86 Z, 0.9 Z and 0.99 Z, for both openings.
#[test]
fn the_elbow_keeps_a_ball_neither_leg_holds() {
    let zone = l_prism(15.0).resolution().zone().mm();
    for open in [false, true] {
        for w in [0.8, 0.85] {
            gone(&format!("w {w} Z open {open}"), open, 7.5 - w * zone / 2.0);
        }
        for w in [0.86, 0.9, 0.99] {
            kept(&format!("w {w} Z open {open}"), open, 7.5 - w * zone / 2.0);
        }
    }
}

/// Past the wider leg's meeting (10) its walls cross too. Closed, the room 10 - 2Z is offered
/// and builds. Open, no room is offered (row PF6302, zzRN: at that room the open shell's
/// local replacement builds the leg inside out, `Orientation(Inward)`; the pin builds it):
/// a refusal by name.
#[test]
fn past_the_wider_legs_meeting_the_room_waits_on_its_build() {
    let b = l_prism(20.0);
    let zone = b.resolution().zone().mm();
    let e = shelled(&b, false, 11.0).err().unwrap();
    let OffsetError::WallTooThin {
        face: None,
        room,
        limit: WallLimit::Room,
        ..
    } = e
    else {
        panic!("closed: {e:?}");
    };
    assert!((room.mm() - (10.0 - 2.0 * zone)).abs() <= 1e-12, "{room:?}");
    builds("w2 20 closed room", 20.0, false, room.mm());
    let e = shelled(&b, true, 11.0).err().unwrap();
    assert_eq!(e.kind(), ErrorKind::Refused, "open: {e:?}");
    assert!(!matches!(e, OffsetError::WallTooThin { .. }), "open: {e:?}");
}
