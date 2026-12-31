// Written for solidcorex. Apache-2.0.
//! Inward shells whose walls meet across the cavity (row PF6010, found by SolidCraft's peer
//! review of PF5918; design review zzJN): a 4 x 60 x 10 box opened at its top (or top and
//! bottom, or closed) and a tube of 4 mm wall (radii 8 and 12, 10 tall) opened at one end or
//! closed, each shelled 2 mm and either side of it. One behaviour on every route, by the
//! cavity's full signed width `width` (closed forms below):
//! - `width >= zone`: the shell builds, Full clean, its volume the closed form's;
//! - `|width| < zone` (the walls meet, exactly at 2 mm, or within the zone either way): the
//!   cavity is thinner than the resolution and gone (the owner's 12-12 ruling): the body
//!   returned with `PickNotHonoured { ShellWallsMeet }` on each open face, `CavityGone` on the
//!   solid region with none open;
//! - `width <= -zone` (the walls cross, by a zone or 0.2 mm): refused by name, never the body
//!   returned and never a defect; where the room is known in closed form `WallTooThin` names
//!   it, two zones short of the walls' meeting, and that wall builds the closed form's cavity.
//!
//! The body comes back gone only where a certificate shows the whole cavity within the zone of
//! gone (the convex reach's inscribed ball, the rod's and the tube's closed forms, the union
//! of a planar body's terms: the U channel, PF6299). A local contact does not (zzJN Q1, Q3):
//! a cone ring whose walls meet keeps the refusal, as do the controls below whose walls meet in one place while they cross by 1 mm in
//! another, or a cavity survives elsewhere.
//!
//! Before PF6010 the tube at 2 mm came back whole with no warning (the regions route dropped
//! its empty cavity), the tube past 2 mm was a defect (its offset built inside out), and the
//! box's room named the wall at which its walls meet.
//!
//! The pin (64e7045992) builds each at 1.9 mm to the same volumes and refuses each at 2 and
//! 2.1 mm (`WallLeavesNoRoom` for the box and the tube, `WallsMeetAcross` and `Unsound` for the
//! U); scx's answer at the meeting itself is the 12-12 ruling's, not the pin's.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, NotHonoured, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::units::Resolution;
use scx_offset::{Join, OffsetError, Shelled, WallLimit, shell};

use crate::sc_b11::{at, block, cut, cylinder, face_at, mm, rel, sound, union, vol, with_cx};

/// The walls either side of the meeting at 2 mm: built, gone (a quarter zone under, at, a
/// quarter zone over) and crossing (a zone over, 0.2 mm over).
fn walls(zone: f64) -> [(f64, Band); 6] {
    [
        (1.9, Band::Builds),
        (2.0 - zone / 4.0, Band::Gone),
        (2.0, Band::Gone),
        (2.0 + zone / 4.0, Band::Gone),
        (2.0 + zone, Band::Crossed),
        (2.1, Band::Crossed),
    ]
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Band {
    Builds,
    Gone,
    Crossed,
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Done<Shelled>, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx))
}

fn solid_region(b: &Brep) -> Entity {
    Entity::Region(b.regions().find(|r| r.is_solid()).unwrap().id())
}

/// The warnings other than sampling notes.
fn warned(made: &Done<Shelled>) -> Vec<Warning> {
    made.report
        .warnings
        .iter()
        .filter(|w| !matches!(w.kind, WarningKind::Sampled { .. }))
        .copied()
        .collect()
}

/// The body returned whole, warned on each open face (or its solid region with none open),
/// each warning's entity and kind checked, and their number.
fn gone(case: &str, b: &Brep, open: &[FaceId], made: &Done<Shelled>) {
    let want: Vec<Warning> = if open.is_empty() {
        vec![Warning {
            entity: solid_region(b),
            kind: WarningKind::CavityGone,
        }]
    } else {
        open.iter()
            .map(|&f| Warning {
                entity: Entity::Face(f),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::ShellWallsMeet,
                },
            })
            .collect()
    };
    assert_eq!(warned(made), want, "{case}");
    assert_eq!(made.body.faces().count(), b.faces().count(), "{case}");
    assert!(rel(vol(&made.body), vol(b)) < 1e-12, "{case}");
}

/// A refusal, never the body returned nor a defect.
fn refused(case: &str, made: Result<Done<Shelled>, OffsetError>) -> OffsetError {
    let e = made.err().unwrap_or_else(|| panic!("{case}: built"));
    assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e:?}");
    e
}

/// A refusal naming the room `want` (the face whose collapse sets it, or none where the walls'
/// meeting does, is not read here), and the shell at
/// that room building the cavity `cavity(room)` of `b` (zzJN Q2: every room offered builds).
fn names_room(
    case: &str,
    b: &Brep,
    e: &OffsetError,
    want: f64,
    cavity: &dyn Fn(f64) -> f64,
    shell_at: &dyn Fn(f64) -> Result<Done<Shelled>, OffsetError>,
) {
    let OffsetError::WallTooThin {
        room,
        limit: WallLimit::Room,
        ..
    } = *e
    else {
        panic!("{case}: {e:?}");
    };
    assert!((room.mm() - want).abs() <= 1e-12, "{case}: {room:?}");
    let built = shell_at(room.mm()).unwrap_or_else(|e| panic!("{case} room: {e:?}"));
    assert!(warned(&built).is_empty(), "{case} room: {:?}", built.report);
    // nothing found by the full check (a lining four zones from its wall may leave a pair of
    // faces undecided on the check's budget: the tube's at its room)
    let found = with_cx(|cx| scx_check::check(&built.body, cx, scx_check::Scope::Full).unwrap());
    assert!(
        found.list.is_empty() && found.class == scx_check::Class::Solid,
        "{case} room: {found:?}"
    );
    let want = vol(b) - cavity(room.mm());
    assert!(
        rel(vol(&built.body), want) < 1e-9,
        "{case} room: {} vs {want}",
        vol(&built.body)
    );
}

/// Each band of one body: `cavity(t)` the closed-form volume of the cavity a wall `t < 2`
/// leaves; `room` the wall a crossing's refusal names.
fn bands(case: &str, b: &Brep, open: &[FaceId], cavity: impl Fn(f64) -> f64, room: f64) {
    let zone = b.resolution().zone().mm();
    let whole = vol(b);
    for (t, band) in walls(zone) {
        let case = format!("{case} wall {t}");
        let made = shelled(b, open, t);
        match band {
            Band::Builds => {
                let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &made.body);
                let want = whole - cavity(t);
                assert!(
                    rel(vol(&made.body), want) < 1e-9,
                    "{case}: {} vs {want}",
                    vol(&made.body)
                );
            }
            Band::Gone => gone(
                &case,
                b,
                open,
                &made.unwrap_or_else(|e| panic!("{case}: {e:?}")),
            ),
            Band::Crossed => {
                let e = refused(&case, made);
                names_room(&case, b, &e, room, &cavity, &|w| shelled(b, open, w));
            }
        }
    }
}

#[test]
fn a_box_four_wide_shelled_two_has_its_walls_meet() {
    let b = block([0.0; 3], [4.0, 60.0, 10.0]);
    let zone = b.resolution().zone().mm();
    let top = face_at(&b, [2.0, 30.0, 10.0]);
    let bottom = face_at(&b, [2.0, 30.0, 0.0]);
    let cavity = |t: f64| (4.0 - 2.0 * t) * (60.0 - 2.0 * t) * (10.0 - t);
    bands("box open", &b, &[top], cavity, 2.0 - 2.0 * zone);
    // two openings: each named
    let through = |t: f64| (4.0 - 2.0 * t) * (60.0 - 2.0 * t) * 10.0;
    bands(
        "box open twice",
        &b,
        &[top, bottom],
        through,
        2.0 - 2.0 * zone,
    );
    let closed = |t: f64| (4.0 - 2.0 * t) * (60.0 - 2.0 * t) * (10.0 - 2.0 * t);
    bands("box closed", &b, &[], closed, 2.0 - 2.0 * zone);
}

#[test]
fn a_tube_of_four_mm_wall_shelled_two_has_its_walls_meet() {
    let b = tube(10.0);
    let zone = b.resolution().zone().mm();
    let top = face_at(&b, [10.0, 0.0, 10.0]);
    // the annulus `8 + t .. 12 - t`: `(12 - t)^2 - (8 + t)^2 = 20 (4 - 2 t)`
    let open = |t: f64| PI * 20.0 * (4.0 - 2.0 * t) * (10.0 - t);
    bands("tube open", &b, &[top], open, 2.0 - 2.0 * zone);
    let closed = |t: f64| PI * 20.0 * (4.0 - 2.0 * t) * (10.0 - 2.0 * t);
    bands("tube closed", &b, &[], closed, 2.0 - 2.0 * zone);
}

/// The tube of radii 8 and 12 from `z = 0` to `h`.
fn tube(h: f64) -> Brep {
    cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 12.0, h),
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 8.0, h + 2.0),
    )
}

/// zzJN Q1's control: a closed tube 3 tall whose radial walls meet exactly at 2 mm while its
/// end walls cross by 1 mm. The crossed dimension rules: no cavity, refused naming the room of
/// the end walls' meeting (1.5 mm), never the body returned as gone.
#[test]
fn a_tube_whose_radial_walls_meet_while_its_ends_cross_is_refused() {
    let b = tube(3.0);
    let zone = b.resolution().zone().mm();
    let cavity = |t: f64| PI * 20.0 * (4.0 - 2.0 * t) * (3.0 - 2.0 * t);
    let e = refused("short tube", shelled(&b, &[], 2.0));
    names_room("short tube", &b, &e, 1.5 - 2.0 * zone, &cavity, &|w| {
        shelled(&b, &[], w)
    });
}

/// zzJN Q2's control: a 20 x 20 x 4 box open at its top shelled 4.1. Its bottom wall and the
/// opening (which stays) miss by 0.1, so the overshoot is 0.05 and `asked - short` would name
/// 4.05, which still crosses; the walls meet at 4 (the bottom alone moves up to the opening),
/// and the room is two zones short of that, where the shell builds.
#[test]
fn an_open_box_names_the_room_from_the_walls_that_move() {
    let b = block([0.0; 3], [20.0, 20.0, 4.0]);
    let zone = b.resolution().zone().mm();
    let top = face_at(&b, [10.0, 10.0, 4.0]);
    let cavity = |t: f64| (20.0 - 2.0 * t) * (20.0 - 2.0 * t) * (4.0 - t);
    let e = refused("box 4.1", shelled(&b, &[top], 4.1));
    names_room("box 4.1", &b, &e, 4.0 - 2.0 * zone, &cavity, &|w| {
        shelled(&b, &[top], w)
    });
}

/// A body to shell: its name, the body, its open faces and its cavity's closed form.
type Case<'a> = (&'a str, &'a Brep, Vec<FaceId>);

/// `f` under a fresh operation context on a document of the zone `zone`.
fn with_zone<T>(zone: f64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(Resolution::new(mm(zone)).unwrap());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// zzJN Q2's boundaries on the signed width `4 - 2 w` as represented: with a dyadic zone
/// (`2^-16` mm) and dyadic sizes every width below is exact. A width of exactly `+zone`
/// stays (D190, row PF10945): the tube's closed cavity is built, the box's is refused by name
/// (`NoRoom`: the cavity is under the intersection tolerance, row PF6031); one representable wall further (the width under the zone) is gone, as is every
/// width down to one representable wall short of `-zone`; exactly `-zone` is refused naming
/// the room. For the box opened at its top (the convex reach) and the closed tube (its
/// certificate).
#[test]
fn the_bands_hold_at_their_boundaries_on_a_dyadic_zone() {
    let zone: f64 = 1.0 / 65536.0; // 2^-16
    let edge = 2.0 - zone / 2.0; // width +zone
    let past = 2.0 + zone / 2.0; // width -zone
    let walls = [
        (edge, Band::Builds),
        (edge.next_up(), Band::Gone),
        (2.0, Band::Gone),
        (past.next_down(), Band::Gone),
        (past, Band::Crossed),
    ];
    let boxed = with_zone(zone, |cx| {
        scx_make::block(&at([0.0; 3]), [mm(4.0), mm(60.0), mm(10.0)], cx)
            .unwrap()
            .body
    });
    let tubed = with_zone(zone, |cx| {
        let outer = scx_make::cylinder(&at([0.0; 3]), mm(12.0), mm(10.0), cx)
            .unwrap()
            .body;
        let inner = scx_make::cylinder(&at([0.0, 0.0, -1.0]), mm(8.0), mm(12.0), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&outer, &inner, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    assert_eq!(boxed.resolution().zone().mm(), zone);
    let top = face_at(&boxed, [2.0, 30.0, 10.0]);
    let cases: [Case<'_>; 2] = [
        ("dyadic box", &boxed, vec![top]),
        ("dyadic tube", &tubed, vec![]),
    ];
    for (name, b, open) in cases {
        let shell_at = |w: f64| with_zone(zone, |cx| shell(b, &open, mm(-w), Join::Extend, cx));
        for (w, band) in walls {
            let case = format!("{name} wall {w} (width {})", 4.0 - 2.0 * w);
            let made = shell_at(w);
            match band {
                // a cavity exactly the zone wide stays (band 1): the closed one is built
                Band::Builds if open.is_empty() => {
                    let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    assert!(warned(&made).is_empty(), "{case}: {:?}", made.report);
                    let check = with_zone(zone, |cx| {
                        scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap()
                    });
                    assert!(check.is_clean(), "{case}: {check:?}");
                    let cavity = PI * 20.0 * (4.0 - 2.0 * w) * (10.0 - 2.0 * w);
                    let left = vol(b) - vol(&made.body);
                    assert!(
                        (left - cavity).abs() < 1e-3 * cavity,
                        "{case}: {left} {cavity}"
                    );
                    let (want, got) = (PI * 800.0 - cavity, vol(&made.body));
                    assert!((got - want).abs() < 1e-9 * want, "{case}: {got} for {want}");
                }
                // the open one's route builds none under the intersection tolerance: refused by
                // the room test with no number (`NoRoom`, row PF6031), never gone and never the
                // body returned
                Band::Builds => {
                    let e = refused(&case, made);
                    assert!(matches!(e, OffsetError::NoRoom { .. }), "{case}: {e:?}");
                }
                Band::Gone => gone(
                    &case,
                    b,
                    &open,
                    &made.unwrap_or_else(|e| panic!("{case}: {e:?}")),
                ),
                Band::Crossed => {
                    let e = refused(&case, made);
                    let OffsetError::WallTooThin {
                        room,
                        limit: WallLimit::Room,
                        ..
                    } = e
                    else {
                        panic!("{case}: {e:?}");
                    };
                    assert_eq!(room.mm(), 2.0 - 2.0 * zone, "{case}");
                }
            }
        }
    }
}

/// zzKK 2a: the band edges read exactly. The dyadic box opened at its top, 4 x 60 x 10 on a
/// zone `Z = 2^-16`, its `x = 0` face moved to `-d` (`d = 2^-72`; its far face stays at 4):
/// at `w = 2 + Z / 2` its signed width is `-Z + d`, strictly inside gone, not crossed. Moved
/// to `+d` instead, at `w = 2 - Z / 2` its width is `Z - d`, again gone, not a cavity at the
/// zone. Each is the body returned with the walls' warnings, never a refusal.
#[test]
fn a_width_a_hair_inside_a_band_edge_is_read_inside() {
    let zone: f64 = 1.0 / 65536.0; // 2^-16
    let d = 1.0 / 4_722_366_482_869_645_213_696.0; // 2^-72
    for (x, w) in [(-d, 2.0 + zone / 2.0), (d, 2.0 - zone / 2.0)] {
        let b = with_zone(zone, |cx| {
            scx_make::block(&at([x, 0.0, 0.0]), [mm(4.0), mm(60.0), mm(10.0)], cx)
                .unwrap()
                .body
        });
        let top = face_at(&b, [2.0, 30.0, 10.0]);
        let case = format!("box from x {x:e} wall {w}");
        let made = with_zone(zone, |cx| shell(&b, &[top], mm(-w), Join::Extend, cx));
        gone(
            &case,
            &b,
            &[top],
            &made.unwrap_or_else(|e| panic!("{case}: {e:?}")),
        );
    }
}

/// A rod's cavity gone names the rod's wall (rows PF3289, PF3418): `CavityGone` on the wall
/// face with none open, `PickNotHonoured { ShellCavityGone }` on each opening, unlike the
/// meeting walls' `ShellWallsMeet` (zzJN: warning identity). A rod of radius 2 shelled 2.
#[test]
fn a_rod_whose_cavity_is_gone_names_its_wall() {
    let b = cylinder([0.0; 3], [0.0, 0.0, 1.0], 2.0, 10.0);
    let wall = face_at(&b, [2.0, 0.0, 5.0]);
    let top = face_at(&b, [0.0, 0.0, 10.0]);
    let bottom = face_at(&b, [0.0, 0.0, 0.0]);
    let made = shelled(&b, &[], 2.0).unwrap();
    assert_eq!(
        warned(&made),
        [Warning {
            entity: Entity::Face(wall),
            kind: WarningKind::CavityGone,
        }]
    );
    let made = shelled(&b, &[top, bottom], 2.0).unwrap();
    let why = WarningKind::PickNotHonoured {
        why: NotHonoured::ShellCavityGone { face: wall },
    };
    let mut want = vec![
        Warning {
            entity: Entity::Face(top),
            kind: why,
        },
        Warning {
            entity: Entity::Face(bottom),
            kind: why,
        },
    ];
    want.sort();
    let mut got = warned(&made);
    got.sort();
    assert_eq!(got, want);
    assert!(rel(vol(&made.body), vol(&b)) < 1e-12);
}

/// The U channel of 4 mm walls and floor, `len` long along y, its rims open.
fn channel(len: f64) -> (Brep, [FaceId; 2]) {
    // 20 x len x 10, a slot 12 wide and 6 deep along y
    let b = cut(
        &block([0.0; 3], [20.0, len, 10.0]),
        &block([4.0, -1.0, 4.0], [12.0, len + 2.0, 7.0]),
    );
    let rims = [
        face_at(&b, [2.0, len / 2.0, 10.0]),
        face_at(&b, [18.0, len / 2.0, 10.0]),
    ];
    (b, rims)
}

/// A U channel shelled 2, its rims open: its cavity is read whole, the union of its terms'
/// moved sides (row PF6299, zzRG 3: the U is a body of planes that is no convex solid): a
/// strip `4 - 2 t` wide in its legs and floor, wider at the two elbows where they join (zzRN:
/// a ball there straddles leg and floor, its radius `r = sqrt 2 (w - r)` for the width `w`),
/// so it has every band of the box, the gone band ending at `w = (2 + sqrt 2) Z / 4`
/// (0.853553 Z), not Z: built, gone (the positive sample `w = Z / 2`), refused naming the
/// room. Each rim is warned. Before PF6299 no certificate read it whole and walls that met kept the
/// refusal (zzJN Q3: a meeting planar pair alone is local contact). The pin refuses at 2
/// (`WallsMeetAcross`) and 2.1 (`Unsound`).
#[test]
fn a_u_channel_whose_walls_meet_is_read_whole() {
    let (b, rims) = channel(60.0);
    let zone = b.resolution().zone().mm();
    // the U strip `4 - 2 t` wide: two legs `10 - t` tall, the floor `12 + 2 t` between them,
    // along `60 - 2 t`
    let cavity = |t: f64| {
        let w = 4.0 - 2.0 * t;
        (60.0 - 2.0 * t) * (2.0 * w * (10.0 - t) + w * (12.0 + 2.0 * t))
    };
    bands("U open", &b, &rims, cavity, 2.0 - 2.0 * zone);
    // the elbows' boundary: gone at 0.8 Z and 0.85 Z, kept at 0.86 Z and 0.9 Z (built, or
    // refused by name; never the body returned)
    for w in [0.8, 0.85] {
        let t = 2.0 - w * zone / 2.0;
        let case = format!("U w {w} Z");
        gone(
            &case,
            &b,
            &rims,
            &shelled(&b, &rims, t).unwrap_or_else(|e| panic!("{case}: {e:?}")),
        );
    }
    for w in [0.86, 0.9] {
        let t = 2.0 - w * zone / 2.0;
        let case = format!("U w {w} Z");
        match shelled(&b, &rims, t) {
            Ok(made) => {
                assert!(warned(&made).is_empty(), "{case}: {:?}", made.report);
                sound(&case, &made.body);
                assert!(
                    rel(vol(&made.body), vol(&b) - cavity(t)) < 1e-9,
                    "{case}: {}",
                    vol(&made.body)
                );
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e:?}"),
        }
    }
}

/// zzJN Q3's controls: walls meeting in one place are not the cavity gone. A U channel 3 long
/// with its caps closed, whose web and leg walls meet exactly at 2 mm while its caps cross by
/// 1 mm, is refused; a 4 mm rib on a roomy base, whose insets meet inside the rib while the
/// base keeps its cavity, is never the body returned as gone.
#[test]
fn walls_meeting_in_one_place_are_not_the_cavity_gone() {
    let (b, rims) = channel(3.0);
    refused("capped U", shelled(&b, &rims, 2.0));
    let ribbed = union(
        &block([0.0; 3], [40.0, 40.0, 10.0]),
        &block([18.0, 0.0, 10.0], [4.0, 40.0, 6.0]),
    );
    let bottom = face_at(&ribbed, [20.0, 20.0, 0.0]);
    match shelled(&ribbed, &[bottom], 2.0) {
        Ok(made) => {
            assert!(warned(&made).is_empty(), "rib: {:?}", made.report);
            sound("rib", &made.body);
            // the base's cavity, 36 x 36 x 8 open at the bottom; the rib's is flat
            let want = vol(&ribbed) - 36.0 * 36.0 * 8.0;
            assert!(
                rel(vol(&made.body), want) < 1e-9,
                "rib: {} vs {want}",
                vol(&made.body)
            );
        }
        Err(e) => assert_eq!(e.kind(), ErrorKind::Refused, "rib: {e:?}"),
    }
}

fn cone(z: f64, r: [f64; 2], h: f64) -> Brep {
    with_cx(|cx| {
        scx_make::cone(&at([0.0, 0.0, z]), [mm(r[0]), mm(r[1])], mm(h), cx)
            .unwrap()
            .body
    })
}

/// A ring between two cones at 45 degrees, 4 mm apart square to them, opened at its top or
/// closed: no certificate reads it, so it builds at 1.9 and its walls meeting at 2 mm (a
/// quarter zone under or exactly) keep a refusal: the offset finds them touching and the
/// regions route an empty cavity, local evidence only (zzJN Q1; it came back whole with no
/// warning before PF6010). Its section is a parallelogram, so the cavity a wall `t < 2`
/// leaves is the parallelogram `sqrt 2 (4 - 2 t)` wide radially from `z = t` (closed: to
/// `10 - t`), revolved about its centroid (Pappus). Walls crossing here are refused (row
/// PF6018, `shell_walls_cross`; a defect before, the ring built inside out). The same ring 3 tall
/// and closed, its ends crossing by 1 mm where its cones' walls meet, is refused too.
#[test]
fn a_cone_ring_whose_walls_meet_keeps_the_refusal() {
    let g = 4.0 * core::f64::consts::SQRT_2;
    let ring = |h: f64| {
        cut(
            &cone(0.0, [12.0, 12.0 + h], h),
            &cone(-1.0, [11.0 - g, 13.0 + h - g], h + 2.0),
        )
    };
    let b = ring(10.0);
    let zone = b.resolution().zone().mm();
    let top = face_at(&b, [22.0 - g / 2.0, 0.0, 10.0]);
    let whole = vol(&b);
    assert!(rel(whole, 2.0 * PI * (17.0 - g / 2.0) * 10.0 * g) < 1e-12);
    let open_top: fn(f64) -> f64 = |_| 10.0;
    let closed: fn(f64) -> f64 = |t| 10.0 - t;
    for (open, hi) in [(vec![top], open_top), (vec![], closed)] {
        for (t, band) in walls(zone).into_iter().take(3) {
            let case = format!("cone ring open {} wall {t}", open.len());
            let made = shelled(&b, &open, t);
            if band == Band::Gone {
                refused(&case, made);
                continue;
            }
            let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made.body);
            let area = core::f64::consts::SQRT_2 * (4.0 - 2.0 * t) * (hi(t) - t);
            let mid = 12.0 - g / 2.0 + 0.5 * (t + hi(t));
            let want = whole - 2.0 * PI * mid * area;
            assert!(
                rel(vol(&made.body), want) < 1e-9,
                "{case}: {} vs {want}",
                vol(&made.body)
            );
        }
    }
    refused("short cone ring", shelled(&ring(3.0), &[], 2.0));
}

/// A shell of the far box: its name, open faces, wall and cavity's closed form.
type Far<'a> = (&'a str, Vec<FaceId>, f64, &'a dyn Fn(f64) -> f64);

/// A 4 x 4.0002 x 10 block at `(x, 0, 0)`, its top face.
fn near_square(x: f64) -> (Brep, FaceId) {
    let b = block([x, 0.0, 0.0], [4.0, 4.0002, 10.0]);
    let top = face_at(&b, [x + 2.0, 2.0001, 10.0]);
    (b, top)
}

/// zzJX 1: the reach reads a body the same wherever it stands. A 4 x 4.0002 x 10 block, at the
/// origin and 500 m off along x, shelled 2.0001: its y walls meet while its x walls cross by
/// 0.0002 mm (20 zones), so no cavity stays, open at its top or closed, and the room named is
/// two zones short of 2, where the x walls meet, and builds; at 2.1 closed the same. At 2 its
/// x walls meet exactly (its full width zero): gone at both places.
#[test]
fn a_box_far_from_the_origin_is_read_as_at_it() {
    for x in [0.0, 500_000.0] {
        let (b, top) = near_square(x);
        let zone = b.resolution().zone().mm();
        let open_cavity = |t: f64| (4.0 - 2.0 * t) * (4.0002 - 2.0 * t) * (10.0 - t);
        let closed_cavity = |t: f64| (4.0 - 2.0 * t) * (4.0002 - 2.0 * t) * (10.0 - 2.0 * t);
        let cases: [Far<'_>; 3] = [
            ("open 2.0001", vec![top], 2.0001, &open_cavity),
            ("closed 2.0001", vec![], 2.0001, &closed_cavity),
            ("closed 2.1", vec![], 2.1, &closed_cavity),
        ];
        for (name, open, w, cavity) in cases {
            let case = format!("near square at {x} {name}");
            let e = refused(&case, shelled(&b, &open, w));
            let OffsetError::WallTooThin {
                room,
                limit: WallLimit::Room,
                ..
            } = e
            else {
                panic!("{case}: {e:?}");
            };
            assert!(
                (room.mm() - (2.0 - 2.0 * zone)).abs() <= 1e-9,
                "{case}: {room:?}"
            );
            let built =
                shelled(&b, &open, room.mm()).unwrap_or_else(|e| panic!("{case} room: {e:?}"));
            assert!(warned(&built).is_empty(), "{case} room: {:?}", built.report);
            assert!(
                built.body.faces().count() > b.faces().count(),
                "{case} room"
            );
            let want = vol(&b) - cavity(room.mm());
            assert!(rel(vol(&built.body), want) < 1e-9, "{case} room");
        }
        for open in [vec![top], vec![]] {
            let case = format!("near square at {x} open {} wall 2", open.len());
            let made = shelled(&b, &open, 2.0).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            gone(&case, &b, &open, &made);
        }
    }
}

/// zzJX 2: a short post on a plate is not gone where its ends cross. A 20 x 20 x 1 plate with
/// a post of radius 2 from z 0.5 to 3 on its centre, shelled 2 closed: the bottom moves up to
/// 2 and the cap down to 1, so the cavity's axial interval is crossed by 1 mm and no cavity
/// stays to be gone: refused, never the body with `CavityGone`. With the cap open the cavity
/// runs from 2 to 3 along the axis and is thinner than the zone across it: gone, the post's
/// wall named on the cap (`ShellCavityGone`, PF3353's identity).
#[test]
fn a_short_post_whose_ends_cross_is_not_gone() {
    let b = union(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 1.0]),
        &cylinder([0.0, 0.0, 0.5], [0.0, 0.0, 1.0], 2.0, 2.5),
    );
    sound("short post", &b);
    let wall = face_at(&b, [2.0, 0.0, 2.0]);
    let cap = face_at(&b, [0.0, 0.0, 3.0]);
    refused("short post closed", shelled(&b, &[], 2.0));
    let made = shelled(&b, &[cap], 2.0).unwrap_or_else(|e| panic!("short post open: {e:?}"));
    assert_eq!(
        warned(&made),
        [Warning {
            entity: Entity::Face(cap),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::ShellCavityGone { face: wall },
            },
        }]
    );
    assert!(rel(vol(&made.body), vol(&b)) < 1e-12);
}
