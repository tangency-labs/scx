// Written for solidcorex. Apache-2.0.
//! A pocket's flat floor offset out through the underside, or past a bore under it (row PF6995,
//! SolidCraft's `modify_history_tests.rs`, #36456, by Offset Face): the body less the space the
//! floor sweeps, never a pocket hung below the block or a bore whole inside the pocket.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, moved_through};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    scx_make::block(&at, size, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    boolean(
        a,
        b,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The block with pockets 10 wide from `x`, their floors at z 5.
fn pocketed(at: &[f64]) -> Brep {
    at.iter()
        .fold(block([0.0; 3], [60.0, 50.0, 20.0]), |b, &x| {
            less(&b, &block([x, 20.0, 5.0], [x + 10.0, 30.0, 30.0]))
        })
}

/// A bore of radius 1 along x at y 25, z 2.5.
fn bored(b: &Brep) -> Brep {
    let at = Frame::new(Point3::new(-1.0, 25.0, 2.5), Vec3::X, Vec3::Y).unwrap();
    let bore = scx_make::cylinder(
        &at,
        mm(1.0),
        mm(62.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    less(b, &bore)
}

fn floors(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - 5.0).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The floors of `b` offset together by `d`: the closed-form volume, and a sound body.
fn offset(b: &Brep, d: f64, want: f64, faces: usize) {
    let asks: Vec<(FaceId, Length)> = floors(b).into_iter().map(|f| (f, mm(d))).collect();
    let d = Document::default();
    let done = offset_faces(b, &asks, Join::Extend, &mut PlainCx::new().cx(&d))
        .unwrap_or_else(|e| panic!("{want}: {e:?}"));
    let v = vol(&done.body);
    assert!((v - want).abs() < 1e-9 * want, "{v} against {want}");
    assert_eq!(done.body.faces().count(), faces, "{want}");
    let report = scx_check::check(
        &done.body,
        &mut PlainCx::new().cx(&d),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(report.is_clean(), "{report:?}");
}

/// Short of the underside a deeper pocket, onto it and past it a through hole.
#[test]
fn a_pockets_floor_offset_through_the_underside_leaves_a_through_hole() {
    let b = pocketed(&[20.0]);
    offset(&b, -4.5, 60000.0 - 1950.0, 11);
    offset(&b, -5.0, 58000.0, 10);
    offset(&b, -5.5, 58000.0, 10);
}

/// The bore's 60 less the pocket's 10 across it, however far the floor goes.
#[test]
fn a_pockets_floor_offset_past_a_bore_counts_the_bore_once() {
    let b = bored(&pocketed(&[20.0]));
    offset(&b, -4.5, 60000.0 - 1950.0 - 50.0 * PI, 13);
    offset(&b, -5.0, 58000.0 - 50.0 * PI, 12);
    offset(&b, -5.5, 58000.0 - 50.0 * PI, 12);
}

/// SolidCraft's `two_floors_offset_together_past_a_bore_count_it_once`.
#[test]
fn two_floors_offset_together_past_a_bore_count_it_once() {
    let b = bored(&pocketed(&[10.0, 40.0]));
    offset(&b, -4.5, 60000.0 - 3900.0 - 40.0 * PI, 19);
}

/// The body with its floor at z 5 swept `by` as a move, before the join is asked.
fn swept(b: &Brep, by: f64) -> Result<Option<f64>, LocalError> {
    let down = Affine::translation(Vec3::new(0.0, 0.0, by));
    let with: Vec<(FaceId, Surface)> = floors(b)
        .into_iter()
        .map(|f| {
            let s = b.face(f).unwrap().surface();
            (f, s.transformed(&down).unwrap().0)
        })
        .collect();
    let d = Document::default();
    moved_through::<NoItems>(b, &with, &mut PlainCx::new().cx(&d)).map(|x| x.map(|x| vol(&x.body)))
}

/// The volumes of the lumps of `b`, least first.
fn lump_volumes(b: &Brep) -> Vec<f64> {
    let d = Document::default();
    let mut all: Vec<f64> = b
        .lumps()
        .map(|l| vol(&b.part(&[l], &d).unwrap().0))
        .collect();
    all.sort_by(f64::total_cmp);
    all
}

/// A slot 10 wide right across the block, its floor 5 above the underside, with and without a
/// bore along x under it (row PF7643). Short of the underside one lump: `60000 - 10 50 19.5`,
/// less `PI` for each of the 50 the bore still runs. From the underside on the block is in two,
/// 20 and 30 long, with the bore in each, and nothing thin is left between them. The offset
/// gives both; the swept space, the local move and the direct move refuse the parting by name.
/// The bore decides nothing, and through the underside neither do nets for the planes.
#[test]
fn a_slots_floor_offset_through_the_underside_leaves_both_pieces() {
    let whole = block([0.0; 3], [60.0, 50.0, 20.0]);
    let slot = less(&whole, &block([20.0, -1.0, 5.0], [30.0, 51.0, 30.0]));
    let drilled = bored(&slot);
    let twin = scx_bodyq::nurbs_twin(&drilled, &[]).unwrap().body;
    let parts = |e: &LocalError| {
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Move(MoveRefusal::Separates { .. }))
        )
    };
    for (name, b, bore) in [
        ("plain", &slot, 0.0),
        ("bored", &drilled, PI),
        ("nets", &twin, PI),
    ] {
        let floor: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                f.uses()
                    .all(|u| (u.start().point().z - 5.0).abs() < 1e-9 && u.start().point().x > 19.0)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(floor.len(), 1, "{name}");
        for (by, lumps) in [
            (-4.5, vec![50250.0 - 50.0 * bore]),
            (-5.0, vec![20000.0 - 20.0 * bore, 30000.0 - 30.0 * bore]),
            (-5.5, vec![20000.0 - 20.0 * bore, 30000.0 - 30.0 * bore]),
        ] {
            let d = Document::default();
            let asks: Vec<_> = floor.iter().map(|&f| (f, mm(by))).collect();
            let made = offset_faces(b, &asks, Join::Extend, &mut PlainCx::new().cx(&d));
            let made = made.unwrap_or_else(|e| panic!("{name} {by}: {e:?}"));
            let got = lump_volumes(&made.body);
            assert_eq!(got.len(), lumps.len(), "{name} {by}: {got:?}");
            for (v, want) in got.iter().zip(&lumps) {
                assert!(
                    (v - want).abs() < 1e-9 * want,
                    "{name} {by}: {v} for {want}"
                );
            }
            let report = scx_check::check(
                &made.body,
                &mut PlainCx::new().cx(&d),
                scx_check::Scope::Full,
            )
            .unwrap();
            assert!(report.is_clean(), "{name} {by}: {report:?}");
            if name == "nets" && lumps.len() == 1 {
                continue;
            }
            let motion = Motion::Offset(mm(by));
            let direct = direct::move_faces(b, &floor, motion, &mut PlainCx::new().cx(&d));
            if lumps.len() == 1 {
                let v = vol(&direct.unwrap().body);
                assert!((v - lumps[0]).abs() < 1e-9 * v, "{name} {by}: {v}");
                continue;
            }
            let e = direct.unwrap_err();
            assert!(
                matches!(&e, OffsetError::Local(e) if parts(e)),
                "{name} {by}: {e:?}"
            );
            if name != "nets" {
                let local = scx_local::move_faces(b, &floor, motion, &mut PlainCx::new().cx(&d));
                assert!(parts(&local.unwrap_err()), "{name} {by}");
                assert!(parts(&swept(b, by).unwrap_err()), "{name} {by}");
            }
        }
    }
}

/// The lid of a 60 x 50 x 20 block pushed through the roof, 5 thick, of a channel 10 wide under
/// it. The block is in two, 20 and 30 long, and only the offset gives them:
/// the end met nothing but the far side of the roof. With a shelf 10 wide beside the lid, 3
/// below it, the lid passes a shoulder. The shelf stays, 17 high, and both operations give the
/// pieces, one body.
#[test]
fn a_lid_through_a_channels_roof_parts_the_block() {
    let whole = block([0.0; 3], [60.0, 50.0, 20.0]);
    let channel = less(&whole, &block([20.0, -1.0, -5.0], [30.0, 51.0, 15.0]));
    let shelf = less(&channel, &block([-1.0, -1.0, 17.0], [10.0, 51.0, 30.0]));
    for (b, shelved) in [(&channel, false), (&shelf, true)] {
        for by in [5.0, 5.5] {
            let lid: Vec<FaceId> = b
                .faces()
                .filter(|f| f.uses().all(|u| (u.start().point().z - 20.0).abs() < 1e-9))
                .map(scx_brep::Face::id)
                .collect();
            let d = Document::default();
            let asks: Vec<_> = lid.iter().map(|&f| (f, mm(-by))).collect();
            let made = offset_faces(b, &asks, Join::Extend, &mut PlainCx::new().cx(&d)).unwrap();
            let left = if shelved {
                10.0 * 50.0 * 17.0 + 10.0 * 50.0 * (20.0 - by)
            } else {
                20.0 * 50.0 * (20.0 - by)
            };
            let got = lump_volumes(&made.body);
            assert_eq!(got.len(), 2, "{by}, {shelved}: {got:?}");
            for (v, want) in got.iter().zip([left, 30.0 * 50.0 * (20.0 - by)]) {
                assert!((v - want).abs() < 1e-8, "{by}, {shelved}: {v} for {want}");
            }
            let report = scx_check::check(
                &made.body,
                &mut PlainCx::new().cx(&d),
                scx_check::Scope::Full,
            )
            .unwrap();
            assert!(report.is_clean(), "{by}, {shelved}: {report:?}");
            let motion = Motion::Offset(mm(-by));
            let direct = direct::move_faces(b, &lid, motion, &mut PlainCx::new().cx(&d));
            if shelved {
                assert!(direct.unwrap().body.same_content(&made.body), "{by}");
            } else {
                assert!(
                    matches!(
                        direct,
                        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                            MoveRefusal::Separates { .. }
                        ))))
                    ),
                    "{by}"
                );
            }
        }
    }
}

/// A pocket beside a tunnel, its floor offset short of the tunnel's top, onto its level and
/// past it. On the level the two meet along one edge: the swept space refuses that as a
/// move, and the join builds the body with that edge shared.
#[test]
fn a_floor_offset_until_it_meets_a_tunnel_along_an_edge_is_the_joins() {
    let at = Frame::new(Point3::new(50.0, -1.0, 10.0), Vec3::Y, Vec3::Z).unwrap();
    let d = Document::default();
    let bore = scx_make::cylinder(&at, mm(1.0), mm(52.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let tunnel = block([30.0, -1.0, 1.0], [40.0, 51.0, 3.0]);
    let b = less(&less(&pocketed(&[20.0]), &tunnel), &bore);
    assert!(matches!(
        swept(&b, -2.0),
        Err(LocalError::Refused(LocalRefusal::Move(
            MoveRefusal::Touches { .. }
        )))
    ));
    for by in [-1.5, -2.0, -2.5] {
        let want = 60000.0 - 1000.0 - 50.0 * PI - 100.0 * (15.0 - by);
        offset(&b, by, want, 16);
    }
}

/// Row PF7238: the direct edit of a pocket's floor and the wall beside it, out through the
/// underside or past the bore, in both orders of the picks. It refused these.
#[test]
fn a_floor_and_the_wall_beside_it_are_edited_past_other_faces() {
    let b = pocketed(&[20.0]);
    for (b, by, want) in [
        (b.clone(), [4.0, 0.0, -9.0], 60_000.0 - 14.0 * 10.0 * 20.0),
        (
            bored(&b),
            [5.0, 0.0, -4.0],
            60_000.0 - 15.0 * 10.0 * 19.0 - 45.0 * PI,
        ),
    ] {
        let wall = b.faces().find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().x.abs() > 0.5 && (p.frame().origin().x - 30.0).abs() < 1e-9)
        });
        let mut picks = floors(&b);
        picks.push(wall.unwrap().id());
        for _ in 0..2 {
            picks.reverse();
            let d = Document::default();
            let by = Motion::Translate(Vec3::new(by[0], by[1], by[2]));
            let done = direct::move_faces(&b, &picks, by, &mut PlainCx::new().cx(&d)).unwrap();
            let v = vol(&done.body);
            assert!((v - want).abs() < 1e-7 * want, "{v} against {want}");
            let full = scx_check::check(
                &done.body,
                &mut PlainCx::new().cx(&d),
                scx_check::Scope::Full,
            );
            assert!(full.unwrap().is_clean());
        }
    }
}

/// Row PF8079: the top of a lone block, plain or drilled through, edited onto the bottom or past
/// it, leaves nothing: refused by name. It came back as a body with no face.
#[test]
fn a_lone_blocks_top_edited_past_its_bottom_is_no_solid() {
    let plain = block([0.0; 3], [20.0; 3]);
    let drilled = less(&plain, &block([5.0, 5.0, -1.0], [9.0, 9.0, 21.0]));
    for (name, b) in [("plain", plain), ("drilled", drilled)] {
        let top = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z > 19.9));
        let top = top.unwrap().id();
        for by in [-20.0, -21.0, -30.0] {
            let d = Document::default();
            for motion in [
                Motion::Translate(Vec3::new(0.0, 0.0, by)),
                Motion::Offset(mm(by)),
            ] {
                let e = direct::move_faces(&b, &[top], motion, &mut PlainCx::new().cx(&d));
                assert!(
                    matches!(e, Err(OffsetError::NoSolid)),
                    "{name} {by}: {:?}",
                    e.map(|x| x.body.faces().len())
                );
            }
            let e = offset_faces(
                &b,
                &[(top, mm(by))],
                Join::Extend,
                &mut PlainCx::new().cx(&d),
            );
            assert!(
                matches!(
                    e,
                    // The join names the room there is: the block's own 20.
                    Err(OffsetError::NoSolid | OffsetError::NoRoom { .. })
                ),
                "{name} {by}: {:?}",
                e.map(|x| x.body.faces().len())
            );
        }
    }
}

/// The sweep or the replacement after it and the check at the end are on one
/// budget: no limit under the work reported builds (review 1340O). The first two floors are swept past the bore, the others
/// replaced.
#[test]
fn no_offset_reports_more_work_than_its_limit() {
    let whole = block([0.0; 3], [60.0, 50.0, 20.0]);
    let slot = less(&whole, &block([20.0, -1.0, 5.0], [30.0, 51.0, 30.0]));
    let mut costs = Vec::new();
    for (name, b, by) in [
        ("slot past a bore", &bored(&slot), -4.5),
        ("pocket past a bore", &bored(&pocketed(&[20.0])), -4.5),
        ("slot over a bore", &bored(&slot), -0.5),
        ("slot", &slot, -0.5),
    ] {
        let asks: Vec<_> = floors(b).into_iter().map(|f| (f, mm(by))).collect();
        assert_eq!(asks.len(), 1, "{name}");
        for entry in ["offset", "move"] {
            let run = |limit: u64| {
                let mut plain = PlainCx::with_budget(limit);
                let d = Document::default();
                let cx = &mut plain.cx(&d);
                let made = if entry == "offset" {
                    offset_faces(b, &asks, Join::Extend, cx).map(|m| m.report.work)
                } else {
                    let faces = [asks[0].0];
                    direct::move_faces(b, &faces, Motion::Offset(mm(by)), cx).map(|m| m.report.work)
                };
                made.map_err(|e| e.kind())
            };
            let work = run(u64::MAX).unwrap();
            for limit in 0..work {
                let short = run(limit);
                assert!(short.is_err(), "{name}, {entry}: {limit}, {short:?}");
            }
            let short = run(work - 1);
            let out = scx_num::error::ErrorKind::Exhausted;
            assert_eq!(short, Err(out), "{name}, {entry}: {work}");
            let least = (work..work + 256).find(|&l| run(l).is_ok()).unwrap();
            assert_eq!(run(least), Ok(work), "{name}, {entry}");
            costs.push((name, entry, work, least - work));
        }
    }
    // The work, and how much more than that the least limit is. An offset's gate pays for coming to each pair
    // of faces, by the loops and uses of the two (row PF13293): 352 to 440 units. A move reads the floor's four sides for a
    // bevel, five units, and the floor and what is beside it for a slide, 19 units
    // (the pick, the cap, 4 uses of 2 faces each, and 5 faces). Past a bore a Boolean that keeps
    // one side of a cut is made, which looks through its sections for a ring's strip: one unit for
    // up to 64 looks (PF9842). It also looks through them for a strip beside a corner: one unit for up to 64
    // looks (PF12521). It reads both for the circles a ball crosses a wall in, one unit each (PF12791).
    // And it looks at what each of its points is on, for a place that an edge running along another lacks: a
    // unit for 64 looks (PF13477), 2 for the slot and 1 for the pocket.
    // Each move also checks the flat rim: one pick, one cap and four edges.
    // An offset looks for rounds that rest on an edge along the floor, 5 units: the pick and its 4 uses,
    // and past its uses for one a hole parts from it, 4.
    // Each reads for a second stop passed after it (row PF11267): 18 units, or 27.
    // Both read what the move closes on the way: 85, and 53 for a pocket.
    // And it reads the walls beside the floor for one passed whole (row PF11257), each up to its first edge
    // that is not: 17 to 67 units.
    // A wall whose box the way meets is asked by its own edges (row PF12182): 8 to 18 units, but for the
    // offset of the slot alone, which asks none.
    // Both read what lies past the floor's walls (row PF9399): the faces beside each face once, a
    // unit for a face, for a side of an edge and for each neighbour looked at. That is 90 for the
    // floor's own level, 29 for picks that go along and 34 for rounds past the walls, 153, and
    // 66, 21 and 22 for a pocket, 109.
    // An offset looks its picks over first, a unit for each: 1.
    // Offset over a bore, the faces of two loops are read for loops that touch or cross: 126 (PF10293).
    // And the gates pay for the steps by which each face's loops are read as a region (PF11531): 64 to
    // 176 units, more for a face with holes.
    // An offset reads the floor's outline for a wall lost beside it (row PF12109): 4 units, one an edge.
    // Each pays for what the move closes: the ask, the floor's outline and that of each face beside it, once for each
    // search (PF12118).
    // The offset of the slot alone looks for the next level beside a shelf (PF11159), an edge by its two sides
    // and its walls once each.
    // Each looks for a notched bevel beside the floor (row PF11454): 9 units, the pick and the two faces at
    // each of its four edges.
    // Each looks for a net in the floor's outline and those of the four walls beside it (issue #1252): 85 units, or 61
    // in a pocket, and a move twice, for one past others and for one whose walls close.
    // Each but the plain slot's offset makes the space it sweeps as a body, and looks in it for an edge the
    // Boolean reads as one place (PF10945): 236 units more as measured, 212 for the offset over a bore.
    // Each move looks for folds that it passes (row PF11566): one for the face asked, then the faces and edges of the
    // body, until one that isn't flat ends the look. The plain slot has 10 faces and 24 edges. Then come the floor's 4
    // edges, and the 3 at its first corner, where the walls grow with it and the look ends. That is 42. Past or over
    // a bore it is 12, and 13 for the pocket, as the bore's wall is among the last faces.
    // Past a bore each reads the faces the move made, and those beside them, for a foot left hanging (row PF13159):
    // 116 units, or 84 in a pocket. That is more than the 12 the check at the end wanted there beyond the work.
    // An offset past a bore has its gate ask each corner of its faces whether an edge runs back there: 60 (PF13947).
    let pinned = [
        ("slot past a bore", "offset", 2226, 0),
        ("slot past a bore", "move", 2129, 0),
        ("pocket past a bore", "offset", 1865, 0),
        ("pocket past a bore", "move", 1687, 0),
        ("slot over a bore", "offset", 1788, 0),
        ("slot over a bore", "move", 1455, 0),
        ("slot", "offset", 1382, 0),
        ("slot", "move", 1179, 0),
    ];
    // Add the shelf searches to the pinned construction costs.
    // The slot has 24 wall uses and the pocket 16, plus four rim
    // uses each. Every inward offset and move checks for an existing split,
    // and reads the rim once before for what counts as one wall.
    // A bore excludes the planar join.
    // The look for rounds in an S beside the flat (#3771) is a unit for each of its four edges, and for a
    // move the pick and those edges once more. A move looks for a short wall on nets too: the pick and those
    // edges a third time (#3892).
    let pinned = pinned.map(|(name, entry, work, extra)| {
        let shelf = match (name, entry) {
            ("pocket past a bore", "move") => 8 + 16 + 4,
            ("slot", "offset") | (_, "move") => 8 + 24 + 4,
            _ => 8,
        };
        let look = if entry == "move" { 14 } else { 4 };
        // The reading of the ends that the flat goes past (D211).
        let ends = if name == "pocket past a bore" { 31 } else { 52 };
        // The look for a piece of round cut off from the flat (#4947): the pick, each face, and the bore once more.
        let parted = match name {
            "slot" => 11,
            "pocket past a bore" => 14,
            _ => 13,
        };
        // An offset inwards: a unit for each face it made, looked at for a round between two bars (#4755).
        let faces = match (entry, name) {
            ("move", _) => 0,
            (_, "slot past a bore") => 12,
            (_, "pocket past a bore") => 13,
            (_, "slot over a bore") => 11,
            _ => 10,
        };
        // Before a flat is swept the faces near its new place are looked at for a step of the resolution (row PF12159).
        let steps = match name {
            "slot past a bore" => 84,
            "pocket past a bore" => 82,
            _ => 0,
        };
        (
            name,
            entry,
            work + shelf + look + ends + parted + faces + steps,
            extra,
        )
    });
    assert_eq!(costs, pinned);
}
