// Written for solidcorex. Apache-2.0.
//! Drafts under a boss on a rounded top (the pin's #25136 and #25360; rows `PF111`, `PF116`),
//! and of a block whose four top edges are rounded and mitred. The sides are drafted 3 degrees
//! about the bottom, leaning in, under rounds r 2.
//!
//! **Truth.** The body is the one drafted first, rounded after, the boss (r 2.4, 4.8 high)
//! joined on where it stood. The boss is above the top's plane and the rest below it, so the
//! volumes add: `pi 2.4^2 4.8` and
//!
//! - the block 60 x 40 x 25 with `t = tan 3 degrees`: `60 40 25 - 100 t 25^2 + 4 t^2 25^3 / 3`
//!   less the rounds. Each, between faces 93 degrees apart inside, has tangent length
//!   `L = 2 tan(43.5 degrees)` and takes off the kite `2 L` less the sector `2^2 (87 degrees) / 2`,
//!   an area 0.758985368 with its centroid 0.398728596 in from the edge; they meet mitred on
//!   the corners' diagonal planes, so (Pappus) the four take off the area times
//!   `4 (a + b) - 8 0.398728596`, `a = 30 - 25 t`, `b = 20 - 25 t`.
//! - the cylinder r 20 x 60: `tests/draft_rounded_rim.rs`'s closed form.
//!
//! Every result checks as `Class::Solid`.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_local::{Drafted, LocalError, LocalRefusal, ReplaceRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported, draft_faces};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const THREE: f64 = PI / 60.0;
/// The drafted and rounded block and cylinder (module docs).
const BLOCK: f64 = 56_640.313_421_391_32;
const CYLINDER: f64 = 64_086.644_031_166_45;
const BOSS: f64 = PI * 2.4 * 2.4 * 4.8;
/// Where an app may start its circles, radians from +x.
const APP_SEAM: f64 = 0.6131;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn block_at(at: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(mm), cx))
        .unwrap()
        .body
}

/// The cylinder about z from `at`, its seam at `seam`.
fn post(at: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let x = Vec3::new(cos(seam), sin(seam), 0.0);
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, x).unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// `b` with every edge on `z = h` rounded 2.
fn rounded(b: &Brep, h: f64) -> Brep {
    let edges = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid()]
                .iter()
                .all(|&t| (curve.point(t).z - h).abs() < 1e-9),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(2.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The faces reaching z = 0 that are not on it.
fn sides(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.bounding_box().unwrap().min().z.abs() < 1e-3
                && !matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn drafted(b: &Brep, faces: &[FaceId], angle: f64) -> Result<Done<Drafted>, OffsetError> {
    let floor = Plane::new(Frame::WORLD);
    with_cx(|cx| {
        draft_faces(
            b,
            faces,
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
}

fn assert_solid(what: &str, b: &Brep, want: f64) {
    let got = vol(b);
    assert!((got / want - 1.0).abs() < 1e-12, "{what}: {got} {want}");
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid, "{what}");
}

fn rounded_block() -> Brep {
    rounded(&block_at([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]), 25.0)
}

/// The rounded part, its drafted volume, its height and its seam, with a boss at `at`.
fn under_boss(part: &str, at: [f64; 2]) -> (Brep, f64) {
    let (b, want, h, seam) = match part {
        "block" => (rounded_block(), BLOCK, 25.0, 0.0),
        "cylinder" => (
            rounded(&post([0.0; 3], 20.0, 60.0, 0.0), 60.0),
            CYLINDER,
            60.0,
            0.0,
        ),
        _ => (
            rounded(&post([0.0; 3], 20.0, 60.0, APP_SEAM), 60.0),
            CYLINDER,
            60.0,
            APP_SEAM,
        ),
    };
    let boss = post([at[0], at[1], h], 2.4, 4.8, seam);
    (join(&b, &boss, BooleanOp::Union), want + BOSS)
}

fn assert_stays(cases: &[(&str, [f64; 2])]) {
    for &(part, at) in cases {
        let what = format!("{part} {at:?}");
        let (b, want) = under_boss(part, at);
        let faces = sides(&b);
        let d = drafted(&b, &faces, THREE).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_solid(&what, &d.body, want);
        // The boss's wall is the body's own, kept or made from itself; no operand is named.
        for (_, origins) in &d.changes.faces.created {
            assert!(
                !origins.iter().any(|o| matches!(o, Origin::Operand(..))),
                "{what}: {origins:?}"
            );
        }
        let wall = |b: &Brep| -> FaceId {
            b.faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Cylinder(c)
                        if (c.radius().mm() - 2.4).abs() < 1e-12)
                })
                .unwrap()
                .id()
        };
        let (old, new) = (wall(&b), wall(&d.body));
        assert!(
            old == new
                || d.changes
                    .faces
                    .origins(new)
                    .is_some_and(|o| o.contains(Origin::Face(old))),
            "{what}"
        );
    }
}

/// #25136: the boss stands across the round's contact line, its underside over the round. At
/// rho 17.6 on the cylinder the drafted top (contact circle rho 14.96) ends short of the boss
/// (from rho 15.2), which stays where it stood: two pieces.
#[test]
fn a_boss_on_a_rounded_top_edge_stays_on_the_top_while_the_sides_under_it_draft() {
    assert_stays(&[
        ("block", [26.0, 0.0]),
        ("block", [27.0, 0.0]),
        ("block", [27.6, 0.0]),
        ("cylinder", [17.0, 0.0]),
        ("cylinder", [17.6, 0.0]),
        ("cylinder", [0.0, 17.0]),
        ("app cylinder", [17.0, 0.0]),
    ]);
}

/// The old round extended under the boss and left beside the new side built a closed solid
/// that is not the part (65444.985 for the first case here, 64173.503 in closed form),
/// wherever the boss's foot crossed the round's contact, at every seam and direction, and on a
/// block with one edge rounded. The other angles' truth is the rounded part drafted with no
/// boss (`tests/draft_rounded_rim.rs` has its closed form) and the boss.
#[test]
fn a_boss_over_a_round_never_leaves_the_old_round_behind() {
    let at = |rho: f64, dir: f64| [rho * cos(dir), rho * sin(dir), 60.0];
    for (seam, dir, rho, angle) in [
        (0.0, 0.0, 17.0, THREE),
        (0.0, 0.0, 17.0, THREE / 3.0),
        (0.0, 1.0, 15.7, THREE),
        (0.0, 0.0, 20.0, THREE),
        (APP_SEAM, 1.0, 17.0, THREE),
        (PI, 0.0, 17.0, THREE / 6.0),
    ] {
        let b = rounded(&post([0.0; 3], 20.0, 60.0, seam), 60.0);
        let plain = vol(&drafted(&b, &sides(&b), angle).unwrap().body);
        if angle == THREE {
            assert!((plain / CYLINDER - 1.0).abs() < 1e-12);
        }
        let u = join(&b, &post(at(rho, dir), 2.4, 4.8, seam), BooleanOp::Union);
        let d = drafted(&u, &sides(&u), angle).unwrap();
        assert_solid(
            &format!("{seam} {dir} {rho} {angle}"),
            &d.body,
            plain + BOSS,
        );
    }
    let sharp = block_at([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let edge = sharp
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p - Point3::new(30.0, 0.0, 25.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: AskSize::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&sharp, &[ask], cx)).unwrap().done.body;
    let right = |b: &Brep| -> Vec<FaceId> {
        sides(b)
            .into_iter()
            .filter(|f| b.face(*f).unwrap().bounding_box().unwrap().min().x > 29.0)
            .collect()
    };
    let plain = vol(&drafted(&b, &right(&b), THREE).unwrap().body);
    let u = join(
        &b,
        &post([26.0, 0.0, 25.0], 2.4, 4.8, 0.0),
        BooleanOp::Union,
    );
    let d = drafted(&u, &right(&u), THREE).unwrap();
    assert_solid("one edge", &d.body, plain + BOSS);
}

/// #25310: the boss is clear of the round before the draft and across it after (the contact
/// line moves from x 28 to 26.79 on the block, from rho 18 to 14.96 on the cylinder).
#[test]
fn a_boss_the_round_reaches_only_once_the_sides_lean_in_stays_on_the_top() {
    assert_stays(&[
        ("block", [25.0, 0.0]),
        ("cylinder", [15.0, 0.0]),
        ("cylinder", [14.0, 0.0]),
        ("app cylinder", [15.0, 0.0]),
        ("app cylinder", [14.0, 0.0]),
    ]);
}

/// The round never reaches the boss.
#[test]
fn a_boss_the_round_never_reaches_stays_on_the_top() {
    assert_stays(&[
        ("block", [0.0, 0.0]),
        ("cylinder", [5.0, 0.0]),
        ("app cylinder", [5.0, 0.0]),
    ]);
}

/// The mitred rounds follow with no boss: in by the closed form, out against the block
/// drafted first and rounded after.
#[test]
fn a_blocks_mitred_rounds_follow_its_drafted_sides() {
    let b = rounded_block();
    let all = sides(&b);
    assert_eq!(all.len(), 4);
    let built = drafted(&b, &all, THREE).unwrap().body;
    assert_solid("in", &built, BLOCK);
    assert_eq!(built.faces().count(), 10);
    let again = drafted(&b, &all, THREE).unwrap().body;
    assert_eq!(
        scx_record::encode(&built).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    let sharp = block_at([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let first = drafted(&sharp, &sides(&sharp), -THREE).unwrap().body;
    let want = vol(&rounded(&first, 25.0));
    assert_solid("out", &drafted(&b, &all, -THREE).unwrap().body, want);
}

/// The block's side facing `n` (x +-30, y +-20).
fn side_facing(b: &Brep, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                let reach = if n.x == 0.0 { 20.0 } else { 30.0 };
                z.cross(n).length() < 1e-12
                    && ((p.frame().origin() - Point3::ORIGIN).dot(n) - reach).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// Row `PF736`: some of the sides under the four mitred rounds drafted, the rest standing. The
/// whole chain comes off and is made again on the drafted block: the block drafted first and
/// rounded after, leaning in and out, with a boss over the round at x 26 too. The pin builds
/// every case but two opposite sides (`BlendsNotFollowed`) to the same volumes: one side in
/// 59182.340143998, out 60480.002892673; two beside each other 58221.791813468 and
/// 61467.991631013; three 57586.803663897 and 62130.639763754.
#[test]
fn some_sides_under_mitred_rounds_draft_as_the_block_drafted_first() {
    let normals = [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y];
    for which in [&[0usize][..], &[0, 1], &[0, 2], &[0, 1, 2]] {
        for angle in [THREE, -THREE] {
            let what = format!("{which:?} {angle}");
            let sharp = block_at([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
            let faces: Vec<FaceId> = which
                .iter()
                .map(|&i| side_facing(&sharp, normals[i]))
                .collect();
            let first = drafted(&sharp, &faces, angle).unwrap().body;
            let want = vol(&rounded(&first, 25.0));
            for boss in [None, Some(26.0)] {
                let b = match boss {
                    Some(x) => join(
                        &rounded_block(),
                        &post([x, 0.0, 25.0], 2.4, 4.8, 0.0),
                        BooleanOp::Union,
                    ),
                    None => rounded_block(),
                };
                let faces: Vec<FaceId> =
                    which.iter().map(|&i| side_facing(&b, normals[i])).collect();
                let d = drafted(&b, &faces, angle).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let boss_vol = if boss.is_some() { BOSS } else { 0.0 };
                assert_solid(&format!("{what} {boss:?}"), &d.body, want + boss_vol);
            }
        }
    }
}

/// Row `PF737`: a boss r 2.4 standing on the plane of the cylinder's top past its round, at rho
/// 21 and 22.3, so it overhangs the side and touches nothing (two pieces from the start: the
/// round lies 0.09 under the boss's foot at rho 18.6). Leaning in, the drafted top's flat ends at
/// rho 14.96, the boss stays apart, and the body is the drafted cylinder and the boss, as the pin
/// builds it (64173.502784853). Leaning out the flat runs to rho 21.04, under the boss's foot
/// (from rho 18.6 or 19.9): the boss's underside shares the band of the flat from its foot to
/// rho 21.04 and overhangs the remade round past it (a tangent cusp at the contact arc, a
/// boundary edge). The body is the drafted cylinder and the boss merged, one solid
/// (87822.857883312 at rho 21: the lean-out cylinder and the boss). The pin returns the two
/// pieces unmerged, sharing that face, which is no solid (docs/12
/// `draft-boss-over-side-unmerged`); scx built it since PF1841 (the boss comes off up front,
/// #25310) and refused `BreaksThrough` before: an on-purpose test change. The draft's check
/// of the drafted cone against the boss's wall, off its axis, has no closed form and is
/// traced.
#[test]
fn a_boss_over_the_side_itself_stays_while_the_side_drafts_in() {
    let part = rounded(&post([0.0; 3], 20.0, 60.0, 0.0), 60.0);
    let side = |b: &Brep| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9)
            })
            .unwrap()
            .id()
    };
    let lean_in = drafted(&part, &[side(&part)], THREE).unwrap().body;
    assert!((vol(&lean_in) / CYLINDER - 1.0).abs() < 1e-12);
    let lean_out = vol(&drafted(&part, &[side(&part)], -THREE).unwrap().body);
    assert!(((lean_out + BOSS) / 87_822.857_883_312 - 1.0).abs() < 1e-12);
    for rho in [21.0, 22.3] {
        let b = join(
            &part,
            &post([rho, 0.0, 60.0], 2.4, 4.8, 0.0),
            BooleanOp::Union,
        );
        let d = drafted(&b, &[side(&b)], THREE).unwrap_or_else(|e| panic!("rho {rho}: {e:?}"));
        assert_solid(&format!("rho {rho}"), &d.body, CYLINDER + BOSS);
        let out =
            drafted(&b, &[side(&b)], -THREE).unwrap_or_else(|e| panic!("rho {rho} out: {e:?}"));
        assert_solid(&format!("rho {rho} out"), &out.body, lean_out + BOSS);
    }
}

/// What reaches over the round and is not separate from the drafted side: a bracket from the
/// top, past the round and down to the floor beyond the side. It cannot come off and the round
/// is not read as one under it, so the draft is refused naming the round, where extending the
/// old round built a solid that is not the part.
#[test]
fn what_stands_over_a_round_and_is_not_apart_is_refused_naming_the_round() {
    let b = rounded(&post([0.0; 3], 20.0, 60.0, 0.0), 60.0);
    let arm = block_at([15.0, -2.0, 60.0], [15.0, 4.0, 5.0]);
    let leg = block_at([25.0, -2.0, 30.0], [5.0, 4.0, 30.0]);
    let bracket = join(&arm, &leg, BooleanOp::Union);
    let body = join(&b, &bracket, BooleanOp::Union);
    let side = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let Err(OffsetError::Unsupported(OffsetUnsupported::Blend { face, why })) =
        drafted(&body, &[side], THREE)
    else {
        panic!("not refused as a blend");
    };
    assert_eq!(why, BlendWhy::Standing);
    assert!(matches!(
        body.face(face).unwrap().surface(),
        Surface::Torus(_)
    ));
}

/// A slot across the block's middle and through its rounds parts them in two chains, each made
/// again. Truth: the slot (2 wide, z 20 to 25) takes the leaning sides' width, less the two
/// rounds' corners, `r^2 (tan(p / 2) - p / 2)` each where the side turns `p` into the top.
#[test]
fn a_slot_through_the_mitred_rounds_leaves_two_chains_that_follow() {
    let t = tan(THREE);
    let sharp = 4.0 * (20.0 * 5.0 - t * (25.0 * 25.0 - 20.0 * 20.0) / 2.0);
    let turn = PI / 2.0 - THREE;
    let corners = 4.0 * 4.0 * (tan(turn / 2.0) - turn / 2.0);
    // Two slots leave a middle piece of each long round that no mitre ends, between the same two
    // faces as the pieces beside it.
    for slots in [&[0.0][..], &[-10.0, 10.0]] {
        let cut = slots.iter().fold(rounded_block(), |b, x| {
            let slot = block_at([x - 1.0, -30.0, 20.0], [2.0, 60.0, 10.0]);
            join(&b, &slot, BooleanOp::Subtract)
        });
        let d = drafted(&cut, &sides(&cut), THREE).unwrap();
        let off = slots.len() as f64 * (sharp - corners);
        assert_solid("slot", &d.body, BLOCK - off);
    }
}

/// A notch in one side, 2 wide, 5 deep and from z 20 up, leaves the four rounds one chain from
/// one of its walls round to the other (PF735). It takes off the half of the slot's corners
/// above that its one side has.
#[test]
fn the_rounds_a_notch_cuts_follow_the_sides_that_lean_in() {
    let t = tan(THREE);
    let turn = PI / 2.0 - THREE;
    let off = 2.0 * (5.0 * 5.0 - t * (25.0 * 25.0 - 20.0 * 20.0) / 2.0)
        - 2.0 * 4.0 * (tan(turn / 2.0) - turn / 2.0);
    let notch = block_at([-1.0, 15.0, 20.0], [2.0, 10.0, 10.0]);
    let cut = join(&rounded_block(), &notch, BooleanOp::Subtract);
    let d = drafted(&cut, &sides(&cut), THREE).unwrap();
    assert_solid("notch", &d.body, BLOCK - off);
    assert_eq!(d.body.faces().count(), 15);
}

/// Notches that touch, overlap, lean or come near a corner, at four angles: each is the plain
/// part drafted first and cut after, or refused.
#[test]
fn rounds_cut_by_notches_that_touch_or_overlap_are_exact_or_refused() {
    let at = |x: f64, y: f64, z: f64, w: f64, l: f64| block_at([x, y, z], [w, l, 20.0]);
    let lean = |y: f64, side: f64, w: f64| {
        let o = Point3::new(0.0, y, 15.0);
        let f = Frame::new(o, Vec3::Z, Vec3::new(1.0, side, 0.0)).unwrap();
        with_cx(|cx| scx_make::block(&f, [w, 20.0, 20.0].map(mm), cx))
            .unwrap()
            .body
    };
    let cases: Vec<(&str, bool, Vec<Brep>)> = vec![
        (
            "stepped",
            true,
            vec![
                at(-2.0, 14.0, 15.0, 4.0, 9.0),
                at(0.0, 10.0, 15.0, 4.0, 13.0),
            ],
        ),
        (
            "side by side",
            true,
            vec![
                at(-4.0, 14.0, 15.0, 4.0, 9.0),
                at(0.0, 14.0, 15.0, 4.0, 9.0),
            ],
        ),
        (
            "overlap",
            true,
            vec![
                at(-4.0, 14.0, 15.0, 5.0, 9.0),
                at(0.0, 14.0, 17.0, 4.0, 9.0),
            ],
        ),
        (
            "two in one side",
            true,
            vec![
                at(-14.0, 14.0, 15.0, 4.0, 9.0),
                at(9.0, 14.0, 15.0, 4.0, 9.0),
            ],
        ),
        (
            "two sides",
            true,
            vec![
                at(-2.0, 14.0, 15.0, 4.0, 9.0),
                at(24.0, -3.0, 15.0, 9.0, 4.0),
            ],
        ),
        ("corner", true, vec![at(24.0, 14.0, 15.0, 9.0, 9.0)]),
        ("askew", false, vec![lean(15.0, 0.3, 5.0)]),
        ("point in", true, vec![lean(13.0, 1.0, 20.0)]),
        ("near a corner", false, vec![at(24.5, 14.0, 15.0, 4.0, 9.0)]),
        ("hole", false, vec![post([0.0, 17.5, 15.0], 1.5, 20.0, 0.0)]),
    ];
    for angle in [THREE, -THREE, THREE / 6.0, 3.0 * THREE] {
        let plain = rounded_block();
        let plain = drafted(&plain, &sides(&plain), angle).unwrap().body;
        for (what, builds, cuts) in &cases {
            let cut = |b: &Brep| {
                cuts.iter()
                    .fold(b.clone(), |b, c| join(&b, c, BooleanOp::Subtract))
            };
            let body = cut(&rounded_block());
            match drafted(&body, &sides(&body), angle) {
                Ok(d) => assert_solid(&format!("{what} {angle}"), &d.body, vol(&cut(&plain))),
                Err(e) => assert!(!builds, "{what} {angle}: {e:?}"),
            }
        }
    }
}

/// At 25 degrees the cylinder's side closes to a point at z 42.9, below the top at 60: the
/// draft's own refusal, not looked for again without the boss. The boss (rho 2.6 to 7.4) is
/// clear of what the rim round's deletion adds (rho 18 to 20 about the axis, PF1841's band),
/// so the deletion builds and the first refusal met is the drafted cone's, past its apex
/// (`ConePastApex`; it was `PatchIntersectsFace` on the boss while the deletion's box test
/// could not clear it).
#[test]
fn a_side_that_closes_below_the_boss_is_refused_as_it_was() {
    let b = rounded(&post([0.0; 3], 20.0, 60.0, 0.0), 60.0);
    let u = join(&b, &post([5.0, 0.0, 60.0], 2.4, 4.8, 0.0), BooleanOp::Union);
    assert!(matches!(
        drafted(&u, &sides(&u), 25.0 * PI / 180.0),
        Err(OffsetError::Local(LocalError::Refused(
            LocalRefusal::Replace(ReplaceRefusal::ConePastApex { .. })
        )))
    ));
}

/// TG46 (the pin's #25360, rows `PF111`, `PF116`): two bosses on one top, `what` standing on it
/// at once: all that stand on the plane come off together and go back. The part is the rounded
/// cylinder r 20 x 60 with a boss r 2.4, 4.8 high over its round (rho 17.6, the drafted top
/// ends short of it: two pieces, as above) and one the round never reaches (rho 5, or 14 where
/// the drafted contact circle is 14.96 and the round reaches it only after the draft), in either
/// order of union and seam. Truth: the drafted cylinder `CYLINDER` and both bosses, which are
/// above the top's plane while the rest is below it, so the volumes add.
#[test]
fn two_bosses_on_one_rounded_top_one_over_the_round_stay_while_the_sides_draft() {
    let dir = |d: f64, rho: f64| [rho * cos(d), rho * sin(d), 60.0];
    for (seam, first, second) in [
        (0.0, dir(0.0, 17.6), dir(PI, 5.0)),
        (0.0, dir(PI, 5.0), dir(0.0, 17.6)),
        (APP_SEAM, dir(1.0, 17.0), dir(1.0 + PI, 14.0)),
        (0.0, dir(0.0, 17.6), dir(PI / 2.0, 17.6)),
    ] {
        let what = format!("seam {seam} bosses {first:?} {second:?}");
        let b = rounded(&post([0.0; 3], 20.0, 60.0, seam), 60.0);
        let u = join(&b, &post(first, 2.4, 4.8, seam), BooleanOp::Union);
        let u = join(&u, &post(second, 2.4, 4.8, seam), BooleanOp::Union);
        let d = drafted(&u, &sides(&u), THREE).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_solid(&what, &d.body, CYLINDER + 2.0 * BOSS);
    }
}

/// PF1879: the block's four mitred top rounds deleted beside a boss in the top's middle. The
/// top grows back to the sharp block's rim; the boss's wall meets the top only on the top's
/// own inner loop, away from the gap, so it is no contact with the heal (the pin's
/// `validate_patch` finds no crossing either). Truth: the sharp block and the boss,
/// `60 40 25 + pi 2.4^2 4.8`.
#[test]
fn a_blocks_mitred_rounds_beside_a_boss_delete_to_the_sharp_block() {
    let (b, _) = under_boss("block", [0.0, 0.0]);
    let rounds: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.0).abs() < 1e-12)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(rounds.len(), 4);
    let d = with_cx(|cx| scx_local::delete_faces(&b, &rounds, cx)).unwrap();
    assert_solid("deleted", &d.body, 60.0 * 40.0 * 25.0 + BOSS);
    assert_eq!(d.body.faces().count(), 8);
}

/// The draft under a boss is made on the work it says, in which the look for what stands over a round is. A
/// limit that ends in that look is spent: it is not a top with nothing on it.
#[test]
fn a_draft_under_a_boss_is_made_on_the_work_it_says() {
    let (b, _) = under_boss("block", [27.0, 0.0]);
    let faces = sides(&b);
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let (by, to) = (
            Plane::new(Frame::WORLD),
            scx_local::DraftAngle::FromPull(THREE),
        );
        let made = draft_faces(&b, &faces, &by, UnitVec3::Z, to, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    for grant in 0..20 {
        assert_eq!(run(grant), Err(ErrorKind::Exhausted), "{grant}");
    }
}
