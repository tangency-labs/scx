// Written for solidcorex. Apache-2.0.
//! SolidCraft's Delete Face tests on rounded and chamfered parts (row PF3018, batch B21),
//! restated on [`delete_faces`] with no app session: the round or chamfer made by
//! [`scx_blend`] (SolidCraft's `fillet` and `chamfer`, `sc` helpers), then deleted, each result
//! held to the closed form of the part without it and to the full check. The SolidCraft test
//! each restates is named in its doc comment; all are in SolidCraft's
//! `crates/kernel-solidcore/src/delete_face.rs`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{Deleted, LocalError, delete_faces};
use scx_num::budget::Stop;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc::{
    arc, block, chain, chamfer, common, cut, cylinder, edge_at, edges_at, extrude_xy, frame, line,
    polygon, rel, round, sound, union, vol, with_cx,
};

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// Deletes `faces`, then holds the result to the full check and to `want`'s volume.
fn healed(what: &str, b: &Brep, faces: &[FaceId], want: f64) -> Brep {
    let done = match delete(b, faces) {
        Ok(d) => d,
        Err(e) => panic!("{what}: {e:?}"),
    };
    let got = vol(&done.body);
    assert!(rel(got, want) <= 1e-9, "{what}: {got} != {want}");
    sound(what, &done.body);
    done.body
}

/// The faces whose surface passes `keep`.
fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The faces on neither a plane nor a cylinder: a round or a chamfer's cone.
fn blend_faces(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |s| {
        !matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
    })
}

/// The faces lying wholly within the box `lo`, `hi`.
fn faces_in(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Vec<FaceId> {
    let within = Extent3d::hull([
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(hi[0], hi[1], hi[2]),
    ])
    .unwrap();
    b.faces()
        .filter(|f| f.bounding_box().unwrap().is_contained_by(&within, 1e-3))
        .map(scx_brep::Face::id)
        .collect()
}

/// A boss of radius 5, 8 high, on a 40 x 30 x 5 plate: `6000 + pi 5^2 8`.
fn bossed() -> Brep {
    union(
        &block([0.0; 3], [40.0, 30.0, 5.0]),
        &cylinder([20.0, 15.0, 5.0], [0.0, 0.0, 1.0], 5.0, 8.0),
    )
}

/// `a_stopped_round_removal_beside_a_cylinder_keeps_its_own_error`: the R1 round at the
/// boss's foot deleted under a stop already set ends as stopped, not as a refusal.
#[test]
fn a_stopped_round_removal_beside_a_boss_ends_as_stopped() {
    let b = bossed();
    let rounded = round(&b, &[edge_at(&b, [25.0, 15.0, 5.0])], 1.0).unwrap();
    let rounds = blend_faces(&rounded);
    assert_eq!(rounds.len(), 1, "{rounds:?}");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let e = delete_faces(&rounded, &rounds, &mut cx).unwrap_err();
    assert!(matches!(e, LocalError::Stopped), "{e:?}");
}

/// `deleting_a_cross_hole_chamfer_is_refused`: a rod of radius 10, 40 long, cross-holed by
/// radius 2 along x at z = 20, the hole's rim at `+x` chamfered 0.5. SolidCraft refuses the
/// chamfer by its curved-neighbour rule; the rod and the hole's wall, carried on, meet along
/// the rim again: the cross-holed rod back (its volume as the subtraction gave it), sound.
#[test]
fn a_cross_hole_chamfer_deleted_gives_the_cross_holed_rod() {
    let holed = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 40.0),
        &cylinder([-11.0, 0.0, 20.0], [1.0, 0.0, 0.0], 2.0, 22.0),
    );
    let x = 96f64.sqrt();
    let chamfered = chamfer(&holed, &[edge_at(&holed, [x, 2.0, 20.0])], 0.5).unwrap();
    let new = blend_faces(&chamfered);
    assert_eq!(new.len(), 1, "{new:?}");
    let back = healed("cross hole chamfer", &chamfered, &new, vol(&holed));
    assert_eq!(back.faces().len(), holed.faces().len());
}

/// SolidCraft's `arc_corner_plate(None)`: the profile (0, 0), (160, 0), (160, 80), the arc of
/// radius 32.5 about (130, 67.5) round to (130, 100), (0, 100), extruded 10 up.
fn arc_corner_plate() -> Brep {
    let (c, r) = ([130.0, 67.5], 32.5);
    let meet = fmath::atan2(12.5, 30.0);
    let segs: Vec<Segment> = vec![
        line([0.0, 0.0], [160.0, 0.0]),
        line([160.0, 0.0], [160.0, 80.0]),
        arc(c, r, meet, PI / 2.0 - meet),
        line([130.0, 100.0], [0.0, 100.0]),
        line([0.0, 100.0], [0.0, 0.0]),
    ];
    extrude_xy(segs, vec![], 0.0, 10.0)
}

/// `deleting_a_chamfer_on_the_edge_where_a_round_corner_meets_a_side_gives_the_sharp_edge`:
/// the edge where the arc corner meets the side x = 160 chamfered 2, the chamfer deleted:
/// the plain plate, its volume and face count.
#[test]
fn a_chamfer_where_a_round_corner_meets_a_side_deleted_gives_the_sharp_edge() {
    let plain = arc_corner_plate();
    let chamfered = chamfer(&plain, &[edge_at(&plain, [160.0, 80.0, 5.0])], 2.0).unwrap();
    assert_eq!(chamfered.faces().len(), plain.faces().len() + 1);
    let bevel = faces_in(&chamfered, [155.0, 75.0, -1.0], [161.0, 101.0, 11.0]);
    assert_eq!(bevel.len(), 1, "{bevel:?}");
    let back = healed("arc corner chamfer", &chamfered, &bevel, vol(&plain));
    assert_eq!(back.faces().len(), plain.faces().len());
}

/// SolidCraft's `post_with_a_round_cut`: a post of radius 5, 10 high, its top rim cut by a
/// cove of radius 1 (the turned outline (5, 9), (6, 9), (6, 11), (4, 11), (4, 10) closed by
/// the quarter arc about (4, 9)), and its torus.
fn post_with_a_round_cut() -> (Brep, Vec<FaceId>) {
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turn = |segs: Vec<Segment>| {
        with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::revolve(&region, &up, scx_make::Turn::Full, cx)
                .unwrap()
                .body
        })
    };
    let post = turn(polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 10.0], [0.0, 10.0]]));
    let cove = turn(vec![
        line([5.0, 9.0], [6.0, 9.0]),
        line([6.0, 9.0], [6.0, 11.0]),
        line([6.0, 11.0], [4.0, 11.0]),
        line([4.0, 11.0], [4.0, 10.0]),
        arc([4.0, 9.0], 1.0, PI / 2.0, -PI / 2.0),
    ]);
    let rounded = cut(&post, &cove);
    let torus = faces_where(&rounded, |s| matches!(s, Surface::Torus(_)));
    assert_eq!(torus.len(), 1, "{torus:?}");
    (rounded, torus)
}

/// A half ball of radius 5 (`z >= 0`) with its rim rounded 1, and its rounds.
fn half_ball_rim_rounded() -> (Brep, Vec<FaceId>) {
    let ball = with_cx(|cx| {
        scx_make::sphere(&Frame::WORLD, crate::sc::mm(5.0), cx)
            .unwrap()
            .body
    });
    let half = common(&ball, &block([-6.0, -6.0, 0.0], [12.0, 12.0, 6.0]));
    let rim = chain(&half, &edges_at(&half, &[[0.0, 5.0, 0.0]]));
    let rounded = round(&half, &rim, 1.0).unwrap();
    let rounds = faces_where(&rounded, |s| {
        !matches!(s, Surface::Plane(_) | Surface::Sphere(_))
    });
    (rounded, rounds)
}

/// `a_pick_that_heals_on_its_own_grows_nothing`, the kernel's part (SolidCraft's
/// `delete_faces_grown` adding nothing is app): each pick heals by itself, to the part
/// without the feature. A post of radius 10, 30 high, its top chamfered 2: the chamfer
/// deleted, `pi 10^2 30`. The bossed plate with the boss's foot or top rounded 1: either
/// round deleted, the bossed plate. A 25 x 25 x 10 block with its four bottom edges rounded 2:
/// the rounds deleted, 6250. The post with a cove cut round its top: the cove deleted, the
/// plain post `pi 5^2 10`. A half ball with its rim rounded 1: the rounds deleted, the half
/// ball `2/3 pi 5^3`.
#[test]
fn picks_that_heal_on_their_own_give_the_part_without_the_feature() {
    let post = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 30.0);
    let chamfered = chamfer(&post, &[edge_at(&post, [10.0, 0.0, 30.0])], 2.0).unwrap();
    healed(
        "post chamfer",
        &chamfered,
        &blend_faces(&chamfered),
        3000.0 * PI,
    );

    let b = bossed();
    for at in [[25.0, 15.0, 5.0], [25.0, 15.0, 13.0]] {
        let rounded = round(&b, &[edge_at(&b, at)], 1.0).unwrap();
        let rounds = blend_faces(&rounded);
        assert_eq!(rounds.len(), 1, "{at:?}: {rounds:?}");
        healed("boss round", &rounded, &rounds, 6000.0 + 200.0 * PI);
    }

    let b = block([0.0; 3], [25.0, 25.0, 10.0]);
    let bottom = edges_at(
        &b,
        &[
            [12.5, 0.0, 0.0],
            [25.0, 12.5, 0.0],
            [12.5, 25.0, 0.0],
            [0.0, 12.5, 0.0],
        ],
    );
    let rounded = round(&b, &bottom, 2.0).unwrap();
    // the straight rounds are cylinders: every face off a plane is a round
    let rounds = faces_where(&rounded, |s| !matches!(s, Surface::Plane(_)));
    healed("block rounds", &rounded, &rounds, 6250.0);

    let (post, cove) = post_with_a_round_cut();
    healed("post cove", &post, &cove, 250.0 * PI);

    let (half, rounds) = half_ball_rim_rounded();
    assert!(!rounds.is_empty());
    healed("half ball rim", &half, &rounds, 250.0 * PI / 3.0);
}

/// The same test's last pick, SolidCraft's `[rounds[1], rounds[0], rounds[1]]`: a face picked
/// twice is one pick (PF3201, delete's side of PF3132), so the half ball's rim rounds picked with one repeated heal
/// as they do picked once each.
#[test]
#[ignore = "PF3201: a face listed twice is refused (RepeatedFace), not taken as one pick"]
fn a_round_picked_twice_heals_as_picked_once() {
    let (half, rounds) = half_ball_rim_rounded();
    let mut picks = rounds.clone();
    picks.push(rounds[0]);
    healed("half ball rim, one twice", &half, &picks, 250.0 * PI / 3.0);
}
