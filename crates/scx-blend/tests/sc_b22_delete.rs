// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel Delete Face tests on rounds and chamfers (`crates/kernel-solidcore/src/
//! delete_face.rs`, batch B22 of row PF3018) as scx library tests: the rounds and chamfers
//! made by [`scx_blend::blend`] (the app's `fillet` and `chamfer`), then taken off by
//! [`scx_local::delete_faces`] and held to the closed form of the body without them, the full
//! check and the face count. Each test names its SolidCraft test.
//!
//! Where the pin's Delete Face refuses a wall under a chamfer by its chamfer heuristics, scx
//! closes the gap by the neighbours where they meet (as `delete_chamfer.rs`'s
//! `faces_the_pin_refuses_beside_a_chamfer_are_closed_by_their_neighbours`, by design: truth
//! over pin), and the test holds that body to its closed form instead.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_local::{Deleted, LocalError, delete_faces};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sc::{
    Where, block, chain, chamfer, classify, common, cut, cylinder, edge_at, edges_at, mm, round,
    sound, union, vol, with_cx,
};

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// `faces` deleted: sound, its volume `want` (relative 1e-9) and `count` faces.
fn deleted(case: &str, b: &Brep, faces: &[FaceId], want: f64, count: usize) -> Brep {
    let done = delete(b, faces).unwrap_or_else(|e| panic!("{case}: {faces:?}: {e:?}"));
    sound(case, &done.body);
    let v = vol(&done.body);
    assert!(
        (v - want).abs() <= 1e-9 * want.abs(),
        "{case}: volume {v} != {want}"
    );
    assert_eq!(done.body.faces().count(), count, "{case}");
    done.body
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The faces that are neither planes nor cylinders: the rounds a fillet put in.
fn rounds(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |s| {
        !matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
    })
}

fn cylinders(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |s| matches!(s, Surface::Cylinder(_)))
}

/// The cone faces of `b` leaning less (`drafted`) or more than 5 degrees from their axis.
fn cones(b: &Brep, drafted: bool) -> Vec<FaceId> {
    faces_where(b, |s| match s {
        Surface::Cone(c) => (c.half_angle().abs() < 5f64.to_radians()) == drafted,
        _ => false,
    })
}

/// The frustum of radii `r0` and `r1`, `h` apart.
fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// A 40 x 30 x 5 plate with a boss of radius 5, 8 tall, on its top at (20, 15).
fn bossed() -> Brep {
    union(
        &block([0.0; 3], [40.0, 30.0, 5.0]),
        &cylinder([20.0, 15.0, 5.0], [0.0, 0.0, 1.0], 5.0, 8.0),
    )
}

/// A 40 x 30 x 5 plate with a through hole of radius `r` at (20, 15).
fn holed(r: f64) -> Brep {
    cut(
        &block([0.0; 3], [40.0, 30.0, 5.0]),
        &cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], r, 7.0),
    )
}

/// `deleting_a_round_beside_a_cylinder_gives_the_sharp_boss`: the boss's foot or top edge
/// rounded r1, the round deleted: the sharp boss, 6000 + 200 pi, with the sharp boss's faces.
#[test]
fn a_round_beside_a_cylinder_deleted_gives_the_sharp_boss() {
    let sharp = bossed();
    for edge in [[25.0, 15.0, 5.0], [25.0, 15.0, 13.0]] {
        let rounded = round(&sharp, &[edge_at(&sharp, edge)], 1.0).unwrap();
        let round = rounds(&rounded);
        assert_eq!(round.len(), 1, "{edge:?}: {round:?}");
        let case = format!("edge at {edge:?}");
        deleted(
            &case,
            &rounded,
            &round,
            6000.0 + 200.0 * PI,
            sharp.faces().count(),
        );
    }
}

/// `deleting_a_round_on_a_small_boss_gives_the_sharp_boss`: the same boss at a hundredth
/// (a 0.4 x 0.3 x 0.05 plate, a boss r 0.05, 0.08 tall), its foot rounded 0.01: deleted, the
/// sharp boss, 0.006 + 0.0002 pi, of area 0.31 + 0.008 pi (the plate's six faces and the
/// boss's side; its top covers what its foot takes off the plate).
#[test]
fn a_round_on_a_small_boss_deleted_gives_the_sharp_boss() {
    let sharp = union(
        &block([0.0; 3], [0.4, 0.3, 0.05]),
        &cylinder([0.2, 0.15, 0.05], [0.0, 0.0, 1.0], 0.05, 0.08),
    );
    let rounded = round(&sharp, &[edge_at(&sharp, [0.25, 0.15, 0.05])], 0.01).unwrap();
    let round = rounds(&rounded);
    assert_eq!(round.len(), 1, "{round:?}");
    let back = deleted(
        "small boss",
        &rounded,
        &round,
        0.006 + 0.0002 * PI,
        sharp.faces().count(),
    );
    let a = crate::sc::area(&back);
    let want = 0.31 + 0.008 * PI;
    assert!((a - want).abs() <= 1e-9 * want, "area {a} != {want}");
}

/// `deleting_a_round_between_curved_supports_restores_the_sharp_rim`: a post r4, 6 tall,
/// under the cap of a ball r5 about (0, 0, 3) above z = 6, the cap turned 1.5 rad about z so
/// its seam and the post's split the rim between them; the rim's tangent chain rounded r1
/// (one round face, as with the two seams together: row `PF7072`; the pin's are two), deleted:
/// the sharp part, 96 pi + 52 pi / 3 = 340 pi / 3, with the
/// sharp part's faces. (The replay's revolved version, `t_defeature_replay`, has no seam split.)
#[test]
fn a_round_between_a_post_and_a_turned_ball_cap_deleted_gives_the_sharp_rim() {
    let post = cylinder([0.0; 3], [0.0, 0.0, 1.0], 4.0, 6.0);
    let ball = with_cx(|cx| {
        scx_make::sphere(
            &crate::sc::frame([0.0, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(5.0),
            cx,
        )
        .unwrap()
        .body
    });
    let cap = common(&ball, &block([-6.0, -6.0, 6.0], [12.0, 12.0, 6.0]));
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), 1.5).unwrap();
    let cap = {
        let doc = scx_brep::Document::default();
        let mut d = cap.edit();
        d.transform(&turn, &doc).unwrap();
        d.finish(&doc).unwrap().0
    };
    let sharp = union(&post, &cap);
    let rim = chain(&sharp, &[edge_at(&sharp, [0.0, 4.0, 6.0])]);
    let rounded = round(&sharp, &rim, 1.0).unwrap();
    let round = faces_where(&rounded, |s| {
        matches!(
            s,
            Surface::Torus(_) | Surface::Nurbs(_) | Surface::Procedural(_)
        )
    });
    assert_eq!(round.len(), 1, "{round:?}");
    deleted(
        "curved supports",
        &rounded,
        &round,
        340.0 * PI / 3.0,
        sharp.faces().count(),
    );
}

/// SolidCraft's `rounded_bracket`: a 40 wide L, a base 60 x 4 and an upright 4 x 56 at
/// y = -30, its inner corner rounded r5 and then its outer corner `outer`.
fn rounded_bracket(outer: f64) -> Brep {
    let l = union(
        &block([-20.0, -30.0, 0.0], [40.0, 60.0, 4.0]),
        &block([-20.0, -30.0, 4.0], [40.0, 4.0, 56.0]),
    );
    let inner = round(&l, &[edge_at(&l, [0.0, -26.0, 4.0])], 5.0).unwrap();
    round(&inner, &[edge_at(&inner, [0.0, -30.0, 0.0])], outer).unwrap()
}

/// The bracket's inner r5 round: the cylinder of radius 5.
fn inner_round(b: &Brep) -> Vec<FaceId> {
    let r = faces_where(b, |s| match s {
        Surface::Cylinder(c) => (c.radius().mm() - 5.0).abs() < 1e-9,
        _ => false,
    });
    assert_eq!(r.len(), 1, "{r:?}");
    r
}

/// `deleting_an_inner_round_of_a_bracket_restores_its_sharp_corner`: with the outer corner
/// rounded r10 the inner corner (-26, 4) is 6 sqrt 2 < 10 from the outer round's axis, inside
/// the wall: deleting the inner round gives the L, 40 x (60 x 4 + 56 x 4) = 18560, less the
/// outer round's corner, 40 x (10^2 - pi 10^2 / 4).
#[test]
fn a_bracket_s_inner_round_deleted_restores_its_sharp_corner() {
    let bracket = rounded_bracket(10.0);
    let done = delete(&bracket, &inner_round(&bracket)).unwrap();
    sound("bracket r10", &done.body);
    let want = 18560.0 - 40.0 * (100.0 - 25.0 * PI);
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
}

/// `deleting_an_inner_round_whose_sharp_corner_lies_past_the_outer_round_leaves_the_two_legs`
/// (T-3331): with the outer corner rounded r18 (about y = -12, z = 18), the sharp inner corner
/// is about 19.8 from its axis, past the round, so with the r5 round gone nothing joins the
/// legs past the r18 round: two lumps. Closed form: the L's section 464, less the outer
/// round's corner 18^2 - pi 18^2 / 4, plus the lobe of that corner past the inner walls,
/// with u = y + 12 the integral of 14 - sqrt(18^2 - u^2) from u = -14 to -sqrt 128, all
/// times 40.
#[test]
fn a_bracket_s_inner_round_past_the_outer_round_deleted_leaves_the_two_legs() {
    let bracket = rounded_bracket(18.0);
    let done = delete(&bracket, &inner_round(&bracket)).unwrap();
    sound("bracket r18", &done.body);
    let edge = |u: f64| (u * (324.0 - u * u).sqrt() + 324.0 * fmath::asin(u / 18.0)) / 2.0;
    let meet = -(128.0f64.sqrt());
    let lobe = 14.0 * (meet + 14.0) - (edge(meet) - edge(-14.0));
    let want = 40.0 * (464.0 - (324.0 - 81.0 * PI) + lobe);
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let lumps = done.body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(lumps, 2);
    assert_eq!(classify(&done.body, [0.0, -25.5, 4.5]), Where::Outside);
    assert_eq!(classify(&done.body, [0.0, -28.0, 40.0]), Where::Inside);
    assert_eq!(classify(&done.body, [0.0, 0.0, 2.0]), Where::Inside);
}

/// A shaft r10, 40 tall, with a flat at x = 8 (a 5 x 22 box cut off its side).
fn flatted() -> Brep {
    cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 40.0),
        &block([8.0, -11.0, -1.0], [5.0, 22.0, 42.0]),
    )
}

/// The flatted shaft's volume: the disc less the segment past x = 8, 40 tall.
fn flatted_volume() -> f64 {
    let segment = 100.0 * fmath::acos(0.8) - 8.0 * 6.0;
    40.0 * (100.0 * PI - segment)
}

/// `deleting_two_rounds_on_a_shaft_flat_gives_the_flatted_shaft` and
/// `deleting_two_chamfers_on_a_shaft_flat_gives_the_flatted_shaft`: the flat's two long
/// edges rounded r1 (chamfered 0.5), both deleted: the flatted shaft, its faces and volume.
#[test]
fn two_rounds_or_chamfers_on_a_shaft_flat_deleted_give_the_flatted_shaft() {
    let plain = flatted();
    let want = flatted_volume();
    assert!((vol(&plain) - want).abs() <= 1e-9 * want);
    let edges = edges_at(&plain, &[[8.0, 6.0, 20.0], [8.0, -6.0, 20.0]]);
    for (name, b) in [
        ("rounds", round(&plain, &edges, 1.0).unwrap()),
        ("chamfers", chamfer(&plain, &edges, 0.5).unwrap()),
    ] {
        let picks: Vec<FaceId> = b
            .faces()
            .filter(|f| !plain.faces().any(|g| g.surface() == f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(picks.len(), 2, "{name}: {picks:?}");
        deleted(name, &b, &picks, want, plain.faces().count());
    }
}

/// `deleting_a_puck_chamfer_wider_than_its_wall_or_that_wall_is_refused`: a puck r10, 3
/// tall, its top rim chamfered 2 over 1 of wall. The pin refuses both by its chamfer
/// heuristics; scx closes each by its neighbours: the chamfer gone, the plain puck 300 pi;
/// the wall gone, the chamfer's cone r = 11 - z down to the bottom, a frustum r 11 to 8.
#[test]
fn a_puck_s_chamfer_or_the_wall_under_it_deleted_is_closed_by_the_neighbours() {
    let plain = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 3.0);
    let puck = chamfer(&plain, &[edge_at(&plain, [10.0, 0.0, 3.0])], 2.0).unwrap();
    let cone = cones(&puck, false);
    assert_eq!(cone.len(), 1, "{cone:?}");
    deleted("puck chamfer", &puck, &cone, 300.0 * PI, 3);
    let wall = cylinders(&puck);
    assert_eq!(wall.len(), 1, "{wall:?}");
    deleted("puck wall", &puck, &wall, frustum(11.0, 8.0, 3.0), 3);
}

/// `deleting_the_wall_under_a_boss_chamfer_is_still_refused`: the boss's top chamfered 1,
/// its wall deleted. The pin refuses (the wall is no chamfer); scx closes it by the chamfer's
/// cone r = 17 - z down to the plate's top (r 12 there): 6000 plus a frustum r 12 to 4, 8
/// tall.
#[test]
fn the_wall_under_a_boss_chamfer_deleted_is_closed_by_the_chamfer_s_cone() {
    let sharp = bossed();
    let b = chamfer(&sharp, &[edge_at(&sharp, [25.0, 15.0, 13.0])], 1.0).unwrap();
    let wall = cylinders(&b);
    assert_eq!(wall.len(), 1, "{wall:?}");
    deleted(
        "boss wall",
        &b,
        &wall,
        6000.0 + frustum(12.0, 4.0, 8.0),
        sharp.faces().count(),
    );
}

/// `deleting_the_wall_under_a_wide_hole_chamfer_is_still_refused`: a hole r10 chamfered 1,
/// its wall deleted. The pin refuses; scx closes it by the chamfer's cone r = z + 6 down to
/// the bottom (r 6 there): 6000 less a frustum r 6 to 11, 5 tall.
#[test]
fn the_wall_under_a_wide_hole_chamfer_deleted_is_closed_by_the_chamfer_s_cone() {
    let plain = holed(10.0);
    let b = chamfer(&plain, &[edge_at(&plain, [30.0, 15.0, 5.0])], 1.0).unwrap();
    let wall = cylinders(&b);
    assert_eq!(wall.len(), 1, "{wall:?}");
    deleted(
        "wide hole wall",
        &b,
        &wall,
        6000.0 - frustum(6.0, 11.0, 5.0),
        plain.faces().count(),
    );
}

/// `deleting_the_wall_under_a_hole_chamfer_is_still_refused`, which solidcore has since come to
/// build (row PF11984): a hole r3 chamfered 1, its wall deleted. The chamfer's cone r = z - 1 has
/// its apex at z = 1, inside the plate, so it runs on to it and the bottom covers its hole. By hand
/// the plate less the whole cone, r + c wide and as deep, over sizes: the chamfer sets its cone's
/// seam at another angle for each.
#[test]
fn the_wall_under_a_narrow_hole_chamfer_deleted_leaves_the_cone_run_to_its_point() {
    for r in [1.0, 2.5, 3.0, 3.9] {
        for c in [0.5, 1.0] {
            let plain = holed(r);
            let b = chamfer(&plain, &[edge_at(&plain, [20.0 + r, 15.0, 5.0])], c).unwrap();
            let wall = cylinders(&b);
            assert_eq!(wall.len(), 1, "{wall:?}");
            deleted(
                &format!("narrow hole wall r {r} c {c}"),
                &b,
                &wall,
                6000.0 - frustum(0.0, r + c, r + c),
                plain.faces().count(),
            );
        }
    }
}
