// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of concave chamfers whose leg up a wall would pass the wall's rim (row
//! `PF3018`, batch B3; SolidCraft `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4),
//! restated on scx's blend: the plain chamfer is refused, as the pin refuses it, and scx's
//! planner names the floor and walls it would fill past their rims
//! ([`scx_blend::fill_past_rim`]). SolidCraft's build past the refusal (its
//! `chamfer_carrying_face`, a composition of slab, Boolean and blend) stays SolidCraft's until
//! scx answers it up front (rows `PF1520` and `PF1521`); its closed forms for the material
//! added are kept in each test's docs for that row.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{
    block, chamfer, cut, cylinder, edges_at, extrude_on, fillet, full_clean, mm, p2, p3, plane_xy,
    shells, union, vol,
};
use scx_blend::fill_past_rim;
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_planar::Segment;

/// The plain chamfer `d` of the picked floor edges is refused, and the planner fills past
/// the rims of `walls` walls.
fn refused_and_planned(body: &Brep, picks: &[Point3], d: f64, walls: usize, what: &str) {
    match chamfer(body, picks, d) {
        Err(_) => {}
        Ok(_) => panic!("{what}: the plain chamfer built"),
    }
    let edges = edges_at(body, picks);
    let plan = fill_past_rim(body, &edges, mm(d), &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{what}: not planned: {e}"));
    assert_eq!(plan.walls.len(), walls, "{what}: {:?}", plan.walls);
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_pockets_floor_past_its_rim_is_clipped_at_the_top`:
/// a racetrack pocket 0.5 deep in the top of a 60 x 30 x 10 plate (straights 20, ends r 6),
/// its floor's four edges chamfered 1, would pass the rim and is refused; the planner fills
/// past the four walls. (SolidCraft's carried-on build adds `2 x 20 (d h - h²/2)` plus the
/// half turns by Pappus, `2 pi (6 (d h - h²/2) - (d³ - (d - h)³)/6)`; by two distances 0.8
/// along the floor and 1 up the walls, `a (h - h²/2d)` and `2 pi (6 s - a²/2 d/3 (1 - (1 -
/// h/d)³))`.)
#[test]
fn a_concave_chamfer_of_a_pockets_floor_past_its_rim_is_clipped_at_the_top() {
    let (d, h) = (1.0, 0.5);
    let plate = block([0.0, 0.0, 0.0], [60.0, 30.0, 10.0]);
    let track = vec![
        Segment::line(p2(20.0, 9.0), p2(40.0, 9.0)),
        Segment::arc(
            p2(40.0, 15.0),
            p2(40.0, 9.0),
            p2(40.0, 21.0),
            Sense::Forward,
        ),
        Segment::line(p2(40.0, 21.0), p2(20.0, 21.0)),
        Segment::arc(
            p2(20.0, 15.0),
            p2(20.0, 21.0),
            p2(20.0, 9.0),
            Sense::Forward,
        ),
    ];
    let pocket = extrude_on(&plane_xy(), track, vec![], 10.0 - h, 11.0);
    let body = cut(&plate, &pocket);
    let floor = 10.0 - h;
    let picks = [
        p3(30.0, 9.0, floor),
        p3(46.0, 15.0, floor),
        p3(30.0, 21.0, floor),
        p3(14.0, 15.0, floor),
    ];
    refused_and_planned(&body, &picks, d, 4, "racetrack");
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_round_pockets_floor_past_its_rim_fills_the_whole_circle`:
/// a round pocket r 20, 0.5 deep in a 60 x 60 x 10 plate, its floor's edge chamfered 1, is
/// refused; the planner fills past its one wall. (Carried on, SolidCraft adds
/// `2 pi (20 (d h - h²/2) - (d³ - (d - h)³)/6)`.)
#[test]
fn a_concave_chamfer_of_a_round_pockets_floor_past_its_rim_fills_the_whole_circle() {
    let (d, h, r) = (1.0, 0.5, 20.0);
    let plate = block([0.0, 0.0, 0.0], [60.0, 60.0, 10.0]);
    let pocket = cylinder([30.0, 30.0, 10.0 - h], [0.0, 0.0, 1.0], r, 1.0 + h);
    let body = cut(&plate, &pocket);
    refused_and_planned(&body, &[p3(30.0 + r, 30.0, 10.0 - h)], d, 1, "round pocket");
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_slots_floor_past_its_rim_is_clipped_at_the_cylinder`:
/// a slot 4 wide cut along a rod r 10, 20 long, its flat floor at x 9.5, so its walls rise only
/// to x `√96`; both floor edges chamfered 0.5 are refused, and the planner fills past both
/// walls. (Carried on and clipped at the cylinder, SolidCraft adds the chamfer's triangle less
/// what lies outside the circle over both edges' 20.)
#[test]
fn a_concave_chamfer_of_a_slots_floor_past_its_rim_is_clipped_at_the_cylinder() {
    let (big, w, h, d, length) = (10.0_f64, 2.0_f64, 9.5_f64, 0.5_f64, 20.0);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, length);
    let slot = block([h, -w, -1.0], [big + 1.0, w, length + 1.0]);
    let body = cut(&rod, &slot);
    let picks = [p3(h, -w, length / 2.0), p3(h, w, length / 2.0)];
    refused_and_planned(&body, &picks, d, 2, "slot");
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_grooves_curved_floor_past_its_rim_builds`:
/// the slot with its floor on a cylinder r 9.8 about the rod's axis, its walls rising 0.2 or
/// more; both floor edges chamfered 0.3 are refused. (Carried on, SolidCraft's build adds
/// material, less than the triangles' 0.045 over both edges' 20.)
#[test]
fn a_concave_chamfer_of_a_grooves_curved_floor_past_its_rim_builds() {
    let (big, w, d, length) = (10.0_f64, 2.0_f64, 0.3_f64, 20.0);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, length);
    let reach = block([0.0, -w, -1.0], [big + 1.0, w, length + 1.0]);
    let core = cylinder([0.0, 0.0, -2.0], [0.0, 0.0, 1.0], 9.8, length + 4.0);
    let groove = cut(&reach, &core);
    let body = cut(&rod, &groove);
    let on_floor = (9.8_f64 * 9.8 - w * w).sqrt();
    let picks = [
        p3(on_floor, -w, length / 2.0),
        p3(on_floor, w, length / 2.0),
    ];
    assert!(
        chamfer(&body, &picks, d).is_err(),
        "the plain chamfer built"
    );
}

/// SolidCraft's `boss_on_rounded_plate`: a plate 48.5 x 10.5 x 100 with its corner edge at
/// (48.5, 0) rounded 16, a boss r 12.9 standing on its front face, and the plate cut back to
/// x 26.8 below the boss: the boss's base edge is concave.
fn boss_on_rounded_plate() -> Brep {
    let plate = block([0.0, -10.5, -100.0], [48.5, 0.0, 0.0]);
    let plate = fillet(&plate, &[p3(48.5, -5.25, 0.0)], 16.0).unwrap();
    let boss = cylinder(
        [14.388_009_991_673_611, -14.038_301_415_494_109, -24.0],
        [0.0, 0.0, 1.0],
        12.903_487_900_563_94,
        24.0,
    );
    let body = union(&plate, &boss);
    let cutter = block([-1.0, -11.0, -64.0], [26.796_894_836_538_296, 1.0, -24.0]);
    cut(&body, &cutter)
}

/// SolidCraft's `boss_chamfer_section`: the chamfer `d` of the boss's base edge, `d` along
/// the plate's front face (y = -10.5) and the chord `d` round the boss's circle. Its foot on
/// the plane and on the circle (in xy), and the area of its section between the plane, the
/// chamfer's line and the circle.
fn boss_chamfer_section(d: f64) -> ((f64, f64), (f64, f64), f64) {
    let (cx, cy, big, yp): (f64, f64, f64, f64) = (
        14.388_009_991_673_611,
        -14.038_301_415_494_109,
        12.903_487_900_563_94,
        -10.5,
    );
    let turn = 2.0 * fmath::asin(d / (2.0 * big));
    let ex = cx + (big * big - (yp - cy) * (yp - cy)).sqrt();
    let from = fmath::atan2(yp - cy, ex - cx);
    let p = (ex + d, yp);
    let q = (
        cx + big * fmath::cos(from - turn),
        cy + big * fmath::sin(from - turn),
    );
    let triangle = 0.5 * ((p.0 - ex) * (q.1 - yp) - (q.0 - ex) * (p.1 - yp)).abs();
    (p, q, triangle - 0.5 * big * big * (turn - fmath::sin(turn)))
}

/// SolidCraft `blend.rs::a_concave_chamfer_runs_on_past_where_its_face_turns_into_a_round`:
/// the boss's base edge chamfered 5.75 reaches x 32.547 on the plate's front face, past x
/// 32.5 where the face's top edge turns into the r 16 corner. The pin's plain chamfer is
/// refused as too large and SolidCraft carries the face on; scx builds it plainly, one
/// solid, Full-clean, adding the chamfer's section over the boss's 24 less a sliver past the
/// corner's arc under 0.01 mm³ (SolidCraft's bound for the carried-on build).
#[test]
fn a_concave_chamfer_runs_on_past_where_its_face_turns_into_a_round() {
    let body = boss_on_rounded_plate();
    let pick = p3(26.796_894_836_538_296, -10.5, -12.0);
    let out = chamfer(&body, &[pick], 5.75).unwrap_or_else(|e| panic!("refused: {e}"));
    full_clean(&out, "5.75");
    assert_eq!(shells(&out), 1);
    let (_, _, area) = boss_chamfer_section(5.75);
    let short = 24.0 * area - (vol(&out) - vol(&body));
    assert!(
        (-1e-6..0.01).contains(&short),
        "short of the full section by {short}"
    );
}
