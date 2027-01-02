// Written for solidcorex. Apache-2.0.
//! SolidCraft's shell tests of batch B11 (row PF3018) as scx library tests: each body is built
//! from scx's makers, Booleans and blends as SolidCraft's script builds it, shelled by
//! [`scx_offset::shell`], and judged by a closed form, a Full check or a named refusal. Each
//! test names the SolidCraft test it restates and its file.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_planar::Segment;

use crate::sc_b11::{
    block, chamfer, common, cut, cylinder, extrude_xy, face_at, fillet, inside, mm, p2, polygon,
    rel, shelled, solid_shells, sound, sphere, torus, union, vol, with_cx,
};

/// SolidCraft `engine/src/extent_tests.rs::shell_outside_and_both_on_a_cylinder`: a cylinder
/// of radius 10 and height 20 shelled 2 with its top open, the wall outside (every face but the
/// top moved 2 out) and on both sides (the faces moved 1 out, then a wall of 2 inside them).
#[test]
fn shell_outside_and_both_on_a_cylinder() {
    let c = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let top = face_at(&c, [0.0, 0.0, 20.0]);
    let out = with_cx(|cx| shell(&c, &[top], mm(2.0), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("outside: {e:?}"))
        .body;
    sound("outside", &out);
    let want = PI * (144.0 * 22.0 - 100.0 * 20.0);
    assert!(
        rel(vol(&out), want) < 1e-9,
        "outside: {} vs {want}",
        vol(&out)
    );
    // both: the wall and the floor 1 out, the open top where it was, then 2 in from there
    let asks: Vec<_> = c
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != top)
        .map(|f| (f, mm(1.0)))
        .collect();
    let grown = with_cx(|cx| offset_faces(&c, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("both, grown: {e:?}"))
        .body;
    let both = shelled(&grown, &[[0.0, 0.0, 20.0]], 2.0).unwrap_or_else(|e| panic!("both: {e:?}"));
    sound("both", &both);
    let want = PI * (121.0 * 21.0 - 81.0 * 19.0);
    assert!(
        rel(vol(&both), want) < 1e-9,
        "both: {} vs {want}",
        vol(&both)
    );
}

/// The volume of a ball of radius `r` less its cap above `z`.
fn ball_below(r: f64, z: f64) -> f64 {
    let h = r - z;
    4.0 / 3.0 * PI * fmath::powi(r, 3) - PI * h * h * (3.0 * r - h) / 3.0
}

/// SolidCraft `engine/src/tests.rs::a_hole_just_inside_the_rim_of_a_small_flat_on_a_large_sphere_shells`
/// (#26778): a ball of radius 500 cut flat at z = 499.99975 (a flat 1 across), a blind hole of
/// radius 0.06 and depth 0.5 whose wall is 0.00002 inside the flat's rim, shelled closed by
/// 0.06. The hollow is the ball of 499.94 cut flat at 499.93975 less the hole's wall moved out
/// to radius 0.12 over the same 0.5; the moved wall runs past the hollow's flat rim by less
/// than 2e-6 mm3 of the hollow's sphere (SolidCraft's bound), so the volume is the closed form
/// within 1e-10.
#[test]
fn a_hole_just_inside_the_rim_of_a_small_flat_on_a_large_sphere_shells() {
    let ball = sphere([0.0; 3], 500.0);
    let flat = cut(
        &ball,
        &block([-501.0, -501.0, 499.999_75], [1002.0, 1002.0, 500.0]),
    );
    let part = cut(
        &flat,
        &cylinder([0.439_98, 0.0, 499.499_75], [0.0, 0.0, 1.0], 0.06, 0.5),
    );
    let hollow = shelled(&part, &[], 0.06).unwrap_or_else(|e| panic!("{e:?}"));
    sound("hollow", &hollow);
    assert_eq!(solid_shells(&hollow), 2, "the wall and its cavity");
    let body = ball_below(500.0, 499.999_75) - PI * 0.06 * 0.06 * 0.5;
    let cavity = ball_below(499.94, 499.939_75) - PI * 0.12 * 0.12 * 0.5;
    let v = vol(&hollow);
    assert!(rel(v, body - cavity) < 1e-10, "{v} vs {}", body - cavity);
}

/// SolidCraft `engine/src/tests.rs::a_sketch_spline_cut_keeps_one_wall_and_shells_at_two_mm`:
/// a 40 x 30 x 20 block cut through along a cubic sketch spline (the Bezier through (-10, 15),
/// (10, 17), (30, 13), (50, 15)) keeps one spline wall, three straight walls and two caps; it
/// shells 2 open at the top. The spline's rise from y = 15 is `6t(1-t)(1-2t)` with
/// `x = -10 + 60t`, odd about the middle, so the block keeps 40 x 15 x 20 exactly; the spline
/// stays within 14.42 and 15.58, so the cavity holds x 2..38, y 2..12, z 2..20 and lies in
/// x 2..38, y 2..13.58, z 2..20.
#[test]
fn a_sketch_spline_cut_keeps_one_wall_and_shells_at_two_mm() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let mut outline = vec![Segment::cubic(
        p2(-10.0, 15.0),
        p2(10.0, 17.0),
        p2(30.0, 13.0),
        p2(50.0, 15.0),
    )];
    outline.extend([
        Segment::line(p2(50.0, 15.0), p2(50.0, 40.0)),
        Segment::line(p2(50.0, 40.0), p2(-10.0, 40.0)),
        Segment::line(p2(-10.0, 40.0), p2(-10.0, 15.0)),
    ]);
    let cutter = extrude_xy(outline, 0.0, 20.0);
    let part = cut(&b, &cutter);
    sound("cut", &part);
    let before = vol(&part);
    assert!(rel(before, 40.0 * 15.0 * 20.0) < 1e-9, "{before}");
    assert_eq!(
        part.faces().count(),
        6,
        "one spline wall, three straight walls, two caps"
    );
    let hollow = shelled(&part, &[[20.0, 7.0, 20.0]], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("shell", &hollow);
    let after = vol(&hollow);
    assert!(
        after < before - 36.0 * 10.0 * 18.0 && after > before - 36.0 * 11.58 * 18.0,
        "{after} of {before}"
    );
}

/// SolidCraft's `lens_volume` (`engine/src/tests/robustness.rs`): the ball of radius `ball`
/// about a point of the circle of radius 50, cut out of the ring tube of radius `tube` about
/// that circle, by Simpson's rule over the tube's radius (2000 steps) of each circle's arc in
/// the ball (256 points round it).
fn lens_volume(tube: f64, ball: f64) -> f64 {
    const MAJOR: f64 = 50.0;
    let (n, m) = (2000_u32, 256_u32);
    let h = tube / f64::from(n);
    let mut total = 0.0;
    for i in 0..=n {
        let t = f64::from(i) * h;
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let ring: f64 = (0..m)
            .map(|j| {
                let rho = MAJOR + t * fmath::cos(TAU * f64::from(j) / f64::from(m));
                rho * 2.0 * fmath::acos(1.0 + (t * t - ball * ball) / (2.0 * MAJOR * rho))
            })
            .sum::<f64>()
            * TAU
            / f64::from(m);
        total += weight * t * ring;
    }
    total * h / 3.0
}

/// SolidCraft `engine/src/tests/robustness.rs::a_closed_hollow_of_a_tiny_lens_builds_and_measures`
/// (#18373, stress S1195): the lens where a ball of diameter 1.2 meets a ring tube of
/// diameter 1 about a circle of radius 50, hollowed closed by 0.06 and 0.1. Each hollow is
/// one solid with its cavity as a second shell, passes the Full check, and is the lens less
/// its inward offset (the ball of 0.6 - w out of the tube of 0.5 - w).
#[test]
fn a_closed_hollow_of_a_tiny_lens_builds_and_measures() {
    let lens = common(&torus([0.0; 3], 50.0, 0.5), &sphere([50.0, 0.0, 0.0], 0.6));
    for wall in [0.06, 0.1] {
        let hollow = shelled(&lens, &[], wall).unwrap_or_else(|e| panic!("{wall}: {e:?}"));
        sound(&format!("{wall}"), &hollow);
        assert_eq!(
            solid_shells(&hollow),
            2,
            "{wall}: the lens's wall and its cavity"
        );
        let want = lens_volume(0.5, 0.6) - lens_volume(0.5 - wall, 0.6 - wall);
        let v = vol(&hollow);
        assert!((v - want).abs() < 1e-9 * want, "{wall}: {v} vs {want}");
    }
}

/// SolidCraft's `rounded_box` (`engine/src/tests/robustness.rs`): an `l x w x h` box with its
/// vertical edges rounded `r` and its bottom loop `rho`, by Pappus for the bottom round about
/// each corner's axis.
fn rounded_box(l: f64, w: f64, h: f64, r: f64, rho: f64) -> f64 {
    let a = (1.0 - PI / 4.0) * rho * rho;
    let xbar = rho * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    l * w * h
        - (4.0 - PI) * r * r * h
        - a * (2.0 * (l - 2.0 * r) + 2.0 * (w - 2.0 * r))
        - 2.0 * PI * (r - xbar) * a
}

/// SolidCraft `engine/src/tests/robustness.rs::shell_of_a_filleted_box`: a 60 x 40 x 30 box,
/// its vertical edges rounded 5 and its bottom loop 3 (round the corners as spindle tori),
/// shelled 2 open at the top: the box less the 56 x 36 x 28 box rounded 3 and 1.
#[test]
fn shell_of_a_filleted_box() {
    let b = block([0.0; 3], [60.0, 40.0, 30.0]);
    let b = fillet(
        &b,
        &[
            [0.0, 0.0, 15.0],
            [60.0, 0.0, 15.0],
            [60.0, 40.0, 15.0],
            [0.0, 40.0, 15.0],
        ],
        5.0,
    );
    let b = fillet(
        &b,
        &[
            [30.0, 0.0, 0.0],
            [60.0, 20.0, 0.0],
            [30.0, 40.0, 0.0],
            [0.0, 20.0, 0.0],
        ],
        3.0,
    );
    let s = shelled(&b, &[[30.0, 20.0, 30.0]], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("shell", &s);
    // #5129: the arcs its rounds share with their corners are bounded in closed form, not cut into
    // thousands of pieces: the check took 58,000 units in 0.13.0, and 125,000 after #4543
    let paid = with_cx(|cx| {
        scx_check::check(&s, cx, scx_check::Scope::Full).unwrap();
        cx.scratch.charged()
    });
    assert!(paid < 30_000, "{paid} units");
    let want = rounded_box(60.0, 40.0, 30.0, 5.0, 3.0) - rounded_box(56.0, 36.0, 28.0, 3.0, 1.0);
    let v = vol(&s);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}

/// SolidCraft `engine/src/tests/robustness.rs::shell_of_the_tutorial_plate`: a 60 x 40 x 15
/// plate, its top front edge and its front right edge rounded 2, shelled open at the top.
/// At 2 the rounds' insides close to sharp edges: the cavity is the sharp 56 x 36 box from
/// z = 2 up through the top. At 1.5 the cavity is 57 x 37 x 12 with rounds of 0.5 (corner
/// `a = (1 - pi/4) 0.25` along 57 and 12), opened by its top face (57 x 36.5) swept up
/// through the top: SolidCraft's estimate, which leaves out the rounds' corner and the
/// vertical round past z = 13.5, each under `2a`, 1.5e-5 of the volume; 1e-4 holds them.
#[test]
fn shell_of_the_tutorial_plate() {
    let b = block([0.0; 3], [60.0, 40.0, 15.0]);
    let b = fillet(&b, &[[30.0, 0.0, 15.0], [60.0, 0.0, 7.0]], 2.0);
    let body = vol(&b);
    let s = shelled(&b, &[[30.0, 20.0, 15.0]], 2.0).unwrap_or_else(|e| panic!("2: {e:?}"));
    sound("2", &s);
    let want = body - 56.0 * 36.0 * 13.0;
    assert!(rel(vol(&s), want) < 1e-9, "2: {} vs {want}", vol(&s));
    let s = shelled(&b, &[[30.0, 20.0, 15.0]], 1.5).unwrap_or_else(|e| panic!("1.5: {e:?}"));
    sound("1.5", &s);
    let a = (1.0 - PI / 4.0) * 0.25;
    let want = body - (57.0 * 37.0 * 12.0 - a * (57.0 + 12.0)) - 57.0 * 36.5 * 1.5;
    assert!(rel(vol(&s), want) < 1e-4, "1.5: {} vs {want}", vol(&s));
}

/// SolidCraft `engine/src/tests/robustness.rs::shell_thicker_than_a_chamfer_drops_the_chamfer_from_its_cavity`
/// (#17130): a 0.5 chamfer on a right-angled edge narrows by `2t tan 22.5` and closes at
/// t = 0.854; at a wall of 2 the cavity is the unchamfered part's, the outside keeps the
/// chamfer (a prism of 0.5^2/2 by its length).
///
/// First part: 37.5 x 37.5 x 7.5 with a 10 x 17.5 slot, the top edge of the slot's wall
/// x = 22.5 chamfered, open at the bottom. Second: 20 x 40 x 15 with a 7.5 x 20 slot, the top
/// edge of the slot's wall x = 5 chamfered, open at the side x = 20.
#[test]
fn shell_thicker_than_a_chamfer_drops_the_chamfer_from_its_cavity() {
    let first = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [37.5, 0.0],
            [37.5, 37.5],
            [22.5, 37.5],
            [22.5, 20.0],
            [12.5, 20.0],
            [12.5, 37.5],
            [0.0, 37.5],
        ]),
        0.0,
        7.5,
    );
    let first = chamfer(&first, &[[22.5, 28.75, 7.5]], 0.5);
    let s = shelled(&first, &[[17.0, 17.5, 0.0]], 2.0).unwrap_or_else(|e| panic!("first: {e:?}"));
    sound("first", &s);
    let want = (37.5 * 37.5 - 10.0 * 17.5) * 7.5 - 0.125 * 17.5 - (33.5 * 33.5 - 14.0 * 17.5) * 5.5;
    assert!(
        (vol(&s) - want).abs() < 1e-6,
        "first: {} vs {want}",
        vol(&s)
    );

    let second = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 40.0],
            [12.5, 40.0],
            [12.5, 20.0],
            [5.0, 20.0],
            [5.0, 40.0],
            [0.0, 40.0],
        ]),
        0.0,
        15.0,
    );
    let second = chamfer(&second, &[[5.0, 30.0, 15.0]], 0.5);
    let s = shelled(&second, &[[20.0, 20.0, 7.5]], 2.0).unwrap_or_else(|e| panic!("second: {e:?}"));
    sound("second", &s);
    let want =
        (20.0 * 40.0 - 7.5 * 20.0) * 15.0 - 0.125 * 20.0 - (18.0 * 36.0 - 11.5 * 20.0) * 11.0;
    assert!(
        (vol(&s) - want).abs() < 1e-6,
        "second: {} vs {want}",
        vol(&s)
    );
}

/// SolidCraft `engine/tests/shell_regressions.rs::a_shell_thicker_than_half_a_rib_in_the_middle_of_a_face_keeps_the_rib_solid`
/// (#17065): a 40 x 20 x 10 box with a 3 x 10 rib along the middle of its top, shelled open
/// at the bottom by a wall thicker than half the rib: the rib stays solid and the cavity is
/// `(40 - 2t) x (20 - 2t) x (10 - t)`.
#[test]
fn a_shell_thicker_than_half_a_rib_in_the_middle_of_a_face_keeps_the_rib_solid() {
    let b = union(
        &block([0.0; 3], [40.0, 20.0, 10.0]),
        &block([0.0, 8.5, 10.0], [40.0, 3.0, 10.0]),
    );
    for t in [1.6, 2.0] {
        let s = shelled(&b, &[[20.0, 10.0, 0.0]], t).unwrap_or_else(|e| panic!("{t}: {e:?}"));
        sound(&format!("{t}"), &s);
        let want = 40.0 * 20.0 * 10.0 + 40.0 * 3.0 * 10.0
            - (40.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - t);
        assert!(rel(vol(&s), want) < 1e-9, "{t}: {} vs {want}", vol(&s));
    }
}

/// SolidCraft's `box_on_box` (`engine/tests/shell_regressions.rs`): the box
/// [0, 25] x [0, 17.5] x [0, 35] with the box [7.5, 22.5] x [0, 17.5 + o] x [35, 42.5] on it,
/// overhanging the lower box's back face by `o`: a saddle corner where the top box's left
/// face meets the lower box's back face.
fn box_on_box(o: f64) -> scx_brep::Brep {
    union(
        &block([0.0; 3], [25.0, 17.5, 35.0]),
        &block([7.5, 0.0, 35.0], [15.0, 17.5 + o, 7.5]),
    )
}

/// The volume of [`box_on_box`] shelled `t` with its bottom open: the solid less the cavity
/// in the lower box, over it in the top box, and in the overhang.
fn open_bottom_shell_volume(o: f64, t: f64) -> f64 {
    let solid = 25.0 * 17.5 * 35.0 + 15.0 * (17.5 + o) * 7.5;
    let lower = (25.0 - 2.0 * t) * (17.5 - 2.0 * t) * (35.0 - t);
    let above = (15.0 - 2.0 * t) * (17.5 - 2.0 * t) * 7.5;
    let overhang = (15.0 - 2.0 * t) * o * (7.5 - 2.0 * t);
    solid - lower - above - overhang
}

/// SolidCraft `engine/tests/shell_regressions.rs::shell_box_on_box_overhanging_saddle_corner`
/// (robustness seed 83): the overhang 2.5, the top box's left face x = 7.5 opened, the
/// bottom closed. The cavity runs out to the opened face: [1.5, 23.5] x [1.5, 16] x
/// [1.5, 33.5] in the lower box, [7.5, 21] x [1.5, 16] x [33.5, 41] over it and
/// [7.5, 21] x [16, 18.5] x [36.5, 41] in the overhang.
#[test]
fn shell_box_on_box_overhanging_saddle_corner() {
    let s =
        shelled(&box_on_box(2.5), &[[7.5, 17.5, 38.75]], 1.5).unwrap_or_else(|e| panic!("{e:?}"));
    sound("saddle", &s);
    let want = 25.0 * 17.5 * 35.0 + 15.0 * 20.0 * 7.5
        - 22.0 * 14.5 * 32.0
        - 13.5 * 14.5 * 7.5
        - 13.5 * 2.5 * 4.5;
    assert!(rel(vol(&s), want) < 1e-9, "{} vs {want}", vol(&s));
}

/// SolidCraft `engine/tests/shell_regressions.rs::shell_saddle_corner_volume_is_exact`: the
/// same saddle corner open at the bottom, every face round the corner moved.
#[test]
fn shell_saddle_corner_volume_is_exact() {
    for t in [1.0, 1.5] {
        let s = shelled(&box_on_box(2.5), &[[12.5, 8.75, 0.0]], t)
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        sound(&format!("{t}"), &s);
        let want = open_bottom_shell_volume(2.5, t);
        assert!(rel(vol(&s), want) < 1e-9, "{t}: {} vs {want}", vol(&s));
    }
}

/// SolidCraft `engine/tests/shell_regressions.rs::shell_saddle_corner_with_an_overhang_thinner_than_the_wall`:
/// an overhang of 1 under a wall of 1.5, whose cavity is only 1 deep.
#[test]
fn shell_saddle_corner_with_an_overhang_thinner_than_the_wall() {
    let s =
        shelled(&box_on_box(1.0), &[[12.5, 8.75, 0.0]], 1.5).unwrap_or_else(|e| panic!("{e:?}"));
    sound("thin overhang", &s);
    let want = open_bottom_shell_volume(1.0, 1.5);
    assert!(rel(vol(&s), want) < 1e-9, "{} vs {want}", vol(&s));
}

/// SolidCraft `kernel-solidcore/src/modify_history_tests.rs::a_notched_half_torus_shell_opens_at_the_picked_plane`:
/// the upper half of a ring of radius 500 and tube 0.5, notched by a cylinder of radius 0.06
/// at (0, 500.5), shelled 0.05 open at its flat face: opposite the notch the wall holds tube
/// radii 0.45 to 0.5, and just above the opened flat there is no material.
#[test]
fn a_notched_half_torus_shell_opens_at_the_picked_plane() {
    let ring = torus([0.0; 3], 500.0, 0.5);
    let half = cut(&ring, &block([-501.5, -501.5, -1.5], [1003.0, 1003.0, 1.5]));
    let part = cut(
        &half,
        &cylinder([0.0, 500.5, 0.0], [0.0, 0.0, 1.0], 0.06, 0.25),
    );
    let s = shelled(&part, &[[500.0, 0.0, 0.0]], 0.05).unwrap_or_else(|e| panic!("{e:?}"));
    sound("half ring", &s);
    assert!(
        inside(&s, [0.0, -500.0, 0.475]),
        "the wall opposite the notch"
    );
    assert!(
        !inside(&s, [0.0, -500.0, 0.025]),
        "the opening above the flat"
    );
}

/// The area inside the union of two discs of radius `r` whose centres are `d` apart.
fn two_discs(r: f64, d: f64) -> f64 {
    let lens = 2.0 * r * r * fmath::acos(d / (2.0 * r)) - 0.5 * d * (4.0 * r * r - d * d).sqrt();
    2.0 * PI * r * r - lens
}

/// SolidCraft `kernel-solidcore/src/modify_history_tests.rs::a_closed_shell_of_crossing_bosses_says_it_does_not_close_into_a_solid`
/// (#18284): a 100 x 100 x 50 block with two bosses of radius 10 and height 20 on top, 18
/// apart, shelled closed. At 2 the bosses' insets (radius 8, 16 across) miss each other: the way
/// between them is rounded about the edge where the bosses' sides cross (issue #4671; scx refused
/// this by name up to 0.11.0). The volume is by hand: the block and twenty times the bosses'
/// section, less the 96 x 96 x 46 inset and twenty times the section's points at least 2 from its
/// outline. At 0.5 the insets (9.5) still cross: the shell builds, the block
/// less its 99 x 99 x 49 inset and the two discs of 9.5 over 20.
#[test]
fn a_closed_shell_of_crossing_bosses_says_it_does_not_close_into_a_solid() {
    let b = block([-50.0, -50.0, 0.0], [100.0, 100.0, 50.0]);
    let boss = |y: f64| cylinder([20.0, y, 50.0], [0.0, 0.0, 1.0], 10.0, 20.0);
    let b = union(&union(&b, &boss(-9.0)), &boss(9.0));
    let s = shelled(&b, &[], 2.0).unwrap_or_else(|e| panic!("2: {e:?}"));
    sound("2", &s);
    assert!(rel(vol(&s), 80_117.578_013) < 1e-8, "{}", vol(&s));
    let s = shelled(&b, &[], 0.5).unwrap_or_else(|e| panic!("0.5: {e:?}"));
    sound("0.5", &s);
    let want = 100.0 * 100.0 * 50.0 + two_discs(10.0, 18.0) * 20.0
        - (99.0 * 99.0 * 49.0 + two_discs(9.5, 18.0) * 20.0);
    assert!(rel(vol(&s), want) < 1e-9, "0.5: {} vs {want}", vol(&s));
}

/// The crest prism's section (SolidCraft's #18239 S0711 in small): a base 20 wide rising in
/// straight flanks to a crest 2 wide at height 10, an arc of radius 20 about
/// `(0, 10 - sqrt 399)`.
fn crest() -> scx_brep::Brep {
    let top = 399f64.sqrt();
    let c = p2(0.0, 10.0 - top);
    let section = vec![
        Segment::line(p2(-10.0, 0.0), p2(10.0, 0.0)),
        Segment::line(p2(10.0, 0.0), p2(1.0, 10.0)),
        Segment::arc(c, p2(1.0, 10.0), p2(-1.0, 10.0), scx_planar::Sense::Forward),
        Segment::line(p2(-1.0, 10.0), p2(-10.0, 0.0)),
    ];
    extrude_xy(section, 0.0, 30.0)
}

/// The area of the crest's section moved `d` in: the section is convex, the base's and
/// flanks' half-planes and the disc of radius 20 together, so its inset is theirs moved `d`
/// in (the disc's radius `20 - d`): the polygon of the moved base's ends and the moved flanks'
/// meets with that circle, plus the circle's segment over the crest's moved chord.
fn crest_inset_area(d: f64) -> f64 {
    let (cy, r) = (10.0 - 399f64.sqrt(), 20.0 - d);
    // the right flank from (10, 0) to (1, 10): its inward normal (-10, -9)/|.|; its line
    // moved in is `10 x + 9 y = 100 - d sqrt 181`
    let k = 100.0 - d * 181f64.sqrt();
    // the moved base y = d meets it at x = (k - 9d)/10
    let base_x = (k - 9.0 * d) / 10.0;
    // the moved flank meets the circle x^2 + (y - cy)^2 = r^2 (upper root)
    // x = (k - 9 y)/10: 100 r^2 = (k - 9y)^2 + 100 (y - cy)^2
    let (qa, qb, qc) = (
        181.0,
        -18.0 * k - 200.0 * cy,
        k * k + 100.0 * cy * cy - 100.0 * r * r,
    );
    let y = (-qb + (qb * qb - 4.0 * qa * qc).sqrt()) / (2.0 * qa);
    let x = (k - 9.0 * y) / 10.0;
    // the polygon (-base_x, d), (base_x, d), (x, y), (-x, y)
    let trapezoid = (base_x + x) * (y - d);
    let half = fmath::asin(x / r);
    let segment = r * r * (half - fmath::sin(half) * fmath::cos(half));
    trapezoid + segment
}

/// SolidCraft `kernel-solidcore/src/modify_history_tests.rs::a_closed_shell_whose_crest_closes_says_an_edge_closes_to_nothing`
/// (#18239 S0711 in small): a 30 long prism of the crest section shelled closed. The crest's
/// offset shortens by about 0.89 of the wall and closes past about 2.25. SolidCraft's kernel
/// refuses the wall of 3 there (an edge of the offset vanishes); scx builds it, and builds it
/// right: the moved flanks meet below the moved crest's circle, so the cavity's section is the
/// triangle of the moved base and flanks, over 30 - 2 x 3. At 1.5 the crest keeps: the prism
/// less its section's inset over 30 - 2 x 1.5.
#[test]
fn a_closed_shell_whose_crest_closes_says_an_edge_closes_to_nothing() {
    let b = crest();
    // at 3: the moved flanks `10 x + 9 y = k` (and its mirror) meet on the axis at y = k / 9,
    // inside the moved crest's circle (radius 17 about (0, cy)), so the crest is gone and the
    // section's inset is the triangle on the moved base y = 3
    let (d, cy) = (3.0, 10.0 - 399f64.sqrt());
    let k = 100.0 - d * 181f64.sqrt();
    let apex = k / 9.0;
    assert!(
        apex - cy < 20.0 - d,
        "the moved flanks meet inside the moved crest's circle"
    );
    let triangle = (k - 9.0 * d) / 10.0 * (apex - d);
    let s = shelled(&b, &[], d).unwrap_or_else(|e| panic!("3: {e:?}"));
    sound("3", &s);
    let want = crest_inset_area(0.0) * 30.0 - triangle * (30.0 - 2.0 * d);
    assert!(rel(vol(&s), want) < 1e-9, "3: {} vs {want}", vol(&s));
    let s = shelled(&b, &[], 1.5).unwrap_or_else(|e| panic!("1.5: {e:?}"));
    sound("1.5", &s);
    let want = crest_inset_area(0.0) * 30.0 - crest_inset_area(1.5) * 27.0;
    assert!(
        rel(vol(&b), crest_inset_area(0.0) * 30.0) < 1e-12,
        "the section's own area"
    );
    assert!(rel(vol(&s), want) < 1e-9, "1.5: {} vs {want}", vol(&s));
}

/// SolidCraft `kernel-solidcore/src/modify_history_tests.rs::a_shell_hint_on_a_thin_rod_builds_when_used`
/// (#20781): a rod of radius 1 shelled 2 open at the top cannot fit; the room the refusal
/// names builds when used. The room is the radius less two zones (row PF3061): the cavity it
/// leaves is a hole of radius two zones over the rod less its floor.
#[test]
fn a_shell_hint_on_a_thin_rod_builds_when_used() {
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.0, 10.0);
    let zone = rod.resolution().zone().mm();
    let top = [0.2, 0.2, 10.0];
    match shelled(&rod, &[top], 2.0) {
        Err(OffsetError::WallTooThin { room, .. }) => {
            let w = room.mm();
            assert_eq!(w, 1.0 - 2.0 * zone, "the radius less two zones");
            let s =
                shelled(&rod, &[top], w).unwrap_or_else(|e| panic!("the room named, {w}: {e:?}"));
            sound("room", &s);
            let want = PI * 10.0 - PI * 4.0 * zone * zone * (10.0 - w);
            assert!(rel(vol(&s), want) < 1e-12, "{} vs {want}", vol(&s));
        }
        other => panic!("{:?}", other.map(|s| vol(&s))),
    }
}

/// Row PF3061: the room a thin rod's shell names builds wherever the rod stands, its cavity
/// whole. Near a cavity radius of one zone the cavity is kept or dropped by the rounding of
/// the moved surface's points (radius 1 at the origin drops it, 0.3 keeps it), and half a zone
/// less a few ulps refuses off the origin, so the room leaves the radius at two zones: rods of
/// radius 1 and 0.3 at the origin, at (1000, -700, 300) and at (12.345, 6.789, -3.21), and
/// one tilted.
#[test]
fn a_thin_rod_s_shell_room_builds_wherever_the_rod_stands() {
    let cases = [
        ([0.0; 3], [0.0, 0.0, 1.0], 1.0),
        ([1000.0, -700.0, 300.0], [0.0, 0.0, 1.0], 1.0),
        ([1000.0, -700.0, 300.0], [0.0, 0.0, 1.0], 0.3),
        ([12.345, 6.789, -3.21], [0.0, 0.0, 1.0], 0.3),
        ([0.0; 3], [0.6, 0.0, 0.8], 1.0),
    ];
    for (o, axis, r) in cases {
        let rod = cylinder(o, axis, r, 10.0);
        let zone = rod.resolution().zone().mm();
        // on the top face: its centre moved 0.1 along y, square to every axis here
        let top = [o[0] + 10.0 * axis[0], o[1] + 0.1, o[2] + 10.0 * axis[2]];
        let case = format!("r {r} at {o:?} along {axis:?}");
        match shelled(&rod, &[top], 2.0 * r) {
            Err(OffsetError::WallTooThin { room, .. }) => {
                let w = room.mm();
                assert_eq!(w, r - 2.0 * zone, "{case}");
                let s = shelled(&rod, &[top], w).unwrap_or_else(|e| panic!("{case}, {w}: {e:?}"));
                sound(&case, &s);
                let want = PI * r * r * 10.0 - PI * 4.0 * zone * zone * (10.0 - w);
                assert!(rel(vol(&s), want) < 1e-11, "{case}: {} vs {want}", vol(&s));
            }
            other => panic!("{case}: {:?}", other.map(|s| vol(&s))),
        }
    }
}

/// Row PF3289 (the owner's 12-12 ruling: geometry under the resolution does not exist): a
/// thin rod shelled open at its top with a wall that leaves its cavity a diameter under the
/// zone (the coordinator's 12-12 measure) has no cavity at the resolution, so the cavity is
/// gone: radius 0, 0.25 and 0.49 zones. The rod comes back whole
/// and the top, asked open, is named by a `PickNotHonoured` warning naming the rod's wall,
/// never a silent drop or a `ClosesBand` refusal, wherever the rod stands; just past the zone
/// the cavity builds, exact, for these rods with ends square to the axis (1.05 and 1.5 zones at
/// every place here; a slanted end is not Full clean there, row PF3333). From half a zone to
/// one, by fortieths of a zone (row PF3398), the cavity stays and is built in closed form,
/// exact, open or closed, where it was refused naming the room (and dropped silently, refused
/// `NoSolid` or `ClosesBand` before that). At exactly half a zone the float of `r - w`
/// decides, as any bound does. Closed (no face open) the cavity is gone
/// the same way: the rod comes back whole with one `CavityGone` warning naming its wall, not
/// a `WallTooThin` refusal. A rod cut by a slanted plane, open there, is gone the same way.
#[test]
fn a_thin_rod_s_cavity_within_the_resolution_is_gone_with_a_warning() {
    let cases = [
        ([0.0; 3], [0.0, 0.0, 1.0], 1.0),
        ([1000.0, -700.0, 300.0], [0.0, 0.0, 1.0], 1.0),
        ([1000.0, -700.0, 300.0], [0.0, 0.0, 1.0], 0.3),
        ([12.345, 6.789, -3.21], [0.0, 0.0, 1.0], 0.3),
        ([0.0; 3], [0.6, 0.0, 0.8], 1.0),
    ];
    for (o, axis, r) in cases {
        let rod = cylinder(o, axis, r, 10.0);
        let zone = rod.resolution().zone().mm();
        let whole = vol(&rod);
        let top = face_at(
            &rod,
            [o[0] + 10.0 * axis[0], o[1] + 0.1, o[2] + 10.0 * axis[2]],
        );
        let side = rod
            .faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .unwrap()
            .id();
        for k in [0.0, 0.25, 0.49].into_iter().chain(fortieths()) {
            let w = r - k * zone;
            if 2.0 * (r - w) >= zone {
                for open in [vec![top], vec![]] {
                    let case = format!("r {r} at {o:?}, cavity {k} zone, open {}", open.len());
                    let len = if open.is_empty() {
                        10.0 - 2.0 * w
                    } else {
                        10.0 - w
                    };
                    band(&case, &rod, &open, w, Join::Extend, len);
                }
                continue;
            }
            let case = format!("r {r} at {o:?} along {axis:?}, cavity {k} zone");
            let done = with_cx(|cx| shell(&rod, &[top], mm(-w), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(vol(&done.body), whole, "{case}: the rod whole");
            assert_eq!(
                done.report.warnings,
                [scx_brep::op::Warning {
                    entity: scx_brep::Entity::Face(top),
                    kind: scx_brep::op::WarningKind::PickNotHonoured {
                        why: scx_brep::op::NotHonoured::ShellCavityGone { face: side },
                    },
                }],
                "{case}"
            );
            sound(&case, &done.body);
            // closed: gone the same way, the rod's wall named
            let done = with_cx(|cx| shell(&rod, &[], mm(-w), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}, closed: {e:?}"));
            assert_eq!(vol(&done.body), whole, "{case}, closed: the rod whole");
            assert_eq!(
                done.report.warnings,
                [scx_brep::op::Warning {
                    entity: scx_brep::Entity::Face(side),
                    kind: scx_brep::op::WarningKind::CavityGone,
                }],
                "{case}, closed"
            );
            sound(&format!("{case}, closed"), &done.body);
        }
        // just past the zone the cavity is there and builds
        for k in [1.05, 1.5] {
            let w = r - k * zone;
            let case = format!("r {r} at {o:?} along {axis:?}, cavity {k} zone");
            let done = with_cx(|cx| shell(&rod, &[top], mm(-w), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert!(
                done.report.warnings.is_empty(),
                "{case}: {:?}",
                done.report.warnings
            );
            sound(&case, &done.body);
            let c = k * zone;
            let want = whole - PI * c * c * (10.0 - w);
            assert!(
                rel(vol(&done.body), want) < 1e-11,
                "{case}: {} vs {want}",
                vol(&done.body)
            );
        }
    }
}

/// Row PF3289 with a slanted end: a rod of radius 1 along (0.6, 0, 0.8), cut by the plane
/// z = 5 (its top an ellipse, not square to the axis), shelled with a wall that leaves its
/// cavity a diameter under the zone (0 and 0.49 zones from the axis), open at the slanted top or
/// closed. The cavity is gone
/// as for a square end: the rod whole, the top named `ShellCavityGone` (open) or the wall
/// named `CavityGone` (closed), Full clean. Past the zone the slanted cavity is left to row
/// PF3333 (its body is not Full clean at 1.05 to 1.5 zones); from half a zone to one, by
/// fortieths, the cavity is built in closed form (row PF3398), its rim on the slanted top an
/// ellipse, where the wall was refused naming the room.
#[test]
fn a_slanted_rod_s_cavity_within_the_resolution_is_gone_with_a_warning() {
    let rod = cut(
        &cylinder([0.0; 3], [0.6, 0.0, 0.8], 1.0, 10.0),
        &block([-50.0, -50.0, 5.0], [100.0, 100.0, 100.0]),
    );
    sound("slanted rod", &rod);
    let zone = rod.resolution().zone().mm();
    let whole = vol(&rod);
    assert!(rel(whole, PI * 6.25) < 1e-11, "{whole}");
    let top = face_at(&rod, [3.75, 0.1, 5.0]);
    let side = rod
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    for k in fortieths() {
        let w = 1.0 - k * zone;
        // along the axis from the bottom moved up `w` to the top (z = 5) or the top moved down
        // `w` (`z = 5 - w`, at 5 / 0.8 along the axis)
        for (open, len) in [(vec![top], 6.25 - w), (vec![], (5.0 - w) / 0.8 - w)] {
            let case = format!("slanted, cavity {k} zone, open {}", open.len());
            band(&case, &rod, &open, w, Join::Extend, len);
        }
    }
    for k in [0.0, 0.49] {
        let w = 1.0 - k * zone;
        for (open, entity, kind) in [
            (
                vec![top],
                scx_brep::Entity::Face(top),
                scx_brep::op::WarningKind::PickNotHonoured {
                    why: scx_brep::op::NotHonoured::ShellCavityGone { face: side },
                },
            ),
            (
                vec![],
                scx_brep::Entity::Face(side),
                scx_brep::op::WarningKind::CavityGone,
            ),
        ] {
            let case = format!("slanted, cavity {k} zone, open {}", open.len());
            let done = with_cx(|cx| shell(&rod, &open, mm(-w), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(vol(&done.body), whole, "{case}: the rod whole");
            assert_eq!(
                done.report.warnings,
                [scx_brep::op::Warning { entity, kind }],
                "{case}"
            );
            sound(&case, &done.body);
        }
    }
}

/// Row PF3334: a rod shelled with rounded walls (`Join::Round`) whose cavity's diameter is
/// under the zone (0, 0.25 and 0.49 zones from the axis) is gone the same way as with sharp walls (the rounded cavity, the
/// rod's erosion, lies inside the sharp one beside a square open end), open at its top or
/// closed, wherever the rod stands; it refused `ClosesBand` or `TopologyChanges` before. From
/// half a zone to one, by fortieths, the cavity is built in closed form as with sharp walls
/// (row PF3398: beside square ends the rounded cavity is the sharp one), where it was refused
/// naming the room (and `TopologyChanges` before that).
#[test]
fn a_rounded_wall_s_cavity_within_the_resolution_is_gone_with_a_warning() {
    let cases = [
        ([0.0; 3], [0.0, 0.0, 1.0], 1.0),
        ([1000.0, -700.0, 300.0], [0.0, 0.0, 1.0], 0.3),
        ([0.0; 3], [0.6, 0.0, 0.8], 1.0),
    ];
    for (o, axis, r) in cases {
        let rod = cylinder(o, axis, r, 10.0);
        let zone = rod.resolution().zone().mm();
        let whole = vol(&rod);
        let top = face_at(
            &rod,
            [o[0] + 10.0 * axis[0], o[1] + 0.1, o[2] + 10.0 * axis[2]],
        );
        let side = rod
            .faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .unwrap()
            .id();
        for k in [0.0, 0.25, 0.49].into_iter().chain(fortieths()) {
            let w = r - k * zone;
            if 2.0 * (r - w) >= zone {
                for open in [vec![top], vec![]] {
                    let case = format!(
                        "r {r} at {o:?}, round, cavity {k} zone, open {}",
                        open.len()
                    );
                    let len = if open.is_empty() {
                        10.0 - 2.0 * w
                    } else {
                        10.0 - w
                    };
                    band(&case, &rod, &open, w, Join::Round, len);
                }
                continue;
            }
            for (open, entity, kind) in [
                (
                    vec![top],
                    scx_brep::Entity::Face(top),
                    scx_brep::op::WarningKind::PickNotHonoured {
                        why: scx_brep::op::NotHonoured::ShellCavityGone { face: side },
                    },
                ),
                (
                    vec![],
                    scx_brep::Entity::Face(side),
                    scx_brep::op::WarningKind::CavityGone,
                ),
            ] {
                let case = format!(
                    "r {r} at {o:?} along {axis:?}, round, cavity {k} zone, open {}",
                    open.len()
                );
                let done = with_cx(|cx| shell(&rod, &open, mm(-w), Join::Round, cx))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert_eq!(vol(&done.body), whole, "{case}: the rod whole");
                assert_eq!(
                    done.report.warnings,
                    [scx_brep::op::Warning { entity, kind }],
                    "{case}"
                );
                sound(&case, &done.body);
            }
        }
    }
}

/// Half a zone to one zone of cavity radius by fortieths of a zone: the band row PF3398 builds.
fn fortieths() -> impl Iterator<Item = f64> {
    (20..=40).map(|i| f64::from(i) / 40.0)
}

/// A rod's wall `w` leaving a cavity from half a zone to one zone from the axis, `len` long
/// along it: the cavity stays (its diameter at least the zone) and is built (row PF3398), with
/// no warning, its volume the rod's less `pi (r - w)^2 len`, Full clean, also where the
/// cavity's diameter is the zone to rounding (row PF3449; before it the check left a rim's
/// length against the zone undecided at half a zone of radius 1000 mm off).
fn band(case: &str, rod: &scx_brep::Brep, open: &[scx_brep::FaceId], w: f64, join: Join, len: f64) {
    let r = rod
        .faces()
        .find_map(|f| match f.surface() {
            scx_surface::Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        })
        .unwrap();
    let done = with_cx(|cx| shell(rod, open, mm(-w), join, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    assert!(
        done.report.warnings.is_empty(),
        "{case}: {:?}",
        done.report.warnings
    );
    let c = r - w;
    let want = vol(rod) - PI * c * c * len;
    let got = vol(&done.body);
    assert!(got < vol(rod), "{case}: the cavity is there");
    assert!(rel(got, want) < 1e-12, "{case}: {got} vs {want}");
    // the rims the zone across to rounding: circles, their diameter decided exactly (row
    // PF3449)
    sound(case, &done.body);
}

/// SolidCraft `kernel-solidcore/src/modify_history_tests.rs::a_shell_wall_named_under_a_radius_limit_builds_when_used`
/// (#20781): a post of radius R = 0.8276550758693992 standing on a plate whose rim is 96 flat
/// faces, shelled 2 open at the post's top. A wall of R itself collapses the post and is
/// refused; the wall of 2 is refused naming room strictly under R (R less two zones, row
/// PF3061), which builds when used.
#[test]
fn a_shell_wall_named_under_a_radius_limit_builds_when_used() {
    const R: f64 = 0.827_655_075_869_399_2;
    let rim: Vec<[f64; 2]> = (0..96)
        .map(|i| {
            let a = TAU * f64::from(i) / 96.0;
            [8.0 * fmath::cos(a), 8.0 * fmath::sin(a)]
        })
        .collect();
    let plate = extrude_xy(polygon(&rim), 0.0, 10.0);
    let body = union(&plate, &cylinder([0.0, 0.0, 9.0], [0.0, 0.0, 1.0], R, 7.0));
    let top = [0.1, 0.1, 16.0];
    assert!(
        shelled(&body, &[top], R).is_err(),
        "a wall of the post's own radius builds"
    );
    match shelled(&body, &[top], 2.0) {
        Err(OffsetError::WallTooThin { room, .. }) => {
            let w = room.mm();
            assert!(
                w > 0.0 && w < R,
                "the wall named is not under the radius: {w}"
            );
            assert_eq!(
                w,
                R - 2.0 * body.resolution().zone().mm(),
                "the radius less two zones"
            );
            let s =
                shelled(&body, &[top], w).unwrap_or_else(|e| panic!("the room named, {w}: {e:?}"));
            sound("room", &s);
        }
        other => panic!("{:?}", other.map(|s| vol(&s))),
    }
}

#[test]
fn the_circle_helpers_are_closed_forms() {
    // two discs 2r apart touch: twice one disc; as d -> 0 one disc
    assert!(rel(two_discs(1.0, 2.0), 2.0 * PI) < 1e-12);
    assert!(rel(two_discs(1.0, 1e-9), PI) < 1e-8);
    // the crest at d = 0: the trapezoid (-10, 0), (10, 0), (1, 10), (-1, 10) and its segment
    let half = fmath::asin(1.0 / 20.0);
    let want = 110.0 + 400.0 * (half - fmath::sin(half) * fmath::cos(half));
    assert!(rel(crest_inset_area(0.0), want) < 1e-12);
}

/// The coordinator's 12-12 measure (rows PF3289, PF3362): a closed shell whose walls just
/// meet is gone only where the cavity's full thickness is under the zone. A slab 20 x 20 x 1
/// shelled closed leaving a flat cavity 0.99 zone thick is the slab with one `CavityGone` on
/// its solid region; at exactly the zone the cavity stays and is built (row PF3361: the
/// replacement reads an edge the zone long as two ends; it refused `TopologyChanges` before);
/// 1.01 zones builds the cavity, exact. A cube 20 shelled past its room by under half a zone
/// is gone (its walls cross by under the zone: the cavity's width is twice the overshoot,
/// PF6010); by half a zone or more it is refused naming the room. (Before PF6010 the cube was
/// gone up to a zone past, its walls crossing by up to two.)
#[test]
fn a_flat_cavity_is_gone_only_under_the_zone() {
    let slab = block([0.0; 3], [20.0, 20.0, 1.0]);
    let zone = slab.resolution().zone().mm();
    let shelled_by =
        |b: &scx_brep::Brep, w: f64| with_cx(|cx| shell(b, &[], mm(-w), Join::Extend, cx));
    let gone = |case: &str, b: &scx_brep::Brep, w: f64| {
        let done = shelled_by(b, w).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let region = b
            .regions()
            .find(|r| r.is_solid())
            .map(scx_brep::Region::id)
            .unwrap();
        assert_eq!(
            done.report.warnings,
            [scx_brep::op::Warning {
                entity: scx_brep::Entity::Region(region),
                kind: scx_brep::op::WarningKind::CavityGone,
            }],
            "{case}"
        );
        assert_eq!(vol(&done.body), vol(b), "{case}");
    };
    gone("slab 0.99 zone", &slab, (1.0 - 0.99 * zone) / 2.0);
    let w = (1.0 - zone) / 2.0;
    let at = shelled_by(&slab, w).unwrap_or_else(|e| panic!("slab at the zone: {e:?}"));
    assert!(at.report.warnings.is_empty(), "{:?}", at.report.warnings);
    let side = 20.0 - 2.0 * w;
    let want = 400.0 - side * side * (1.0 - 2.0 * w);
    assert!(
        rel(vol(&at.body), want) < 1e-12,
        "{} vs {want}",
        vol(&at.body)
    );
    // the cavity's side edges are the zone long to rounding, decided exactly (row PF3449)
    sound("slab at the zone", &at.body);
    let w = (1.0 - 1.01 * zone) / 2.0;
    let done = shelled_by(&slab, w).unwrap_or_else(|e| panic!("slab 1.01 zone: {e:?}"));
    assert!(
        done.report.warnings.is_empty(),
        "{:?}",
        done.report.warnings
    );
    sound("slab 1.01 zone", &done.body);
    let side = 20.0 - 2.0 * w;
    let want = 400.0 - side * side * (1.0 - 2.0 * w);
    assert!(
        rel(vol(&done.body), want) < 1e-12,
        "{} vs {want}",
        vol(&done.body)
    );

    let cube = block([0.0; 3], [20.0, 20.0, 20.0]);
    gone("cube 0.49 zone past", &cube, 10.0 + 0.49 * zone);
    let Err(OffsetError::WallTooThin {
        face: None, room, ..
    }) = shelled_by(&cube, 10.0 + 0.51 * zone)
    else {
        panic!("cube 0.51 zone past")
    };
    // every face moves: the walls meet at 10, the room two zones short, and it builds
    let r = room.mm();
    assert!((r - (10.0 - 2.0 * zone)).abs() <= 1e-12, "{r}");
    let built = shelled_by(&cube, r).unwrap_or_else(|e| panic!("cube room: {e:?}"));
    let side = 20.0 - 2.0 * r;
    assert!(rel(vol(&built.body), 8000.0 - side * side * side) < 1e-9);
}
