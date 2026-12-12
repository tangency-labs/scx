// Written for solidcorex. Apache-2.0.
//! SolidCraft's connected-round tests (`crates/engine/src/cmd/fillet_connected_rounds_tests.rs`,
//! row PF3018) as scx library tests: rounds that meet earlier rounds, a cylinder's seam, a
//! pocket's corners, and a box corner, each against its closed form. Each test names its
//! SolidCraft test. (Its `bottom_notch_edges_fillet_at_matching_radius_between_outline_fillets`
//! is already `notch_equal_rounds.rs`.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2, TAU};

use scx_planar::{Segment, Sense};
use scx_surface::Surface;

use crate::sc::{
    block, chain, cut, cylinder, edge_at, edges_at, extrude_in, extrude_xy, face_area, frame, p2,
    polygon, rel, round, round_chain, sound, union, vol,
};

/// `fillet_connected_rounds_tests.rs::a_pick_on_a_sliver_edge_of_a_tangent_rim_stands_for_that_rim`
/// (T-4536): a stadium of two half circles of radius 5 joined by straight sides 0.1 um long,
/// extruded 10. Its top rim is two arcs and two slivers, one tangent chain: a pick on a sliver
/// stands for the whole rim. (Which picks the app takes as ambiguous is the app's.)
#[test]
fn a_pick_on_a_sliver_edge_of_a_tangent_rim_stands_for_that_rim() {
    let side = 1e-4;
    let outline = vec![
        Segment::arc(p2(0.0, 0.0), p2(0.0, 5.0), p2(0.0, -5.0), Sense::Forward),
        Segment::line(p2(0.0, -5.0), p2(side, -5.0)),
        Segment::arc(p2(side, 0.0), p2(side, -5.0), p2(side, 5.0), Sense::Forward),
        Segment::line(p2(side, 5.0), p2(0.0, 5.0)),
    ];
    let b = extrude_xy(outline, vec![], 0.0, 10.0);
    let top: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .iter()
                    .all(|&t| (curve.point(t).z - 10.0).abs() < 1e-9)
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(top.len(), 4, "the top rim is two arcs and two slivers");
    let sliver = edge_at(&b, [side / 2.0, 5.0, 10.0]);
    let mut rim = chain(&b, &[sliver]);
    rim.sort_unstable();
    let mut want = top.clone();
    want.sort_unstable();
    assert_eq!(rim, want);
    {
        let done = round(&b, &rim, 0.5).unwrap_or_else(|e| panic!("round: {e:?}"));
        sound("round", &done);
    }
}

/// `fillet_connected_rounds_tests.rs::a_pocket_floor_round_larger_than_its_corner_rounds_builds`
/// (#15487): a 50 x 50 x 10 block with a 40 x 40 pocket 8 deep, its four upright corners
/// rounded 2, then the floor's whole loop rounded 3, larger than the corners. The R3 round adds
/// `(1 - pi/4) 9` along each wall's 36 mm straight run, and less along the four arcs.
#[test]
#[ignore = "PF3025: Full check undecided (SsiRefused) at the four corners"]
fn a_pocket_floor_round_larger_than_its_corner_rounds_builds() {
    let b = cut(
        &block([-25.0, -25.0, 0.0], [50.0, 50.0, 10.0]),
        &block([-20.0, -20.0, 2.0], [40.0, 40.0, 9.0]),
    );
    let corners = round_chain(
        &b,
        &[
            [-20.0, -20.0, 6.0],
            [20.0, -20.0, 6.0],
            [20.0, 20.0, 6.0],
            [-20.0, 20.0, 6.0],
        ],
        2.0,
    )
    .unwrap();
    let section = |r: f64| (1.0 - FRAC_PI_4) * r * r;
    sound("corners", &corners);
    let v = vol(&corners);
    assert!(
        (v - (12200.0 + 4.0 * section(2.0) * 8.0)).abs() < 1e-6,
        "{v}"
    );
    let (a, m) = (20.0 - 2.0 + SQRT_2, 20.0);
    let floor = [
        [-m, 0.0],
        [0.0, m],
        [m, 0.0],
        [0.0, -m],
        [-a, -a],
        [a, -a],
        [a, a],
        [-a, a],
    ]
    .map(|[x, y]| [x, y, 2.0]);
    let done = round_chain(&corners, &floor, 3.0).unwrap_or_else(|e| panic!("floor: {e:?}"));
    let added = vol(&done) - v;
    let (walls, arcs) = (4.0 * 36.0 * section(3.0), 4.0 * PI * section(3.0));
    assert!(
        added > walls && added < walls + arcs,
        "{added}: walls {walls}, arcs at most {arcs}"
    );
    sound("floor", &done);
}

/// A cylinder (radius 100, height 100) with the slanted flat `y + 0.4 z = 60` cut, rounded at
/// `radius` on the edge through `(x, 40, 50)`, with or without the tangent chain.
fn slanted_flat_round(x: f64, radius: f64, tangent_chain: bool) -> f64 {
    let part = cylinder([0.0; 3], [0.0, 0.0, 1.0], 100.0, 100.0);
    // the sketch on YZ (x along world y, y along world z), extruded symmetric 400 along x
    let yz = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let side = polygon(&[
        [100.0, -100.0],
        [-20.0, 200.0],
        [200.0, 200.0],
        [200.0, -100.0],
    ]);
    let b = cut(&part, &extrude_in(&yz, side, vec![], -200.0, 200.0));
    let pick = [x, 40.0, 50.0];
    let done = if tangent_chain {
        round_chain(&b, &[pick], radius)
    } else {
        round(&b, &[edge_at(&b, pick)], radius)
    }
    .unwrap_or_else(|e| panic!("x {x} R{radius} chain {tangent_chain}: {e:?}"));
    sound("round", &done);
    vol(&done)
}

/// `fillet_connected_rounds_tests.rs::a_round_on_a_slanted_flat_s_edge_beside_the_cylinder_seam_equals_its_mirror_image`
/// (#26811): the part is its own mirror image in x = 0, so a round takes the same volume off
/// either of the flat's edges; the cylinder's seam splits the +X edge 6.9 mm from its lower end.
#[test]
fn a_round_on_a_slanted_flat_s_edge_beside_the_cylinder_seam_equals_its_mirror_image() {
    for radius in [4.91, 10.0] {
        let mirror = slanted_flat_round(-91.652, radius, true);
        for tangent_chain in [true, false] {
            let got = slanted_flat_round(91.652, radius, tangent_chain);
            assert!(
                (got - mirror).abs() < 1e-6 * mirror,
                "R{radius}, chain {tangent_chain}: {got} vs the -X edge's {mirror}"
            );
        }
    }
}

/// `fillet_connected_rounds_tests.rs::a_tube_to_flange_round_crosses_the_tube_seam_with_the_tangent_chain`
/// (T-96, #17591, #26811): a 6 mm round on the circle where a 120 mm tube stands on its 180 mm
/// flange, picked across from a 22 mm pipe straddling the tube's wall. The tube's seam is no
/// edge of the part: the round follows the rim across it with the chain on or off, and stops
/// at the pipe's sharp crossings. Truth: the section's height integrated over the angular
/// span the pipe leaves open.
#[test]
fn a_tube_to_flange_round_crosses_the_tube_seam_with_the_tangent_chain() {
    let (tube_radius, pipe_radius, pipe_offset, round_radius) = (60.0_f64, 11.0_f64, 66.0_f64, 6.0);
    let steps = 20_000;
    let step = FRAC_PI_2 / f64::from(steps);
    let expected = (0..steps)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * step;
            let r = tube_radius + round_radius * (1.0 - scx_num::fmath::cos(t));
            let blocked = scx_num::fmath::acos(
                (r * r + pipe_offset * pipe_offset - pipe_radius * pipe_radius)
                    / (2.0 * r * pipe_offset),
            );
            let span = TAU - 2.0 * blocked;
            r * span
                * round_radius
                * (1.0 - scx_num::fmath::sin(t))
                * round_radius
                * scx_num::fmath::sin(t)
        })
        .sum::<f64>()
        * step;
    let z = [0.0, 0.0, 1.0];
    let flange = cylinder([0.0; 3], z, 90.0, 6.0);
    let tube = union(&flange, &cylinder([0.0; 3], z, 60.0, 80.0));
    let b = union(&tube, &cylinder([66.0, 0.0, 6.0], z, 11.0, 74.0));
    let before = vol(&b);
    for tangent_chain in [false, true] {
        let pick = [-60.0, 0.0, 6.0];
        let done = if tangent_chain {
            round_chain(&b, &[pick], 6.0)
        } else {
            round(&b, &[edge_at(&b, pick)], 6.0)
        }
        .unwrap_or_else(|e| panic!("chain {tangent_chain}: {e:?}"));
        let added = vol(&done) - before;
        assert!(
            (added - expected).abs() < 1e-3,
            "chain {tangent_chain}: {added} vs {expected}"
        );
    }
}

/// `fillet_connected_rounds_tests.rs::inside_round_at_a_pocket_opening_passes_the_face_geometry_check`:
/// a 75 mm cube with all twelve edges rounded 5, a 65 mm pocket open at y = 0 cut into it, and
/// the pocket's inside edge along y rounded 2: it adds `65 (4 - pi)` and checks clean.
#[test]
fn inside_round_at_a_pocket_opening_passes_the_face_geometry_check() {
    let cube = block([0.0; 3], [75.0; 3]);
    let mut picks = Vec::new();
    for a in [0.0, 75.0] {
        for b in [0.0, 75.0] {
            picks.extend([[37.5, a, b], [a, 37.5, b], [a, b, 37.5]]);
        }
    }
    let rounded =
        round(&cube, &edges_at(&cube, &picks), 5.0).unwrap_or_else(|e| panic!("cube: {e:?}"));
    let pocketed = cut(&rounded, &block([5.0, 0.0, 5.0], [65.0; 3]));
    let before = vol(&pocketed);
    let done = round_chain(&pocketed, &[[5.0, 32.5, 5.0]], 2.0)
        .unwrap_or_else(|e| panic!("inside: {e:?}"));
    sound("inside", &done);
    let gained = vol(&done) - before;
    assert!((gained - 65.0 * (4.0 - PI)).abs() < 1e-5, "{gained}");
}

/// `fillet_connected_rounds_tests.rs::mixed_radius_arc_loop_accepts_a_command_fillet` (#2296):
/// a 26 x 23 outline with R1 and R10 corners, extruded 30, its top edges rounded 1 together.
/// Pappus: the spandrel `a` times the straight length plus the arcs at their centroid radii,
/// less `a c` at each of four edge ends at the two sharp corners.
#[test]
fn mixed_radius_arc_loop_accepts_a_command_fillet() {
    let outline = vec![
        Segment::line(p2(16.0, 23.0), p2(0.0, 23.0)),
        Segment::line(p2(0.0, 23.0), p2(0.0, 0.0)),
        Segment::line(p2(0.0, 0.0), p2(25.0, 0.0)),
        Segment::arc(p2(25.0, 1.0), p2(25.0, 0.0), p2(26.0, 1.0), Sense::Forward),
        Segment::line(p2(26.0, 1.0), p2(26.0, 13.0)),
        Segment::arc(
            p2(16.0, 13.0),
            p2(26.0, 13.0),
            p2(16.0, 23.0),
            Sense::Forward,
        ),
    ];
    let b = extrude_xy(outline, vec![], 0.0, 30.0);
    let picks = [
        [12.5, 0.0, 30.0],
        [25.707_106_781_186_55, 0.292_893_218_813_450_1, 30.0],
        [26.0, 7.0, 30.0],
        [23.071_067_811_865_476, 20.071_067_811_865_472, 30.0],
        [8.0, 23.0, 30.0],
        [0.0, 11.5, 30.0],
    ];
    let done = round_chain(&b, &picks, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    let a = 1.0 - PI / 4.0;
    let c = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let expected =
        30.0 * (26.0 * 23.0 - 101.0 * a) - a * (76.0 + PI / 2.0 * (11.0 - 2.0 * c) - 4.0 * c);
    assert!(
        (vol(&done) - expected).abs() < 1e-5,
        "{} versus {expected}",
        vol(&done)
    );
    sound("round", &done);
}

/// `fillet_connected_rounds_tests.rs::three_rounds_at_one_box_corner_have_the_analytic_volume`
/// (#2663): three equal rounds meeting at one box corner remove three quarter-square strips
/// and the corner cube outside the spherical octant; three cylinders and one sphere.
#[test]
fn three_rounds_at_one_box_corner_have_the_analytic_volume() {
    let b = block([0.0; 3], [30.0, 20.0, 15.0]);
    let done = round_chain(
        &b,
        &[[15.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 7.5]],
        2.0,
    )
    .unwrap();
    let r = 2.0_f64;
    let expected =
        9000.0 - (65.0 - 3.0 * r) * r * r * (1.0 - PI / 4.0) - r * r * r * (1.0 - PI / 6.0);
    assert!(
        (vol(&done) - expected).abs() < 1e-6,
        "{} vs {expected}",
        vol(&done)
    );
    sound("corner", &done);
    let (mut cylinders, mut spheres) = (0, 0);
    for f in done.faces() {
        match f.surface() {
            Surface::Cylinder(_) => cylinders += 1,
            Surface::Sphere(s) => {
                spheres += 1;
                assert!(
                    rel(face_area(f), PI * 2.0) < 1e-9 && (s.radius().mm() - 2.0).abs() < 1e-12
                );
            }
            _ => {}
        }
    }
    assert_eq!((cylinders, spheres), (3, 1));
}
