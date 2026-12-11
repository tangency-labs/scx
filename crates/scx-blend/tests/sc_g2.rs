// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of the curvature-continuous round (its `fillet_g2`: scx's
//! [`Section::Smooth`](scx_surface::blend::Section::Smooth) of order G2 at the default
//! equal-area fullness) (row `PF3018`, batch B3; SolidCraft
//! `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4), restated on scx's blend. At a right
//! angle the equal-area section takes off what the circular round does, `(1 - pi/4) r²` of
//! section; SolidCraft measured a mesh of chord 1e-4 within 0.02 or 0.05, the bounds kept
//! here on the exact volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b3::{
    SC_CHAIN, blend, block, edge_at, edges_at, extrude_on, faces, full_clean, g2_ask, on, p2, p3,
    plane_xy, plane_xz, polygon, vol,
};
use scx_bodyq::tangent_edge_chain;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn g2(b: &Brep, picks: &[Point3], r: f64) -> Result<Brep, scx_blend::InsertError> {
    blend(b, &[g2_ask(edges_at(b, picks), r)])
}

/// The L of legs 20 and width 10, 20 high: its inside upright edge at (10, 10) is concave.
fn l_prism() -> Brep {
    extrude_on(
        &plane_xy(),
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        vec![],
        0.0,
        20.0,
    )
}

/// SolidCraft `blend.rs::g2_fillet_takes_off_what_the_round_does`: a 20 mm box's upright
/// edge rounded G2 2: one face more, and `(1 - pi/4) 4` along the 20 taken off.
#[test]
fn g2_fillet_takes_off_what_the_round_does() {
    let body = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let out = g2(&body, &[p3(20.0, 0.0, 10.0)], 2.0).unwrap();
    full_clean(&out, "G2 2");
    assert_eq!(faces(&out), faces(&body) + 1);
    let expected = 8000.0 - (1.0 - FRAC_PI_4) * 4.0 * 20.0;
    let v = vol(&out);
    assert!((v - expected).abs() < 0.02, "{v} against {expected}");
}

/// SolidCraft `blend.rs::g2_fillet_handles_concave_edges_and_separate_edges`: the L's inside
/// edge rounded G2 2 adds `(1 - pi/4) 4` along the 20; two separate edges of a box, a face
/// each.
#[test]
fn g2_fillet_handles_concave_edges_and_separate_edges() {
    let body = l_prism();
    let out = g2(&body, &[p3(10.0, 10.0, 10.0)], 2.0).unwrap();
    full_clean(&out, "concave");
    let expected = 6000.0 + (1.0 - FRAC_PI_4) * 4.0 * 20.0;
    let v = vol(&out);
    assert!((v - expected).abs() < 0.02, "{v} against {expected}");
    let body = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let out = g2(&body, &[p3(20.0, 0.0, 10.0), p3(0.0, 20.0, 10.0)], 2.0).unwrap();
    full_clean(&out, "two edges");
    assert_eq!(faces(&out), faces(&body) + 2);
}

/// SolidCraft `blend.rs::g2_fillet_refuses_sections_crossing_a_cap_hole`: a 20 mm square
/// prism with a hole of radius 0.15 at (0.5, 0.5) through it, inside the setback of the edge
/// at the corner (0, 0) without touching either side face, on two planes: G2 0.5 builds one
/// face more, clean (no face's loops cross); 2, whose sections would cross the hole, is
/// refused.
#[test]
fn g2_fillet_refuses_sections_crossing_a_cap_hole() {
    for f in [plane_xy(), plane_xz()] {
        let hole = vec![Segment::circle(p2(0.5, 0.5), 0.15, Sense::Reversed)];
        let body = extrude_on(
            &f,
            polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]),
            vec![hole],
            0.0,
            20.0,
        );
        let pick = on(&f, 0.0, 0.0, 10.0);
        let out = g2(&body, &[pick], 0.5).unwrap();
        full_clean(&out, "0.5");
        assert_eq!(faces(&out), faces(&body) + 1);
        assert!(g2(&body, &[pick], 2.0).is_err(), "2 built");
    }
}

/// SolidCraft `blend.rs::g2_fillet_meets_sloped_planar_ends` (#2708): a prism whose ends
/// slope in, out, or one square and one out, on two planes, its long top edge rounded G2 5:
/// seven faces, clean, and the section `(1 - pi/4) r²` along its length less the ends'
/// slopes times its first moment, `0.0474559669443 r³` (Green's theorem on the equal-area
/// section at a square corner).
#[test]
fn g2_fillet_meets_sloped_planar_ends() {
    for f in [plane_xy(), plane_xz()] {
        for (left, right) in [(-0.5, -0.5), (0.5, 0.5), (0.0, 0.5), (-0.25, 0.5)] {
            let what = format!("{left} {right}");
            let body = extrude_on(
                &f,
                polygon(&[
                    [0.0, 0.0],
                    [40.0, 0.0],
                    [40.0 - right * 20.0, 20.0],
                    [left * 20.0, 20.0],
                ]),
                vec![],
                0.0,
                20.0,
            );
            let out = g2(&body, &[on(&f, 20.0, 0.0, 20.0)], 5.0).unwrap();
            full_clean(&out, &what);
            assert_eq!(faces(&out), 7, "{what}");
            let removed =
                40.0 * (1.0 - FRAC_PI_4) * 25.0 - (left + right) * 0.047_455_966_944_3 * 125.0;
            let expected = 16000.0 - 4000.0 * (left + right) - removed;
            let v = vol(&out);
            assert!(
                (v - expected).abs() < 0.05,
                "{what}: {v} against {expected}"
            );
        }
    }
}

/// SolidCraft `blend.rs::g2_fillet_on_concave_edge_meets_caps_sloped_in_both_directions`: the
/// L sheared `z -> z + 0.3 x + 0.4 y`, which tilts both caps and keeps the inside edge and its
/// side planes (and the volume); its inside edge rounded G2 2 adds `(1 - pi/4) 4` along the 20.
#[test]
fn g2_fillet_on_concave_edge_meets_caps_sloped_in_both_directions() {
    let doc = Document::default();
    let shear = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.3),
        Vec3::new(0.0, 1.0, 0.4),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::ORIGIN,
    );
    let mut d = l_prism().edit();
    d.transform(&shear, &doc).unwrap();
    let body = d.finish(&doc).unwrap().0;
    let out = g2(&body, &[p3(10.0, 10.0, 17.0)], 2.0).unwrap();
    full_clean(&out, "sheared");
    let expected = 6000.0 + (1.0 - FRAC_PI_4) * 4.0 * 20.0;
    let v = vol(&out);
    assert!((v - expected).abs() < 0.02, "{v} against {expected}");
}

/// SolidCraft `blend.rs::g2_fillet_refuses_invalid_geometry`: a radius of 0, -1, NaN,
/// infinity or 1e7, and no edges, are refused. Wider than the faces (25 on a 20 mm box's
/// edge), over their far edges, the faces are cut as if they went on: the equal-area section
/// from 25 out on each face takes the region between it and the corner within the 20 x 20
/// section along 20, 5329.0618943703 left (SolidCraft's integration of the section's curve,
/// 2e4 strips on a 4e5-piece polygon).
#[test]
fn g2_fillet_refuses_invalid_geometry() {
    let body = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let e = edge_at(&body, p3(20.0, 0.0, 10.0));
    for radius in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e7] {
        assert!(
            blend(&body, &[g2_ask(vec![e], radius)]).is_err(),
            "{radius} built"
        );
    }
    assert!(
        blend(&body, &[g2_ask(vec![], 2.0)]).is_err(),
        "no edges built"
    );
    let wide = blend(&body, &[g2_ask(vec![e], 25.0)]).unwrap();
    let v = vol(&wide);
    assert!((v - 5329.0618943703).abs() < 1e-5 * 5329.0618943703, "{v}");
    full_clean(&wide, "25");
}

/// SolidCraft `blend.rs::a_chain_runs_on_into_a_curvature_rounds_end_curve`: a box's top
/// front edge rounded G2 3, then the top side edge picked: at the corner it runs on
/// tangentially into the round's end curve on the side face, between the G2 round and the
/// side face square to it; the walk decides that edge (none undecided) and runs on into it.
#[test]
fn a_chain_runs_on_into_a_curvature_rounds_end_curve() {
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let rounded = g2(&b, &[p3(20.0, 0.0, 20.0)], 3.0).unwrap();
    let seeds = edges_at(&rounded, &[p3(40.0, 15.0, 20.0)]);
    let chain = tangent_edge_chain(
        &rounded,
        &seeds,
        &[],
        SC_CHAIN,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        chain.undecided.is_empty(),
        "undecided: {:?}",
        chain.undecided
    );
    assert!(
        chain.edges.len() >= 2,
        "the side edge runs on into the round's end curve: {:?}",
        chain.edges
    );
}
