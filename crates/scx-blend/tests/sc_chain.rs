// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of the tangent chain its fillet picks walk (row `PF3018`, batch B3;
//! SolidCraft `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4), restated on
//! [`scx_bodyq::tangent_edge_chain`] at SolidCraft's angles. They stay with scx's blend
//! because their bodies are built by it. SolidCraft's own comparison of its two walks
//! (`chain_by_scan` against `chain_of`) is SolidCraft's: the counts it checks are kept.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::TAU;

use crate::sc::b3::{
    blend, block, chain, chamfer_ask, cylinder, extrude_on, fillet, p2, p3, plane_xy, union,
};
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_planar::Segment;
use scx_surface::Surface;

/// SolidCraft `blend.rs::a_chain_picked_where_a_seam_meets_a_rim_keeps_to_the_rim`: a boss on
/// a block, rounded 1 where it meets the block, picked on its top rim beside the boss's seam:
/// the chain keeps to the rim and never runs down the seam, and the rim chamfers 1.
#[test]
fn a_chain_picked_where_a_seam_meets_a_rim_keeps_to_the_rim() {
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let boss = cylinder([15.0, 15.0, 20.0], [0.0, 0.0, 1.0], 8.0, 10.0);
    let joined = union(&b, &boss);
    let rounded = fillet(&joined, &[p3(23.0, 15.0, 20.0)], 1.0).unwrap();
    // the boss's seam: the edge whose two fins lie on one face; its top end is on the rim
    let seam = rounded
        .edges()
        .find(|e| {
            let f: Vec<_> = e.fins().map(|f| f.face).collect();
            f.len() == 2
                && f[0] == f[1]
                && matches!(rounded.face(f[0]).unwrap().surface(), Surface::Cylinder(_))
        })
        .expect("a seam");
    let top = seam
        .ends()
        .map(|v| rounded.vertex(v).unwrap().point())
        .into_iter()
        .fold(Point3::ORIGIN, |a, p| if p.z > a.z { p } else { a });
    assert!((top.z - 30.0).abs() < 1e-9, "{top:?}");
    // just along the rim from the seam's top, so that the pick is the rim's
    let a = fmath::atan2(top.y - 15.0, top.x - 15.0) + 1e-3;
    let rim = p3(15.0 + 8.0 * fmath::cos(a), 15.0 + 8.0 * fmath::sin(a), 30.0);
    let rim_edges = chain(&rounded, &[rim]);
    assert!(!rim_edges.is_empty());
    for &e in &rim_edges {
        let edge = rounded.edge(e).unwrap();
        for v in edge.ends() {
            let z = rounded.vertex(v).unwrap().point().z;
            assert!(
                (z - 30.0).abs() < 1e-9,
                "the chain left the top rim: a vertex at z {z}"
            );
        }
    }
    blend(&rounded, &[chamfer_ask(rim_edges, 1.0)]).unwrap();
    // even from a pick on the seam itself, which the round's seam continues tangentially,
    // the chain takes no other seam
    let side = p3(top.x, top.y, 25.5);
    assert_eq!(
        chain(&rounded, &[side]).len(),
        1,
        "the chain ran on from the seam"
    );
}

/// SolidCraft's `polygon_prism`: an `n`-gon of radius 20, 5 high, and the middle of its first
/// top edge.
fn polygon_prism(n: usize) -> (Brep, Point3) {
    let at = |k: usize| {
        let (s, c) = fmath::sin_cos(TAU * k as f64 / n as f64);
        p2(20.0 * c, 20.0 * s)
    };
    let ring: Vec<Segment> = (0..n)
        .map(|k| Segment::line(at(k), at((k + 1) % n)))
        .collect();
    let body = extrude_on(&plane_xy(), ring, vec![], 0.0, 5.0);
    let (a, b) = (at(0), at(1));
    (body, p3(0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 5.0))
}

/// SolidCraft `blend.rs::a_tangent_chain_keeps_its_edges_and_their_order` (the counts): a
/// 240-gon turning 1.5 degrees at each vertex chains its whole top, 240, from one pick or two;
/// a box with its upright edges rounded 5 chains its top, 8, and top and bottom, 16; with one
/// upright edge rounded, its top edge chains on into the round's end and the next edge, 3.
#[test]
fn a_tangent_chain_keeps_its_edges_and_their_order() {
    let (prism, pick) = polygon_prism(240);
    let far = p3(-pick.x, -pick.y, pick.z);
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let corners = [
        p3(0.0, 0.0, 10.0),
        p3(40.0, 0.0, 10.0),
        p3(40.0, 30.0, 10.0),
        p3(0.0, 30.0, 10.0),
    ];
    let all_round = fillet(&b, &corners, 5.0).unwrap();
    let one_round = fillet(&b, &[p3(40.0, 30.0, 10.0)], 5.0).unwrap();
    let cases: [(&str, &Brep, Vec<Point3>, usize); 5] = [
        ("240-gon, one pick", &prism, vec![pick], 240),
        ("240-gon, two picks", &prism, vec![pick, far], 240),
        (
            "rounded box, top edge",
            &all_round,
            vec![p3(20.0, 30.0, 20.0)],
            8,
        ),
        (
            "rounded box, top and bottom",
            &all_round,
            vec![p3(20.0, 30.0, 20.0), p3(20.0, 0.0, 0.0)],
            16,
        ),
        (
            "one rounded corner",
            &one_round,
            vec![p3(20.0, 30.0, 20.0)],
            3,
        ),
    ];
    for (name, body, picks, expected) in cases {
        let edges = chain(body, &picks);
        assert_eq!(edges.len(), expected, "{name}: {edges:?}");
    }
}
