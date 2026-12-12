// Written for solidcorex. Apache-2.0.
//! SolidCraft's `join_bezier_chains_puts_loose_spans_back_together`
//! (`crates/kernel-solidcore/src/backend/curves.rs`, PF3018 batch B7), the kernel's half:
//! the two spans of `(t, t^3)` over `[0, 1]` and `[1, 2]`, joined in either order
//! ([`joined_pieces`]) and their smooth joint taken out
//! ([`NurbsCurve::without_smooth_joints`]), are the one cubic they were cut from: four
//! control points, `(0, 0), (2/3, 0), (4/3, 0), (2, 8)` (or those reversed). Finding which
//! loose pieces chain and which way round (and leaving the line that turns a corner out of
//! it) is SolidCraft's own glue.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_make::loft::joined_pieces;
use scx_nurbs::{KnotVector, NurbsCurve};

fn cubic(points: [[f64; 2]; 4]) -> NurbsCurve<3> {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(
        knots,
        points.iter().map(|p| [p[0], p[1], 0.0]).collect(),
        None,
    )
    .unwrap()
}

fn reversed(mut p: [[f64; 2]; 4]) -> [[f64; 2]; 4] {
    p.reverse();
    p
}

#[test]
fn join_bezier_chains_puts_loose_spans_back_together() {
    let third = 1.0 / 3.0;
    let first = [[0.0, 0.0], [third, 0.0], [2.0 * third, 0.0], [1.0, 1.0]];
    // Given loose, backwards, as SolidCraft's test has it.
    let second = [
        [2.0, 8.0],
        [5.0 * third, 4.0],
        [4.0 * third, 2.0],
        [1.0, 1.0],
    ];
    let whole = [
        [0.0, 0.0],
        [2.0 * third, 0.0],
        [4.0 * third, 0.0],
        [2.0, 8.0],
    ];
    for (run, want) in [
        ([first, reversed(second)], whole),
        ([second, reversed(first)], reversed(whole)),
    ] {
        let pieces: Vec<NurbsCurve<3>> = run.iter().map(|p| cubic(*p)).collect();
        let joined = joined_pieces(&pieces, 1e-9).unwrap();
        let one = joined.without_smooth_joints(1e-9).unwrap();
        let points = one.curve.points();
        assert_eq!(points.len(), 4, "{points:?}");
        for (p, q) in points.iter().zip(want) {
            assert!(
                (p[0] - q[0]).abs() < 1e-12 && (p[1] - q[1]).abs() < 1e-12 && p[2] == 0.0,
                "{points:?} vs {want:?}"
            );
        }
    }
}
