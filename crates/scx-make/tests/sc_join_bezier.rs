// Written for solidcorex. Apache-2.0.
//! SolidCraft's `join_bezier_pieces` tests (`crates/kernel-solidcore/src/backend/curves.rs`,
//! PF3018 batch B8): its join is the pin's `ops::sweep::join_profile_pieces` (here
//! [`joined_pieces`]) followed by `curve_knots::without_smooth_joints` (here
//! [`NurbsCurve::without_smooth_joints`]).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_make::loft::joined_pieces;
use scx_nurbs::{KnotVector, NurbsCurve};

/// The cubic Bezier through `points` (in the plane z = 0) on `0..1`.
fn bezier(points: [[f64; 2]; 4]) -> NurbsCurve<3> {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(knots, points.map(|p| [p[0], p[1], 0.0]).to_vec(), None).unwrap()
}

/// The pieces joined and their unneeded joints taken out, SolidCraft's `join_bezier_pieces`.
fn join(pieces: &[NurbsCurve<3>]) -> NurbsCurve<3> {
    let joined = joined_pieces(pieces, 1e-9).unwrap();
    joined.without_smooth_joints(1e-9).unwrap().curve
}

/// `join_bezier_pieces_takes_out_a_joint_inside_one_polynomial`: one cubic, `(t, t^3)` on
/// `0..2`, held as two Bezier spans joined at `t = 1`: joined, every copy of that knot comes
/// out, since the curve is one polynomial there, and what is left is that cubic's own Bezier
/// on `0..2`, (0, 0) (2/3, 0) (4/3, 0) (2, 8).
#[test]
fn join_bezier_pieces_takes_out_a_joint_inside_one_polynomial() {
    let third = 1.0 / 3.0;
    let c = join(&[
        bezier([[0.0, 0.0], [third, 0.0], [2.0 * third, 0.0], [1.0, 1.0]]),
        bezier([
            [1.0, 1.0],
            [4.0 * third, 2.0],
            [5.0 * third, 4.0],
            [2.0, 8.0],
        ]),
    ]);
    assert_eq!(c.knots().len(), 8, "{:?}", c.knots());
    let want = [
        [0.0, 0.0],
        [2.0 * third, 0.0],
        [4.0 * third, 0.0],
        [2.0, 8.0],
    ];
    assert_eq!(c.points().len(), 4);
    for (p, w) in c.points().iter().zip(want) {
        assert!(
            (p[0] - w[0]).abs() < 1e-12 && (p[1] - w[1]).abs() < 1e-12,
            "{p:?} is not {w:?}"
        );
    }
}

/// `join_bezier_pieces_finds_the_widths_that_keep_the_speed`: the same cubic's spans given on
/// different parameter widths (the second, `t` from 1 to 3 of `(t, t^3)`, is the curve on a
/// span twice as long): the join finds the widths from the speed at the joint, and the joint
/// still comes out, ending at (3, 27).
#[test]
fn join_bezier_pieces_finds_the_widths_that_keep_the_speed() {
    let b = |t0: f64, t1: f64| {
        let h = t1 - t0;
        let y = [
            t0 * t0 * t0,
            t0 * t0 * t0 + h * t0 * t0,
            t0 * t0 * t0 + 2.0 * h * t0 * t0 + h * h * t0,
            t1 * t1 * t1,
        ];
        bezier(core::array::from_fn(|i| {
            #[allow(clippy::cast_precision_loss)]
            let s = i as f64 / 3.0;
            [t0 + h * s, y[i]]
        }))
    };
    let c = join(&[b(0.0, 1.0), b(1.0, 3.0)]);
    assert_eq!(c.points().len(), 4, "{:?}", c.points());
    let last = c.points()[3];
    assert!(
        (last[0] - 3.0).abs() < 1e-12 && (last[1] - 27.0).abs() < 1e-9,
        "{last:?}"
    );
}
