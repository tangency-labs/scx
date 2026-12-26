// Written for solidcorex. Apache-2.0.
//! The pin's redundant quadratic grid seed (#3171, `redundant_quadratic_grid_seed` in
//! `find_boundary_start_points`): a side of one patch that is a polynomial quadratic, against an
//! axis-aligned bilinear net (a plane of one constant coordinate), crosses it on both sides of
//! its turning point. The pin's curve-surface solve could leave, beside the exact root on one
//! side, a seed with a residual above its trace tolerance's hundredth that it admitted as a
//! second crossing, and #3171 drops such a seed where an exact root on the same side witnesses
//! it. scx admits no inexact seed: a start is a proved root, so each crossing is one start and
//! each curve one branch. Here the pair is a parabolic sheet against such a plane, both NURBS:
//! two curves, each one branch, on truth.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use crate::{Answer, intersect};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn net(ku: Vec<f64>, du: usize, kv: Vec<f64>, rows: usize, pts: Vec<[f64; 3]>) -> Surface {
    let n = NurbsSurface::new(
        KnotVector::new(du, ku).unwrap(),
        KnotVector::new(1, kv).unwrap(),
        Net::new(rows, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The sheet `x = 4 t (1 - t) (1 - k v)`, `y = v`, `z = 2 t` over `[0, 1]^2`, `k = 1 - top / 2`:
/// its sides at `v = 0` and `v = 1` are polynomial quadratics whose `x` turns at `t = 1/2`. At
/// `top = 1.6` it is tapered along `v` (`k = 1/5`), so that no line of it has its tangent plane
/// parallel to the plane's; at `top = 2` it is straight, its crest a line of tangent planes
/// parallel to the plane's (row PF2285).
/// And the plane `x = 0.7` as a bilinear net on `corners`, each a `[y, z]`.
fn sheet_and_plane(top: f64, corners: [[f64; 2]; 4]) -> [(Surface, Extent2d); 2] {
    let sheet = net(
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        3,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 0.0, 1.0],
            [top, 1.0, 1.0],
            [0.0, 0.0, 2.0],
            [0.0, 1.0, 2.0],
        ],
    );
    let plane = net(
        vec![0.0, 0.0, 1.0, 1.0],
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        2,
        corners.iter().map(|&[y, z]| [0.7, y, z]).collect(),
    );
    let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    [(sheet, unit), (plane, unit)]
}

/// Each crossing of the quadratic sides is one start: two branches, the curves
/// `4 t (1 - t) (1 - v / 5) = 0.7` on either side of the crest, on truth
/// ([`two_branches_on_truth`]). Both orders.
#[test]
fn a_quadratic_side_crossing_a_grid_plane_twice_starts_one_branch_at_each() {
    two_branches_on_truth(1.6, [[-1.0, -1.0], [-1.0, 3.0], [2.0, -1.0], [2.0, 3.0]]);
}

/// The straight sheet (`x = 4 t (1 - t)` at every `v`): its crest line `t = 1/2` has its tangent
/// planes parallel to the plane's, `0.3` from it, so the critical system's roots there are a
/// line, not points: the stalled box's gap is proved above the tolerance, so the pair is split
/// until the crest's pieces are apart from the plane (row PF2285). The truth is the two lines
/// `x = 0.7` at the roots of `4 t (1 - t) = 0.7`, each one branch. The patch's sides lean to
/// the sheet's lines: with one along them the two are extrusions along one line, and answered
/// as such (row PF7702).
#[test]
fn a_straight_quadratic_sheet_crossing_a_grid_plane_is_two_lines() {
    two_branches_on_truth(2.0, [[-1.0, -2.0], [-2.0, 4.0], [3.0, -1.0], [2.0, 5.0]]);
}

/// Both orders of [`sheet_and_plane`]`(top, corners)`: two branches, the curves `4 t (1 - t) (1 - k v) =
/// 0.7` (`k = 1 - top / 2`) on either side of the crest, each across the sheet from `v = 0` to
/// `v = 1`, its points on the plane and on the sheet (`t = z / 2`, `v = y`) to `1e-6`.
fn two_branches_on_truth(top: f64, corners: [[f64; 2]; 4]) {
    let taper = 1.0 - 0.5 * top;
    let acc = Accuracy::new(mm(1e-9)).unwrap();
    let res = Resolution::new(mm(1e-9)).unwrap();
    let within = scx_num::units::coincident(res, acc, acc);
    let [s, p] = sheet_and_plane(top, corners);
    for (a, b) in [(&s, &p), (&p, &s)] {
        let t = match intersect(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            [acc; 2],
            res,
            within,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        {
            Answer::Traced(t) => t,
            other @ Answer::Closed(_) => panic!("{other:?}"),
        };
        assert_eq!(t.branches.len(), 2, "{:?}", t.branches);
        assert!(t.touches.is_empty() && t.coincident.is_empty());
        let mut sides = Vec::new();
        for br in &t.branches {
            let ks = br.curve.knots();
            let (k0, k1) = (ks[0], ks[ks.len() - 1]);
            let mut ys = Vec::new();
            let mut crest = Vec::new();
            for i in 0..=32 {
                let u = k0 + (k1 - k0) * f64::from(i) / 32.0;
                let [x, y, z] = br.curve.point(u, Approach::Above).unwrap();
                let tt = 0.5 * z;
                let on_sheet = 4.0 * tt * (1.0 - tt) * (1.0 - taper * y) - x;
                assert!((x - 0.7).abs() <= 1e-6, "x {x}");
                assert!(on_sheet.abs() <= 1e-6, "{x} {y} {z}: {on_sheet}");
                ys.push(y);
                crest.push(tt < 0.5);
            }
            let (lo, hi) = ys
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &y| {
                    (l.min(y), h.max(y))
                });
            assert!(lo.abs() <= 1e-6 && (hi - 1.0).abs() <= 1e-6, "y {lo} {hi}");
            assert!(
                crest.iter().all(|&c| c == crest[0]),
                "a branch over the crest"
            );
            sides.push(crest[0]);
        }
        sides.sort_unstable();
        assert_eq!(sides, [false, true]);
    }
}
