// Written for solidcorex. Apache-2.0.
//! Two nets that touch along a side of both and also cross away from it (rows PF7882, PF8168):
//! the side answers the pair under Sample before the survey, and the crossing is still found.
//!
//! Both are graphs over the square `[0, 10]^2`, `z = 10 g` and `z = 10 (g + d)` at `x = 10 u`,
//! `y = 10 v`, `g = 0.3 u^2 + 0.2 v^2`. Each `d` holds `u^2`, so the nets are tangent all along
//! `x = 0`, and meet elsewhere only where the other factor is zero.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::intersect_crossing_under;

/// A term `c u^p v^q`.
type Term = (f64, usize, usize);

/// Curves, each as points along it.
type Found = Vec<Vec<[f64; 3]>>;

const GROUND: [Term; 2] = [(0.3, 2, 0), (0.2, 0, 2)];

/// The graph of the sum of `terms`, as one patch of degree 4 by 2.
fn graph(terms: &[Term]) -> (Surface, Extent2d) {
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    // `t^p`'s control value `i` at degree `n`.
    let held = |n: usize, p: usize, i: usize| {
        if i < p {
            0.0
        } else {
            choose(i, p) / choose(n, p)
        }
    };
    let mut points = Vec::new();
    for i in 0..=4 {
        for j in 0..=2 {
            let z: f64 = terms
                .iter()
                .map(|&(c, p, q)| c * held(4, p, i) * held(2, q, j))
                .sum();
            points.push([2.5 * i as f64, 5.0 * j as f64, 10.0 * z]);
        }
    }
    let knots = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let net = Net::new(5, 3, points).unwrap();
    let n = NurbsSurface::new(knots(4), knots(2), net, None).unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The curves of the ground and the ground raised by `d` under Sample, each as 65 points, for
/// both orders, with what they owe.
fn curves(d: &[Term]) -> [(Found, Option<Owed>); 2] {
    let mm = Length::from_mm;
    let (low, high) = (graph(&GROUND), graph(&[&GROUND[..], d].concat()));
    [[&low, &high], [&high, &low]].map(|[p, q]| {
        let mut budget = Budget::unlimited();
        let got = intersect_crossing_under(
            &p.0,
            &p.1,
            &q.0,
            &q.1,
            [Accuracy::new(mm(1e-6)).unwrap(); 2],
            [mm(0.0); 2],
            &[],
            Resolution::new(mm(1e-5)).unwrap(),
            mm(1e-3),
            true,
            Proofs::Sample,
            super::super::SideReach::Half,
            &mut budget,
            &Stop::new(),
        );
        let (t, owed) = got.unwrap().settle_with(|_| {});
        let found: Found = t
            .branches
            .iter()
            .map(|b| {
                let (lo, hi) = b.curve.knot_vector().ends();
                (0..=64)
                    .map(|i| {
                        let at = lo + (hi - lo) * f64::from(i) / 64.0;
                        b.curve.point(at, Approach::Above).unwrap()
                    })
                    .collect()
            })
            .collect();
        println!(
            "{} units, owes {owed:?} and {:?}, {} touches, {} regions, {} nodes",
            budget.used(),
            t.owed,
            t.touches.len(),
            t.coincident.len(),
            t.nodes.len()
        );
        for c in &found {
            println!("  {:?} .. {:?} .. {:?}", c[0], c[32], c[64]);
        }
        assert!(t.touches.is_empty() && t.coincident.is_empty());
        (found, owed)
    })
}

/// Takes the curve along `x = 0` out of `found`: one, over the whole side. The gap grows with
/// `x^2` there, so the coincidence fixes the curve across it only to its root.
fn without_side(found: Found) -> Found {
    let (side, rest): (Vec<_>, Vec<_>) = found
        .into_iter()
        .partition(|c| c.iter().all(|p| p[0].abs() < 0.05));
    let [side] = &side[..] else {
        panic!("{} curves along the side", side.len());
    };
    let mut ys = [side[0][1], side[64][1]];
    ys.sort_by(f64::total_cmp);
    assert!(
        ys[0].abs() <= 1e-4 && (ys[1] - 10.0).abs() <= 1e-4,
        "{ys:?}"
    );
    rest
}

/// `d = u^2 (u - 1/2)`: the line `x = 5` too, from side to side.
#[test]
fn a_touch_along_a_side_leaves_the_crossing_line_beside_it() {
    for (found, _) in curves(&[(1.0, 3, 0), (-0.5, 2, 0)]) {
        let rest = without_side(found);
        let ys: Vec<f64> = rest.iter().flatten().map(|p| p[1]).collect();
        assert!(rest.iter().flatten().all(|p| (p[0] - 5.0).abs() <= 1e-3));
        let (lo, hi) = ys
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), &y| (l.min(y), h.max(y)));
        assert_eq!(rest.len(), 1);
        assert!(lo.abs() <= 1e-4 && (hi - 10.0).abs() <= 1e-4, "{lo} {hi}");
    }
}

/// `d = u^2 ((u - 0.6)^2 + (v - 0.5)^2 - 0.04)`: the circle of radius 2 about `(6, 5)` too, which
/// reaches no side, so no side's point leads to it.
#[test]
fn a_touch_along_a_side_leaves_the_loop_inside() {
    let d = [
        (1.0, 4, 0),
        (-1.2, 3, 0),
        (0.57, 2, 0),
        (1.0, 2, 2),
        (-1.0, 2, 1),
    ];
    for (found, _) in curves(&d) {
        let rest = without_side(found);
        let mut seen = [false; 16];
        for p in rest.iter().flatten() {
            let (x, y) = (p[0] - 6.0, p[1] - 5.0);
            assert!(((x * x + y * y).sqrt() - 2.0).abs() <= 1e-3, "{p:?}");
            let turn = fmath::atan2(y, x) / core::f64::consts::TAU + 0.5;
            seen[((turn * 16.0) as usize).min(15)] = true;
        }
        assert!(seen.iter().all(|&s| s), "{seen:?}");
    }
}
