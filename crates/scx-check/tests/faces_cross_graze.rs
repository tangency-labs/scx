// Written for solidcorex. Apache-2.0.
//! Row `PF12572`: two faces that turn tangent at one place inside the edge they share.
//!
//! All sizes here are in tenths of a millimetre ([`put`]) but for the faces' offsets from the edge:
//! what the search is asked grows with the edge's length.
//!
//! Both are graphs over `(x, y)` whose charts run on past the edge `y = q(x)`,
//! `q = x (10 - x) / 100`, `x` from 0 to 10. The sheet lies in `z = 0` on the side `y < q`; the wall
//! is `z = g(x) (y - q)` on the side `y > q`, `g = (x - 4) (11.2 - x) / 100`. At `x = 4` the wall runs
//! on in the sheet's plane: its slope there turns from down to up. The two surfaces meet along the
//! edge, along `x = 4` and along `x = 11.2`: what of those lines lies on both faces is the sheet's
//! outline to say, whose arm comes round past the end of the edge and back over the wall.
//!
//! Each is off by up to 6e-6 mm toward the end `x = 10` ([`off`]), the sheet up and the wall down, so
//! no band along the whole edge is proved. At the tangent place they are exact, and the lines cross.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_check::faces_cross_pairs;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_nurbs::NurbsCurve;

use crate::faces_cross_flat_net::{
    Leaf, Sewing, along, clear, crossed, each_place, knots, stating,
};

/// The charts' box: `x` over `0..WIDE`, `y` over `LOW..HIGH`.
const WIDE: f64 = 12.5;
const LOW: f64 = -4.0;
const HIGH: f64 = 3.0;
/// The degree along `x`.
const N: usize = 4;
/// How far each face is off: `x^2 (x - 4)^2 / 6e7`, 6e-6 mm at `x = 10`.
fn off() -> [f64; N + 1] {
    heights(&[0.0, 0.0, 16.0, -8.0, 1.0].map(|c| c / 6e7))
}

/// A point in millimetres.
fn put(p: [f64; 3]) -> [f64; 3] {
    p.map(|c| 0.1 * c)
}

/// The product of two polynomials, lowest power first.
fn times(p: &[f64], q: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; p.len() + q.len() - 1];
    for (i, a) in p.iter().enumerate() {
        for (k, b) in q.iter().enumerate() {
            out[i + k] += a * b;
        }
    }
    out
}

/// The Bezier heights over `0..WIDE` of the polynomial `p` of `x`, lowest power first.
fn heights(p: &[f64]) -> [f64; N + 1] {
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    core::array::from_fn(|i| {
        (0..=i.min(p.len() - 1))
            .map(|k| choose(i, k) / choose(N, k) * (0..k).fold(p[k], |x, _| x * WIDE))
            .sum()
    })
}

/// A graph's heights at its control points: along `x` where `y = LOW`, and where `y = HIGH`.
type Graph = [[f64; N + 1]; 2];

fn sheet() -> Graph {
    [off(); 2]
}

fn wall() -> Graph {
    let g = times(&[-0.04, 0.01], &[11.2, -1.0]);
    let g_q = times(&g, &[0.0, 0.1, -0.01]);
    [LOW, HIGH].map(|y| {
        let mut p: Vec<f64> = g_q.iter().map(|c| -c).collect();
        for (c, g) in p.iter_mut().zip(&g) {
            *c += g * y;
        }
        let (h, off) = (heights(&p), off());
        core::array::from_fn(|i| h[i] - off[i])
    })
}

fn chart([x, y]: [f64; 2]) -> [f64; 2] {
    [x / WIDE, (y - LOW) / (HIGH - LOW)]
}

/// The control points of the graph's curve over the segment from `a` to `b` along an axis: its
/// blossom, taken `N - i` times at `a` and `i` times at `b`.
fn arc(graph: &Graph, a: [f64; 2], b: [f64; 2]) -> Vec<[f64; 3]> {
    let (p, q) = (chart(a), chart(b));
    let steps = if a[0] == b[0] { 1 } else { N };
    (0..=steps)
        .map(|i| {
            let share = i as f64 / steps as f64;
            let v = p[1] + share * (q[1] - p[1]);
            let mut h: Vec<f64> = (0..=N)
                .map(|k| graph[0][k] + v * (graph[1][k] - graph[0][k]))
                .collect();
            for step in 0..N {
                let u = if step < i { q[0] } else { p[0] };
                h = h.windows(2).map(|w| w[0] + u * (w[1] - w[0])).collect();
            }
            [0, 1]
                .map(|k| a[k] + share * (b[k] - a[k]))
                .into_iter()
                .chain([h[0]])
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect()
}

/// The sheet's outline from the edge's start round to its end: under the edge, and the arm up past
/// its end and back over the wall, down to `y` and as far as `x`.
fn arm(x: f64, y: f64) -> Vec<[f64; 2]> {
    vec![
        [0.0, 0.0],
        [0.0, LOW],
        [WIDE, LOW],
        [WIDE, HIGH],
        [x, HIGH],
        [x, y],
        [12.2, y],
        [12.2, -1.0],
        [10.0, -1.0],
        [10.0, 0.0],
    ]
}

/// The wall's, from the edge's end round to its start.
const WALL: [[f64; 2]; 6] = [
    [10.0, 0.0],
    [10.0, 0.5],
    [12.0, 0.5],
    [12.0, HIGH],
    [0.0, HIGH],
    [0.0, 0.0],
];

fn body(outline: &[[f64; 2]], m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let ends = [[0.0; 3], [10.0, 0.0, 0.0]].map(|p| s.vertex(put(p)));
    let shared = s.bezier(
        &[[0.0; 3], [5.0, 0.5, 0.0], [10.0, 0.0, 0.0]].map(put),
        ends,
    );
    let bowed = [[0.0, 0.0], [5.0, 0.5], [10.0, 0.0]].map(chart);
    let bowed = NurbsCurve::new(knots(2, false), bowed.to_vec(), None).unwrap();
    let bowed = Curve2::Nurbs(Arc::new(bowed));
    let mut leaf = |graph: Graph, outline: &[[f64; 2]], [from, to]: [VertexId; 2], sense| -> Leaf {
        let mut uses = vec![(shared, sense, bowed.clone())];
        let mut at = from;
        for (i, w) in outline.windows(2).enumerate() {
            let points: Vec<_> = arc(&graph, w[0], w[1]).into_iter().map(put).collect();
            let next = if i + 2 == outline.len() {
                to
            } else {
                s.vertex(*points.last().unwrap())
            };
            let (p, q) = (chart(w[0]), chart(w[1]));
            uses.push((
                s.bezier(&points, [at, next]),
                Sense::Forward,
                along(p, [q[0] - p[0], q[1] - p[1]]),
            ));
            at = next;
        }
        let points = (0..=N).flat_map(|i| {
            [(LOW, 0), (HIGH, 1)].map(|(y, k)| put([WIDE * i as f64 / N as f64, y, graph[k][i]]))
        });
        ([N, 1], points.collect(), None, uses)
    };
    let sheet = leaf(sheet(), outline, ends, Sense::Reversed);
    let wall = leaf(wall(), &WALL, [ends[1], ends[0]], Sense::Forward);
    // The first edge made is the shared one.
    stating(
        &s.body(vec![sheet, wall], turned_round),
        EdgeId::from_raw(0),
        Some(6.1e-6),
    )
}

/// The arm ends short of the line `x = 11.2`: the faces share the edge alone.
#[test]
fn walls_that_turn_tangent_inside_their_edge_are_clear() {
    each_place(|m, round| body(&arm(11.6, 1.0), m, round), clear);
}

/// The arm over the line `x = 11.2`, well off the edge: a second meeting.
#[test]
fn walls_that_turn_tangent_inside_their_edge_and_meet_again_far_from_it_cross() {
    each_place(|m, round| body(&arm(10.6, 1.0), m, round), crossed);
}

/// The arm comes back over the tangent place itself, 2e-3 mm beside the edge there, and the faces meet
/// along `x = 4` from there on.
#[test]
fn walls_that_meet_again_beside_the_tangent_place_cross() {
    each_place(|m, round| body(&arm(3.0, 0.26), m, round), crossed);
}

/// Under any budget the pair that crosses beside the place is found or left undecided, and a stopped
/// check says so.
#[test]
fn a_budget_that_runs_out_beside_the_tangent_place_clears_nothing() {
    let pair = [(FaceId::from_raw(0), FaceId::from_raw(1))];
    let b = body(&arm(3.0, 0.26), &Affine::IDENTITY, false);
    for n in (0..14).map(|k| 1_u64 << k) {
        let (list, open) = faces_cross_pairs(&b, &pair, &mut Budget::new(n), &Stop::new()).unwrap();
        assert!(!list.is_empty() || !open.is_empty(), "{n}");
    }
    let stop = Stop::new();
    stop.set();
    assert!(faces_cross_pairs(&b, &pair, &mut Budget::new(1 << 14), &stop).is_err());
}
