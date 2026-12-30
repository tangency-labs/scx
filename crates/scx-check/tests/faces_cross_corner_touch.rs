// Written for solidcorex. Apache-2.0.
//! #3558: a leaf that touches a flat sheet at the one corner they share and leaves it slowly from there,
//! as a round over the end of a curvature-continuous one leaves the flat face. A leaf over the sheet
//! by a few 1e-7 beside the corner is one place with it, as the boolean reads it; one over it by more
//! than a quarter of the coincidence, or that comes back through it further on, crosses it.
//!
//! The leaf is 10 by 10, `(10 u, 10 v, h(u) - FALL v)`, `h` the cubic with the heights given. It falls so
//! slowly across that a crossing 5e-7 high runs 1e-4 into both faces: far past the depth the check
//! allows.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_num::frame::Sense;
use scx_num::math::Affine;

use crate::faces_cross_flat_net::{Leaf, Sewing, along, clear, crossed, each_place, on_plane};

const FALL: f64 = 0.05;

/// The sheet, about the corner at the origin and under the leaf, and the leaf.
fn touching(h: [f64; 4], m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let o = s.vertex([0.0; 3]);
    let flat = [[10.0, -20.0, 0.0], [-20.0, 10.0, 0.0], [30.0, 30.0, 0.0]];
    let [p, q, r] = flat.map(|x| s.vertex(x));
    let [op, pr, qr, oq] = [[o, p], [p, r], [q, r], [o, q]].map(|ends| s.line(ends));
    let sheet: Leaf = (
        [1, 1],
        vec![[0.0; 3], flat[1], flat[0], flat[2]],
        None,
        vec![
            (op, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
            (pr, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
            (qr, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
            (oq, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
        ],
    );
    let row = |v: f64| {
        [0.0, 1.0, 2.0, 3.0]
            .map(|i| i * 10.0 / 3.0)
            .iter()
            .zip(h)
            .map(|(x, h)| [*x, 10.0 * v, h - FALL * v])
            .collect::<Vec<_>>()
    };
    let (near, far) = (row(0.0), row(1.0));
    let [a, b, c] = [near[3], far[0], far[3]].map(|x| s.vertex(x));
    let (oa, bc) = (s.bezier(&near, [o, a]), s.bezier(&far, [b, c]));
    let (ac, ob) = (s.line([a, c]), s.line([o, b]));
    let leaf: Leaf = (
        [3, 1],
        near.iter().zip(&far).flat_map(|(a, b)| [*a, *b]).collect(),
        None,
        vec![
            (oa, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
            (ac, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
            (bc, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
            (ob, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
        ],
    );
    on_plane(&s.body(vec![sheet, leaf], turned_round), m)
}

/// `h = 3 e u (1 - u) - 5 u^3`, over the sheet by up to 5.7e-7 for `e = 7.5e-5`.
#[test]
fn a_leaf_over_the_sheet_by_a_rounding_is_its_corner_s() {
    for e in [0.0, 2e-5, 7.5e-5] {
        each_place(|m, round| touching([0.0, e, e, -5.0], m, round), clear);
    }
}

/// The same by up to 2.60e-6, 2.5e-5 and 4.6e-3.
#[test]
fn a_leaf_over_the_sheet_by_more_crosses_it() {
    for e in [2.05e-4, 1e-3, 0.03] {
        each_place(|m, round| touching([0.0, e, e, -5.0], m, round), crossed);
    }
}

/// `h = -10 u (u - 0.6)^2`, lifted so that it comes back through the sheet by about 7e-4.
#[test]
fn a_leaf_that_comes_back_through_the_sheet_past_the_corner_crosses_it() {
    each_place(
        |m, round| touching([0.0, -1.2 + 1e-3, 1.6 + 1e-3, -1.6], m, round),
        crossed,
    );
}
