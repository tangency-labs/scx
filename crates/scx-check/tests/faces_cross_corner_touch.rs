// Written for solidcorex. Apache-2.0.
//! #3558: a leaf that touches a flat sheet at the one corner they share and leaves it slowly from there,
//! as a round over the end of a curvature-continuous one leaves the flat face. A leaf over the sheet
//! by a few 1e-7 beside the corner is one place with it, as the boolean reads it; one over it by more
//! than a quarter of the coincidence, or that comes back through it further on, crosses it.
//!
//! The leaf is 10 by 10, `(10 u, 10 v, h(u) - FALL v)`, `h` the Bezier with the heights given. It falls so
//! slowly across that a crossing 5e-7 high runs 1e-4 into both faces: far past the depth the check
//! allows.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_num::frame::Sense;
use scx_num::math::Affine;

use crate::faces_cross_flat_net::{Leaf, Sewing, along, clear, crossed, each_place, on_plane};

const FALL: f64 = 0.05;

/// The sheet, about the corner at the origin and under the leaf, and the leaf.
fn touching<const N: usize>(h: [f64; N], m: &Affine, turned_round: bool) -> Brep {
    trimmed(h, (FALL, [10.0, -20.0], 0.0), m, turned_round)
}

/// The same with the sheet's first side to `to`, and the leaf without what lies under `v = cut u`.
fn trimmed<const N: usize>(
    h: [f64; N],
    (fall, [tx, ty], cut): (f64, [f64; 2], f64),
    m: &Affine,
    turned_round: bool,
) -> Brep {
    let mut s = Sewing::new(m);
    let o = s.vertex([0.0; 3]);
    let flat = [[tx, ty, 0.0], [-20.0, 10.0, 0.0], [30.0, 30.0, 0.0]];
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
        let x = |i: usize| 10.0 * i as f64 / (N - 1) as f64;
        (h.iter().enumerate())
            .map(|(i, h)| [x(i), 10.0 * v, h - fall * v])
            .collect::<Vec<_>>()
    };
    let (near, far) = (row(0.0), row(1.0));
    let side: Vec<_> = (near.iter().enumerate())
        .map(|(i, [x, _, z])| {
            let v = cut * i as f64 / (N - 1) as f64;
            [*x, 10.0 * v, z - fall * v]
        })
        .collect();
    let [a, b, c] = [side[N - 1], far[0], far[N - 1]].map(|x| s.vertex(x));
    let (oa, bc) = (s.bezier(&side, [o, a]), s.bezier(&far, [b, c]));
    let (ac, ob) = (s.line([a, c]), s.line([o, b]));
    let leaf: Leaf = (
        [N - 1, 1],
        near.iter().zip(&far).flat_map(|(a, b)| [*a, *b]).collect(),
        None,
        vec![
            (oa, Sense::Forward, along([0.0, 0.0], [1.0, cut])),
            (ac, Sense::Forward, along([1.0, cut], [0.0, 1.0 - cut])),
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

/// `h = -1.5e-5 u (u - 0.2) (u - 0.7) - 2e-5 u^8`: under the sheet by up to 9e-8 as far as x = 2, over it by up
/// to 3.9e-7 about x = 5, and then away from it. Nowhere before that is it farther from the sheet than a quarter of
/// the coincidence, and the corner is not where it crosses.
#[test]
fn a_leaf_that_stays_near_the_sheet_and_crosses_it_past_the_corner_crosses_it() {
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let mut power = [0.0; 9];
    power[1..4].copy_from_slice(&[0.14, -0.9, 1.0].map(|a| -1.5e-5 * a));
    power[8] = -2e-5;
    let h: [f64; 9] = std::array::from_fn(|i| {
        let terms = power.iter().enumerate().take(i + 1);
        terms.map(|(k, a)| a * choose(i, k) / choose(8, k)).sum()
    });
    each_place(|m, round| touching(h, m, round), crossed);
}

/// Where a rim cuts the one place the two surfaces meet in, the faces can meet again away from the corner. Here
/// it is `y = 0.001 u` at `x = 10 u`, and the leaf is at the sheet on it at `u = 0` and from 1/6 to 5/12, up to
/// 6.6e-5 inside; with the slower fall and `y = 0.5 u`, up to 0.033. The cut is the sheet's or the leaf's.
#[test]
fn a_rim_that_cuts_the_contact_in_two_leaves_a_crossing() {
    let narrow = [0.0, 0.0, 1.4e-5, -3e-5];
    for (fall, y) in [(FALL, 0.003), (1e-4, 1.5)] {
        let in_sheet = (fall, [30.0, y], 0.0);
        let in_leaf = (fall, [10.0, -20.0], y / 30.0);
        for cut in [in_sheet, in_leaf] {
            for h in [narrow, narrow.map(|h| 2.0 * h)] {
                each_place(|m, round| trimmed(h, cut, m, round), crossed);
            }
            each_place(|m, round| trimmed([0.0; 4], cut, m, round), clear);
        }
    }
}
