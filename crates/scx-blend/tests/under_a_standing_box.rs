// Written for solidcorex. Apache-2.0.
//! An upright round of a bar with a bowed front, under a box standing on the bar's flat top: from the
//! radius at which the box's corner comes out past the round's end, the corner stands over the cut.
//!
//! What a round of radius `r` takes is its section times the bar's height. The section lies between
//! the corner `K`, the foot `P` on the side and the foot `Q` on the bow: the triangle, with the bow's
//! segment on `QK` and less the round's on `PQ`, a segment of radius `a` and angle `t` being
//! `a^2 (t - sin t) / 2`.
//!
//! The round ends on the bar's top, so the box above keeps its whole 0.583 x 6.166 x 1.913 at every radius:
//! where all of it stands on the top, and where its corner stands out over the cut on a flat underside.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::BlendOptions;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;

use crate::sc::b5::round_ask;
use crate::sc::{block, common, edge_at, extrude_in, frame, p2, sound, union, vol};

/// The bar: `BACK` to `CORNER` along x on its sides, `SIDE` either way in y; its front bowed out to
/// `BOW`; `HIGH` high.
const BACK: f64 = 6.317;
const CORNER: f64 = 9.233;
const BOW: f64 = 9.671;
const SIDE: f64 = 3.587;
const HIGH: f64 = 2.573;

/// The box: its front, its half width, its thickness, how far it stands up and how deep it is sunk.
const FRONT: f64 = 9.187;
const HALF: f64 = 3.083;
const THICK: f64 = 0.583;
const UP: f64 = 1.913;
const SUNK: f64 = 0.349;

/// The bow's centre on the x axis, and its radius.
fn bow() -> (f64, f64) {
    let c = (BOW * BOW - CORNER * CORNER - SIDE * SIDE) / (2.0 * (BOW - CORNER));
    (c, BOW - c)
}

/// The centre of the round of radius `r`: `r` in from the side and from the bow.
fn centre(r: f64) -> [f64; 2] {
    let ((c, bow), y) = (bow(), SIDE - r);
    [c + ((bow - r) * (bow - r) - y * y).sqrt(), y]
}

/// The bar with the box standing on it, its foot sunk into the bar.
fn bar() -> Brep {
    let (c, _) = bow();
    let side = vec![
        Segment::arc(
            p2(c, 0.0),
            p2(CORNER, -SIDE),
            p2(CORNER, SIDE),
            Sense::Forward,
        ),
        Segment::line(p2(CORNER, SIDE), p2(BACK, SIDE)),
        Segment::line(p2(BACK, SIDE), p2(BACK, -SIDE)),
        Segment::line(p2(BACK, -SIDE), p2(CORNER, -SIDE)),
    ];
    let flat = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bar = extrude_in(&flat, side, vec![], 0.0, HIGH);
    let foot = [FRONT - THICK, -HALF, HIGH - SUNK];
    union(&bar, &block(foot, [THICK, 2.0 * HALF, SUNK + UP]))
}

/// The section a round of radius `r` takes at one corner.
fn section(r: f64) -> f64 {
    let ((c, bow), [x, y]) = (bow(), centre(r));
    let out = |k: f64| [c + k * (x - c), k * y];
    let (corner, p, q) = ([CORNER, SIDE], [x, SIDE], out(bow / (bow - r)));
    let to = |a: [f64; 2], b: [f64; 2]| [b[0] - a[0], b[1] - a[1]];
    let (kp, kq) = (to(corner, p), to(corner, q));
    let triangle = 0.5 * (kp[0] * kq[1] - kp[1] * kq[0]).abs();
    let segment = |a: f64, m: [f64; 2], n: [f64; 2]| {
        let d = to(m, n);
        let t = 2.0 * fmath::asin((d[0] * d[0] + d[1] * d[1]).sqrt() / (2.0 * a));
        0.5 * a * a * (t - fmath::sin(t))
    };
    triangle + segment(bow, q, corner) - segment(r, p, q)
}

/// How far the box's corner lies past the round's end arc.
fn sticks_out(r: f64) -> f64 {
    let [x, y] = centre(r);
    let (dx, dy) = (FRONT - x, HALF - y);
    (dx * dx + dy * dy).sqrt() - r
}

/// `edges` rounded by `r`, each step proved or sampled.
fn rounded(body: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [round_ask(edges.to_vec(), r)];
    scx_blend::blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{proofs:?} {r}: {e:?}"))
        .done
        .body
}

/// The box's corner comes out between 0.733 and 1.691; just before it, just past it and well past, each
/// round takes its section of the bar and nothing of the box.
#[test]
fn a_round_under_a_standing_box_ends_on_the_bars_top() {
    let body = bar();
    let (mut lo, mut hi) = (0.733, 1.691);
    assert!(sticks_out(lo) < 0.0 && sticks_out(hi) > 0.0);
    for _ in 0..60 {
        let r = 0.5 * (lo + hi);
        if sticks_out(r) < 0.0 { lo = r } else { hi = r }
    }
    let corners = [SIDE, -SIDE].map(|y| edge_at(&body, [CORNER, y, 0.5 * HIGH]));
    let rounds = [lo - 0.01, lo + 0.01, 1.691]
        .into_iter()
        .flat_map(|r| [&corners[..1], &corners[..]].map(|edges| (r, edges)));
    for (r, edges) in rounds {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{proofs:?} {r}, {} edges", edges.len());
            let out = rounded(&body, edges, r, proofs);
            sound(&case, &out);
            let (took, want) = (
                vol(&body) - vol(&out),
                section(r) * HIGH * edges.len() as f64,
            );
            assert!((took - want).abs() < 1e-6, "{case}: {took}, not {want}");
            let above = vol(&common(&out, &block([5.0, -5.0, HIGH], [6.0, 10.0, 4.0])));
            assert!(
                (above - THICK * 2.0 * HALF * UP).abs() < 1e-6,
                "{case}: the box keeps {above}"
            );
        }
    }
}

/// The same bar with its faces and edges written as splines: the bowed end edge is a spline then, met
/// on itself as the arc is, and each round takes the same section.
#[test]
fn a_round_under_a_standing_box_ends_on_a_bow_written_as_a_spline() {
    let body = scx_bodyq::nurbs_twin(&bar(), &[]).unwrap().body;
    let edge = edge_at(&body, [CORNER, SIDE, 0.5 * HIGH]);
    for r in [1.2, 1.691] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{proofs:?} {r}");
            let out = rounded(&body, &[edge], r, proofs);
            sound(&case, &out);
            let (took, want) = (vol(&body) - vol(&out), section(r) * HIGH);
            assert!((took - want).abs() < 1e-6, "{case}: {took}, not {want}");
        }
    }
}
