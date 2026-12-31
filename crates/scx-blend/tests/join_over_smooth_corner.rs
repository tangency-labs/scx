// Written for solidcorex. Apache-2.0.
//! Issue 3647: a block of 100 x 80 x 20, its top edge at y = 80 rounded curvature-continuous, then
//! the top edge at x = 0 rounded with its tangent chain, over the first round's end. The edge between
//! the two rounds starts at the corner of the flat top and leaves the top's plane by the fourth power
//! of the way, so the first tenth of a millimetre is within coincidence of it. A union with a part
//! standing on the top read that stretch as a line the two bodies share and refused it as
//! non-manifold.
//!
//! Expected values: the part stands on the plane of the top, so it adds its own volume, takes nothing
//! and shares nothing.

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::b3::{block, chain, edges_at, faces, g2_ask, p3, round_ask, vol, with_cx};
use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;

fn proved<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn rounded(ask: fn(Vec<scx_brep::EdgeId>, f64) -> BlendAsk, big: f64, small: f64) -> Brep {
    rounded_at([0.0; 3], ask, big, small)
}

fn moved([x, y, z]: [f64; 3], [a, b, c]: [f64; 3]) -> [f64; 3] {
    [x + a, y + b, z + c]
}

/// The rounded block with its corner at `at`.
fn rounded_at(
    at: [f64; 3],
    ask: fn(Vec<scx_brep::EdgeId>, f64) -> BlendAsk,
    big: f64,
    small: f64,
) -> Brep {
    let round = |b: &Brep, ask: BlendAsk| {
        proved(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body
    };
    let on = |q: [f64; 3]| {
        let [x, y, z] = moved(q, at);
        p3(x, y, z)
    };
    let b = block(at, moved([100.0, 80.0, 20.0], at));
    let b = round(&b, ask(edges_at(&b, &[on([50.0, 80.0, 20.0])]), big));
    let b = round(&b, round_ask(chain(&b, &[on([0.0, 32.0, 20.0])]), small));
    assert_eq!(faces(&b), 10);
    b
}

/// The union, both differences and the common of the rounded block and the box `lo` to `hi`, which
/// stands on the plane of its top.
fn stands_on_the_top(b: &Brep, lo: [f64; 3], hi: [f64; 3], what: &str) {
    let part = block(lo, hi);
    let (own, more) = (vol(b), vol(&part));
    let run = |x: &Brep, y: &Brep, op: BooleanOp, want: f64| {
        let made = proved(|cx| boolean(x, y, op, cx))
            .unwrap_or_else(|e| panic!("{what}, {op:?}: {e}"))
            .body;
        if want == 0.0 {
            assert_eq!(faces(&made), 0, "{what}, {op:?}");
            return;
        }
        let found = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
        assert_eq!(found.class, scx_check::Class::Solid, "{what}, {op:?}");
        assert!(found.list.is_empty(), "{what}, {op:?}: {:?}", found.list);
        let got = vol(&made);
        assert!(
            (got - want).abs() < 1e-6,
            "{what}, {op:?}: {got}, by hand {want}"
        );
    };
    for (x, y, first) in [(b, &part, own), (&part, b, more)] {
        run(x, y, BooleanOp::Union, own + more);
        run(x, y, BooleanOp::Subtract, first);
        run(x, y, BooleanOp::Intersect, 0.0);
    }
}

const PAD: [[f64; 3]; 2] = [[0.0, 60.0, 20.0], [20.0, 80.0, 25.0]];
const COVER: [[f64; 3]; 2] = [[0.0, 0.0, 20.0], [100.0, 80.0, 25.0]];

#[test]
fn a_pad_over_the_corner_of_a_smooth_round_and_a_round() {
    for (big, small) in [(5.0, 2.0), (12.0, 5.0)] {
        let b = rounded(g2_ask, big, small);
        let what = format!("pad, {big} and {small}");
        stands_on_the_top(&b, PAD[0], PAD[1], &what);
    }
}

#[test]
fn a_cover_over_the_corner_of_a_smooth_round_and_a_round() {
    for (big, small) in [(5.0, 2.0), (12.0, 5.0)] {
        let b = rounded(g2_ask, big, small);
        let what = format!("cover, {big} and {small}");
        stands_on_the_top(&b, COVER[0], COVER[1], &what);
    }
}

/// The pad's own edge runs from the corner over the edge between the two rounds.
#[test]
fn a_pad_whose_side_stands_on_the_edge_between_the_rounds() {
    let b = rounded(g2_ask, 5.0, 2.0);
    stands_on_the_top(&b, [2.0, 60.0, 20.0], [20.0, 80.0, 25.0], "side");
}

/// The same block with two circular rounds, which leave the plane faster.
#[test]
fn a_pad_over_the_corner_of_two_circular_rounds() {
    let b = rounded(round_ask, 5.0, 2.0);
    stands_on_the_top(&b, PAD[0], PAD[1], "circular");
}

/// Ten metres from the origin along each axis, where the last place of a coordinate is three times the
/// fall allowed beside the edge for the edge's own height: the rounding of the coordinates counts too.
#[test]
fn a_part_over_the_corner_ten_metres_out() {
    let at = [10_000.0; 3];
    for (big, small, parts) in [(5.0, 2.0, &[PAD, COVER][..]), (12.0, 5.0, &[PAD])] {
        let b = rounded_at(at, g2_ask, big, small);
        for [lo, hi] in parts {
            let what = format!("{big} and {small}, {hi:?} at 10,000");
            stands_on_the_top(&b, moved(*lo, at), moved(*hi, at), &what);
        }
    }
}
