// Written for solidcorex. Apache-2.0.
//! SolidCraft's Combine Cut with an offset tool (`engine/src/tests.rs`, `pin_pocket`; batch B11
//! of row PF3018) as scx library tests: the tool's picked faces offset by
//! [`scx_offset::offset_faces`] (SolidCraft's `offset_faces`, `offset_edges`), then cut from the
//! block by `scx_boolean`. The block is 40 x 40 x 20, the pin the 10 x 10 x 30 box from
//! (15, 15, 5); the pocket it cuts runs from the pin's foot up through the block's top.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::{Brep, FaceId};
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{block, cut, face_at, fillet, mm, rel, sound, vol, with_cx};

fn the_block() -> Brep {
    block([0.0; 3], [40.0, 40.0, 20.0])
}

fn pin() -> Brep {
    block([15.0, 15.0, 5.0], [10.0, 10.0, 30.0])
}

/// `tool` with the faces at the points `picks` moved `d` out, joined by `join`.
fn grown(tool: &Brep, picks: &[[f64; 3]], d: f64, join: Join) -> Brep {
    let asks: Vec<(FaceId, _)> = picks.iter().map(|&q| (face_at(tool, q), mm(d))).collect();
    with_cx(|cx| offset_faces(tool, &asks, join, cx))
        .unwrap_or_else(|e| panic!("{picks:?} by {d}: {e:?}"))
        .body
}

/// SolidCraft `engine/src/tests.rs::combine_cut_offset_of_picked_faces`: only the picked faces
/// move: the pin's sides at x 15 and 25 grown 0.5 make its pocket 11 x 10 x 15; the tool
/// itself is not changed.
#[test]
fn combine_cut_offset_of_picked_faces() {
    let tool = pin();
    let moved = grown(
        &tool,
        &[[15.0, 20.0, 10.0], [25.0, 20.0, 10.0]],
        0.5,
        Join::Extend,
    );
    let r = cut(&the_block(), &moved);
    sound("pocket", &r);
    assert!(
        rel(vol(&r), 32000.0 - 11.0 * 10.0 * 15.0) < 1e-9,
        "{}",
        vol(&r)
    );
    assert!(
        rel(vol(&tool), 3000.0) < 1e-12,
        "the tool is not changed: {}",
        vol(&tool)
    );
}

/// SolidCraft `engine/src/tests.rs::combine_cut_offset_leaves_a_tool_without_picked_faces_as_it_is`:
/// a tool none of whose faces is picked cuts as it is: the 5 x 5 post's pocket 5 x 5 x 15
/// beside the pin's, whose side at x 25 alone grows 1 (11 x 10 x 15).
#[test]
fn combine_cut_offset_leaves_a_tool_without_picked_faces_as_it_is() {
    let moved = grown(&pin(), &[[25.0, 20.0, 10.0]], 1.0, Join::Extend);
    let post = block([2.0, 2.0, 5.0], [5.0, 5.0, 30.0]);
    let r = cut(&cut(&the_block(), &moved), &post);
    sound("two pockets", &r);
    let want = 32000.0 - 11.0 * 10.0 * 15.0 - 5.0 * 5.0 * 15.0;
    assert!(rel(vol(&r), want) < 1e-9, "{} vs {want}", vol(&r));
}

/// SolidCraft `engine/src/tests.rs::combine_cut_offset_of_picked_faces_rounds_the_edge_between_them`:
/// two adjacent sides grown 1 and rounded: the edge between them becomes a quarter cylinder of
/// radius 1 about the old edge, the edges to the faces that do not move stay sharp. The
/// pocket's section is 11 x 11 less the corner's `1 - pi/4`, 15 deep.
#[test]
fn combine_cut_offset_of_picked_faces_rounds_the_edge_between_them() {
    let moved = grown(
        &pin(),
        &[[25.0, 20.0, 10.0], [20.0, 25.0, 10.0]],
        1.0,
        Join::Round,
    );
    sound("tool", &moved);
    let r = cut(&the_block(), &moved);
    sound("pocket", &r);
    let want = 32000.0 - 15.0 * (121.0 - (1.0 - PI / 4.0));
    assert!(rel(vol(&r), want) < 1e-9, "{} vs {want}", vol(&r));
}

/// SolidCraft `engine/src/tests.rs::combine_cut_offset_with_its_own_rounding_radius`: every
/// face grown 1, its edges rounded 0.5 (SolidCraft's `offset_radius`): the 12 x 12 x 32 box
/// from z 4, its edges rounded 0.5 and its corners balls of 0.5. Below z 20: the bottom layer
/// (z 4 to 4.5), `11^2 0.5 + 22 pi 0.5^2 / 2 + (2/3) pi 0.5^3`, and the rest (z 4.5 to 20),
/// of section `144 - (4 - pi) 0.5^2`, 15.5 high.
#[test]
fn combine_cut_offset_with_its_own_rounding_radius() {
    let tool = pin();
    let all: Vec<[f64; 3]> = vec![
        [15.0, 20.0, 20.0],
        [25.0, 20.0, 20.0],
        [20.0, 15.0, 20.0],
        [20.0, 25.0, 20.0],
        [20.0, 20.0, 5.0],
        [20.0, 20.0, 35.0],
    ];
    let moved = grown(&tool, &all, 1.0, Join::Extend);
    // the box [14, 26] x [14, 26] x [4, 36]: its twelve edges, one point on each
    let edges = [
        [20.0, 14.0, 4.0],
        [26.0, 20.0, 4.0],
        [20.0, 26.0, 4.0],
        [14.0, 20.0, 4.0],
        [20.0, 14.0, 36.0],
        [26.0, 20.0, 36.0],
        [20.0, 26.0, 36.0],
        [14.0, 20.0, 36.0],
        [14.0, 14.0, 20.0],
        [26.0, 14.0, 20.0],
        [26.0, 26.0, 20.0],
        [14.0, 26.0, 20.0],
    ];
    let rounded = fillet(&moved, &edges, 0.5);
    sound("tool", &rounded);
    let r = cut(&the_block(), &rounded);
    sound("pocket", &r);
    let h: f64 = 0.5;
    let bottom = 11.0 * 11.0 * h + 22.0 * PI * h * h / 2.0 + 2.0 / 3.0 * PI * h * h * h;
    let rest = 15.5 * (144.0 - (4.0 - PI) * h * h);
    let want = 32000.0 - bottom - rest;
    assert!(rel(vol(&r), want) < 1e-9, "{} vs {want}", vol(&r));
}
