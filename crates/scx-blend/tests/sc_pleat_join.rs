// Written for solidcorex. Apache-2.0.
//! A pleat lofted between a zig-zag and a flat band, joined into a slab with a window through
//! it, then a round far from the pleat (row PF5004; SolidCraft's
//! `crates/engine/src/tests/nudge_slivers.rs::a_round_far_from_the_joined_loft_works`, #1488).
//!
//! On the 3 mm slab the band's top is flush with both of the slab's faces, so the loft's top
//! rim (one degree-1 curve round the band, one edge per side) runs on the slab's face `y = 3`.
//! Each such edge's pcurve on that face is the whole rim's image, in which the band's two
//! cross sides (along `y`) map to a point: a span of zero speed outside the edge. The check
//! read the whole trim and failed the joined body (`TrimShape`, `Slow`), so every later
//! round on it was refused. The trim is now read over the use's own spans, as the curve is.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_make::loft::{Loft, LoftRules, Section, loft};

use crate::sc::{
    block, common, cut, edge_at, frame, polygon, rel, round, sound, union, vol, with_cx,
};

/// The pleat's bottom section, a zig-zag band (SolidCraft's sketch `Bottom`, plane z = 0).
const BOTTOM: [[f64; 2]; 18] = [
    [-26.0, 3.0],
    [-24.76384, 3.0],
    [-16.0568, 14.97217],
    [-8.0, 4.90117],
    [0.0, 14.90117],
    [8.0, 4.90117],
    [16.0568, 14.97217],
    [24.76384, 3.0],
    [26.0, 3.0],
    [26.0, 0.0],
    [23.23616, 0.0],
    [15.9432, 10.02783],
    [8.0, 0.09883],
    [0.0, 10.09883],
    [-8.0, 0.09883],
    [-15.9432, 10.02783],
    [-23.23616, 0.0],
    [-26.0, 0.0],
];

/// The pleat's top section, a flat band 3 deep (sketch `Top`, plane z = 90.5).
const TOP: [[f64; 2]; 18] = [
    [-26.0, 3.0],
    [-24.0, 3.0],
    [-16.0, 3.0],
    [-8.0, 3.0],
    [0.0, 3.0],
    [8.0, 3.0],
    [16.0, 3.0],
    [24.0, 3.0],
    [26.0, 3.0],
    [26.0, 0.0],
    [24.0, 0.0],
    [16.0, 0.0],
    [8.0, 0.0],
    [0.0, 0.0],
    [-8.0, 0.0],
    [-16.0, 0.0],
    [-24.0, 0.0],
    [-26.0, 0.0],
];

/// The slab `width` thick (120 x `width` x 95 from (-60, 0, 0)) less its window (48 wide,
/// through it, 90 up from below its foot), and the pleat.
fn slab_and_pleat(width: f64) -> (Brep, Brep) {
    let slab = cut(
        &block([-60.0, 0.0, 0.0], [120.0, width, 95.0]),
        &block([-24.0, -0.5, -1.0], [48.0, width + 1.0, 91.0]),
    );
    let xy = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sections = [
        Section::new(xy(0.0), polygon(&BOTTOM)),
        Section::new(xy(90.5), polygon(&TOP)),
    ];
    let pleat = with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    });
    (slab, pleat)
}

/// The pleat joins into the slab, flush with its faces at 3 mm, as one sound solid whose volume
/// is the slab's and the pleat's less what they share; the R1 round on the slab's end edge at
/// x = -60, far from the pleat, then builds and takes off its closed form, the corner's
/// `(1 - pi/4) r^2` along the edge's `width`.
#[test]
fn a_round_far_from_the_joined_loft_works() {
    for width in [3.5, 3.0] {
        let (slab, pleat) = slab_and_pleat(width);
        let joined = union(&slab, &pleat);
        sound(&format!("{width} mm joined"), &joined);
        let want = vol(&slab) + vol(&pleat) - vol(&common(&slab, &pleat));
        let v = vol(&joined);
        assert!(rel(v, want) < 1e-9, "{width} mm: {v} vs {want}");
        let edge = edge_at(&joined, [-60.0, width / 2.0, 95.0]);
        let rounded = round(&joined, &[edge], 1.0).unwrap_or_else(|e| panic!("{width} mm: {e:?}"));
        sound(&format!("{width} mm rounded"), &rounded);
        assert_eq!(
            rounded.faces().count(),
            joined.faces().count() + 1,
            "{width} mm: one round face"
        );
        let taken = (1.0 - PI / 4.0) * width;
        let got = v - vol(&rounded);
        assert!(
            rel(got, taken) < 1e-9,
            "{width} mm: took {got}, want {taken}"
        );
    }
}
