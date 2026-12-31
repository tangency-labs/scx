// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c44 range (1cc827a823), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #42597: a rod through a ring of its own radius, a hair beside the ring's axis.
//! - #43758: a slot a hair deep.
//! - #43207: two blocks whose edges cross by a hair.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::BooleanOp::{Subtract, Union};
use scx_brep::Document;
use scx_num::fmath;
use scx_testkit::bodies::made;

use crate::sc::{cuboid, frame, mm, rod, run};
use crate::sc_repin_c41_booleans::holds;

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A ring of radii 13 and 6.5, 9 high, and a rod of radius 6.5 whose axis stands `off` beside the
/// ring's. They share what the rod's disc has outside the bore's: two discs of one radius less
/// their lens.
#[test]
fn a_rod_through_a_ring_of_its_own_radius_a_hair_beside() {
    let (outer, bore, tall, long) = (13.0_f64, 6.5_f64, 9.0, 24.0);
    let ring = run(
        &rod([0.0; 3], UP, outer, tall),
        &rod([0.0, 0.0, -1.0], UP, bore, tall + 2.0),
        Subtract,
    );
    let ring_volume = PI * (outer * outer - bore * bore) * tall;
    for off in [1e-4_f64, 4e-4, 2e-3] {
        let lens = 2.0 * bore * bore * fmath::acos(0.5 * off / bore)
            - 0.5 * off * (4.0 * bore * bore - off * off).sqrt();
        let shared = (PI * bore * bore - lens) * tall;
        for turn in [0.0_f64, 37.0, 90.0, 180.0] {
            let t = turn.to_radians();
            let base = [off * fmath::cos(t), off * fmath::sin(t), -7.0];
            let bar = rod(base, UP, bore, long);
            let what = format!("{off:e} beside at {turn} degrees");
            let both = ring_volume + PI * bore * bore * long - shared;
            holds(&run(&ring, &bar, Union), 1, both, 1e-3, &what);
            holds(
                &run(&ring, &bar, Subtract),
                1,
                ring_volume - shared,
                1e-3,
                &what,
            );
        }
    }
}

/// A block's front with a slot 12 by 9 cut `deep` into it.
#[test]
fn a_slot_a_hair_deep_is_cut() {
    let body = cuboid([0.0; 3], [44.0, 31.0, 21.0]);
    for deep in [2.1e-5, 6e-5, 1e-3] {
        let tool = cuboid([11.0, deep - 5.0, 6.0], [23.0, deep, 15.0]);
        let gone = 12.0 * 9.0 * deep;
        let want = 44.0 * 31.0 * 21.0 - gone;
        let what = format!("{deep:e} deep");
        holds(&run(&body, &tool, Subtract), 1, want, 0.01 * gone, &what);
    }
}

/// Two cubes of side 11, one on its edge, whose edges cross inside each other by `deep` along the
/// diagonal: one body. The second is turned about that diagonal by `turn` degrees more.
#[test]
fn two_blocks_whose_edges_cross_by_a_hair_join() {
    let doc = Document::default();
    let side = 11.0;
    let (n, u) = (
        [FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0],
        [FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0],
    );
    let first = cuboid([0.0; 3], [side; 3]);
    for deep in [2e-5, 1e-4, 1e-2] {
        for turn in [0.0_f64, 20.0] {
            let a = (45.0 + turn).to_radians();
            let (c, s) = (fmath::cos(a), fmath::sin(a));
            let at = [0, 1].map(|i| side - deep * n[i] - 0.5 * side * u[i]);
            let f = frame([at[0], at[1], 0.5 * side], u, [n[0] * c, n[1] * c, -s]);
            let second = made::block(&f, [mm(side); 3], &doc).unwrap().body;
            let what = format!("{deep:e} deep, turned {turn}");
            let want = 2.0 * side * side * side;
            // they share a wedge less than `deep` thick and `4 deep` wide
            holds(&run(&first, &second, Union), 1, want, 1e-2, &what);
        }
    }
}
