// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c46 range (b30d8bc706), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #36870: a rod that runs a hair into the wall of a thin tube.
//! - #42794: one rounded block less the same block moved by a hair.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Subtract, Union};
use scx_num::fmath;

use crate::sc::{cuboid, rod, run};
use crate::sc_repin_c41_booleans::holds;

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A tube of radius 9 with a wall of 0.3, 100 long, and a rod of radius 3 across its outside,
/// some 1e-5 deep in the wall: the sliver they share is far under 1e-4 mm3.
#[test]
fn a_rod_a_hair_into_a_thin_tube() {
    let (r, wall, thin, long) = (9.0, 0.3, 3.0, 80.0);
    let tube = run(
        &rod([0.0, 0.0, -50.0], UP, r, 100.0),
        &rod([0.0, 0.0, -51.0], UP, r - wall, 102.0),
        Subtract,
    );
    let tube_volume = PI * (r * r - (r - wall) * (r - wall)) * 100.0;
    let rod_volume = PI * thin * thin * long;
    for turn in [20.0_f64, 90.0] {
        let (s, c) = (fmath::sin(turn.to_radians()), fmath::cos(turn.to_radians()));
        for deep in [1.5e-5, 3e-5] {
            let from = [r + thin - deep, -0.5 * long * s, -0.5 * long * c];
            let across = rod(from, [0.0, s, c], thin, long);
            let what = format!("at {turn}, {deep:e} deep");
            let both = tube_volume + rod_volume;
            holds(&run(&tube, &across, Union), 1, both, 1e-3, &what);
            holds(&run(&tube, &across, Subtract), 1, tube_volume, 1e-3, &what);
            holds(&run(&across, &tube, Subtract), 1, rod_volume, 1e-3, &what);
        }
    }
}

/// A plate 36 by 24 by 9 with round corners less itself moved by `gap` along its length: a strip
/// with round ends, `gap` thick, whose ends run out to nothing.
#[test]
fn a_rounded_plate_less_itself_a_hair_along() {
    let (long, wide, thick) = (36.0, 24.0, 9.0);
    for r in [2.0, 3.0] {
        let plate = |x: f64| {
            let bar = cuboid([x + r, 0.0, 0.0], [x + long - r, wide, thick]);
            let mut body = run(
                &bar,
                &cuboid([x, r, 0.0], [x + long, wide - r, thick]),
                Union,
            );
            for (u, v) in [(r, r), (long - r, r), (r, wide - r), (long - r, wide - r)] {
                body = run(&body, &rod([x + u, v, 0.0], UP, r, thick), Union);
            }
            body
        };
        for gap in [1e-4, 1e-2] {
            let want = gap * wide * thick;
            let what = format!("corners {r}, {gap:e} along");
            let strip = run(&plate(0.0), &plate(gap), Subtract);
            holds(&strip, 1, want, 1e-4 * want + 1e-6, &what);
            let strip = run(&plate(gap), &plate(0.0), Subtract);
            holds(&strip, 1, want, 1e-4 * want + 1e-6, &what);
        }
    }
}
