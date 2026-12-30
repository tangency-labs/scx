// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c42 range (ad0b97bd24), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #40163: a block that dips a few thousandths into the arched top of a bar.
//! - #39024: a flat a hair under the top of a large ring.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
use scx_brep::Document;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_testkit::bodies::made;

use crate::sc::{cuboid, frame, mm, p, prism, run};
use crate::sc_repin_c41_booleans::holds;

/// The part of a disc of radius `r` beyond a chord `d` inside its rim.
fn beyond(r: f64, d: f64) -> f64 {
    let half = (d * (2.0 * r - d)).sqrt();
    r * r * fmath::atan2(half, r - d) - (r - d) * half
}

/// A bar 18 wide with a top arched on a radius of 40, 8 high at its crown. The block over it goes
/// `d` below the crown, along the whole bar or on 9 of its 26.
#[test]
fn a_block_dips_a_little_into_an_arched_top() {
    let (r, half, crown, long) = (40.0_f64, 9.0_f64, 8.0, 26.0);
    let side = crown - r + (r * r - half * half).sqrt();
    let (left, right) = (p(-half, side), p(half, side));
    let outline = vec![
        Segment::line(p(-half, 0.0), p(half, 0.0)),
        Segment::line(p(half, 0.0), right),
        Segment::arc(p(0.0, crown - r), right, left, Sense::Forward),
        Segment::line(left, p(-half, 0.0)),
    ];
    // the outline stands in the x, z plane and is pulled along -y
    let stands = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let bar = prism(outline, vec![], &stands, 0.0, long);
    let bar_volume = (2.0 * half * side + beyond(r, crown - side)) * long;
    for d in [2e-4, 0.0015, 0.004, 0.03, 0.4] {
        for (from, to, over) in [(-long - 2.0, 2.0, long), (-14.0, -5.0, 9.0)] {
            let block = cuboid(
                [-half - 3.0, from, crown - d],
                [half + 3.0, to, crown + 6.0],
            );
            let block_volume = (2.0 * half + 6.0) * (to - from) * (6.0 + d);
            let shared = beyond(r, d) * over;
            let what = format!("{d} deep on {over}");
            holds(&run(&bar, &block, Intersect), 1, shared, 1e-6, &what);
            let left = bar_volume - shared;
            holds(&run(&bar, &block, Subtract), 1, left, 1e-6, &what);
            let both = bar_volume + block_volume - shared;
            holds(&run(&bar, &block, Union), 1, both, 1e-6, &what);
        }
    }
}

/// A ring of radii 250 and 35, a block's underside `d` below its top. What they share turns the
/// piece of the tube's disc over that chord once round, its centre 250 out.
#[test]
fn a_flat_a_hair_under_a_large_rings_top_takes_a_thin_band_off() {
    let doc = Document::default();
    let (major, minor) = (250.0, 35.0);
    let whole = 2.0 * PI * PI * major * minor * minor;
    let side = 700.0;
    for (z, x) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0.6, 0.0, 0.8], [0.8, 0.0, -0.6]),
    ] {
        let ring = made::torus(&frame([0.0; 3], z, x), mm(major), mm(minor), &doc)
            .unwrap()
            .body;
        for d in [3e-5, 2e-4, 0.02] {
            // the corner of the block, half its side back along x and y
            let from = [0, 1, 2].map(|i| {
                let y = if i == 1 { 0.5 * side } else { 0.0 };
                (minor - d) * z[i] - 0.5 * side * x[i] - y
            });
            let block = made::block(&frame(from, z, x), [mm(side), mm(side), mm(50.0)], &doc)
                .unwrap()
                .body;
            let shared = 2.0 * PI * major * beyond(minor, d);
            let what = format!("{d:e} under, axis {z:?}");
            holds(
                &run(&ring, &block, Intersect),
                1,
                shared,
                1e-2 * shared,
                &what,
            );
            let left = whole - shared;
            holds(&run(&ring, &block, Subtract), 1, left, 1e-8 * whole, &what);
        }
    }
}
