// Written for solidcorex. Apache-2.0.
//! Blends of the pin's repin-c48 range (9cfd7e8b9f), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - an edge that ends at a shallow round notch which leans along it.
//! - an edge that ends in the valley between two sloped end faces.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::sc::b3::{
    block, chamfer, cut, cylinder, extrude_on, fillet, frame, op, p3, polygon, square_to, vol,
};
use crate::sc_repin_c41_blends::{holds, simpson};

/// How deep a round or a chamfer of size `r` cuts at `x` from the edge.
fn dip(round: bool, r: f64, x: f64) -> f64 {
    if x >= r {
        0.0
    } else if round {
        r - (x * (2.0 * r - x)).max(0.0).sqrt()
    } else {
        r - x
    }
}

/// A bar 60 by 20 by 20 with a notch of radius 5 in one side, whose axis leans along the top
/// edge of that side. The edge is blended on both sides of the notch, and its two pieces end at
/// the notch's wall: the notch's own floor stays.
#[test]
fn a_blend_ends_at_the_wall_of_a_notch_that_leans_along_its_edge() {
    let (long, radius) = (60.0, 5.0);
    for degrees in [10.0_f64, -25.0] {
        let lean = degrees.to_radians();
        let (s, c) = (fmath::sin(lean), fmath::cos(lean));
        for deep in [0.6, 1.5] {
            let middle = deep - radius;
            let notch = cylinder(
                [-40.0 * s, middle, 20.0 - 40.0 * c],
                [s, 0.0, c],
                radius,
                90.0,
            );
            let body = cut(&block([-30.0, 0.0, 0.0], [30.0, 20.0, 20.0]), &notch);
            for (round, r) in [(false, 1.0), (false, 2.0), (true, 2.0), (true, 3.0)] {
                // across the notch, as y = middle + radius * sin t, the edge has no material for
                // 2 * radius * cos t / cos lean
                let missing = simpson(
                    |t| {
                        let half = radius * fmath::cos(t);
                        dip(round, r, middle + radius * fmath::sin(t)) * 2.0 * half * half / c
                    },
                    fmath::asin(-middle / radius),
                    fmath::asin(((r - middle) / radius).min(1.0)),
                );
                let corner = if round { 1.0 - PI / 4.0 } else { 0.5 };
                let want = vol(&body) - (long * corner * r * r - missing);
                let picks = [p3(-29.0, 0.0, 20.0), p3(29.0, 0.0, 20.0)];
                let what = format!("lean {degrees}, notch {deep}, round {round} {r}");
                let got = if round {
                    fillet(&body, &picks, r)
                } else {
                    chamfer(&body, &picks, r)
                };
                holds(
                    &got.unwrap_or_else(|e| panic!("{what}: {e:?}")),
                    want,
                    &what,
                );
            }
        }
    }
}

/// All within 400 of `at` on the side `n` points to.
fn beyond(at: [f64; 3], n: [f64; 3]) -> Brep {
    let n = Vec3::new(n[0], n[1], n[2]);
    let n = n * (1.0 / n.dot(n).sqrt());
    let on = frame(p3(at[0], at[1], at[2]), n, square_to(n));
    let side = 200.0;
    let square = [[-side, -side], [side, -side], [side, side], [-side, side]];
    extrude_on(&on, polygon(&square), vec![], 0.0, 400.0)
}

/// A block whose end is two planes through the corner (30, 0, 14), x = 30 + 0.5 (y - u) and
/// x = 30 + 0.35 (u - y) with u the depth below the top; the block ends at the farther one. They
/// meet over y = u, so the valley runs into the block from the top edge's end.
#[test]
fn a_blend_ends_on_both_faces_of_a_valley() {
    let (run, tall) = (30.0, 14.0);
    let end = [run, 0.0, tall];
    let (steep, flat) = (0.5, 0.35);
    let tool = op(
        &beyond(end, [1.0, -steep, -steep]),
        &beyond(end, [1.0, flat, flat]),
        BooleanOp::Intersect,
    );
    let body = cut(&block([0.0; 3], [60.0, 16.0, tall]), &tool);
    for (round, r) in [
        (false, 1.0),
        (false, 3.0),
        (false, 6.0),
        (true, 1.0),
        (true, 3.0),
        (true, 6.0),
    ] {
        // the part of the corner with y > u, weighted by y - u; the other part is its mirror image
        let weighted = simpson(
            |y| {
                let m = dip(round, r, y).min(y);
                m * (y - m / 2.0)
            },
            0.0,
            r,
        );
        let corner = if round { 1.0 - PI / 4.0 } else { 0.5 };
        let want = vol(&body) - run * corner * r * r - (steep + flat) * weighted;
        let what = format!("round {round} {r}");
        let picks = [p3(10.0, 0.0, tall)];
        let got = if round {
            fillet(&body, &picks, r)
        } else {
            chamfer(&body, &picks, r)
        };
        holds(
            &got.unwrap_or_else(|e| panic!("{what}: {e:?}")),
            want,
            &what,
        );
    }
}
