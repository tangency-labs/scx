// Written for solidcorex. Apache-2.0.
//! Blends of the pin's repin-c47 range (f449fcde2c), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #45934: a round too large for the leaning wall it runs up, which ends in an edge.
//! - #43601: an edge chamfered above a rib on the wall.
//! - #42260: a pin that stands in the filling of an inside corner.
//! - #41920: a rib's foot rounded beside a slot, over the slot's edge.
//! - #45892, #45952: two top edges that meet, one radius as long as the other edge.
//! - #42285: a hole through a rib under the rounds of both its feet, one round after the other.
//! - #45860: a slanted half shaft, both edges of its end in one chamfer and in two.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    blend, block, chamfer, cut, cylinder, edges_at, extrude_on, fillet, frame, has_vertex, mm, p3,
    plane_xy, plane_xz, polygon, round_ask, union, vol, with_cx,
};
use crate::sc_repin_c41_blends::{holds, simpson};

/// What a round of radius `r` along an edge takes off, or leaves in a corner, at `x` from it.
fn dip(r: f64, x: f64) -> f64 {
    if x < r {
        r - (x * (2.0 * r - x)).max(0.0).sqrt()
    } else {
        0.0
    }
}

/// Twice the sum of `f(x) * half chord` over a disc of radius `r` whose middle is at `at`.
fn over_disc(at: f64, r: f64, f: impl Fn(f64) -> f64) -> f64 {
    simpson(
        |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            2.0 * f(at + r * s) * r * r * c * c
        },
        -PI / 2.0,
        PI / 2.0,
    )
}

/// A floor and a wall that leans over it and ends in an edge at (1.8, 3.2) or (3, 2.4). The round
/// touches the floor and ends on that edge.
#[test]
fn a_round_too_large_for_a_leaning_wall_ends_on_its_edge() {
    let long = 18.0;
    for (x, z, wedge, r) in [
        (1.8_f64, 3.2_f64, 6.0_f64, 4.5),
        (1.8, 3.2, 6.0, 7.0),
        (3.0, 2.4, 10.0, 3.0),
    ] {
        let back = z - (x + 9.0) * fmath::tan(fmath::atan2(z, x) - wedge.to_radians());
        let outline = [
            [-9.0, -20.0],
            [14.0, -20.0],
            [14.0, 0.0],
            [0.0, 0.0],
            [x, z],
            [-9.0, back],
        ];
        let body = extrude_on(&plane_xz(), polygon(&outline), vec![], -long, 0.0);
        // the round's middle is over `foot`; it turns from there to the edge by `turn`
        let foot = x + (r * r - (z - r) * (z - r)).sqrt();
        let turn = fmath::atan2(foot - x, r - z);
        let corners = 0.5 * (foot * r + foot * z - x * r);
        let want = vol(&body) + long * (corners - 0.5 * r * r * turn);
        let what = format!("edge at {x}, {z}, round {r}");
        let got =
            fillet(&body, &[p3(0.0, 9.0, 0.0)], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
    }
}

/// A block 90 by 36 by 28 with a rib on one side whose top lies `drop` below the block's. The
/// chamfer of the edge above reaches lower than that, or not so low, and the rib stays whole.
#[test]
fn a_chamfer_above_a_rib_leaves_the_rib() {
    let (long, tall, deep) = (90.0, 28.0, 9.0);
    for (near, far) in [(18.0, 13.0), (13.0, 18.0)] {
        for (drop, past) in [(1.0, -0.3_f64), (1.0, 3.0), (3.0, 1.5)] {
            let size = drop + past;
            let top = tall - drop;
            let foot = [
                [-near / 2.0, 0.0],
                [-far / 2.0, -deep],
                [far / 2.0, -deep],
                [near / 2.0, 0.0],
            ];
            let rib = extrude_on(&plane_xy(), polygon(&foot), vec![], 0.0, top);
            let body = union(
                &block([-long / 2.0, 0.0, 0.0], [long / 2.0, 36.0, tall]),
                &rib,
            );
            let over = past.max(0.0);
            // the rib's sides run on under the slope until it has risen to the rib's top
            let kept = near * over * over / 2.0 + (near - far) / deep * over * over * over / 6.0;
            let want = long * 36.0 * tall + (near + far) / 2.0 * deep * top
                - long * size * size / 2.0
                + kept;
            let what = format!("rib {near} to {far}, {drop} under, chamfer {size}");
            let got = chamfer(&body, &[p3(1.0 - long / 2.0, 0.0, tall)], size)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, want, &what);
        }
    }
}

/// A pin on a floor beside a wall, and the corner between them filled by a round and by a chamfer.
/// The pin stands out of the filling, or is lower than it in part.
#[test]
fn a_pin_in_a_corner_s_filling_stands_out_of_it() {
    let long = 36.0;
    for (size, at, r, tall) in [
        (4.0, 2.0, 1.0, 3.0),
        (4.0, 2.0, 1.0, 0.8),
        (3.0, 1.8, 0.5, 2.0),
    ] {
        let floor = block([-8.0, 0.0, -7.0], [24.0, long, 0.0]);
        let wall = block([-8.0, 0.0, 0.0], [0.0, long, 15.0]);
        let pin = cylinder([at, long / 2.0, 0.0], [0.0, 0.0, 1.0], r, tall);
        let plain = union(&floor, &wall);
        let body = union(&plain, &pin);
        let pick = [p3(0.0, 3.0, 0.0)];
        let out = over_disc(at, r, |x| (tall - dip(size, x)).max(0.0));
        let want = vol(&plain) + (1.0 - PI / 4.0) * size * size * long + out;
        let what = format!("round {size}, pin {r} by {tall}");
        let got = fillet(&body, &pick, size).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
        let out = over_disc(at, r, |x| (tall - (size - x).max(0.0)).max(0.0));
        let want = vol(&plain) + 0.5 * size * size * long + out;
        let what = format!("chamfer {size}, pin {r} by {tall}");
        let got = chamfer(&body, &pick, size).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
    }
}

/// A rib stands out of a block's side, and a slot as high as the rib begins 1.5 beside it, less
/// than the round of the rib's foot is wide: the round leans on the slot's edge, its middle `up`
/// from the block's side.
#[test]
fn a_rib_s_foot_rounds_up_to_the_slot_beside_it() {
    let (tall, apart) = (7.0, 1.5);
    let whole = block([-18.0, -16.0, 0.0], [18.0, 0.0, 20.0]);
    let slot = block([3.0 + apart, -4.0, -2.0], [6.5 + apart, 1.0, tall]);
    let rib = block([-3.0, -1.0, 0.0], [3.0, 5.0, tall]);
    let body = union(&cut(&whole, &slot), &rib);
    for r in [1.9_f64, 2.4] {
        let side = r - apart;
        let up = (r * r - side * side).sqrt();
        let under = PI * r * r / 4.0 - (side * up + r * r * fmath::asin(side / r)) / 2.0;
        let want = vol(&body) + tall * (apart * up - under);
        let what = format!("round {r}");
        let got = fillet(&body, &[p3(3.0, 0.0, tall / 2.0)], r)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
    }
}

/// Two top edges of a block that meet at a corner. One round takes the whole top across, the
/// other leaves `hair` of it. At a depth under the top the section is a rectangle.
#[test]
fn two_rounds_that_leave_a_hair_of_the_top_meet_in_a_mitre() {
    let (a, b, c) = (9.0, 11.0, 13.0);
    let body = block([0.0; 3], [a, b, c]);
    for (along, across) in [(1e-3, 0.0), (1e-2, 0.0), (0.05, 0.0), (1e-3, 1e-3)] {
        let (r1, r2) = (b - along, a - across);
        // z = t * t keeps the rule smooth where the rounds start
        let part = |t: f64| 2.0 * t * (a - dip(r2, t * t)) * (b - dip(r1, t * t));
        let marks = [0.0, r2.sqrt(), r1.sqrt(), c.sqrt()];
        let want: f64 = marks.windows(2).map(|w| simpson(part, w[0], w[1])).sum();
        let what = format!("{along} and {across} left");
        let first = edges_at(&body, &[p3(a * 0.9, 0.0, c)]);
        let second = edges_at(&body, &[p3(0.0, b * 0.9, c)]);
        let got = blend(&body, &[round_ask(first, r1), round_ask(second, r2)])
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
        assert!(
            has_vertex(&got, p3(r2, r1, c), 1e-4),
            "{what}: the corner on the top"
        );
    }
}

/// A rib on a plate with a hole through it that the rounds of its two feet cut into. Both in one
/// call is refused today; one after the other is right.
#[test]
fn a_hole_through_a_rib_stays_open_under_the_rounds_of_its_feet() {
    let long = 30.0;
    for (thick, up, hole, r) in [(6.0, 2.5, 1.0, 4.0), (8.0, 2.0, 1.0, 1.5)] {
        let plate = block([-20.0, 0.0, -6.0], [20.0, long, 0.0]);
        let rib = block([-thick / 2.0, 0.0, -1.0], [thick / 2.0, long, 12.0]);
        let through = cylinder([-10.0, long / 2.0, up], [1.0, 0.0, 0.0], hole, 20.0);
        let body = cut(&union(&plate, &rib), &through);
        let open = over_disc(up, hole, |z| dip(r, z));
        let want = vol(&body) + 2.0 * ((1.0 - PI / 4.0) * r * r * long - open);
        let what = format!("rib {thick}, round {r}");
        let mut got = body;
        for side in [thick / 2.0, -thick / 2.0] {
            got =
                fillet(&got, &[p3(side, 3.0, 0.0)], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        }
        holds(&got, want, &what);
    }
}

/// A half shaft cut off on a slant: the arc and the straight edge of its end, chamfered in one
/// step, in two, and in two the other way round, are one part.
#[test]
fn a_slanted_half_shaft_s_end_chamfers_in_one_step_as_in_two() {
    let (r, lean) = (11.0, 30.0_f64.to_radians());
    let slope = fmath::tan(lean);
    let rod = cylinder([0.0, 0.0, -25.0], [0.0, 0.0, 1.0], r, 70.0);
    let half = cut(&rod, &block([-20.0, -20.0, -30.0], [20.0, 0.0, 50.0]));
    let normal = Vec3::new(0.0, -fmath::sin(lean), fmath::cos(lean));
    let along = Vec3::new(1.0, 0.0, 0.0);
    let corner = Point3::ORIGIN - along * 100.0 - normal.cross(along) * 100.0;
    let over = with_cx(|cx| scx_make::block(&frame(corner, normal, along), [mm(200.0); 3], cx));
    let body = cut(&half, &over.unwrap().body);
    let arc: Vec<Point3> = [0.3, PI / 2.0, 2.8]
        .iter()
        .map(|&t| {
            p3(
                r * fmath::cos(t),
                r * fmath::sin(t),
                r * fmath::sin(t) * slope,
            )
        })
        .collect();
    let line = [p3(0.4 * r, 0.0, 0.0)];
    for size in [0.8, 2.2] {
        let all: Vec<Point3> = arc.iter().chain(&line).copied().collect();
        let once = chamfer(&body, &all, size).unwrap();
        let want = vol(&once);
        holds(&once, want, "one step");
        assert!(want < vol(&body) - 1.0, "the chamfer takes some off");
        for (first, then) in [(&arc[..], &line[..]), (&line[..], &arc[..])] {
            let twice = chamfer(&chamfer(&body, first, size).unwrap(), then, size).unwrap();
            holds(&twice, want, &format!("two steps of {size}"));
        }
    }
}
