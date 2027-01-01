// Written for solidcorex. Apache-2.0.
//! Blends of the pin's repin-c46 range (b30d8bc706), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #37487: the rim of a narrow strip chamfered under a boss that stands on it.
//! - #44951: an inside corner filled over a post lower than the filling.
//! - #36859: an inside corner whose edge ends between two sloped end faces.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::sc::b3::{block, chamfer, cut, cylinder, frame, mm, p3, union, vol, with_cx};
use crate::sc_repin_c41_blends::holds;

/// What `t - from` adds up to over the part of a disc of radius `r` where `t`, the distance from
/// its middle to one side, is over `from`.
fn past(r: f64, from: f64) -> f64 {
    let half = (r * r - from * from).sqrt();
    2.0 / 3.0 * half * half * half - from * (r * r * fmath::acos(from / r) - from * half)
}

/// A strip 44 by 7 and 8 high with a boss 5 high on it. Its two long edges and one end are
/// chamfered by more than the strip leaves beside the boss: the boss goes down to the chamfers.
#[test]
fn a_strip_chamfered_under_its_boss_keeps_the_boss() {
    let (long, wide, tall, rise) = (44.0_f64, 7.0_f64, 8.0, 5.0);
    let half = 0.5 * wide;
    for r in [1.5_f64, 2.5] {
        let strip = block([0.0, -half, 0.0], [long, half, tall]);
        let boss = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], r, tall + rise);
        let body = union(&strip, &boss);
        for c in [2.0, 2.8] {
            // the strip's section at a depth u under the top is (long - c + u) by (wide - 2c + 2u)
            let top = long * wide * c - (2.0 * long + wide) * c * c / 2.0 + 2.0 * c * c * c / 3.0;
            let under = if half - c < r {
                2.0 * past(r, half - c)
            } else {
                0.0
            };
            let want = long * wide * (tall - c) + top + PI * r * r * rise + under;
            let picks = [
                p3(1.0, half, tall),
                p3(1.0, -half, tall),
                p3(long, 0.0, tall),
            ];
            let what = format!("boss {r}, chamfer {c}");
            let got = chamfer(&body, &picks, c).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, want, &what);
        }
    }
}

/// A floor and a wall with a post on the floor, and the corner between them filled by a chamfer
/// that passes over a part of the post: the rest of the post stands out of the slope.
#[test]
fn a_filled_corner_keeps_the_part_of_a_post_that_stands_out() {
    let long = 34.0;
    for (size, at, r, tall) in [(10.0, 4.0, 3.0_f64, 4.0), (12.0, 6.0, 4.0, 3.0)] {
        let floor = block([-5.0, 0.0, -5.0], [40.0, long, 0.0]);
        let wall = block([-5.0, 0.0, -5.0], [0.0, long, 25.0]);
        let post = cylinder([at, 15.0, -2.0], [0.0, 0.0, 1.0], r, tall + 2.0);
        let body = union(&union(&floor, &wall), &post);
        let plain = 45.0 * long * 5.0 + 5.0 * long * 25.0 + PI * r * r * tall;
        // the slope falls below the post's top from `size - tall` off the wall on
        let inside = PI * r * r * tall - past(r, size - tall - at);
        let want = plain + 0.5 * size * size * long - inside;
        let what = format!("chamfer {size}, post {r}");
        let got =
            chamfer(&body, &[p3(0.0, 1.0, 0.0)], size).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
    }
}

/// An L of two walls whose end is cut by two slopes of 45 degrees, one over each leg: the inside
/// edge ends where both slopes meet, and the chamfer's end lies on both.
#[test]
fn a_chamfer_ends_on_the_two_slopes_its_edge_ends_between() {
    let end = 30.0;
    let floor = block([-4.0, 0.0, -4.0], [20.0, 60.0, 0.0]);
    let wall = block([-4.0, 0.0, -4.0], [0.0, 60.0, 20.0]);
    let mut body = union(&floor, &wall);
    let side = 0.5_f64.sqrt();
    for lean in [Vec3::new(side, side, 0.0), Vec3::new(0.0, side, side)] {
        // the block over the plane through (0, end, 0) square to `lean`
        let along = Vec3::new(side, -side, 0.0);
        let along = if lean.z == 0.0 {
            along
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let corner = p3(0.0, end, 0.0) - along * 100.0 - lean.cross(along) * 100.0;
        let over = with_cx(|cx| {
            let size = [mm(200.0), mm(200.0), mm(200.0)];
            scx_make::block(&frame(corner, lean, along), size, cx)
        });
        body = cut(&body, &over.unwrap().body);
    }
    let plain = vol(&body);
    for c in [1.0, 3.0] {
        // over the triangle x + z < c the end is at 30 - max(x, z), and max(x, z) adds up to c^3 / 4
        let want = plain + end * c * c / 2.0 - c * c * c / 4.0;
        let what = format!("chamfer {c}");
        let got =
            chamfer(&body, &[p3(0.0, 2.0, 0.0)], c).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        holds(&got, want, &what);
    }
}
