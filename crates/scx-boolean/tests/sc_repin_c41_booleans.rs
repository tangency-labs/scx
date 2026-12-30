// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c41 range (42939542c5), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #40304: a ring that just clears the inside of a ball.
//! - #41159: large cones cut by a leaning flat, 3 m to 60 m wide.
//! - #40617: a wall whose rounded corner lies a hair off the side of the wall it stands on.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
use scx_brep::{Brep, Document};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_testkit::bodies::made;

use crate::sc::{clean, cuboid, frame, mm, p, prism, run, volume};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// `body` is `n` clean solids of the volume `want` in all, to `within` mm3.
#[track_caller]
pub(crate) fn holds(body: &Brep, n: usize, want: f64, within: f64, what: &str) {
    clean(body, n, what);
    let v = volume(body);
    assert!((v - want).abs() <= within, "{what}: {v}, want {want}");
}

/// The ring lies wholly inside the ball, `gap` from it along its outer circle: what they share is
/// the ring, and the ball without it has a hollow.
#[test]
fn a_ring_a_hair_inside_a_ball_is_what_they_share() {
    let doc = Document::default();
    let (major, minor) = (31.0, 8.0);
    let ring_volume = 2.0 * PI * PI * major * minor * minor;
    for gap in [1e-4, 1e-2, 0.3] {
        let r = major + minor + gap;
        let ball = made::sphere(&frame([0.0; 3], UP, [1.0, 0.0, 0.0]), mm(r), &doc)
            .unwrap()
            .body;
        for (z, x) in [(UP, [1.0, 0.0, 0.0]), ([0.6, 0.0, 0.8], [0.8, 0.0, -0.6])] {
            let ring = made::torus(&frame([0.0; 3], z, x), mm(major), mm(minor), &doc)
                .unwrap()
                .body;
            let what = format!("gap {gap}, axis {z:?}");
            holds(&run(&ball, &ring, Intersect), 1, ring_volume, 1e-5, &what);
            holds(&run(&ring, &ball, Intersect), 1, ring_volume, 1e-5, &what);
            let left = 4.0 / 3.0 * PI * r * r * r - ring_volume;
            holds(&run(&ball, &ring, Subtract), 1, left, 1e-4, &what);
        }
    }
}

/// A cone `1.3 r` high, cut by a flat through its axis at 0.45 of the height. The flat's section
/// is an ellipse. The piece under the tip is a third of that ellipse's area in plan times `d`, the
/// tip's height over the flat along the axis.
#[test]
fn a_leaning_flat_cuts_a_large_cone() {
    let doc = Document::default();
    for r in [3300.0, 17_000.0, 60_000.0] {
        let tall = 1.3 * r;
        let (at, slope) = (0.45 * tall, r / tall);
        let whole = PI * r * r * tall / 3.0;
        let cone = made::cone(
            &frame([0.0; 3], UP, [1.0, 0.0, 0.0]),
            [mm(r), mm(0.0)],
            mm(tall),
            &doc,
        )
        .unwrap()
        .body;
        for lean in [0.0_f64, 13.0] {
            let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
            let d = tall - at;
            let (far, near) = (
                slope * d / (1.0 - slope * s / c),
                slope * d / (1.0 + slope * s / c),
            );
            let (long, mid) = (0.5 * (far + near), 0.5 * (near - far));
            let half = slope * (d - s / c * mid);
            let wide = (half * half - mid * mid).sqrt();
            let tip = PI * long * wide * d / 3.0;
            // the flat z = at + tan(lean) x is the underside of a block
            let side = 4.0 * r;
            let from = [-0.5 * side * c, -0.5 * side, at - 0.5 * side * s];
            let block = made::block(
                &frame(from, [-s, 0.0, c], [c, 0.0, s]),
                [mm(side), mm(side), mm(3.0 * r)],
                &doc,
            )
            .unwrap()
            .body;
            let what = format!("radius {r}, lean {lean}");
            holds(&run(&cone, &block, Intersect), 1, tip, 1e-8 * whole, &what);
            holds(
                &run(&cone, &block, Subtract),
                1,
                whole - tip,
                1e-8 * whole,
                &what,
            );
        }
    }
}

/// A wall 50 long, 20 wide, its lower left corner rounded 4, stands on the side `y = 0` of a slab,
/// its own side `off` from that. Within the resolution they join; twice as far apart they stay two.
#[test]
fn a_wall_with_a_rounded_corner_a_hair_off_a_side_joins_it() {
    let (long, wide, tall, round) = (50.0, 20.0, 7.0, 4.0);
    let slab = cuboid([-30.0, -6.0, 0.0], [70.0, 0.0, tall]);
    let slab_volume = 100.0 * 6.0 * tall;
    for off in [-8e-6, -3e-6, 0.0, 3e-6, 8e-6, 3e-5] {
        let outline = vec![
            Segment::line(p(round, off), p(long, off)),
            Segment::line(p(long, off), p(long, wide)),
            Segment::line(p(long, wide), p(0.0, wide)),
            Segment::line(p(0.0, wide), p(0.0, off + round)),
            Segment::arc(
                p(round, off + round),
                p(0.0, off + round),
                p(round, off),
                Sense::Forward,
            ),
        ];
        let wall = prism(outline, vec![], &scx_num::frame::Frame::WORLD, 0.0, tall);
        let corner = (1.0 - 0.25 * PI) * round * round;
        let wall_volume = (long * (wide - off) - corner) * tall;
        let shared = (long - round) * (-off).max(0.0) * tall;
        let n = if off > 1e-5 { 2 } else { 1 };
        // what closing the hair or leaving it open may move
        let within = 2e-5 * long * tall;
        holds(
            &run(&slab, &wall, Union),
            n,
            slab_volume + wall_volume - shared,
            within,
            &format!("{off:e} off"),
        );
    }
}
