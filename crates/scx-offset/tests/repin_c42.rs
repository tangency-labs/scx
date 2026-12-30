// Written for solidcorex. Apache-2.0.
//! Shapes of the pin's repin-c42 range (ad0b97bd24), held to their closed forms: solidcore #39009
//! (a round top moved up), #42245 (a shell of a block with a hole near its side) and #40196 (a
//! pin whose side is split by a ring). This kernel built them before the pin moved: tests alone.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Subtract, Union};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Span, Turn, block, extrude, revolve, sphere};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::repin_c34::{frame, holds, mm, op, region, rod, up};

/// A slab 14 wide between flat walls, its top a half round of 7 that runs smoothly into them. The
/// top moved out by `d` is a round of `7 + d` about the same line, and the walls go up to it.
#[test]
fn a_round_top_moved_up_keeps_its_flat_walls_however_far_it_goes() {
    let (half, tall, long) = (7.0, 11.0, 16.0);
    let p = Point2::new;
    let doc = Document::default();
    let section = Region::new(
        vec![
            Segment::line(p(-half, 0.0), p(half, 0.0)),
            Segment::line(p(half, 0.0), p(half, tall)),
            Segment::arc(p(0.0, tall), p(half, tall), p(-half, tall), Sense::Forward),
            Segment::line(p(-half, tall), p(-half, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let span = Span::new(mm(0.0), mm(long));
    let slab = extrude(&section, &up([0.0; 3]), span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let top = slab
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for d in [0.5, 6.0, 25.0, 60.0] {
        let r: f64 = half + d;
        let cap = r * r * fmath::asin(half / r) + half * (r * r - half * half).sqrt();
        let moved = offset_faces(
            &slab,
            &[(top, mm(d))],
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let want = (2.0 * half * tall + cap) * long;
        holds(&format!("moved {d}"), &moved, 6, want, 1e-9 * want);
    }
}

/// A block 30 x 24 x 18 with a hole of radius 4 through it, whose far side lies 2 less `past` from
/// the block's. Shelled 2 thick and closed, the wall round the hole just reaches the block's side.
#[test]
fn a_block_with_a_hole_one_wall_from_its_side_shells_at_any_size() {
    let doc = Document::default();
    for (z, x) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0.6, 0.0, 0.8], [0.8, 0.0, -0.6]),
    ] {
        for size in [1.0, 800.0] {
            for past in [2e-5, 1e-3, 0.3, -0.5] {
                let on = |u: f64, w: f64| [u * x[0] + w * z[0], 12.0 * size, u * x[2] + w * z[2]];
                let sides = [30.0, 24.0, 18.0].map(|s| mm(s * size));
                let body = block(&frame([0.0; 3], z, x), sides, &mut PlainCx::new().cx(&doc))
                    .unwrap()
                    .body;
                let at = frame(on((6.0 - past) * size, -size), z, x);
                let body = op(&body, &rod(&at, 4.0 * size, 20.0 * size), Subtract);
                let made = shell(
                    &body,
                    &[],
                    mm(-2.0 * size),
                    Join::Extend,
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap()
                .body;
                // the hollow is 26 x 20 x 14 less the disc of 6 beyond its side, `to` off the axis
                let to = 4.0 - past;
                let bite = 36.0 * (PI - fmath::acos(to / 6.0)) + to * (36.0 - to * to).sqrt();
                let solid = (30.0 * 24.0 - 16.0 * PI) * 18.0;
                let want = (solid - (26.0 * 20.0 - bite) * 14.0) * size * size * size;
                // seven faces outside; inside, the disc parts the hollow's side and its seam its own
                let name = format!("size {size}, past {past}, axis {z:?}");
                holds(&name, &made, 16, want, 1e-9 * want);
            }
        }
    }
}

/// The rod of radius 8 and 28 long about the z axis, its side in two faces that meet in a ring.
fn parted_rod(doc: Document) -> Brep {
    let section = region(&[
        [0.0, -14.0],
        [8.0, -14.0],
        [8.0, 0.0],
        [8.0, 14.0],
        [0.0, 14.0],
    ]);
    let stands = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    revolve(&section, &stands, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A ball in the middle of the rod stands `out` out of its side, all round the ring. What is
/// outside the rod is the ball less a hole through it: `4/3 pi h^3`, `h` half the hole's length.
#[test]
fn a_ball_a_hair_wider_than_a_rod_with_a_parted_side_joins_it() {
    let doc = Document::default();
    let rod = parted_rod(doc);
    let rod_volume = 64.0 * PI * 28.0;
    holds("the rod", &rod, 4, rod_volume, 1e-8);
    for out in [1.3e-5, 2.2e-5, 5e-4, 0.05] {
        let r: f64 = 8.0 + out;
        let ball = sphere(&up([0.0; 3]), mm(r), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let h = (out * (16.0 + out)).sqrt();
        let want = rod_volume + 4.0 / 3.0 * PI * h * h * h;
        // two ends, two parts of the side, the ball's band
        let name = format!("{out:e} out");
        holds(&name, &op(&rod, &ball, Union), 5, want, 1e-6);
        // the rod's two ends stay, each with a half ball in it
        let want = rod_volume - 4.0 / 3.0 * PI * (r * r * r - h * h * h);
        holds(&name, &op(&rod, &ball, Subtract), 6, want, 1e-6);
    }
}
