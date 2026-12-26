// Written for solidcorex. Apache-2.0.
//! A ball and a block whose top runs through the ball by its centre and whose side stops a hair
//! short of where that section is widest (PF7804, beside the pin's #35118). The top's circle
//! crosses the block's edge at two places up to 0.08 apart, while the cap the side cuts off is
//! thinner than the resolution: the closed form makes no curve of it, so between the crossings
//! the edge itself bounds the ball. Left out, the circle stayed open there and every operation
//! was refused (`Defect(Seeds)`).
//!
//! **Truth.** The ball below the height `h` is `pi (2 r^3 / 3 + r^2 h - h^3 / 3)`. The cap past the
//! side, `pi d^2 (3 r - d) / 3` for a depth `d`, is under 1e-7 where it is thinner than the
//! resolution; half of it goes where `h` is 0.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 100.0;

/// Which side of the block is the near one: across the ball's seam, or a quarter turn on.
#[derive(Clone, Copy, Debug)]
enum By {
    Seam,
    Quarter,
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        budget,
        stop,
    )
    .unwrap()
    .value
}

/// The three operations in both orders of the two, each clean and of its volume.
fn every_operation(h: f64, s: f64, by: By, nets: bool) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let to = (R * R - h * h).sqrt() - s;
    let size = match by {
        By::Seam => [200.0 + to, 400.0],
        By::Quarter => [400.0, 200.0 + to],
    };
    let mut slab = block(
        &at(-200.0, -200.0, -200.0),
        [mm(size[0]), mm(size[1]), mm(200.0 + h)],
        &doc,
    )
    .unwrap()
    .body;
    let mut ball = sphere(&at(0.0, 0.0, 0.0), mm(R), &doc).unwrap().body;
    if nets {
        slab = scx_bodyq::nurbs_twin(&slab, &[]).unwrap().body;
        ball = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
    }
    let (block_v, ball_v) = (size[0] * size[1] * (200.0 + h), 4.0 * PI * R * R * R / 3.0);
    let d = (R - to).max(0.0);
    let cap = PI * d * d * (3.0 * R - d) / 3.0;
    let past = if h == 0.0 { 0.5 * cap } else { cap };
    let both = PI * (2.0 * R * R * R / 3.0 + R * R * h - h * h * h / 3.0) - past;
    for (a, b, op, want) in [
        (&slab, &ball, BooleanOp::Intersect, both),
        (&ball, &slab, BooleanOp::Intersect, both),
        (&slab, &ball, BooleanOp::Union, block_v + ball_v - both),
        (&ball, &slab, BooleanOp::Union, block_v + ball_v - both),
        (&slab, &ball, BooleanOp::Subtract, block_v - both),
        (&ball, &slab, BooleanOp::Subtract, ball_v - both),
    ] {
        let first = if core::ptr::eq(a, &raw const slab) {
            "block"
        } else {
            "ball"
        };
        let name = format!("h {h} s {s:e} {by:?} nets {nets} {op:?} {first} first");
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = boolean(a, b, op, &mut cx);
        // The ball less the block keeps the cap past the side, joined to the half that stays along
        // the block's edge. Under the resolution that edge reads as lying on the ball with a wall
        // beneath it, and no bound is known for a straight edge on a ball: refused by name in most
        // cases, never built wrong.
        let owed = first == "ball" && op == BooleanOp::Subtract && s > 0.0 && s < 1e-5;
        if owed
            && matches!(
                made,
                Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { .. }
                ))
            )
        {
            continue;
        }
        let body = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
        let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        assert!(report.list.is_empty(), "{name}: {:?}", report.list);
        assert!(nets || report.is_clean(), "{name}: {:?}", report.undecided);
        let got = volume(&body);
        // The cap may be kept or left out; the rest is the volumes' rounding.
        assert!(
            (got - want).abs() <= cap.min(1e-7) + 1e-7,
            "{name}: {got} for {want}"
        );
    }
}

#[test]
fn a_block_a_hair_short_of_a_balls_far_point_at_its_centre() {
    for s in [1e-9, 1e-7, 1e-6, 9e-6] {
        for by in [By::Seam, By::Quarter] {
            every_operation(0.0, s, by, false);
        }
    }
}

/// The side's touch point is off the block's edge, inside the side or above it.
#[test]
fn a_block_a_hair_short_of_a_ball_with_its_top_beside_the_centre() {
    for h in [1e-7, -1e-7, 1e-3, -1e-3] {
        for s in [1e-9, 1e-6, 9e-6] {
            for by in [By::Seam, By::Quarter] {
                every_operation(h, s, by, false);
            }
        }
    }
}

/// The side at the far point, past it, and short of it by more than the resolution.
#[test]
fn a_block_at_past_and_well_short_of_a_balls_far_point() {
    for s in [-1e-3, -1e-6, 0.0, 3e-5, 1e-3] {
        for by in [By::Seam, By::Quarter] {
            every_operation(0.0, s, by, false);
        }
    }
}

/// Both bodies as nets: the traced section ends at both crossings by itself.
#[test]
fn a_net_block_a_hair_short_of_a_net_balls_far_point() {
    for (s, by) in [(1e-9, By::Seam), (1e-6, By::Quarter), (9e-6, By::Seam)] {
        every_operation(0.0, s, by, true);
    }
}
