// Written for solidcorex. Apache-2.0.
//! A ball given as a net, cut by a plane at its own poles (row `PF7719`). At these radii the net's
//! poles are one point by rounding only, so a Boolean keeps the net where the face runs to a
//! pole (row `PF6664`). The Full check then met a net along its own `u` line, or in a corner at
//! the pole, and left the pair undecided.
//!
//! **Truth.** The ball of radius `r` about a point `h` under the block's top takes the cap
//! `pi (r + h)^2 (2 r - h) / 3` from it, half the ball where `h` is 0.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

const SIDE: f64 = 5.0;

/// The block `[0, 5]` high under `z = 0` less the net ball of radius `r` about `(0, 0, -h)`, whose
/// axis runs to a pole on the block's top and whose seam is turned `turn` about it: its volume
/// and its Full check are right, and the ball's face is still the net.
fn cut(r: f64, h: f64, turn: f64) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let low = Frame::new(Point3::new(-2.5, -2.5, -SIDE), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&low, [mm(SIDE); 3], &doc).unwrap().body;
    // The pole `r` along the axis from the centre is `h` up: on the top.
    let up = h / r;
    let axis = Vec3::new((1.0 - up * up).sqrt(), 0.0, up);
    let across = axis.cross(Vec3::Y);
    let seam = Vec3::Y * fmath::cos(turn) + across * fmath::sin(turn);
    let frame = Frame::new(Point3::new(0.0, 0.0, -h), axis, seam).unwrap();
    let ball = sphere(&frame, mm(r), &doc).unwrap().body;
    let ball = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;

    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let case = format!("r {r} h {h} turn {turn}");
    let body = boolean(&slab, &ball, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{case}: {e}"))
        .body;
    let nets = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    assert!(body.faces().any(nets), "{case}: the ball was read");
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.undecided.is_empty(),
        "{case}: {:?} {:?}",
        report.list,
        report.undecided
    );
    let volume = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = SIDE * SIDE * SIDE - PI * (r + h) * (r + h) * (2.0 * r - h) / 3.0;
    assert!((volume - want).abs() < 1e-8, "{case}: {volume} for {want}");
}

/// Through both poles: the cut is two of the net's own `u` lines, wherever its seam is.
#[test]
fn a_net_ball_is_halved_through_its_poles() {
    for turn in [0.0, 0.365, FRAC_PI_2, 2.0, PI] {
        cut(0.975, 0.0, turn);
    }
}

/// Through one pole, off the centre: the cut passes the pole across the net's lines.
/// These checked clean before the row too, by a trace: a guard on the closed form's answer.
#[test]
fn a_net_ball_is_cut_through_one_pole() {
    for (h, turn) in [(0.3, 0.365), (-0.3, 0.365), (0.3, 2.0)] {
        cut(0.975, h, turn);
    }
}
