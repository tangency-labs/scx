// Written for solidcorex. Apache-2.0.
//! A ball centred on a block's top, its axis tilted a hair off that plane, so the circle they
//! meet in passes both poles a hair off (PF8419).
//!
//! The block is `[-2.5, 2.5]^2 x [-5, 0]`, the ball has radius 0.975 about the origin and its
//! axis is `(cos t, 0, sin t)`. Half the ball is in the block whatever the tilt and the seam, so
//! the volumes are `125 -+ 2 pi r^3 / 3`. The circle passes a pole `r sin t` off. Where that is
//! within the resolution's zone and the seam crosses the circle farther off, within the reach of
//! the circle's point nearest the pole, stage 4 made two points `1e-5` apart with no edge between:
//! the circle was left open there, dropped from both faces, and the block came back uncut.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 0.975;

fn slab() -> Brep {
    let low = Frame::new(Point3::new(-2.5, -2.5, -5.0), Vec3::Z, Vec3::X).unwrap();
    block(&low, [Length::from_mm(5.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The ball with its axis `tilt` off the plane and its seam `turn` about it from Y.
fn ball(tilt: f64, turn: f64) -> Brep {
    let axis = Vec3::new(fmath::cos(tilt), 0.0, fmath::sin(tilt));
    let seam = Vec3::Y * fmath::cos(turn) + axis.cross(Vec3::Y) * fmath::sin(turn);
    let at = Frame::new(Point3::ORIGIN, axis, seam).unwrap();
    sphere(&at, Length::from_mm(R), &Document::default())
        .unwrap()
        .body
}

/// What the operation gives: `Ok` for a clean body of the right volume and faces.
fn answer(slab: &Brep, ball: &Brep, op: BooleanOp, proofs: Proofs) -> Result<(), String> {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(slab, ball, op, &mut cx)
        .map_err(|e| format!("refused {}", e.name()))?
        .body;
    let half = 2.0 * PI * R * R * R / 3.0;
    let want = if op == BooleanOp::Union {
        125.0 + half
    } else {
        125.0 - half
    };
    let got = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("volume {e}"))?
    .value;
    let faces = body.faces().count();
    let seen = check(&body, &mut cx, Scope::Full).map_err(|e| format!("check {e}"))?;
    let off = got - want;
    if !off.is_finite() || off.abs() > 1e-6 {
        Err(format!(
            "WRONG volume off {off:e}, {faces} faces, clean {}",
            seen.list.is_empty()
        ))
    } else if !seen.list.is_empty() {
        Err(format!(
            "finding, volume off {off:e}, {:?}",
            seen.list.first()
        ))
    } else if !seen.undecided.is_empty() {
        Err(format!("undecided {:?}", seen.undecided.first()))
    } else {
        Ok(())
    }
}

/// Seams whose crossing stands beside the circle's point nearest the pole (1.1 and 2.0 at 2e-5
/// gave the block whole), and ones a little nearer and farther, which were refused.
#[test]
fn a_ball_whose_seam_crosses_beside_its_pole_still_cuts() {
    let slab = slab();
    let mut wrong = Vec::new();
    for (tilt, turn) in [
        (2e-5, 1.1),
        (2e-5, 2.0),
        (2e-5, 0.4),
        (2.05e-5, 4.4),
        (1.5e-5, 0.8),
    ] {
        let ball = ball(tilt, turn);
        for op in [BooleanOp::Subtract, BooleanOp::Union] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                if let Err(e) = answer(&slab, &ball, op, proofs) {
                    wrong.push(format!(
                        "tilt {tilt:e}, seam {turn}, {op:?}, {proofs:?}: {e}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
