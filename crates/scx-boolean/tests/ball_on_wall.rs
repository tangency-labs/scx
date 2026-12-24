// Written for solidcorex. Apache-2.0.
//! PF4788: a cylinder of radius 50 less a ball centred on its wall, the ball a NURBS net. Its
//! poles then lie on the wall, and the cut leaves each pole along the net's collapsed side at the
//! corner of the uv box of the face it bounds. The cut came back right, and its Full check could
//! not decide the cylinder against the net.
//!
//! With the seam tangent to the wall the uncut cylinder still comes back: the rest of the row.

#![allow(missing_docs, clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

/// The cylinder's radius and height.
const WALL: f64 = 50.0;
const HIGH: f64 = 40.0;

/// The volume common to a ball of radius `r` and the cylinder it is centred on the wall of:
/// each level `z = r sin t` is the lens of circles of radii `q = r cos t` and [`WALL`] whose
/// centres are [`WALL`] apart, of closed area; the levels are summed by the trapezoid rule,
/// whose integrand is smooth and periodic in `t`.
fn common(r: f64) -> f64 {
    let steps = 4000;
    let sum: f64 = (1..steps)
        .map(|i| {
            let q = r * fmath::sin(PI * f64::from(i) / f64::from(steps));
            let a = fmath::acos(q / (2.0 * WALL));
            let b = fmath::acos(1.0 - q * q / (2.0 * WALL * WALL));
            let part = |rad: f64, half: f64| rad * rad * (half - fmath::sin(2.0 * half) / 2.0);
            q * (part(q, a) + part(WALL, b))
        })
        .sum();
    sum * PI / f64::from(steps)
}

/// The cylinder less the ball of radius `r` centred on its wall `at` round it, the ball's seam
/// `turn` from the outward direction: `Ok` with the result, or the refusal's text.
fn cut(r: f64, at: f64, turn: f64, net: bool, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let post = cylinder(
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(WALL),
        Length::from_mm(HIGH),
        &doc,
    )
    .unwrap()
    .body;
    let (out, side) = (
        Vec3::new(fmath::cos(at), fmath::sin(at), 0.0),
        Vec3::new(-fmath::sin(at), fmath::cos(at), 0.0),
    );
    let seam = out * fmath::cos(turn) + side * fmath::sin(turn);
    let centre = Point3::new(WALL * out.x, WALL * out.y, HIGH / 2.0);
    let mut ball = sphere(
        &Frame::new(centre, Vec3::Z, seam).unwrap(),
        Length::from_mm(r),
        &doc,
    )
    .unwrap()
    .body;
    if net {
        ball = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
    }
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&post, &ball, BooleanOp::Subtract, &mut cx)
        .map(|done| done.body)
        .map_err(|e| e.to_string())
}

/// What is wrong with `body` as the cylinder less the ball of radius `r`, if anything.
fn fault(body: &Brep, r: f64) -> Option<String> {
    let want = PI * WALL * WALL * HIGH - common(r);
    let volume = scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    if (volume - want).abs() > 1e-8 {
        return Some(format!("volume {volume}, want {want}"));
    }
    let (doc, settings, mut scratch, stop) = (
        Document::default(),
        Settings::new(),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    (!report.is_clean() || !report.undecided.is_empty())
        .then(|| format!("{report:?}").chars().take(600).collect())
}

/// Each cut `(r, at, turn, net, proofs)` ([`cut`]) has its closed volume and a clean Full check that
/// decides every pair.
fn all_right(cuts: &[(f64, f64, f64, bool, Proofs)]) {
    let mut failed = Vec::new();
    for &(r, at, turn, net, proofs) in cuts {
        let wrong = match cut(r, at, turn, net, proofs) {
            Ok(body) => fault(&body, r),
            Err(e) => Some(e),
        };
        if let Some(wrong) = wrong {
            failed.push(format!(
                "r {r} at {at} turn {turn} net {net} {proofs:?}: {wrong}"
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The seam well across the wall: the Full check asks the net all round its pole.
#[test]
fn a_net_ball_is_cut_with_its_seam_across_the_wall() {
    all_right(&[
        (6.0, 0.0, 0.3, true, Proofs::Prove),
        (6.0, 0.0, 0.3, true, Proofs::Sample),
    ]);
}

/// The seam a thousandth off tangent to the wall, a smaller ball.
#[test]
fn a_smaller_net_ball_is_cut_with_its_seam_near_tangent() {
    all_right(&[(0.5, 0.0, FRAC_PI_2 - 1e-3, true, Proofs::Prove)]);
}

#[test]
fn the_exact_ball_is_cut_with_its_seam_tangent_to_the_wall() {
    all_right(&[(6.0, 0.0, FRAC_PI_2, false, Proofs::Prove)]);
}
