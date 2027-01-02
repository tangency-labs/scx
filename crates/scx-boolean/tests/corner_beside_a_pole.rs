// Written for solidcorex. Apache-2.0.
//! A cut that passes a ball's pole farther off than the resolution and within three times it, with a
//! corner beside the pole.
//!
//! Beside a pole a hair's way is a large turn. The ball's seam and the other body's own edge meet
//! the cut within the resolution of each other and are one corner, whose uses end at angles far
//! apart round the pole: the loop was refused as going round the pole there
//! (`pcurve_pole_needs_edge`). And an edge that leaves such a corner and goes by the pole turns
//! along its first hair: the check read a dog-leg, and the result did not close.

#![allow(missing_docs, clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere};

/// The ball's radius in every case.
const BALL: f64 = 5.0;

/// A ball about `centre` with its axis along z and its seam `turn` from x.
fn ball(centre: Point3, turn: f64) -> Brep {
    let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let at = Frame::new(centre, Vec3::Z, seam).unwrap();
    sphere(&at, Length::from_mm(BALL), &Document::default())
        .unwrap()
        .body
}

/// What is wrong with `body` less `ball`, whose volume is `want` to `within`; nothing where it is
/// right and checks clean.
fn wrong(body: &Brep, ball: &Brep, want: f64, within: f64, proofs: Proofs) -> Option<String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = match boolean(body, ball, BooleanOp::Subtract, &mut cx) {
        Ok(done) => done.body,
        Err(e) => return Some(e.to_string()),
    };
    let report = check(&done, &mut cx, Scope::Full).unwrap();
    if !report.is_clean() || !report.undecided.is_empty() {
        return Some(format!("{:?} {:?}", report.list, report.undecided));
    }
    let volume = scx_mass::volume(
        &done,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    ((volume - want).abs() > within).then(|| format!("volume {volume}, want {want}"))
}

/// The volume common to the ball and a cylinder of radius `wall`, the ball's centre `off` outside
/// its wall (inside it where negative): each level is the lens of two circles, of closed
/// area, and the levels are summed by the trapezoid rule over the angle from the ball's pole.
fn common(wall: f64, off: f64) -> f64 {
    let (steps, far) = (4000, wall + off);
    let sum: f64 = (1..steps)
        .map(|i| {
            let q = BALL * fmath::sin(PI * f64::from(i) / f64::from(steps));
            // `far^2 - wall^2`, without the squares' rounding
            let apart = off * (far + wall);
            let a = fmath::acos(((q * q + apart) / (2.0 * far * q)).clamp(-1.0, 1.0));
            let b = fmath::acos((1.0 - (q * q - off * off) / (2.0 * far * wall)).min(1.0));
            let part = |r: f64, half: f64| r * r * (half - fmath::sin(2.0 * half) / 2.0);
            q * (part(q, a) + part(wall, b))
        })
        .sum();
    sum * PI / f64::from(steps)
}

/// A cylinder of 50 less a ball centred a hair off its wall, where the cylinder's own seam is. The
/// distances below and above the ones that were refused are held to the same answer.
#[test]
fn a_ball_a_hair_off_a_cylinders_seam_is_cut_out_of_it_at_every_turn_of_its_own() {
    let (wall, high) = (50.0, 40.0);
    let foot = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let [r, h] = [wall, high].map(Length::from_mm);
    let post = cylinder(&foot, r, h, &Document::default()).unwrap().body;
    let mut bad = Vec::new();
    let hairs: [(Proofs, &[f64]); 2] = [
        (Proofs::Sample, &[-5e-5, -1.5e-5, 1.5e-5]),
        (Proofs::Prove, &[-1.5e-5]),
    ];
    for (proofs, offs) in hairs {
        for turn in [0.3, 1.0, -2.5] {
            for &off in offs {
                let ball = ball(Point3::new(wall + off, 0.0, high / 2.0), turn);
                let want = PI * wall * wall * high - common(wall, off);
                if let Some(why) = wrong(&post, &ball, want, 1e-8, proofs) {
                    bad.push(format!("{proofs:?}, seam {turn}, {off:e} off: {why}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A cube of 20 turned by the resolution about a level axis through its middle, less a ball about
/// the middle of its upright edge: the edge passes the ball's poles 5e-5 off, and with the second and
/// third axis a side of the cube passes them within 2e-5 (#1177). The turn takes as much from the
/// quarter ball above the middle as it adds below, so the volume is the square cube's to the turn's
/// square.
#[test]
fn a_ball_on_the_edge_of_a_turned_cube_is_cut_out_of_it_at_every_turn_of_its_seam() {
    let a = 1e-5;
    let want = 8000.0 - PI * BALL * BALL * BALL / 3.0;
    let mut bad = Vec::new();
    for (axis, seams) in [
        (4.0689, [2.3, 2.45, 2.65, 5.45, 5.8]),
        (1.8, [0.7, 1.1, 2.0, 2.3, 5.45]),
        (3.0, [0.7, 1.1, 2.0, 2.3, 5.45]),
    ] {
        let k = Vec3::new(fmath::cos(axis), fmath::sin(axis), 0.0);
        let (sin, cos) = fmath::sin_cos(a);
        let turned = |v: Vec3| v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos));
        let low = Point3::ORIGIN + turned(Vec3::new(-10.0, -10.0, -10.0));
        let at = Frame::new(low, turned(Vec3::Z), turned(Vec3::X)).unwrap();
        let cube = block(&at, [Length::from_mm(20.0); 3], &Document::default())
            .unwrap()
            .body;
        for seam in seams {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let ball = ball(Point3::new(10.0, 10.0, 0.0), seam);
                if let Some(why) = wrong(&cube, &ball, want, 1e-7, proofs) {
                    bad.push(format!("{proofs:?}, axis {axis}, seam {seam}: {why}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A cone of radius 5 and height 10 cut by a block whose upright edge, at `(x, y)`, passes its tip a
/// hair off. The block takes a quarter of it, less a strip of half the cone's upright section (25
/// square mm) along each side; the strips' crossing is under 1e-8.
#[test]
fn a_cone_is_cut_by_an_edge_a_hair_off_its_tip_clean_or_not_at_all() {
    let mm = Length::from_mm;
    let whole = PI * 250.0 / 3.0;
    let mut bad = Vec::new();
    for (seam, x, y, builds) in [
        (1.9, 2e-5, 6e-6, true),
        (1.226, 1.5e-5, 4.5e-6, true),
        (0.3, -1e-5, 1.5e-5, true),
        // two places near the tip are one corner here, and the next corner stands within its reach
        (0.6131, 1.1e-5, 1.65e-5, false),
        (0.6131, 2.5e-5, 7.5e-6, false),
    ] {
        let dir = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
        let foot = Frame::new(Point3::ORIGIN, Vec3::Z, dir).unwrap();
        let cone = cone(&foot, [mm(5.0), mm(0.0)], mm(10.0), &Document::default())
            .unwrap()
            .body;
        let low = Frame::new(Point3::new(x, y, -5.0), Vec3::Z, Vec3::X).unwrap();
        let block = block(&low, [mm(20.0), mm(40.0), mm(20.0)], &Document::default())
            .unwrap()
            .body;
        let want = whole * 0.75 + 25.0 * (x + y);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let why = wrong(&cone, &block, want, 1e-7, proofs);
            let named = |w: &String| w.contains("pcurve_pole_needs_edge");
            if why.as_ref().is_some_and(|w| builds || !named(w)) {
                bad.push(format!("{proofs:?}, seam {seam}, {x:e} {y:e}: {why:?}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
