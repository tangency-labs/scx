// Written for solidcorex. Apache-2.0.
//! A lid edge rounded over a small ball pocket in the side below it (row PF9820).
//!
//! The block is x -10..10, y 0..19.7, z -10..10, its edge at y 0, z 10 rounded by r after the ball
//! is taken out. The volume is the rounded block's less the part of the ball inside it, summed
//! over the height from the closed area of each disc's segment past the side or the round.
#![allow(
    clippy::disallowed_methods, // the closed form; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The volume of the ball of radius `b` about (0, `y`, `z`) inside the block rounded by `r`.
fn inside(y: f64, z: f64, b: f64, r: f64) -> f64 {
    let area = |t: f64| {
        let (over, disc) = (z + b * t.sin() - (10.0 - r), b * t.cos());
        let sheet = if over > 0.0 {
            r - (r * r - over * over).max(0.0).sqrt()
        } else {
            0.0
        };
        let d = sheet - y;
        let gone = if d <= -disc {
            0.0
        } else if d >= disc {
            PI * disc * disc
        } else {
            disc * disc * (PI - (d / disc).acos()) + d * (disc * disc - d * d).sqrt()
        };
        (PI * disc * disc - gone) * b * t.cos()
    };
    let n = 4000;
    let step = PI / f64::from(n);
    (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else {
                2.0 + 2.0 * f64::from(i % 2)
            };
            w * area(-PI / 2.0 + f64::from(i) * step) * step / 3.0
        })
        .sum()
}

/// The block less the ball of radius `b` about (0, `y`, `z`), its poles along `up`.
fn pocketed(y: f64, z: f64, b: f64, up: Vec3) -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64, up: Vec3, along: Vec3| {
        Frame::new(Point3::new(x, y, z), up, along).unwrap()
    };
    let size = [20.0, 19.7, 20.0].map(Length::from_mm);
    let block = made::block(&at(-10.0, 0.0, -10.0, Vec3::Z, Vec3::X), size, &doc).unwrap();
    let along = if up == Vec3::X { Vec3::Y } else { Vec3::X };
    let ball = made::sphere(&at(0.0, y, z, up, along), Length::from_mm(b), &doc).unwrap();
    let mut cx = PlainCx::new();
    let cut = boolean(
        &block.body,
        &ball.body,
        BooleanOp::Subtract,
        &mut cx.cx(&doc),
    );
    cut.unwrap().body
}

fn rounds(y: f64, z: f64, b: f64, r: f64, up: Vec3) {
    rounded(&pocketed(y, z, b, up), [y, z, b, r], 0.0);
}

/// `body`, the block less that ball and with `more` of its own, rounds to its volume, Full clean.
fn rounded(body: &Brep, [y, z, b, r]: [f64; 4], more: f64) {
    let edge = body
        .edges()
        .find(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| p.y.abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let what = format!("ball {b} at {y}, {z}, round {r}, {more} more");
    let out = blend(body, &[ask], &mut PlainCx::new().cx(&doc));
    let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
    let want = 7880.0 + more - 20.0 * r * r * (1.0 - PI / 4.0) - inside(y, z, b, r);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let tight = RelAccuracy::new(1e-10).unwrap();
    let v = scx_mass::volume(&out, tight, &mut scratch, &mut budget, &Stop::new()).unwrap();
    assert!(
        (v.value - want).abs() < 1e-6,
        "{what}: {} for {want}",
        v.value
    );
    let found = check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// The side runs through the ball's centre: the pocket's rim is a great circle.
#[test]
fn a_lid_edge_is_rounded_over_half_a_ball_in_its_side() {
    for up in [Vec3::X, Vec3::Y, Vec3::Z] {
        for (z, b, r) in [(9.2, 0.08, 1.0), (9.1, 0.08, 1.2), (9.3, 0.3, 1.0)] {
            rounds(0.0, z, b, r, up);
        }
    }
}
