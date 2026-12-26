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
use scx_brep::{Brep, Document, EdgeId};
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
    let want = 7880.0 + more - 20.0 * r * r * (1.0 - PI / 4.0) - inside(y, z, b, r);
    let what = format!("ball {b} at {y}, {z}, round {r}, {more} more");
    rounds_to(body, edge, r, want, &what);
}

/// `edge` of `body` rounds by `r` to the volume `want`, Full clean.
fn rounds_to(body: &Brep, edge: EdgeId, r: f64, want: f64, what: &str) {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let out = blend(body, &[ask], &mut PlainCx::new().cx(&doc));
    let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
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

/// The ball touches the side from inside, or stands past it by less than two runs of a cut's void
/// past its mouth: its walls close before the run does, or are a sliver there.
#[test]
fn a_lid_edge_is_rounded_over_a_ball_that_hardly_opens_in_its_side() {
    for past in [0.0, 1e-4, 6e-4, 7e-4, 1.5e-3] {
        rounds(0.08 - past, 9.2, 0.08, 1.0, Vec3::Z);
    }
}

/// A wall of its own stands nearer the side than the void is run out: 3e-4 off, under half a ball
/// and one that ends in the gap, and 9e-4, between one run and two, under balls that end past it.
/// The run takes nothing of it.
#[test]
fn a_wall_beside_the_pocket_is_not_cut() {
    let doc = Document::default();
    for (gap, y) in [
        (3e-4, 0.0),
        (3e-4, 0.08 - 2e-4),
        (9e-4, 0.08 - 1e-3),
        (9e-4, 0.08 - 1.2e-3),
    ] {
        let at = Frame::new(Point3::new(-10.0, -2.0 - gap, -10.0), Vec3::Z, Vec3::X).unwrap();
        let wall = made::block(&at, [20.0, 2.0, 20.0].map(Length::from_mm), &doc).unwrap();
        let body = pocketed(y, 9.2, 0.08, Vec3::Z);
        let mut cx = PlainCx::new();
        let both = boolean(&body, &wall.body, BooleanOp::Union, &mut cx.cx(&doc));
        rounded(&both.unwrap().body, [y, 9.2, 0.08, 1.0], 800.0);
    }
}

/// The area two discs share, of radii `a` and `b`, their centres `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    let part = |p: f64, q: f64| {
        let along = (d * d + p * p - q * q) / (2.0 * d);
        p * p * (along / p).acos() - along * (p * p - along * along).max(0.0).sqrt()
    };
    part(a, b) + part(b, a)
}

/// A shaft of radius 10, a small ball in its wall under the end that is rounded by 1, and a block
/// off the wall there: between one run of the void (6.4e-4) and two, clear of the box of the ball's
/// run or within it, 1.5e-5 off the ball. The ball is run out whole and nothing of the block goes.
#[test]
fn a_block_between_one_run_and_two_off_a_shaft_is_not_cut() {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let bar = |r: f64| made::cylinder(&at(0.0, 0.0, -10.0), mm(r), mm(20.0), &doc).unwrap();
    let put = |a: &Brep, b: &Brep, op| {
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let (b, z) = (0.08, 9.2);
    for (past, gap) in [(1e-4, 9e-4), (8e-4, 9e-4), (8e-4, 8.15e-4)] {
        let corner = Frame::new(Point3::new(-0.5, 10.0 + gap, 8.5), Vec3::Z, Vec3::X).unwrap();
        let beside = made::block(&corner, [mm(1.0), mm(1.0), mm(1.2)], &doc).unwrap();
        let y = 10.0 - b + past;
        let ball = made::sphere(&at(0.0, y, z), mm(b), &doc).unwrap();
        let shaft = put(&bar(10.0).body, &ball.body, BooleanOp::Subtract);
        let area = |t: f64| {
            let over = (z + b * t.sin() - 9.0).max(0.0);
            lens(9.0 + (1.0 - over * over).sqrt(), b * t.cos(), y) * b * t.cos()
        };
        let step = PI / 4000.0;
        let gone: f64 = (0..4000)
            .map(|i| area(-PI / 2.0 + (f64::from(i) + 0.5) * step) * step)
            .sum();
        let want = PI * (1900.0 + 81.0 + 4.5 * PI + 2.0 / 3.0) - gone;
        for (body, more) in [
            (put(&shaft, &beside.body, BooleanOp::Union), 1.2),
            (shaft, 0.0),
        ] {
            let rim = body.edges().find(|e| {
                let p = e.start().point();
                (p.z - 10.0).abs() < 1e-9 && (p.x.hypot(p.y) - 10.0).abs() < 1e-9
            });
            let what = format!("ball {past} past the shaft, {more} more {gap} off");
            let before = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(before.is_clean(), "before, {what}: {before:?}");
            rounds_to(&body, rim.unwrap().id(), 1.0, want + more, &what);
        }
    }
}
