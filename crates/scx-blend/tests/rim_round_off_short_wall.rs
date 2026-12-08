// Written for solidcorex. Apache-2.0.
//! Row PF2306 (found for PF1972): a boss of radius 6 and height `h` overhangs a 60 x 60 x 10
//! plate's corner, its axis at (-31, -28), 1 outside the plate's side `x = -30` and 2 inside
//! its side `y = -30`. The boss's underside rim, where the boss hangs past the plate, is a
//! convex arc the long way round; it ends at the two vertices where the boss stands on the
//! plate's top, each a vertex of four edges (the rim, the boss's foot on the top, the plate's
//! top rim and the underside's edge on the plate's side). A round of radius `r > h` rolls off
//! the boss's short wall: the pin keeps the round's section (the torus) and trims it by the
//! boss's top, and ends it on the plate's sides `x = -30` and `y = -30`, each continued up
//! through the boss.
//!
//! Truth: what is taken away is the round's corner section turned about the axis wherever the
//! boss hangs past the plate, `rho` from the ball's foot `6 - r` to the wall, height
//! `min(h, r - sqrt(r^2 - (rho - 6 + r)^2))`, times `rho` times the angle of the circle of
//! radius `rho` about the axis off the plate's quadrant, `2 pi - acos(1 / rho) - asin(2 /
//! rho)`, by Gauss-Legendre over panels split where the section's top reaches `h`. The pin's
//! answers (12.005042850200 and 44.963321131057 taken away, 11 faces) agree with it to 2e-12.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate with the boss of height `h` over its corner.
fn boss_over_the_corner(h: f64) -> Brep {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-30.0, -30.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&corner, [mm(60.0), mm(60.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let frame = Frame::new(Point3::new(-31.0, -28.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let boss = made::cylinder(&frame, mm(6.0), mm(h), &doc).unwrap().body;
    with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The boss's underside rim: the edge at `z = 0` whose middle lies on the circle of radius 6
/// about the axis, off the plate.
fn rim(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                q.z.abs() <= 1e-9
                    && (fmath::hypot(q.x + 31.0, q.y + 28.0) - 6.0).abs() <= 1e-9
                    && (q.x < -30.0 || q.y < -30.0)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "one rim edge");
    found[0]
}

/// What the round of radius `r` takes away from the boss of height `h` (module docs).
fn taken_away(h: f64, r: f64) -> f64 {
    const X: [f64; 5] = [
        -0.906_179_845_938_664,
        -0.538_469_310_105_683_1,
        0.0,
        0.538_469_310_105_683_1,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.236_926_885_056_189_1,
        0.478_628_670_499_366_5,
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let off = |rho: f64| 2.0 * PI - fmath::acos(1.0 / rho) - fmath::asin(2.0 / rho);
    let f = |d: f64| {
        let rho = 6.0 - r + d;
        rho * off(rho) * h.min(r - (r * r - d * d).sqrt())
    };
    // the section's top reaches `h` at `d`, past which the height is `h`
    let top = (r * r - (r - h) * (r - h)).sqrt();
    let mut sum = 0.0;
    for (a, b) in [(0.0, top), (top, r)] {
        let panels = 400;
        let step = (b - a) / f64::from(panels);
        for p in 0..panels {
            let m = a + (f64::from(p) + 0.5) * step;
            for (x, w) in X.iter().zip(W) {
                sum += w * f(m + 0.5 * step * x) * 0.5 * step;
            }
        }
    }
    sum
}

/// The pin's answers agree with the quadrature.
#[test]
fn the_pin_s_answers_for_what_the_rim_round_takes_away_hold() {
    for (h, r, pin) in [
        (1.0, 1.5, 12.005_042_850_200),
        (2.0, 3.0, 44.963_321_131_057),
    ] {
        let q = taken_away(h, r);
        assert!(
            (q - pin).abs() < 1e-9,
            "h {h} r {r}: {q} vs the pin's {pin}"
        );
    }
}

/// PF2306: the overhanging boss's rim round past its short wall builds, trimmed by the boss's
/// top and ended on the plate's sides, as the pin builds it, its volume the quadrature's and
/// its Full check clean. 10 faces: the pin's 11 are the same faces with the boss's wall over
/// the plate split in two at the cylinder's seam (at `(-25, -28)`), which scx's wall has not.
#[test]
fn a_rim_round_off_a_short_wall_over_a_plate_corner_builds() {
    let mut failed = Vec::new();
    for (h, r) in [(1.0, 1.5), (2.0, 3.0)] {
        let b = boss_over_the_corner(h);
        let want = vol(&b) - taken_away(h, r);
        let ask = BlendAsk {
            edges: vec![rim(&b)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = match with_cx(|cx| blend(&b, &[ask], cx)) {
            Ok(d) => d.done.body,
            Err(e) => {
                failed.push(format!("h {h} r {r}: {e:?}"));
                continue;
            }
        };
        let found = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().list);
        let v = vol(&got);
        let faces = got.faces().count();
        if !found.is_empty() || (v - want).abs() >= 1e-8 * want || faces != 10 {
            failed.push(format!(
                "h {h} r {r}: {} findings, {faces} faces, {v} vs {want}",
                found.len()
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
