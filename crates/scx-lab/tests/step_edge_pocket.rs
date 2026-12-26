// Written for solidcorex. Apache-2.0.
//! `step_edge_pocket` (PF5115): a step's floor edge parted by a pocket, both spans rounded, to
//! the closed form on either side of the radius at which the round runs on past the pocket.

use core::f64::consts::PI;

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/step_edge_pocket.rhai");

/// The case's default pocket: radius, and how far its axis stands behind the step's wall.
const A: f64 = 1.3;
const D: f64 = 1.0;

/// The volume of the body rounded `r`: the stepped block less the pocket, and the round's fill
/// `(1 - pi/4) r^2` along the 20 mm edge less what stands in the pocket. At `u` from the wall
/// the fill is `r - sqrt(r^2 - (r - u)^2)` high; at `y` from its axis the pocket reaches
/// `sqrt(A^2 - y^2) - D` past the wall. The fill up to there is exact, `y` by Simpson's rule.
fn rounded(r: f64) -> f64 {
    let half = f64::sqrt(A * A - D * D);
    let past = A * A * fmath::acos(D / A) - D * half;
    let pocket = 10.0 * (PI * A * A - past) + 4.0 * past;
    let slice = |y: f64| {
        let w = (f64::sqrt((A * A - y * y).max(D * D)) - D).min(r);
        let s = (r - w) / r;
        r * w - 0.5 * r * r * (PI / 2.0 - fmath::asin(s) - s * f64::sqrt((1.0 - s * s).max(0.0)))
    };
    let n = 20_000;
    let step = half / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * slice(step * f64::from(i))
        })
        .sum();
    let in_pocket = 2.0 * sum * step / 3.0;
    20.0 * 20.0 * 12.0 - 12.0 * 20.0 * 6.0 - pocket + (1.0 - PI / 4.0) * r * r * 20.0 - in_pocket
}

#[test]
fn scx_builds_the_rounds_either_side_of_the_pocket_at_the_closed_form() {
    for r in [0.25, 0.6, 1.0, 2.0] {
        let at: Point = [("r".to_string(), Value::Num(r))].into_iter().collect();
        let case = load(CASE, &at).unwrap_or_default();
        let got = run(&case, &[Mode::Sample]);
        let m = got.modes.first();
        let want = rounded(r);
        assert!(
            m.is_some_and(|m| m.not_made.is_none()
                && m.unmet.is_empty()
                && m.outcome.rank >= 3
                && m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-6)),
            "r {r}: want {want}, {m:?}"
        );
    }
}

/// A hole that nicks the wall leaning over it, and a pin with two bores the fill covers (PF8696, PF8695):
/// what the blend adds, to the figures of the case's header. Each is the fill's section times its
/// length less the fill's height integrated over the circles (apart from the kernel, to 1e-9).
#[test]
fn a_foot_blend_leaves_a_hole_and_a_pin_s_bores_open() {
    let text = |s: &str| Value::Text(s.to_string());
    let n = Value::Num;
    let hole = [
        ("feature", text("hole")),
        ("a", n(0.5)),
        ("lean", n(50.0)),
        ("off", n(1.25)),
        ("high", n(1.0)),
        ("r", n(2.0)),
    ];
    let pin = [
        ("feature", text("bored pin")),
        ("a", n(0.6)),
        ("lean", n(110.0)),
        ("off", n(1.85)),
        ("high", n(0.05)),
        ("r", n(3.6)),
    ];
    for (values, blend, want) in [
        (hole, "chamfer", 29.705_299_622),
        (pin, "round", 23.110_894_278),
    ] {
        let volume = |blend: &str| {
            let at: Point = values
                .iter()
                .cloned()
                .chain([("blend", text(blend))])
                .map(|(k, v)| (k.to_string(), v))
                .collect();
            let case = load(CASE, &at).unwrap_or_default();
            let got = run(&case, &[Mode::Sample]);
            got.modes
                .first()
                .filter(|m| m.not_made.is_none() && m.unmet.is_empty() && m.outcome.rank >= 3)
                .and_then(|m| m.volume)
                .map(|(v, _)| v)
        };
        let adds = volume(blend).zip(volume("none")).map(|(a, b)| a - b);
        assert!(
            adds.is_some_and(|v| (v - want).abs() < 1e-6),
            "{blend}: want {want}, {adds:?}"
        );
    }
}
