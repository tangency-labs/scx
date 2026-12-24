// Written for solidcorex. Apache-2.0.
//! `arc_ended_plate` (PF7421): a chamfer or a round that ends on an arc that turned back, on either
//! side of the size (2.25) past which the chamfer took the arc's bulge with it, held to its volume
//! by integration.

use core::f64::consts::PI;

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/arc_ended_plate.rhai");

/// The plate's volume, 35 x 10 x 25 and the circle of radius `r` left of its chord of 10, less what
/// `n` blends `s` take: `int_0^s z(y) (35 - right(y)) dy` each, by the midpoint rule over
/// `y = s (1 - cos t)`.
fn volume(chamfer: bool, s: f64, r: f64, n: f64) -> f64 {
    let c = f64::sqrt(r * r - 25.0);
    let whole = 25.0 * (350.0 + (PI - fmath::asin(5.0 / r)) * r * r + 5.0 * c);
    let steps = 40_000;
    let h = 0.5 * PI / f64::from(steps);
    let took: f64 = (0..steps)
        .map(|i| {
            let t = h * (f64::from(i) + 0.5);
            let y = s * (1.0 - fmath::cos(t));
            let z = if chamfer {
                s - y
            } else {
                s * (1.0 - fmath::sin(t))
            };
            let right = f64::sqrt(r * r - (y - 5.0) * (y - 5.0)) - c;
            z * (35.0 - right) * s * fmath::sin(t) * h
        })
        .sum();
    whole - n * took
}

#[test]
fn scx_builds_the_blend_either_side_of_the_arc_s_far_side_at_its_integral() {
    let usual = 65.0 / 12.0;
    for (blend, s, r, edges) in [
        ("chamfer", 2.0, usual, "front"),
        ("chamfer", 2.3, usual, "front"),
        ("chamfer", 9.0, usual, "front"),
        ("chamfer", 4.8, usual, "both"),
        ("chamfer", 3.0, 8.0, "front"),
        ("round", 2.3, usual, "front"),
        ("round", 9.0, usual, "front"),
        ("round", 4.8, usual, "both"),
    ] {
        let at: Point = [
            ("s".to_string(), Value::Num(s)),
            ("r".to_string(), Value::Num(r)),
            ("blend".to_string(), Value::Text(blend.to_string())),
            ("edges".to_string(), Value::Text(edges.to_string())),
        ]
        .into_iter()
        .collect();
        let case = load(CASE, &at);
        assert!(case.is_ok(), "{:?}", case.err());
        let got = run(&case.unwrap_or_default(), &[Mode::Sample]);
        let m = got.modes.first();
        let n = if edges == "both" { 2.0 } else { 1.0 };
        let want = volume(blend == "chamfer", s, r, n);
        assert!(
            m.is_some_and(|m| m.not_made.is_none()
                && m.unmet.is_empty()
                && m.outcome.rank >= 3
                && m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-5)),
            "{blend} {s}, r {r}, {edges}: want {want}, {m:?}"
        );
    }
}
