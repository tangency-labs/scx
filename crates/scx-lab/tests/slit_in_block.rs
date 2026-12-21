// Written for solidcorex. Apache-2.0.
//! `slit_in_block` (PF6259): the chamfered slit's volumes in closed form, and scx building each
//! regime at them: s below, at and past the wall's thickness e (D59's plane running on through
//! the side face), a through slit's chamfers running off the end faces, a blind slit's end
//! chamfers running off through them.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/slit_in_block.rhai");

/// The case's defaults: block 60 x 20 x 10, slit 3 wide and 4 deep at 2 from the side face,
/// a blind slit's ends 3 from the end faces.
const L: f64 = 60.0;
const W: f64 = 20.0;
const H: f64 = 10.0;
const E: f64 = 2.0;
const SW: f64 = 3.0;
const D: f64 = 4.0;
const G: f64 = 3.0;

/// The volume left: block less slit less the chamfer. Level t (0..s) below the top loses the
/// slit's rectangle grown by t on every side and clipped by the block, less the slit's own: in
/// x the slit's length grown by 2t, less 2(t - g) past a blind end's distance g (a through slit
/// keeps the block's length); in y its width grown by 2t, less (t - e) past the thin wall and
/// (t - (W - e - w)) past the other. The area is quadratic between those kinks, so Simpson's
/// rule on each piece is exact.
fn left(s: f64, through: bool) -> f64 {
    let a = if through { L } else { L - 2.0 * G };
    let other = W - E - SW;
    let area = |t: f64| {
        let x = if through {
            a
        } else {
            a + 2.0 * t - 2.0 * (t - G).max(0.0)
        };
        let y = SW + 2.0 * t - (t - E).max(0.0) - (t - other).max(0.0);
        x * y - a * SW
    };
    let mut cuts = vec![0.0, s];
    cuts.extend([E, G, other].into_iter().filter(|&k| k > 0.0 && k < s));
    cuts.sort_by(f64::total_cmp);
    let removed: f64 = cuts
        .windows(2)
        .map(|p| (p[1] - p[0]) / 6.0 * (area(p[0]) + 4.0 * area(0.5 * (p[0] + p[1])) + area(p[1])))
        .sum();
    L * W * H - a * SW * D - removed
}

#[test]
fn the_closed_forms_hold_their_regimes() {
    // through: L (s^2 - (s - e)^2 / 2) past e, L s^2 below; the two meet at s = e
    for s in [0.5, 1.0, 2.0, 3.0, 3.5] {
        let cut = L * (s * s - 0.5 * fmath::powi((s - E).max(0.0), 2));
        assert!(
            (left(s, true) - (11280.0 - cut)).abs() < 1e-9,
            "through s {s}"
        );
    }
    // blind below e and g: the mitred frustum, int_0^s (54 + 2t)(3 + 2t) - 162 = 57 s^2 + 4 s^3 / 3
    let frustum = |s: f64| 57.0 * s * s + 4.0 * s * s * s / 3.0;
    for s in [0.5, 1.0, 2.0] {
        assert!(
            (left(s, false) - (11352.0 - frustum(s))).abs() < 1e-9,
            "blind s {s}"
        );
    }
    // the exact values the points' notes quote
    for (s, through, v) in [
        (1.0, true, 11220.0),
        (2.0, true, 11040.0),
        (3.0, true, 10770.0),
        (1.0, false, 33881.0 / 3.0),
        (2.0, false, 33340.0 / 3.0),
        (2.5, false, 43929.0 / 4.0),
        (3.0, false, 32498.0 / 3.0),
        (3.5, false, 63997.0 / 6.0),
    ] {
        assert!(
            (left(s, through) - v).abs() < 1e-9,
            "s {s} through {through}"
        );
    }
}

fn at(s: f64, through: bool) -> Point {
    let ends = if through { "through" } else { "blind" };
    [
        ("s".to_string(), Value::Num(s)),
        ("ends".to_string(), Value::Text(ends.into())),
    ]
    .into_iter()
    .collect()
}

#[test]
fn scx_builds_every_regime_at_the_closed_form() {
    for (s, through) in [
        (1.0, true),
        (2.0, true),
        (3.0, true),
        (2.0, false),
        (2.5, false),
        (3.0, false),
        (3.5, false),
    ] {
        let case = load(CASE, &at(s, through)).unwrap_or_default();
        let r = run(&case, &[Mode::Sample]);
        let m = r.modes.first();
        let want = left(s, through);
        assert!(
            m.is_some_and(|m| m.not_made.is_none()
                && m.unmet.is_empty()
                && m.outcome.rank >= 3
                && m.volume
                    .is_some_and(|(v, _)| (v - want).abs() < 1e-6 * want)),
            "s {s} through {through}: want {want}, {m:?}"
        );
    }
}
