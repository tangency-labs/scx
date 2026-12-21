// Written for solidcorex. Apache-2.0.
//! `groove_tip_in_sphere`'s hosts (PF6259): the rod's grooved body at its closed form, and the
//! rod's wrap threshold s* = (10 + zA) tan(half), where the rail's lowest point (the section
//! there is the rod's straight generator) reaches the slit's mid-plane.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/groove_tip_in_sphere.rhai");
const R: f64 = 10.0;

/// The rod (radius 10, 80 long) less the groove z >= zA, |x| <= (z - zA) tan(half):
/// `4 tan(half) int_zA^R (z - zA) sqrt(R^2 - z^2) dz`.
fn rod_grooved(z_a: f64, half_deg: f64) -> f64 {
    let t = fmath::tan(half_deg.to_radians());
    let q = R * R - z_a * z_a;
    let circ = R * R * core::f64::consts::FRAC_PI_4
        - 0.5 * z_a * q.sqrt()
        - 0.5 * R * R * fmath::asin(z_a / R);
    core::f64::consts::PI * R * R * 80.0 - 4.0 * t * (fmath::powf(q, 1.5) / 3.0 - z_a * circ)
}

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

#[test]
fn the_grooved_rod_is_its_closed_form() {
    for (z_a, half) in [(8.0, 45.0), (6.15, 5.0)] {
        let p = at(&[
            ("host", Value::Text("cylinder".into())),
            ("blend", Value::Text("none".into())),
            ("zA", Value::Num(z_a)),
            ("half", Value::Num(half)),
        ]);
        let case = load(CASE, &p).unwrap_or_default();
        let r = run(&case, &[Mode::Sample]);
        let want = rod_grooved(z_a, half);
        let m = r.modes.first();
        assert!(
            m.is_some_and(|m| m.unmet.is_empty()
                && m.volume
                    .is_some_and(|(v, _)| (v - want).abs() < 1e-7 * want)),
            "zA {z_a} half {half}: want {want}, {m:?}"
        );
    }
    // the values the points' notes quote
    assert!((rod_grooved(8.0, 45.0) - 25106.343002788).abs() < 1e-8);
    assert!((rod_grooved(6.15, 5.0) - 25121.118198404).abs() < 1e-8);
}

#[test]
fn the_rod_wraps_past_its_threshold() {
    // At the rim's lowest point (0, 0, -R) the rim's tangent is along y, so the normal plane is
    // y = 0 and meets the rod in its bottom generator: the rail is the rim point moved s along
    // x. The rim there is at x = -(R + zA) tan(half), so the rail clears x = 0 past s*.
    let s_star = (R + 6.15) * fmath::tan(5.0_f64.to_radians());
    // the number tests/data/chamfer_wrap/sstar.py finds by bisection on the traced rails
    assert!((s_star - 1.412941916).abs() < 1e-8, "{s_star}");
}

/// PF6268's target: the rod's and the untilted torus's rims chamfered 0.3 (zA 8, half 45) at
/// option F, the D59 sections trimmed where the two walls' q are equal (the mirror plane):
/// `tests/data/chamfer_wrap/wrap_truth.py`, checked by t2 at 1024/24, 2048/48 and 4096/96. scx
/// removes 0.22817 and 0.22423 more; the points' `same_failure` allowance (1e-4 relative, about
/// 2.5 and 6.9 here) cannot tell a fix from the failure, so this test holds the tight bound.
#[test]
#[ignore = "owed: PF6268 (scx removes about 0.22 more than option F)"]
fn the_rim_chamfer_on_a_rod_and_a_torus_is_option_f() {
    for (host, want) in [("cylinder", 25105.41100), ("torus", 69059.89578)] {
        let p = at(&[("host", Value::Text(host.into()))]);
        let case = load(CASE, &p).unwrap_or_default();
        let r = run(&case, &[Mode::Sample]);
        let m = r.modes.first();
        assert!(
            m.is_some_and(
                |m| m.unmet.is_empty() && m.volume.is_some_and(|(v, _)| (v - want).abs() < 2e-4)
            ),
            "{host}: want {want}, {m:?}"
        );
    }
}
