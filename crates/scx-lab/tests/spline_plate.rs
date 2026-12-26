// Written for solidcorex. Apache-2.0.
//! The plate with a spline side (PF7661): what `extruded`, the three rounds and `raised` build,
//! by the volumes the case's header derives from the outline alone.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/spline_plate.rhai");

/// The case at `at`, in each of `modes`: a clean body of volume `want`. 6.3e-3
/// is a regression threshold, not a bound that follows from the zone.
fn holds(at: &[(&str, &str)], want: f64) {
    holds_under(&Mode::BOTH, at, want);
}

/// [`holds`], in `modes` alone.
fn holds_under(modes: &[Mode], at: &[(&str, &str)], want: f64) {
    let point: Point = at
        .iter()
        .map(|&(k, v)| (k.to_string(), Value::Text(v.to_string())))
        .collect();
    let case = load(CASE, &point).unwrap_or_default();
    assert!(!case.nodes.is_empty(), "the script makes no shape");
    let ran = run(&case, modes).modes;
    assert_eq!(ran.len(), modes.len());
    for m in ran {
        assert!(m.not_made.is_none() && m.findings.is_empty(), "{m:?}");
        let got = m.volume.map_or(f64::NAN, |v| v.0);
        assert!((got - want).abs() <= 6.3e-3, "{at:?}: {got}, want {want}");
    }
}

#[test]
fn a_rounded_spline_side_takes_off_its_volume() {
    holds(&[("tool", "none")], 10_935.084_632_829);
    holds(&[("tool", "none"), ("side", "s")], 7_949.080_748_620);
    holds(
        &[("tool", "none"), ("side", "s"), ("sides", "both")],
        7_898.161_497_239,
    );
}

#[test]
fn a_chord_is_the_ball_it_spans() {
    holds(
        &[("tool", "none"), ("side", "s"), ("round", "chord")],
        7_974.540_429_486,
    );
}

/// The outline read back from the body is the flat top's: ten times its area, and the
/// curvature round leaves the ball's flat top. That round is refused under Prove along a spline
/// (PF7841), so it is held under Sample alone.
#[test]
fn the_flat_top_is_pulled_up() {
    holds(&[("tool", "alone")], 10_022.672_801_330);
    holds_under(
        &[Mode::Sample],
        &[("tool", "alone"), ("side", "s"), ("round", "curvature")],
        6_813.614_302_990,
    );
}

#[test]
fn the_flat_top_is_joined() {
    holds(&[("side", "s")], 14_762.695_051_609);
}

/// PF7661: the wall over a contact line is one face, its straight ends with it, so the joined
/// plate has a face for each side drawn, each cap and each round, by the case's own counts: 8, and
/// 10 with both sides rounded.
#[test]
fn a_contact_line_with_its_straight_ends_is_one_wall() {
    for at in [
        &[("size", 2.0)][..],
        &[("size", 3.0)],
        &[("size", 2.0), ("s", 1.0)],
        &[("size", 3.0), ("s", 1.0)],
        &[("size", 2.0), ("s", 1.0), ("chord", 1.0)],
        &[("size", 2.0), ("s", 1.0), ("both", 1.0)],
    ] {
        let point: Point = at
            .iter()
            .map(|&(k, v)| match k {
                "s" => ("side".to_string(), Value::Text("s".to_string())),
                "chord" => ("round".to_string(), Value::Text("chord".to_string())),
                "both" => ("sides".to_string(), Value::Text("both".to_string())),
                k => (k.to_string(), Value::Num(v)),
            })
            .collect();
        let case = load(CASE, &point).unwrap_or_default();
        for m in run(&case, &Mode::BOTH).modes {
            assert!(m.not_made.is_none() && m.unmet.is_empty(), "{at:?}: {m:?}");
        }
    }
}
