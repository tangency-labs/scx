// Written for solidcorex. Apache-2.0.
//! The `cylinder_out_of_nowhere` case (Brett's design, 12-20; rows PF6133-PF6138): its points
//! where scx already builds the intended body, against the ledge law's closed form. A block
//! 100 x 40 x 40 less a notch y 0..t, z h..40; Fillet1 rounds the lip's two outer edges,
//! removing `2 k r1^2` per unit length (k = 1 - pi/4); Fillet2 rounds the end cap / notch wall
//! edge over its height `40 - h`, ending on a flat ledge at z = h, removing `(40 - h) k r2^2`.
//! On the nose (Fillet1 full) scx ends Fillet2 on the ledge too since PF6133/PF6134; the pin
//! caps it with the nose cylinder continued (Fillet2 9) or refuses (9.5 and up).

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run};
use scx_lab::taper::{Piece, Profile};
use scx_lab::{Point, load};
use scx_num::fmath;

const NAME: &str = "cylinder_out_of_nowhere";
const K: f64 = 1.0 - core::f64::consts::FRAC_PI_4;

fn sample(values: &[(&str, Value)]) -> ModeReport {
    let path = format!("{}/cases/{NAME}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let point: Point = values
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    let case = load(&source, &point).unwrap_or_default();
    assert_eq!(case.name, NAME);
    run(&case, &[Mode::Sample])
        .modes
        .into_iter()
        .next()
        .unwrap_or_else(|| panic!("{NAME}: no mode"))
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The ledge law: the block less the notch, Fillet1's two rounds and Fillet2's round.
fn ledge(t: f64, h: f64, r1: f64, r2: f64) -> f64 {
    40.0 * 40.0 * 100.0
        - t * (40.0 - h) * 100.0
        - 2.0 * K * r1 * r1 * 100.0
        - (40.0 - h) * K * r2 * r2
}

fn volume_near(values: &[(&str, Value)], want: f64) {
    let m = sample(values);
    assert!(
        m.not_made.is_none() && m.unmet.is_empty(),
        "{values:?}: {m:?}"
    );
    let v = m.volume.map_or(f64::NAN, |(v, _)| v);
    assert!(
        (v - want).abs() <= 1e-8 * want,
        "{values:?}: volume {v}, closed form {want}"
    );
}

/// The case is published with its points file.
#[test]
fn the_case_is_published_with_points() {
    let dir = format!("{}/cases", env!("CARGO_MANIFEST_DIR"));
    let published = std::fs::read_to_string(format!("{dir}/published.txt")).unwrap_or_default();
    assert!(published.lines().any(|l| l.trim() == NAME));
    assert!(std::path::Path::new(&format!("{dir}/{NAME}.points")).exists());
}

/// The half-round nose alone is one solid however it is made: Fillet1 at its limit
/// min(t, h/2) = 10 (two faces), the arc profile and the union (one face): 135707.963268.
#[test]
fn the_nose_is_the_same_solid_in_every_form() {
    let want = ledge(10.0, 20.0, 10.0, 0.0);
    assert!((want - 135_707.963_268).abs() < 1e-6);
    for nose in ["fillet", "arc", "union"] {
        volume_near(
            &[("nose", text(nose)), ("fillet2_r", Value::Num(0.0))],
            want,
        );
    }
    volume_near(
        &[
            ("fillet1", text("radius")),
            ("fillet1_r", Value::Num(10.0)),
            ("fillet2_r", Value::Num(0.0)),
        ],
        want,
    );
}

/// Where a strip of the lip's top survives, Fillet2 ends on the flat ledge: Fillet1 9.99
/// (t2 zzLT: 135368.888074080), no Fillet1 and Fillet1 5 at the end cap's whole width 30, and
/// the full round of a lip wider than h/2 (t 15).
#[test]
fn the_round_ends_on_the_ledge_where_the_lip_top_survives() {
    volume_near(
        &[("fillet1", text("radius")), ("fillet1_r", Value::Num(9.99))],
        ledge(10.0, 20.0, 9.99, 9.0),
    );
    assert!((ledge(10.0, 20.0, 9.99, 9.0) - 135_368.888_074_080).abs() < 1e-6);
    volume_near(
        &[("fillet1", text("none")), ("fillet2_r", Value::Num(30.0))],
        ledge(10.0, 20.0, 0.0, 30.0),
    );
    volume_near(
        &[
            ("fillet1", text("radius")),
            ("fillet1_r", Value::Num(5.0)),
            ("fillet2_r", Value::Num(30.0)),
        ],
        ledge(10.0, 20.0, 5.0, 30.0),
    );
    volume_near(&[("t", Value::Num(15.0))], ledge(15.0, 20.0, 10.0, 9.0));
    // the nose points' intended answers (PF6133, PF6134; t2 zzLT, zzMQ), the law at the nose
    for (r2, want) in [
        (9.0, 135_360.308_292_653),
        (10.0, 135_278.759_594_74),
        (12.0, 135_089.909_979),
        (20.0, 133_991.148_575),
        (30.0, 131_845.130_209_10),
    ] {
        assert!(
            (ledge(10.0, 20.0, 10.0, r2) - want).abs() < 1e-6,
            "{r2}: {} against {want}",
            ledge(10.0, 20.0, 10.0, r2)
        );
    }
}

/// On the nose (Fillet1 full = h/2 = t) Fillet2 ends on the flat ledge at z = h, the same law
/// as where the lip's top survives (PF6133/PF6134): the design's 9 and the points `f2_9_5`,
/// `f2_10`, `f2_12` and `f2_20`.
#[test]
fn the_nose_round_ends_on_the_ledge() {
    for r2 in [9.0, 9.5, 10.0, 12.0, 20.0] {
        volume_near(
            &[("fillet1", text("full")), ("fillet2_r", Value::Num(r2))],
            ledge(10.0, 20.0, 10.0, r2),
        );
    }
}

/// At the end cap's whole width past the wall, `w = 40 - t`, and past it Fillet2 ends on the same
/// ledge (PF6165, PF6378): past it the round keeps the cap's far edge, tangent to the wall and
/// through that edge, on the nose as on the plain lip. The report's lip (t 12, Fillet1 12) has
/// two rounds meeting on its front: they share `2 (r1 u - F(u))`, `u = r1 - h/2`,
/// `F(u) = ∫₀ᵘ sqrt(r1² - s²) ds`.
#[test]
fn past_the_end_cap_s_width_the_round_keeps_its_far_edge() {
    let taken = |w: f64, r: f64| {
        if r <= w {
            return K * r * r;
        }
        let a = (r * r - (r - w) * (r - w)).sqrt();
        a * r - 0.5 * a * (r - w) - 0.5 * r * r * fmath::asin(a / r)
    };
    for r2 in [30.0, 35.0] {
        volume_near(
            &[("fillet1", text("full")), ("fillet2_r", Value::Num(r2))],
            ledge(10.0, 20.0, 10.0, 0.0) - 20.0 * taken(30.0, r2),
        );
    }
    let (r1, u) = (12.0_f64, 2.0_f64);
    let shared =
        2.0 * (r1 * u - 0.5 * u * (r1 * r1 - u * u).sqrt() - 0.5 * r1 * r1 * fmath::asin(u / r1));
    for r2 in [27.99, 28.0, 29.0, 30.0] {
        volume_near(
            &[
                ("t", Value::Num(12.0)),
                ("fillet1", text("radius")),
                ("fillet1_r", Value::Num(r1)),
                ("fillet2_r", Value::Num(r2)),
            ],
            ledge(12.0, 20.0, r1, 0.0) + 100.0 * shared - 20.0 * taken(28.0, r2),
        );
    }
}

/// The union nose's whole cylinder stays inside the block (t2 zzMQ): at h/2 = 40 - t it is
/// tangent to the back face y 40 and the body is the back block and the half disc,
/// 18 x 40 x 100 + pi 18^2 / 2 x 100; past it the script refuses (t 30, h 36: the cylinder would
/// reach y 48).
#[test]
fn the_union_nose_stays_inside_the_back() {
    let r: f64 = 18.0;
    volume_near(
        &[
            ("t", Value::Num(22.0)),
            ("h", Value::Num(36.0)),
            ("nose", text("union")),
            ("fillet2_r", Value::Num(0.0)),
        ],
        18.0 * 40.0 * 100.0 + core::f64::consts::PI * r * r / 2.0 * 100.0,
    );
    let path = format!("{}/cases/{NAME}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let past: Point = [
        ("t", Value::Num(30.0)),
        ("h", Value::Num(36.0)),
        ("nose", text("union")),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    let err = load(&source, &past).expect_err("the union nose past the back");
    assert!(err.message.contains("back face"), "{err:?}");
}

/// `5/6 - π/4`: the quarter-round corner's footprint's first moment from the wall over r³.
const MOMENT: f64 = 5.0 / 6.0 - core::f64::consts::FRAC_PI_4;

/// What Fillet2 `r2` should remove on a nose whose slope at the junction is `tan` (PF6136,
/// t2 1220zzLY B): the corner `k r2²` over the wall's height 20 less the wedge between the
/// nose's tangent plane and z = 20 over the corner's footprint. At `tan = 0` the ledge law.
fn tilted_removed(r2: f64, tan: f64) -> f64 {
    20.0 * K * r2 * r2 - MOMENT * r2 * r2 * r2 * tan
}

/// The fitted-spline nose (`nose` spline) as the case draws it, through the points a fit
/// within 1e-4 mm keeps of the half-round about (10, 10): its pieces.
fn spline_nose() -> Vec<Piece> {
    let kept = [
        90.5, 91.0, 92.25, 93.5, 95.5, 98.75, 104.0, 106.75, 111.25, 120.5, 127.0, 134.75, 138.0,
        147.75, 157.75, 169.25, 180.0,
    ];
    let down = kept.iter().rev().skip(1).map(|a| 360.0 - a);
    let through = kept
        .iter()
        .copied()
        .chain(down)
        .map(|a: f64| {
            let w = a.to_radians();
            [10.0 + 10.0 * fmath::cos(w), 10.0 + 10.0 * fmath::sin(w)]
        })
        .collect();
    let profile = Profile::SplinePolygon {
        corners: vec![
            [10.0, 0.0],
            [40.0, 0.0],
            [40.0, 40.0],
            [10.0, 40.0],
            [10.0, 20.0],
        ],
        through,
    };
    profile.pieces().unwrap_or_default()
}

/// Twice the signed area the pieces (lines and cubics) enclose, `∮ x dy - y dx`: exact on a
/// cubic with three Gauss points (degree 5).
fn twice_area(pieces: &[Piece]) -> f64 {
    let g = f64::sqrt(0.6) / 2.0;
    let gauss = [
        (0.5 - g, 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + g, 5.0 / 18.0),
    ];
    pieces
        .iter()
        .map(|p| match *p {
            Piece::Line { start: a, end: b } => a[0] * b[1] - b[0] * a[1],
            Piece::Cubic { start, c1, c2, end } => gauss
                .iter()
                .map(|&(s, w)| {
                    let r = 1.0 - s;
                    let at = |i: usize| {
                        r * r * r * start[i]
                            + 3.0 * r * r * s * c1[i]
                            + 3.0 * r * s * s * c2[i]
                            + s * s * s * end[i]
                    };
                    let rate = |i: usize| {
                        3.0 * r * r * (c1[i] - start[i])
                            + 6.0 * r * s * (c2[i] - c1[i])
                            + 3.0 * s * s * (end[i] - c2[i])
                    };
                    w * (at(0) * rate(1) - at(1) * rate(0))
                })
                .sum(),
            _ => panic!("{p:?}"),
        })
        .sum()
}

/// The intended Fillet2 volumes on the tilted noses (r2, spline, drafted 5°), as the points'
/// notes give them: the unrounded body less [`tilted_removed`].
const INTENDED_TILTED: [(f64, f64, f64); 4] = [
    (3.0, 135_669.292_057, 134_035.450_234),
    (9.0, 135_360.350_562, 133_729.367_626),
    (12.0, 135_090.073_421, 133_463.158_902),
    (20.0, 133_992.072_781, 132_390.700_911),
];

/// The tilted noses PF6136's tangent-plane end is for (the fitted spline, the arc tilted 5°):
/// unrounded, each is its profile's area times 100 (the spline's by Green's theorem, the
/// drafted arc's the block and the circular segment left of the chord y = 10); the spline's
/// slope at the junction is the peer's 2.5304e-3; and the intended Fillet2 volumes the points
/// record in their notes are the unrounded body less [`tilted_removed`].
#[test]
fn the_tilted_noses_are_their_profiles() {
    let pieces = spline_nose();
    let Some(&Piece::Cubic { start, c1, .. }) = pieces.get(4) else {
        panic!("{pieces:?}");
    };
    let spline_tan = (c1[1] - start[1]) / (c1[0] - start[0]);
    assert!((spline_tan - 2.5304e-3).abs() < 1e-7, "tan {spline_tan:e}");
    let spline = twice_area(&pieces) / 2.0 * 100.0;
    volume_near(
        &[("nose", text("spline")), ("fillet2_r", Value::Num(0.0))],
        spline,
    );
    let tan = fmath::tan(5.0_f64.to_radians());
    let s = 10.0 * tan;
    let r = fmath::hypot(10.0, s);
    let segment = r * r * fmath::acos(s / r) - s * 10.0;
    let drafted = (30.0 * 40.0 + segment) * 100.0;
    volume_near(
        &[("nose", text("drafted")), ("fillet2_r", Value::Num(0.0))],
        drafted,
    );
    // at tan 0 the tilted law is the ledge law
    let flat = ledge(10.0, 20.0, 10.0, 0.0) - tilted_removed(9.0, 0.0);
    assert!((ledge(10.0, 20.0, 10.0, 9.0) - flat).abs() < 1e-9);
    for (r2, spline_want, drafted_want) in INTENDED_TILTED {
        let a = spline - tilted_removed(r2, spline_tan);
        let b = drafted - tilted_removed(r2, tan);
        assert!((a - spline_want).abs() < 1e-5, "spline {r2}: {a}");
        assert!((b - drafted_want).abs() < 1e-5, "drafted {r2}: {b}");
    }
}

/// The tilted nose as a net is never closed on the nose carried on past the wall (rows PF7530 and
/// PF6136): the side edge between nose and wall is straight, so the nose has one tangent plane along
/// it and the end belongs there. Refused until that end is built, and then the intended body.
#[test]
fn the_tilted_nose_as_a_net_does_not_end_on_the_nose_carried_on() {
    for (r2, _, want) in INTENDED_TILTED.into_iter().take(2) {
        let m = sample(&[
            ("nose", text("drafted")),
            ("nurbs", text("on")),
            ("fillet2_r", Value::Num(r2)),
        ]);
        let ends = m.volume.is_none_or(|(v, _)| (v - want).abs() < 1e-4);
        assert!(ends, "{r2}: {m:?}");
    }
}
