// Written for solidcorex. Apache-2.0.
//! `variable_fillets` (PF6354): a round's radius law in the lab, and the closed-form rails gate.
//! The simple cases of user cases 40 and 41: one box edge rounded with a constant law (the
//! constant round's volume in closed form), with case 41's 2 -> 3 -> 2 law (its rails at the
//! law), the same law on a half-cylinder's arc in one edge or two, and a gate that must fail.

use core::f64::consts::PI;

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/variable_fillets.rhai");

fn at(values: &[(&str, Value)]) -> Point {
    values
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn text(s: &str) -> Value {
    Value::Text(s.into())
}

/// scx's Sample run of the case at `values`.
fn sample(values: &[(&str, Value)]) -> Option<ModeReport> {
    let case = load(CASE, &at(values)).ok()?;
    run(&case, &[Mode::Sample]).modes.into_iter().next()
}

/// Built clean, every expectation (the rails gate among them) met; checks Sample owes are not
/// a fault.
fn clean(m: Option<&ModeReport>) -> bool {
    m.is_some_and(|m| {
        m.not_made.is_none()
            && m.unmet.is_empty()
            && m.findings.is_empty()
            && (m.outcome.rank == 4 || (m.outcome.rank == 3 && m.warnings.is_empty()))
    })
}

/// A law of one radius is the constant round: the box 40 x 20 x 10 less `(1 - pi / 4) r^2`
/// along its 40 mm edge, and its rails at `r` from the edge.
#[test]
fn a_constant_law_is_the_constant_round() {
    let m = sample(&[
        ("stations", text("two")),
        ("r0", Value::Num(2.0)),
        ("r1", Value::Num(2.0)),
    ]);
    let want = 8000.0 - (1.0 - PI / 4.0) * 4.0 * 40.0;
    assert!(clean(m.as_ref()), "{m:?}");
    assert!(
        m.as_ref()
            .and_then(|m| m.volume)
            .is_some_and(|(v, _)| (v - want).abs() < 1e-7 * want),
        "want {want}: {m:?}"
    );
}

/// Case 41's law, 2 -> 3 at the middle -> 2, on the box edge (R41c), linear and smooth: the
/// rails lie at the law's radius from the edge at every sample.
#[test]
fn case_41s_law_on_a_box_edge_meets_its_rails() {
    for law in ["linear", "smooth"] {
        let m = sample(&[("law", text(law))]);
        assert!(clean(m.as_ref()), "{law}: {m:?}");
    }
}

/// Case 41's law on the half-cylinder's arc is one body whether the arc is one edge or two
/// (cut at the law's middle), its rails at the law. The volume is the half-cylinder less what
/// no ball of the law reaches, integrated apart from both kernels by the midpoint rule with
/// 160, 320 and 640 divisions each way: 1530.620541, 1530.621072, 1530.621174, so 1530.62121
/// (1530.62127 with the law carried on past its ends, as the kernels build it).
#[test]
fn case_41s_arc_does_not_depend_on_its_cut() {
    let volume = |split: &str| {
        let m = sample(&[("shape", text("arc")), ("split", text(split))]);
        assert!(clean(m.as_ref()), "{split}: {m:?}");
        m.and_then(|m| m.volume).map_or(f64::NAN, |(v, _)| v)
    };
    let (two, one) = (volume("on"), volume("off"));
    assert!((two - one).abs() < 1e-8 * one, "{two} {one}");
    assert!((one - 1530.6212).abs() < 1e-3, "{one}");
}

/// What the case holds its last round to at `values`: its rails gate, and why it is reduced.
fn gate(values: &[(&str, Value)]) -> (bool, Option<String>) {
    let case = load(CASE, &at(values)).unwrap_or_else(|e| unreachable!("{e}"));
    let last = case.expects.last();
    (
        last.is_some_and(|e| e.rails.is_some()),
        last.and_then(|e| e.reduced.clone()),
    )
}

/// The full rails are asked only where every ball of the law fits on both faces: every
/// station counts, a smooth law's peak between its stations too, and an angled face's own
/// length. Elsewhere the reduced check says so.
#[test]
fn full_rails_only_where_every_ball_fits() {
    let n = Value::Num;
    let full = |values: &[(&str, Value)]| {
        let g = gate(values);
        assert_eq!(g.0, g.1.is_none(), "{values:?}: a gate or a reason: {g:?}");
        g.0
    };
    for law in ["linear", "smooth"] {
        let four = |mid: f64, mid2: f64| {
            full(&[
                ("stations", text("four")),
                ("law", text(law)),
                ("r_mid", n(mid)),
                ("r_mid2", n(mid2)),
            ])
        };
        assert!(four(3.0, 2.5), "{law}");
        // the second mid station's ball is past the 10 high wall
        assert!(!four(3.0, 20.0), "{law}");
        // stations inside the wall: the smooth law rises past it between them
        assert_eq!(four(9.9, 9.9), law == "linear", "{law}");
    }
    // the setback r / tan(angle / 2) against the slope's length 10 / sin(angle): it fits up to
    // r = 10 / (1 + cos(angle)), 6.67 at 60 degrees and 20 at 120
    for (angle, r) in [(60.0, 20.0 / 3.0), (90.0, 10.0), (120.0, 20.0)] {
        for side in ["convex", "concave"] {
            for (r, fits) in [(r - 0.01, true), (r + 0.01, false)] {
                let got = full(&[("side", text(side)), ("angle", n(angle)), ("r_mid", n(r))]);
                assert_eq!(got, fits, "{side} {angle} {r}");
            }
        }
    }
    // the arc's wall and the chain's own arcs
    for (shape, room) in [("arc", 10.0), ("chain", 5.0)] {
        for (r, fits) in [(room - 0.01, true), (room + 0.01, false)] {
            assert_eq!(full(&[("shape", text(shape)), ("r_mid", n(r))]), fits);
        }
    }
    // no gate of their own
    for shape in ["loop_out", "loop_in", "corner3"] {
        let (rails, why) = gate(&[("shape", text(shape))]);
        assert!(
            !rails && why.is_some_and(|w| w.contains("pin comparison only")),
            "{shape}"
        );
    }
}

/// The case's own gate on a law of four stations that fits: met as asked, and not when the
/// angle it is held to is 90.1 degrees, so that every rail is expected 0.17 % nearer the edge.
#[test]
fn a_wrong_rail_on_a_law_that_fits_fails() {
    let mut case = load(
        CASE,
        &at(&[("stations", text("four")), ("law", text("smooth"))]),
    )
    .unwrap_or_else(|e| unreachable!("{e}"));
    let met = run(&case, &[Mode::Sample]).modes.into_iter().next();
    assert!(clean(met.as_ref()), "{met:?}");
    // 90 degrees and 90.1: the setback off by 0.17 %, 5e-3 mm at radius 3
    let rails = case.expects.last_mut().and_then(|e| e.rails.as_mut());
    assert!(rails.is_some());
    if let Some(r) = rails {
        r.angle = 90.1;
    }
    let off = run(&case, &[Mode::Sample]).modes.into_iter().next();
    assert!(
        off.as_ref()
            .is_some_and(|m| m.unmet.iter().any(|u| u.contains("rails off the law"))),
        "{off:?}"
    );
}

/// The half-cylinder's arc under every law of the lab, on the analytic body and on its NURBS
/// twin (PF6407: the wall's knot line, down the middle of the arc or at its cut, was read as
/// a fold): each is the half-cylinder less what no ball of the law reaches. The volumes are
/// the midpoint rule's limits (160, 320 and 640 divisions each way, error as `1 / n^2`,
/// apart from both kernels), the law carried on past the ends as the kernels carry it, to 1e-4.
#[test]
fn an_arcs_round_holds_the_laws_volume_on_both_forms() {
    let laws: [(&str, &str, f64, f64, f64); 6] = [
        ("two", "linear", 2.0, 3.0, 1_530.563_868),
        ("three", "linear", 2.0, 2.0, 1_530.621_268),
        ("three", "smooth", 2.0, 2.0, 1_527.910_275),
        ("two", "linear", 1.0, 2.0, 1_555.636_180),
        ("two", "linear", 1.0, 5.0, 1_507.599_696),
        ("two", "linear", 2.0, 0.0, 1_562.122_418),
    ];
    for (stations, law, r0, r1, want) in laws {
        for split in ["on", "off"] {
            for nurbs in ["off", "on"] {
                let m = sample(&[
                    ("shape", text("arc")),
                    ("stations", text(stations)),
                    ("law", text(law)),
                    ("r0", Value::Num(r0)),
                    ("r1", Value::Num(r1)),
                    ("split", text(split)),
                    ("nurbs", text(nurbs)),
                ]);
                let what = format!("{stations} {law} {r0} {r1}, split {split}, nurbs {nurbs}");
                assert!(clean(m.as_ref()), "{what}: {m:?}");
                assert!(
                    m.as_ref()
                        .and_then(|m| m.volume)
                        .is_some_and(|(v, _)| (v - want).abs() < 1e-4),
                    "{what}, want {want}: {m:?}"
                );
            }
        }
    }
}

/// The same laws on the NURBS twin with every step proved (PF6639: the net across the wall's
/// knot line had no enclosed touch circle there): Prove builds each at the integral's volume,
/// to its last digit given.
#[test]
fn an_arcs_nurbs_twin_is_built_in_prove_too() {
    let laws: [(&str, &str, f64, f64, f64); 6] = [
        ("two", "linear", 2.0, 3.0, 1_530.563_868),
        ("three", "linear", 2.0, 2.0, 1_530.621_268),
        ("three", "smooth", 2.0, 2.0, 1_527.910_275),
        ("two", "linear", 1.0, 2.0, 1_555.636_180),
        ("two", "linear", 1.0, 5.0, 1_507.599_696),
        ("two", "linear", 2.0, 0.0, 1_562.122_418),
    ];
    for (stations, law, r0, r1, want) in laws {
        for split in ["on", "off"] {
            let case = load(
                CASE,
                &at(&[
                    ("shape", text("arc")),
                    ("stations", text(stations)),
                    ("law", text(law)),
                    ("r0", Value::Num(r0)),
                    ("r1", Value::Num(r1)),
                    ("split", text(split)),
                    ("nurbs", text("on")),
                ]),
            )
            .unwrap();
            let m = run(&case, &[Mode::Prove]).modes.into_iter().next();
            let what = format!("{stations} {law} {r0} {r1}, split {split}");
            assert!(clean(m.as_ref()), "{what}: {m:?}");
            assert!(
                m.as_ref()
                    .and_then(|m| m.volume)
                    .is_some_and(|(v, _)| (v - want).abs() < 1e-6),
                "{what}, want {want}: {m:?}"
            );
        }
    }
}

/// The box edge's 1 -> 20 law, whose ball outgrows the 10 high wall, so it has no rails gate:
/// its volume against a quadrature apart from both kernels.
///
/// The end convention: the law `r = 1 + k x`, `k = 19 / 40`, is carried on in a straight line
/// past both ends and the box's end faces cut the round. The balls then sweep a cone, and a
/// point `z` below the top at `x` is taken off while its depth from the front face is under
/// `r + k^2 z - sqrt(2 (1 + k^2) r z - (1 - k^4) z^2)`, for `z` to `min(10, r)`. (With the
/// law's own balls alone the end at x 40 would keep about 1e-3 mm^3 less.)
#[test]
fn a_ball_past_the_wall_leaves_the_cones_volume() {
    let k = 19.0 / 40.0;
    // the area taken off the section at x; z = m v^2 takes the root out at z 0
    let taken = |x: f64| {
        let r = 1.0 + k * x;
        let m = r.min(10.0);
        simpson(0.0, 1.0, |v| {
            let z = m * v * v;
            let root = (2.0 * (1.0 + k * k) * r * z - (1.0 - k * k * k * k) * z * z).max(0.0);
            (r + k * k * z - root.sqrt()) * 2.0 * m * v
        })
    };
    // the ball reaches the wall's foot at r 10
    let foot = 9.0 / k;
    let want = 8000.0 - simpson(0.0, foot, taken) - simpson(foot, 40.0, taken);
    assert!((want - 6_919.590_447).abs() < 1e-6, "{want}");
    let m = sample(&[
        ("stations", text("two")),
        ("r0", Value::Num(1.0)),
        ("r1", Value::Num(20.0)),
    ]);
    assert!(clean(m.as_ref()), "{m:?}");
    assert!(
        m.as_ref()
            .and_then(|m| m.volume)
            .is_some_and(|(v, _)| (v - want).abs() < 1e-4),
        "want {want}: {m:?}"
    );
}

/// One law round a sharp-cornered loop (user case 40 under SolidCraft's decision 103): the
/// pocket's floor loop and the box's top loop, 4 -> 6 (R40e, 15 faces) and 4 -> 6 -> 4, and the
/// constant 4. Each edge's ball sweeps a cone there, so the volume follows apart from both
/// kernels: over each point near the loop the round fills (or takes) the larger of its two
/// edges' heights, `h = r + k^2 d - sqrt(2 (1 + k^2) r d - (1 - k^4) d^2)` at `d` from the
/// edge's face, `k` the radius' slope, carried on in a straight line past the edge's ends. The
/// corner overlaps by the midpoint rule with 400, 800 and 1600 divisions each way,
/// extrapolated (each step a quarter of the one before). SolidCraft's side integrated the
/// pocket's two apart from this: 78439.5634 to 2e-4 and 78436.5919. The constant's is its
/// closed form, the mitred round.
#[test]
fn one_law_round_a_loop_fills_the_cones_volume() {
    for (shape, stations, r1, want, faces) in [
        ("loop_in", "two", 6.0, 78_439.563_369, Some(15)),
        ("loop_in", "three", 4.0, 78_436.591_805, None),
        ("loop_in", "two", 4.0, 78_062.183_070, None),
        ("loop_out", "two", 6.0, 100_708.018_840, None),
        ("loop_out", "three", 4.0, 100_711.053_310, None),
    ] {
        let m = sample(&[
            ("shape", text(shape)),
            ("loop_law", text("whole")),
            ("stations", text(stations)),
            ("r0", Value::Num(4.0)),
            ("r_mid", Value::Num(6.0)),
            ("r1", Value::Num(r1)),
        ]);
        assert!(clean(m.as_ref()), "{shape} {stations} {r1}: {m:?}");
        let got = m.as_ref();
        assert!(
            got.and_then(|m| m.volume)
                .is_some_and(|(v, _)| (v - want).abs() < 1e-5),
            "{shape} {stations} {r1}: want {want}: {m:?}"
        );
        if let Some(n) = faces {
            assert_eq!(got.and_then(|m| m.counts).map(|c| c[0]), Some(n));
        }
    }
}

/// Every tangent chain with a law to itself, all in one blend (`PF8126`). The volumes are
/// integrals apart from both kernels: over each floor (or top) point the lowest of the chain's
/// balls, carried on in a straight line past its ends (a cone's closed form on a straight
/// edge), the higher of two rounds at a corner, by the midpoint rule, extrapolated. Sharp: each
/// edge from corner to corner, 4 to 6 to 4, so that all four corners are alike (the edges one
/// after another gave 78425.091046, each law stretched over what the last round had left);
/// 4 to 6 from the end nearest (+, +), so the corners take 4 and 4, 4 and 6 twice, 6 and 6.
/// Opposite: two chains of a line, an arc and a line, 4 to 6 on each from opposite corners, so
/// that 4 meets 6 at both; started at one corner they would leave 78679.039. A round that is
/// not a cone is a net built to 1e-5 mm: over the opposite chains' two arcs (130 mm^2) that is
/// 1.3e-3 mm^3, over the smooth law's four edges (1580 mm^2 in the pocket, 2550 on the box)
/// 1.6e-2 and 2.6e-2.
#[test]
fn a_law_on_each_chain_fills_the_balls_volume() {
    for (shape, corners, law, three, want, within) in [
        ("loop_in", "sharp", "linear", true, 78_458.966_127, 1e-5),
        ("loop_in", "sharp", "smooth", true, 78_534.666_141, 1.6e-2),
        ("loop_in", "sharp", "linear", false, 78_437.986_104, 1e-5),
        (
            "loop_in",
            "opposite",
            "linear",
            false,
            78_683.460_086,
            1.3e-3,
        ),
        ("loop_out", "sharp", "linear", true, 100_687.213_714, 1e-5),
        ("loop_out", "sharp", "smooth", true, 100_565.745_829, 2.6e-2),
        (
            "loop_out",
            "opposite",
            "linear",
            false,
            100_299.182_281,
            1.3e-3,
        ),
    ] {
        // three stations: 4 to 6 to 4; two: 4 to 6
        let m = sample(&[
            ("shape", text(shape)),
            ("loop_law", text("per_edge")),
            ("corners", text(corners)),
            ("law", text(law)),
            ("stations", text(if three { "three" } else { "two" })),
            ("r0", Value::Num(4.0)),
            ("r_mid", Value::Num(6.0)),
            ("r1", Value::Num(if three { 4.0 } else { 6.0 })),
        ]);
        assert!(clean(m.as_ref()), "{shape} {corners} {law} {three}: {m:?}");
        assert!(
            m.as_ref()
                .and_then(|m| m.volume)
                .is_some_and(|(v, _)| (v - want).abs() < within),
            "{shape} {corners} {law} {three}: want {want}: {m:?}"
        );
    }
}

/// The same loops on the bodies' NURBS twins (row `PF6661`), in both modes: no face is read as
/// the plane it lies in, so each round is the net of its balls' touch circles and each corner
/// two nets' mitre, and the volume is the cones' integral as on the planes.
#[test]
fn one_law_round_a_loop_of_nurbs_faces_fills_the_same_volume() {
    for (shape, stations, r1, want) in [
        ("loop_in", "two", 6.0, 78_439.563_369),
        ("loop_in", "three", 4.0, 78_436.591_805),
        ("loop_out", "two", 6.0, 100_708.018_840),
        ("loop_out", "three", 4.0, 100_711.053_310),
    ] {
        let case = load(
            CASE,
            &at(&[
                ("shape", text(shape)),
                ("loop_law", text("whole")),
                ("stations", text(stations)),
                ("nurbs", text("on")),
                ("r0", Value::Num(4.0)),
                ("r_mid", Value::Num(6.0)),
                ("r1", Value::Num(r1)),
            ]),
        )
        .unwrap_or_else(|e| unreachable!("{e}"));
        for m in run(&case, &Mode::BOTH).modes {
            assert!(clean(Some(&m)), "{shape} {stations} {r1}: {m:?}");
            assert!(
                m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-3),
                "{shape} {stations} {r1}: want {want}: {m:?}"
            );
        }
    }
}

/// The loops with the law smooth, 4 -> 6 -> 4 through one cubic, on planes and on their NURBS
/// twins, in both modes (row `PF6661`). The volumes are apart from both kernels: over each
/// point near the loop the round fills (or takes) the larger of its two edges' heights, each
/// that of the lowest ball of the law over the point, `r(s) - sqrt(2 r(s) d - d^2 - (x - s)^2)`
/// least over the stations `s`. Midpoint rule with 400, 800 and 1600 divisions each way,
/// extrapolated (each step a quarter of the one before); the same integral of the linear law
/// gives the two figures above to every digit.
#[test]
fn one_smooth_law_round_a_loop_fills_the_balls_volume() {
    for (shape, want) in [("loop_in", 78_508.542_162), ("loop_out", 100_593.377_806)] {
        for nurbs in ["off", "on"] {
            let case = load(
                CASE,
                &at(&[
                    ("shape", text(shape)),
                    ("loop_law", text("whole")),
                    ("stations", text("three")),
                    ("law", text("smooth")),
                    ("nurbs", text(nurbs)),
                    ("r0", Value::Num(4.0)),
                    ("r_mid", Value::Num(6.0)),
                    ("r1", Value::Num(4.0)),
                ]),
            )
            .unwrap_or_else(|e| unreachable!("{e}"));
            for m in run(&case, &Mode::BOTH).modes {
                assert!(clean(Some(&m)), "{shape} {nurbs}: {m:?}");
                assert!(
                    m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-3),
                    "{shape} {nurbs}: want {want}: {m:?}"
                );
            }
        }
    }
}

/// Simpson's rule on `[a, b]` in 400 steps.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400_u32;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// The gate fails a round whose rails are not where it says: the box edge's rails held to a
/// 60 degree wedge's setback, r tan 60, and a law the round was not given.
#[test]
fn a_rails_gate_off_the_round_fails() {
    let source = r#"
        describe("rails_off", "a gate off the round");
        let wedge = param("wedge", 60.0, #{ min: 30.0, max: 150.0, unit: "deg" });
        let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 40.0, 20.0, 10.0);
        let r = round(b, between(face(b, "+z"), face(b, "-y")), 2.0, #{ law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0] });
        expect(r, #{ rails: #{ path: [#{ line: [[0.0, 0.0, 10.0], [40.0, 0.0, 10.0]] }], angle: wedge, tol: 1e-6 } });
        show(r);
    "#;
    let off = |wedge: f64| {
        let case = load(source, &at(&[("wedge", Value::Num(wedge))]))
            .unwrap_or_else(|e| unreachable!("{e}"));
        run(&case, &[Mode::Sample]).modes.into_iter().next()
    };
    let m = off(60.0);
    assert!(
        m.as_ref()
            .is_some_and(|m| m.unmet.iter().any(|u| u.contains("rails off the law"))),
        "{m:?}"
    );
    // the right angle holds
    assert!(clean(off(90.0).as_ref()), "{:?}", off(90.0));
}

/// The three edges at a cube's corner in one blend, 2 at the far ends to 3 at the corner
/// (`PF8126`): one ball touching the three walls fills the corner, its radius `r = 3 / (1 + k)`
/// for the slope `k`. The volumes are integrals apart from both kernels: beside the ball
/// `r^3 (1 - pi / 6)`, and along each edge the lowest of the balls from there on, by the
/// midpoint rule with 60, 120 and 240 divisions, extrapolated (to about 1e-5). The nets are
/// built to 1e-5 mm, over the inside corner's three rounds 2.4e-3 mm^3, the cube's 4.8e-3. The
/// inside corner on planes is refused (`PF8159`).
#[test]
fn three_law_rounds_at_once_end_on_one_ball() {
    for (side, nurbs, want, within) in [
        ("convex", "off", 63_841.536_905, 1e-4),
        ("convex", "on", 63_841.536_905, 4.8e-3),
        ("concave", "on", 56_076.826_745, 2.4e-3),
    ] {
        let m = sample(&[
            ("shape", text("corner3")),
            ("side", text(side)),
            ("nurbs", text(nurbs)),
        ]);
        assert!(clean(m.as_ref()), "{side} {nurbs}: {m:?}");
        assert!(
            m.as_ref()
                .and_then(|m| m.volume)
                .is_some_and(|(v, _)| (v - want).abs() < within),
            "{side} {nurbs}: want {want}: {m:?}"
        );
    }
}

/// Three law rounds one after another at a cube's corner, each a round of its own on the body
/// the last left (`PF6408`; the case itself asks for the three in one blend): 2 at the far ends
/// to 2, 3 and 4 at the corner, on a 40 cube and where an octant 20 on a side is cut from it,
/// on planes and on their NURBS twins. solidcore's volumes on planes (it refuses the twins).
#[test]
fn three_law_rounds_in_turn_at_a_corner() {
    for (body, k, far, want) in [
        ("cube", 40.0, 0.0, 63_831.701_730),
        (
            "subtract(cube, box(frame([20.0, 20.0, 20.0], Z, X), 21.0, 21.0, 21.0))",
            20.0,
            40.0,
            56_084.121_665,
        ),
    ] {
        let script = format!(
            r#"
            describe("in_turn", "three law rounds in turn");
            const Z = [0.0, 0.0, 1.0];
            const X = [1.0, 0.0, 0.0];
            let cube = box(frame([0.0, 0.0, 0.0], Z, X), 40.0, 40.0, 40.0);
            let out = {body};
            let k = {k:?};
            let x = [k, 0.0, 0.0];
            let y = [0.0, k, 0.0];
            let z = [0.0, 0.0, k];
            out = round(out, meeting(out, y, y, z, z), 2.0, #{{ law: [[1.0, 2.0]], start: [{far:?}, k, k] }});
            out = round(out, meeting(out, z, z, x, x), 2.0, #{{ law: [[1.0, 3.0]], start: [k, {far:?}, k] }});
            out = round(out, meeting(out, x, x, y, y), 2.0, #{{ law: [[1.0, 4.0]], start: [k, k, {far:?}] }});
            expect(out, #{{ check: "clean" }});
            show(out);
            "#
        );
        for nurbs in ["off", "on"] {
            let case = load(&script, &at(&[("nurbs", text(nurbs))]));
            let m = case
                .ok()
                .and_then(|c| run(&c, &[Mode::Sample]).modes.into_iter().next());
            assert!(clean(m.as_ref()), "{k} {nurbs}: {m:?}");
            assert!(
                m.as_ref()
                    .and_then(|m| m.volume)
                    .is_some_and(|(v, _)| (v - want).abs() < 1e-5),
                "{k} {nurbs}: want {want}: {m:?}"
            );
        }
    }
}

/// The script refuses a law a round cannot take: on a chamfer, without a start, with
/// stations that do not rise to 1, and a rails gate on a round with no law.
#[test]
fn bad_laws_are_script_errors() {
    let with = |blend: &str| {
        format!(
            r#"
            describe("bad", "a bad law");
            let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 40.0, 20.0, 10.0);
            let e = between(face(b, "+z"), face(b, "-y"));
            {blend}
            "#
        )
    };
    for (blend, why) in [
        (
            r"chamfer(b, e, 2.0, #{ law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0] });",
            "a radius law is a round's",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[1.0, 3.0]] });",
            "no start point",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0], each: [#{}, #{}] });",
            "2 laws for 1 selections",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[0.5, 3.0]], start: [0.0, 0.0, 10.0] });",
            "the last station is not at t 1",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[0.7, 3.0], [0.5, 2.0], [1.0, 2.0]], start: [0.0, 0.0, 10.0] });",
            "does not rise",
        ),
        (
            r"let r = round(b, e, 2.0); expect(r, #{ rails: #{ path: [#{ line: [[0.0, 0.0, 10.0], [40.0, 0.0, 10.0]] }], angle: 90.0, tol: 1e-6 } });",
            "not a round with a law",
        ),
    ] {
        let e = load(&with(blend), &Point::new()).err();
        assert!(
            e.as_ref().is_some_and(|e| e.to_string().contains(why)),
            "{blend}: {e:?}"
        );
    }
}
