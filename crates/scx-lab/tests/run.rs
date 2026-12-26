// Written for solidcorex. Apache-2.0.
//! Running points: the union and the round of the two cylinders, the joint chosen by
//! origin, and the report's stable JSON.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/two_cylinders.rhai");

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

#[test]
fn the_union_square_to_a_is_clean_in_both_modes() {
    let case = load(CASE, &at(&[("blend", Value::Text("none".into()))])).unwrap_or_default();
    let r = run(&case, &Mode::BOTH);
    // |A| + |B| - |A n B|: A is pi 1^2 6, B pi 0.5^2 3, their common part B's stub inside A,
    // between pi 0.5^2 (1 - 0.5) and pi 0.5^2 1 (information here, not the lab's verdict).
    let pi = core::f64::consts::PI;
    let (lo, hi) = (pi * 6.0 + pi * 0.25 * 2.0, pi * 6.0 + pi * 0.25 * 2.5);
    for m in &r.modes {
        // Prove proves every bound; Sample owes the ones it sampled, by name.
        match m.mode {
            Mode::Prove => assert_eq!(m.outcome.rank, 4, "{m:?}"),
            Mode::Sample => assert!(
                m.outcome.rank == 4 || (m.outcome.rank == 3 && !m.owed.is_empty()),
                "{m:?}"
            ),
        }
        assert!(m.volume.is_some_and(|(v, _)| v > lo && v < hi), "{m:?}");
        // A's wall and caps, B's wall and top cap: B's bottom cap is inside A.
        assert_eq!(m.surfaces.get("plane"), Some(&3), "{m:?}");
        assert_eq!(m.surfaces.get("cylinder"), Some(&2), "{m:?}");
    }
    assert!(r.modes_agree());
    let line = r.json().line();
    assert!(
        // keys sorted: the bodies' verdict first
        line.starts_with("{\"bodies_agree\":\"holds\",\"case\":\"two_cylinders\",\"modes\":["),
        "{line}"
    );
}

#[test]
fn the_joint_is_rounded_by_origin() {
    let case = load(CASE, &Point::new()).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first();
    assert!(
        m.is_some_and(|m| m.not_made.is_none() && m.unmet.is_empty()),
        "{m:?}"
    );
    // The round's faces are new: more faces than the union's five.
    assert!(m.and_then(|m| m.counts).is_some_and(|c| c[0] > 5), "{m:?}");
}

#[test]
fn a_point_runs_the_same_twice() {
    let case = load(
        CASE,
        &at(&[
            ("blend", Value::Text("chamfer".into())),
            ("lean", Value::Num(60.0)),
        ]),
    )
    .unwrap_or_default();
    let (one, two) = (run(&case, &[Mode::Prove]), run(&case, &[Mode::Prove]));
    assert_eq!(one.json().line(), two.json().line());
}

fn only(source: &str) -> scx_lab::PointReport {
    let case = load(source, &Point::new());
    let Ok(case) = case else {
        panic!("{case:?}");
    };
    run(&case, &Mode::BOTH)
}

#[test]
fn a_case_with_no_shape_is_not_made() {
    let r = only("describe(\"empty\", \"test\");");
    for m in &r.modes {
        assert_eq!(
            (m.outcome.rank, m.outcome.name.as_str()),
            (0, "lab_no_shape"),
            "{m:?}"
        );
    }
    assert_eq!(r.rank(), 0);
}

#[test]
fn an_empty_or_overlapping_selection_is_not_made() {
    // Two boxes apart: their union has no edge between them.
    let apart = "describe(\"apart\", \"two boxes apart\");\n\
        let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let b = box(frame([5.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let u = union(a, b);\n\
        show(round(u, between(a, b), 0.1));";
    // A side named from the union itself shares its primitives with the other side.
    let overlap = "describe(\"overlap\", \"a box on a box\");\n\
        let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0, 2.0, 1.0);\n\
        let b = box(frame([0.5, 0.5, 1.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let u = union(a, b);\n\
        show(round(u, between(u, b), 0.1));";
    for (source, name) in [(apart, "lab_no_edges"), (overlap, "lab_between_overlaps")] {
        let r = only(source);
        for m in &r.modes {
            assert_eq!(m.outcome.name, name, "{m:?}");
            assert_eq!(m.not_made.as_ref().map(|n| n.node), Some(3), "{m:?}");
        }
        // the same refusal in both modes: they agree
        assert!(r.modes_agree(), "{}", r.json().line());
    }
}

#[test]
fn the_modes_are_compared_by_their_bodies() {
    // The rounded joint: the modes' volumes differ by far more than their estimated errors
    // (the old volume test called them different), but their bodies agree within twice the
    // resolution, which is what agreement means now; the volume gap stays as a diagnostic.
    let case = load(CASE, &Point::new()).unwrap_or_default();
    let r = run(&case, &Mode::BOTH);
    assert_eq!(
        r.agreement.bodies,
        Some(scx_lab::pin::Verdict::Holds),
        "{}",
        r.json().line()
    );
    assert!(r.agreement.volume_gap.is_some(), "{r:?}");
    assert!(r.modes_agree(), "{}", r.json().line());
}

#[test]
fn one_build_gives_the_report_and_the_shown_body() {
    // the viewer's call (PF5719): the report and the body from one build, the same body
    // shown_body makes
    let Ok(case) = load(CASE, &Point::new()) else {
        panic!("the two cylinders load");
    };
    for mode in [Mode::Prove, Mode::Sample] {
        let (report, body) = scx_lab::run::run_mode_body(&case, mode);
        assert_eq!(report.mode, mode);
        let (Some(body), Ok(again)) = (body, scx_lab::run::shown_body(&case, mode)) else {
            panic!("the shown body is made under {mode:?}");
        };
        assert_eq!(body.edges().count(), again.edges().count());
        assert_eq!(body.faces().count(), again.faces().count());
    }
}

#[test]
fn a_blends_targets_are_its_input_and_the_edges_it_takes() {
    use scx_brep::EdgeShape;
    use scx_lab::case::Node;
    use scx_lab::run::{blend_targets, surface_kind};
    let case = load(include_str!("../cases/sphere_box.rhai"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let blend = case
        .nodes
        .iter()
        .position(|n| matches!(n, Node::Blend { .. }))
        .unwrap_or_else(|| unreachable!("no blend"));
    let (body, edges) =
        blend_targets(&case, blend, Mode::Sample).unwrap_or_else(|e| unreachable!("{e:?}"));
    // the union before the round: the sphere and the five box faces above it
    assert_eq!(body.faces().len(), 6);
    // the junction loop: each edge between the sphere and a vertical box face, a curve
    assert!(edges.len() >= 4, "{edges:?}");
    for id in &edges {
        let e = body
            .edge(*id)
            .unwrap_or_else(|| unreachable!("{id} not on the input"));
        assert!(matches!(e.geometry().shape, EdgeShape::Curve { .. }));
        let mut kinds: Vec<&str> = e
            .fins()
            .filter_map(|f| body.face(f.face))
            .map(|f| surface_kind(f.surface()))
            .collect();
        kinds.sort_unstable();
        kinds.dedup();
        assert_eq!(kinds, ["plane", "sphere"], "{id}");
    }
    // a node that is not a blend is refused by name
    let refused = blend_targets(&case, 0, Mode::Sample).err().map(|e| e.name);
    assert_eq!(refused.as_deref(), Some("lab_not_a_blend"));
}

#[test]
fn an_edits_feature_check_agrees_with_the_full_one_on_a_clean_case() {
    use scx_lab::run::{Scope, run_mode, run_mode_check};
    use scx_num::budget::Stop;
    let case = load(include_str!("../cases/two_cylinders.rhai"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let full = run_mode(&case, Mode::Sample);
    let (feature, body) = run_mode_check(&case, Mode::Sample, Scope::Feature, &Stop::new());
    assert!(body.is_some());
    // the two crossing cylinders' result is clean: no face pair crosses, so the scope that
    // skips the pairs finds what the full one finds
    assert_eq!(full.outcome, feature.outcome);
    assert_eq!(full.findings, feature.findings);
    assert_eq!(full.counts, feature.counts);
    assert_eq!(full.volume, feature.volume);
    // a set stop ends the check: the report is not the finished one
    let stop = Stop::new();
    stop.set();
    let (stopped, _) = run_mode_check(&case, Mode::Sample, Scope::Feature, &stop);
    assert!(
        stopped.findings != feature.findings || stopped.volume.is_none(),
        "{stopped:?}"
    );
}

/// A clock that reads 0, 1, 2, ...: each timed part then takes exactly the reads between its
/// ends, whatever the machine.
fn ticks() -> impl Fn() -> f64 {
    let n = std::sync::atomic::AtomicU32::new(0);
    move || f64::from(n.fetch_add(1, std::sync::atomic::Ordering::Relaxed))
}

#[test]
fn a_timed_run_reports_the_same_and_times_its_three_parts() {
    use scx_lab::run::{Scope, Timing, run_mode_check, run_mode_timed};
    use scx_num::budget::Stop;
    let case = load(include_str!("../cases/two_cylinders.rhai"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let (plain, plain_body) = run_mode_check(&case, Mode::Sample, Scope::Feature, &Stop::new());
    let (timed, timed_body, t) =
        run_mode_timed(&case, Mode::Sample, Scope::Feature, &Stop::new(), &ticks());
    // time never reaches the result
    assert_eq!(format!("{plain:?}"), format!("{timed:?}"));
    assert_eq!(plain_body.is_some(), timed_body.is_some());
    // made: build, measures, check, one tick each
    let one = Timing {
        build: 1.0,
        measure: 1.0,
        check: 1.0,
    };
    assert_eq!(t, one);
    // not made: no measures, the clock still read at the check's ends
    let none = load("describe(\"empty\", \"test\");", &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let (r, _, t) = run_mode_timed(&none, Mode::Sample, Scope::Full, &Stop::new(), &ticks());
    assert_eq!(r.outcome.rank, 0);
    assert_eq!(
        t,
        Timing {
            measure: 0.0,
            ..one
        }
    );
}

/// A build whose stop is set is not made (row PF5901: the viewer cancels a build for a value
/// already passed): the kernel's own checks end it, whatever the mode.
#[test]
fn a_stopped_build_is_not_made() {
    use scx_lab::run::{shown_body, shown_body_until};
    use scx_num::budget::Stop;
    let case = load(include_str!("../cases/sphere_box.rhai"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let stop = Stop::new();
    stop.set();
    for mode in Mode::BOTH {
        assert!(shown_body(&case, mode).is_ok(), "{mode:?}: the case builds");
        let e = shown_body_until(&case, mode, &stop)
            .err()
            .unwrap_or_else(|| unreachable!("{mode:?}: made though stopped"));
        assert!(e.name.contains("stop"), "{mode:?}: {e:?}");
    }
}

const BUSHING: &str = include_str!("../cases/keyed_bushing.rhai");
const HOUSING: &str = include_str!("../cases/vented_housing.rhai");
const STOPS: &str = include_str!("../cases/diagonal_stops.rhai");

/// The grids include intentional line contacts. Parse those recipes too, but
/// only ask the kernel for the ordinary, unambiguous controls below.
#[test]
fn the_contact_grids_and_proposed_points_load() {
    for source in [
        BUSHING,
        HOUSING,
        STOPS,
        include_str!("../cases/scarf_panel.rhai"),
        include_str!("../cases/boss_bridge.rhai"),
        include_str!("../cases/tri_tangent_lug.rhai"),
    ] {
        let case = load(source, &Point::new()).unwrap_or_else(|e| panic!("{e}"));
        assert!(!case.gates.is_empty() && !case.sweeps.is_empty());
        for p in case
            .gates
            .iter()
            .cloned()
            .chain(case.sweeps.iter().flat_map(scx_lab::case::Sweep::points))
        {
            let at_p = load(source, &p).unwrap_or_else(|e| panic!("{} at {p:?}: {e}", case.name));
            assert!(at_p.show.is_some(), "{} at {p:?}", case.name);
        }
    }
}

fn check_solid(source: &str, values: &[(&str, Value)], want: f64) {
    let case = load(source, &at(values)).unwrap_or_else(|e| panic!("{e}"));
    for m in run(&case, &Mode::BOTH).modes {
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
        assert!(m.findings.is_empty() && m.undecided == 0, "{m:?}");
        assert!(
            m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-4),
            "{m:?}"
        );
    }
}

#[test]
fn a_keyway_removes_the_same_segment_across_or_away_from_the_seam() {
    // At x = 10 the keyway misses the bore. The removed section is
    // the sector of angle 2 asin(3/12) plus its two triangles less 6 * 10.
    for angle in [0.0, 90.0] {
        check_solid(
            BUSHING,
            &[("clock", Value::Num(angle))],
            4_801.692_108_617_148,
        );
    }
}

#[test]
fn a_port_below_the_floor_cuts_deeper_than_one_wall() {
    // Shell volume 5280. Above the floor remove 12 * 2 * 6. With the sill
    // one below it the bottom strip costs another 12 * (6 - 2).
    check_solid(HOUSING, &[], 5136.0);
    check_solid(HOUSING, &[("sill", Value::Num(1.0))], 5088.0);
}

#[test]
fn overlapping_stops_count_the_common_column_only_once() {
    // Base 4608 plus two 640 stops less 2 * 1 * 8 above the base.
    check_solid(
        STOPS,
        &[("dx", Value::Num(-2.0)), ("dy", Value::Num(-1.0))],
        5872.0,
    );
}

#[test]
fn the_reference_sections_have_the_volume_of_their_circular_sectors() {
    // At zero tilt the unbored lug is a rectangle and a half disc.
    let pi = core::f64::consts::PI;
    check_solid(
        include_str!("../cases/tri_tangent_lug.rhai"),
        &[
            ("tilt", Value::Num(0.0)),
            ("drill", Value::Text("off".into())),
        ],
        (28.0 * 24.0 + 98.0 * pi) * 42.0,
    );
    // Equal bosses and equal bridge radius. The centres of each set
    // of three tangent circles form a 24, 24, 32 triangle of height
    // sqrt(320). The angles of its three sectors sum to pi.
    let both_discs = 288.0 * pi;
    let web = 32.0 * 320.0_f64.sqrt() - 144.0 * pi;
    check_solid(
        include_str!("../cases/boss_bridge.rhai"),
        &[
            ("right_radius", Value::Num(12.0)),
            ("rise", Value::Num(0.0)),
            ("ball", Value::Num(12.0)),
        ],
        72.0 * 44.0 * 6.0 + 24.0 * (both_discs + web),
    );
}
