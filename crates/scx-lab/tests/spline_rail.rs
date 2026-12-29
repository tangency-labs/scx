// Written for solidcorex. Apache-2.0.
//! A cross slot through a spline crown. Check the three cuts and the exact contacts
//! against the section integral, independently of the Boolean and its mass properties.
#![allow(clippy::unwrap_used)]

use scx_lab::run::{blend_targets, run_mode_body, shown_made_until};
use scx_lab::{Case, Mode, Point, Value, load};
use scx_num::budget::Stop;

const CASE: &str = include_str!("../cases/spline_rail.rhai");
const WALL: f64 = 77.0 / 27.0;
const CUTS: [f64; 3] = [-0.1, 0.5, 2.95];

fn rail(h: f64, rim: &str) -> Case {
    let point = Point::from([
        ("h".to_string(), Value::Num(h)),
        ("rim".to_string(), Value::Text(rim.to_string())),
    ]);
    load(CASE, &point).unwrap()
}

// The natural cubic through the three equally spaced crown points has zero second
// derivative at the ends and zero slope at the middle. s is the distance from x = 3.
fn crown(s: f64) -> f64 {
    3.0 - s * s / 6.0 + s * s * s / 54.0
}

// Half the slot spans 0 <= s <= 1. Above the walls the floor meets the crown
// before s = 1. Find that crossing on the decreasing half of the cubic.
fn half_width(h: f64) -> f64 {
    if h <= WALL {
        return 1.0;
    }
    if h >= 3.0 {
        return 0.0;
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if crown(mid) > h {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

fn sharp_volume(h: f64) -> f64 {
    // Integral of the crown above a level floor, on [0, t]. Two halves, 2 mm long.
    let section = |t: f64, floor: f64| (3.0 - floor) * t - t * t * t / 18.0 + t * t * t * t / 216.0;
    4.0 * (section(3.0, 0.0) - section(half_width(h), h.max(0.0)))
}

// A regression threshold in mm³, small compared with the shallow round's 0.0000083 mm³.
fn check(case: &Case, mode: Mode, solids: usize, faces: usize, want: f64) {
    let point = &case.point;
    let (report, body) = run_mode_body(case, mode);
    assert!(
        report.not_made.is_none()
            && report.findings.is_empty()
            && report.undecided == 0
            && report.unmet.is_empty(),
        "{point:?}: {report:?}"
    );
    let body = body.unwrap();
    assert_eq!(body.lumps().count(), solids, "{mode:?} {point:?}");
    assert_eq!(body.faces().count(), faces, "{mode:?} {point:?}");
    let got = report.volume.unwrap().0;
    assert!(
        (got - want).abs() < 1e-8,
        "{mode:?} {point:?}: {got} vs {want}"
    );
}

#[test]
fn the_base_joins_then_the_walls_vanish_then_the_cutter_clears_the_crown() {
    // Height, solids, faces, faces inherited from the cutter.
    for (h, solids, faces, tool) in [
        (-0.1, 2, 12, 2),
        (0.0, 2, 12, 2),
        (0.5, 1, 10, 3),
        (WALL, 1, 8, 1),
        (2.95, 1, 8, 1),
        (3.0, 1, 6, 0),
        (3.1, 1, 6, 0),
    ] {
        let case = rail(h, "sharp");
        for mode in Mode::BOTH {
            check(&case, mode, solids, faces, sharp_volume(h));
            // The cutter is the second primitive in the script.
            let (_, origins) = shown_made_until(&case, mode, &Stop::new()).unwrap();
            assert_eq!(origins.len(), faces);
            assert_eq!(
                origins.values().filter(|o| o.contains(&1)).count(),
                tool,
                "h={h}"
            );
        }
    }
}

#[test]
fn both_finishes_pick_only_the_two_crown_edges_even_without_slot_walls() {
    let gates = load(CASE, &Point::new()).unwrap().gates;
    assert_eq!(gates.len(), 9);
    for h in CUTS {
        for rim in ["sharp", "round", "chamfer"] {
            let case = rail(h, rim);
            assert!(gates.iter().any(|g| g.get("h") == Some(&Value::Num(h))
                && g.get("rim") == Some(&Value::Text(rim.to_string()))));
            if rim == "sharp" {
                continue;
            }
            let t = half_width(h);
            for mode in Mode::BOTH {
                let (body, ids) = blend_targets(&case, case.shown().unwrap(), mode).unwrap();
                assert_eq!(ids.len(), 2);
                for x in [3.0 - t, 3.0 + t] {
                    assert!(
                        ids.iter().any(|&id| {
                            let edge = body.edge(id).unwrap();
                            let a = edge.start().point();
                            let b = edge.end().point();
                            [a, b]
                                .iter()
                                .all(|p| (p.x - x).abs() < 1e-8 && (p.y - crown(t)).abs() < 1e-8)
                                && matches!((a.z, b.z), (0.0, 2.0) | (2.0, 0.0))
                        }),
                        "{mode:?} h={h}, {rim}: missing edge at x={x}"
                    );
                }
            }
        }
    }
}

/// Section integrals from the script. Counting faces alone would miss a wrong radius.
#[test]
fn the_finished_volumes_match_the_round_and_chamfer_sections() {
    for (h, solids, faces, round, chamfer) in [
        (-0.1, 2, 14, 19.687_306_532, 19.684_422_482),
        (0.5, 1, 12, 21.687_306_532, 21.684_422_482),
        (2.95, 1, 10, 31.425_184_824, 31.421_491_201),
    ] {
        for (rim, want) in [("round", round), ("chamfer", chamfer)] {
            let case = rail(h, rim);
            for mode in Mode::BOTH {
                check(&case, mode, solids, faces, want);
            }
        }
    }
}
