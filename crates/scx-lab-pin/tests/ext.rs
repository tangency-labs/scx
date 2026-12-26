// Written for solidcorex. Apache-2.0.
//! Brett's picked cases (PF5977) built on scx and on the pin side by side: a smoke test per
//! case at its default point and at the gates that show where the kernels stand. The pin's
//! answers here were recorded on the pin 64e7045992 (12-20).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_lab::case::Value;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::{SideBySide, Standing, compare_point};

fn case(name: &str, at: &[(&str, Value)]) -> SideBySide {
    let path = format!(
        "{}/../scx-lab/cases/{name}.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let point: Point = at
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    compare_point(&source, &point, Mode::Sample, Scope::Full, &|| 0.0).unwrap()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// Both kernels' volumes of the shown body.
fn volumes(s: &SideBySide) -> (f64, f64) {
    (
        s.scx.modes[0].volume.unwrap().0,
        s.pin.volume.clone().unwrap().unwrap(),
    )
}

/// G, `box_sphere_cap` at its default (the 24 arcs rounded 1): both build the same body, 38
/// faces, 7895.887372 mm^3.
#[test]
fn box_sphere_cap_rounded_arcs_agree() {
    let s = case("box_sphere_cap", &[]);
    assert_eq!(s.pin.outcome.name, "valid", "{}", s.json(false).line());
    assert_eq!(s.pin.counts.map(|c| c[0]), Some(38));
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(38));
    let (a, b) = volumes(&s);
    assert!((a - b).abs() <= 1e-6 * b, "{a} {b}");
    assert!((b - 7895.887372).abs() <= 1e-5, "{b}");
}

/// G, chamfer 2 at R 15 and Brett's round 1.5 at R 14.2 (row PF6404): the blends use up the
/// cube edges between the corners. scx builds each circle's blend whole (the volumes by
/// integration); the pin refuses.
#[test]
fn box_sphere_cap_past_the_cube_edges_is_built_by_scx_alone() {
    for (blend, r, size, truth) in [
        ("chamfer", 15.0, 2.0, 7_652.154_258_649),
        ("round", 14.2, 1.5, 7_720.732_413_355),
    ] {
        let s = case(
            "box_sphere_cap",
            &[
                ("R", Value::Num(r)),
                ("s", Value::Num(size)),
                ("blend", text(blend)),
            ],
        );
        assert_eq!(s.standing, Standing::ScxOnly, "{}", s.json(false).line());
        let v = s.scx.modes[0].volume.unwrap().0;
        assert!((v - truth).abs() <= 1e-6, "{blend}: {v} against {truth}");
    }
}

/// H, `hole_rim_over_round`: the hole's whole rim (its arcs on the top and on the earlier
/// round, picked through the round face's origins) chamfered 0.5: both build it
/// (the pin in 10 faces, scx in 9: the two arcs on the top, of one circle, are one cone). At the
/// default, chamfer 8, scx builds the held distances' truth 21698.958082 mm^3 (scx-lab's tests/ext.rs) and the pin
/// its own setback law's 21705.536770 (a known difference, row PF5366).
#[test]
fn hole_rim_over_round_whole_rim_on_both() {
    let s = case("hole_rim_over_round", &[("d", Value::Num(0.5))]);
    assert_eq!(s.pin.outcome.name, "valid", "{}", s.json(false).line());
    assert_eq!(s.pin.counts.map(|c| c[0]), Some(10));
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(9));
    // scx 0.030 mm^3 below the pin here (a kernel row for the hand-back)
    let (a, b) = volumes(&s);
    assert!((a - b).abs() <= 2e-6 * b, "{a} {b}");
    let s = case("hole_rim_over_round", &[]);
    let (a, b) = volumes(&s);
    assert!((a - 21_698.958_082).abs() <= 1e-4, "{a}");
    assert!((b - 21705.536770).abs() <= 1e-5, "{b}");
}

/// G, all 36 edges (E1 face names, E2 one blend over several selections) rounded 1: the
/// same 74 faces on both.
#[test]
fn box_sphere_cap_all_edges_agree() {
    let s = case("box_sphere_cap", &[("edges", text("all"))]);
    assert_eq!(
        s.pin.counts.map(|c| c[0]),
        Some(74),
        "{}",
        s.json(false).line()
    );
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(74));
    let (a, b) = volumes(&s);
    assert!((a - b).abs() <= 1e-9 * b, "{a} {b}");
}

/// A, `disc_rim_overflow` with no bite (b 0), rolling past: both build the closed form of
/// scx-lab's tests/ext.rs (r 22 over a wall of 20 on a disc of radius 50).
#[test]
fn disc_rim_overflow_plain_disc_on_both() {
    let s = case(
        "disc_rim_overflow",
        &[
            ("b", Value::Num(0.0)),
            ("r", Value::Num(22.0)),
            ("overflow", text("roll_past")),
        ],
    );
    let (a, b) = volumes(&s);
    assert!((a - 127_674.838_506).abs() <= 1e-5, "{a}");
    assert!((b - 127_674.838_506).abs() <= 1e-5, "{b}");
}

/// B, `sphere_box` with the square box's vertical edges rounded (the old `sphere_box_corner`
/// at `edges` vertical): both build the same body.
#[test]
fn sphere_box_vertical_edges_agree() {
    let s = case(
        "sphere_box",
        &[
            ("w", Value::Num(10.0)),
            ("d", Value::Num(10.0)),
            ("rise", Value::Num(5.0)),
            ("sink", Value::Num(2.0)),
            ("fillet", Value::Num(3.0)),
            ("edges", text("vertical")),
        ],
    );
    let (a, b) = volumes(&s);
    assert!((a - b).abs() <= 1e-9 * b, "{a} {b}");
}

/// C, `six_edge_vertex` unblended is 4000 mm^3 on both; with its three concave edges
/// rounded (picked by face name) scx builds and the pin refuses (`CornerUnsupported`, PF5933).
#[test]
fn six_edge_vertex_on_both() {
    let s = case("six_edge_vertex", &[("edges", text("none"))]);
    let (a, b) = volumes(&s);
    assert!(
        (a - 4000.0).abs() <= 1e-9 && (b - 4000.0).abs() <= 1e-9,
        "{a} {b}"
    );
    let s = case("six_edge_vertex", &[("edges", text("concave"))]);
    assert_eq!(s.standing, Standing::ScxOnly, "{}", s.json(false).line());
}

/// M, `torus_groove_rim` with both rims rounded 1: both build, within 1e-8. The pin has 37 faces, scx
/// 35: the pin splits the two rounds the torus's seam crosses (docs/12 `seam-split-blend-face`).
#[test]
fn torus_groove_rim_rounds_agree() {
    let s = case("torus_groove_rim", &[("blend", text("round"))]);
    assert_eq!(
        s.pin.counts.map(|c| c[0]),
        Some(37),
        "{}",
        s.json(false).line()
    );
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(35));
    let (a, b) = volumes(&s);
    assert!((a - b).abs() <= 1e-8 * b, "{a} {b}");
}

/// N, `torus_box_corner`, the corner of three rounds of 0.5 on a torus: both build valid
/// bodies on the rolling ball (row PF6158; volumes within 2e-9 of each other), which the
/// body comparison still tells apart (27 faces against 28; where they differ is not traced).
#[test]
fn torus_box_corner_on_both() {
    let s = case(
        "torus_box_corner",
        &[("edges", text("corner")), ("r", Value::Num(0.5))],
    );
    assert_eq!(s.pin.outcome.name, "valid", "{}", s.json(false).line());
    assert_eq!(
        s.standing,
        Standing::BodiesDiffer,
        "{}",
        s.json(false).line()
    );
}
