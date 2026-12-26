// Written for solidcorex. Apache-2.0.
//! `torus_groove_rim` with the sphere (PF6361), what its points file cannot hold: the face
//! split where the band between two rounds pinches to points (PF6363), and a volume held
//! tighter than the points' relative allowance (PF1992).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, FaceId, VertexId};
use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run_mode_body};
use scx_lab::{Point, load};
use scx_surface::Surface;

const CASE: &str = include_str!("../cases/torus_groove_rim.rhai");

/// The case at rs 10 and `more`, under Sample.
fn build(more: &[(&str, Value)]) -> (ModeReport, Option<Brep>) {
    let mut p: Point = more
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    p.insert("rs".to_string(), Value::Num(10.0));
    run_mode_body(&load(CASE, &p).unwrap_or_default(), Mode::Sample)
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The upper band's patches: the faces on the groove's torus (12, 5) above z = 0, those that
/// share an edge taken together (a seam does not split a patch), each as its faces' vertices.
fn band_patches(body: &Brep) -> Vec<BTreeSet<VertexId>> {
    let mut patches: Vec<(BTreeSet<FaceId>, BTreeSet<VertexId>)> = Vec::new();
    for f in body.faces() {
        let Surface::Torus(t) = f.surface() else {
            continue;
        };
        let on_groove = (t.major().mm() - 12.0).abs() < 1e-9 && (t.minor().mm() - 5.0).abs() < 1e-9;
        let corners: BTreeSet<VertexId> = f.uses().map(|u| u.start().id()).collect();
        let above = corners.iter().all(|&v| {
            body.vertex(v)
                .is_some_and(|v| v.point().to_array()[2] > 0.0)
        });
        if !on_groove || !above {
            continue;
        }
        let beside: BTreeSet<FaceId> = f
            .uses()
            .flat_map(|u| u.edge().uses().map(|w| w.face().id()).collect::<Vec<_>>())
            .collect();
        let mut one = (BTreeSet::from([f.id()]), corners);
        let mut rest = Vec::new();
        for p in patches {
            if p.0.is_disjoint(&beside) {
                rest.push(p);
            } else {
                one.0.extend(p.0);
                one.1.extend(p.1);
            }
        }
        rest.push(one);
        patches = rest;
    }
    patches.into_iter().map(|p| p.1).collect()
}

/// The junction rounded `rj` after the upper rim's round 1, clean, and its upper band.
fn after_rim_round(rj: f64) -> (Brep, Vec<BTreeSet<VertexId>>) {
    let (m, body) = build(&[
        ("blend", text("round")),
        ("rim_side", text("upper")),
        ("jblend", text("round")),
        ("rj", Value::Num(rj)),
    ]);
    assert!(m.unmet.is_empty() && m.outcome.rank >= 3, "rj {rj}: {m:?}");
    let body = body.unwrap_or_else(|| panic!("rj {rj}: no body"));
    let patches = band_patches(&body);
    (body, patches)
}

/// The two rounds' contacts on the torus meet at the four cube-face middles when the junction
/// round reaches 0.5: both are at tube angle 120 degrees there, (9.5, 4.330127) in (rho, z).
/// Between those points the band has width, so it is four patches, each touching its two
/// neighbours at a point and nowhere else. Just below, at 0.499, the band is one patch and no
/// vertex stands at the middles. The points file compares measures only. Four faces is the
/// right split: a face's inside is one connected piece, and the band's is four there (PF6363,
/// docs/12 `band-pinched-to-points-kept-as-one-face`: the pin keeps one).
#[test]
fn the_band_between_the_rounds_splits_where_it_pinches() {
    let (_, whole) = after_rim_round(0.499);
    assert_eq!(whole.len(), 1, "0.499: {whole:?}");

    let (body, patches) = after_rim_round(0.5);
    assert_eq!(patches.len(), 4, "0.5: {patches:?}");
    let mut touching: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, p) in patches.iter().enumerate() {
        for &v in p {
            touching.entry(v).or_default().push(i);
        }
    }
    touching.retain(|_, on| on.len() > 1);
    let z = 5.0 * 0.75_f64.sqrt();
    let mut middles = vec![[9.5, 0.0, z], [-9.5, 0.0, z], [0.0, 9.5, z], [0.0, -9.5, z]];
    let mut pairs = BTreeSet::new();
    for (&v, on) in &touching {
        assert_eq!(on.len(), 2, "{v:?} on {on:?}");
        let at = body.vertex(v).map(|v| v.point().to_array());
        let near =
            |q: &[f64; 3]| at.is_some_and(|p| p.iter().zip(q).all(|(a, b)| (a - b).abs() < 1e-4));
        let k = middles.iter().position(near);
        assert!(k.is_some(), "a contact at {at:?}, left {middles:?}");
        middles.remove(k.unwrap_or_default());
        pairs.insert(on.clone());
    }
    assert!(middles.is_empty(), "no contact at {middles:?}");
    // four different pairs of four patches, each patch in two: the ring
    assert_eq!(pairs.len(), 4, "{pairs:?}");
    for i in 0..4 {
        assert_eq!(pairs.iter().filter(|p| p.contains(&i)).count(), 2);
    }
}

/// The lower rim chamfered 1 and held to it leaves the torus a band 0.0054 wide at the cube faces'
/// middles, so the junction's round of 0.1 starts off it, on the chamfer: refused by name until a
/// concave round goes on over a held chamfer (row PF8170). With the chamfer held at one station
/// only the band was wider, and the round was built on that wrong chamfer.
#[test]
fn a_junction_round_wider_than_the_band_a_held_chamfer_leaves_is_refused_by_name() {
    let (m, _) = build(&[
        ("blend", text("chamfer")),
        ("rim_side", text("lower")),
        ("jblend", text("round")),
        ("junction", text("lower")),
        ("rj", Value::Num(0.1)),
    ]);
    assert_eq!(m.outcome.name, "blend_unrolled", "{m:?}");
}

/// The lower rim chamfered 1 with the sphere in the groove (PF6575): the body and its volume.
fn lower_rim_chamfer() -> f64 {
    let (m, _) = build(&[("blend", text("chamfer")), ("rim_side", text("lower"))]);
    assert!(m.unmet.is_empty() && m.outcome.rank >= 3, "{m:?}");
    m.volume.map_or(f64::NAN, |(v, _)| v)
}

/// Ruling D59 at every station, the arcs mitred: 29.65170 removed from 6545.677824. Two
/// derivations free of either kernel: sections square to the edge swept along it (PF5934, both
/// rims 59.30340), and the chamfer as a height field over the torus, integrated in polar
/// coordinates (29.64993, 29.65192, 29.65172, 29.65165 at 12, 24, 48 and 72 panels).
#[test]
fn the_lower_rim_chamfer_holds_its_distance_at_every_station() {
    let (v, truth) = (lower_rim_chamfer(), 6_516.026_124);
    assert!((v - truth).abs() < 2e-4, "{v}, not {truth}");
}
