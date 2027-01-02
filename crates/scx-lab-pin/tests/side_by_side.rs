// Written for solidcorex. Apache-2.0.
//! The bundled cases built on scx and on the pin, side by side (PF5730): the mapping of the
//! host calls onto the pin's API, the pin's body read into scx, and the standing a sweep sorts
//! on. The pin's answers below were recorded on the pin 12-19 (bbb1e5b47b).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::{Brep, EdgeId};
use scx_lab::case::{Edges, Node, Value};
use scx_lab::json::Json;
use scx_lab::pin::{Allowance, compare_within};
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::side::Read;
use scx_lab_pin::{Bodies, Made, SideBySide, Standing, compare_point, edges};
use scx_num::budget::Budget;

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
    compare_point(&source, &point, Mode::Prove, Scope::Full, &|| 0.0).unwrap()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// Two crossed cylinders united: both kernels build the same body, edge for edge within the
/// two resolutions, with the same counts, kinds and volume.
#[test]
fn crossed_cylinders_united_agree() {
    let s = case("two_cylinders", &[("blend", text("none"))]);
    assert_eq!(s.standing, Standing::Agree, "{}", s.json(false).line());
    assert_eq!(s.pin.outcome.name, "valid");
    assert_eq!(s.pin.counts, Some([5, 6, 4]));
    assert_eq!(s.scx.modes[0].counts, Some([5, 6, 4]));
    assert_eq!(s.pin.surfaces, s.scx.modes[0].surfaces);
    let (a, b) = (
        s.scx.modes[0].volume.unwrap().0,
        s.pin.volume.clone().unwrap().unwrap(),
    );
    // both integrated to 1e-10 relative
    assert!((a - b).abs() <= 4e-10 * a, "{a} {b}");
    let diff = s.diff.as_ref().unwrap().as_ref().unwrap();
    assert!(diff.holds());
}

/// The joint rounded: every edge pairs within reach and the counts agree, but the pin's
/// round face reads into scx as its NURBS form, where scx's is procedural: kinds differ.
#[test]
fn crossed_cylinders_rounded_differ_only_by_the_round_faces_kind() {
    let s = case(
        "two_cylinders",
        &[("blend", text("round")), ("size", Value::Num(0.1))],
    );
    assert_eq!(
        s.standing,
        Standing::KindsDiffer,
        "{}",
        s.json(false).line()
    );
    let diff = s.diff.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(diff.counts, [[6, 8, 5], [6, 8, 5]]);
    // every edge proved within reach of one of the other's, one to one
    assert!(diff.proved_covers_both(), "{}", diff.json().line());
    assert_eq!(edges(diff), "proved");
    assert_eq!(diff.surfaces[0].get("procedural"), Some(&1));
    assert_eq!(diff.surfaces[1].get("nurbs"), Some(&1));
    // the pin's own record names the face a blend surface
    assert_eq!(s.pin.surfaces.get("procedural"), Some(&1));
    assert!(matches!(s.pin.read, Some(Read::Opened(_))));
}

/// The sphere's seam 30 degrees round from the box's face: scx builds the round, the pin refuses
/// it at the round (node 3) with `NoRoomBecause`.
#[test]
fn a_seam_at_30_degrees_is_built_by_scx_alone() {
    let s = case(
        "sphere_box",
        &[("angle", Value::Num(30.0)), ("blend", text("round"))],
    );
    assert_eq!(s.standing, Standing::ScxOnly, "{}", s.json(false).line());
    let n = s.pin.not_made.as_ref().unwrap();
    assert_eq!(
        (n.node, n.kind.as_str(), n.name.as_str()),
        (3, "pin", "NoRoomBecause")
    );
    assert_eq!(s.pin.outcome.rank, 0);
}

/// A viewer's per-edit ask (`--check feature`, row PF5778): scx's shown body checked at
/// Feature, every test but the face pairs, beside the pin's own check. On the case lab's
/// default sphere round (clean under both scopes) the standing, the bodies' comparison and
/// both verdicts are the Full comparison's; the JSON names the scope asked.
#[test]
fn a_feature_check_compares_as_the_full_one_on_a_clean_round() {
    let path = format!(
        "{}/../scx-lab/cases/sphere_box.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let full = compare_point(&source, &Point::new(), Mode::Sample, Scope::Full, &|| 0.0).unwrap();
    let feature = compare_point(
        &source,
        &Point::new(),
        Mode::Sample,
        Scope::Feature,
        &|| 0.0,
    )
    .unwrap();
    assert_eq!(
        full.standing,
        feature.standing,
        "{}",
        feature.json(false).line()
    );
    let valid = |s: &SideBySide| s.json(false).get("valid").cloned().unwrap();
    let (vf, vg) = (valid(&full), valid(&feature));
    assert_eq!(vf.get("check"), Some(&Json::Str("full".to_string())));
    assert_eq!(vg.get("check"), Some(&Json::Str("feature".to_string())));
    for side in ["scx", "pin"] {
        assert_eq!(vf.get(side), Some(&Json::Bool(true)), "{side}");
        assert_eq!(vf.get(side), vg.get(side), "{side}");
    }
    let volume = |s: &SideBySide| {
        s.json(false)
            .get("scx")
            .and_then(|m| m.get("volume"))
            .cloned()
    };
    assert!(volume(&full).is_some());
    assert_eq!(volume(&full), volume(&feature));
    // both comparisons made (not two failures standing alike), with the same verdict
    let verdict = |s: &SideBySide| {
        assert!(matches!(s.diff, Some(Ok(_))), "{}", s.json(false).line());
        s.json(false)
            .get("diff")
            .and_then(|d| d.get("verdict"))
            .cloned()
    };
    assert!(verdict(&full).is_some());
    assert_eq!(verdict(&full), verdict(&feature));
}

/// The JSON a viewer reads: both sides, the diff and the standing, and the two bodies' text
/// records when asked.
#[test]
fn the_json_carries_both_sides_and_the_bodies_when_asked() {
    let s = case("two_cylinders", &[("blend", text("none"))]);
    let j = s.json(true);
    for key in [
        "case",
        "params",
        "mode",
        "scx",
        "pin",
        "diff",
        "diff_bodies",
        "edges",
        "valid",
        "volume_gap",
        "pin_vs_scx",
        "bodies",
    ] {
        assert!(j.get(key).is_some(), "no {key}");
    }
    assert_eq!(j.get("pin_vs_scx"), Some(&Json::Str("agree".to_string())));
    let bodies = j.get("bodies").unwrap();
    for side in ["scx", "pin"] {
        assert!(
            matches!(bodies.get(side), Some(Json::Str(t)) if !t.is_empty()),
            "{side}"
        );
    }
    assert!(s.json(false).get("bodies").is_none());
}

/// t2 1218zzDM: the same bodies compared with no work to spend prove no pair; the kinds fail
/// first and leave the moved, extra and unresolved lists empty, so the lists alone would read
/// as "only the kinds differ". The standing reads the proved pairing instead.
#[test]
fn kinds_differ_needs_the_edges_proved() {
    let s = case(
        "two_cylinders",
        &[("blend", text("round")), ("size", Value::Num(0.1))],
    );
    let (Some(scx), Some(Read::Opened(pin))) = (&s.scx_body, &s.pin.read) else {
        panic!("{}", s.json(false).line());
    };
    let c = compare_within(scx, pin, Allowance::NONE, &mut Budget::new(0)).unwrap();
    assert!(c.moved.is_empty() && c.extra.is_empty() && c.unresolved.is_empty());
    assert_eq!(c.counts[0], c.counts[1]);
    assert_eq!(c.proved, 0);
    let valid = Made {
        made: true,
        valid: true,
    };
    assert_eq!(
        Standing::of(valid, valid, Bodies::Compared(&c)),
        Standing::BodiesDiffer
    );
    assert_eq!(edges(&c), "unresolved");
}

/// A lone sphere: the pin's native body has one edge (the seam, its poles collapsed); opened
/// in scx it has three (the seam and the two pole edges). The diff compares the opened body;
/// the native counts stay beside it.
#[test]
fn the_pin_keeps_its_native_counts_beside_the_opened_ones() {
    let source = "describe(\"ball\", \"a lone sphere\");\n\
        show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0));";
    let s = compare_point(source, &Point::new(), Mode::Prove, Scope::Full, &|| 0.0).unwrap();
    assert_eq!(s.pin.counts, Some([1, 1, 2]), "{}", s.json(false).line());
    let j = s.json(false);
    let opened = j.get("pin").and_then(|p| p.get("opened")).unwrap();
    assert_eq!(
        opened.get("edges"),
        Some(&Json::from(3usize)),
        "{}",
        j.line()
    );
    assert_eq!(
        j.get("diff_bodies"),
        Some(&Json::Str("scx_shown_vs_pin_opened".to_string()))
    );
    let diff = s.diff.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(diff.counts[1], [1, 3, 2]);
}

/// The comparison's parts timed by the caller's clock (row PF5877): with a clock reading 0,
/// 1, 2, ... each part takes one tick, and the point's JSON is the same as with a stopped
/// clock: time never reaches it.
#[test]
fn each_part_is_timed_by_the_callers_clock_and_never_reaches_the_point() {
    use scx_lab_pin::Timing;
    use scx_lab_pin::side::PinTiming;
    let n = std::sync::atomic::AtomicU32::new(0);
    let ticks = || f64::from(n.fetch_add(1, std::sync::atomic::Ordering::Relaxed));
    let source = "describe(\"ball\", \"a lone sphere\");\n\
        show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0));";
    let timed = compare_point(source, &Point::new(), Mode::Prove, Scope::Full, &ticks).unwrap();
    let still = compare_point(source, &Point::new(), Mode::Prove, Scope::Full, &|| 0.0).unwrap();
    assert_eq!(timed.json(true).line(), still.json(true).line());
    assert!(timed.json(true).get("timing").is_none());
    assert_eq!(
        timed.timing,
        Timing {
            scx: Some(scx_lab::run::Timing {
                build: 1.0,
                measure: 1.0,
                check: 1.0,
            }),
            pin: PinTiming {
                build: 1.0,
                check: 1.0,
                measure: 1.0,
                record: 1.0,
                // the pin's mesh and scx's check of its body are not asked here
                mesh: 0.0,
            },
            compare: 1.0,
            scx_check_of_pin: 0.0,
        }
    );
    // the program's comparison builds scx itself: its stages are there, at nought
    assert_eq!(
        still.timing,
        Timing {
            scx: Some(scx_lab::run::Timing {
                build: 0.0,
                measure: 0.0,
                check: 0.0,
            }),
            ..Timing::default()
        }
    );
    let j = timed.timing_json();
    assert_eq!(j.get("pin_record_s").and_then(Json::num), Some(1.0));
    assert_eq!(j.get("compare_s").and_then(Json::num), Some(1.0));
}

/// PF5926: the sphere-box round, where the pin cuts the rounds scx keeps whole (the pin
/// writes each rolling-ball round as NURBS pieces, three of the four cut in two; scx one
/// torus a side, whole since PF6154 turns the sphere's seam to the chain's corner). The face
/// lists differ (10 against 13 faces) but, faces joined across split edges, the ten patches agree, the pin's NURBS
/// rounds are recognised as scx's tori, and every crease piece is proved within reach (the
/// pin's corner edges within their stated tolerance): the same shape, split otherwise.
#[test]
fn the_sphere_box_round_is_the_same_shape_split_otherwise() {
    let s = case("sphere_box", &[]);
    assert_eq!(
        s.standing,
        Standing::SameShapeSplit,
        "{}",
        s.json(false).line()
    );
    let shape = s.shape.as_ref().unwrap().as_ref().unwrap();
    assert!(shape.same() && shape.split_differs());
    assert_eq!(shape.layouts.map(|l| l.faces), [10, 13]);
    assert_eq!(shape.layouts.map(|l| l.patches), [10, 10]);
    assert_eq!(shape.lone_patches, [0, 0]);
    assert_eq!(shape.pieces[0], shape.pieces[1]);
    assert_eq!(shape.proved, shape.pieces[0]);
    let j = s.json(false);
    assert_eq!(
        j.get("pin_vs_scx"),
        Some(&Json::Str("same_shape_split".to_string()))
    );
    assert!(j.get("shape").and_then(|x| x.get("patches")).is_some());
    // the lists alone still fail: the shape is read only past them
    assert!(!s.diff.as_ref().unwrap().as_ref().unwrap().holds());
}

/// The gate point `small_square_corner` (angle 315), where the seam runs through the box's
/// corner with a 0.5 mm round on a 4 mm box. The pin before 784a872481 was 7e-4 mm^3 over the
/// truth there (docs/12 `sphere-seam-at-box-corner-round-volume`); since then its round is
/// scx's (the volumes within 1e-10): the face lists still differ (the pin's 13 faces against
/// the truth's 10, its seam parting rounds) and the shape holds (row PF5975).
#[test]
fn the_seam_through_the_corner_is_the_same_shape_split() {
    let s = case(
        "sphere_box",
        &[
            ("angle", Value::Num(315.0)),
            ("fillet", Value::Num(0.5)),
            ("w", Value::Num(4.0)),
        ],
    );
    assert_eq!(
        s.standing,
        Standing::SameShapeSplit,
        "{}",
        s.json(false).line()
    );
    let shape = s.shape.as_ref().unwrap().as_ref().unwrap();
    assert!(shape.same(), "{}", shape.json().line());
}

/// A real difference at the seam's corner stays `bodies_differ` (PF6327). Point
/// `edges_all_seam_corner` (PF6218): a 6 mm square box turned 45 degrees so the sphere's seam
/// runs through an upright edge, every edge rounded 1 in one blend. scx builds the truth,
/// 4302.054064896564 (an independent integral, docs/12
/// `pin-sphere-box-mixed-corner-not-rolled`); the pin fills each of the 4 corners where an
/// upright round meets the junction round with a patch about 0.029 mm^3 too full (4302.1696 at
/// pin 784a872481), so the patches do not pair up and the shapes are not the same.
///
/// Until pin 784a872481 this test used the gate point `small_square_corner` (angle 315, round
/// 0.5, 4 mm box), where the pin's corner on the seam was 6.7e-4 mm^3 off; the pin's #35498
/// ("a box corner on a sphere's seam is rounded like the corners off it") now builds scx's
/// shape there (volumes agree to 5e-11), a same shape split otherwise (`the_seam_through_the_corner_is_the_same_shape_split`).
#[test]
fn a_real_difference_at_the_corner_still_differs() {
    let s = case(
        "sphere_box",
        &[
            ("angle", Value::Num(45.0)),
            ("d", Value::Num(6.0)),
            ("w", Value::Num(6.0)),
            ("edges", text("all")),
            ("fillet", Value::Num(1.0)),
        ],
    );
    assert_eq!(
        s.standing,
        Standing::BodiesDiffer,
        "{}",
        s.json(false).line()
    );
    let shape = s.shape.as_ref().unwrap().as_ref().unwrap();
    assert!(!shape.same(), "{}", shape.json().line());
}

/// PF5895: the NURBS switch on both kernels. The sphere and the box, united with both inputs
/// converted first (scx: `nurbs_twin`; the pin: `turn_to_nurbs`): each side reports the
/// conversion of both inputs, every face exact, and the union's volume is the one built from
/// the analytic inputs.
#[test]
fn the_nurbs_switch_converts_the_final_operations_inputs_on_both_kernels() {
    let off = case("sphere_box", &[("blend", text("none"))]);
    let on = case(
        "sphere_box",
        &[("blend", text("none")), ("nurbs", text("on"))],
    );
    let pin = on.pin.nurbs.as_ref().unwrap();
    assert_eq!((pin.node, pin.inputs.len()), (2, 2), "{pin:?}");
    assert!(pin.exact(), "{pin:?}");
    let scx = on.scx.modes[0].nurbs.as_ref().unwrap();
    assert_eq!((scx.node, scx.inputs.len()), (2, 2), "{scx:?}");
    assert!(scx.exact(), "{scx:?}");
    assert!(off.pin.nurbs.is_none() && off.scx.modes[0].nurbs.is_none());
    let pin_volume = |s: &SideBySide| s.pin.volume.clone().unwrap().unwrap();
    let scx_volume = |s: &SideBySide| s.scx.modes[0].volume.unwrap().0;
    let v = pin_volume(&off);
    assert!(
        (pin_volume(&on) - v).abs() <= 1e-6 * v,
        "pin {} vs {v}",
        pin_volume(&on)
    );
    assert!(
        (scx_volume(&on) - v).abs() <= 1e-6 * v,
        "scx {} vs {v}",
        scx_volume(&on)
    );
    let j = on.json(false);
    for side in ["scx", "pin"] {
        assert!(j.get(side).and_then(|s| s.get("nurbs")).is_some(), "{side}");
    }
}

/// PF5895: `fillet_top` picks the box's four top edges by plane on the pin as on scx.
#[test]
fn fillet_top_is_picked_by_plane_on_the_pin() {
    let s = case(
        "sphere_box",
        &[("blend", text("none")), ("fillet_top", text("on"))],
    );
    assert!(s.pin.not_made.is_none(), "{}", s.json(false).line());
    assert!(
        s.scx.modes[0].not_made.is_none(),
        "{}",
        s.json(false).line()
    );
}

/// The round of `post_cross_cut_seam`: the pin records one of its three cylinders as a cone of
/// no angle, and the comparison names it a cylinder, as scx's reader opens it (PF6469).
#[test]
fn a_pin_cone_of_no_angle_is_a_cylinder() {
    let s = case(
        "post_cross_cut_seam",
        &[("blend", text("round")), ("r", Value::Num(1.0))],
    );
    assert_eq!(s.pin.surfaces.get("cone"), None);
    assert_eq!(s.pin.surfaces.get("cylinder"), Some(&3));
}

/// Brett's report 9d40ffe9 (PF7153): a block's cut corner, both corners rounded at 15. scx's
/// edge between the two rounds and the wall is on its own two cylinders; solidcore's stands
/// 2.4e-5 mm off them at its end (sampled apart from either kernel: 2.388e-5, its ends at
/// 0 and 2.388e-5), past the 1e-5 its body is built to and within the 4.9e-5 it states for the
/// edge. The comparison fails as before, both edges reported.
#[test]
fn the_edge_between_two_rounds_is_off_on_solidcores_side() {
    let path = format!(
        "{}/../scx-lab/cases/angled_corner_block.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let point: Point = [
        ("corner", text("round")),
        ("corner_size", Value::Num(15.0)),
        ("cut", text("round")),
        ("cut_size", Value::Num(15.0)),
        ("cut_angle", Value::Num(24.094842552110705)),
        ("hole", text("none")),
        ("side", text("none")),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    let s = compare_point(&source, &point, Mode::Sample, Scope::Feature, &|| 0.0).unwrap();
    let c = s.diff.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(c.verdict, scx_lab::pin::Verdict::Fails);
    assert_eq!(c.reach, 2e-5);
    let ([m], [x]) = (c.moved.as_slice(), c.extra.as_slice()) else {
        panic!("one edge a side: {}", c.json().line())
    };
    assert_eq!(m.off(), scx_lab::own::Off::Nearest, "{m:?}");
    assert_eq!(x.off(), scx_lab::own::Off::Edge, "{x:?}");
    let (scx, pin) = (m.own[0].unwrap(), m.own[1].unwrap());
    assert!(scx.upper < 1e-7, "{scx:?}");
    assert!(pin.lower <= 2.3881e-5 && pin.upper >= 2.3880e-5, "{pin:?}");
    assert!(pin.stated.unwrap() > pin.upper, "{pin:?}");
    // counted as a diagnostic, never as agreement
    assert_eq!(s.pin_edges_off(), [x.edge]);
    assert_ne!(s.standing, Standing::Agree);
}

/// `acid_7_holed_cone`'s round asks for the top's whole outline on both kernels, wherever the
/// holes have their seams (PF7688): every edge of the top face and no other. On the pin those are
/// six arcs of the rim and six of the holes, one of these in two halves where that hole's seam
/// faces the axis (`one_inside`); scx's draft parts more of the holes' arcs by itself.
#[test]
fn the_holed_cones_picks_cover_its_whole_top_outline_on_both_kernels() {
    let path = format!(
        "{}/../scx-lab/cases/acid_7_holed_cone.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let outline = |body: &Brep| -> Vec<EdgeId> {
        let top = scx_lab::hollow::faces_at(body, &[[0.0, 0.0, 200.0]]).unwrap();
        let face = body.face(top[0]).unwrap();
        let mut ids: Vec<_> = face.uses().map(|u| u.edge().id()).collect();
        ids.sort_unstable();
        ids
    };
    let halved = |body: &Brep| {
        body.vertices().any(|v| {
            let p = v.point();
            (p.x + 27.0).abs() < 1e-6 && p.y.abs() < 1e-6 && (p.z - 200.0).abs() < 1e-6
        })
    };
    for (seams, want) in [("outside", 12), ("one_inside", 13)] {
        for nurbs in ["off", "on"] {
            let point: Point = [("rounds", "yes"), ("seams", seams), ("nurbs", nurbs)]
                .map(|(k, v)| (k.to_string(), text(v)))
                .into();
            let case = scx_lab::load(&source, &point).unwrap();
            let node = case.shown().unwrap();
            let (body, picked) = scx_lab::run::blend_targets(&case, node, Mode::Sample)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert_eq!(picked, outline(&body), "scx, {seams}, nurbs {nurbs}");
            assert!(picked.len() >= want, "scx, {seams}, nurbs {nurbs}");
            assert!(seams == "outside" || halved(&body), "scx, nurbs {nurbs}");
            if nurbs == "on" {
                continue; // the pin's input is converted face by face, its edges the same
            }
            let Some(Node::Blend { body, from, .. }) = case.nodes.get(node) else {
                panic!("the last step is the round");
            };
            let [Edges::At { points }] = from.as_slice() else {
                panic!("the round takes the edges at points");
            };
            let mut before = case.clone();
            before.expects.clear();
            before.show = Some(*body);
            let Some(Read::Opened(body)) = scx_lab_pin::side::run(&before, &|| 0.0).read else {
                panic!("the pin's body before the round is not read, {seams}");
            };
            let picked = scx_lab::hollow::edges_at(&body, points).unwrap();
            assert_eq!(picked, outline(&body), "the pin, {seams}");
            assert_eq!(picked.len(), want, "the pin, {seams}");
            assert_eq!(halved(&body), seams == "one_inside", "the pin, {seams}");
        }
    }
}

/// A twin's operands are nets when the pin's operation gets them: the conversion is the last
/// step before it, and its report is read from the very bodies handed over. One twin each of a
/// round on a drafted or upright cylinder, of a bore's rim and of a chamfered cap: their
/// operands hold cylinders, which SolidCraft's import of a record would make cylinders again.
#[test]
fn a_twins_operands_reach_the_pins_operation_as_nets() {
    for (name, point) in [
        ("cylinder_out_of_nowhere", "design_nurbs"),
        ("cylinder_out_of_nowhere", "drafted_f2_9_nurbs"),
        ("post_cross_cut_seam", "ring_seam_83_nurbs"),
        ("angled_corner_block", "rim_chamfer_0_5_nurbs"),
    ] {
        let cases = format!("{}/../scx-lab/cases", env!("CARGO_MANIFEST_DIR"));
        let source = std::fs::read_to_string(format!("{cases}/{name}.rhai")).unwrap();
        let file = std::fs::read_to_string(format!("{cases}/{name}.points")).unwrap();
        let file = scx_lab::points::PointFile::parse(&file).unwrap();
        let p = file.get(point).unwrap();
        let case = scx_lab::load(&source, &p.values).unwrap();
        let run = scx_lab_pin::side::run(&case, &|| 0.0);
        let nurbs = run.nurbs.unwrap();
        assert!(nurbs.error.is_none() && !nurbs.inputs.is_empty(), "{point}");
        for input in &nurbs.inputs {
            let left = input
                .inexact
                .iter()
                .filter(|(_, why)| why == "left in its own form");
            assert_eq!(left.count(), 0, "{point}: {input:?}");
        }
    }
}

/// A wall picked by its name beside its round (#5054): both kernels are asked to move the wall alone, and
/// both leave the round its radius of 2. With the round asked too, both gave it 1.
#[test]
fn a_wall_picked_by_name_is_asked_without_its_round() {
    let path = format!(
        "{}/../scx-lab/tests/data/wall_beside_inside_round.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    for how in ["push", "offset"] {
        let point = Point::from([("how".to_string(), text(how))]);
        let s = compare_point(&source, &point, Mode::Prove, Scope::Full, &|| 0.0).unwrap();
        assert_eq!(
            s.standing,
            Standing::Agree,
            "{how}: {}",
            s.json(false).line()
        );
        for v in [
            s.scx.modes[0].volume.unwrap().0,
            s.pin.volume.clone().unwrap().unwrap(),
        ] {
            assert!((v - 121_529.302_9).abs() < 1e-4, "{how}: {v}");
        }
    }
}
