// Written for solidcorex. Apache-2.0.
//! The rig's traced calls through scx, on closed forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI, TAU};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_rig::json::parse;
use scx_rig::ops::run;
use scx_rig::{Land, Operand};

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The traced call `op` with the JSON `params` on `inputs` (scx's own bodies).
fn go(op: &str, params: &str, inputs: &[&Brep]) -> Result<Brep, Land> {
    let doc = Document::default();
    let ins: Vec<Operand<'_>> = inputs.iter().map(|b| Operand::built(b)).collect();
    let p = parse(params).unwrap();
    run(op, &p, &ins, &mut PlainCx::new().cx(&doc)).map(|r| r.body)
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() < 1e-6 * want.abs(),
        "{got} against {want}"
    );
}

fn line(a: [f64; 3], b: [f64; 3]) -> String {
    format!(
        r#"{{"line": {{"start": [{:?}, {:?}, {:?}], "end": [{:?}, {:?}, {:?}]}}}}"#,
        a[0], a[1], a[2], b[0], b[1], b[2]
    )
}

/// The square `[o, o + s]^2` at height `z`, as four lines.
fn square(o: f64, s: f64, z: f64) -> Vec<String> {
    let p = [[o, o], [o + s, o], [o + s, o + s], [o, o + s]];
    (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            line([a[0], a[1], z], [b[0], b[1], z])
        })
        .collect()
}

fn list(items: &[String]) -> String {
    format!("[{}]", items.join(", "))
}

fn extrude(profile: &[String], distance: f64) -> String {
    format!(
        r#"{{"cap": true, "corner": "curvature", "direction": [0.0, 0.0, 1.0],
        "distance": {distance:?}, "draft": 0.0, "profile": {}}}"#,
        list(profile)
    )
}

#[test]
fn a_square_extruded_is_its_prism() {
    let b = go("extrude", &extrude(&square(0.0, 10.0, 0.0), 5.0), &[]).unwrap();
    close(volume(&b), 500.0);
}

#[test]
fn a_square_in_a_square_extrudes_as_the_ring_between_them() {
    let mut p = square(0.0, 10.0, 0.0);
    p.extend(square(3.0, 4.0, 0.0));
    let b = go("extrude", &extrude(&p, 2.0), &[]).unwrap();
    close(volume(&b), 2.0 * (100.0 - 16.0));
}

/// `untrim_face` (`surfaces/cov-untrim-solid-top-face-copied-out`'s shape): the top face of a
/// square ring (10 x 10 less a 4 x 4 hole, height 2), its hole taken away and copied out, is
/// the one whole square face with its 4 outer edges. In place in the solid is not mapped.
#[test]
fn a_square_rings_top_face_untrimmed_is_its_whole_square() {
    let mut p = square(0.0, 10.0, 0.0);
    p.extend(square(3.0, 4.0, 0.0));
    let ring = go("extrude", &extrude(&p, 2.0), &[]).unwrap();
    let call = |in_place: bool| {
        format!(
            r#"{{"face": {{"kind": "face", "picked": [{{"at": [], "index": 99}}],
            "points": [[1.0, 1.0, 2.0]], "tolerance": 0.1}}, "holes": null,
            "in_place": {in_place}, "outer": false}}"#
        )
    };
    let b = go("untrim_face", &call(false), &[&ring]).unwrap();
    assert_eq!(b.faces().count(), 1);
    assert_eq!(b.edges().count(), 4);
    assert!(matches!(
        go("untrim_face", &call(true), &[&ring]),
        Err(Land::Unsupported(_))
    ));
}

/// `extend_sheet` (`surfaces/cov-extend-*`'s call): that whole square sheet, its edge on
/// `x = 10` grown 5 outward, reaches `x = 15` over the same `y` span and stays one face.
#[test]
fn a_square_sheets_edge_extended_moves_out_by_its_distance() {
    let mut p = square(0.0, 10.0, 0.0);
    p.extend(square(3.0, 4.0, 0.0));
    let ring = go("extrude", &extrude(&p, 2.0), &[]).unwrap();
    let face = r#"{"face": {"kind": "face", "picked": [{"at": [], "index": 99}],
        "points": [[1.0, 1.0, 2.0]], "tolerance": 0.1}, "holes": null, "in_place": false,
        "outer": false}"#;
    let sheet = go("untrim_face", face, &[&ring]).unwrap();
    let call = |how: &str| {
        format!(
            r#"{{"distance": 5.0, "edge": {{"kind": "edge", "picked": [{{"at": [[10.0, 0.0, 2.0],
            [10.0, 10.0, 2.0]], "index": 99}}], "points": [[10.0, 5.0, 2.0]],
            "tolerance": 0.5}}, "how": "{how}"}}"#
        )
    };
    let b = go("extend_sheet", &call("natural"), &[&sheet]).unwrap();
    assert_eq!(b.faces().count(), 1);
    let xs: Vec<f64> = b.edges().map(|e| e.start().point().x).collect();
    close(xs.iter().copied().fold(f64::MIN, f64::max), 15.0);
    assert!(matches!(
        go("extend_sheet", &call("sideways"), &[&sheet]),
        Err(Land::Input(_))
    ));
}

/// `screw_sweep` (`sweeps/3862`'s shape): a 4 x 4 square wire in the xz half-plane, 20 to 24
/// from the z axis, carried 2 turns at pitch 8 (the wire's height 4 apart from the next coil),
/// a coil of volume `turns 2 pi 22 16` (Pappus for a screw motion of an axial section). A
/// tolerance not positive is not a well-formed call.
#[test]
fn a_square_wire_screwed_two_turns_is_its_coil() {
    let sq = [[20.0, -2.0], [24.0, -2.0], [24.0, 2.0], [20.0, 2.0]];
    let profile: Vec<String> = (0..4)
        .map(|i| {
            let (a, b) = (sq[i], sq[(i + 1) % 4]);
            line([a[0], 0.0, a[1]], [b[0], 0.0, b[1]])
        })
        .collect();
    let call = |tol: f64| {
        format!(
            r#"{{"direction": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0], "pitch": 8.0,
            "tolerance": {tol:?}, "turns": 2.0, "profile": {}}}"#,
            list(&profile)
        )
    };
    let b = go("screw_sweep", &call(1e-3), &[]).unwrap();
    close(volume(&b), 2.0 * TAU * 22.0 * 16.0);
    assert!(matches!(
        go("screw_sweep", &call(0.0), &[]),
        Err(Land::Input(_))
    ));
}

/// An open (uncapped) extrude: the walls alone. An open square of three sides extruded 5 is
/// three walls (no caps); a square closed but uncapped is a tube
/// of four walls; a profile with a gap is not one chain, not mapped yet.
#[test]
fn an_open_extrude_is_its_walls_as_a_sheet() {
    let open = |p: &[String], d: f64| extrude(p, d).replace(r#""cap": true"#, r#""cap": false"#);
    let sq = square(0.0, 10.0, 0.0);
    let b = go("extrude", &open(&sq[..3], 5.0), &[]).unwrap();
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (3, 10, 8)
    );
    let b = go("extrude", &open(&sq, -5.0), &[]).unwrap();
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (4, 12, 8)
    );
    let gap = [sq[0].clone(), sq[2].clone()];
    assert!(matches!(
        go("extrude", &open(&gap, 5.0), &[]),
        Err(Land::Unsupported(w)) if w == "extrude open several chains"
    ));
}

#[test]
fn a_whole_circle_extruded_is_its_cylinder() {
    let arc = format!(
        r#"{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [1.0, 2.0, 0.0], "radius": 3.0,
        "reference": [1.0, 0.0, 0.0], "start": 0.0, "end": {TAU:?}}}}}"#
    );
    let b = go("extrude", &extrude(&[arc], 4.0), &[]).unwrap();
    close(volume(&b), PI * 9.0 * 4.0);
}

#[test]
fn a_rectangle_revolved_whole_is_its_ring() {
    // the rectangle 8..12 x -1..1 in the x, z plane about z
    let p = list(&[
        line([8.0, 0.0, -1.0], [12.0, 0.0, -1.0]),
        line([12.0, 0.0, -1.0], [12.0, 0.0, 1.0]),
        line([12.0, 0.0, 1.0], [8.0, 0.0, 1.0]),
        line([8.0, 0.0, 1.0], [8.0, 0.0, -1.0]),
    ]);
    let whole = format!(
        r#"{{"angle": {TAU:?}, "cap": true, "direction": [0.0, 0.0, 1.0],
        "origin": [0.0, 0.0, 0.0], "profile": {p}}}"#
    );
    let want = PI * (144.0 - 64.0) * 2.0;
    close(volume(&go("revolve", &whole, &[]).unwrap()), want);
    let sixth = format!(
        r#"{{"angle": {FRAC_PI_3:?}, "cap": true, "direction": [0.0, 0.0, -1.0],
        "origin": [0.0, 0.0, 0.0], "profile": {p}}}"#
    );
    close(volume(&go("revolve", &sixth, &[]).unwrap()), want / 6.0);
}

/// An open (uncapped) revolve: the walls alone (`scx_make::revolve_open`). sweeps/4250's
/// stepped open profile turned whole is four walls, one per line; the rectangle turned a
/// sixth uncapped is a band of four walls open at its two ends; turned whole it stays the
/// closed ring (capped or not, the same solid).
#[test]
fn an_open_revolve_is_its_walls_as_a_sheet() {
    let rev = |p: &str, angle: f64| {
        format!(
            r#"{{"angle": {angle:?}, "cap": false, "direction": [0.0, 0.0, -1.0],
            "origin": [0.0, 0.0, 0.0], "profile": {p}}}"#
        )
    };
    let steps = list(&[
        line([10.0, 0.0, 0.0], [20.0, 0.0, 0.0]),
        line([20.0, 0.0, 0.0], [20.0, 0.0, 10.0]),
        line([20.0, 0.0, 10.0], [30.0, 0.0, 10.0]),
        line([30.0, 0.0, 10.0], [30.0, 0.0, 20.0]),
    ]);
    let b = go("revolve", &rev(&steps, TAU), &[]).unwrap();
    assert_eq!(b.faces().len(), 4);
    assert_eq!(b.shells().len(), 1);
    let rect = list(&[
        line([8.0, 0.0, -1.0], [12.0, 0.0, -1.0]),
        line([12.0, 0.0, -1.0], [12.0, 0.0, 1.0]),
        line([12.0, 0.0, 1.0], [8.0, 0.0, 1.0]),
        line([8.0, 0.0, 1.0], [8.0, 0.0, -1.0]),
    ]);
    let band = go("revolve", &rev(&rect, FRAC_PI_3), &[]).unwrap();
    assert_eq!(
        (
            band.faces().len(),
            band.edges().len(),
            band.vertices().len()
        ),
        (4, 12, 8)
    );
    close(
        volume(&go("revolve", &rev(&rect, TAU), &[]).unwrap()),
        PI * (144.0 - 64.0) * 2.0,
    );
}

/// An open (uncapped) sweep by the pin's routes: along two collinear lines, the profile's
/// walls along their one line (cov-sweep-line-along-a-line-plane: a line 10 long along 20,
/// one plane wall); round two quarter arcs of one circle about z, the profile turned about
/// that axis (757's slanted line, here round half a turn: half the frustum wall, one face);
/// along a bent path, the chain's walls mitred at the corner (KC-18, `sweep_point_path_open`).
#[test]
fn an_open_sweep_along_a_line_or_round_an_axis_is_its_walls() {
    let sweep = |profile: &str, path: &str| {
        format!(r#"{{"cap": false, "frame": "follow", "path": {path}, "profile": {profile}}}"#)
    };
    let strip = list(&[line([0.0; 3], [10.0, 0.0, 0.0])]);
    let up = list(&[
        line([0.0; 3], [0.0, 0.0, 5.0]),
        line([0.0, 0.0, 5.0], [0.0, 0.0, 20.0]),
    ]);
    let b = go("sweep", &sweep(&strip, &up), &[]).unwrap();
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (1, 4, 4)
    );
    let quarter = |start: f64| {
        format!(
            r#"{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [0.0, 0.0, 0.0], "radius": 20.0,
            "reference": [1.0, 0.0, 0.0], "start": {start:?}, "end": {:?}}}}}"#,
            start + FRAC_PI_2
        )
    };
    let round = list(&[quarter(0.0), quarter(FRAC_PI_2)]);
    let slant = list(&[line([20.0, 0.0, 0.0], [30.0, 0.0, 10.0])]);
    let b = go("sweep", &sweep(&slant, &round), &[]).unwrap();
    assert_eq!(b.faces().len(), 1);
    let bent = list(&[
        line([0.0; 3], [0.0, 0.0, 5.0]),
        line([0.0, 0.0, 5.0], [5.0, 0.0, 10.0]),
    ]);
    // any other path: the chain's walls along it (KC-18), one face a piece, mitred
    let b = go("sweep", &sweep(&strip, &bent), &[]).unwrap();
    assert_eq!(b.faces().len(), 2);
}

fn round(centre: [f64; 3], axis: [f64; 3], reference: [f64; 3], r: f64) -> String {
    format!(
        r#"{{"arc": {{"axis": {axis:?}, "center": {centre:?}, "radius": {r:?},
        "reference": {reference:?}, "start": 0.0, "end": {TAU:?}}}}}"#
    )
}

/// sweeps/2667: a half disc whose arc's ends and centre all lie on the axis is read in its
/// plane by the arc's middle, and turns whole to its ball.
#[test]
fn a_half_disc_on_its_axis_revolves_to_its_ball() {
    let arc = r#"{"arc": {"axis": [0.0, -1.0, 0.0], "center": [0.0, 0.0, 0.0], "radius": 6.0,
        "reference": [1.0, 0.0, 0.0], "start": -1.5707963267948966, "end": 1.5707963267948966}}"#;
    let p = list(&[arc.to_owned(), line([0.0, 0.0, 6.0], [0.0, 0.0, -6.0])]);
    let whole = format!(
        r#"{{"angle": {TAU:?}, "cap": true, "direction": [0.0, 0.0, -1.0],
        "origin": [0.0, 0.0, 0.0], "profile": {p}}}"#
    );
    close(
        volume(&go("revolve", &whole, &[]).unwrap()),
        4.0 / 3.0 * PI * 216.0,
    );
}

/// sweeps/2820: a ring swept along a line, a quarter arc and a line (Pappus: the area times
/// the path's length).
#[test]
fn a_ring_sweeps_along_lines_and_an_arc() {
    let profile = list(&[
        round([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0),
        round([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0], 3.0),
    ]);
    let arc = r#"{"arc": {"axis": [0.0, 1.0, 0.0], "center": [20.0, 0.0, 30.0], "radius": 20.0,
        "reference": [-1.0, 0.0, 0.0], "start": 0.0, "end": 1.5707963267948966}}"#;
    let path = list(&[
        line([0.0, 0.0, 0.0], [0.0, 0.0, 30.0]),
        arc.to_owned(),
        line([20.0, 0.0, 50.0], [50.0, 0.0, 50.0]),
    ]);
    let p = format!(r#"{{"cap": true, "frame": "follow", "path": {path}, "profile": {profile}}}"#);
    let length = 60.0 + 10.0 * PI;
    close(volume(&go("sweep", &p, &[]).unwrap()), PI * 16.0 * length);
}

/// SolidCraft `a_sweep_round_a_circle_edge_begun_at_a_joint_of_its_pieces_builds`
/// (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`, row PF3060): a 12 x 24 rectangle
/// square to a rim of four quarter arcs of one circle, swept round it following the path, is
/// the pin's rotational sweep (`sweep_placed`'s arc route): the ring of two cylinders and two
/// flat rings, 4 faces, not a column of walls per arc; its volume by Pappus.
#[test]
fn a_sweep_round_four_arcs_of_one_circle_makes_whole_walls() {
    let quarter = |j: u32| {
        let start = f64::from(j) * FRAC_PI_2;
        format!(
            r#"{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [0.0, 0.0, 30.0], "radius": 60.0,
            "reference": [1.0, 0.0, 0.0], "start": {start:?}, "end": {:?}}}}}"#,
            start + FRAC_PI_2
        )
    };
    let path = list(&(1..5).map(quarter).collect::<Vec<_>>());
    let c = [[48.0, 30.0], [60.0, 30.0], [60.0, 54.0], [48.0, 54.0]];
    let profile = list(
        &(0..4)
            .map(|i| {
                let (a, b) = (c[i], c[(i + 1) % 4]);
                line([0.0, a[0], a[1]], [0.0, b[0], b[1]])
            })
            .collect::<Vec<_>>(),
    );
    let p = format!(r#"{{"cap": true, "frame": "follow", "path": {path}, "profile": {profile}}}"#);
    let b = go("sweep", &p, &[]).unwrap();
    assert_eq!(b.faces().len(), 4);
    close(volume(&b), TAU * 54.0 * 12.0 * 24.0);
}

/// The two quarters meet tangentially at (0, 60). Turning both about the first
/// axis would put the end at (-60, 0) instead of (-60 + gap, gap).
#[test]
fn a_sweep_keeps_two_arcs_with_axes_half_a_zone_apart() {
    let gap = 5e-6;
    let z = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let path = list(&[
        arc_json([0.0; 3], z, x, 60.0, 0.0, FRAC_PI_2),
        arc_json([0.0, gap, 0.0], z, x, 60.0 - gap, FRAC_PI_2, PI),
    ]);
    let a = [60.0, 0.0, 0.0];
    let b = [60.0, 0.0, 3.0];
    let c = [64.0, 0.0, 3.0];
    let d = [64.0, 0.0, 0.0];
    for cap in [false, true] {
        let mut sides = vec![line(a, b)];
        if cap {
            sides.extend([line(b, c), line(c, d), line(d, a)]);
        }
        let profile = list(&sides);
        let p = format!(r#"{{"cap":{cap},"frame":"follow","path":{path},"profile":{profile}}}"#);
        let body = go("sweep", &p, &[]).unwrap();
        assert!(
            body.vertices().any(|v| {
                let p = v.point();
                (p.x + 60.0 - gap).abs() < 1e-9 && (p.y - gap).abs() < 1e-9
            }),
            "cap={cap}"
        );
    }
}

/// ladder 003: a disc swept along a planar cubic Bezier (Sampled, `Owed::PathSkin`), within
/// the skin's accuracy of Pappus.
#[test]
fn a_disc_sweeps_along_a_bezier() {
    let path = r#"[{"nurbs": {"degree": 3, "knots": [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        "points": [[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 20.0, 1.0], [20.0, 0.0, 20.0, 1.0],
        [20.0, 0.0, 40.0, 1.0]]}}]"#;
    let profile = list(&[round([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.0)]);
    let p = format!(r#"{{"cap": true, "frame": "follow", "path": {path}, "profile": {profile}}}"#);
    let v = volume(&go("sweep", &p, &[]).unwrap());
    let want = PI * 4.0 * 46.220_575_543;
    assert!((v - want).abs() < 1e-4 * want, "{v} against {want}");
}

/// sweeps/1269: a disc carried as drawn (`frame: translate`) along a slanted line is the
/// oblique cylinder of the disc's area times the height.
#[test]
fn a_translated_disc_along_a_slant_is_its_oblique_cylinder() {
    let profile = list(&[round([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0)]);
    let path = list(&[line([0.0, 0.0, 0.0], [20.0, 0.0, 20.0])]);
    let p =
        format!(r#"{{"cap": true, "frame": "translate", "path": {path}, "profile": {profile}}}"#);
    close(volume(&go("sweep", &p, &[]).unwrap()), PI * 25.0 * 20.0);
}

#[test]
fn a_sphere_less_a_box_corner_is_seven_eighths() {
    let s = go(
        "make_sphere",
        r#"{"center": [0.0, 0.0, 0.0], "radius": 2.0}"#,
        &[],
    )
    .unwrap();
    let corner = go("extrude", &extrude(&square(0.0, 5.0, 0.0), 5.0), &[]).unwrap();
    let b = go("boolean", r#"{"op": "subtract"}"#, &[&s, &corner]).unwrap();
    close(volume(&b), 4.0 / 3.0 * PI * 8.0 * 7.0 / 8.0);
}

#[test]
fn an_op_with_no_scx_mapping_names_itself() {
    assert_eq!(
        go("no_such_op", "{}", &[]).err(),
        Some(Land::Unsupported("op no_such_op".into()))
    );
}

/// The cube `[0, 10]^3`.
fn cube() -> Brep {
    go("extrude", &extrude(&square(0.0, 10.0, 0.0), 10.0), &[]).unwrap()
}

#[test]
fn an_edge_picked_by_its_ends_on_a_built_body_is_rounded() {
    let c = cube();
    let p = r#"{"edges": {"kind": "edge", "picked": [{"at": [[10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0]], "index": 99}], "points": [[10.0, 5.0, 10.0]], "tolerance": 0.5},
        "kind": "round", "sizes": [1.0]}"#;
    let b = go("blend_dropping", p, &[&c]).unwrap();
    close(volume(&b), 1000.0 - (1.0 - FRAC_PI_4) * 10.0);
    let nowhere = r#"{"edges": {"kind": "edge", "picked": [{"at": [[1.0, 1.0, 1.0],
        [2.0, 2.0, 2.0]], "index": 0}], "points": [], "tolerance": 0.5},
        "kind": "round", "sizes": [1.0]}"#;
    assert_eq!(
        go("blend_dropping", nowhere, &[&c]).err(),
        Some(Land::Input("blend_dropping: no edge at its place".into()))
    );
}

#[test]
fn a_cube_shelled_open_at_its_top_face_picked_by_a_point_is_its_wall() {
    let c = cube();
    let p = r#"{"open_faces": {"kind": "face", "picked": [{"at": [], "index": 99}],
        "points": [[5.0, 5.0, 10.0]], "tolerance": 0.1}, "thickness": -1}"#;
    let b = go("shell", p, &[&c]).unwrap();
    close(volume(&b), 1000.0 - 8.0 * 8.0 * 9.0);
}

#[test]
fn a_closed_cube_stitched_stays_the_cube() {
    let b = go("stitch", r#"{"tolerance": 0.0002}"#, &[&cube()]).unwrap();
    close(volume(&b), 1000.0);
    assert_eq!(
        go("stitch", "{}", &[&cube()]).err(),
        Some(Land::Input("stitch: tolerance".into()))
    );
}

#[test]
fn two_squares_lofted_at_degree_one_are_their_frustum() {
    let sections = list(&[list(&square(0.0, 2.0, 0.0)), list(&square(-1.0, 4.0, 3.0))]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    // h / 3 (A1 + A2 + sqrt(A1 A2))
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        3.0 / 3.0 * (4.0 + 16.0 + 8.0),
    );
    // as the pin's skin: two sections of as many curves each are ruled whatever the degree
    // asked, the degree across them at most one less than their count
    let p = format!(r#"{{"cap": true, "degree": 3, "sections": {sections}}}"#);
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        3.0 / 3.0 * (4.0 + 16.0 + 8.0),
    );
}

#[test]
fn json_text_reads_as_the_record_tree_reads_it() {
    use scx_import_sc::Value;
    let v = parse(r#" {"b": [1, -2, 0.5e1, "xé\n"], "a": null, "c": true} "#).unwrap();
    let o = v.as_object().unwrap();
    assert_eq!(o.keys().collect::<Vec<_>>(), ["a", "b", "c"]);
    assert_eq!(
        o.get("b").unwrap().as_array().unwrap(),
        [
            Value::Unsigned(1),
            Value::Negative(-2),
            Value::Float(5.0),
            Value::Text("x\u{e9}\n".into())
        ]
    );
    assert!(parse(r#"{"a": 1, "a": 2}"#).is_err());
    assert!(parse("[1, 2").is_err());
    assert!(parse("1 2").is_err());
}

fn drafted(profile: &[String], distance: f64, draft: f64, corner: &str) -> String {
    format!(
        r#"{{"cap": true, "corner": "{corner}", "direction": [0.0, 0.0, 1.0],
        "distance": {distance:?}, "draft": {draft:?}, "profile": {}}}"#,
        list(profile)
    )
}

/// The square of side `s` drafted `h` high with its sides moving `t` per unit height (inward
/// for `t > 0`), sharp corners: `int_0^h (s - 2 t z)^2 dz`.
fn square_frustum(s: f64, h: f64, t: f64) -> f64 {
    s * s * h - 2.0 * s * t * h * h + 4.0 / 3.0 * t * t * h * h * h
}

#[test]
fn a_square_drafted_inward_is_its_frustum_for_every_corner_rule() {
    let th = 5f64.to_radians();
    for corner in ["curvature", "tangent", "round"] {
        let b = go(
            "extrude",
            &drafted(&square(0.0, 10.0, 0.0), 5.0, th, corner),
            &[],
        )
        .unwrap();
        close(
            volume(&b),
            square_frustum(10.0, 5.0, scx_num::fmath::tan(th)),
        );
    }
}

#[test]
fn a_square_drafted_outward_keeps_or_rounds_its_corners_by_the_rule() {
    let (th, s, h) = (-5f64.to_radians(), 10.0, 5.0);
    let t = scx_num::fmath::tan(th.abs());
    for corner in ["curvature", "tangent"] {
        let b = go(
            "extrude",
            &drafted(&square(0.0, s, 0.0), h, th, corner),
            &[],
        )
        .unwrap();
        close(volume(&b), square_frustum(s, h, -t));
    }
    // round: the section at z is the square grown by d = t z with quarter circles at the
    // corners, area s^2 + 4 s d + pi d^2
    let b = go(
        "extrude",
        &drafted(&square(0.0, s, 0.0), h, th, "round"),
        &[],
    )
    .unwrap();
    close(
        volume(&b),
        s * s * h + 2.0 * s * t * h * h + PI * t * t * h * h * h / 3.0,
    );
}

#[test]
fn a_circle_drafted_inward_is_its_cone_frustum() {
    let (r, h, th) = (6.0, 4.0, 10f64.to_radians());
    let c = r#"{"arc": {"center": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": 6.0,
        "reference": [1.0, 0.0, 0.0], "start": 0.0, "end": 6.283185307179586}}"#;
    let b = go(
        "extrude",
        &drafted(&[c.to_owned()], h, th, "curvature"),
        &[],
    )
    .unwrap();
    let r1 = r - h * scx_num::fmath::tan(th);
    close(volume(&b), PI * h * (r * r + r * r1 + r1 * r1) / 3.0);
}

#[test]
fn a_drafted_profile_of_two_loops_is_refused_as_the_pin_refuses_it() {
    let mut p = square(0.0, 10.0, 0.0);
    p.extend(square(20.0, 10.0, 0.0));
    let e = go("extrude", &drafted(&p, 5.0, 0.1, "curvature"), &[]).unwrap_err();
    assert_eq!(
        e,
        Land::Refused("extrude_draft_profile_not_one_loop".into())
    );
    let e = go(
        "extrude",
        &drafted(&square(0.0, 10.0, 0.0), -5.0, 0.1, "curvature"),
        &[],
    );
    assert!(matches!(e, Err(Land::Input(_))), "{e:?}");
    let e = go(
        "extrude",
        &drafted(&square(0.0, 10.0, 0.0), 5.0, 0.1, "bevel"),
        &[],
    );
    assert!(matches!(e, Err(Land::Input(_))), "{e:?}");
}

/// The pin's `extrude_draft_wall_closes` and `extrude_draft_ridge_on_far_end`: a 20 x 2 strip
/// leaning in so its long walls meet at or before the far end closes along its ridge, the
/// hip roof `V = b^2 (3a - b) / 12 t`. The pin refuses the ridge exactly at the far end
/// (`WallCloses`); scx builds it, the same solid at that height (research 78 §5).
#[test]
fn a_strip_drafted_until_its_long_walls_meet_is_its_hip_roof() {
    let strip = [
        line([0.0, 0.0, 0.0], [20.0, 0.0, 0.0]),
        line([20.0, 0.0, 0.0], [20.0, 2.0, 0.0]),
        line([20.0, 2.0, 0.0], [0.0, 2.0, 0.0]),
        line([0.0, 2.0, 0.0], [0.0, 0.0, 0.0]),
    ];
    let roof = |t: f64| 4.0 * (3.0 * 20.0 - 2.0) / (12.0 * t);
    let th = 10f64.to_radians();
    let b = go("extrude", &drafted(&strip, 10.0, th, "curvature"), &[]).unwrap();
    close(volume(&b), roof(scx_num::fmath::tan(th)));
    let th = scx_num::fmath::atan(0.1);
    let b = go("extrude", &drafted(&strip, 10.0, th, "curvature"), &[]).unwrap();
    close(volume(&b), roof(scx_num::fmath::tan(th)));
}

fn circle(r: f64, z: f64) -> String {
    format!(
        r#"{{"arc": {{"center": [0.0, 0.0, {z:?}], "axis": [0.0, 0.0, 1.0],
        "reference": [1.0, 0.0, 0.0], "radius": {r:?}, "start": 0.0, "end": {TAU:?}}}}}"#
    )
}

#[test]
fn two_whole_circles_lofted_are_their_frustum() {
    // a whole circle's points all lie on its plane: the section's plane is its axis's
    let sections = list(&[list(&[circle(2.0, 0.0)]), list(&[circle(1.0, 3.0)])]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    // pi h / 3 (r1^2 + r1 r2 + r2^2)
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        PI * 3.0 / 3.0 * (4.0 + 2.0 + 1.0),
    );
}

#[test]
fn a_section_in_no_plane_is_lofted_curve_by_curve() {
    // the second square's corner lifted: in no plane, so the loft takes the sections as
    // curves in space; capped, its end section has no plane cap, open it is a sheet
    let bent = list(&[
        line([0.0, 0.0, 3.0], [2.0, 0.0, 3.0]),
        line([2.0, 0.0, 3.0], [2.0, 2.0, 4.0]),
        line([2.0, 2.0, 4.0], [0.0, 2.0, 3.0]),
        line([0.0, 2.0, 3.0], [0.0, 0.0, 3.0]),
    ]);
    let sections = list(&[list(&square(0.0, 2.0, 0.0)), bent]);
    let open = format!(r#"{{"cap": false, "degree": 1, "sections": {sections}}}"#);
    assert!(go("loft", &open, &[]).is_ok());
    let capped = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    assert_eq!(
        go("loft", &capped, &[]).err(),
        Some(Land::Refused("loft_cap_off_plane".into()))
    );
}

#[test]
fn a_square_swept_through_three_stations_capped_is_its_prism() {
    // the pin's sweep_stations_prism through the rig: m holds the images of the axes
    let at = |z: f64| {
        format!(
            r#"{{"m": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], "t": [0.0, 0.0, {z:?}]}}"#
        )
    };
    let p = format!(
        r#"{{"ends": "capped", "profile": {}, "stations": [{}, {}, {}]}}"#,
        list(&square(-1.0, 2.0, 0.0)),
        at(0.0),
        at(5.0),
        at(10.0)
    );
    close(volume(&go("sweep_stations", &p, &[]).unwrap()), 40.0);
}

#[test]
fn ring_sections_loft_keep_their_hole() {
    // SolidCraft #1184: each section an outer circle and a hole drawn the other way
    // with the angle noise SolidCraft traced: whole turns a hair off
    let arc = |r: f64, z: f64, down: bool, start: f64, end: f64| {
        let axis = if down { -1.0 } else { 1.0 };
        format!(
            r#"{{"arc": {{"center": [0.0, 0.0, {z:?}], "axis": [0.0, 0.0, {axis:?}],
            "reference": [1.0, 0.0, 0.0], "radius": {r:?}, "start": {start:?}, "end": {end:?}}}}}"#
        )
    };
    let sections = list(&[
        list(&[
            arc(20.0, 0.0, false, -3.756837589507936e-17, TAU),
            arc(12.0, 0.0, true, -TAU, 0.0),
        ]),
        list(&[
            arc(20.0, 20.0, false, -7.513380663682734e-17, TAU),
            arc(12.0, 20.0, true, -6.283185307179585, 8.881784197001252e-16),
        ]),
    ]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        PI * (400.0 - 144.0) * 20.0,
    );
}

/// A whole circle of radius `r` at height `z` as the rig traces a NURBS: the rational
/// quadratic on four quarter spans, points `[x, y, z, w]` (each point and its weight).
fn nurbs_circle(r: f64, z: f64) -> String {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let at = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, w),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
        (1.0, 0.0, 1.0),
    ];
    let points: Vec<String> = at
        .iter()
        .map(|&(x, y, w)| format!("[{:?}, {:?}, {z:?}, {w:?}]", x * r, y * r))
        .collect();
    format!(
        r#"{{"nurbs": {{"degree": 2, "knots": [0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75,
        1.0, 1.0, 1.0], "points": {}}}}}"#,
        list(&points)
    )
}

#[test]
fn rational_circles_lofted_are_their_frustum() {
    // SolidCraft #201's sections: points with their weights, not weighted
    let sections = list(&[
        list(&[nurbs_circle(5.0, 0.0)]),
        list(&[nurbs_circle(10.0, 20.0)]),
    ]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        PI * 20.0 / 3.0 * (25.0 + 50.0 + 100.0),
    );
}
/// The 10 x 10 square sheet in the plane z = 0, its normal +z.
fn plate() -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let p = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let outer = (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    scx_make::sheet(&[region], &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The body's lowest z, to the box's padding.
fn low(b: &Brep, want: f64) {
    let z = b.bounding_box().unwrap().min().z;
    assert!((z - want).abs() < 1e-4, "lowest z {z} against {want}");
}

#[test]
fn a_cube_moved_by_a_column_major_matrix_keeps_its_volume_at_its_new_place() {
    // the pin's matrix: columns 0-2 the axes' images, column 3 the translation
    let p = r#"{"matrix": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 3.0, 1.0]]}"#;
    let b = go("transform", p, &[&cube()]).unwrap();
    close(volume(&b), 1000.0);
    low(&b, 3.0);
    let projective = r#"{"matrix": [[1.0, 0.0, 0.0, 1.0], [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]}"#;
    assert!(matches!(
        go("transform", projective, &[&cube()]),
        Err(Land::Input(_))
    ));
}

#[test]
fn a_torus_is_two_pi_squared_r_r_squared() {
    let p = r#"{"center": [1.0, 2.0, 3.0], "major_radius": 5.0, "minor_radius": 1.0}"#;
    let b = go("make_torus", p, &[]).unwrap();
    close(volume(&b), 2.0 * PI * PI * 5.0);
    low(&b, 2.0);
}

#[test]
fn a_plate_thickened_lies_on_the_side_its_sign_and_symmetry_say() {
    let s = plate();
    let up = go(
        "thicken",
        r#"{"thickness": 2.0, "symmetric": false}"#,
        &[&s],
    )
    .unwrap();
    close(volume(&up), 200.0);
    low(&up, 0.0);
    let down = go(
        "thicken",
        r#"{"thickness": -2.0, "symmetric": false}"#,
        &[&s],
    )
    .unwrap();
    close(volume(&down), 200.0);
    low(&down, -2.0);
    let both = go("thicken", r#"{"thickness": 2.0, "symmetric": true}"#, &[&s]).unwrap();
    close(volume(&both), 200.0);
    low(&both, -1.0);
}

#[test]
fn a_cube_top_offset_out_by_two_is_twelve_tall() {
    let p = r#"{"distance": 2.0, "faces": {"kind": "face", "picked": [{"at": [], "index": 99}],
        "points": [[5.0, 5.0, 10.0]], "tolerance": 0.1}}"#;
    close(volume(&go("offset_faces", p, &[&cube()]).unwrap()), 1200.0);
}

#[test]
fn a_cube_side_drafted_about_its_floor_leans_in_going_up() {
    // the x = 10 side about z = 0, pull +z: the top loses the triangle 10 tan(a) x 10 / 2
    let a: f64 = 0.1;
    let p = format!(
        r#"{{"angle": {a:?}, "faces": {{"kind": "face", "picked": [{{"at": [], "index": 99}}],
        "points": [[10.0, 5.0, 5.0]], "tolerance": 0.1}}, "neutral_normal": [0.0, 0.0, 1.0],
        "neutral_origin": [0.0, 0.0, 0.0], "pull": [0.0, 0.0, 1.0]}}"#
    );
    let b = go("draft", &p, &[&cube()]).unwrap();
    close(
        volume(&b),
        1000.0 - 10.0 * 10.0 * scx_num::fmath::tan(a) * 10.0 / 2.0,
    );
}

#[test]
fn a_cube_split_by_a_box_unioned_beside_it_merges_back_to_six_faces() {
    // two cubes side by side: the union's faces on one plane merge into six
    let left = cube();
    let right = go(
        "transform",
        r#"{"matrix": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0], [10.0, 0.0, 0.0, 1.0]]}"#,
        &[&left],
    )
    .unwrap();
    let u = go("union_all", "{}", &[&left, &right]).unwrap();
    let m = go(
        "merge_faces",
        r#"{"keep": {"kind": "edge", "picked": []}}"#,
        &[&u],
    )
    .unwrap();
    close(volume(&m), 2000.0);
    assert_eq!(m.faces().count(), 6);
}

/// A traced NURBS piece: `points` are `[x, y, z, w]`, the point in space and its weight.
fn nurbs(degree: usize, knots: &[f64], points: &[[f64; 4]]) -> String {
    format!(r#"{{"nurbs": {{"degree": {degree}, "knots": {knots:?}, "points": {points:?}}}}}"#)
}

#[test]
fn a_square_drawn_as_one_closed_degree_one_nurbs_extrudes_with_a_wall_per_side() {
    let p = [
        [0.0, 0.0, 0.0, 1.0],
        [10.0, 0.0, 0.0, 1.0],
        [10.0, 10.0, 0.0, 1.0],
        [0.0, 10.0, 0.0, 1.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let k = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
    let b = go("extrude", &extrude(&[nurbs(1, &k, &p)], 5.0), &[]).unwrap();
    close(volume(&b), 500.0);
    // the pin cuts a curve at every corner (C0 joint): four planar walls and the two caps
    assert_eq!(b.faces().count(), 6);
}

#[test]
fn a_quarter_disc_with_a_rational_quarter_arc_extrudes_to_its_quarter_cylinder() {
    // the points are where they are in space (not w times them), as the pin traces them
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let arc = nurbs(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[
            [3.0, 0.0, 0.0, 1.0],
            [3.0, 3.0, 0.0, h],
            [0.0, 3.0, 0.0, 1.0],
        ],
    );
    let p = [
        arc,
        line([0.0, 3.0, 0.0], [0.0, 0.0, 0.0]),
        line([0.0, 0.0, 0.0], [3.0, 0.0, 0.0]),
    ];
    let b = go("extrude", &extrude(&p, 4.0), &[]).unwrap();
    close(volume(&b), PI * 9.0 / 4.0 * 4.0);
}

/// `split_faces` on the cube as if opened from a record, its faces in id order; the index of
/// its top face.
fn split(p: &str) -> Result<Brep, Land> {
    let c = cube();
    let index = scx_import_sc::RecordIndex {
        faces: c.faces().map(scx_brep::Face::id).collect(),
        ..Default::default()
    };
    let doc = Document::default();
    let p = parse(p).unwrap();
    run(
        "split_faces",
        &p,
        &[Operand::opened(&c, &index)],
        &mut PlainCx::new().cx(&doc),
    )
    .map(|r| r.body)
}

fn top() -> usize {
    cube()
        .faces()
        .position(|f| f.bounding_box().unwrap().min().z > 9.0)
        .unwrap()
}

fn plane_tool(u: [f64; 2]) -> String {
    format!(
        r#"{{"plane": {{"origin": [5.0, 0.0, 0.0], "xaxis": [0.0, 1.0, 0.0],
        "yaxis": [0.0, 0.0, 1.0], "u": {u:?}, "v": [-100.0, 100.0]}}}}"#
    )
}

#[test]
fn a_face_split_by_a_traced_plane_patch_covering_it_is_two_faces() {
    let p = format!(
        r#"{{"faces": [{}], "tools": [{}]}}"#,
        top(),
        plane_tool([-100.0, 100.0])
    );
    let b = split(&p).unwrap();
    assert_eq!(b.faces().len(), 7);
    close(volume(&b), 1000.0);
}

#[test]
fn a_face_split_by_a_whole_traced_cylinder_is_a_disc_and_a_ring() {
    let p = format!(
        r#"{{"faces": [{}], "tools": [{{"cylinder": {{"origin": [5.0, 5.0, 0.0],
        "xaxis": [1.0, 0.0, 0.0], "yaxis": [0.0, 1.0, 0.0], "radius": 2.0,
        "angle_deg": [0.0, 360.0], "height": [-50.0, 50.0]}}}}]}}"#,
        top()
    );
    let b = split(&p).unwrap();
    assert_eq!(b.faces().len(), 7);
    close(volume(&b), 1000.0);
}

#[test]
fn a_traced_patch_short_of_the_faces_and_an_unmapped_kind_land_unsupported() {
    let short = format!(
        r#"{{"faces": [{}], "tools": [{}]}}"#,
        top(),
        plane_tool([0.0, 3.0])
    );
    assert_eq!(
        split(&short).err(),
        Some(Land::Unsupported(
            "split_faces tool plane short of the faces".into()
        ))
    );
    let cone = format!(
        r#"{{"faces": [{}], "tools": [{{"cone": {{"apex": [5.0, 5.0, 0.0]}}}}]}}"#,
        top()
    );
    assert_eq!(
        split(&cone).err(),
        Some(Land::Unsupported("split_faces tool cone".into()))
    );
    let c = cube();
    let built = format!(
        r#"{{"faces": [0], "tools": [{}]}}"#,
        plane_tool([-100.0, 100.0])
    );
    assert_eq!(
        go("split_faces", &built, &[&c]).err(),
        Some(Land::Unsupported(
            "split_faces faces on a built body".into()
        ))
    );
}

/// The traced call `op` with every body it makes ([`scx_rig::ops::run_all`]).
fn go_all(op: &str, params: &str, inputs: &[&Brep]) -> Result<Vec<Brep>, Land> {
    let doc = Document::default();
    let ins: Vec<Operand<'_>> = inputs.iter().map(|b| Operand::built(b)).collect();
    let p = parse(params).unwrap();
    scx_rig::ops::run_all(op, &p, &ins, &mut PlainCx::new().cx(&doc)).map(|r| r.bodies)
}

/// A traced `split_body` tool: the plane through `o` with normal +x (its axes y and z),
/// its patch `[-r, r]^2`.
fn split_plane_x(o: [f64; 3], r: f64) -> String {
    format!(
        r#"{{"tool": {{"plane": {{"origin": {o:?}, "xaxis": [0.0, 1.0, 0.0],
        "yaxis": [0.0, 0.0, 1.0], "u": [{:?}, {r:?}], "v": [{:?}, {r:?}]}}}}}}"#,
        -r, -r
    )
}

fn volumes(bodies: &[Brep]) -> Vec<f64> {
    bodies.iter().map(volume).collect()
}

#[test]
fn a_cube_split_by_a_plane_is_its_back_part_then_its_front() {
    let c = cube();
    let got =
        volumes(&go_all("split_body", &split_plane_x([3.0, 0.0, 0.0], 100.0), &[&c]).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    close(got[0], 300.0);
    close(got[1], 700.0);
    // one call that makes two bodies is not one body
    assert_eq!(
        go("split_body", &split_plane_x([3.0, 0.0, 0.0], 100.0), &[&c]).err(),
        Some(Land::Input(
            "split_body: makes several bodies: ops::run_all".into()
        ))
    );
}

#[test]
fn a_plane_that_misses_the_cube_leaves_it_whole() {
    let c = cube();
    let got = go_all("split_body", &split_plane_x([20.0, 0.0, 0.0], 100.0), &[&c]).unwrap();
    assert_eq!(got.len(), 1);
    close(volume(&got[0]), 1000.0);
}

#[test]
fn each_lump_a_split_leaves_is_its_own_body() {
    // a U: the base [0, 30] x [0, 10] and arms [0, 10] and [20, 30] up to y = 20, 10 deep
    let p = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
        [20.0, 20.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ];
    let profile: Vec<String> = (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
        })
        .collect();
    let u = go("extrude", &extrude(&profile, 10.0), &[]).unwrap();
    // y = 15, normal +y: behind it the base with the arms' feet, in front the two arm tips
    let tool = r#"{"tool": {"plane": {"origin": [0.0, 15.0, 0.0], "xaxis": [0.0, 0.0, 1.0],
        "yaxis": [1.0, 0.0, 0.0], "u": [-100.0, 100.0], "v": [-100.0, 100.0]}}}"#;
    let got = volumes(&go_all("split_body", tool, &[&u]).unwrap());
    assert_eq!(got.len(), 3, "{got:?}");
    close(got[0], 4000.0);
    close(got[1], 500.0);
    close(got[2], 500.0);
}

#[test]
fn a_split_tool_short_of_the_body_or_a_sheet_face_on_a_built_sheet_is_not_mapped() {
    let c = cube();
    assert_eq!(
        go_all("split_body", &split_plane_x([5.0, 5.0, 5.0], 2.0), &[&c]).err(),
        Some(Land::Unsupported(
            "split_body tool plane short of the body".into()
        ))
    );
    let sheet = go(
        "extrude",
        r#"{"cap": false, "corner": "curvature", "direction": [0.0, 0.0, 1.0],
        "distance": 30.0, "draft": 0.0,
        "profile": [{"line": {"start": [5.0, -10.0, -10.0], "end": [5.0, 20.0, -10.0]}}]}"#,
        &[],
    )
    .unwrap();
    assert_eq!(
        go_all("split_body_by_sheet", r#"{"face": 0}"#, &[&c, &sheet]).err(),
        Some(Land::Unsupported(
            "split_body_by_sheet face on a built sheet".into()
        ))
    );
}

/// The calls of rig case sweeps/23057 (a unit circle swept 2 along x, then the part of the
/// disc short of the bend's axis revolved 80 deg about it), the profile planes tilted by
/// `tilt` rad: the cylinder and the revolve, as the trace gives them.
fn bend_tighter_than_the_profile(tilt: f64) -> (Brep, Brep) {
    let tip = |c: [f64; 3]| {
        format!(
            r#""axis": [-1.0, {:?}, 0.0], "center": {c:?}, "radius": 1.0, "reference": [{:?}, -1.0, 0.0]"#,
            -tilt, tilt
        )
    };
    let sweep = format!(
        r#"{{"cap": true, "frame": "follow",
        "path": [{{"line": {{"start": [0.0, 0.0, 0.0], "end": [2.0, 0.0, 0.0]}}}}],
        "profile": [{{"arc": {{{}, "start": 0.0, "end": {TAU:?}}}}}]}}"#,
        tip([0.0; 3])
    );
    // the chord on the bend's axis, as the trace writes it: x shifted by the tilt at y 0.6
    let x = 2.0 - 0.6 * tilt;
    let (half, c) = (2.214_297_435_588_181_3, [2.0, 0.0, 0.0]);
    let revolve = format!(
        r#"{{"angle": 1.3962634015956294, "cap": true, "direction": [0.0, 0.0, 1.0],
        "origin": [2.0, 0.6, 0.0], "profile": [
        {{"arc": {{{a}, "start": {lo:?}, "end": 0.0}}}},
        {{"arc": {{{a}, "start": 0.0, "end": {half:?}}}}},
        {{"line": {{"start": [{x:?}, 0.6, 0.8], "end": [{x:?}, 0.6, -0.8]}}}}]}}"#,
        a = tip(c),
        lo = -half,
    );
    (
        go("sweep", &sweep, &[]).unwrap(),
        go("revolve", &revolve, &[]).unwrap(),
    )
}

/// rig sweeps/23057 tilted 1e-10, call #3 (PF1217): the cylinder joined to the revolve that
/// carries its end on round the bend. Their walls touch along the shared profile circle, and
/// a section piece runs into the revolve's pole (where the profile arc meets the bend's axis):
/// every sample of it lies within the pole vertex's ball, where the uv test cannot tell and
/// no edge's foot is inside its interval; the piece is on the boundary there, as the pin's
/// point classification gives the vertex. Before, the join refused (`UndecidedSpan` behind
/// `Nurbs { AfterFoot }`). The volume is the case's closed form: the cylinder, 2 pi, and the
/// revolve by Pappus (the last call adds nothing to it).
#[test]
fn a_cylinder_joined_to_its_tilted_bend_runs_into_the_pole_on_the_boundary() {
    let (cylinder, bend) = bend_tighter_than_the_profile(1e-10);
    let b = go("boolean", r#"{"op": "union"}"#, &[&cylinder, &bend]).unwrap();
    let v = volume(&b);
    let want = 9.016_945_889_652_078;
    assert!((v - want).abs() < 1e-8 * want, "{v} against {want}");
}

/// rig sweeps/23057's call #2: the part of the profile disc past the bend's axis revolved
/// with it (the lemon of the spindle torus whose apple the bend's outer wall is).
fn lemon_past_the_bend_axis(tilt: f64) -> Brep {
    let a = format!(
        r#""axis": [-1.0, {:?}, 0.0], "center": [2.0, 0.0, 0.0], "radius": 1.0, "reference": [{:?}, -1.0, 0.0]"#,
        -tilt, tilt
    );
    let x = 2.0 - 0.6 * tilt;
    let (half, far) = (2.214_297_435_588_180_4, 4.068_887_871_591_405);
    let revolve = format!(
        r#"{{"angle": 1.3962634015956294, "cap": true, "direction": [0.0, 0.0, 1.0],
        "origin": [2.0, 0.6, 0.0], "profile": [
        {{"line": {{"start": [{x:?}, 0.6, -0.7999999999999998], "end": [{x:?}, 0.6, 0.8000000000000007]}}}},
        {{"arc": {{{a}, "start": {half:?}, "end": {far:?}}}}}]}}"#
    );
    go("revolve", &revolve, &[]).unwrap()
}

/// rig sweeps/23057-square call #4: the join of call #3 joined to the lemon. The bend's
/// outer wall and the lemon's are the apple and the lemon of one spindle torus, which meet at
/// its apexes only (the pin's two tori whose tube ranges touch at their ends); the lemon lies
/// inside the bend, so the volume is call #3's, the case's closed form.
/// Before, the pair refused (`SsiPair` Procedural x Procedural, unresolved at the apex).
#[test]
fn the_bend_joined_to_its_lemon_touches_it_at_the_apexes_only() {
    let (cylinder, bend) = bend_tighter_than_the_profile(0.0);
    let lemon = lemon_past_the_bend_axis(0.0);
    let joined = go("boolean", r#"{"op": "union"}"#, &[&cylinder, &bend]).unwrap();
    let b = go("boolean", r#"{"op": "union"}"#, &[&joined, &lemon]).unwrap();
    let v = volume(&b);
    let want = 9.016_945_889_652_078;
    assert!((v - want).abs() < 1e-8 * want, "{v} against {want}");
}

/// rig sweeps/23057 tilted 1e-9, 1e-10 and -1e-10, call #4 (PF1529): the join of call #3
/// joined to the lemon, its profile plane tilted so the lemon's circle misses the bend's axis
/// by 0.6 times the tilt. The bend's end caps hold the lemon's end meridians, so each cap
/// plane passes through the axis of the spindle torus the lemon is part of (within the
/// tolerance), and cuts it along the torus's meridians, as the pin's `Torus` gives them. The
/// volume is the case's closed form. Before, each refused (`SsiPair` Plane x Procedural,
/// unresolved).
#[test]
fn the_tilted_bend_joined_to_its_lemon_cuts_it_along_meridians_at_the_caps() {
    for tilt in [1e-9, 1e-10, -1e-10] {
        let (cylinder, bend) = bend_tighter_than_the_profile(tilt);
        let lemon = lemon_past_the_bend_axis(tilt);
        let joined = go("boolean", r#"{"op": "union"}"#, &[&cylinder, &bend]).unwrap();
        let b = go("boolean", r#"{"op": "union"}"#, &[&joined, &lemon]).unwrap();
        let v = volume(&b);
        let want = 9.016_945_889_652_078;
        assert!((v - want).abs() < 1e-8 * want, "{tilt}: {v} against {want}");
    }
}

/// rig sweeps/23057 tilted -1e-10, call #3: the same join tilted the other way. The walls
/// touch along the profile circle, and the traced branch of contact ends at the circle's top
/// on the cylinder's rim, where both sections' curvatures across the branch are nil: the
/// contact solve's steps along the branch do not shrink there, though each lands within the
/// bar. The end is the first such point, as the crossing solve settles one. Before, the
/// branch's refit refused (`SsiPair` Procedural x Procedural).
#[test]
fn a_cylinder_joined_to_its_bend_tilted_back_settles_the_contact_at_the_rim() {
    let (cylinder, bend) = bend_tighter_than_the_profile(-1e-10);
    let b = go("boolean", r#"{"op": "union"}"#, &[&cylinder, &bend]).unwrap();
    let v = volume(&b);
    let want = 9.016_945_889_652_078;
    assert!((v - want).abs() < 1e-8 * want, "{v} against {want}");
}

/// Pin #24082 `hole_touches_the_floor_of_a_swept_groove` (PF1530): a half disc of radius
/// R = 4 about (0, 16.8, 0), closed on its diameter, runs 6 down from its bottom point, then
/// a quarter arc of radius R about its diameter, so it turns about its own edge and ends in a
/// quarter ball. The groove and its half turn about the z axis through the disc's centre are
/// cut from the block [-20, 20] x [0, 40] x [-20, 0], then a hole of radius 3.1 from the
/// bottom to the groove's equator, touching the ball at its floor. The pin's closed form
/// (its derivation in the pin test): 32000 - pi R^2 6 - (2/3) pi R^3 - pi 3.1^2 14 +
/// (32/3) R^3 K = 31236.592990994. One shell.
#[test]
fn a_hole_touches_the_floor_of_a_groove_turned_about_its_own_edge() {
    let (big_r, radius, straight, height) = (4.0_f64, 3.1_f64, 6.0_f64, 20.0_f64);
    let b = scx_num::fmath::asin((radius / big_r).sqrt());
    let s2 = scx_num::fmath::sin(2.0 * b);
    let k = b / 8.0 - scx_num::fmath::sin(4.0 * b) / 32.0 - s2 * s2 * s2 / 24.0;
    let want = 32_000.0
        - PI * big_r * big_r * straight
        - (2.0 / 3.0) * PI * big_r * big_r * big_r
        - PI * radius * radius * (height - straight)
        + (32.0 / 3.0) * big_r * big_r * big_r * k;
    assert!(
        (want - 31_236.592_990_994).abs() < 1e-9,
        "closed form {want}"
    );

    let corners = [[-20.0, 0.0], [20.0, 0.0], [20.0, 40.0], [-20.0, 40.0]];
    let rect: Vec<String> = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            line([a[0], a[1], -20.0], [b[0], b[1], -20.0])
        })
        .collect();
    let block = go("extrude", &extrude(&rect, 20.0), &[]).unwrap();

    let cap = format!(
        r#"{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [0.0, 16.8, 0.0], "radius": 4.0,
        "reference": [1.0, 0.0, 0.0], "start": {PI:?}, "end": {TAU:?}}}}}"#
    );
    let profile = list(&[cap, line([4.0, 16.8, 0.0], [-4.0, 16.8, 0.0])]);
    let bend = format!(
        r#"{{"arc": {{"axis": [1.0, 0.0, 0.0], "center": [0.0, 16.8, -6.0], "radius": 4.0,
        "reference": [0.0, -1.0, 0.0], "start": 0.0, "end": {FRAC_PI_2:?}}}}}"#
    );
    let path = list(&[line([0.0, 12.8, 0.0], [0.0, 12.8, -6.0]), bend]);
    let p = format!(r#"{{"cap": true, "frame": "follow", "path": {path}, "profile": {profile}}}"#);
    let groove = go("sweep", &p, &[]).unwrap();
    close(
        volume(&groove),
        PI * big_r * big_r * straight / 2.0 + PI * big_r * big_r * big_r / 3.0,
    );
    let turned = go(
        "transform",
        r#"{"matrix": [[-1.0, 0.0, 0.0, 0.0], [0.0, -1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0],
        [0.0, 33.6, 0.0, 1.0]]}"#,
        &[&groove],
    )
    .unwrap();
    let cut = r#"{"op": "subtract"}"#;
    let once = go("boolean", cut, &[&block, &groove]).unwrap();
    let grooved = go("boolean", cut, &[&once, &turned]).unwrap();
    let hole = round([0.0, 15.9, -20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radius);
    let drill = go("extrude", &extrude(&[hole], height - straight), &[]).unwrap();
    let drilled = go("boolean", cut, &[&grooved, &drill]).unwrap();
    let got = volume(&drilled);
    assert!((got - want).abs() < 1e-3, "volume {got} vs {want}");
    // one shell about one solid region, as the block (scx counts the outside's side too)
    assert_eq!(drilled.shells().len(), block.shells().len());
    assert_eq!(drilled.regions().len(), block.regions().len());
}

/// The pin's twisted strip (#19957; #24174, #24307, rows PF52 and PF72): a 2 mm thickened
/// ruled loft between a 100 mm line along x at z = 0 and one along y at z = 100, intersected
/// and joined with its copy turned about the z axis. The strip is the saddle
/// x = (1 - t) w, y = t w, z = 100 t offset by ±1 mm along its normal, and its end faces are
/// saddles: the turned copy's cross them along two lines through the origin and touch there
/// (zero normal curvature along both at a quarter turn, #24174; a branch point at other
/// angles, #24307). The pin refused both operations (end faces taken for one surface; the
/// crossing curves split beside the branch point, the loop left open). Expected values, the
/// pin test's numerical integrations: each strip 17215.0799 mm³, the common part 400.0143 mm³
/// at 90°, 461.9442 mm³ at 60° and 400.0149 mm³ at 89.9°; the join is their sum less it.
#[test]
fn a_twisted_strip_joins_and_meets_its_turned_copy() {
    let lines = [
        list(&[line([50.0, 0.0, 0.0], [-50.0, 0.0, 0.0])]),
        list(&[line([0.0, 50.0, 100.0], [0.0, -50.0, 100.0])]),
    ];
    let p = format!(
        r#"{{"cap": false, "degree": 1, "sections": {}}}"#,
        list(&lines)
    );
    let sheet = go("loft", &p, &[]).unwrap();
    let strip = go(
        "thicken",
        r#"{"thickness": 2.0, "symmetric": true}"#,
        &[&sheet],
    )
    .unwrap();
    let one = volume(&strip);
    assert!((one - 17215.0799).abs() < 1e-6 * one, "{one}");
    for (turn, common) in [
        (-FRAC_PI_2, 400.0143),
        (-FRAC_PI_3, 461.9442),
        ((-89.9f64).to_radians(), 400.0149),
    ] {
        let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
        let m = format!(
            "{{\"matrix\": [[{c:?}, {:?}, 0.0, 0.0], [{s:?}, {c:?}, 0.0, 0.0], \
             [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]}}",
            -s
        );
        let turned = go("transform", &m, &[&strip]).unwrap();
        let other = volume(&turned);
        assert!((one - other).abs() < 1e-6 * one, "{turn}: {one} vs {other}");
        let met = go("boolean", r#"{"op": "intersect"}"#, &[&strip, &turned])
            .unwrap_or_else(|e| panic!("{turn} intersect: {e:?}"));
        let got = volume(&met);
        assert!(
            (got - common).abs() < 1e-5 * common,
            "{turn}: {got} vs {common}"
        );
        let joined = go("boolean", r#"{"op": "union"}"#, &[&strip, &turned])
            .unwrap_or_else(|e| panic!("{turn} union: {e:?}"));
        let j = volume(&joined);
        assert!(
            (j + got - 2.0 * one).abs() < 1e-6 * one,
            "{turn}: {j} + {got} vs {}",
            2.0 * one
        );
    }
}

// ---- pin #15049 and #22569: a cut whose profile has a cusp, swept onto a face its line
// sweeps onto (the pin's `cusp_block`, `cusp_tools`, solidcore-ops tests/boolean.rs) ----

const CUSP_W: f64 = 15.0;
const CUSP_R0: f64 = 30.0;
const CUSP_C: f64 = 56.0;
const CUSP_R2: f64 = 18.0;

fn arc_json(c: [f64; 3], axis: [f64; 3], reference: [f64; 3], r: f64, s: f64, e: f64) -> String {
    format!(
        r#"{{"arc": {{"axis": {axis:?}, "center": {c:?}, "radius": {r:?},
        "reference": {reference:?}, "start": {s:?}, "end": {e:?}}}}}"#
    )
}

/// The arc of radius `r` about the x-parallel axis through `c`, from angle `s` to `e`
/// measured from +y towards +z.
fn cusp_arc_x(c: [f64; 3], r: f64, s: f64, e: f64) -> String {
    arc_json(c, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], r, s, e)
}

fn placed_sweep(profile: &[String], path: &[String]) -> Brep {
    let p = format!(
        r#"{{"cap": true, "frame": "follow", "path": {}, "profile": {}}}"#,
        list(path),
        list(profile)
    );
    go("sweep", &p, &[]).unwrap()
}

fn subtract(a: &Brep, b: &Brep) -> Result<Brep, Land> {
    go("boolean", r#"{"op": "subtract"}"#, &[a, b])
}

/// The pin's `CuspBlock`: the block of #15049's shape cut twice, and its third cut's sketch
/// plane (origin, u, v, normal) and path (the back arc's centre y, radius, start angle).
struct CuspBlock {
    body: Brep,
    frame: [[f64; 3]; 4],
    back: (f64, f64, f64),
}

impl CuspBlock {
    fn point(&self, (a, b): (f64, f64)) -> [f64; 3] {
        let [o, u, v, _] = self.frame;
        [0, 1, 2].map(|i| o[i] + u[i] * a + v[i] * b)
    }
}

/// The pin's `cusp_block`: a block 30 wide along x (a front quarter circle of radius 30, a
/// top arc of radius 86 about a centre 56 below the floor, a back arc of radius 18), its
/// front rounded to a ball (cut 1), and two curved triangles touching at their cusps swept
/// along the top arc (cut 2).
fn cusp_block() -> CuspBlock {
    use scx_num::fmath::{atan2, cos, sin};
    let (w, r0, c, r2) = (CUSP_W, CUSP_R0, CUSP_C, CUSP_R2);
    let rb = r0 + c;
    let q = ((rb - r2) * (rb - r2) - c * c).sqrt();
    let phi_t = atan2(c, -q);
    let x = [1.0, 0.0, 0.0];
    let profile = [
        cusp_arc_x([-w, 0.0, 0.0], r0, 0.0, FRAC_PI_2),
        cusp_arc_x([-w, 0.0, -c], rb, FRAC_PI_2, phi_t),
        cusp_arc_x([-w, -q, 0.0], r2, phi_t, PI),
        line([-w, -q - r2, 0.0], [-w, r0, 0.0]),
    ];
    let p = format!(
        r#"{{"cap": true, "corner": "curvature", "direction": {x:?},
        "distance": {:?}, "draft": 0.0, "profile": {}}}"#,
        2.0 * w,
        list(&profile)
    );
    let mut body = go("extrude", &p, &[]).unwrap();
    // cut 1: the front rounded to a ball
    let h = r0 + 15.0;
    let ya = |x: f64| (r0 * r0 - x * x).sqrt();
    let tool1 = [
        arc_json(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            x,
            r0,
            atan2(ya(w), w),
            atan2(ya(w), -w),
        ),
        line([-w, ya(w), 0.0], [-w, h, 0.0]),
        line([-w, h, 0.0], [w + 0.2, h, 0.0]),
        line([w + 0.2, h, 0.0], [w, ya(w), 0.0]),
    ];
    let s1 = placed_sweep(&tool1, &[cusp_arc_x([0.0; 3], r0, 0.0, FRAC_PI_2)]);
    body = subtract(&body, &s1).unwrap_or_else(|e| panic!("cut 1: {e:?}"));
    // cut 2: two curved triangles touching at their cusps, swept along the top arc
    let path2 = [cusp_arc_x([0.0, 0.0, -c], rb, FRAC_PI_2, phi_t)];
    let before = volume(&body);
    let mut removed = 0.0;
    for s in [1.0_f64, -1.0] {
        let za = ya(s * w);
        let (a, b, cc) = ([s * w, 0.0, za], [0.0, 0.0, r0], [s * w, 0.0, r0]);
        let ta = atan2(za, s * w);
        let arc = |start: f64, end: f64| arc_json([0.0; 3], [0.0, -1.0, 0.0], x, r0, start, end);
        let tri = if s > 0.0 {
            [arc(ta, FRAC_PI_2), line(b, cc), line(cc, a)]
        } else {
            [arc(FRAC_PI_2, ta), line(a, cc), line(cc, b)]
        };
        let s2 = placed_sweep(&tri, &path2);
        removed += volume(&s2);
        body = subtract(&body, &s2).unwrap_or_else(|e| panic!("cut 2 ({s}): {e:?}"));
    }
    // The pin's [9, 19, 12] keeps the two tools' pieces of the one torus as two faces, split
    // along its outer equator from the ball to the cusp; scx's boolean leaves one face of the
    // torus there (one face, two edges and one vertex fewer, the same solid):
    // bug:one-torus-cut-twice-kept-as-two-faces.
    assert_eq!(
        (
            body.faces().len(),
            body.edges().len(),
            body.vertices().len()
        ),
        (8, 17, 11),
        "the block after cut 2"
    );
    // Each tool lies in the block, touching its top, its sides and each other: the cut
    // removes their volumes, no more and no less.
    let after = volume(&body);
    assert!(
        (before - removed - after).abs() <= 1e-9 * before,
        "cut 2: {after} vs {}",
        before - removed
    );
    let alpha = phi_t - FRAC_PI_2;
    let v = [0.0, -sin(alpha), cos(alpha)];
    let u = [-1.0, 0.0, 0.0];
    let normal = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    CuspBlock {
        body,
        frame: [[0.0, 0.0, -c], u, v, normal],
        back: (-q, r2, phi_t),
    }
}

/// The pin's `cusp_tools`: cut 3's two tools, the end face's triangles as a sketch on that
/// face reads them back, each point moved by a few billionths of a millimetre (`noise`,
/// seeded by `seed`) and each arc's radius taken from its start point, swept along the back
/// arc to the floor.
fn cusp_tools(block: &CuspBlock, seed: u32, noise: f64) -> [Brep; 2] {
    use scx_num::fmath::atan2;
    let (w, r0, c) = (CUSP_W, CUSP_R0, CUSP_C);
    let rnd = |j: u32| {
        let t = scx_num::fmath::sin(f64::from(seed) * 12.9898 + f64::from(j) * 78.233) * 43758.5453;
        (t - t.floor()) * 2.0 - 1.0
    };
    let pt = |j: u32, a: f64, b: f64| (a + noise * rnd(2 * j), b + noise * rnd(2 * j + 1));
    let (side, top) = (c + (r0 * r0 - w * w).sqrt(), c + r0);
    let (p1, p2, p3) = (pt(1, w, side), pt(2, w, top), pt(3, 0.0, c));
    let (p4, p5, p6) = (pt(4, 0.0, top), pt(5, -w, side), pt(6, -w, top));
    let [_, u, _, normal] = block.frame;
    // an arc about `cen` from `a` to `b`, counter-clockwise, its radius to `a`
    let arc = |cen: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        let start = atan2(a.1 - cen.1, a.0 - cen.0);
        let mut sweep = atan2(b.1 - cen.1, b.0 - cen.0) - start;
        while sweep <= 1e-12 {
            sweep += TAU;
        }
        let r = ((a.0 - cen.0) * (a.0 - cen.0) + (a.1 - cen.1) * (a.1 - cen.1)).sqrt();
        arc_json(block.point(cen), normal, u, r, start, start + sweep)
    };
    let ln = |a, b| line(block.point(a), block.point(b));
    let (yc, r2, phi_t) = block.back;
    let path = [cusp_arc_x([0.0, yc, 0.0], r2, phi_t, PI)];
    [
        placed_sweep(&[ln(p1, p2), arc(p3, p1, p4), ln(p2, p4)], &path),
        placed_sweep(&[arc(p3, p4, p5), ln(p4, p6), ln(p5, p6)], &path),
    ]
}

/// The pin's `cusp_block` (#15049, #22569) as far as cut 2: the tool's torus touches the
/// block's back-arc cylinder at the cusp alone, a corner of both faces' extents (PF1586,
/// `scx_ssi`'s parallel torus and cylinder on opposite sides of their axes' plane), and the
/// cut removes the tools' volumes ([`cusp_block`]'s checks).
#[test]
fn a_cusp_blocks_second_cut_touches_its_back_arc_at_the_cusp() {
    let block = cusp_block();
    assert!(volume(&block.body) > 0.0);
}

/// One order of cut 3's two tools on the block: the body left, or the cut's refusal.
fn cusp_cut(block: &CuspBlock, tools: &[Brep; 2], order: [usize; 2]) -> Result<Brep, Land> {
    let mut body = block.body.clone();
    for k in order {
        body = subtract(&body, &tools[k])?;
    }
    Ok(body)
}

/// Pin #15049 and #22569 (`a_cusp_swept_onto_a_coaxial_cylinder_cuts_whatever_the_sketch_
/// rounding`), its seed 0 (no noise): a sweep cut whose profile has a cusp, an arc running
/// tangentially into a line, swept round the axis of a cylinder that line sweeps onto. In
/// both orders the two tools cut from the block remove their own volumes, no more and no
/// less (to 1e-9 relative), and leave 7 faces, 15 edges and 10 vertices. The pin leaves 8,
/// 17 and 11: it keeps cut 2's two pieces of one torus as two faces across a line with no
/// crease, which scx's boolean leaves one face (PF1621,
/// bug:one-torus-cut-twice-kept-as-two-faces; the pin's 9, 19, 12 against scx's 8, 17, 11
/// after cut 2, [`cusp_block`]). The pin also asks its full check and points on the
/// result's faces; scx-rig's tests have no check, so those are a test-gaps line.
#[test]
fn a_cusp_swept_onto_a_coaxial_cylinder_cuts_without_noise() {
    let block = cusp_block();
    let whole = volume(&block.body);
    let tools = cusp_tools(&block, 0, 0.0);
    let expected = whole - tools.iter().map(volume).sum::<f64>();
    for order in [[1usize, 0], [0, 1]] {
        let body =
            cusp_cut(&block, &tools, order).unwrap_or_else(|e| panic!("tools {order:?}: {e:?}"));
        assert_eq!(
            (
                body.faces().len(),
                body.edges().len(),
                body.vertices().len()
            ),
            (7, 15, 10),
            "tools {order:?}"
        );
        let got = volume(&body);
        assert!(
            (got - expected).abs() <= 1e-9 * whole,
            "tools {order:?}: {got} vs {expected}"
        );
    }
}

/// One of the pin's noisy seeds of the same test, in `order`: each point of cut 3's sketch
/// moved by up to `noise` mm. It builds as seed 0 does
/// ([`a_cusp_swept_onto_a_coaxial_cylinder_cuts_without_noise`]): 7 faces, 15 edges and 10
/// vertices, the tools' volumes removed to 1e-9.
fn cusp_noisy(block: &CuspBlock, seed: u32, noise: f64, order: [usize; 2]) {
    let whole = volume(&block.body);
    let tools = cusp_tools(block, seed, noise);
    let expected = whole - tools.iter().map(volume).sum::<f64>();
    let body = cusp_cut(block, &tools, order)
        .unwrap_or_else(|e| panic!("seed {seed}, tools {order:?}: {e:?}"));
    assert_eq!(
        (
            body.faces().len(),
            body.edges().len(),
            body.vertices().len()
        ),
        (7, 15, 10),
        "seed {seed}, tools {order:?}"
    );
    let got = volume(&body);
    assert!(
        (got - expected).abs() <= 1e-9 * whole,
        "seed {seed}, tools {order:?}: {got} vs {expected}"
    );
}

/// The pin's noisy seeds that build ([`cusp_noisy`]). The procedural spindle's rims and
/// generator pcurves are certified against its definition (PF1620), so no seed refuses
/// `no_exact_pcurve` (PF1622). The tool's arc face (a lemon of a spindle torus) and the
/// block's back-arc cylinder are on one axis, met where their meridians meet at the
/// coincidence tolerance: one touch along the cusp circle (PF1647; `ssi_pair` before on seed
/// 14). An edge lying along the boundary edge of a face stage 4 found coincident with the face
/// beside it, and an edge lying along the other face's own edge with the two faces leaving it
/// opposite ways (the second tool's cusp edge on the first's lemon), are no wall between
/// voids (PF1647; `thinner_than_resolution` before on seeds 7, 12, 28 and 32).
#[test]
fn a_cusp_swept_onto_a_coaxial_cylinder_cuts_through_sketch_rounding() {
    let block = cusp_block();
    for (seed, noise, orders) in [
        (22, 5e-10, &[[1usize, 0], [0, 1]][..]),
        (12, 5e-10, &[[1, 0], [0, 1]][..]),
        (7, 5e-10, &[[0, 1]][..]),
        (28, 1e-9, &[[0, 1]][..]),
        (32, 5e-10, &[[0, 1]][..]),
        (14, 3e-9, &[[1, 0]][..]),
    ] {
        for &order in orders {
            cusp_noisy(&block, seed, noise, order);
        }
    }
}

/// The pin's other noisy seeds and orders ([`cusp_noisy`]).
///
/// In each, an edge of one side lies inside (not along the edge of) a face stage 4 found
/// coincident with the face beside it, and the sketch noise leaves a real slab there, about
/// 2e-10 thick on seed 7 (faces 2 and 2 at (0, -54.5, 8.4)). The slab ends at the edge and
/// opens, past it, into the block's material beside the edge's other face, which lies within
/// coincidence of no face of the other side: one cell, kept, so nothing is lost and the cut
/// builds as the pin's does (PF1647; `thinner_than_resolution` before). Blocks a hair apart,
/// whose cells are all slabs, keep refusing (scx-boolean `boxes_a_hair_apart`).
#[test]
fn a_cusp_swept_onto_a_coaxial_cylinder_cuts_whatever_the_sketch_rounding() {
    let block = cusp_block();
    for (seed, noise, orders) in [
        (7, 5e-10, &[[1usize, 0]][..]),
        (8, 1e-9, &[[1, 0], [0, 1]][..]),
        (28, 1e-9, &[[1, 0]][..]),
        (33, 1e-9, &[[1, 0], [0, 1]][..]),
        (2, 5e-10, &[[1, 0], [0, 1]][..]),
        (32, 5e-10, &[[1, 0]][..]),
        (3, 1e-9, &[[1, 0], [0, 1]][..]),
        (4, 3e-9, &[[1, 0], [0, 1]][..]),
        (14, 3e-9, &[[0, 1]][..]),
    ] {
        for &order in orders {
            cusp_noisy(&block, seed, noise, order);
        }
    }
}

/// The WR-591 plate (the 10 x 6 outline and the triangle touching it at `(0, 3)`, a pinch)
/// swept 4 along z: the pin's `sweep_placed` sends a straight path to its linear sweep, and
/// a pin probe builds 236 (`59 * 4`) followed or translated, along one line or two collinear
/// ones; scx sweeps the pinched region along the line as its extrusion. Round a corner both
/// refuse (the pin status 1001; scx `Pinched`).
#[test]
fn a_pinched_plate_sweeps_along_a_line_as_the_pin_s_linear_sweep() {
    let pts = |p: &[[f64; 2]]| -> Vec<String> {
        (0..p.len())
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
            })
            .collect()
    };
    let mut plate = pts(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0], [0.0, 3.0]]);
    plate.extend(pts(&[[0.0, 3.0], [2.0, 3.5], [2.0, 2.5]]));
    let profile = list(&plate);
    let sweep = |frame: &str, path: &str| {
        format!(r#"{{"cap": true, "frame": "{frame}", "path": {path}, "profile": {profile}}}"#)
    };
    let one = list(&[line([0.0; 3], [0.0, 0.0, 4.0])]);
    let two = list(&[
        line([0.0; 3], [0.0, 0.0, 1.0]),
        line([0.0, 0.0, 1.0], [0.0, 0.0, 4.0]),
    ]);
    for frame in ["follow", "translate"] {
        for path in [&one, &two] {
            close(
                volume(&go("sweep", &sweep(frame, path), &[]).unwrap()),
                236.0,
            );
        }
    }
    let corner = list(&[
        line([0.0; 3], [0.0, 0.0, 4.0]),
        line([0.0, 0.0, 4.0], [8.0, 0.0, 12.0]),
    ]);
    assert!(go("sweep", &sweep("follow", &corner), &[]).is_err());
}

/// The WR-591 plate and two triangles touching at a point, translated (kept parallel) along
/// an arc of radius 20 by half a radian about y, which leaves the plate's plane against its
/// normal (PF1946): every section is the profile in a plane `z = c`, so the volume is the
/// area times the rise, `A 20 sin 0.5` (Cavalieri). The pin builds the two triangles so,
/// `56 20 sin 0.5`, and fills the plate's hole, 584.8991570971 against `59 20 sin 0.5` (docs/12
/// `pinched-profile-turned-loses-its-holes`).
#[test]
fn a_pinched_profile_translated_along_an_arc_keeps_its_holes() {
    let pts = |p: &[[f64; 2]]| -> Vec<String> {
        (0..p.len())
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
            })
            .collect()
    };
    let mut plate = pts(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0], [0.0, 3.0]]);
    plate.extend(pts(&[[0.0, 3.0], [2.0, 3.5], [2.0, 2.5]]));
    let mut two = pts(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]);
    two.extend(pts(&[[3.0, 3.0], [5.0, 2.0], [5.0, 4.0]]));
    two.extend(pts(&[[5.0, 2.0], [7.0, 1.0], [7.0, 3.0]]));
    let path = list(&[arc_json(
        [-20.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        20.0,
        0.0,
        0.5,
    )]);
    let rise = 20.0 * scx_num::fmath::sin(0.5);
    for (profile, area) in [(&plate, 59.0), (&two, 56.0)] {
        let params = format!(
            r#"{{"cap": true, "frame": "translate", "path": {path}, "profile": {}}}"#,
            list(profile)
        );
        close(volume(&go("sweep", &params, &[]).unwrap()), area * rise);
    }
}

/// The pin's translate sweep round a corner of a pinched profile (PF1961): the WR-591 plate
/// (area 59) and two triangle holes touching in a plate (56) translated along an L, up 6 and
/// on to `(3, 0, 12)`: every section is the profile in a plane `z = c`, so the volume is the
/// area times the rise, `A 12` (Cavalieri). The pin builds the two triangles so (672) and
/// the plate at 732 against 708 (docs/12 `pinched-profile-turned-loses-its-holes`).
#[test]
fn a_pinched_profile_translated_round_a_corner_keeps_its_holes() {
    let pts = |p: &[[f64; 2]]| -> Vec<String> {
        (0..p.len())
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
            })
            .collect()
    };
    let mut plate = pts(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0], [0.0, 3.0]]);
    plate.extend(pts(&[[0.0, 3.0], [2.0, 3.5], [2.0, 2.5]]));
    let mut two = pts(&[[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]);
    two.extend(pts(&[[3.0, 3.0], [5.0, 2.0], [5.0, 4.0]]));
    two.extend(pts(&[[5.0, 2.0], [7.0, 1.0], [7.0, 3.0]]));
    let path = list(&[
        line([0.0, 0.0, 0.0], [0.0, 0.0, 6.0]),
        line([0.0, 0.0, 6.0], [3.0, 0.0, 12.0]),
    ]);
    for (profile, area) in [(&plate, 59.0), (&two, 56.0)] {
        let params = format!(
            r#"{{"cap": true, "frame": "translate", "path": {path}, "profile": {}}}"#,
            list(profile)
        );
        close(volume(&go("sweep", &params, &[]).unwrap()), area * 12.0);
    }
}

/// PF2058: a result read by SolidCraft's check rule (`scx_rig::check::verdict`, `Scope::Full`):
/// a square prism is clean.
#[test]
fn a_square_prism_passes_solidcraft_s_check_clean() {
    let b = go("extrude", &extrude(&square(0.0, 10.0, 0.0), 5.0), &[]).unwrap();
    let doc = Document::default();
    let v = scx_rig::check::verdict(&b, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(v, scx_rig::check::Verdict::Clean);
}

/// PF3765: SolidCraft's check after each feature (`scx_rig::check::verdict_feature`). The
/// prism read as an edit of itself: under Prove it is asked at `Scope::Full`, clean, nothing
/// owed; under Defer and Sample no face moved, so every pair of its faces is owed, read as
/// "Full except owed pairs" and never as Full, though the verdict on what was asked is clean.
#[test]
fn a_feature_s_verdict_names_the_pairs_it_owes() {
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_check::FeatureScope;
    let b = go("extrude", &extrude(&square(0.0, 10.0, 0.0), 5.0), &[]).unwrap();
    let doc = Document::default();
    let read = |proofs| {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_rig::check::verdict_feature(&b, &b, &[], &mut cx).unwrap()
    };
    let prove = read(Proofs::Prove);
    assert_eq!(prove.verdict, scx_rig::check::Verdict::Clean);
    assert_eq!(prove.scope, FeatureScope::Full);
    assert!(prove.owed_faces.is_empty());
    let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let r = read(proofs);
        assert_eq!(r.verdict, scx_rig::check::Verdict::Clean);
        assert_eq!(r.scope, FeatureScope::FullExceptOwedPairs);
        assert_eq!(r.owed_faces, all, "{proofs:?}");
    }
}

/// The circle of radius `r` about `(0, cy, z)`, from `start` to `end` radians, as an arc.
fn arc_at(cy: f64, z: f64, r: f64, start: f64, end: f64) -> String {
    format!(
        r#"{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [0.0, {cy:?}, {z:?}], "radius": {r:?},
        "reference": [1.0, 0.0, 0.0], "start": {start:?}, "end": {end:?}}}}}"#
    )
}

/// The rig's `ladder/04-spline-profiles/007-loft-three-circles` (PF2123): the smooth loft
/// through circles of radii 20, 10, 20 at z = 0, 20, 40 is the solid of revolution of
/// `r(z) = 10 + (z - 20)^2 / 40`, `V = 22400 pi / 3`. Its middle control row is the point
/// `(0, 0, 20)`, off the surface, and the surface is regular: SolidCraft's check passes it.
#[test]
fn a_waisted_loft_through_three_circles_passes_the_check() {
    let section = |z: f64, r: f64| list(&[arc_at(0.0, z, r, 0.0, TAU)]);
    let p = format!(
        r#"{{"cap": true, "degree": 2, "sections": [{}, {}, {}]}}"#,
        section(0.0, 20.0),
        section(20.0, 10.0),
        section(40.0, 20.0)
    );
    let b = go("loft", &p, &[]).unwrap();
    close(volume(&b), 22400.0 * PI / 3.0);
    let doc = Document::default();
    let v = scx_rig::check::verdict(&b, &mut PlainCx::new().cx(&doc)).unwrap();
    assert!(v.passes(), "{v:?}");
}

/// The rig's `sweeps/2570-loft-circle-to-a-non-star-shaped-comb` (PF2124): a ruled loft from
/// a 20-edge comb at z = 0 to a circle of radius 10 about (0, 8) at z = 40 in 20 arcs, edge
/// i with arc i. The body would cross itself, so the loft is refused by name
/// (PF7906). The witness, apart from the refusal and from how a wall pairs the points of
/// its edge and arc: at a height `t` of the way up, the right-hand wall's section runs from
/// the ruling through (18, 0) to the one through (18, 16) with y increasing (its edge and its
/// arc both rise), so it is a graph `x = f_t(y)`, and every point of it has
/// `x <= (1 - t) 18 + t max_arc x`. The ruling through the corner (14, 6), fixed by the
/// pairing, starts left of the wall (14 < 18) and at t = 0.6 lies right of it, its height
/// between the wall's ends all the way: it passes through the wall, which shares no edge
/// with the walls it bounds.
#[test]
fn a_ruled_loft_from_a_comb_to_a_circle_crosses_itself() {
    let comb: [[f64; 2]; 20] = [
        [-18.0, 0.0],
        [18.0, 0.0],
        [18.0, 16.0],
        [14.0, 16.0],
        [14.0, 6.0],
        [10.0, 6.0],
        [10.0, 16.0],
        [6.0, 16.0],
        [6.0, 6.0],
        [2.0, 6.0],
        [2.0, 16.0],
        [-2.0, 16.0],
        [-2.0, 6.0],
        [-6.0, 6.0],
        [-6.0, 16.0],
        [-10.0, 16.0],
        [-10.0, 6.0],
        [-14.0, 6.0],
        [-14.0, 16.0],
        [-18.0, 16.0],
    ];
    // the traced arcs' ends, each arc from its angle to the next's (the last runs to the
    // first's, the 19th across the angle's wrap as traced)
    let at: [f64; 20] = [
        -1.548_828_071_116_799_7,
        -1.002_464_131_362_053_3,
        -0.865_873_146_423_366_4,
        -0.524_395_684_076_650_2,
        -0.387_804_699_137_963_1,
        -0.046_327_236_791_246_84,
        0.090_263_748_147_439_76,
        0.431_741_210_494_156_9,
        0.568_332_195_432_843_5,
        0.909_809_657_779_560_2,
        1.046_400_642_718_246_8,
        1.387_878_105_064_962_7,
        1.524_469_090_003_650_6,
        1.865_946_552_350_366_4,
        2.002_537_537_289_053_5,
        2.344_014_999_635_769_3,
        2.480_605_984_574_457_2,
        2.822_083_446_921_173,
        2.958_674_431_859_859_2,
        -2.778_146_935_564_979_7,
    ];
    let edges: Vec<String> = (0..20)
        .map(|i| {
            let (a, b) = (comb[i], comb[(i + 1) % 20]);
            line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
        })
        .collect();
    let arcs: Vec<String> = (0..20)
        .map(|i| {
            let (s, e) = (at[i], at[(i + 1) % 20]);
            let e = if e < s { e + TAU } else { e };
            arc_at(8.0, 40.0, 10.0, s, e)
        })
        .collect();
    let p = format!(
        r#"{{"cap": true, "degree": 1, "sections": [{}, {}]}}"#,
        list(&edges),
        list(&arcs)
    );
    // The pin builds it (13440.951857702818).
    let refused = go("loft", &p, &[]).err();
    assert_eq!(refused, Some(Land::Refused("loft_walls_cross".into())));
    // the witness: the corner ruling against the right-hand wall, up to t = 0.6
    let circle = |a: f64| {
        [
            10.0 * scx_num::fmath::cos(a),
            8.0 + 10.0 * scx_num::fmath::sin(a),
        ]
    };
    let ruling = |c: [f64; 2], a: f64, t: f64| {
        let q = circle(a);
        [(1.0 - t) * c[0] + t * q[0], (1.0 - t) * c[1] + t * q[1]]
    };
    for t in [0.0, 0.3, 0.6] {
        // the wall's ends below and above the corner ruling's height (all three move linearly
        // in t, so between the samples too)
        let w = ruling(comb[4], at[4], t);
        assert!(ruling(comb[1], at[1], t)[1] < w[1] && w[1] < ruling(comb[2], at[2], t)[1]);
    }
    // the arc of the right-hand wall runs from at[1] to at[2], both in the fourth quadrant,
    // so its largest x is at at[2]
    let x_max = |t: f64| (1.0 - t) * 18.0 + t * circle(at[2])[0];
    assert!(ruling(comb[4], at[4], 0.0)[0] < x_max(0.0));
    let w = ruling(comb[4], at[4], 0.6);
    assert!(w[0] > x_max(0.6) + 0.05, "{} against {}", w[0], x_max(0.6));
}

/// The sector with its screwed groove less the screw sweep of a disc square to the axis whose
/// centre stands at `height` on the groove's wall at its start (the 23570 cases).
fn sector_groove_less_its_screwed_disc(height: f64) -> Brep {
    let sector = go(
        "revolve",
        r#"{"angle": 1.0471975511965976, "cap": true, "direction": [-0.0, -0.0, -1.0], "origin": [0.0, 0.0, 0.0], "profile": [{"line": {"end": [12.0, 0.0, -1.0], "start": [8.0, 0.0, -1.0]}}, {"line": {"end": [12.0, 0.0, 1.0], "start": [12.0, 0.0, -1.0]}}, {"line": {"end": [8.0, 0.0, 1.0], "start": [12.0, 0.0, 1.0]}}, {"line": {"end": [8.0, 0.0, -1.0], "start": [8.0, 0.0, 1.0]}}]}"#,
        &[],
    )
    .unwrap();
    let groove = go(
        "screw_sweep",
        r#"{"direction": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0], "pitch": 0.5, "profile": [{"line": {"end": [-8.426488874308756, -7.070663706551934, -0.6944444444444444], "start": [-6.894399988070801, -5.7850884871788555, -0.6944444444444444]}}, {"line": {"end": [-8.426488874308756, -7.070663706551934, 0.3055555555555556], "start": [-8.426488874308756, -7.070663706551934, -0.6944444444444444]}}, {"line": {"end": [-6.894399988070801, -5.7850884871788555, 0.3055555555555556], "start": [-8.426488874308756, -7.070663706551934, 0.3055555555555556]}}, {"line": {"end": [-6.894399988070801, -5.7850884871788555, -0.6944444444444444], "start": [-6.894399988070801, -5.7850884871788555, 0.3055555555555556]}}], "tolerance": 5e-05, "turns": 0.7777777777777778}"#,
        &[],
    )
    .unwrap();
    let cut = go("boolean", r#"{"op": "subtract"}"#, &[&sector, &groove]).unwrap();
    let ramp = go(
        "screw_sweep",
        &format!(
            r#"{{"direction": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0], "pitch": 0.5, "profile": [{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [-7.660444431189779, -6.427876096865395, {height:?}], "end": 6.283185307179586, "radius": 1.0, "reference": [-0.7660444431189779, -0.6427876096865395, 0.0], "start": 0.0}}}}], "tolerance": 5e-05, "turns": 0.7777777777777778}}"#
        ),
        &[],
    )
    .unwrap();
    let got = go("boolean", r#"{"op": "subtract"}"#, &[&cut, &ramp]);
    got.unwrap_or_else(|e| panic!("{e:?}"))
}

/// The disc at the groove's top wall: the groove's lines at r 11 end on the ramp's ridge,
/// tangent to its wall there, and their search against the wall is decided past the ridge on
/// the wall's surface; the cut is `479 pi / 24` (the case's closed form).
#[test]
fn a_sector_groove_less_its_screwed_disc_is_decided_at_the_ridge() {
    let body = sector_groove_less_its_screwed_disc(0.305_555_555_555_555_6);
    close(volume(&body), 479.0 * PI / 24.0);
}

/// The disc at the groove's bottom wall: the groove's line at r 11 leaves the ramp's ridge
/// along the wall's tangent there, within the tolerance of the wall's surface past the ridge
/// over a floor-size stretch, and is read by its feet; the cut is `479 pi / 24`.
#[test]
fn a_sector_groove_less_its_screwed_disc_at_its_bottom_wall_is_decided_at_the_ridge() {
    let body = sector_groove_less_its_screwed_disc(-0.694_444_444_444_444_4);
    close(volume(&body), 479.0 * PI / 24.0);
}

/// The natural cubic through `p` as one B-spline on `[0, 1]`, chord-length knots, each inner
/// one three times (as SolidCraft's fit point spline; scx-make's `loft_rails` tests' `natural`).
fn natural(p: &[scx_num::vector3d::Point3]) -> scx_nurbs::NurbsCurve<3> {
    use scx_num::vector3d::Vec3;
    let n = p.len() - 1;
    let h: Vec<f64> = p.windows(2).map(|w| w[0].distance(w[1])).collect();
    let mut m = vec![Vec3::ZERO; n + 1];
    let size = n - 1;
    let mut diag: Vec<f64> = (1..n).map(|i| 2.0 * (h[i - 1] + h[i])).collect();
    let mut rhs: Vec<Vec3> = (1..n)
        .map(|i| ((p[i + 1] - p[i]) * (1.0 / h[i]) - (p[i] - p[i - 1]) * (1.0 / h[i - 1])) * 6.0)
        .collect();
    for i in 1..size {
        let w = h[i] / diag[i - 1];
        diag[i] -= w * h[i];
        rhs[i] = rhs[i] - rhs[i - 1] * w;
    }
    m[size] = rhs[size - 1] * (1.0 / diag[size - 1]);
    for i in (0..size - 1).rev() {
        m[i + 1] = (rhs[i] - m[i + 2] * h[i + 1]) * (1.0 / diag[i]);
    }
    let total: f64 = h.iter().sum();
    let (mut controls, mut knots, mut t) = (vec![p[0].to_array()], vec![0.0; 4], 0.0);
    for i in 0..n {
        let (p0, p3, hi) = (p[i], p[i + 1], h[i]);
        let chord = (p3 - p0) * (1.0 / hi);
        let d0 = chord - (m[i] * 2.0 + m[i + 1]) * (hi / 6.0);
        let d1 = chord + (m[i] + m[i + 1] * 2.0) * (hi / 6.0);
        controls.extend([
            (p0 + d0 * (hi / 3.0)).to_array(),
            (p3 - d1 * (hi / 3.0)).to_array(),
            p3.to_array(),
        ]);
        t += hi;
        knots.extend([if i + 1 == n { 1.0 } else { t / total }; 3]);
    }
    knots.push(1.0);
    let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
    scx_nurbs::NurbsCurve::new(knots, controls, None).unwrap()
}

/// SolidCraft's half nose (their engine test
/// `a_half_nose_lofted_along_rails_joins_its_mirror_image_on_x_0`, PR #29456 after the pin):
/// six sections on y = 0 ... 128, each a line along the flat bottom (z = 10), a cubic over the
/// top and a line down the inner side on x = 0, lofted along a rail over the tops (in x = 0)
/// and one along the bottom corners (in z = 10). The inner side stays on x = 0 (before, the
/// stations turned and it reached x = -0.0368), so the mirror image about x = 0 joined by the
/// traced `transform` and `boolean` union is one body, Full-clean, twice the half's volume,
/// with the half's 5 faces, 9 edges and 6 vertices.
#[test]
fn a_half_nose_lofted_along_rails_joins_its_mirror_image_on_x_0() {
    use scx_make::RailFit;
    use scx_make::loft::{Loft, LoftRules, Section, loft_rails};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::Segment;
    let at = [
        (0.0, 21.0, 40.0),
        (30.0, 19.5, 39.0),
        (60.0, 16.5, 36.0),
        (90.0, 12.5, 31.0),
        (115.0, 8.5, 23.0),
        (128.0, 5.5, 18.0),
    ];
    let p = Point2::new;
    let sections: Vec<Section> = at
        .iter()
        .map(|&(y, w, h)| {
            let frame = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Y, Vec3::X).unwrap();
            let over = Segment::cubic(
                p(w, -10.0),
                p(w, -10.0 - 0.55 * (h - 10.0)),
                p(0.55 * w, -h),
                p(0.0, -h),
            );
            Section::new(
                frame,
                vec![
                    Segment::line(p(0.0, -10.0), p(w, -10.0)),
                    over,
                    Segment::line(p(0.0, -h), p(0.0, -10.0)),
                ],
            )
        })
        .collect();
    let top: Vec<Point3> = at.iter().map(|&(y, _, h)| Point3::new(0.0, y, h)).collect();
    let side: Vec<Point3> = at
        .iter()
        .map(|&(y, w, _)| Point3::new(w, y, 10.0))
        .collect();
    let doc = Document::default();
    let half = loft_rails(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &[natural(&top), natural(&side)],
        RailFit::Scale,
        Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts(&half), [5, 9, 6]);
    let mirrored = go(
        "transform",
        r#"{"matrix": [[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]}"#,
        &[&half],
    )
    .unwrap();
    let whole = go("boolean", r#"{"op": "union"}"#, &[&half, &mirrored]).unwrap();
    // one body: the half's faces, each half's wall and ends joined across x = 0
    assert_eq!(counts(&whole), [5, 9, 6], "the halves did not join");
    let v = scx_rig::check::verdict(&whole, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(v, scx_rig::check::Verdict::Clean);
    close(volume(&whole), 2.0 * volume(&half));
}

/// The coil: a screw sweep about z of the circle of radius `r` about `(big_r, 0, 0)` in the
/// xz plane, `turns` turns rising `pitch` a turn (SolidCraft's coil feature).
fn coil(big_r: f64, r: f64, pitch: f64, turns: f64) -> Brep {
    let section = format!(
        r#"{{"arc": {{"axis": [0.0, 1.0, 0.0], "center": [{big_r:?}, 0.0, 0.0], "radius": {r:?},
        "reference": [1.0, 0.0, 0.0], "start": 0.0, "end": {TAU:?}}}}}"#
    );
    let p = format!(
        r#"{{"direction": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0], "pitch": {pitch:?},
        "tolerance": 0.001, "turns": {turns:?}, "profile": [{section}]}}"#
    );
    go("screw_sweep", &p, &[]).unwrap()
}

/// The box `[lo, hi] x [0, 10]` in z.
fn block(lo: [f64; 2], hi: [f64; 2]) -> Brep {
    let p = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    let profile: Vec<String> = (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
        })
        .collect();
    go("extrude", &extrude(&profile, 10.0), &[]).unwrap()
}

/// `f` over `[a, b]` by the tanh-sinh rule (step 1/64, out to 6): exact to the rounding for a
/// function analytic inside with algebraic singularities at the ends.
fn tanh_sinh(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let step = 1.0 / 64.0;
    let mut sum = 0.0;
    for k in -384..=384 {
        let t = f64::from(k) * step;
        let s = FRAC_PI_2 * scx_num::fmath::sinh(t);
        let x = mid + half * scx_num::fmath::tanh(s);
        if x <= a || x >= b {
            continue;
        }
        sum += FRAC_PI_2 * scx_num::fmath::cosh(t)
            / (scx_num::fmath::cosh(s) * scx_num::fmath::cosh(s))
            * f(x);
    }
    sum * half * step
}

/// PF3133: a coil cut by a plane `x = c` through its tube. The face of the tube about the
/// profile's seam (the outer equator `v = 0`, where the plane's section touches it at either
/// end) runs below the net's first knot in `v`, and its integrals ran across the copy of the
/// net's knot at `v = -1/4` there unsplit: the inner rule's cuts changed with the trim, and
/// the outer rule gave up (`StepControl`). The breaks are now taken on each copy of a closed
/// net, as the enclosure takes them (PF826).
///
/// Truth: the screw motion of a point `(rho, zeta)` of the profile disc sweeps `rho dA
/// dtheta`, and its `x` is `rho cos theta`; over whole turns `T` the part with `x >= c` is
/// `T int 2 rho acos(c / rho) 2 sqrt(r^2 - (rho - R)^2) d rho` over `rho` in
/// `[max(c, R - r), R + r]`, read by the tanh-sinh rule. The coils are moved up `r + 0.1`,
/// clear of the block's floor. Main measured the first coil's part 1.6e-9 off (14.62519028
/// against 14.62519025), and gave up on others.
///
/// PF3163: a plane `x = R + r - 1e-3` cuts a lens of about 5e-6 off each turn. The
/// placement's volume sign of a lens padded it by its net's distance from the sweep over
/// the whole tube's area (6.6e-3 on the first such coil), so the sign never showed
/// (`SignUndecided`); the pad now reads the lens face's own uv box.
#[test]
fn a_coil_cut_by_a_plane_through_its_tube_measures() {
    for (big_r, r, pitch, turns, c) in [
        (5.0, 0.8, 4.0, 2.0, 4.6_f64),
        (2.5, 0.3, 1.5, 4.0, 2.35),
        (1.0, 0.9, 2.0, 2.0, 0.55),
        // PF3163: x = R + r - 1e-3 cuts a lens of about 5e-6 off each turn's tube
        (4.0, 0.5, 4.0, 2.0, 4.499),
        (5.0, 0.8, 4.0, 2.0, 5.799),
        (2.5, 0.3, 1.5, 4.0, 2.799),
    ] {
        let tube = go(
            "transform",
            &format!(
                r#"{{"matrix": [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, {:?}, 1]]}}"#,
                r + 0.1
            ),
            &[&coil(big_r, r, pitch, turns)],
        )
        .unwrap();
        let lo = c.max(big_r - r);
        let inside = turns
            * tanh_sinh(
                |rho| {
                    let d = rho - big_r;
                    4.0 * rho * scx_num::fmath::acos(c / rho) * (r * r - d * d).max(0.0).sqrt()
                },
                lo,
                big_r + r,
            );
        let block_volume = (30.0 - c) * 60.0 * 10.0;
        let at = format!("R {big_r} r {r} pitch {pitch} turns {turns} x = {c}");
        for (op, want) in [("intersect", inside), ("subtract", block_volume - inside)] {
            let cube = block([c, -30.0], [30.0, 30.0]);
            let b = go("boolean", &format!(r#"{{"op": "{op}"}}"#), &[&cube, &tube])
                .unwrap_or_else(|e| panic!("{at} {op}: {e:?}"));
            let v = volume(&b);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{at} {op}: {v} against {want}"
            );
        }
    }
}

/// coil-sign-2 (PF3163 review): the certified enclosures of a coil cut through its tube hold
/// the volume. The cut faces run across the tube's profile seam (the outer equator, the net's
/// cut at `v = 0`), and the enclosure read a cell across the cut as one patch, the first
/// span's formula continued below `v = 0` instead of the last span's copy: the net's
/// enclosure missed by up to 3.2e-4 (`x >= 4.25`), and with PF3163's face-tight pad so did
/// the certified one. A closed net's cuts are now lines the cells split on.
///
/// Each row: `enclose_net_volume` (the nets read, no pad; within 1e-9 relative of the
/// definition on these bodies, far inside its width) and `enclose_volume` (padded for the
/// nets' gap, `io4`) both hold the truth. Truth as
/// [`a_coil_cut_by_a_plane_through_its_tube_measures`]; the whole tube `pi r^2 R Theta`.
#[test]
fn a_coil_s_certified_volume_holds_where_a_plane_cuts_its_seam() {
    for (big_r, r, pitch, turns, c) in [
        (4.0, 0.5, 4.0, 2.0, None::<f64>),
        (4.0, 0.5, 4.0, 2.0, Some(4.45)),
        (4.0, 0.5, 4.0, 2.0, Some(4.25)),
        (4.0, 0.5, 4.0, 1.0, Some(4.25)),
        (2.5, 0.3, 1.5, 4.0, Some(2.799)),
        (4.0, 0.5, 4.0, 2.0, Some(4.499)),
        (4.0, 0.5, 4.0, 2.0, Some(3.75)),
    ] {
        let tube = go(
            "transform",
            &format!(
                r#"{{"matrix": [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, {:?}, 1]]}}"#,
                r + 0.1
            ),
            &[&coil(big_r, r, pitch, turns)],
        )
        .unwrap();
        let at = format!("R {big_r} r {r} pitch {pitch} turns {turns} x >= {c:?}");
        let (b, want) = match c {
            None => (tube, PI * r * r * big_r * TAU * turns),
            Some(c) => {
                let inside = turns
                    * tanh_sinh(
                        |rho| {
                            let d = rho - big_r;
                            4.0 * rho
                                * scx_num::fmath::acos(c / rho)
                                * (r * r - d * d).max(0.0).sqrt()
                        },
                        c.max(big_r - r),
                        big_r + r,
                    );
                let cube = block([c, -30.0], [30.0, 30.0]);
                let b = go("boolean", r#"{"op": "intersect"}"#, &[&cube, &tube])
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                (b, inside)
            }
        };
        let net =
            scx_mass::enclose_net_volume(&b, 1e-4 * want, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
        assert!(
            net.lo <= want && want <= net.hi,
            "{at}: nets [{}, {}] against {want}",
            net.lo,
            net.hi
        );
        let padded =
            scx_mass::enclose_volume(&b, 5e-2 * want, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
        assert!(
            padded.lo <= want && want <= padded.hi,
            "{at}: padded [{}, {}] against {want}",
            padded.lo,
            padded.hi
        );
    }
}

/// PF3016 (gate 748, SolidCraft's coil cut): a block with a face on a plane through the
/// coil's axis (x = 0, y = 0 or both) less the coil, and the two's common part; and a block
/// round the whole coil. The plane cuts the tube in its profile circle, a closed section from
/// the tube's seam round to it, whose pcurve on the tube's procedural wall runs down from the
/// seam; the fit held it on the seam and refused (`Unsupported(nurbs)`). The y = 0 face also
/// holds both ends' discs.
///
/// Truth: a screw motion of a profile in a plane through the axis sweeps `x dA dtheta`, so
/// the coil over `Theta` radians is `pi r^2 R Theta`; the block's floor z = 0 cuts off the
/// start's lower half disc as the profile rises, `(2 pi R / pitch) (2 r^3 / 3)` (with
/// `r < pitch / 4` that stays in the block's first quarter turn). The pin builds each, its
/// volumes off by its coil's sweep tolerance (the first coil's quarter 4.410808 against
/// 4.411203).
/// SolidCraft's check keeps each: Full check finds nothing, and leaves the pairs of a
/// procedural face it cannot read undecided, as it does on the block round the coil, which
/// main builds too.
#[test]
fn a_block_on_a_plane_through_a_coil_s_axis_cuts_it() {
    use scx_rig::check::Verdict;
    for (big_r, r, pitch, turns) in [
        (4.0, 0.5, 4.0, 1.0),
        (3.0, 0.4, 3.0, 2.0),
        (6.0, 1.0, 5.0, 1.0),
    ] {
        let tube = coil(big_r, r, pitch, turns);
        let floor = TAU * big_r / pitch * 2.0 * r * r * r / 3.0;
        // Each block: its corners and the angle of each turn it holds.
        for (lo, hi, held) in [
            ([0.0, 0.0], [10.0, 10.0], FRAC_PI_2),
            ([0.0, -10.0], [10.0, 10.0], PI),
            ([-10.0, 0.0], [10.0, 10.0], PI),
            ([-10.0, -10.0], [10.0, 10.0], TAU),
        ] {
            let block_volume = (hi[0] - lo[0]) * (hi[1] - lo[1]) * 10.0;
            let inside = PI * r * r * big_r * held * turns - floor;
            let at = format!("R {big_r} r {r} pitch {pitch} turns {turns} block {lo:?} {hi:?}");
            for (op, want) in [("subtract", block_volume - inside), ("intersect", inside)] {
                let cube = block(lo, hi);
                let b = go("boolean", &format!(r#"{{"op": "{op}"}}"#), &[&cube, &tube])
                    .unwrap_or_else(|e| panic!("{at} {op}: {e:?}"));
                let v = volume(&b);
                assert!(
                    (v - want).abs() <= 1e-9 * want,
                    "{at} {op}: {v} against {want}"
                );
                let doc = Document::default();
                let verdict = scx_rig::check::verdict(&b, &mut PlainCx::new().cx(&doc)).unwrap();
                assert!(
                    matches!(
                        verdict,
                        Verdict::Clean
                            | Verdict::Warned {
                                non_manifold: 0,
                                exhausted: false,
                                ..
                            }
                    ),
                    "{at} {op}: {verdict:?}"
                );
            }
        }
    }
}

/// The `sweep` (`frame: translate`) of a profile of two squares `gap` apart, side by side
/// on `y = 0`, along the slant `(10, 0, dz)`: each region's sweep, then their union.
fn two_squares_translated(gap: f64, dz: f64) -> Result<scx_rig::ops::Ran, Land> {
    let sq = |x0: f64, x1: f64| -> Vec<String> {
        let p = [[x0, 0.0], [x1, 0.0], [x1, 5.0], [x0, 5.0]];
        (0..4)
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % 4]);
                line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
            })
            .collect()
    };
    let mut profile = sq(0.0, 5.0);
    profile.extend(sq(5.0 + gap, 10.0));
    let path = list(&[line([0.0; 3], [10.0, 0.0, dz])]);
    let p = format!(
        r#"{{"cap": true, "frame": "translate", "path": {path}, "profile": {}}}"#,
        list(&profile)
    );
    let doc = Document::default();
    run(
        "sweep",
        &parse(&p).unwrap(),
        &[],
        &mut PlainCx::new().cx(&doc),
    )
}

/// PF4240: two squares `3e-5` apart translated along a shallow slant `(10, 0, 1)` stand with
/// their facing walls about `3e-6` apart. Along a straight line the translated sweep is the
/// pin's linear sweep, its walls planes (it was the procedural walls, whose union with the
/// coplanar `y = 0` walls side by side did not finish in minutes). The two prisms' union
/// now finishes: their facing walls are one place (within the coincidence) but the bottom
/// and top edges of those walls stand `3e-5` apart in the caps, past twice the coincidence,
/// so it refuses `spread_past_coincidence` (the 12-10 sub-resolution ruling, clause (f)).
/// Walls `3e-5` apart (gap `3e-4`) are two bodies, each its prism; squares `1` apart too.
#[test]
fn two_squares_a_hair_apart_translated_along_a_slant_finish() {
    assert_eq!(
        two_squares_translated(3e-5, 1.0).map(|r| r.body.faces().len()),
        Err(Land::Refused("spread_past_coincidence".into()))
    );
    for gap in [3e-4, 1.0] {
        let ran = two_squares_translated(gap, 1.0).unwrap();
        assert_eq!(ran.body.faces().len(), 12, "gap {gap}");
        assert!(
            ran.body
                .faces()
                .all(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        );
        close(volume(&ran.body), 25.0 + 5.0 * (5.0 - gap));
    }
}

/// SolidCraft #23648 (the rig's `fillets/23648-cone-rim-notched-beside-its-seam-r0-1`, row
/// `PF5460`): a frustum R 2 at z = 0 to R 1 at z = 3, revolved about -z (its seam at +x); a
/// notch R 0.12 from z = 2 up through the top's rim, its circle from 0.6131 rad; the part
/// above z = 1.5; then the top's rim loop, picked by the pin's three edges (the rim's arc, the
/// notch's arc on the top and the rim's 2.788e-5 piece past the seam), rounded r 0.1.
///
/// The notch wall's seam ended on the wall's curve down into the cone; scx puts it on a free
/// ruling of the wall, which parts the notch's arc on the top in two. The wall's curve, now
/// one edge, has the two ends the pin's notch arc has: its place alone names the wrong edge
/// (the round refused `trace_ball_folds` along the curve into the notch). The pick's point,
/// on the top's arc, chooses the run of the arc's two pieces.
///
/// The volume is the case's analytic bound (its derivation: the top half of the frustum
/// `pi 1.5 / 3 (1.5^2 + 1.5 + 1)`, less the notch's lens, less the rim's and the notch's
/// round sections swept along their arcs (Pappus), the two corners within the larger setback):
/// `[7.4117001, 7.4141868]`.
#[test]
fn a_cones_rim_loop_picked_past_a_notch_beside_its_seam_rounds_the_top_s_arcs() {
    let part = notched_cone_top();
    let p = notched_cone_rim_pick([0.873_667_865_521_752_5, 0.105_440_658_786_516_58, 3.0]);
    // every picked edge lies on the top (z = 3), the notch's arc as its two pieces
    let doc = Document::default();
    let sel = parse(&p).unwrap();
    let runs = scx_rig::pick::edge_runs(
        scx_rig::json::get(&sel, "edges"),
        Operand::built(&part),
        &PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(runs.iter().map(Vec::len).collect::<Vec<_>>(), [1, 2, 1]);
    for e in runs.iter().flatten() {
        let x = part.edge(*e).unwrap();
        for v in x.ends() {
            let z = part.vertex(v).unwrap().point().z;
            assert!((z - 3.0).abs() < 1e-9, "{e:?} ends at z = {z}");
        }
    }
    // the notch's arc, not the rim's arcs again: the middle run shares no edge with the others
    assert!(
        runs[1]
            .iter()
            .all(|e| !runs[0].contains(e) && !runs[2].contains(e)),
        "{runs:?}"
    );
    let b = go("blend_dropping", &p, &[&part]).unwrap();
    let v = volume(&b);
    assert!((7.411_700_1..=7.414_186_8).contains(&v), "{v}");
}

/// The part of [`a_cones_rim_loop_picked_past_a_notch_beside_its_seam_rounds_the_top_s_arcs`]
/// (SolidCraft #23648): the notched frustum's top half.
fn notched_cone_top() -> Brep {
    let frustum = go(
        "revolve",
        r#"{"angle": 6.283185307179586, "cap": true, "direction": [-0.0, -0.0, -1.0],
        "origin": [0.0, 0.0, 0.0], "profile": [
        {"line": {"end": [2.0, 0.0, 0.0], "start": [0.0, 0.0, 0.0]}},
        {"line": {"end": [1.0, 0.0, 3.0], "start": [2.0, 0.0, 0.0]}},
        {"line": {"end": [0.0, 0.0, 3.0], "start": [1.0, 0.0, 3.0]}},
        {"line": {"end": [0.0, 0.0, 0.0], "start": [0.0, 0.0, 3.0]}}]}"#,
        &[],
    )
    .unwrap();
    let notch = go(
        "extrude",
        r#"{"cap": true, "corner": "curvature", "direction": [0.0, 0.0, 1.0], "distance": 1.0,
        "draft": 0.0, "profile": [{"arc": {"axis": [0.0, 0.0, 1.0],
        "center": [0.9927966596691141, 0.11981148755377824, 2.0], "end": 6.896285307179586,
        "radius": 0.12, "reference": [1.0, 0.0, 0.0], "start": 0.6131}}]}"#,
        &[],
    )
    .unwrap();
    let notched = go("boolean", r#"{"op": "subtract"}"#, &[&frustum, &notch]).unwrap();
    let h = 19.209_372_712_298_55;
    let upper = go("extrude", &extrude(&square(-h, 2.0 * h, 1.5), h), &[]).unwrap();
    go("boolean", r#"{"op": "intersect"}"#, &[&notched, &upper]).unwrap()
}

/// The R 0.1 round of [`notched_cone_top`]'s rim loop, picked by the pin's three edges, the
/// notch's (second) pick read at the point `mid`.
fn notched_cone_rim_pick(mid: [f64; 3]) -> String {
    format!(
        r#"{{"edges": {{"kind": "edge", "picked": [
        {{"at": [[0.9999999999999998, 0.0, 3.0000000000000004],
                [0.9712970478277266, 0.23786980657734255, 3.0000000000000004]], "index": 2}},
        {{"at": [[0.9712970478277266, 0.23786980657734255, 3.0000000000000004],
                [0.999999999611266, 2.7883109439826895e-05, 3.0000000000000004]], "index": 6}},
        {{"at": [[0.999999999611266, 2.7883109439826895e-05, 3.0000000000000004],
                [0.9999999999999998, 0.0, 3.0000000000000004]], "index": 5}}],
        "points": [[-0.9925787376556656, -0.11975141447473903, 3.0000000000000004],
                   [{:?}, {:?}, {:?}],
                   [0.9999999998056328, 1.3941554719913447e-05, 3.0000000000000004]],
        "tolerance": 0.226}}, "kind": "round", "sizes": [0.1, 0.1, 0.1], "turn": "auto"}}"#,
        mid[0], mid[1], mid[2]
    )
}

/// t2's counterexample (review 1218zz8, row `PF5460`): the notch's pick read 4.4e-16 mm off
/// the vertex where the notch's arc meets the rim's arc. The notch's run and the rim's run
/// through the seam both end there, 2.2e-16 and 4.4e-16 mm from the point, within the body's
/// 1e-5 mm resolution of each other: no distinguishable winner, so the pick names several
/// edges and the round refuses it (the strictly nearest once took the rim's run, which the
/// blend folded into the rim's own picks and rounded the wrong loop within the volume band).
#[test]
fn a_cones_rim_notch_picked_at_its_shared_vertex_names_several_edges() {
    let part = notched_cone_top();
    let p = notched_cone_rim_pick([0.971_297_047_827_727, 0.237_869_806_577_343_2, 3.0]);
    let doc = Document::default();
    let sel = parse(&p).unwrap();
    let runs = scx_rig::pick::edge_runs(
        scx_rig::json::get(&sel, "edges"),
        Operand::built(&part),
        &PlainCx::new().cx(&doc),
    );
    assert!(matches!(runs, Err(Land::Input(_))), "{runs:?}");
    let b = go("blend_dropping", &p, &[&part]);
    assert!(
        matches!(b, Err(Land::Input(_))),
        "{:?}",
        b.map(|b| volume(&b))
    );
}

/// The rectangle sheet `[0, 10] x [0, 6]` at `z = 2` (a ring's top face, its hole taken away
/// and copied out), and the edge pick placed from `a` to `b` with the point `p` (aperture
/// 0.1) read on it: t2's controls for the run picker above (review 1218zo, row `PF5460`).
fn rectangle_pick(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> (Brep, String) {
    let rect = |x0: f64, y0: f64, x1: f64, y1: f64| {
        let c = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
        (0..4)
            .map(|i| {
                let (s, t) = (c[i], c[(i + 1) % 4]);
                line([s[0], s[1], 0.0], [t[0], t[1], 0.0])
            })
            .collect::<Vec<_>>()
    };
    let mut prof = rect(0.0, 0.0, 10.0, 6.0);
    prof.extend(rect(3.0, 2.0, 5.0, 4.0));
    let ring = go("extrude", &extrude(&prof, 2.0), &[]).unwrap();
    let face = r#"{"face": {"kind": "face", "picked": [{"at": [], "index": 99}],
        "points": [[1.0, 1.0, 2.0]], "tolerance": 0.1}, "holes": null, "in_place": false,
        "outer": false}"#;
    let sheet = go("untrim_face", face, &[&ring]).unwrap();
    let edge = format!(
        r#"{{"kind": "edge", "picked": [{{"at": [[{:?}, {:?}, 2.0], [{:?}, {:?}, 2.0]],
        "index": 99}}], "points": [[{:?}, {:?}, 2.0]], "tolerance": 0.1}}"#,
        a[0], a[1], b[0], b[1], p[0], p[1]
    );
    (sheet, edge)
}

/// What a rectangle pick names on the sheet: each run's edges by their two ends (x, y).
fn rectangle_runs(sheet: &Brep, edge: &str) -> Result<Vec<Vec<[[f64; 2]; 2]>>, Land> {
    let doc = Document::default();
    let runs = scx_rig::pick::edge_runs(
        &parse(edge).unwrap(),
        Operand::built(sheet),
        &PlainCx::new().cx(&doc),
    )?;
    Ok(runs
        .iter()
        .map(|r| {
            r.iter()
                .map(|e| {
                    let x = sheet.edge(*e).unwrap();
                    let [s, t] = [x.start().point(), x.end().point()];
                    [[s.x, s.y], [t.x, t.y]]
                })
                .collect()
        })
        .collect())
}

/// Whether the edge with ends `got` is the side from `a` to `b` (either way round).
fn is_side(got: [[f64; 2]; 2], a: [f64; 2], b: [f64; 2]) -> bool {
    let at = |p: [f64; 2], q: [f64; 2]| (p[0] - q[0]).abs().max((p[1] - q[1]).abs()) < 1e-9;
    (at(got[0], a) && at(got[1], b)) || (at(got[0], b) && at(got[1], a))
}

/// A rectangle's side picked by its two corners is that one edge, whether the point is at its
/// middle or on its end (where the other three sides, a detour from end to end, also meet):
/// corners end every run, so the detour is no candidate.
#[test]
fn a_rectangle_sheets_side_picked_by_its_corners_is_that_one_edge() {
    for p in [[5.0, 0.0], [0.0, 0.0]] {
        let (sheet, edge) = rectangle_pick([0.0, 0.0], [10.0, 0.0], p);
        let runs = rectangle_runs(&sheet, &edge).unwrap();
        assert_eq!(runs.len(), 1, "{p:?}: {runs:?}");
        assert_eq!(runs[0].len(), 1, "{p:?}: {runs:?}");
        assert!(is_side(runs[0][0], [0.0, 0.0], [10.0, 0.0]), "{runs:?}");
    }
    // extended by 1 there, the sheet grows on that side alone: [0, 10] x [-1, 6]
    let (sheet, edge) = rectangle_pick([0.0, 0.0], [10.0, 0.0], [5.0, 0.0]);
    let call = format!(r#"{{"distance": 1.0, "edge": {edge}, "how": "natural"}}"#);
    let b = go("extend_sheet", &call, &[&sheet]).unwrap();
    let ys: Vec<f64> = b.edges().map(|e| e.start().point().y).collect();
    let xs: Vec<f64> = b.edges().map(|e| e.start().point().x).collect();
    close(ys.iter().copied().fold(f64::MAX, f64::min), -1.0);
    close(ys.iter().copied().fold(f64::MIN, f64::max), 6.0);
    close(xs.iter().copied().fold(f64::MIN, f64::max), 10.0);
}

/// A place no edge or seam-parted run joins names nothing, and the op refuses the pick rather
/// than run on other edges: the diagonal (0, 0) to (10, 6) (the bottom and right sides join
/// those corners, turning at (10, 0)) with its point 1.5 off every side, and a closed pick at
/// a corner (the four sides go round from it).
#[test]
fn a_rectangle_sheets_diagonal_or_corner_loop_names_no_edge() {
    for (b, p) in [([10.0, 6.0], [2.5, 1.5]), ([0.0, 0.0], [2.5, 0.0])] {
        let (sheet, edge) = rectangle_pick([0.0, 0.0], b, p);
        assert!(
            matches!(rectangle_runs(&sheet, &edge), Err(Land::Input(_))),
            "{b:?}"
        );
        let call = format!(r#"{{"distance": 1.0, "edge": {edge}, "how": "natural"}}"#);
        assert!(
            matches!(go("extend_sheet", &call, &[&sheet]), Err(Land::Input(_))),
            "{b:?}"
        );
    }
}
