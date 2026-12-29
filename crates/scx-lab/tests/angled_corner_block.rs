// Written for solidcorex. Apache-2.0.
//! `angled_corner_block`'s bore rim chamfered (PF6697), what its points file cannot hold: the
//! points' relative allowance is 7 mm3 on this body and the whole chamfer removes less than 9.
//! And the breakout edges chamfered over a chamfered cut (PF8623).

use scx_lab::case::Value;
use scx_lab::run::{Mode, run_mode_body};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/angled_corner_block.rhai");

/// The body before the rim's chamfer, by the corner's size (both kernels, to 1e-9).
const BEFORE: [(f64, f64); 2] = [(15.0, 71_393.278_961), (10.0, 71_458.787_131)];

/// What the rim's chamfer of `size` removes under Sample, the block's corner rounded `corner`,
/// and nothing where it is refused.
fn removed(corner: f64, size: f64) -> Option<f64> {
    let p: Point = [
        ("corner_size", Value::Num(corner)),
        ("hole", Value::Text("chamfer".to_string())),
        ("hole_size", Value::Num(size)),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    let (m, _) = run_mode_body(&load(CASE, &p).unwrap_or_default(), Mode::Sample);
    let before = BEFORE.iter().find(|(c, _)| (c - corner).abs() < 1e-9)?.1;
    m.volume.map(|(v, _)| before - v)
}

/// The truth: each foot the size along its own face at every station of the rim (ruling D59).
/// Integrated without a kernel in two ways, the wedge swept along the rim and the chamfer's face
/// seen from above, which agree within 6e-7; on a level top the first and second both give the
/// closed form `(pi / 2) (s^2 / 2) (9 + s / 3)` a quarter to 1e-9 (docs/12
/// `chamfer-open-chain-one-offset`).
#[test]
fn the_bore_rims_chamfer_holds_its_size_at_every_station() {
    let truths = [
        (15.0, 0.25, 0.371_003),
        (15.0, 0.5, 1.521_704),
        // PF8218: a foot passes onto the wall beside the cut's round before the corner's round
        (15.0, 0.77, 3.706_259),
        (15.0, 0.8, 4.012_303),
        (15.0, 1.0, 6.388_563),
        (10.0, 1.0, 8.785_122),
    ];
    let off: Vec<String> = truths
        .into_iter()
        .map(|(corner, size, truth)| (corner, size, truth, removed(corner, size)))
        .filter(|(_, _, truth, got)| !got.is_some_and(|r| (r - truth).abs() < 1e-4))
        .map(|(corner, size, truth, got)| {
            format!("corner {corner}, size {size}: {got:?}, not {truth}")
        })
        .collect();
    assert!(off.is_empty(), "{off:#?}");
}

/// PF7176, PF7178: the breakout edges rounded 1.65, then the bore's rim rounded, its chain
/// running on over both of those rounds. What the rim's round removes is integrated without a
/// kernel, column by column under the balls rolled along the bore's wall and those rounds and
/// up to the planes square to the rim at its two ends. The round's long edges are whole: 21
/// faces, 51 edges, 32 vertices.
#[test]
fn the_bore_rims_round_runs_over_the_breakout_rounds_in_whole_edges() {
    // the body before the rim's round, by the cut's size (both kernels, to 1e-8)
    let (cut_15, cut_10) = (71_389.825_013_68, 71_430.346_465_94);
    // the integral's own error is 5e-6, or 1e-5 on the coarser grid of the larger sizes (row
    // PF7374: from 1.33 at the cut of 15 and at 1.5 at the cut of 10 a link of the rim touches
    // its own two faces only near its end). Those are built under both proof modes
    let (sample, both) = (&[Mode::Sample][..], &[Mode::Sample, Mode::Prove][..]);
    for (cut, before, size, truth, within, modes) in [
        (15.0, cut_15, 1.25, 0.564_070, 5e-6, sample),
        (15.0, cut_15, 1.3, 0.613_399, 5e-6, sample),
        (10.0, cut_10, 0.8, 0.324_573, 5e-6, sample),
        (10.0, cut_10, 1.3, 0.876_875, 5e-6, sample),
        (15.0, cut_15, 1.33, 0.644_132, 1e-5, both),
        (15.0, cut_15, 1.35, 0.665_092, 1e-5, sample),
        (15.0, cut_15, 1.4, 0.719_187, 1e-5, sample),
        (15.0, cut_15, 1.5, 0.834_740, 1e-5, sample),
        // the ball touches a link's own faces between two of the stations it is tried at
        (15.0, cut_15, 1.52, 0.859_052, 1e-5, sample),
        (10.0, cut_10, 1.5, 1.176_969, 1e-5, both),
    ] {
        let p: Point = [
            ("cut_size", Value::Num(cut)),
            ("side", Value::Text("round".to_string())),
            ("side_size", Value::Num(1.65)),
            ("hole", Value::Text("round".to_string())),
            ("hole_size", Value::Num(size)),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
        for &mode in modes {
            let (m, body) = run_mode_body(&load(CASE, &p).unwrap_or_default(), mode);
            let got = m.volume.map(|(v, _)| before - v);
            assert!(
                got.is_some_and(|r| (r - truth).abs() < within),
                "cut {cut}, rim {size}, {mode:?}: {got:?}, not {truth}"
            );
            let counts = body.map(|b| (b.faces().count(), b.edges().count(), b.vertices().count()));
            assert_eq!(
                counts,
                Some((21, 51, 32)),
                "cut {cut}, rim {size}, {mode:?}"
            );
        }
    }
}

/// PF11516: the bore's rim rounded with nothing else blended after the hole. From about 1.195 the
/// ball's foot on the cut's round passes onto the wall beside it before the corner's round, a
/// cylinder that leans to the rim, cuts the round's end; up to 1.39 it does so past the plane
/// square to the rim at its end. What the round removes is integrated without a kernel, over the
/// arcs of the balls rolled along the bore under the cut's round and walls, up to the corner's
/// round (good to 1e-6). The round is three faces from 1.22 on. Up to 1.18 it is one: the foot
/// is still on the cut's round where the corner's round cuts it, and past there that round is
/// carried on, in the integral as in the blend.
#[test]
fn the_bore_rims_round_rolls_onto_the_wall_before_the_corners_round() {
    for (size, truth, counts) in [
        (1.18, 0.623_283, (13, 33, 22)),
        (1.22, 0.667_804, (15, 37, 24)),
        (1.25, 0.702_374, (15, 37, 24)),
        (1.3, 0.762_065, (15, 37, 24)),
        (1.38, 0.862_984, (15, 37, 24)),
        (1.4, 0.889_259, (15, 37, 24)),
    ] {
        for nurbs in ["off", "on"] {
            let p: Point = [
                ("hole", Value::Text("round".to_string())),
                ("hole_size", Value::Num(size)),
                ("nurbs", Value::Text(nurbs.to_string())),
            ]
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect();
            for mode in [Mode::Sample, Mode::Prove] {
                let at = format!("rim {size}, nurbs {nurbs}, {mode:?}");
                let (m, body) = run_mode_body(&load(CASE, &p).unwrap_or_default(), mode);
                let got = m.volume.map(|(v, _)| BEFORE[0].1 - v);
                assert!(
                    got.is_some_and(|r| (r - truth).abs() < 5e-6),
                    "{at}: {got:?}, not {truth}"
                );
                let got =
                    body.map(|b| (b.faces().count(), b.edges().count(), b.vertices().count()));
                assert_eq!(got, Some(counts), "{at}");
            }
        }
    }
}

/// PF11516: the breakout edges chamfered, then the bore's rim, its chain running on over both
/// flats' upper edges. A flat's chamfer carried on past the bore's wall comes out beyond the bore,
/// where its foot meets the cut's round's edge: that crossing is past the chamfer's end, not
/// short of it. The body is the height over the plan integrated without a kernel, each foot the
/// size along its own face at every station (good to 1e-5).
#[test]
fn a_flats_upper_edge_is_chamfered_up_to_the_bore() {
    for (side, size, truth) in [
        (3.0, 1.7, 71_266.314_77),
        (5.0, 1.7, 71_075.999_65),
        (5.0, 1.8, 71_073.883_49),
        (5.0, 2.6, 71_052.109_03),
    ] {
        let p: Point = [
            ("side", Value::Text("chamfer".to_string())),
            ("side_size", Value::Num(side)),
            ("hole", Value::Text("chamfer".to_string())),
            ("hole_size", Value::Num(size)),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
        for mode in [Mode::Sample, Mode::Prove] {
            let at = format!("side {side}, rim {size}, {mode:?}");
            let (m, body) = run_mode_body(&load(CASE, &p).unwrap_or_default(), mode);
            let got = m.volume.map(|(v, _)| v);
            assert!(
                got.is_some_and(|v| (v - truth).abs() < 5e-5),
                "{at}: {got:?}, not {truth}"
            );
            let counts = body.map(|b| (b.faces().count(), b.edges().count(), b.vertices().count()));
            assert_eq!(counts, Some((19, 49, 32)), "{at}");
        }
    }
}

/// Row PF8849: both edges of the corner's chamfer chamfered at its size again, wider together than
/// it: a ridge, or one plane where that is asked for. The script holds each body to its closed form
/// and its count of faces before the corner is cut back.
#[test]
fn the_corners_chamfer_is_chamfered_to_a_ridge_or_one_plane() {
    for flat in ["ridge", "one_plane"] {
        for size in [0.5, 15.0] {
            for mode in [Mode::Sample, Mode::Prove] {
                let p: Point = [
                    ("corner", Value::Text("chamfer".to_string())),
                    ("corner_size", Value::Num(size)),
                    ("flat", Value::Text(flat.to_string())),
                    ("cut", Value::Text("none".to_string())),
                    ("hole_pos", Value::Num(25.0)),
                ]
                .into_iter()
                .map(|(k, v)| (k.to_string(), v))
                .collect();
                let (m, body) = run_mode_body(&load(CASE, &p).unwrap_or_default(), mode);
                assert!(
                    body.is_some() && m.unmet.is_empty(),
                    "{flat}, {size}: {:?} {:?}",
                    m.volume,
                    m.unmet
                );
            }
        }
    }
}

/// PF8623: the breakout edges chamfered 2 where the cut's shared edge is chamfered: each side
/// edge ends 0.1 from an edge between two flat faces at a cut of 6, and one of its chamfer's
/// rails ends on the face beside the one it ends on. The truth is the height over the plan
/// integrated without a kernel, each foot 2 along its face's section (ruling D59) and the
/// chamfer run on past its ends for the flat faces to cut.
#[test]
fn a_breakout_chamfer_ends_on_two_flat_faces() {
    for (cut, truth) in [
        (5.0, 71_302.719_422),
        (5.9, 71_250.334_491),
        (6.0, 71_243.721_872),
        (6.1, 71_236.944_991),
        (7.0, 71_168.298_330),
    ] {
        let p: Point = [
            ("cut", Value::Text("chamfer".to_string())),
            ("cut_size", Value::Num(cut)),
            ("side", Value::Text("chamfer".to_string())),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
        for mode in [Mode::Sample, Mode::Prove] {
            let (m, _) = run_mode_body(&load(CASE, &p).unwrap_or_default(), mode);
            let got = m.volume.map(|(v, _)| v);
            assert!(
                got.is_some_and(|v| (v - truth).abs() < 1e-5),
                "cut {cut}, {mode:?}: {got:?}, not {truth}"
            );
        }
    }
}

/// PF9048: the bore's rim rounded 1 on the cut's chamfer, whose edges the round's foot runs past
/// near the rim's two ends (cuts 5.9 to 6.2 were refused): the leaning planes beside the chamfer cut
/// the round there, and the block's rounded corner ends it. What the round removes is the height
/// under the body's top over the ball rolled along the bore and the chamfer, run on past the
/// rim's ends, integrated in plan without a kernel; the body before it is both kernels' to 1e-8.
/// PF9218: with every face a net and none recognised, the same body.
#[test]
fn the_bore_rims_round_is_cut_by_the_planes_beside_a_narrow_chamfer() {
    for (cut, before, removed) in [
        (5.9, 71_298.282_824_87, 0.131_026),
        (6.0, 71_291.529_974_80, 0.132_556),
        (6.1, 71_284.598_103_50, 0.133_022),
        (7.0, 71_214.007_543_67, 0.133_079),
    ] {
        for (nurbs, mode) in [
            ("off", Mode::Sample),
            ("off", Mode::Prove),
            ("on", Mode::Sample),
            ("on", Mode::Prove),
        ] {
            let p: Point = [
                ("cut", Value::Text("chamfer".to_string())),
                ("cut_size", Value::Num(cut)),
                ("hole", Value::Text("round".to_string())),
                ("nurbs", Value::Text(nurbs.to_string())),
            ]
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect();
            let (m, body) = run_mode_body(&load(CASE, &p).unwrap_or_default(), mode);
            let got = m.volume.map(|(v, _)| before - v);
            assert!(
                got.is_some_and(|r| (r - removed).abs() < 5e-6),
                "cut {cut}, nurbs {nurbs}, {mode:?}: {got:?}, not {removed}"
            );
            let counts = body.map(|b| (b.faces().count(), b.edges().count(), b.vertices().count()));
            // under Prove the nets' section at one end may come in two pieces, at 5.9 and 6.1 alone
            let split = (cut - 5.9_f64).abs() < 1e-9 || (cut - 6.1_f64).abs() < 1e-9;
            let two = split && nurbs == "on" && mode == Mode::Prove && counts == Some((13, 34, 23));
            assert!(
                two || counts == Some((13, 33, 22)),
                "cut {cut}, nurbs {nurbs}, {mode:?}: {counts:?}"
            );
        }
    }
}

/// A block whose corner is a free-form wall (the natural cubic through a point off its middle), a
/// bore through that corner and the bore's rim on a narrow chamfer: as this lab case, every size
/// but the chamfer's fixed, the body turned about a skew axis by `deg`. No round at `size` 0.
const FREE_CORNER: &str = r#"
describe("free_corner_block", "A block with a free-form corner, a bore through it, the bore's rim rounded");
let bore = choice("bore", "round", ["round", "ellipse"]);
let cut_size = param("cut_size", 6.0, #{ min: 0.5, max: 20.0, unit: "mm" });
let size = param("size", 1.0, #{ min: 0.0, max: 5.0, unit: "mm" });
let deg = param("deg", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let up = [0.0, 0.0, 1.0];
let x = [1.0, 0.0, 0.0];
let outline = spline_sides([[15.0, 0.0], [50.0, 0.0], [50.0, 50.0], [0.0, 50.0], [0.0, 15.0]],
    [[], [], [], [], [[4.0, 5.2]]]);
let body = extruded(frame([0.0, 0.0, 0.0], up, x), outline, 31.0);
let angle = 24.094842552110705;
let c = (25.0 + 6.0 * sqrt(3.0)) / 4.0;
let lean = sin_deg(angle) / cos_deg(angle);
let q = c - 31.0 * lean * sqrt(10.0) / 4.0;
let keep = tapered(frame([0.0, 0.0, -1.0], up),
    polygon([[q, q], [q + 900.0, q - 300.0], [q + 900.0, q + 900.0], [q - 300.0, q + 900.0]]), 31.0, angle);
body = intersect(body, keep);
let on = [c, c, 30.0];
let nz = sqrt(10.0) * lean;
body = chamfer(body, [meeting(keep, on, [-1.0, -3.0, nz], on, [-3.0, -1.0, nz])], cut_size);
let low = frame([0.0, 0.0, -1.0], up, x);
let drill = if bore == "round" { cylinder(low, 9.0, 32.0) } else { extruded(low, ellipse([0.0, 0.0], [9.5, 8.5]), 32.0) };
body = subtract(body, drill);
if deg != 0.0 { body = turned(body, [3.0, -2.0, 5.0], [1.0, 2.0, 3.0], deg); }
if size > 0.0 { body = round(body, between(keep, drill), size); }
expect(body, #{ check: "clean" });
show(body);
"#;

/// PF9218: the end face that cuts the rim's round is a free-form wall, which is no cylinder to
/// recognise: it cuts as the net it is, upright and turned, the bore a cylinder or an ellipse.
/// What the round removes is the height under the body's top over the rolled ball, integrated in
/// plan inside the free-form wall, without a kernel.
#[test]
fn a_bore_rims_round_is_cut_by_a_free_form_end_wall() {
    for (bore, cut, deg, removed) in [
        ("round", 5.9, 0.0, 0.098_489),
        ("round", 6.1, 0.0, 0.098_489),
        ("round", 6.0, 37.0, 0.098_489),
        ("ellipse", 6.1, 0.0, 0.099_639),
        ("ellipse", 7.0, 37.0, 0.099_639),
    ] {
        for nurbs in ["off", "on"] {
            for mode in [Mode::Sample, Mode::Prove] {
                let made = |size: f64| {
                    let p: Point = [
                        ("bore", Value::Text(bore.to_string())),
                        ("cut_size", Value::Num(cut)),
                        ("size", Value::Num(size)),
                        ("deg", Value::Num(deg)),
                        ("nurbs", Value::Text(nurbs.to_string())),
                    ]
                    .into_iter()
                    .map(|(k, v)| (k.to_string(), v))
                    .collect();
                    run_mode_body(&load(FREE_CORNER, &p).unwrap_or_default(), mode)
                };
                let at = format!("{bore} bore, cut {cut}, turned {deg}, nurbs {nurbs}, {mode:?}");
                let (sharp, _) = made(0.0);
                let (m, body) = made(1.0);
                assert!(m.findings.is_empty(), "{at}: {:?}", m.findings);
                let got = sharp.volume.zip(m.volume).map(|((a, _), (b, _))| a - b);
                assert!(
                    got.is_some_and(|r| (r - removed).abs() < 5e-6),
                    "{at}: {got:?}, not {removed}"
                );
                let counts =
                    body.map(|b| (b.faces().count(), b.edges().count(), b.vertices().count()));
                assert_eq!(counts, Some((13, 33, 22)), "{at}");
            }
        }
    }
}
