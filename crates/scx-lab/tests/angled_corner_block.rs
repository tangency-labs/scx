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
