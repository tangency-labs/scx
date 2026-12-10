// Written for solidcorex. Apache-2.0.
//! The fitted NURBS sheets of subdivision faces, as an application gives them to the stitch
//! (PF1773, PF1774): neighbouring sheets fit each shared edge as two curves of one net shape
//! (the same knots and weights, run either way), and the stitch sews them all.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::budget::Stop;
use scx_stitch::{Stitched, Want, stitch};

/// The sheets `<name>_00.txt` and on, `n` of them, read from `scx_record` text.
fn sheets(name: &str, n: usize) -> Vec<Brep> {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/subdivision");
    (0..n)
        .map(|i| {
            let text = std::fs::read_to_string(format!("{dir}/{name}_{i:02}.txt")).unwrap();
            scx_record::read_text(&text, &Document::default(), scx_record::Limits::DEFAULT).unwrap()
        })
        .collect()
}

fn run(sheets: &[Brep], want: Want) -> Stitched {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&common::refs(sheets), want, &mut cx).unwrap()
}

/// Each joined pair is two fits of one edge whose control points agree to rounding: its
/// reported gap is read off them, far below the 1e-9 a search would have been run to.
fn joined_tight(out: &Stitched) {
    for j in &out.report.joined {
        assert!(j.gap.mm() <= 1e-14, "{j:?}");
    }
}

/// Four sheets of an open subdivision face (2 x 2 segments, one control point raised), five
/// faces each, two of them three-sided with a pole. Every shared edge is sewn: 44 curve edges
/// (16 on the open boundary, each with one fin) and the 8 poles, each a collapsed edge of its
/// one face (scx writes a pole as a collapsed edge, 04 MK2; the pin's sheet from a surface
/// drops the pole side, so the pin's count of the same body is 44 edges in all).
#[test]
fn sculpted_subdivision_sheets_sew_every_shared_edge() {
    let out = run(&sheets("sculpted", 4), Want::Sheets);
    let b = &out.done.body;
    assert_eq!(b.faces().len(), 20);
    let collapsed = |e: &scx_brep::Edge<'_>| matches!(e.shape(), EdgeShape::Collapsed);
    assert_eq!(b.edges().filter(|e| collapsed(e)).count(), 8);
    assert_eq!(b.edges().filter(|e| !collapsed(e)).count(), 44);
    assert!(
        b.edges()
            .all(|e| e.fins().len() == 2 || e.fins().len() == 1)
    );
    let open = b
        .edges()
        .filter(|e| !collapsed(e) && e.fins().len() == 1)
        .count();
    assert_eq!(open, 16);
    assert_eq!(scx_stitch::open_edges(b).len(), 16);
    assert_eq!(out.report.joined.len(), 8);
    assert!(out.report.left.is_empty(), "{:?}", out.report.left);
    joined_tight(&out);
    // Before PF1773 each joined pair's gap was searched to 1e-9: 10 s for these 8 edges.
    assert!(out.done.report.work < 100_000, "{}", out.done.report.work);
}

/// The 16 sheets of a subdivision face thickened by 2 (sharp) close into one solid: 16
/// faces, 32 edges, every edge with two fins.
#[test]
fn thickened_subdivision_sheets_close_into_a_solid() {
    let out = run(&sheets("thickened", 16), Want::Closed);
    let b = &out.done.body;
    assert_eq!((b.faces().len(), b.edges().len()), (16, 32));
    assert!(b.edges().all(|e| e.fins().len() == 2));
    assert_eq!(out.report.joined.len(), 32);
    assert!(out.report.left.is_empty(), "{:?}", out.report.left);
    joined_tight(&out);
    // scx's volume on main before PF1773, unchanged (the sheets come from an application on
    // scx, so there is no pin run of them).
    common::assert_solid(b, 183.333_333_333_333_4);
    // Before PF1773 the 32 joins searched each gap to 1e-9: over a minute.
    assert!(out.done.report.work < 100_000, "{}", out.done.report.work);
}

/// The Forms caps SolidCraft stitches (PF2623, captured from its tests): 24 sheets of a
/// subdivision cap close into 24 faces, and 19 sheets of another (degree-6 trim edges beside
/// cubic ones, refined fits beside unrefined ones, and fits run backwards whose reflected
/// knots are one rounding step off) into 32. Every joined pair is two fits of one edge, read
/// off their Bezier segments: no gap is searched to 1e-9 (before PF2623 four pairs of the
/// first and sixteen of the second were, 25 s and 5 s on a test build).
#[test]
fn forms_cap_sheets_close_with_every_gap_read_off_the_points() {
    for (name, n, faces, joined, work) in [
        ("forms_regions", 24, 24, 48, 100_000),
        ("forms_cap", 19, 32, 36, 10_000),
    ] {
        let out = run(&sheets(name, n), Want::Closed);
        eprintln!("{name}: work {}", out.done.report.work);
        assert_eq!(out.done.body.faces().len(), faces, "{name}");
        assert_eq!(out.report.joined.len(), joined, "{name}");
        assert!(out.report.left.is_empty(), "{name}: {:?}", out.report.left);
        // read off the points: within rounding of the fits' own agreement, never a 1e-9
        // search's bracket
        for j in &out.report.joined {
            assert!(j.gap.mm() <= 1e-12, "{name}: {j:?}");
        }
        assert!(
            out.done.report.work < work,
            "{name}: {}",
            out.done.report.work
        );
    }
}
