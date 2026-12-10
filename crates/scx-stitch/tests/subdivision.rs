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
use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_num::budget::Budget;
use scx_num::budget::Stop;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Stitched, Want, stitch};
use scx_surface::Surface;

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

/// Where each of `face`'s uses starts and ends in uv, in the loop's order: a pcurve's ends in
/// the use's sense, a point twice.
fn uv_ends(face: scx_brep::Face<'_>) -> Vec<Vec<(bool, [Point2; 2])>> {
    let ends = |u: scx_brep::Use<'_>| match u.geom() {
        UseGeom::Point(p) => [*p, *p],
        UseGeom::Pcurve { curve, interval } => {
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            match u.sense() {
                Sense::Forward => [a, b],
                Sense::Reversed => [b, a],
            }
        }
    };
    let collapsed = |u: scx_brep::Use<'_>| matches!(u.edge().shape(), EdgeShape::Collapsed);
    face.loops()
        .map(|l| l.uses().map(|u| (collapsed(u), ends(u))).collect())
        .collect()
}

/// A Duffy triangle on the side `B C` of the point `apex`: a net quadratic across (`u`) and
/// linear along (`v`), its side `u = 0` collapsed to `apex`, bulged by `lift` between; as a
/// sheet, the pole a collapsed edge used along that side (SolidCraft's `pole_triangle`, a
/// singular subdivision corner recharted).
fn duffy(apex: [f64; 3], lift: f64, flip: bool) -> Brep {
    let (mut b, mut c) = ([0.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
    if flip {
        (b, c) = (c, b);
    }
    let mid = |p: [f64; 3]| [0.5 * apex[0], p[1], lift];
    let points = vec![apex, apex, mid(b), mid(c), b, c];
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
    let on = Surface::Nurbs(Arc::new(n.clone()));
    let loops = box_loops(&n.domain()).unwrap();
    iso_sheet(
        &on,
        &n,
        loops,
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

/// The sewn sheets keep each pole's line (PF2699): two Duffy triangles on one side, sewn
/// there, each with its pole a collapsed edge used along the net's collapsed side, from
/// where its loop meets the pole to where it leaves, so each loop closes in uv. The stitch
/// wrote a pole again as a point, as it writes a periodic net's only where it can choose the
/// turn; with no period the loop then jumped along the pole, and the display mesh took the
/// jump for a side of the face with both ends at the pole's vertex: one of its triangles had
/// the vertex twice, and its chord was another's too (SolidCraft's extruded Form,
/// `live_extrusion_feedback_*`).
#[test]
fn sewn_poles_keep_their_lines() {
    let sheets = [
        duffy([-1.0, 1.0, 0.0], 0.3, false),
        duffy([1.0, 1.0, 0.0], 0.3, true),
    ];
    let out = run(&sheets, Want::Sheets);
    assert_eq!(out.report.joined.len(), 1);
    let mut poles = 0;
    for face in out.done.body.faces() {
        for lp in uv_ends(face) {
            for (k, &(collapsed, [start, end])) in lp.iter().enumerate() {
                let (_, [next, _]) = lp[(k + 1) % lp.len()];
                assert!(end.distance(next) <= 1e-12, "{end:?} {next:?}");
                if collapsed {
                    poles += 1;
                    assert_eq!(start.x, 0.0);
                    assert_eq!(end.x, 0.0);
                    assert_eq!((start.y - end.y).abs(), 1.0);
                }
            }
        }
    }
    assert_eq!(poles, 2);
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
