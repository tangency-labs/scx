// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's `sewn_along_whole_edges_tells_a_partial_seam`
//! (`crates/kernel-solidcore/src/surfaces.rs` at 3ca17ff6e4, #24347), restated on the stitch's
//! report: two faces of a 10 mm block sewn along a whole edge are joined there with no cut;
//! the top of a block 6 wide (x from 2 to 8) sewn to the wide block's front leaves the rest of
//! the front's top edge free, cut where the narrow top ends (x = 2 and x = 8), and the
//! overlap joined. (SolidCraft's `sewn_along_whole_edges` reads the same from the sewn body;
//! the report says it directly.)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

mod common;

use common::explode;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Stitched, Want, stitch};
use scx_testkit::bodies::made::block;

fn boxed(x0: f64, x1: f64) -> Brep {
    let at = Frame::new(Point3::new(x0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    block(&at, [mm(x1 - x0), mm(10.0), mm(10.0)], &Document::default())
        .unwrap()
        .body
}

/// The face of `b` through `p` (the only one whose box holds it), as a sheet of its own.
fn face(b: &Brep, p: Point3) -> Brep {
    let i: Vec<usize> = b
        .faces()
        .enumerate()
        .filter(|(_, f)| f.bounding_box().unwrap().contains_point(p, 1e-9))
        .map(|(i, _)| i)
        .collect();
    assert_eq!(i.len(), 1, "{p:?}");
    explode(b, |_| false).swap_remove(i[0])
}

fn sew(a: &Brep, b: &Brep) -> Stitched {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&[a, b], Want::Sheets, &mut cx).unwrap()
}

#[test]
fn sewn_along_a_whole_edge_or_part_of_one() {
    let (wide, narrow) = (boxed(0.0, 10.0), boxed(2.0, 8.0));
    let front = face(&wide, Point3::new(5.0, 0.0, 5.0));
    let whole = sew(&face(&wide, Point3::new(5.0, 5.0, 10.0)), &front);
    assert_eq!(whole.report.joined.len(), 1, "{:?}", whole.report);
    assert!(whole.report.split.is_empty(), "{:?}", whole.report);
    let body = &whole.done.body;
    let e = body.edge(whole.report.joined[0].edge).unwrap();
    assert_eq!(e.fins().len(), 2);
    let mut xs = e.ends().map(|v| body.vertex(v).unwrap().point().x);
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs, [0.0, 10.0]);

    let part = sew(&face(&narrow, Point3::new(5.0, 5.0, 10.0)), &front);
    assert_eq!(part.report.joined.len(), 1, "{:?}", part.report);
    let body = &part.done.body;
    let mut cuts: Vec<f64> = part
        .report
        .split
        .iter()
        .map(|s| body.vertex(s.vertex).unwrap().point().x)
        .collect();
    cuts.sort_by(f64::total_cmp);
    assert_eq!(cuts, [2.0, 8.0], "{:?}", part.report);
    let e = body.edge(part.report.joined[0].edge).unwrap();
    let mut xs = e.ends().map(|v| body.vertex(v).unwrap().point().x);
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs, [2.0, 8.0]);
    let free = body.edges().filter(|e| e.fins().len() == 1).count();
    assert_eq!(
        free,
        3 + 3 + 2,
        "the narrow top's 3 and the front's 3 sides and 2 pieces"
    );
}
