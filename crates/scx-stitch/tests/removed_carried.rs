// Written for solidcorex. Apache-2.0.
//! The stitch, the gather and the sew carry their operands' removed features
//! (`Brep::removed`, PF2821): sheet 0's come with its draft, every other sheet's are copied
//! in with its faces, and a body sewn piece by piece answers for its own once. Each operand
//! carries one record of its own, told apart by its area.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Removal, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Want, gather, sew, stitch};
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `body` with a record of `area` noted, as an operation that left it out notes it.
fn noted(body: &Brep, area: f64) -> Brep {
    let mut d = body.edit();
    d.note_removed(Removed {
        how: Removal::Opened,
        area,
        bound: area * 1e-5,
        owed: None,
    });
    d.finish(&doc()).unwrap().0
}

fn areas(b: &Brep) -> Vec<f64> {
    b.removed().iter().map(|r| r.area).collect()
}

/// The unit block's top face, and the box without it, as two sheets: the lid carrying the
/// record of `lid`, the box the record of `open`.
fn lid_and_box(lid: f64, open: f64) -> (Brep, Brep) {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = block(&f, [1.0; 3].map(Length::from_mm), &doc())
        .unwrap()
        .body;
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => p.frame().origin().z == 1.0,
            _ => false,
        })
        .unwrap()
        .id();
    let rest: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != top)
        .collect();
    let lid_sheet = b.without_faces(&rest, &doc()).unwrap();
    let box_sheet = b.without_faces(&[top], &doc()).unwrap();
    (noted(&lid_sheet, lid), noted(&box_sheet, open))
}

#[test]
fn a_stitch_carries_every_sheet_s_records() {
    let (lid, open) = lid_and_box(1.0, 2.0);
    let done = run(|cx| stitch(&[&open, &lid], Want::Solid, cx))
        .unwrap()
        .done;
    assert!(done.body.regions().any(scx_brep::Region::is_solid));
    assert_eq!(areas(&done.body), [2.0, 1.0]);
    let done = run(|cx| stitch(&[&lid, &open], Want::Sheets, cx))
        .unwrap()
        .done;
    assert_eq!(areas(&done.body), [1.0, 2.0]);
}

#[test]
fn a_gather_and_a_sew_carry_the_records_once() {
    let (lid, open) = lid_and_box(1.0, 2.0);
    let gathered = run(|cx| gather(&[&open, &lid], cx)).unwrap();
    assert_eq!(areas(&gathered.body), [2.0, 1.0]);
    let sewn = run(|cx| sew(&gathered.body, Want::Solid, cx)).unwrap();
    assert!(sewn.done.body.regions().any(scx_brep::Region::is_solid));
    assert_eq!(sewn.pieces.len(), 2);
    assert_eq!(areas(&sewn.done.body), [2.0, 1.0]);
}
