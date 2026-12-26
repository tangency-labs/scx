// Written for solidcorex. Apache-2.0.
//! The offset operations carry the body's removed features (`Brep::removed`, PF2821): the
//! offset of faces, the shell, the thickened sheet and the faces copied out as sheets each
//! answer for the record the body carries, once.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Removal, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, offset_faces, offset_sheets, shell, thicken};
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

const NOTED: Removed = Removed {
    how: Removal::Opened,
    area: 4.0,
    bound: 4e-5,
    owed: None,
};

/// The block [0, 2]^3 carrying [`NOTED`], and its top face.
fn noted_block() -> (Brep, FaceId) {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = block(&f, [2.0; 3].map(mm), &doc()).unwrap().body;
    let mut d = b.edit();
    d.note_removed(NOTED);
    let b = d.finish(&doc()).unwrap().0;
    let top = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 2.0))
        .unwrap()
        .id();
    (b, top)
}

#[test]
fn an_offset_a_shell_and_sheets_carry_the_body_s_records() {
    let (b, top) = noted_block();
    let done = run(|cx| offset_faces(&b, &[(top, mm(0.5))], Join::Extend, cx)).unwrap();
    assert_eq!(done.body.removed(), [NOTED], "offset_faces");
    let done = run(|cx| shell(&b, &[top], mm(-0.25), Join::Extend, cx)).unwrap();
    assert_eq!(done.body.removed(), [NOTED], "shell");
    let faces: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(0.5))).collect();
    let made = run(|cx| offset_sheets(&b, &faces, 1e-6, cx)).unwrap();
    assert_eq!(made.done.body.removed(), [NOTED], "offset_sheets");
    let rest: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != top)
        .collect();
    let lid = b.without_faces(&rest, &doc()).unwrap();
    let done = run(|cx| thicken(&lid, Thicken::Out(mm(0.5)), Join::Extend, cx)).unwrap();
    assert_eq!(done.body.removed(), [NOTED], "thicken");
}
