// Written for solidcorex. Apache-2.0.
//! A local operation carries the body's removed features (`Brep::removed`, PF2821): a face
//! moved edits the body's own draft, so the result answers for the record the body carries,
//! once.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{Motion, move_faces};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

const NOTED: Removed = Removed {
    how: scx_brep::op::Removal::Collapsed,
    area: 2.0,
    bound: 3e-6,
    owed: None,
};

#[test]
fn a_moved_face_carries_the_body_s_records() {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = scx_make::block(&f, [2.0; 3].map(Length::from_mm), &mut cx)
        .unwrap()
        .body;
    let mut d = b.edit();
    d.note_removed(NOTED);
    let b: Brep = d.finish(&doc).unwrap().0;
    let top: FaceId = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 2.0))
        .unwrap()
        .id();
    let up = Motion::Translate(Vec3::new(0.0, 0.0, 0.5));
    let done = move_faces(&b, &[top], up, &mut cx).unwrap();
    assert_eq!(done.body.removed(), [NOTED]);
}
