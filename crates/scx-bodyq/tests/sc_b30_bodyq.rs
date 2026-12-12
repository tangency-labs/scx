// Written for solidcorex. Apache-2.0.
//! SolidCraft's `face_normal_at_answers_through_solidcore`
//! (`crates/kernel-solidcore/src/body_lump_tests.rs`, PF3018 batch B30), restated on
//! [`face_normal_at`]: of a 20 mm cube's six faces only the one at x = +10 has a normal at a
//! point inside it, along +X out of the material; past the cube no face has one. SolidCraft's
//! wrapper answers "no normal" for a face index past the faces and a point that is no number;
//! scx refuses both by cause.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{BodyqError, BodyqRefusal, face_normal_at};
use scx_brep::{Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

#[test]
fn face_normal_at_answers_on_one_face_only() {
    let at = Frame::new(
        Point3::new(-10.0, -10.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = block(&at, [Length::from_mm(20.0); 3], &Document::default())
        .unwrap()
        .body;
    let normal =
        |f: FaceId, p: Point3| face_normal_at(&body, f, p, &mut Budget::unlimited(), &Stop::new());
    let on = Point3::new(10.0, 3.0, -4.0);
    let normals: Vec<Vec3> = body
        .faces()
        .filter_map(|f| normal(f.id(), on).unwrap())
        .collect();
    assert_eq!(normals.len(), 1, "{normals:?}");
    assert!(
        (normals[0] - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12,
        "{normals:?}"
    );
    let off = Point3::new(11.0, 3.0, -4.0);
    assert!(body.faces().all(|f| normal(f.id(), off).unwrap().is_none()));
    let first = body.faces().next().unwrap().id();
    assert_eq!(
        normal(first, Point3::new(f64::NAN, 0.0, 0.0)),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    // a face id the cube does not hold
    let past = FaceId::from_raw(99);
    assert!(matches!(
        normal(past, on),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}
