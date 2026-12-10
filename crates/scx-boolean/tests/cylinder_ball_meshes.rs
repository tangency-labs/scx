// Written for solidcorex. Apache-2.0.
//! PF2317: the union of a cylinder and a ball whose end cap passes through the ball's centre,
//! so the cap's circle on the ball runs through its pole, meshes at every chord: a side from
//! near the pole to the seam bows toward the pole on the ball, and is cut.

#![allow(clippy::unwrap_used, missing_docs)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_plan, face_index};
use scx_testkit::bodies::made::{cylinder, sphere};

#[test]
fn a_ball_cut_through_its_pole_by_a_cap_meshes_at_every_chord() {
    let doc = Document::default();
    let axis = Frame::new(Point3::new(15.0, 12.5, 27.5), Vec3::X, Vec3::Y).unwrap();
    let rod = cylinder(&axis, Length::from_mm(13.75), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let centre = Frame::new(Point3::new(20.0, 25.0, 20.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&centre, Length::from_mm(13.75), &doc).unwrap().body;
    let mut p = PlainCx::new();
    let out = boolean(&rod, &ball, BooleanOp::Union, &mut p.cx(&doc))
        .unwrap()
        .body;
    let size = out.bounding_box().unwrap().size().length();
    // A display's chord for the body (a hundredth of its size), and coarser and finer.
    for chord in [0.01 * size, 0.05, 0.3, 1.0, 2.5, 5.0] {
        let spec = MeshTolerance { chord, angle: None }
            .spec(size, out.resolution())
            .unwrap();
        let (plan, _) = display_plan(
            &out,
            &spec,
            scx_num::cert::Proofs::Prove,
            &mut Budget::new(1 << 32),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            plan.unmeshed.is_empty(),
            "chord {chord}: {:?}",
            plan.unmeshed
        );
        let slots = out
            .faces()
            .map(|f| face_index(f.id()).index() + 1)
            .max()
            .unwrap();
        let with = plan
            .faces_with_triangles(slots)
            .iter()
            .filter(|&&b| b)
            .count();
        assert_eq!(with, out.faces().count(), "chord {chord}");
    }
}
