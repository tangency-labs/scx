// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_band_is_whole_only_with_rims_and_seams`
//! (`crates/feature-shaft-spline/src/tests/round_face.rs`, PF3018 batch B30), its part on a
//! real body: a shaft of radius 10 and length 30 is a whole band on its seat, and a hole of
//! radius 2 across it at half its length opens in the round face, whose edges then include the
//! hole's rim: a curve along the face that is no rim across the axis and no seam along it, so
//! the band is broken. SolidCraft's other cases (a rim or seam known only by sample points, a
//! helix's points, an edge known by nothing, another radius or axis) read its own band
//! records; scx-bodyq's `round_face.rs` holds `whole_band` on bodies with another radius or
//! axis, and with a rim it can neither prove nor refute.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{Band, Inward, Near, SeatFrame, whole_band};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

#[test]
fn a_hole_across_a_shaft_breaks_its_band() {
    let doc = Document::default();
    let shaft = cylinder(
        &Frame::WORLD,
        Length::from_mm(10.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    let seat = SeatFrame {
        plane: Frame::WORLD,
        inward: Inward::Along,
        room: 30.0,
        at: Point3::new(10.0, 0.0, 15.0),
    };
    let near = Near::of(
        doc.resolution(),
        Accuracy::ZERO,
        Accuracy::ZERO,
        Length::from_mm(50.0),
    )
    .unwrap();
    assert_eq!(whole_band(&shaft, &seat, 10.0, &near), Ok(Band::Whole));
    let across = Frame::new(
        Point3::new(-15.0, 0.0, 15.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let pin = cylinder(&across, Length::from_mm(2.0), Length::from_mm(30.0), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (
        Settings::new(),
        Scratch::new(),
        scx_num::budget::Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&shaft, &pin, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let band = whole_band(&holed, &seat, 10.0, &near).unwrap();
    assert!(matches!(band, Band::Broken { .. }), "{band:?}");
}
