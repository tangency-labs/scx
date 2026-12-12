// Written for solidcorex. Apache-2.0.
//! SolidCraft's
//! `guided_display_refuses_unqualified_chart_routes_without_changing_the_ordinary_plan_or_record`
//! (`crates/kernel-solidcore/src/display_plan_tests.rs`, PF3018 batch B31), restated on
//! [`mesh_with_guides`]: a guide on a face of the box (0, 0, 0)-(2, 3, 4) is refused by name, a
//! plane not being a spline chart, and the box's ordinary display mesh is the same before and
//! after. (The body is borrowed, so the record cannot change. The second half, SolidCraft's
//! own periodic-trim spline fixture, has no scx counterpart to restate: scx-tess's
//! `guided.rs` tests refuse a chart that is not a whole-domain rectangle.)

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_tess::{
    ChartFault, DisplayGuide, DisplayGuidePoint, TessError, TessSpec, TessUnsupported, face_index,
    mesh_with_guides, plan,
};
use scx_testkit::bodies::made::block;

#[test]
fn a_guide_on_a_plane_is_refused_and_the_plain_mesh_is_unchanged() {
    let mm = Length::from_mm;
    let body = block(
        &Frame::WORLD,
        [mm(2.0), mm(3.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let spec = TessSpec::new(mm(0.01), Resolution::DEFAULT).unwrap();
    let mesh = || plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let before = mesh();
    let face = body.faces().next().unwrap().id();
    let guides = [DisplayGuide {
        face: face_index(face),
        points: vec![
            DisplayGuidePoint::Surface(Point2::new(0.25, 0.25)),
            DisplayGuidePoint::Surface(Point2::new(0.75, 0.75)),
        ],
    }];
    let r = mesh_with_guides(
        &body,
        &spec,
        &guides,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(
            r,
            Err(TessError::Unsupported(TessUnsupported::GuidedChart {
                fault: ChartFault::NotSpline,
                ..
            }))
        ),
        "{r:?}"
    );
    assert_eq!(mesh(), before);
}
