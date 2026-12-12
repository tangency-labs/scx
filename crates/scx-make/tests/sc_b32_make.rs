// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft tests restated over scx's makers and the section blend's
//! frames, with no app document:
//!
//! - `extrude_sheet_refuses_bad_input` (`crates/kernel-solidcore/src/surfaces.rs` at
//!   3ca17ff6e4): what `extrude_sheet.rs` does not already refuse, a height and a profile point
//!   that are no number;
//! - `a_torus_and_a_cone_are_their_analytic_surfaces` (`crates/exchange/tests/contract.rs`):
//!   the torus and cone makers' faces are their analytic surfaces, held to closed forms;
//! - `frames_read_a_plane_and_a_cylinder_wall` (`crates/kernel-solidcore/src/bridge_tests.rs`):
//!   [`section_frames`] on a box's top rim and a cylinder's rim. (SolidCraft's picking of the
//!   chain by points is the app's.)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_make::{
    MakeError, Refusal, SheetBlendError, SheetBlendRefusal, Span, cone, extrude_sheet,
    section_frames, torus,
};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `extrude_sheet_refuses_bad_input`, the cases `extrude_sheet.rs` leaves: a span to a height
/// that is no number is refused as a span, and a profile with a point that is no number is
/// refused before it is one. (No profile, an empty one and one with a gap are the
/// polycurve's refusals, held there; a span of no height is held there too.)
#[test]
fn extrude_sheet_refuses_a_height_or_a_point_that_is_no_number() {
    let doc = Document::default();
    let plain = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let line = Polycurve::new(
        vec![Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0))],
        doc.resolution(),
    )
    .unwrap();
    assert!(matches!(
        extrude_sheet(
            &line,
            &plain,
            Span::new(mm(0.0), mm(f64::NAN)),
            &mut PlainCx::new().cx(&doc)
        ),
        Err(MakeError::Refused(Refusal::Span { .. }))
    ));
    let nan = Polycurve::new(
        vec![Segment::line(
            Point2::new(0.0, f64::NAN),
            Point2::new(1.0, 0.0),
        )],
        doc.resolution(),
    );
    assert!(nan.is_err(), "{nan:?}");
}

/// `a_torus_and_a_cone_are_their_analytic_surfaces`: the torus of 20 and 5 about the origin
/// is one face on the torus of those radii there; the cone from radius 10 to 5 over 10 is one
/// cone and two planes, the cone narrowing 5 over 10, so its apex is 20 up the axis and its
/// half-angle `atan 0.5` in size.
#[test]
fn a_torus_and_a_cone_are_their_analytic_surfaces() {
    let doc = Document::default();
    let ring = torus(
        &Frame::WORLD,
        mm(20.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert!(ring.faces().count() > 0);
    for f in ring.faces() {
        let Surface::Torus(t) = &f.record().surface else {
            panic!("{:?}", f.record().surface)
        };
        assert!((t.major().mm() - 20.0).abs() < 1e-9 && (t.minor().mm() - 5.0).abs() < 1e-9);
        assert!(t.frame().origin().distance(Point3::ORIGIN) < 1e-9);
    }

    let tip = cone(
        &Frame::WORLD,
        [mm(10.0), mm(5.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut cones = Vec::new();
    let mut planes = 0;
    for f in tip.faces() {
        match &f.record().surface {
            Surface::Cone(c) => cones.push(*c),
            Surface::Plane(_) => planes += 1,
            other => panic!("{other:?}"),
        }
    }
    assert_eq!((cones.len(), planes, tip.faces().count()), (1, 2, 3));
    let c = cones[0];
    let k = c.half_angle().tan();
    let apex = c.frame().origin() + Vec3::from(c.frame().z()) * (-c.radius().mm() / k);
    assert!(
        apex.distance(Point3::new(0.0, 0.0, 20.0)) < 1e-6,
        "{apex:?}"
    );
    assert!(
        (c.half_angle().abs() - 0.5f64.atan()).abs() < 1e-9,
        "{}",
        c.half_angle()
    );
}

/// The edges of the plane face of `b` whose box holds `p` (the only one), in its loop's order.
fn rim(b: &Brep, p: Point3) -> Vec<EdgeId> {
    let faces: Vec<_> = b
        .faces()
        .filter(|f| {
            matches!(f.record().surface, Surface::Plane(_))
                && f.bounding_box().unwrap().contains_point(p, 1e-9)
        })
        .collect();
    assert_eq!(faces.len(), 1, "{p:?}");
    faces[0].record().loops[0]
        .uses
        .iter()
        .map(|u| u.edge)
        .collect()
}

/// `frames_read_a_plane_and_a_cylinder_wall`: a 40 x 30 x 20 box's top rim leaving along +x
/// reads the top, a plane: nine stations at z = 20, each leaving along +x with no bend. A
/// cylinder's rim leaving along its axis reads the wall: straight along the axis. Leaving
/// along the top's own normal, no face bounding the whole rim keeps any of the direction.
#[test]
fn frames_read_a_plane_and_a_cylinder_wall() {
    let doc = Document::default();
    let corner = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = block(&corner, [mm(40.0), mm(30.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let top = rim(&b, Point3::new(20.0, 15.0, 20.0));
    assert_eq!(top.len(), 4);
    let f = section_frames(&b, &top, Vec3::X, 9, 0.5).unwrap();
    assert_eq!(f.len(), 9);
    for s in &f {
        assert!((s.p.z - 20.0).abs() < 1e-9, "{s:?}");
        let l = s.leave * (1.0 / s.leave.length());
        assert!(l.cross(Vec3::X).length() < 1e-9 && l.x > 0.0, "{s:?}");
        assert!(
            s.bend.length() < 1e-6 && s.bend_change.length() < 1e-6,
            "{s:?}"
        );
    }
    assert_eq!(
        section_frames(&b, &top, Vec3::Z, 9, 0.5),
        Err(SheetBlendError::Refused(SheetBlendRefusal::NoSupport))
    );

    let c = cylinder(&Frame::WORLD, mm(10.0), mm(30.0), &doc)
        .unwrap()
        .body;
    let ring = rim(&c, Point3::new(0.0, 0.0, 30.0));
    let f = section_frames(&c, &ring, Vec3::Z, 5, 0.5).unwrap();
    assert_eq!(f.len(), 5);
    for s in &f {
        assert!((s.p.z - 30.0).abs() < 1e-9, "{s:?}");
        assert!(
            s.bend.length() < 1e-6,
            "the axis direction is straight: {s:?}"
        );
    }
}
