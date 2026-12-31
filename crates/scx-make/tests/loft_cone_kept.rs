// Written for solidcorex. Apache-2.0.
//! A loft between two coaxial circles cut by a cylinder keeps its wall as a cone (row
//! `PF4669`, SolidCraft's `loft_intersect_that_trims_one_edge_changes_the_body`).
//!
//! The loft of the circle of radius 45 at `z = -1` and that of radius 33 at `z = 11` is a
//! rational net of degree 1 across its two rows: a cone of radius `44 - z`. The pin's
//! Boolean copies each face it keeps through `CopyAndAddAnalytics`, which reads that net as
//! its cone, so the intersection with the upright cylinder of radius 35 from `z = 0` to 10
//! has a cylinder, a cone and two planes.
//!
//! **Truth.** The cone meets the cylinder at `z = 9`: below, the cylinder of radius 35 over a
//! height of 9; above, the frustum from radius 35 to 34 over a height of 1. The volume is
//! `pi (35^2 9 + (35^2 + 35 34 + 34^2) / 3)` = 38 375.6...

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

fn frame(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn kinds(body: &Brep) -> [usize; 4] {
    let mut n = [0; 4];
    for f in body.faces() {
        let i = match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(_) => 1,
            Surface::Cone(_) => 2,
            _ => 3,
        };
        n[i] += 1;
    }
    n
}

#[test]
fn a_loft_cut_by_a_cylinder_keeps_its_wall_as_a_cone() {
    let doc = Document::default();
    let section = |z: f64, r: f64| {
        Section::new(
            frame(z),
            vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        )
    };
    let lofted = loft(
        &[section(-1.0, 45.0), section(11.0, 33.0)],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let drum = scx_make::cylinder(
        &frame(0.0),
        Length::from_mm(35.0),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let got = boolean(
        &lofted,
        &drum,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // Planes, cylinders, cones, others.
    assert_eq!(kinds(&got), [2, 1, 1, 0]);
    let v = scx_mass::volume(
        &got,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = std::f64::consts::PI
        * (35.0 * 35.0 * 9.0 + (35.0 * 35.0 + 35.0 * 34.0 + 34.0 * 34.0) / 3.0);
    assert!((v - want).abs() <= 1e-8 * want, "{v} against {want}");
    scx_check::contract(
        &got,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Refused,
    )
    .unwrap();
}
