// Written for solidcorex. Apache-2.0.
//! Two frusta of one cone stacked (PF2605): the cone `rho = 14 - z / 5`, from z -2 to 0 and
//! from 0 to 1, each written from its own frame, so their half angles are 9e-16 apart. Their
//! union is one frustum, either way round: one cone face, and the closed-form volume.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frustum about z from `z0` up `h`, radii `r0` to `r1`.
fn frustum(z0: f64, r0: f64, r1: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    made::cone(&frame, [mm(r0), mm(r1)], mm(h), &Document::default())
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn two_stacked_frusta_of_one_cone_unite_into_one_cone_face_either_way_round() {
    let (low, high) = (
        frustum(-2.0, 14.4, 14.0, 2.0),
        frustum(0.0, 14.0, 13.8, 1.0),
    );
    let pi = std::f64::consts::PI;
    let want = pi / 3.0 * (14.4 * 14.4 + 14.4 * 13.8 + 13.8 * 13.8) * 3.0;
    for (a, b, name) in [(&low, &high, "long first"), (&high, &low, "short first")] {
        let body = with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        let cones = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
            .count();
        assert_eq!(cones, 1, "{name}: one cone face");
        assert_eq!(body.faces().count(), 3, "{name}: the wall and two caps");
        assert!((volume(&body) - want).abs() < 1e-9 * want, "{name}");
    }
}
