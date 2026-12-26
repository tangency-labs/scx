// Written for solidcorex. Apache-2.0.
//! A ball and a copy of it turned by a hair about an axis through the ball's upper pole.
//!
//! The ball has radius 1, its centre at the origin and its poles along z. The copy is turned by
//! 1e-5 about a unit axis through (0, 0, 1), so the two share the upper pole. Their centres stand
//! 6.6e-6 apart, less than the resolution of 1e-5, so at every point the two surfaces are one
//! within it: the two share the whole ball, and nothing is left of the one less the other.
#![allow(
    clippy::disallowed_methods, // the turn; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn ball(at: &Frame) -> Brep {
    made::sphere(at, Length::from_mm(1.0), &Document::default())
        .unwrap()
        .body
}

/// `v` turned by `a` about the unit axis `k` (Rodrigues' formula).
fn turned(v: Vec3, k: Vec3, a: f64) -> Vec3 {
    let (s, c) = a.sin_cos();
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

/// The copy's lower pole stands 1.3e-5 beside the ball's, which is an eighth of a turn round it
/// from the copy's seam and 1.1e-5 off that seam. On the copy the ball's seam ends there and a
/// piece of the copy's own seam, 9.9e-6 long, runs on into the pole. The ball's seam is written on
/// the copy as a meridian, whose end meets that piece; fitted, it would end an eighth of a turn
/// from it, and the loop would be open in uv (`pcurve_pole_needs_edge`).
///
/// The union is not asked: it is refused, as that piece is shorter than the resolution.
#[test]
fn a_ball_combines_with_a_copy_turned_about_its_pole_whose_seam_passes_beside_the_other_pole() {
    let a: f64 = 1e-5;
    let z = 0.75;
    let (r, p) = (f64::sqrt(1.0 - z * z), 2.399_963_229_728_653_f64);
    let k = Vec3::new(r * p.cos(), r * p.sin(), z);
    // The upper pole stays; the centre is a radius below it along the turned axis.
    let centre = Point3::ORIGIN + (Vec3::Z - turned(Vec3::Z, k, a));
    let copy = ball(&Frame::new(centre, turned(Vec3::Z, k, a), turned(Vec3::X, k, a)).unwrap());
    let first = ball(&Frame::WORLD);

    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);

    let shared = boolean(&first, &copy, BooleanOp::Intersect, &mut cx).unwrap();
    let solids = shared.body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1);
    let volume = scx_mass::volume(
        &shared.body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((volume - 4.0 * PI / 3.0).abs() < 1e-9, "{volume}");
    let found = check(&shared.body, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);

    let left = boolean(&first, &copy, BooleanOp::Subtract, &mut cx).unwrap();
    assert_eq!(left.body.regions().filter(|r| r.is_solid()).count(), 0);
    let found = check(&left.body, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
}

/// The same turn about the axis at 4 rad: the shared ball had one trim the full check found at
/// fault, its volume right, before the circles beside a pole were held to their loops.
#[test]
fn a_ball_and_a_copy_turned_about_another_axis_share_a_ball_that_checks_clean() {
    let a: f64 = 1e-5;
    let z = 0.75;
    let (r, p) = (f64::sqrt(1.0 - z * z), 4.0_f64);
    let k = Vec3::new(r * p.cos(), r * p.sin(), z);
    let centre = Point3::ORIGIN + (Vec3::Z - turned(Vec3::Z, k, a));
    let copy = ball(&Frame::new(centre, turned(Vec3::Z, k, a), turned(Vec3::X, k, a)).unwrap());

    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let shared = boolean(&ball(&Frame::WORLD), &copy, BooleanOp::Intersect, &mut cx).unwrap();
    let volume = scx_mass::volume(
        &shared.body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((volume - 4.0 * PI / 3.0).abs() < 1e-9, "{volume}");
    let found = check(&shared.body, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
}
