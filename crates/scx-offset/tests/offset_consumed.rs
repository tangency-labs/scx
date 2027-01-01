// Written for solidcorex. Apache-2.0.
//! An inward shell of a body with a protrusion thinner than twice the wall beyond a shoulder
//! (the pin's `consumed` regularized inner source, research 88 "offset port slice 12 as
//! built"): a flange with a rounded end, its round collapsing in the wall's offset, is left
//! solid and the rest hollowed. Each result is checked against its closed-form volume.
//! Before, refused `WallTooThin`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&frame, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A block 40 x 30 x 10 with a flange 20 x 30 x 2 on its foot along x, the flange's end a
/// half-round of radius 1, and its volume.
fn flanged() -> (Brep, f64) {
    let doc = Document::default();
    let flange = union(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &block([40.0, 0.0, 0.0], [20.0, 30.0, 2.0]),
    );
    let end = scx_make::cylinder(
        &Frame::new(Point3::new(60.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap(),
        mm(1.0),
        mm(30.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = union(&flange, &end);
    let v = 40.0 * 30.0 * 10.0 + 20.0 * 30.0 * 2.0 + PI * 15.0;
    assert!((vol(&b) - v).abs() < 1e-9 * v);
    (b, v)
}

/// The face of `b` on the plane z = 10, the block's top.
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 10.0).abs() < 1e-9
                && p.frame().z().as_vec().z.abs() > 0.5)
        })
        .unwrap()
        .id()
}

/// The flange shelled open at the top by a wall of `t`: the flange (2 thick) is within the
/// wall, so the cavity is the block's alone, `(40 - 2t)(30 - 2t)(10 - t)`.
fn shelled_consumed(t: f64) {
    let (b, v) = flanged();
    let done = with_cx(|cx| shell(&b, &[top(&b)], mm(-t), Join::Extend, cx)).unwrap();
    let want = v - (40.0 - 2.0 * t) * (30.0 - 2.0 * t) * (10.0 - t);
    let got = vol(&done.body);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn a_flange_with_a_rounded_end_the_wall_consumes_is_left_solid() {
    shelled_consumed(1.5);
}

#[test]
fn a_flange_just_thinner_than_twice_the_wall_is_left_solid() {
    shelled_consumed(1.2);
}

/// The same shell on every budget up to the least it is built on: short of that it says so, and never that the
/// wall is too thin.
#[test]
fn a_consumed_flange_short_of_budget_says_so() {
    let (b, v) = flanged();
    let (doc, t, mut limit) = (Document::default(), 1.5, 0);
    let body = loop {
        let mut short = PlainCx::with_budget(limit);
        match shell(&b, &[top(&b)], mm(-t), Join::Extend, &mut short.cx(&doc)) {
            Ok(done) => break done.body,
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
        limit += 1;
        assert!(limit < 2_000);
    };
    assert!(limit > 50, "{limit}");
    let want = v - (40.0 - 2.0 * t) * (30.0 - 2.0 * t) * (10.0 - t);
    let got = vol(&body);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
}

/// A wall the flange holds (2 > 2t, the round's radius 1 > t) hollows the flange too, by
/// the route it took before: the cavity runs on through it to `1 - t` of the round.
#[test]
fn a_flange_thicker_than_twice_the_wall_is_hollowed() {
    let (b, v) = flanged();
    let t = 0.8;
    let done = with_cx(|cx| shell(&b, &[top(&b)], mm(-t), Join::Extend, cx)).unwrap();
    let w = 30.0 - 2.0 * t;
    let cavity = (40.0 - 2.0 * t) * w * (10.0 - t)
        + (20.0 + t) * w * (2.0 - 2.0 * t)
        + PI * (1.0 - t) * (1.0 - t) * w / 2.0;
    let want = v - cavity;
    let got = vol(&done.body);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
    assert_eq!(class(&done.body), Class::Solid);
}
