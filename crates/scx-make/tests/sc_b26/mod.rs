// Written for solidcorex. Apache-2.0.
//! SolidCraft's measure and mass kernel tests of PF3018 batch B26, restated over scx's makers,
//! Boolean, stitch and measure with no app session. Each file's doc comment names the
//! SolidCraft tests (`crates/kernel-solidcore/src/...`) it restates. This module holds their
//! shared helpers.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::disallowed_methods,
    clippy::redundant_closure,
    clippy::redundant_closure_for_method_calls,
    clippy::clone_on_copy,
    clippy::unnecessary_cast
)]

pub mod measure;
pub mod prism;
pub mod sphere;
pub mod stitching;
pub mod sweeps;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, block, cylinder, extrude};
use scx_mass::{Mass, MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A frame at `o` with its z axis along `z` and its x axis along `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The world frame moved to `o`.
pub fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

pub fn res() -> scx_num::units::Resolution {
    Document::default().resolution()
}

/// The axis-aligned box from `lo` to `hi`.
pub fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    with_cx(|cx| block(&at(lo), size, cx)).unwrap().body
}

/// The cylinder of radius `r` and height `h` on the axis through `base` along `axis`.
pub fn cyl(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x = if axis[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    with_cx(|cx| cylinder(&frame(base, axis, x), mm(r), mm(h), cx))
        .unwrap()
        .body
}

pub fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean_of(a, b, BooleanOp::Subtract)
}

pub fn polygon(c: &[[f64; 2]]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

pub fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

/// The prism of `r` on `at` from height `from` to `to`.
pub fn prism(r: &Region, at: &Frame, from: f64, to: f64) -> Brep {
    with_cx(|cx| extrude(r, at, Span::new(mm(from), mm(to)), cx))
        .unwrap()
        .body
}

pub fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

/// The mass of `b` to a relative 1e-12, about the origin.
pub fn mass(b: &Brep) -> Mass {
    scx_mass::mass(
        b,
        &MassSpec::new(acc()).with_about(Point3::ORIGIN),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

pub fn volume(b: &Brep) -> f64 {
    mass(b).volume
}

/// The area of the one face `f` of `b`.
pub fn face_area(b: &Brep, f: scx_brep::Face<'_>) -> f64 {
    let _ = b;
    scx_mass::face_area(
        f,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

pub fn near(what: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// The Full check of `b` is clean and it is a solid.
pub fn sound(what: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The Full check of `b` is clean (a sheet or a solid).
pub fn clean(what: &str, b: &Brep) -> Class {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean(), "{what}: {r:?}");
    r.class
}
