// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel tests of PF3018 batch B31 that make bodies, restated over scx's
//! makers, `Draft::transform`, `classify_point` and the curve datums with no app session. Each
//! file's doc comment names the SolidCraft tests (`crates/kernel-solidcore/src/...`) it
//! restates; every figure is held to a closed form, an exact count or the Full check. This
//! module holds their shared helpers.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

pub mod bodies;
pub mod placed;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, block, cylinder, extrude};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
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

pub fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn res() -> scx_num::units::Resolution {
    Document::default().resolution()
}

/// A frame at `o` with its z axis along `z` and its x axis along `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// The world frame moved to `o`.
pub fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The axis-aligned box from `lo` to `hi`.
pub fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    with_cx(|cx| block(&at(lo), size, cx)).unwrap().body
}

/// The cylinder of radius `r` and height `h` on world z through `base`.
pub fn post(base: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| cylinder(&at(base), mm(r), mm(h), cx))
        .unwrap()
        .body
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

/// `r` on the world xy plane extruded from 0 to `h`, with its faces' roles.
pub fn prism(r: &Region, h: f64) -> scx_make::Made<scx_make::ExtrudeFaces> {
    with_cx(|cx| extrude(r, &at([0.0; 3]), Span::new(mm(0.0), mm(h)), cx)).unwrap()
}

/// The matrix `[x; y; z; origin]` of SolidCraft's row convention: the images of the unit
/// axes and of the origin.
pub fn rows(m: [[f64; 4]; 4]) -> Affine {
    let v = |r: [f64; 4]| Vec3::new(r[0], r[1], r[2]);
    Affine::from_axes(
        v(m[0]),
        v(m[1]),
        v(m[2]),
        Point3::new(m[3][0], m[3][1], m[3][2]),
    )
}

/// `b` moved by `a`, with what the move changed.
pub fn moved(b: &Brep, a: &Affine) -> (Brep, Changes) {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap()
}

pub fn volume(b: &Brep) -> f64 {
    scx_mass::mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The area of the one face `f`.
pub fn face_area(f: scx_brep::Face<'_>) -> f64 {
    scx_mass::face_area(
        f,
        RelAccuracy::new(1e-12).unwrap(),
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

/// The Full check of `b` is clean; its class.
pub fn clean(what: &str, b: &Brep) -> Class {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean(), "{what}: {r:?}");
    r.class
}

/// The Full check of `b` is clean and it is a solid.
pub fn sound(what: &str, b: &Brep) {
    assert_eq!(clean(what, b), Class::Solid, "{what}");
}
