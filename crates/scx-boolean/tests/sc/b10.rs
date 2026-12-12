// Written for solidcorex. Apache-2.0.
//! What the boolean ports of SolidCraft batch B10 (`sc_b10_*.rs`, row PF3018) share: the
//! app's primitives (`box_solid`, `cylinder`, `sphere`, an extrusion of a planar region) as
//! scx makers, its `boolean`, `measure` and `validity`, and a body moved by a map.
//!
//! SolidCraft's primitive cylinders put their seam [`SEAM_ANGLE`] from their frame's x axis;
//! [`cylinder`] does the same, so a case that turns on where the seam lies meets the same one.
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Findings, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_testkit::bodies::made::{self, Span};

/// SolidCraft's primitive cylinders' seam angle from their frame's x axis (its kernel's
/// `SEAM_ANGLE`).
pub const SEAM_ANGLE: f64 = 0.6131;

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

pub fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

pub fn doc() -> Document {
    Document::default()
}

/// `f` under a fresh operation context on the default document.
pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frame at `origin` with normal `z` and x axis `x`.
pub fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(p3(origin), v3(z), v3(x)).unwrap()
}

/// SolidCraft's `box_solid(lo, hi)`.
pub fn box_solid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&f, size, &doc()).unwrap().body
}

/// SolidCraft's `cylinder(base, axis, r, h)`: radius `r` from `base` along `axis` (a unit
/// vector) by `h`, its seam [`SEAM_ANGLE`] from the axis's frame x (world x, or world y for
/// an axis along x).
pub fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x0 = if axis[0].abs() > 0.5 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let z = v3(axis);
    let x0 = x0 - z * x0.dot(z);
    let x0 = x0 / x0.length();
    let y0 = z.cross(x0);
    let x = x0 * fmath::cos(SEAM_ANGLE) + y0 * fmath::sin(SEAM_ANGLE);
    let f = Frame::new(p3(base), z, x).unwrap();
    made::cylinder(&f, mm(r), mm(h), &doc()).unwrap().body
}

/// SolidCraft's `sphere(centre, r)`.
pub fn sphere(c: [f64; 3], r: f64) -> Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    made::sphere(&f, mm(r), &doc()).unwrap().body
}

/// The closed polygon through `pts`.
pub fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// The whole circle about `c`, counter-clockwise.
pub fn circle(c: [f64; 2], r: f64) -> Vec<Segment> {
    vec![Segment::circle(p2(c[0], c[1]), r, Sense::Forward)]
}

/// The region of `outer` less `holes` in `f`'s plane, extruded along `f`'s normal from
/// `from` to `to`.
pub fn extrude_in(
    f: &Frame,
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    from: f64,
    to: f64,
) -> Brep {
    let d = doc();
    let region = Region::new(outer, holes, d.resolution()).unwrap();
    made::extrude(&region, f, Span::new(mm(from), mm(to)), &d)
        .unwrap()
        .body
}

/// The region in the world's XY plane extruded from `z0` to `z1`.
pub fn extrude_xy(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, z0: f64, z1: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    extrude_in(&f, outer, holes, z0, z1)
}

/// `b` moved by `map`.
pub fn moved(b: &Brep, map: &Affine) -> Brep {
    let d = doc();
    let mut draft = b.edit();
    draft.transform(map, &d).unwrap();
    draft.finish(&d).map_err(|u| u.cause).unwrap().0
}

/// SolidCraft's `boolean`: the answer, or `None` where it holds no solid.
pub fn try_run(a: &Brep, b: &Brep, op: BooleanOp) -> Option<Brep> {
    let body = with_cx(|cx| boolean(a, b, op, cx))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    let solid = body.regions().any(scx_brep::Region::is_solid);
    solid.then_some(body)
}

/// SolidCraft's `boolean(..).unwrap().unwrap()`.
pub fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    try_run(a, b, op).unwrap_or_else(|| panic!("{op:?}: nothing left"))
}

pub fn union(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Union)
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Subtract)
}

pub fn intersect(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Intersect)
}

/// The volume (mass integrals to `1e-9` relative).
pub fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The full check's findings.
pub fn findings(b: &Brep) -> Findings {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap())
}

/// The body is solids with nothing found by the full check (SolidCraft's
/// `validity().is_empty()`).
pub fn sound(case: &str, b: &Brep) {
    let report = findings(b);
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// The number of shells bounding solid regions (SolidCraft's `shell_count`).
pub fn shells(b: &Brep) -> usize {
    b.regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum()
}

/// The relative difference of `a` from `b`.
pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-12)
}
