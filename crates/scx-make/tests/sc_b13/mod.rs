// Written for solidcorex. Apache-2.0.
//! SolidCraft's sweep, loft, revolve and coil tests (batch B13 of row PF3018) restated as
//! scx library tests: each test names the SolidCraft test it carries in its doc comment,
//! with its path at SolidCraft's `origin/main` (crates/engine/...). The session commands
//! (sketches, picks, conventions) become the regions, frames and turns they stand for; the
//! truths are closed forms (Pappus, Cavalieri, frusta), exact counts and the Full check.
//!
//! Helpers here are this batch's own; the tests are in the files beside it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

mod coil;
mod loft;
mod revolve;
mod sweep;

use scx_bodyq::{PointClass, classify_point, tight_body_boxes};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Made;
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

pub fn doc() -> Document {
    Document::default()
}

/// Runs `f` with a plain context on the default document.
pub fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
    let d = doc();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&d);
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

pub fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The frame at `o` with normal `z` and x axis `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// SolidCraft's XY sketch plane: x along X, y along Y.
pub fn xy() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// SolidCraft's XZ sketch plane: x along X, y down world Z (its normal is +Y).
pub fn xz() -> Frame {
    frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])
}

/// SolidCraft's YZ sketch plane: x along Y, y along Z (its normal is +X).
pub fn yz() -> Frame {
    frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

/// The closed polygon through `pts`.
pub fn poly(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// The rectangle between corners `a` and `b`, counter-clockwise.
pub fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Segment> {
    let (x0, x1) = (a[0].min(b[0]), a[0].max(b[0]));
    let (y0, y1) = (a[1].min(b[1]), a[1].max(b[1]));
    poly(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

/// The whole circle of radius `r` about `c`.
pub fn circle(c: [f64; 2], r: f64) -> Vec<Segment> {
    vec![Segment::circle(p2(c[0], c[1]), r, Sense::Forward)]
}

/// The region of `outer` with `holes`.
pub fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

pub fn mass_of(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

pub fn volume(b: &Brep) -> f64 {
    mass_of(b).volume
}

/// The centre of mass.
pub fn centroid(b: &Brep) -> Point3 {
    let m = mass_of(b);
    Point3::ORIGIN + m.first * (1.0 / m.volume)
}

pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-12)
}

/// `b` passes the Full check as a solid with nothing found (the crate's screw tests' bar:
/// pairs the check leaves undecided are its own gaps, PF1620, not findings).
pub fn clean(b: &Brep, what: &str) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty(), "{what}: {r:?}");
}

/// The solid regions of `b`: SolidCraft's lumps (bodies after a split or a cut in two).
pub fn solids(b: &Brep) -> usize {
    b.regions().filter(|g| g.is_solid()).count()
}

/// The box of `b` as the search reached it on its faces (`TightBox::inner`, the pin's float
/// extremes): `[min, max]`.
pub fn bbox(b: &Brep) -> [[f64; 3]; 2] {
    let e = with_cx(|cx| tight_body_boxes(b, cx)).unwrap().inner;
    let (a, z) = (e.min(), e.max());
    [[a.x, a.y, a.z], [z.x, z.y, z.z]]
}

/// Whether `p` is inside `b`.
pub fn inside(b: &Brep, p: Point3) -> bool {
    matches!(
        classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap(),
        PointClass::In(r) if r != scx_brep::RegionId::OUTSIDE
    )
}

/// Whether `p` is outside `b`.
pub fn outside(b: &Brep, p: Point3) -> bool {
    classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
        == PointClass::In(scx_brep::RegionId::OUTSIDE)
}

pub fn op(a: &Brep, b: &Brep, which: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, which, cx))
        .unwrap_or_else(|e| panic!("{which:?}: {e:?}"))
        .body
}

/// The body of a maker's result.
pub fn body<R, E: core::fmt::Debug>(made: Result<Made<R>, E>, what: &str) -> Brep {
    made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body
}

/// SolidCraft's `solid.cylinder`: radius `r`, height `h` up +z from `base`.
pub fn cylinder(base: [f64; 3], r: f64, h: f64) -> Brep {
    let f = frame(base, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    body(
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx)),
        "cylinder",
    )
}

/// SolidCraft's `solid.box`: from corner `lo`, sizes along x, y, z.
pub fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    body(with_cx(|cx| scx_make::block(&f, size.map(mm), cx)), "block")
}

/// The arc from `a` through `b` to `c` (SolidCraft's `sketch.arc.three_point`).
pub fn arc3(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Segment {
    let d = 2.0 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]));
    let sq = |p: [f64; 2]| p[0] * p[0] + p[1] * p[1];
    let cx = (sq(a) * (b[1] - c[1]) + sq(b) * (c[1] - a[1]) + sq(c) * (a[1] - b[1])) / d;
    let cy = (sq(a) * (c[0] - b[0]) + sq(b) * (a[0] - c[0]) + sq(c) * (b[0] - a[0])) / d;
    // a, b, c turn counter-clockwise: the arc runs counter-clockwise.
    let turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
    let sense = if turn > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(p2(cx, cy), p2(a[0], a[1]), p2(c[0], c[1]), sense)
}

/// The meridian frame of a revolve about world Z through the origin: region x is the radius
/// along +X, region y the height along +Z (`scx_make::revolve` turns about the frame's y).
pub fn meridian() -> Frame {
    frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
}
