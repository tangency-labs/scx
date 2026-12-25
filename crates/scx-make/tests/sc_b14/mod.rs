// Written for solidcorex. Apache-2.0.
//! SolidCraft's loft, revolve and box tests (`crates/kernel-solidcore/src/*`, PF3018 batch
//! B14), restated on this crate's constructors and judged against closed forms, exact counts,
//! named refusals or the bodies' own geometry: the shared helpers here, the tests in the files
//! below (`rails`: `loft_rails_tests.rs` and `loft_rails.rs`; `centerline`:
//! `loft_centerline_tests.rs`; `roles`: `face_source_tests.rs` and `history_tests.rs`).
//! The coil, loft-to-a-point and path-sweep tests of the batch are in scx-paths'
//! `tests/sc_b14.rs`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::type_complexity
)]

pub mod centerline;
pub mod centerline_walls;
pub mod rails;
pub mod roles;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

pub fn doc() -> Document {
    Document::default()
}

pub fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

pub fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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
    measure(b).volume
}

/// `|a - b| <= rel |b|` (SolidCraft's `close`).
pub fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

pub fn clean(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

pub fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// SolidCraft's `Plane { origin, x, y }` as a frame (its normal `x × y`).
pub fn plane(origin: Point3, x: Vec3, y: Vec3) -> Frame {
    Frame::new(origin, x.cross(y), x).unwrap()
}

/// The plane `z` up, its axes world X and Y (SolidCraft's `at(z)`).
pub fn at(z: f64) -> Frame {
    plane(p3(0.0, 0.0, z), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0))
}

pub fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

pub fn polygon(c: &[(f64, f64)]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(pt(a.0, a.1), pt(b.0, b.1))
        })
        .collect()
}

pub fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(pt(0.0, 0.0), r, Sense::Forward)]
}

pub fn square(h: f64) -> Vec<Segment> {
    polygon(&[(-h, -h), (h, -h), (h, h), (-h, h)])
}

/// The arc of radius `r` about `c` from angle `start` turning by `sweep` (SolidCraft's
/// `Seg2::Arc`).
pub fn arc(c: (f64, f64), r: f64, start: f64, sweep: f64) -> Segment {
    let (s0, c0) = scx_num::fmath::sin_cos(start);
    let (s1, c1) = scx_num::fmath::sin_cos(start + sweep);
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(
        pt(c.0, c.1),
        pt(c.0 + r * c0, c.1 + r * s0),
        pt(c.0 + r * c1, c.1 + r * s1),
        sense,
    )
}

/// The polyline through `points` as a clamped degree-1 curve over its chord length (the pin's
/// `railed::polyline_rail`, how SolidCraft hands a drawn rail to the loft).
pub fn polyline(points: &[Point3]) -> NurbsCurve<3> {
    let mut t = vec![0.0];
    for w in points.windows(2) {
        t.push(t[t.len() - 1] + w[0].distance(w[1]));
    }
    let mut knots = vec![0.0];
    knots.extend(&t);
    knots.push(t[t.len() - 1]);
    NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        points.iter().map(|p| [p.x, p.y, p.z]).collect(),
        None,
    )
    .unwrap()
}
