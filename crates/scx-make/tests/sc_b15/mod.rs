// Written for solidcorex. Apache-2.0.
//! SolidCraft's sweep, loft, revolve and screw tests (PF3018 batch B15, SolidCraft at
//! 3ca17ff6e4, `crates/kernel-solidcore/src/`), restated on scx-make. Each test keeps the
//! SolidCraft name and file in its doc comment; each truth is a closed form, an exact count, a
//! Full check or a named refusal, never a number recorded from SolidCraft. SolidCraft names a
//! face by the profile segment it comes from (`FaceOrigin::Profile`); here that is the
//! constructor's own record (`walls[loop][segment]`, a loft's `sources`).

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::needless_range_loop
)]

mod loft_rails;
mod loft_regions;
mod misc;
mod sweeps;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Path, Piece};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

pub fn doc() -> Document {
    Document::default()
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

pub fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// SolidCraft's `Plane { origin, x, y }`: the frame at `origin` with axes `x`, `y` and
/// `z = x × y`.
pub fn plane(origin: Point3, x: Vec3, y: Vec3) -> Frame {
    Frame::new(origin, x.cross(y), x).unwrap()
}

/// SolidCraft's `Plane::XY.offset(z)`.
pub fn xy(z: f64) -> Frame {
    plane(p3(0.0, 0.0, z), Vec3::X, Vec3::Y)
}

/// SolidCraft's `Plane { origin: 0, x: X, y: Z }` (and `Plane::XZ`).
pub fn xz() -> Frame {
    plane(Point3::ORIGIN, Vec3::X, Vec3::Z)
}

/// The closed polygon through `p`.
pub fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// SolidCraft's `Loop2::circle(c, r)`: one counter-clockwise circle.
pub fn circle(c: [f64; 2], r: f64) -> Vec<Segment> {
    vec![Segment::circle(p2(c[0], c[1]), r, Sense::Forward)]
}

pub fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

pub fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

/// SolidCraft's `PathSeg::Arc { a, center, axis, angle }`.
pub fn arc(a: Point3, centre: Point3, axis: Vec3, angle: f64) -> Piece {
    Piece::Arc {
        centre,
        axis: axis.normalized().unwrap(),
        start: a,
        angle,
    }
}

pub fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

/// The Full check of `b` finds nothing and leaves nothing undecided; its class.
#[track_caller]
pub fn clean(b: &Brep) -> Class {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{r:?}");
    r.class
}

/// `b` checks Full-clean as one solid.
#[track_caller]
pub fn solid(b: &Brep) {
    assert_eq!(clean(b), Class::Solid);
}

/// The mass of `b` to a relative accuracy of `1e-10`.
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

#[track_caller]
pub fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want} (rel {rel})"
    );
}

/// How many faces of `b` lie on a plane.
pub fn planes(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// `ids` hold no face twice.
#[track_caller]
pub fn distinct(ids: &[FaceId]) {
    let mut v = ids.to_vec();
    v.sort();
    v.dedup();
    assert_eq!(v.len(), ids.len(), "{ids:?}");
}

/// The box of `b`'s faces as scx-bodyq's tight search reaches it (the inner box: the float
/// extremes evaluated on the faces, as SolidCraft's `exact_bounds`).
pub fn bounds(b: &Brep) -> (Point3, Point3) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for f in b.faces() {
        let t = scx_bodyq::tight_boxes(b, Entity::Face(f.id()), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .inner;
        let (a, z) = (t.min(), t.max());
        for (k, (l, h)) in [(a.x, z.x), (a.y, z.y), (a.z, z.z)].into_iter().enumerate() {
            lo[k] = lo[k].min(l);
            hi[k] = hi[k].max(h);
        }
    }
    (p3(lo[0], lo[1], lo[2]), p3(hi[0], hi[1], hi[2]))
}
