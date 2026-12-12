// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/smlib_sweeps_tests.rs` (3ca17ff6e4, PF3018 batch
//! B15) sweeps round closed paths under shape laws or off the path, which scx builds in
//! [`sweep_point_path`] (`scx_make::sweep` answers `NeedsKind` for them). Truths are closed
//! forms (Pappus), Full checks and refusals by kind.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{PathFrame, Piece, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Caused, PathPiece, PathSweepCause, PathSwept, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// SolidCraft's `Plane { origin, x, y }`: axes `x`, `y` and normal `x × y`.
fn plane(origin: Point3, x: Vec3, y: Vec3) -> Frame {
    Frame::new(origin, x.cross(y), x).unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Region {
    let segs = (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

/// The circle of radius 30 about `axis` through (30, 0, 0), in two halves.
fn round(axis: Vec3) -> PointPath {
    let k = axis.normalized().unwrap();
    let half = |a: Point3| Piece::Arc {
        centre: Point3::ORIGIN,
        axis: k,
        start: a,
        angle: PI,
    };
    PointPath {
        pieces: vec![PathPiece::Exact(vec![
            half(p3(30.0, 0.0, 0.0)),
            half(p3(-30.0, 0.0, 0.0)),
        ])],
    }
}

fn plain() -> PathFrame {
    PathFrame::Shaped(Shape::PLAIN)
}

fn twisted(twist: f64) -> PathFrame {
    PathFrame::Shaped(Shape {
        twist,
        ..Shape::PLAIN
    })
}

fn swept(
    region: &Region,
    frame: &Frame,
    path: &PointPath,
    how: &PathFrame,
) -> Result<scx_make::Made<PathSwept>, PathSweepCause> {
    sweep_point_path(
        region,
        frame,
        path,
        how,
        &mut PlainCx::new().cx(&doc()),
        &mut Budget::unlimited(),
    )
}

#[track_caller]
fn solid(b: &Brep) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{r:?}");
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

#[track_caller]
fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// SolidCraft's `Plane { x: X, y: Z }`: normal -y.
fn xz() -> Frame {
    plane(Point3::ORIGIN, Vec3::X, Vec3::Z)
}

/// The 8 x 8 square about (30, 0) of the xz plane.
fn square() -> Region {
    polygon(&[[26.0, -4.0], [34.0, -4.0], [34.0, 4.0], [26.0, 4.0]])
}

/// `a_twisted_sweep_round_a_closed_path_joins_its_ends`: the 8 x 8 square round a circle of
/// radius 30, a quarter turn of twist (onto itself): Pappus, `64 x 2 pi 30`. A twist that does
/// not bring the square back onto itself cannot close. (The circle runs about -z so that it
/// leaves the square along the xz plane's normal, -y; SolidCraft takes either.)
#[test]
fn a_twisted_sweep_round_a_closed_path_joins_its_ends() {
    let m = swept(&square(), &xz(), &round(-Vec3::Z), &twisted(FRAC_PI_2)).unwrap();
    solid(&m.body);
    close(volume(&m.body), 64.0 * TAU * 30.0, 1e-6, "twisted ring");
    let e = swept(&square(), &xz(), &round(-Vec3::Z), &twisted(PI / 3.0)).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
}

/// `a_profile_lying_along_the_path_is_refused_when_it_turns_with_it`: the square in the xz
/// plane round a circle in that same plane (about y) keeps its angle to the path, so it sweeps
/// nothing: refused, plain or twisted. Round z the path crosses the square's plane square to
/// it: `64 x 2 pi 30`.
#[test]
fn a_profile_lying_along_the_path_is_refused_when_it_turns_with_it() {
    for how in [plain(), twisted(FRAC_PI_2)] {
        let e = swept(&square(), &xz(), &round(Vec3::Y), &how).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
    }
    let m = swept(&square(), &xz(), &round(-Vec3::Z), &plain()).unwrap();
    solid(&m.body);
    close(volume(&m.body), 64.0 * TAU * 30.0, 1e-9, "ring");
}

/// `a_profile_off_the_path_in_a_plane_holding_its_direction_still_sweeps`: a 2 x 2 rectangle in
/// the plane x = 30 (y 10 to 12, z -1 to 1) turned once about z with the path does not overlap
/// itself: `V = int 2 pi r dr dz` with `r dr = y dy`, `2 pi 2 (12^2 - 10^2) / 2 = 88 pi`. One a
/// thousandth off the path (y and z 0.001 to 2.001): `2 pi 2 (2.001^2 - 0.001^2) / 2 = 8.008 pi`.
#[test]
#[ignore = "PF3080: a profile in a plane holding the closed path's direction is refused Placement"]
fn a_profile_off_the_path_in_a_plane_holding_its_direction_still_sweeps() {
    let yz = plane(p3(30.0, 0.0, 0.0), Vec3::Y, Vec3::Z);
    let rect = polygon(&[[10.0, -1.0], [12.0, -1.0], [12.0, 1.0], [10.0, 1.0]]);
    let m = swept(&rect, &yz, &round(Vec3::Z), &plain()).unwrap();
    solid(&m.body);
    close(volume(&m.body), 88.0 * PI, 1e-9, "ring");
    let near = polygon(&[
        [0.001, 0.001],
        [2.001, 0.001],
        [2.001, 2.001],
        [0.001, 2.001],
    ]);
    let m = swept(&near, &yz, &round(Vec3::Z), &plain()).unwrap();
    solid(&m.body);
    close(volume(&m.body), 8.008 * PI, 1e-9, "near ring");
}

/// `record_tests.rs::sweeps_along_paths`, its point path: a circle of radius 2 along the
/// polyline through 41 points of `(30 sin t, 30 (1 - cos t), 10 t)`, t to a quarter turn,
/// square to its first line: each line's prism mitred at each point, the centroid on the
/// path, so `4 pi` times the polyline's length.
#[test]
fn a_circle_along_a_point_path_is_its_area_times_the_polyline() {
    let pts: Vec<Point3> = (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0 * FRAC_PI_2;
            let (s, c) = scx_num::fmath::sin_cos(t);
            p3(30.0 * s, 30.0 * (1.0 - c), 10.0 * t)
        })
        .collect();
    let length: f64 = pts.windows(2).map(|w| w[0].distance(w[1])).sum();
    let start = Frame::new(pts[0], pts[1] - pts[0], Vec3::Z).unwrap();
    let disc = Region::new(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            2.0,
            scx_num::frame::Sense::Forward,
        )],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Polyline(pts)],
    };
    let m = swept(&disc, &start, &path, &plain()).unwrap();
    solid(&m.body);
    close(volume(&m.body), 4.0 * PI * length, 1e-9, "mitred tube");
}

/// `record_tests.rs::sweeps_along_paths`, its coil: a circle of radius 2 at 20 from the z axis
/// in the xz plane, 3 turns of pitch 8 (clear of itself): one smooth wall from its one segment,
/// two caps. A profile in a plane through the axis screwed along it sweeps `2 pi r A` per turn
/// (`r` its centroid's radius; the rise only slides it in its own plane): `3 x 2 pi 20 x 4 pi`.
#[test]
#[ignore = "PF3083: Full check leaves SsiRefused Procedural undecided on the coil's wall"]
fn a_coil_sweeps_one_wall_per_segment() {
    let side = plane(Point3::ORIGIN, Vec3::X, Vec3::Z);
    let ring = Region::new(
        vec![Segment::circle(
            Point2::new(20.0, 0.0),
            2.0,
            scx_num::frame::Sense::Forward,
        )],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let m = scx_paths::sweep_helix(
        &ring,
        &side,
        Point3::ORIGIN,
        Vec3::Z,
        &scx_paths::Helix {
            pitch: 8.0,
            turns: 3.0,
            law: &[],
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    let walls: Vec<_> = m.faces.walls.iter().flatten().flatten().collect();
    assert_eq!(walls.len(), 1, "{walls:?}");
    assert_eq!(m.body.faces().count(), 3);
    close(volume(&m.body), 3.0 * TAU * 20.0 * 4.0 * PI, 1e-9, "coil");
}
