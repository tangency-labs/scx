// Written for solidcorex. Apache-2.0.
//! The pin's #29747 tests (a loft keeps every vertex where a section's lines turn, however
//! little; for SolidCraft #29313), restated on scx's [`loft`]:
//!
//! - SolidCraft's `loft_keeps_a_vertex_with_a_small_turn`: a square whose bottom side has a vertex
//!   0.01309 below the middle (a turn of 0.3 degrees) lofted 2 up to the plain square drawn with
//!   a vertex at the same place. The ruled solid joins vertex `i` to vertex `i`, so its section
//!   at height `2t` is the square plus the triangle `(0, 0), (5, -d), (10, 0)` with
//!   `d = 0.01309 (1 - t)`: `V = 2 (100 + 0.032725) = 200.06545`, five walls and two caps.
//! - solidcore's `elliptic_skin_fitted_joints_do_not_add_walls`: five sections, each one closed
//!   cubic fitted through 12 points of an ellipse (the pin's `interpolate_points`, closed, chord
//!   length: scx's [`interpolate_closed`] of order 1). The fitted spans' joints are no drawn
//!   vertices, so the finer rule for vertices between lines adds no wall at them. The pin makes
//!   two walls: its ordinary continuity rule splits its skin at one interior knot of its own
//!   fit that is no better than G1 (`create_faces_from_surface_within`). scx's sections are one
//!   drawn curve each ([`Section::with_joins`]), smooth all round, so the wall is one closed
//!   face with a seam: no wall at any of the 12 fitted joints, which is what #29747 keeps.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{Param, interpolate_closed, parameters};
use scx_planar::{Segment, nurbs_segments};

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The closed chain of lines through `pts`, from the last back to the first.
fn lines(pts: &[[f64; 2]]) -> Vec<Segment> {
    let p: Vec<Point2> = pts.iter().map(|q| Point2::new(q[0], q[1])).collect();
    (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect()
}

#[test]
fn loft_keeps_a_vertex_with_a_small_turn() {
    let bottom = lines(&[
        [0.0, 0.0],
        [5.0, -0.01309],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let top = lines(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let m = loft(
        &[
            Section::new(level(0.0), bottom),
            Section::new(level(2.0), top),
        ],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(m.faces.walls.len(), 5, "five walls");
    assert_eq!(m.body.faces().count(), 7, "five walls and two caps");
    let got = volume(&m.body);
    assert!((got - 200.065_45).abs() < 2e-5, "{got} against 200.06545");
}

/// The closed cubic through 12 points of the ellipse of half axes `a`, `b` (the pin's
/// `section`), as its Bezier spans.
fn ellipse_fit(a: f64, b: f64) -> Vec<Segment> {
    let n = 12;
    let mut pts: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let t = 2.0 * PI * f64::from(i) / f64::from(n);
            [a * fmath::cos(t), b * fmath::sin(t)]
        })
        .collect();
    pts.push(pts[0]);
    let t = parameters(&pts, Param::ChordLength).unwrap();
    let curve = interpolate_closed(&pts, &t, 3, None, 1)
        .unwrap()
        .into_curve()
        .unwrap();
    nurbs_segments(&curve).unwrap()
}

#[test]
fn elliptic_skin_fitted_joints_do_not_add_walls() {
    let sections: Vec<Section> = (0..5)
        .map(|i| {
            let s = f64::from(i) / 4.0;
            let segs = ellipse_fit(20.0 * (1.0 - 0.3 * s), 12.0 * (1.0 - 0.2 * s));
            let joins = vec![true; segs.len()];
            Section::new(level(40.0 * s), segs).with_joins(joins)
        })
        .collect();
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(
        m.faces.walls.len(),
        1,
        "one closed wall, none at the fitted joints"
    );
}
