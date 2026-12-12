// Written for solidcorex. Apache-2.0.
//! SolidCraft's `one_full_arc_closes_like_a_sketch_circle`
//! (`crates/kernel-solidcore/src/issue_2005_tests.rs`, PF3018 batch B31), restated on
//! `sweep_point_path`: a path of one arc of a whole turn, either way round, closes as the
//! sketch circle of two half arcs does (`sc_b14.rs`). The tube is held to Pappus and to the
//! Euler-Poincare count of a closed tube of genus one, with no cap.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Orientation, PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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

/// The square of half side 4 about the profile frame's origin (SolidCraft's `square(4.0)`).
fn square() -> Region {
    let h = 4.0;
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    Region::new(segs, Vec::new(), Document::default().resolution()).unwrap()
}

/// SolidCraft's `profile_plane()` (x world X, y world Z, through (30, 0, 0)), its normal
/// facing the path's start tangent `along`: scx takes a profile frame whose z is the start's
/// tangent (`Refusal::Placement` otherwise), and the square is the same either way up.
fn profile_plane(along: Vec3) -> Frame {
    Frame::new(Point3::new(30.0, 0.0, 0.0), along, Vec3::X).unwrap()
}

/// `issue_2005_tests.rs::one_full_arc_closes_like_a_sketch_circle`: the square swept round
/// one arc of a whole turn of radius 30 about z, either way: a closed tube with no cap,
/// `64 2 pi 30` by Pappus, and `V - E + F - (L - F) = 2 - 2g` with `g = 1` (`L` the loops),
/// Full-clean.
#[test]
fn one_full_arc_closes_like_a_sketch_circle() {
    for angle in [TAU, -TAU] {
        let path = PointPath {
            pieces: vec![PathPiece::Segs(vec![PathSeg::Arc {
                a: Point3::new(30.0, 0.0, 0.0),
                centre: Point3::ORIGIN,
                axis: Vec3::Z,
                angle,
            }])],
        };
        let shape = Shape {
            orientation: Orientation::Perpendicular,
            twist: 0.0,
            end_scale: 1.0,
        };
        let b = run(|cx| {
            sweep_point_path(
                &square(),
                &profile_plane(Vec3::Y * angle.signum()),
                &path,
                &PathFrame::Shaped(shape),
                cx,
                &mut Budget::unlimited(),
            )
        })
        .unwrap_or_else(|e| panic!("angle {angle}: {e:?}"))
        .body;
        let bad = violations(&b.edit(), Tolerance::default());
        assert!(bad.is_empty(), "angle {angle}: {bad:?}");
        let want = 64.0 * TAU * 30.0;
        let got = volume(&b);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "angle {angle}: {got} vs {want}"
        );
        let (v, e, f) = (b.vertices().len(), b.edges().len(), b.faces().len());
        let loops: usize = b.faces().map(|f| f.loops().len()).sum();
        assert_eq!(
            v + 2 * f,
            e + loops,
            "angle {angle}: V {v} E {e} F {f} L {loops}"
        );
        assert!(
            b.faces().all(|f| matches!(
                f.surface(),
                scx_surface::Surface::Plane(_) | scx_surface::Surface::Cylinder(_)
            )) && f == 4,
            "angle {angle}: {f} faces, no caps"
        );
    }
}
