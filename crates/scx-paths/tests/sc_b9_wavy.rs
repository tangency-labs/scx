// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_single_face_sheet_that_crosses_the_body_splits_it` (`crates/
//! kernel-solidcore/src/splitface.rs`, #18891; PF3018 batch B9): a one-face open sheet that
//! crosses a body cuts it through into closed solids. The sheet is a radial line swept round a
//! closed wavy spline (the drawn 3D spline through nine points, rising and falling between
//! `z = 4` and 9 on a circle of radius 20), as SolidCraft's `sweep_sheet_point_path_with`
//! makes it; the body a `4 x 4 x 4` cube astride the spline's start. Truth: exact counts (one
//! face, one region each side) and each side a closed solid checking clean, the two filling
//! the cube.
//!
//! The wall is the line carried rigidly by the path's rotation-minimising frame (its closing
//! turn spread evenly, here none: the path is symmetric), so the volume of the cube under it
//! is 30.5870775 by an independent quadrature (the frame by double reflection over 480 000
//! steps along the spline's exact centripetal spans, the wall's height over a 20-point
//! Gauss-Legendre grid in `x` and `y`, split at the seam `y = 0`; 30.5870761 at 40 000 steps,
//! 30.5870774 at 160 000). The pin's split gives 30.587084918 and 33.412915082, its skin
//! 7.4e-6 off.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::SQRT_2;

use scx_boolean::{Tool, split};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_make::{PathFrame, Shape, block};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PointPath, sweep_point_path_open};
use scx_planar::{Polycurve, Segment};

/// The volume of the cube under the wall (module docs).
const UNDER: f64 = 30.587_077_5;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[test]
fn a_single_face_sheet_that_crosses_the_body_splits_it() {
    let d = 20.0 / SQRT_2;
    let p = Point3::new;
    let wavy = vec![
        p(20.0, 0.0, 9.0),
        p(d, d, 4.0),
        p(0.0, 20.0, 9.0),
        p(-d, d, 4.0),
        p(-20.0, 0.0, 9.0),
        p(-d, -d, 4.0),
        p(0.0, -20.0, 9.0),
        p(d, -d, 4.0),
        p(20.0, 0.0, 9.0),
    ];
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit: wavy,
            reversed: false,
        }],
    };
    let flat_at = Frame::new(p(0.0, 0.0, 9.0), Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    let radial = Polycurve::new(
        vec![Segment::line(
            Point2::new(15.0, 0.0),
            Point2::new(25.0, 0.0),
        )],
        doc.resolution(),
    )
    .unwrap();
    run(|cx| {
        let wall = sweep_point_path_open(
            &radial,
            &flat_at,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .unwrap()
        .body;
        assert_eq!(wall.faces().len(), 1);
        let facing = wall.faces().next().unwrap().id();
        let mm = Length::from_mm;
        let cube = block(
            &Frame::new(p(18.0, -2.0, 7.0), Vec3::Z, Vec3::X).unwrap(),
            [mm(4.0), mm(4.0), mm(4.0)],
            cx,
        )
        .unwrap()
        .body;
        let sides = split(
            &cube,
            &Tool::Sheet {
                sheet: &wall,
                facing,
            },
            cx,
        )
        .unwrap();
        assert_eq!((sides.front.len(), sides.back.len()), (1, 1), "two parts");
        let mut volumes = Vec::new();
        for r in sides.front.iter().chain(&sides.back) {
            let (part, _) = sides.done.body.part(&[*r], &doc).unwrap();
            let found = scx_check::check(&part, cx, Scope::Full).unwrap();
            assert!(found.is_clean(), "{r:?}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{r:?}");
            volumes.push(region_volume(&part));
        }
        let total: f64 = volumes.iter().sum();
        assert!((total - 64.0).abs() < 1e-6, "{total}");
        // the side under the wall against the quadrature (module docs)
        let under = volumes.iter().copied().fold(f64::INFINITY, f64::min);
        assert!((under - UNDER).abs() < 1e-6, "{volumes:?}");
    });
}

/// The volume of the solid regions of `b`.
fn region_volume(b: &scx_brep::Brep) -> f64 {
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
