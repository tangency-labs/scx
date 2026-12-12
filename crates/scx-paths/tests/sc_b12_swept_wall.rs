// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/surface_offset.rs`
//! `a_wall_swept_round_a_closed_spline_keeps_its_seam` (batch B12 of PF3018): a wall swept
//! round a closed spline, offset, here as the swept wall's crate is above the offset's.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{PathFrame, Shape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::offset_sheets;
use scx_paths::{PathPiece, PointPath, along_segs, sweep_point_path_open};
use scx_planar::{Polycurve, Segment};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A line swept round a closed 3D spline (eight fit points round a circle of radius 25, up
/// and down by 4 in turn) is one face closed round the path on its seam; offset by 1 (the
/// pin's `offset_surface`) it stays one face closed on its seam, its edges those of the wall,
/// not a loop with a gap where the path's ends meet (#18117).
#[test]
#[ignore = "PF3087: offset_sheets refuses the swept wall (its fit's Greville points)"]
fn a_wall_swept_round_a_closed_spline_keeps_its_seam() {
    let fit: Vec<Point3> = (0..=8)
        .map(|i| {
            let t = TAU * f64::from(i % 8) / 8.0;
            Point3::new(
                25.0 * fmath::cos(t),
                25.0 * fmath::sin(t),
                if i % 2 == 0 { 10.0 } else { 6.0 },
            )
        })
        .collect();
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    };
    // scx places the profile square to the path at its start (the pin swept it as drawn, in
    // the XY plane): the same radial line, 25 to 31 from the axis.
    let (start, tangent) = along_segs(&path.segs().unwrap(), 0.0).unwrap();
    let place = Frame::new(start, tangent, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let wall: Brep = run(|cx| {
        let line = Segment::line(Point2::new(0.0, 0.0), Point2::new(6.0, 0.0));
        let chain = Polycurve::new(vec![line], cx.doc.resolution()).unwrap();
        sweep_point_path_open(
            &chain,
            &place,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .unwrap()
        .body
    });
    assert_eq!(wall.faces().len(), 1, "one face");
    let asks: Vec<(FaceId, Length)> = wall
        .faces()
        .map(|f| (f.id(), Length::from_mm(1.0)))
        .collect();
    let out = run(|cx| offset_sheets(&wall, &asks, 0.01, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    assert!(out.regions().all(|r| !r.is_solid()));
    assert_eq!(out.faces().len(), 1);
    assert_eq!(
        out.edges().len(),
        wall.edges().len(),
        "the offset closes on its seam"
    );
}
