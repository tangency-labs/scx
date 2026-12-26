// Written for solidcorex. Apache-2.0.
//! A pipe's wall swept round a sharp corner whose mitre plane the path comes back past further on
//! (solidcore #37376, issue #37105): every wall stays.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{PI, TAU};

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::{PathFrame, Shape};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path_open_joined};
use scx_planar::{Polycurve, Segment};

/// A circle of radius 1 swept 20 up y, round a square corner, 10 along x, a half turn of radius
/// 10 to either side and 6 back. The mitre moves as much wall to one side as it takes from the
/// other, so the wall's area is 2 pi (20 + 10 + 10 pi + 6).
#[test]
fn a_corner_s_plane_met_again_further_on_takes_no_wall() {
    let doc = Document::default();
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    for side in [1.0, -1.0] {
        let end = 20.0 + 20.0 * side;
        let path = PointPath {
            pieces: vec![PathPiece::Segs(vec![
                PathSeg::Line {
                    a: at(0.0, 0.0),
                    b: at(0.0, 20.0),
                },
                PathSeg::Line {
                    a: at(0.0, 20.0),
                    b: at(10.0, 20.0),
                },
                PathSeg::Arc {
                    a: at(10.0, 20.0),
                    centre: at(10.0, 20.0 + 10.0 * side),
                    axis: Vec3::Z * side,
                    angle: PI,
                },
                PathSeg::Line {
                    a: at(10.0, end),
                    b: at(4.0, end),
                },
            ])],
        };
        let circle = Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward);
        let chain = Polycurve::new(vec![circle], doc.resolution()).unwrap();
        let wall = sweep_point_path_open_joined(
            &chain,
            &[],
            &Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap(),
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
            &mut Budget::unlimited(),
        )
        .unwrap()
        .body;
        let got = area(
            &wall,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = TAU * (36.0 + 10.0 * PI);
        assert!((got - want).abs() < 1e-6 * want, "{side}: {got}, {want}");
    }
}
