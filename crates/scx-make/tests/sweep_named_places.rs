// Written for solidcorex. Apache-2.0.
//! A sweep that sweeps part of its path by itself (the stretch between two bends, a half of a
//! path that comes back over itself) refuses that part by the numbers of the path it was given.
//! A stretch is judged by itself swept alone, in the place it has on the whole path: its refusal
//! is the whole path's, but for the pieces before it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{MakeError, Path, PathFrame, Piece, Shape, Stop, Unsupported, frames, sweep};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// A step along a path that sets out from the origin along `+z`.
#[derive(Clone, Copy)]
enum Step {
    Line(f64),
    /// An arc of a radius and an angle, to the side of the carried `x` axis turned by the last.
    Arc(f64, f64, f64),
}
use Step::{Arc, Line};

fn pieces(steps: &[Step]) -> Vec<Piece> {
    let turned = |v: Vec3, axis: Vec3, angle: f64| {
        let (s, c) = fmath::sin_cos(angle);
        v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
    };
    let (mut at, mut along, mut side) = (Point3::ORIGIN, Vec3::Z, Vec3::X);
    let mut out = Vec::new();
    for step in steps {
        match *step {
            Line(length) => {
                let to = at + along * length;
                out.push(Piece::Line { from: at, to });
                at = to;
            }
            Arc(radius, angle, roll) => {
                let (s, c) = fmath::sin_cos(roll);
                let towards = side * c + along.cross(side) * s;
                let centre = at + towards * radius;
                let axis = along.cross(towards).normalized().unwrap();
                out.push(Piece::Arc {
                    centre,
                    axis,
                    start: at,
                    angle,
                });
                let axis = axis.as_vec();
                at = centre + turned(at - centre, axis, angle);
                along = turned(along, axis, angle);
                side = turned(side, axis, angle);
            }
        }
    }
    out
}

/// The refusal of the bar `[x0, x1] x [y0, y1]` swept along the pieces of `steps` from piece
/// `from` on, placed there as the whole path carries it.
fn refusal([x0, x1, y0, y1]: [f64; 4], steps: &[Step], from: usize) -> MakeError {
    let doc = Document::default();
    let corners = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
    let bar = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let all = pieces(steps);
    let whole = Path::new(&all, doc.resolution()).unwrap();
    let start = whole.joints().nth(from).unwrap().1;
    let at = frames(&whole, &[Stop::At(start)]).unwrap()[0];
    let plane = Frame::new(at.at, at.turn.apply(Vec3::Z), at.turn.apply(Vec3::X)).unwrap();
    let path = Path::new(&all[from..], doc.resolution()).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    sweep(&bar, &plane, &path, &plain, &mut PlainCx::new().cx(&doc))
        .map(|_| ())
        .unwrap_err()
}

fn wall_lost(e: &MakeError) -> usize {
    match e {
        MakeError::Unsupported(Unsupported::EndsWallLost { piece }) => *piece,
        other => panic!("{other:?}"),
    }
}

/// A path that crosses itself in an eight loses a wall of its second loop, piece 2 of it. After
/// a line and a bend the bar reaches the axis of, it is a stretch swept by itself, and the wall
/// is that of piece 4.
#[test]
fn a_stretch_after_a_bend_names_the_whole_paths_piece() {
    let turn = 300.0_f64.to_radians();
    for (half, radius) in [(1.0, 1.5), (2.0, 2.5), (4.0, 5.0)] {
        let bar = [-half, half, -1.0, 1.0];
        for bend in [0.8 * half, half] {
            let eight = [
                Line(20.0),
                Arc(bend, 1.2, 0.0),
                Line(30.0),
                Arc(radius, turn, 0.0),
                Arc(radius, turn, PI),
            ];
            let what = format!("half {half}, bend {bend}");
            assert_eq!(wall_lost(&refusal(bar, &eight, 2)), 2, "{what}");
            assert_eq!(wall_lost(&refusal(bar, &eight, 0)), 4, "{what}");
        }
    }
}

/// A smooth path that comes back over itself is swept in two halves. Where the second is the
/// eight, its own halves lose the wall, and the whole path names that piece 5.
#[test]
fn a_half_of_a_path_names_the_whole_paths_piece() {
    let turn = 300.0_f64.to_radians();
    for (half, radius) in [(1.0, 1.5), (2.0, 2.5), (4.0, 5.0)] {
        let bar = [-half, half, -1.0, 1.0];
        let path = [
            Line(20.0),
            Arc(20.0, 0.6, 0.0),
            Arc(20.0, 0.6, PI),
            Line(30.0),
            Arc(radius, turn, 0.0),
            Arc(radius, turn, PI),
        ];
        assert_eq!(wall_lost(&refusal(bar, &path, 3)), 2, "half {half}");
        assert_eq!(wall_lost(&refusal(bar, &path, 0)), 5, "half {half}");
    }
}
