// Written for solidcorex. Apache-2.0.
//! A bar swept round a rim of straight sides and cubic corners that miss each other by less than
//! a micron, as shelling leaves them (solidcore #37122): the sides stay straight.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::{PathFrame, Shape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, SpaceBezier, sweep_point_path};
use scx_planar::{Region, Segment};

const Z: f64 = 29.0;
const R: f64 = 3.8;

fn at([x, y]: [f64; 2]) -> Point3 {
    Point3::new(x, y, Z)
}

fn line(a: [f64; 2], b: [f64; 2]) -> PathSeg {
    PathSeg::Line { a: at(a), b: at(b) }
}

fn bezier(p: [[f64; 2]; 4]) -> PathSeg {
    PathSeg::Bezier(SpaceBezier::cubic(p.map(at)).unwrap())
}

/// The volume of the bar 1.2 wide and 2 high swept round `path`, outside it, and what the full
/// check finds in it.
fn swept(path: Vec<PathSeg>) -> (f64, Vec<String>) {
    let doc = Document::default();
    let p = Point2::new;
    let corners = [p(-1.2, 0.0), p(0.0, 0.0), p(0.0, 2.0), p(-1.2, 2.0)];
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next);
    let bar = Region::new(
        sides.map(|(&a, &b)| Segment::line(a, b)).collect(),
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(at([0.0, -18.8]), Vec3::X, Vec3::Y).unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(path)],
    };
    let body = sweep_point_path(
        &bar,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
        &mut Budget::unlimited(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .body;
    let full =
        scx_check::check(&body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    let got = volume(
        &body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (got, full.list.iter().map(|f| format!("{f:?}")).collect())
}

/// The rim's four sides, the corner before the last three starting `eps[0]` and ending `eps[1]`
/// off them.
fn rim(eps: [f64; 2]) -> Vec<PathSeg> {
    let k = R * 4.0 * (2.0_f64.sqrt() - 1.0) / 3.0;
    let [e0, e1] = eps;
    vec![
        line([0.0, -18.8], [21.0, -18.8]),
        bezier([
            [21.0, -18.8 + e0],
            [21.0 + k, -18.8],
            [24.8, -15.0 - k],
            [24.8 - e1, -15.0],
        ]),
        line([24.8, -15.0], [24.8, 15.0]),
        bezier([
            [24.8 - e0, 15.0],
            [24.8, 15.0 + k],
            [21.0 + k, 18.8],
            [21.0, 18.8 - e1],
        ]),
        line([21.0, 18.8], [-21.0, 18.8]),
        bezier([
            [-21.0, 18.8],
            [-21.0 - k, 18.8],
            [-24.8, 15.0 + k],
            [-24.8, 15.0],
        ]),
        line([-24.8, 15.0], [-24.8, -15.0]),
        bezier([
            [-24.8 + e0, -15.0],
            [-24.8, -15.0 - k],
            [-21.0 - k, -18.8],
            [-21.0, -18.8 + e1],
        ]),
        line([-21.0, -18.8], [0.0, -18.8]),
    ]
}

/// The ring between 52 x 40 with corners of 5 and 49.6 x 37.6 with corners of 3.8, 2 high: 411.95,
/// and 0.008 more for corners that are cubics. The corners' misses of 3e-7 and 1.6e-7 change it by
/// less than 1e-3 (the bar's section of 2.4 times what they move the path).
#[test]
fn a_rim_whose_corners_miss_its_sides_by_a_hair_keeps_them_straight() {
    for eps in [[0.0, 0.0], [3e-7, 1.6e-7]] {
        let (got, found) = swept(rim(eps));
        assert!(
            (got - 411.9584).abs() < 0.01 && found.is_empty(),
            "{eps:?}: {got}, {found:?}"
        );
    }
}
