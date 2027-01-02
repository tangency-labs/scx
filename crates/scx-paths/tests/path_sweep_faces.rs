// Written for solidcorex. Apache-2.0.
//! The faces of a sweep along a point path by the profile's segments and the path's pieces
//! (`PathSwept::faces`, <https://github.com/tangency-labs/scx/issues/4283>).
//!
//! Every path here lies in the plane `z = 0`, and the profile is drawn square to its start with its
//! x along `Z`. A frame that turns no more than the path does then keeps `Z`, so at the point `c` of
//! the path with the tangent `t` the profile's point `(x, y)` stands at `c + Z x + (t x Z) y`, a
//! twist and an end scale turning and sizing `(x, y)` first by their share of the path's length.
//! [`check`] works the middle of every segment out so, half way along every piece, and asks the wall
//! that is named there to hold it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Made, PathFrame, Piece, Rail, RailFit, Rails, Shape, Wall};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier, SweepEnd, SweepFold,
    along_segs, sweep_point_path, sweep_point_path_ended, sweep_point_path_open,
    sweep_point_path_with,
};
use scx_planar::{Polycurve, Region, Segment};

/// How far a wall may stand from the place worked out: the skin is a fit between its stations. The
/// walls of these profiles are ten times as far from each other's middles.
const NEAR: f64 = 0.02;

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn p3(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    f(&mut plain.cx(&doc))
}

/// The lines through `points` and back to the first.
fn outline(points: &[Point2]) -> Vec<Segment> {
    let next = points.iter().cycle().skip(1);
    points
        .iter()
        .zip(next)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

/// `segments` drawn the other way round.
fn back(segments: &[Segment]) -> Vec<Segment> {
    segments.iter().rev().map(Segment::reversed).collect()
}

/// A lopsided four-sided outline and a triangle inside it.
fn holed() -> Vec<Vec<Segment>> {
    vec![
        outline(&[p2(-1.5, -1.0), p2(1.5, -1.25), p2(1.0, 1.5), p2(-1.0, 1.0)]),
        outline(&[p2(-0.5, -0.5), p2(0.5, -0.25), p2(0.0, 0.5)]),
    ]
}

fn region(loops: &[Vec<Segment>]) -> Region {
    let res = Document::default().resolution();
    Region::new(loops[0].clone(), loops[1..].to_vec(), res).unwrap()
}

/// The frame square to the path's start with its x along `Z`.
fn start(path: &PointPath) -> Frame {
    let (at, t) = along_segs(&path.segs().unwrap(), 0.0).unwrap();
    Frame::new(at, t, Vec3::Z).unwrap()
}

fn swept(loops: &[Vec<Segment>], path: &PointPath, shape: Shape) -> Made<PathSwept> {
    let frame = PathFrame::Shaped(shape);
    run(|cx| {
        let budget = &mut Budget::unlimited();
        sweep_point_path(&region(loops), &start(path), path, &frame, cx, budget)
    })
    .unwrap()
}

/// How far `faces` of `body` are from `p`, the nearest of them.
fn off(body: &Brep, faces: &[FaceId], p: Point3) -> f64 {
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let nearest = closest_to_point(body, faces, &[], p, budget, &stop).unwrap();
    nearest.unwrap().point.distance(p)
}

/// The middle of a line or a cubic, or the point of a circle across from its seam.
fn middle(s: &Segment) -> Point2 {
    match *s {
        Segment::Line { start, end } => p2(0.5 * (start.x + end.x), 0.5 * (start.y + end.y)),
        Segment::Cubic { start, c1, c2, end } => p2(
            0.125 * (start.x + 3.0 * (c1.x + c2.x) + end.x),
            0.125 * (start.y + 3.0 * (c1.y + c2.y) + end.y),
        ),
        Segment::Circle { centre, .. } => {
            let seam = s.start();
            p2(2.0 * centre.x - seam.x, 2.0 * centre.y - seam.y)
        }
        _ => panic!("not drawn here"),
    }
}

/// Where the profile's point `q` stands at the fraction `u` of the path (the file's head).
fn stands(path: &PointPath, shape: Shape, q: Point2, u: f64) -> Point3 {
    let (at, t) = along_segs(&path.segs().unwrap(), u).unwrap();
    let (sin, cos) = fmath::sin_cos(shape.twist * u);
    let size = 1.0 + (shape.end_scale - 1.0) * u;
    let (x, y) = (
        size * (q.x * cos - q.y * sin),
        size * (q.x * sin + q.y * cos),
    );
    at + Vec3::Z * x + t.cross(Vec3::Z) * y
}

/// The fractions half way along pieces of so many of the path's segments each.
fn halfway(path: &PointPath, pieces: &[usize]) -> Vec<f64> {
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), pieces.iter().sum::<usize>());
    let lengths: Vec<f64> = segs.iter().map(|s| s.length().unwrap()).collect();
    let total: f64 = lengths.iter().sum();
    let (mut from, mut seg) = (0.0, 0);
    let mut out = Vec::new();
    for &n in pieces {
        let own: f64 = lengths[seg..seg + n].iter().sum();
        out.push((from + 0.5 * own) / total);
        from += own;
        seg += n;
    }
    out
}

/// Every face of the body is named, nothing that is no face of it is, and where each loop's
/// segments of each piece are said to be a wall, the wall holds the segment's middle half way along
/// the piece. `pieces` is how many of the path's segments each piece is made of.
fn check(
    made: &Made<PathSwept>,
    loops: &[Vec<Segment>],
    path: &PointPath,
    shape: Shape,
    pieces: &[usize],
) {
    let faces = &made.faces.faces;
    let mut named: BTreeSet<FaceId> = faces.start.iter().chain(&faces.end).copied().collect();
    let halves = halfway(path, pieces);
    assert_eq!(faces.walls.len(), pieces.len(), "an entry a piece");
    for (piece, (walls, &u)) in faces.walls.iter().zip(&halves).enumerate() {
        assert_eq!(walls.len(), loops.len());
        for (l, (walls, segments)) in walls.iter().zip(loops).enumerate() {
            assert_eq!(walls.len(), segments.len());
            for (s, (wall, segment)) in walls.iter().zip(segments).enumerate() {
                let own = wall.faces();
                assert!(!own.is_empty(), "piece {piece} loop {l} segment {s}");
                let at = stands(path, shape, middle(segment), u);
                let off = off(&made.body, &own, at);
                assert!(
                    off < NEAR,
                    "piece {piece} loop {l} segment {s}: {off} off {at:?}"
                );
                named.extend(own);
            }
        }
    }
    let all: BTreeSet<FaceId> = made.body.faces().map(scx_brep::Face::id).collect();
    assert_eq!(named, all, "every face named, and no other");
    assert_eq!(faces.basis, made.faces.basis);
}

/// Each segment of each piece has one face to itself: `n` walls in all.
fn apart(made: &Made<PathSwept>, n: usize) {
    let walls = made.faces.faces.walls.iter().flatten().flatten();
    let faces: Vec<FaceId> = walls
        .map(|w| match w {
            Wall::Face(f) => *f,
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(faces.len(), n);
    assert_eq!(faces.iter().collect::<BTreeSet<_>>().len(), n);
}

/// The two caps are one face each, on the profile's own point `inside` at the path's two ends.
fn capped(made: &Made<PathSwept>, path: &PointPath, shape: Shape, inside: Point2) {
    let faces = &made.faces.faces;
    for (cap, u) in [(&faces.start, 0.0), (&faces.end, 1.0)] {
        assert_eq!(cap.len(), 1);
        assert!(off(&made.body, cap, stands(path, shape, inside, u)) < 1e-6);
    }
}

/// A point of [`holed`] between its outline and its triangle.
const BETWEEN: Point2 = Point2 { x: 0.9, y: 0.0 };

fn line(a: Point3, b: Point3) -> PathSeg {
    PathSeg::Line { a, b }
}

/// A span leaving (0, 0) along x and coming to (20, 6) along x again.
fn wave() -> PathSeg {
    let span = [p3(0.0, 0.0), p3(8.0, 0.0), p3(12.0, 6.0), p3(20.0, 6.0)];
    PathSeg::Bezier(SpaceBezier::cubic(span).unwrap())
}

fn path(pieces: Vec<PathPiece>) -> PointPath {
    PointPath { pieces }
}

fn spline(fit: Vec<Point3>) -> PathPiece {
    PathPiece::Spline {
        fit,
        reversed: false,
    }
}

const TWISTED: Shape = Shape {
    twist: 0.5,
    end_scale: 1.25,
    ..Shape::PLAIN
};

/// Along a line and an arc the names are the exact sweep's own.
#[test]
fn along_a_line_and_an_arc() {
    let path = path(vec![PathPiece::Segs(vec![
        line(p3(0.0, 0.0), p3(10.0, 0.0)),
        PathSeg::Arc {
            a: p3(10.0, 0.0),
            centre: p3(10.0, 10.0),
            axis: Vec3::Z,
            angle: PI / 2.0,
        },
    ])]);
    let made = swept(&holed(), &path, Shape::PLAIN);
    assert_eq!(made.faces.basis, None);
    check(&made, &holed(), &path, Shape::PLAIN, &[1, 1]);
    apart(&made, 14);
    capped(&made, &path, Shape::PLAIN, BETWEEN);
}

/// A drawn spline is one piece, however many spans it is made of.
#[test]
fn along_a_smooth_spline() {
    let fit = vec![p3(0.0, 0.0), p3(10.0, 2.0), p3(20.0, -1.0), p3(30.0, 4.0)];
    let path = path(vec![spline(fit)]);
    let made = swept(&holed(), &path, Shape::PLAIN);
    check(&made, &holed(), &path, Shape::PLAIN, &[3]);
    apart(&made, 7);
    capped(&made, &path, Shape::PLAIN, BETWEEN);
}

/// Two holes: the second cut leaves the first one's names where they were.
#[test]
fn along_a_span_with_two_holes() {
    let mut loops = holed();
    loops[1] = outline(&[p2(-0.75, -0.75), p2(0.5, -0.75), p2(0.0, -0.25)]);
    loops.push(vec![Segment::circle(p2(0.0, 0.5), 0.25, Sense::Forward)]);
    let path = path(vec![PathPiece::Segs(vec![wave()])]);
    let made = swept(&loops, &path, Shape::PLAIN);
    check(&made, &loops, &path, Shape::PLAIN, &[1]);
    apart(&made, 8);
    capped(&made, &path, Shape::PLAIN, BETWEEN);
}

/// A wall that runs over a joint is named by the pieces on both sides of it.
#[test]
fn a_wall_over_two_pieces_is_named_by_each() {
    let on = line(p3(20.0, 6.0), p3(30.0, 6.0));
    let path = path(vec![PathPiece::Segs(vec![wave(), on])]);
    let made = swept(&holed(), &path, Shape::PLAIN);
    check(&made, &holed(), &path, Shape::PLAIN, &[1, 1]);
    let walls = &made.faces.faces.walls;
    assert_eq!(walls[0], walls[1]);
    assert_eq!(made.body.faces().count(), 9, "seven walls and two caps");
}

/// Past a corner each piece has walls of its own.
#[test]
fn along_a_spline_with_a_corner() {
    let path = path(vec![
        spline(vec![p3(0.0, 0.0), p3(10.0, 2.0), p3(20.0, 0.0)]),
        PathPiece::Polyline(vec![p3(20.0, 0.0), p3(20.0, 0.0), p3(30.0, 15.0)]),
    ]);
    let made = swept(&holed(), &path, Shape::PLAIN);
    check(&made, &holed(), &path, Shape::PLAIN, &[2, 1]);
    apart(&made, 14);
    capped(&made, &path, Shape::PLAIN, BETWEEN);
}

/// Four fit points round a square and back to the first.
fn ring() -> Vec<Point3> {
    let corners = [(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)];
    let mut fit: Vec<Point3> = corners.iter().map(|&(x, y)| p3(x, y)).collect();
    fit.push(p3(0.0, 0.0));
    fit
}

/// Round a closed path there are no caps. Its spans held one by one are pieces of their own, and
/// each names the walls that run all the way round.
#[test]
fn round_a_closed_path() {
    let drawn = path(vec![spline(ring())]);
    let made = swept(&holed(), &drawn, Shape::PLAIN);
    check(&made, &holed(), &drawn, Shape::PLAIN, &[4]);
    apart(&made, 7);
    assert!(made.faces.faces.start.is_empty() && made.faces.faces.end.is_empty());

    let held = path(vec![PathPiece::Segs(drawn.segs().unwrap())]);
    let made = swept(&holed(), &held, Shape::PLAIN);
    check(&made, &holed(), &held, Shape::PLAIN, &[1; 4]);
    assert_eq!(made.body.faces().count(), 7);
}

/// Round a closed path whose walls are cut at its joints (a square twisted round a stadium creases
/// where the straights meet the bends), wherever the path starts: on a straight, the pieces before
/// and after the start name one wall, but where the twist brings each side onto the next.
#[test]
fn round_a_closed_path_cut_at_its_joints() {
    let rho = 5.0;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let span = |c: [Point3; 4]| PathSeg::Bezier(SpaceBezier::cubic(c).unwrap());
    let straight = |a: Point3, b: Point3| span([a, a.lerp(b, 1.0 / 3.0), a.lerp(b, 2.0 / 3.0), b]);
    let quarter = |c: Point3, a: Vec3, b: Vec3| {
        let (from, to) = (c + a * rho, c + b * rho);
        span([from, from + b * h, to + a * h, to])
    };
    let (x, y) = (Vec3::X, Vec3::Y);
    let (c0, c1) = (p3(0.0, rho), p3(6.0, rho));
    let r = 1.2;
    let loops = [outline(&[p2(-r, -r), p2(r, -r), p2(r, r), p2(-r, r)])];
    for from in [0.0, 3.0] {
        let mut spans = vec![
            straight(p3(from, 0.0), p3(6.0, 0.0)),
            quarter(c1, y * -1.0, x),
            quarter(c1, x, y),
            straight(p3(6.0, 2.0 * rho), p3(0.0, 2.0 * rho)),
            quarter(c0, y, x * -1.0),
            quarter(c0, x * -1.0, y * -1.0),
        ];
        if from > 0.0 {
            spans.push(straight(p3(0.0, 0.0), p3(from, 0.0)));
        }
        let pieces = vec![1; spans.len()];
        let path = path(vec![PathPiece::Segs(spans)]);
        for turns in [1.0, 0.25] {
            let shape = Shape {
                twist: turns * 2.0 * PI,
                ..Shape::PLAIN
            };
            let made = swept(&loops, &path, shape);
            check(&made, &loops, &path, shape, &pieces);
            let walls = &made.faces.faces.walls;
            assert_eq!(walls[1], walls[2], "the two halves of a bend");
            assert_eq!(walls[4], walls[5], "the two halves of a bend");
            assert_ne!(walls[0], walls[1], "a straight and a bend");
            if from > 0.0 {
                assert_eq!(walls[0] == walls[6], turns == 1.0, "over the start");
            }
        }
    }
}

/// Turned a quarter round a closed path each side of a square lands on the next one. Its wall is
/// still the one that starts on it.
#[test]
fn round_a_closed_path_onto_the_next_side() {
    let square = |r: f64| outline(&[p2(-r, -r), p2(r, -r), p2(r, r), p2(-r, r)]);
    let loops = vec![square(1.5), square(0.75)];
    let shape = Shape {
        twist: PI / 2.0,
        ..Shape::PLAIN
    };
    let path = path(vec![spline(ring())]);
    let made = swept(&loops, &path, shape);
    check(&made, &loops, &path, shape, &[4]);
}

/// A twist and an end scale along a free-form path.
#[test]
fn along_a_span_twisted_and_scaled() {
    let on = line(p3(20.0, 6.0), p3(30.0, 6.0));
    let path = path(vec![PathPiece::Segs(vec![wave(), on])]);
    let made = swept(&holed(), &path, TWISTED);
    check(&made, &holed(), &path, TWISTED, &[1, 1]);
    capped(&made, &path, TWISTED, BETWEEN);
}

/// A twist along lines through a corner is skinned, and each line has its entry. A point drawn twice
/// makes no line and has none. Along one straight line the exact sweep's one entry for the whole path
/// stands for each piece of it.
#[test]
fn a_twist_along_lines() {
    let twist = Shape {
        twist: 0.5,
        ..Shape::PLAIN
    };
    let (a, b, c) = (p3(0.0, 0.0), p3(15.0, 0.0), p3(15.0, 15.0));
    let cornered = path(vec![PathPiece::Polyline(vec![a, b, b, c])]);
    let made = swept(&holed(), &cornered, twist);
    check(&made, &holed(), &cornered, twist, &[1, 1]);
    // the ramp onto the mitre reaches twice as far as the profile does, 3.6 of the 15 of a line,
    // and the walls are cut where it ends: two faces a segment, in the order of the path
    let walls = &made.faces.faces.walls;
    for (walls, from) in walls.iter().zip([a, b]) {
        for wall in walls.iter().flatten() {
            let Wall::Split { before, after } = *wall else {
                panic!("{wall:?}");
            };
            assert!(off(&made.body, &[before], from) < off(&made.body, &[after], from));
        }
    }
    assert_eq!(made.body.faces().count(), 30, "28 walls and two caps");

    let straight = path(vec![PathPiece::Polyline(vec![a, b, p3(30.0, 0.0)])]);
    let made = swept(&holed(), &straight, twist);
    assert_eq!(made.faces.stations, 0, "the exact sweep's");
    check(&made, &holed(), &straight, twist, &[1, 1]);
    assert_eq!(made.faces.faces.walls[0], made.faces.faces.walls[1]);
}

/// A rail straight above the path keeps the profile where the plain frame has it. Along lines that
/// run on smoothly the exact sweep builds the walls, each piece naming all of one; round a corner and
/// along a span they are skinned.
#[test]
fn by_a_rail() {
    let above = |points: &[Point3], degree: usize, knots: Vec<f64>| {
        let points = points.iter().map(|p| [p.x, p.y, 3.0]).collect();
        let knots = KnotVector::new(degree, knots).unwrap();
        Rail::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    };
    let lines = |to: Point3| [p3(0.0, 0.0), p3(15.0, 0.0), to];
    let (straight, turned) = (lines(p3(30.0, 0.0)), lines(p3(15.0, 15.0)));
    let two = |points: &[Point3; 3]| path(vec![PathPiece::Polyline(points.to_vec())]);
    let over = |points: &[Point3; 3]| above(points, 1, vec![0.0, 0.0, 1.0, 2.0, 2.0]);
    let wave_and_on = {
        let on = line(p3(20.0, 6.0), p3(35.0, 6.0));
        path(vec![PathPiece::Segs(vec![wave(), on])])
    };
    let along = [
        p3(0.0, 0.0),
        p3(8.0, 0.0),
        p3(12.0, 6.0),
        p3(20.0, 6.0),
        p3(25.0, 6.0),
        p3(30.0, 6.0),
        p3(35.0, 6.0),
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    for (path, rail, exact, pieces) in [
        (two(&straight), over(&straight), true, vec![1, 1]),
        (two(&turned), over(&turned), false, vec![1, 1]),
        (wave_and_on, above(&along, 3, knots), false, vec![1, 1]),
    ] {
        let frame = PathFrame::Railed {
            rails: Rails::One(rail),
            fit: RailFit::Scale,
        };
        let made = run(|cx| {
            let budget = &mut Budget::unlimited();
            sweep_point_path(&region(&holed()), &start(&path), &path, &frame, cx, budget)
        })
        .unwrap();
        assert_eq!(made.faces.stations == 0, exact);
        check(&made, &holed(), &path, Shape::PLAIN, &pieces);
    }
}

/// Two half turns of one helix: the exact sweep's one entry stands for each of them.
#[test]
fn along_a_helix_in_two_pieces() {
    let (radius, rise) = (10.0, 5.0 / (2.0 * PI));
    let half = |start: Point3, centre: Point3| Piece::Helix {
        centre,
        axis: UnitVec3::Z,
        start,
        angle: PI,
        rise,
    };
    let up = Vec3::Z * (rise * PI);
    let path = path(vec![PathPiece::Exact(vec![
        half(p3(radius, 0.0), Point3::ORIGIN),
        half(p3(-radius, 0.0) + up, Point3::ORIGIN + up),
    ])]);
    // off at the start along (0, radius, rise)
    let along = Vec3::new(0.0, radius, rise);
    let plane = Frame::new(p3(radius, 0.0), along, Vec3::X).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let made = run(|cx| {
        let budget = &mut Budget::unlimited();
        sweep_point_path(&region(&holed()), &plane, &path, &plain, cx, budget)
    })
    .unwrap();
    let faces = &made.faces.faces;
    assert_eq!(faces.walls.len(), 2);
    assert_eq!(faces.walls[0], faces.walls[1]);
    let named = faces.walls.iter().flatten().flatten().flat_map(Wall::faces);
    let named: BTreeSet<FaceId> = named
        .chain(faces.start.clone())
        .chain(faces.end.clone())
        .collect();
    assert_eq!(named, made.body.faces().map(scx_brep::Face::id).collect());
}

/// An open chain has no caps, and its walls are named the same way, round a corner too.
#[test]
fn an_open_chain() {
    let points = [p2(-1.5, -1.0), p2(1.5, -1.25), p2(1.0, 1.5)];
    let chain: Vec<Segment> = points
        .windows(2)
        .map(|w| Segment::line(w[0], w[1]))
        .collect();
    let on = PathPiece::Polyline(vec![p3(20.0, 6.0), p3(30.0, 21.0)]);
    let smooth = path(vec![PathPiece::Segs(vec![wave()])]);
    let cornered = path(vec![PathPiece::Segs(vec![wave()]), on]);
    for (path, pieces) in [(smooth, vec![1]), (cornered, vec![1, 1])] {
        for drawn in [chain.clone(), back(&chain)] {
            let held = Polycurve::new(drawn.clone(), Document::default().resolution()).unwrap();
            let plain = PathFrame::Shaped(Shape::PLAIN);
            let made = run(|cx| {
                let budget = &mut Budget::unlimited();
                sweep_point_path_open(&held, &start(&path), &path, &plain, cx, budget)
            })
            .unwrap();
            check(&made, &[drawn], &path, Shape::PLAIN, &pieces);
            apart(&made, 2 * pieces.len());
            assert!(made.faces.faces.start.is_empty() && made.faces.faces.end.is_empty());
        }
    }
}

/// The numbers are the caller's whichever way a loop is drawn, and with the profile's plane facing
/// back along the path.
#[test]
fn a_loop_drawn_the_other_way_round() {
    let corner = PathPiece::Polyline(vec![p3(20.0, 6.0), p3(30.0, 21.0)]);
    for (path, pieces) in [
        (path(vec![PathPiece::Segs(vec![wave()])]), vec![1]),
        (
            path(vec![PathPiece::Segs(vec![wave()]), corner]),
            vec![1, 1],
        ),
        (path(vec![spline(ring())]), vec![4]),
    ] {
        for turned in [[true, false], [false, true], [true, true]] {
            let mut loops = holed();
            for (l, turned) in loops.iter_mut().zip(turned) {
                if turned {
                    *l = back(l);
                }
            }
            let made = swept(&loops, &path, Shape::PLAIN);
            check(&made, &loops, &path, Shape::PLAIN, &pieces);
        }
        // y the other way in a plane facing back: the same points for (x, -y)
        let plane = start(&path);
        let facing = Frame::new(plane.origin(), plane.z().as_vec() * -1.0, Vec3::Z).unwrap();
        let over = |s: &Segment| {
            let flip = |q: Point2| p2(q.x, -q.y);
            Segment::line(flip(s.start()), flip(s.end()))
        };
        let mirrored: Vec<Vec<Segment>> = holed()
            .iter()
            .map(|l| l.iter().map(over).collect())
            .collect();
        let plain = PathFrame::Shaped(Shape::PLAIN);
        let made = run(|cx| {
            let budget = &mut Budget::unlimited();
            sweep_point_path(&region(&mirrored), &facing, &path, &plain, cx, budget)
        })
        .unwrap();
        check(&made, &holed(), &path, Shape::PLAIN, &pieces);
    }
}

/// Lines in one line make one wall, which each of them names. The loop starts inside the run.
#[test]
fn the_lines_of_one_side_name_its_wall() {
    let sides = [
        p2(0.0, -1.0),
        p2(1.0, -1.0),
        p2(1.0, 1.0),
        p2(-1.0, 1.0),
        p2(-1.0, -1.0),
        p2(-0.5, -1.0),
    ];
    let path = path(vec![PathPiece::Segs(vec![wave()])]);
    for loops in [vec![outline(&sides)], vec![back(&outline(&sides))]] {
        let made = swept(&loops, &path, Shape::PLAIN);
        check(&made, &loops, &path, Shape::PLAIN, &[1]);
        assert_eq!(made.body.faces().count(), 6, "four walls and two caps");
    }
}

/// A free-form side drawn in two pieces that are asked to be one makes one wall, which both name.
/// The loop starts between the two, so its first segment goes on its last.
#[test]
fn the_pieces_of_a_joined_side_name_its_wall() {
    // the cubic (1, 1), (0.5, 2), (-0.5, 2), (-1, 1) halved at (0, 1.75)
    let cubic = |start, c1, c2, end| Segment::Cubic { start, c1, c2, end };
    let (a, b) = (p2(-1.0, -1.0), p2(1.0, -1.0));
    let (top, left, right) = (p2(0.0, 1.75), p2(-1.0, 1.0), p2(1.0, 1.0));
    let drawn = vec![
        cubic(top, p2(-0.375, 1.75), p2(-0.75, 1.5), left),
        Segment::line(left, a),
        Segment::line(a, b),
        Segment::line(b, right),
        cubic(right, p2(0.75, 1.5), p2(0.375, 1.75), top),
    ];
    let joins = vec![vec![true, false, false, false, false]];
    let on = PathPiece::Polyline(vec![p3(20.0, 6.0), p3(30.0, 21.0)]);
    for (path, pieces) in [
        (path(vec![PathPiece::Segs(vec![wave()])]), vec![1]),
        (path(vec![PathPiece::Segs(vec![wave()]), on]), vec![1, 1]),
        (path(vec![spline(ring())]), vec![4]),
    ] {
        // the other way round the first segment still goes on the last
        for loops in [vec![drawn.clone()], vec![back(&drawn)]] {
            let plain = PathFrame::Shaped(Shape::PLAIN);
            let made = run(|cx| {
                let budget = &mut Budget::unlimited();
                sweep_point_path_with(
                    &region(&loops),
                    &joins,
                    &start(&path),
                    &path,
                    &plain,
                    SweepFold::Refuse,
                    cx,
                    budget,
                )
            })
            .unwrap();
            check(&made, &loops, &path, Shape::PLAIN, &pieces);
            for walls in &made.faces.faces.walls {
                let walls = &walls[0];
                assert_eq!(walls[0], walls[4]);
                let own: BTreeSet<FaceId> = walls.iter().flat_map(Wall::faces).collect();
                assert_eq!(own.len(), 4);
            }
        }
    }
}

/// A circle is one wall, a scale that makes an ellipse of it or not. Leaning past square under an
/// end scale it is held as two halves.
#[test]
fn a_circle_is_one_wall() {
    let loops = vec![vec![Segment::circle(Point2::ORIGIN, 1.0, Sense::Reversed)]];
    let path = path(vec![PathPiece::Segs(vec![wave()])]);
    for shape in [Shape::PLAIN, TWISTED] {
        let made = swept(&loops, &path, shape);
        check(&made, &loops, &path, shape, &[1]);
        apart(&made, 1);
    }
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(1.0, 0.25, 0.0), Vec3::Z).unwrap();
    let scaled = PathFrame::Shaped(Shape {
        end_scale: 1.25,
        ..Shape::PLAIN
    });
    let made = run(|cx| {
        let budget = &mut Budget::unlimited();
        sweep_point_path(&region(&loops), &plane, &path, &scaled, cx, budget)
    })
    .unwrap();
    apart(&made, 1);
}

/// An end that shrinks to a point has no cap, and the faces of its stretch and of the rest are both
/// the segment's.
#[test]
fn an_end_that_shrinks_to_a_point() {
    let loops = vec![holed().remove(0)];
    let path = path(vec![PathPiece::Segs(vec![wave()])]);
    let taper = SweepEnd::Taper {
        length: Length::from_mm(4.0),
    };
    for (ends, caps) in [
        ([taper, SweepEnd::Square], [0, 1]),
        ([SweepEnd::Square, taper], [1, 0]),
        ([taper, taper], [0, 0]),
    ] {
        let plain = PathFrame::Shaped(Shape::PLAIN);
        let made = run(|cx| {
            let budget = &mut Budget::unlimited();
            sweep_point_path_ended(
                &region(&loops),
                &start(&path),
                &path,
                &plain,
                ends,
                cx,
                budget,
            )
        })
        .unwrap();
        check(&made, &loops, &path, Shape::PLAIN, &[1]);
        let faces = &made.faces.faces;
        assert_eq!([faces.start.len(), faces.end.len()], caps);
        // the face at the start of the path comes first
        for wall in &faces.walls[0][0] {
            let far = |f: FaceId| off(&made.body, &[f], p3(0.0, 0.0));
            let own = wall.faces();
            assert!(own.len() > 1 && own.windows(2).all(|w| far(w[0]) < far(w[1])));
        }
    }
}

/// A leaning profile's walls are cut across at the joint where the path starts to bend, and each
/// piece names its own side of the cut.
#[test]
fn walls_cut_across_at_a_joint() {
    // the middle span is straight up to (10, 0) and then bends at once
    let bend = [p3(10.0, 0.0), p3(15.0, 0.0), p3(20.0, 5.0), p3(20.0, 12.0)];
    let path = path(vec![PathPiece::Segs(vec![
        line(p3(0.0, 0.0), p3(10.0, 0.0)),
        PathSeg::Bezier(SpaceBezier::cubic(bend).unwrap()),
    ])]);
    let loops = [outline(&[
        p2(-1.0, -1.0),
        p2(1.0, -1.0),
        p2(1.0, 1.0),
        p2(-1.0, 1.0),
    ])];
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(1.0, 0.5, 0.0), Vec3::Z).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let made: Result<Made<PathSwept>, PathSweepCause> = run(|cx| {
        let budget = &mut Budget::unlimited();
        sweep_point_path_with(
            &region(&loops),
            &[],
            &plane,
            &path,
            &plain,
            SweepFold::Refuse,
            cx,
            budget,
        )
    });
    let made = made.unwrap();
    apart(&made, 8);
    assert_eq!(made.body.faces().count(), 10);
    // the walls along the line lie over it, the others past its end
    for (piece, at) in [p3(5.0, 0.0), p3(18.0, 5.0)].into_iter().enumerate() {
        for s in 0..4 {
            let far =
                |piece: usize| off(&made.body, &made.faces.faces.walls[piece][0][s].faces(), at);
            assert!(far(piece) < far(1 - piece), "piece {piece} side {s}");
        }
    }
}

/// Where a drawing's point goes in the path's plane.
type Place = fn(f64, f64) -> (f64, f64);

/// `points` moved in the path's plane by `at`.
fn moved(at: Place, points: &[(f64, f64)]) -> Vec<Point3> {
    let to = |&(x, y): &(f64, f64)| {
        let (x, y) = at(x, y);
        p3(x, y)
    };
    points.iter().map(to).collect()
}

/// Walks each piece of a path without corners from end to end: the faces named for a segment hold
/// its middle all the way, one after another in the order they are named, and each of them has a part
/// of the piece. Round a closed path whose one piece starts on a wall, that wall comes first and once
/// more at the end.
fn in_order(
    made: &Made<PathSwept>,
    loops: &[Vec<Segment>],
    path: &PointPath,
    shape: Shape,
    pieces: &[usize],
) {
    let segs = path.segs().unwrap();
    let lengths: Vec<f64> = segs.iter().map(|s| s.length().unwrap()).collect();
    let total: f64 = lengths.iter().sum();
    let faces = &made.faces.faces;
    let (mut from, mut seg) = (0.0, 0);
    for (piece, &n) in pieces.iter().enumerate() {
        let own: f64 = lengths[seg..seg + n].iter().sum::<f64>() / total;
        for (l, segments) in loops.iter().enumerate() {
            for (s, segment) in segments.iter().enumerate() {
                let named = faces.walls[piece][l][s].faces();
                let mut seen: Vec<usize> = Vec::new();
                for i in 0..16 {
                    let u = from + own * (f64::from(i) + 0.5) / 16.0;
                    let at = stands(path, shape, middle(segment), u);
                    let of = |f: &FaceId| off(&made.body, &[*f], at);
                    let near = (0..named.len())
                        .min_by(|&a, &b| of(&named[a]).total_cmp(&of(&named[b])))
                        .unwrap();
                    assert!(
                        of(&named[near]) < NEAR,
                        "piece {piece} loop {l} segment {s} at {u}"
                    );
                    if seen.last() != Some(&near) {
                        seen.push(near);
                    }
                }
                if seen.len() > 1 && seen.last() == Some(&0) {
                    seen.pop();
                }
                let all: Vec<usize> = (0..named.len()).collect();
                assert_eq!(seen, all, "piece {piece} loop {l} segment {s}");
            }
        }
        from += own;
        seg += n;
    }
}

/// A closed spline alike on both sides of its start, where its walls run on, and bending otherwise at
/// each fit point, where a twist creases them. It is one piece, whose walls are named from the one
/// over the start on: turned and mirrored, drawn from either end, and with a loop drawn either way.
#[test]
fn a_wall_over_the_start_of_a_closed_piece_comes_first() {
    let drop = [
        (0.0, 0.0),
        (15.0, 3.0),
        (18.0, 15.0),
        (0.0, 24.0),
        (-18.0, 15.0),
        (-15.0, 3.0),
        (0.0, 0.0),
    ];
    let shape = Shape {
        twist: 2.0 * PI,
        ..Shape::PLAIN
    };
    let as_drawn: Place = |x, y| (x, y);
    let turned: Place = |x, y| (0.6 * x - 0.8 * y + 3.0, 0.8 * x + 0.6 * y - 7.0);
    let mirrored: Place = |x, y| (x, -y);
    // the hole's cut is most of the work: one case has it
    let bored = holed();
    let (given, other) = (vec![bored[0].clone()], vec![back(&bored[0])]);
    let mut most = 0;
    for (place, reversed, loops) in [
        (as_drawn, false, &given),
        (turned, true, &bored),
        (mirrored, false, &other),
        (as_drawn, true, &other),
    ] {
        let drawn = path(vec![PathPiece::Spline {
            fit: moved(place, &drop),
            reversed,
        }]);
        let made = swept(loops, &drawn, shape);
        check(&made, loops, &drawn, shape, &[6]);
        in_order(&made, loops, &drawn, shape, &[6]);
        most = most.max(made.faces.faces.walls[0][0][0].faces().len());
    }
    assert!(most > 1, "no wall is cut inside the piece");
}

/// The same drawing with every side and every line of the path held as a span is named alike.
#[test]
fn lines_held_as_spans_are_named_alike() {
    let cubic = |s: &Segment| {
        let (a, b) = (s.start(), s.end());
        let on = |t: f64| p2(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y));
        Segment::Cubic {
            start: a,
            c1: on(1.0 / 3.0),
            c2: on(2.0 / 3.0),
            end: b,
        }
    };
    let corners = [p3(0.0, 0.0), p3(20.0, 0.0), p3(20.0, 15.0), p3(40.0, 15.0)];
    let spans = corners.windows(2).map(|w| {
        let on = |t: f64| w[0].lerp(w[1], t);
        PathSeg::Bezier(SpaceBezier::cubic([w[0], on(1.0 / 3.0), on(2.0 / 3.0), w[1]]).unwrap())
    });
    let held = path(vec![PathPiece::Segs(spans.collect())]);
    let drawn = path(vec![PathPiece::Polyline(corners.to_vec())]);
    let plain = holed();
    let soft: Vec<Vec<Segment>> = plain
        .iter()
        .map(|l| l.iter().map(cubic).collect())
        .collect();
    for path in [&drawn, &held] {
        for loops in [&plain, &soft] {
            let made = swept(loops, path, Shape::PLAIN);
            check(&made, loops, path, Shape::PLAIN, &[1, 1, 1]);
            apart(&made, 21);
            capped(&made, path, Shape::PLAIN, BETWEEN);
        }
    }
}

/// Where a twist creases the walls at a joint the skin is cut across every one of them, and each
/// piece names the faces over it alone: a closed outline drawn either way, and an open chain.
#[test]
fn a_wall_cut_at_a_joint_is_named_by_each_piece_for_its_own_part() {
    let on = line(p3(20.0, 6.0), p3(35.0, 6.0));
    let path = path(vec![PathPiece::Segs(vec![wave(), on])]);
    let shape = Shape {
        twist: PI,
        ..Shape::PLAIN
    };
    let outline = holed().swap_remove(0);
    for loops in [vec![outline.clone()], vec![back(&outline)]] {
        let made = swept(&loops, &path, shape);
        check(&made, &loops, &path, shape, &[1, 1]);
        in_order(&made, &loops, &path, shape, &[1, 1]);
        apart(&made, 8);
    }
    for drawn in [outline[..2].to_vec(), back(&outline[..2])] {
        let held = Polycurve::new(drawn.clone(), Document::default().resolution()).unwrap();
        let frame = PathFrame::Shaped(shape);
        let made = run(|cx| {
            let budget = &mut Budget::unlimited();
            sweep_point_path_open(&held, &start(&path), &path, &frame, cx, budget)
        })
        .unwrap();
        check(&made, std::slice::from_ref(&drawn), &path, shape, &[1, 1]);
        in_order(&made, &[drawn], &path, shape, &[1, 1]);
        apart(&made, 4);
    }
}

/// One straight side of the outline and of the hole drawn in many lines: each line names its side's
/// wall, either way round, and what is paid grows no faster than the lines do.
#[test]
fn a_side_of_many_lines_is_named_at_a_cost_that_grows_with_them() {
    let path = path(vec![PathPiece::Segs(vec![wave()])]);
    let drawn = |n: u32, half: f64| {
        let on = |k: u32| half * (2.0 * f64::from(k) / f64::from(n) - 1.0);
        let mut points: Vec<Point2> = (0..=n).map(|k| p2(on(k), -half)).collect();
        points.extend([p2(half, half), p2(-half, half)]);
        outline(&points)
    };
    let cost = |n: u32| {
        let given = vec![drawn(n, 1.5), drawn(n, 0.5)];
        let other: Vec<Vec<Segment>> = given.iter().map(|l| back(l)).collect();
        let costs = [&given, &other].map(|loops| {
            let mut budget = Budget::unlimited();
            let plain = PathFrame::Shaped(Shape::PLAIN);
            let plane = start(&path);
            let made =
                run(|cx| sweep_point_path(&region(loops), &plane, &path, &plain, cx, &mut budget))
                    .unwrap();
            check(&made, loops, &path, Shape::PLAIN, &[1]);
            assert_eq!(made.body.faces().count(), 10, "eight walls and two caps");
            budget.used()
        });
        assert_eq!(costs[0], costs[1]);
        costs[0]
    };
    let [a, b, c] = [16, 64, 256].map(cost);
    assert!(a < b && b < c, "{a} {b} {c}");
    assert!(c - b <= 4 * (b - a) + 64, "{a} {b} {c}");
}

/// On a path of 100 m an end begins to shrink 0.00006 mm before a joint, just far enough from it not
/// to begin there. The piece before the joint names the shrinking wall too, for the hair of it that
/// is over that piece; where the end begins at the joint it does not.
#[test]
fn a_cut_a_hair_before_a_joint_is_named_by_both_pieces() {
    let loops = vec![holed().swap_remove(0)];
    let (half, hair) = (50_000.0, 6.0e-5);
    let to = [0.0, half, 2.0 * half].map(|x| p3(x, 0.0));
    let path = path(vec![PathPiece::Polyline(to.to_vec())]);
    for past in [hair, 0.0] {
        let taper = SweepEnd::Taper {
            length: Length::from_mm(half + past),
        };
        let plain = PathFrame::Shaped(Shape::PLAIN);
        let made = run(|cx| {
            let budget = &mut Budget::unlimited();
            sweep_point_path_ended(
                &region(&loops),
                &start(&path),
                &path,
                &plain,
                [SweepEnd::Square, taper],
                cx,
                budget,
            )
        })
        .unwrap();
        assert_eq!(made.body.faces().count(), 9, "eight walls and a cap");
        let walls = &made.faces.faces.walls;
        for (before, after) in walls[0][0].iter().zip(&walls[1][0]) {
            let (before, after) = (before.faces(), after.faces());
            assert_eq!(after.len(), 1, "{after:?}");
            assert_eq!(before.len(), if past > 0.0 { 2 } else { 1 }, "{before:?}");
            assert_eq!(before.last() == after.last(), past > 0.0);
        }
    }
}
