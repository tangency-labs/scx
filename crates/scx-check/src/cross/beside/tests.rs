// Written for solidcorex. Apache-2.0.
//! Which sides of a ball and its wall [`sides`] proves clear, on faces whose reach is known.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Sphere, Surface};

use super::sides;

/// The wall's axis and two directions square to it: no axes of the world.
const X: Vec3 = Vec3::new(0.6, 0.8, 0.0);
const Y: Vec3 = Vec3::new(-0.224, 0.168, 0.96);
const Z: Vec3 = Vec3::new(0.768, -0.576, 0.28);
const R: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vertex(d: &mut Draft, p: Point3) -> VertexId {
    d.add_vertex(VertexRecord::new(p)).unwrap()
}

fn edge(d: &mut Draft, curve: Curve, to: f64, ends: [VertexId; 2]) -> EdgeId {
    let interval = Extent1d::new(0.0, to).unwrap();
    d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
        .unwrap()
}

/// The circle about `Z` through `p`, starting there.
fn about(p: Point3) -> Curve {
    let c = Point3::ORIGIN + Z * p.to_vec().dot(Z);
    let frame = Frame::new(c, Z, p - c).unwrap();
    Curve::Circle(Circle::new(frame, mm((p - c).length()), Sense::Forward).unwrap())
}

/// One face on `surface` inside `uses`.
fn sheet(mut d: Draft, surface: Surface, uses: Vec<(EdgeId, Sense)>) -> Brep {
    let doc = Document::default();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
    d.add_face(FaceRecord::new(surface, [shell, shell], loops))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A quarter of the wall at `R` from the origin with the half angle `half`, from `low` to `high`
/// along it from the origin's foot.
fn wall(half: f64, [low, high]: [f64; 2]) -> Brep {
    let (sin, cos) = (fmath::sin(half), fmath::cos(half));
    let on = |at: f64, s: f64| {
        let (rho, h) = (R * cos + s * sin, s * cos - R * sin);
        Point3::ORIGIN + (X * fmath::cos(at) + Y * fmath::sin(at)) * rho + Z * h
    };
    let mut d = Draft::new();
    let [a, b] = [0.0, FRAC_PI_2].map(|at| vertex(&mut d, on(at, low)));
    let [p, q] = [0.0, FRAC_PI_2].map(|at| vertex(&mut d, on(at, high)));
    let line = |d: &mut Draft, at: f64, ends: [VertexId; 2]| {
        let (s, t) = (on(at, low), on(at, high));
        edge(d, Curve::Line(Line::new(s, t - s).unwrap()), 1.0, ends)
    };
    let (f, v) = (Sense::Forward, Sense::Reversed);
    let uses = vec![
        (edge(&mut d, about(on(0.0, low)), FRAC_PI_2, [a, b]), f),
        (line(&mut d, FRAC_PI_2, [b, q]), f),
        (edge(&mut d, about(on(0.0, high)), FRAC_PI_2, [p, q]), v),
        (line(&mut d, 0.0, [a, p]), v),
    ];
    // No seam of the chart on the face.
    let frame = Frame::new(Point3::ORIGIN - Z * (R * sin), Z, -Y).unwrap();
    let surface = if half == 0.0 {
        Surface::Cylinder(Cylinder::new(frame, mm(R), f).unwrap())
    } else {
        Surface::Cone(Cone::new(frame, mm(R * cos), half, f).unwrap())
    };
    sheet(d, surface, uses)
}

/// The ball about the origin on a chart with this axis and start.
fn ball(z: Vec3, x: Vec3) -> Surface {
    let chart = Frame::new(Point3::ORIGIN, z, x).unwrap();
    Surface::Sphere(Sphere::new(chart, mm(R), Sense::Forward).unwrap())
}

/// The ball's point at the angle `at` about `Z` and the latitude `up`.
fn on_ball(at: f64, up: f64) -> Point3 {
    let out = X * fmath::cos(at) + Y * fmath::sin(at);
    Point3::ORIGIN + (out * fmath::cos(up) + Z * fmath::sin(up)) * R
}

/// The great circle from `p` toward `q`, a quarter turn on.
fn great(p: Vec3, q: Vec3) -> Curve {
    let frame = Frame::new(Point3::ORIGIN, p.cross(q), p).unwrap();
    Curve::Circle(Circle::new(frame, mm(R), Sense::Forward).unwrap())
}

/// A quarter of the ball's belt, from the latitude `low` to `high`.
fn belt([low, high]: [f64; 2]) -> Brep {
    let mut d = Draft::new();
    let [a, b] = [0.0, FRAC_PI_2].map(|at| vertex(&mut d, on_ball(at, low)));
    let [p, q] = [0.0, FRAC_PI_2].map(|at| vertex(&mut d, on_ball(at, high)));
    let up = |d: &mut Draft, at: f64, ends: [VertexId; 2]| {
        let start = on_ball(at, low).to_vec();
        edge(d, great(start, Z * R), high - low, ends)
    };
    let (f, v) = (Sense::Forward, Sense::Reversed);
    let uses = vec![
        (edge(&mut d, about(on_ball(0.0, low)), FRAC_PI_2, [a, b]), f),
        (up(&mut d, FRAC_PI_2, [b, q]), f),
        (
            edge(&mut d, about(on_ball(0.0, high)), FRAC_PI_2, [p, q]),
            v,
        ),
        (up(&mut d, 0.0, [a, p]), v),
    ];
    // No pole and no seam of the chart on the face.
    sheet(d, ball(X - Y, -(X + Y)), uses)
}

/// All of the ball above the latitude -1, round its upper end, on a chart whose axis leans to `Z`.
fn bowl() -> Brep {
    let mut d = Draft::new();
    let (low, lean) = (-1.0, 0.2);
    let up = Z * fmath::cos(lean) - Y * fmath::sin(lean);
    // The ring's vertex on the chart's seam, the half plane of its axis toward `X`.
    let at = fmath::asin(fmath::tan(low) * -fmath::tan(lean));
    let start = on_ball(at, low);
    let a = vertex(&mut d, start);
    let n = vertex(&mut d, Point3::ORIGIN + up * R);
    let ring = edge(&mut d, about(start), TAU, [a, a]);
    let along = fmath::acos(start.to_vec().dot(up) / R);
    let seam = edge(&mut d, great(start.to_vec(), up), along, [a, n]);
    let pole = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [n, n]))
        .unwrap();
    let (f, v) = (Sense::Forward, Sense::Reversed);
    let uses = vec![(ring, f), (seam, f), (pole, f), (seam, v)];
    sheet(d, ball(up, X), uses)
}

/// Whether the circles a hair below the touch and a hair above it are cleared.
fn cleared(wall: &Brep, ball: &Brep, half: f64) -> [bool; 2] {
    let faces = [wall, ball].map(|b| b.faces().next().unwrap());
    let ask = |faces| {
        let mut budget = Budget::new(1 << 20);
        let read = sides(faces, (1e-5, 1e-5, R), &mut budget, &Stop::new());
        let read = read.unwrap_or_else(|h| panic!("{h:?}"));
        [-1e-3, 1e-3].map(|s| {
            let (sin, cos) = (fmath::sin(half), fmath::cos(half));
            let p = X * (R * cos + s * sin) + Z * (s * cos - R * sin);
            read.as_ref()
                .is_some_and(|k| k.clears(&about(Point3::ORIGIN + p)))
        })
    };
    let [a, b] = faces;
    let read = ask([a, b]);
    assert_eq!(read, ask([b, a]));
    read
}

/// A wall clears the side it ends short of, to within the allowance, wherever the ball's face lies,
/// and the side it goes on into keeps its circle.
#[test]
fn a_wall_clears_the_side_it_does_not_reach_into() {
    let whole = belt([-1.0, 1.0]);
    for half in [0.0, 0.3, -0.3] {
        for (over, clear) in [
            (-1.0, true),
            (0.0, true),
            (5e-6, true),
            (2e-5, false),
            (2e-3, false),
        ] {
            let up = cleared(&wall(half, [-2.0, over]), &whole, half);
            assert_eq!(up, [false, clear], "{half} {over}");
            let down = cleared(&wall(half, [-over, 2.0]), &whole, half);
            assert_eq!(down, [clear, false], "{half} {over}");
        }
    }
}

/// A ball's face clears the side it ends short of as a wall does, and one whose rim is below the
/// plane clears nothing above it where it goes round the ball's upper end.
#[test]
fn a_ball_face_clears_the_side_it_does_not_reach_into() {
    for half in [0.0, 0.3, -0.3] {
        let long = wall(half, [-2.0, 2.0]);
        let foot = -half;
        for (past, clear) in [(0.0, true), (1e-6, true), (4e-6, false), (4e-4, false)] {
            let up = cleared(&long, &belt([-1.0, foot + past]), half);
            assert_eq!(up, [false, clear], "{half} {past}");
            let down = cleared(&long, &belt([foot - past, 1.0]), half);
            assert_eq!(down, [clear, false], "{half} {past}");
        }
        assert_eq!(cleared(&long, &bowl(), half), [false; 2], "{half}");
    }
}
