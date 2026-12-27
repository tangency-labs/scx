// Written for solidcorex. Apache-2.0.
//! A ball and the wall it is inscribed in, a cylinder's or a cone's, meeting along the edge they
//! touch on, the ball a hair past the wall (row `PF10201`): the surfaces cross in two circles to
//! either side of the edge, and the pair is clean for little work. A wall that comes back over the
//! edge crosses the ball there, and is found at any depth.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, faces_cross};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Sphere, Surface};

/// The axis of the wall and two directions square to it: no axes of the world.
const X: Vec3 = Vec3::new(0.6, 0.8, 0.0);
const Y: Vec3 = Vec3::new(-0.224, 0.168, 0.96);
const Z: Vec3 = Vec3::new(0.768, -0.576, 0.28);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A quarter turn of a wall of half angle `half` (a cylinder's is zero) and the ball beyond it.
struct Joint {
    /// The distance of the wall from the ball's centre, on its axis.
    r: f64,
    half: f64,
    /// How far the ball stands past the wall.
    past: f64,
    /// How far over the edge the wall comes back, if it does, and the angle it comes round to: the
    /// edge runs from 0 to a quarter turn.
    back: Option<(f64, f64)>,
    /// Whether the ball's chart leans to the wall's axis, as a corner ball's does.
    leaning: bool,
}

impl Joint {
    /// The point at the angle `at` round the axis, `s` along the wall from the edge, midway
    /// between the ball and the wall.
    fn on_wall(&self, at: f64, s: f64) -> Point3 {
        let (sin, cos) = (fmath::sin(self.half), fmath::cos(self.half));
        let r = self.r + 0.5 * self.past;
        let (rho, h) = (r * cos + s * sin, s * cos - r * sin);
        Point3::ORIGIN + (X * fmath::cos(at) + Y * fmath::sin(at)) * rho + Z * h
    }

    fn body(&self) -> Brep {
        let doc = Document::default();
        // The joint stands off both surfaces by half of `past`, which may be more than half the
        // resolution: past what a pcurve is written for under it, and under it all the same.
        let coarse = Document::with_resolution(Resolution::new(mm(1e-4)).unwrap());
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p: Point3| d.add_vertex(VertexRecord::new(p)).unwrap();
        let edge = |d: &mut Draft, curve: Curve, to: f64, ends: [VertexId; 2]| -> EdgeId {
            let interval = Extent1d::new(0.0, to).unwrap();
            d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap()
        };
        // Round the axis from `a` to `b`, `s` along the wall.
        let round = |d: &mut Draft, [a, b]: [f64; 2], s: f64, ends: [VertexId; 2]| {
            let p = self.on_wall(a, s);
            let c = Point3::ORIGIN + Z * p.to_vec().dot(Z);
            let frame = Frame::new(c, Z, p - c).unwrap();
            let circle = Circle::new(frame, mm((p - c).length()), Sense::Forward).unwrap();
            edge(d, Curve::Circle(circle), b - a, ends)
        };
        let line = |d: &mut Draft, a: VertexId, b: VertexId| {
            let (p, q) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
            edge(d, Curve::Line(Line::new(p, q - p).unwrap()), 1.0, [a, b])
        };
        let quarter = core::f64::consts::FRAC_PI_2;
        let (far, up) = (0.6 * self.r, 0.4 * self.r);
        let [a, b] = [0.0, quarter].map(|at| vertex(&mut d, self.on_wall(at, 0.0)));
        let joint = round(&mut d, [0.0, quarter], 0.0, [a, b]);
        // The ball's face: from the joint up two meridians, short of the pole.
        let r = self.r + 0.5 * self.past;
        let high = 1.0;
        let [ta, tb] = [0.0, quarter].map(|at| {
            let out = X * fmath::cos(at) + Y * fmath::sin(at);
            let p = Point3::ORIGIN + (out * fmath::cos(high) + Z * fmath::sin(high)) * r;
            vertex(&mut d, p)
        });
        let meridian = |d: &mut Draft, at: f64, from: VertexId, top: VertexId| {
            let out = X * fmath::cos(at) + Y * fmath::sin(at);
            let start = self.on_wall(at, 0.0) - Point3::ORIGIN;
            let frame = Frame::new(Point3::ORIGIN, out.cross(Z), start).unwrap();
            let circle = Circle::new(frame, mm(r), Sense::Forward).unwrap();
            edge(d, Curve::Circle(circle), high + self.half, [from, top])
        };
        let (m0, m1) = (
            meridian(&mut d, 0.0, a, ta),
            meridian(&mut d, quarter, b, tb),
        );
        let lid = {
            let frame = Frame::new(Point3::ORIGIN + Z * (r * fmath::sin(high)), Z, X).unwrap();
            let circle = Circle::new(frame, mm(r * fmath::cos(high)), Sense::Forward).unwrap();
            edge(&mut d, Curve::Circle(circle), quarter, [ta, tb])
        };
        let (f, v) = (Sense::Forward, Sense::Reversed);
        // No pole and no seam of either chart is on the face.
        let chart = if self.leaning {
            Frame::new(Point3::ORIGIN, X - Y, -(X + Y)).unwrap()
        } else {
            Frame::new(Point3::ORIGIN, Z, -Y).unwrap()
        };
        let ball = Surface::Sphere(Sphere::new(chart, mm(self.r + self.past), f).unwrap());
        let low = round_wall(self);
        let mut uses = Vec::new();
        if let Some((back, to)) = self.back {
            let from = -0.5;
            let v3 = |d: &mut Draft, at, s| vertex(d, self.on_wall(at, s));
            let (p, q) = (v3(&mut d, from, -far), v3(&mut d, quarter, -far));
            let (s, t) = (v3(&mut d, 0.0, back), v3(&mut d, to, back));
            let (x, y) = (v3(&mut d, to, up), v3(&mut d, from, up));
            uses.push((round(&mut d, [from, quarter], -far, [p, q]), f));
            uses.push((line(&mut d, q, b), f));
            uses.push((joint, v));
            uses.push((line(&mut d, a, s), f));
            uses.push((round(&mut d, [0.0, to], back, [s, t]), f));
            uses.push((line(&mut d, t, x), f));
            uses.push((round(&mut d, [from, to], up, [y, x]), v));
            uses.push((line(&mut d, y, p), f));
        } else {
            let [p, q] = [0.0, quarter].map(|at| vertex(&mut d, self.on_wall(at, -far)));
            uses.push((round(&mut d, [0.0, quarter], -far, [p, q]), f));
            uses.push((line(&mut d, q, b), f));
            uses.push((joint, v));
            uses.push((line(&mut d, a, p), f));
        }
        for (surface, uses) in [
            (ball, vec![(joint, f), (m1, f), (lid, v), (m0, v)]),
            (low, uses),
        ] {
            let loops = d.exact_loops(&surface, &[uses], &coarse).unwrap();
            d.add_face(FaceRecord::new(surface, [shell, shell], loops))
                .unwrap();
        }
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }
}

/// The wall's surface, its seam off the face.
fn round_wall(j: &Joint) -> Surface {
    let (sin, cos) = (fmath::sin(j.half), fmath::cos(j.half));
    let frame = Frame::new(Point3::ORIGIN - Z * (j.r * sin), Z, -Y).unwrap();
    let r = mm(j.r * cos);
    if j.half == 0.0 {
        Surface::Cylinder(Cylinder::new(frame, r, Sense::Forward).unwrap())
    } else {
        Surface::Cone(Cone::new(frame, r, j.half, Sense::Forward).unwrap())
    }
}

/// The crossings found, and the work it took.
fn found(b: &Brep) -> (Findings, u64) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = faces_cross(b, &mut cx).unwrap();
    (f, scratch.charged())
}

/// Depths under the resolution, from a rounding of the radius up.
const DEPTHS: [f64; 4] = [2e-12, 1e-9, 1e-7, 8e-6];

#[test]
fn a_ball_a_hair_past_its_wall_is_clean_beside_the_edge_they_touch_on() {
    for (half, leaning) in [0.0, 0.3, -0.3]
        .into_iter()
        .flat_map(|h| [(h, false), (h, true)])
    {
        for (r, past) in [2.0, 5000.0]
            .into_iter()
            .flat_map(|r| DEPTHS.map(|past| (r, past)))
        {
            let joint = Joint {
                r,
                half,
                past,
                back: None,
                leaning,
            };
            let (f, work) = found(&joint.body());
            let tag = format!("half {half} leaning {leaning} r {r} past {past:e}: work {work}");

            assert!(
                f.is_clean() && f.undecided.is_empty(),
                "{tag}: {:?} {:?}",
                f.list,
                f.undecided
            );
            assert!(work <= 100, "{tag}");
        }
    }
}

/// The wall comes back over the edge, 2e-3 from it, on the ball's side, over most of it or over an end
/// that stops short of its middle, and the two faces cross `sqrt(2 r past)` from it. However little the
/// ball stands past the wall, the crossing runs that far less 2e-3 inside the wall, and is found.
#[test]
fn a_wall_back_over_the_edge_is_found_at_any_depth() {
    for (half, to) in [0.0, 0.3, -0.3]
        .into_iter()
        .flat_map(|h| [(h, 1.2), (h, 0.4)])
    {
        for past in [1e-6, 9.9e-6, 1.01e-5, 1.5e-5] {
            let joint = Joint {
                r: 5.0,
                half,
                past,
                back: Some((2e-3, to)),
                leaning: true,
            };
            let (f, work) = found(&joint.body());
            let tag = format!("half {half} to {to} past {past:e}: work {work}");
            let [Finding::FacesCross { witness, .. }] = &f.list[..] else {
                panic!("{tag}: {:?} {:?}", f.list, f.undecided);
            };
            // Along the wall from the edge, whose height is that of the wall's foot.
            let s = (witness.to_vec().dot(Z) + 5.0 * fmath::sin(half)) / fmath::cos(half);
            let want = (2.0 * 5.0 * past).sqrt();
            assert!((s - want).abs() < 0.05 * want, "{tag}: {s} against {want}");
            let at = fmath::atan2(witness.to_vec().dot(Y), witness.to_vec().dot(X));
            assert!((0.0..=to).contains(&at), "{tag}: at {at}");
        }
    }
}
