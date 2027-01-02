// Written for solidcorex. Apache-2.0.
//! Turned and extruded walls in the neutral form (#4950): the writer states them by their
//! definition, and the reader makes each over the piece its face's own edges reach.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_cadir::{
    CurveCarrier, FaceLoops, Gaps, LengthUnit, Loaded, Model, SurfaceCarrier, read, write,
};
use scx_curve::Curve;
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{Extrusion, Procedural, Surface};

fn in_mode<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    in_mode(Proofs::Prove, f)
}

/// Volume and area.
fn sizes(b: &Brep) -> [f64; 2] {
    let acc = RelAccuracy::new(1e-9).unwrap();
    run(|cx| {
        let v = volume(b, acc, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        let a = area(b, acc, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        [v.value, a.value]
    })
}

/// The cubic through `x(s)` with the control values `x`, as its height goes evenly to 30: the
/// region between it and the axis `x = 0` has `30 int x ds` of area and turns to
/// `30 pi int x^2 ds`.
struct Cubic([f64; 4]);

impl Cubic {
    fn area(&self) -> f64 {
        30.0 * self.0.iter().sum::<f64>() / 4.0
    }

    /// `int B_i B_j = C(3, i) C(3, j) / (7 C(6, i + j))`.
    fn turned(&self) -> f64 {
        let (three, six) = ([1.0, 3.0, 3.0, 1.0], [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0]);
        let mut sum = 0.0;
        for i in 0..4 {
            for j in 0..4 {
                sum += self.0[i] * self.0[j] * three[i] * three[j] / (7.0 * six[i + j]);
            }
        }
        30.0 * PI * sum
    }

    /// The region: the cubic to the right, the axis to the left, and a line at each end that is
    /// not on the axis.
    fn region(&self) -> Region {
        let p = |i: usize| Point2::new(self.0[i], 10.0 * i as f64);
        let (foot, top) = (Point2::new(0.0, 0.0), Point2::new(0.0, 30.0));
        let mut sides = vec![Segment::Cubic {
            start: p(0),
            c1: p(1),
            c2: p(2),
            end: p(3),
        }];
        for (a, b) in [(p(3), top), (top, foot), (foot, p(0))] {
            if a != b {
                sides.push(Segment::line(a, b));
            }
        }
        Region::new(sides, Vec::new(), Document::default().resolution()).unwrap()
    }
}

const VASE: Cubic = Cubic([10.0, 14.0, 9.0, 12.0]);
/// From a point on the axis out and back to it.
const DROP: Cubic = Cubic([0.0, 14.0, 9.0, 0.0]);

/// Standing on `z = 0`, and leaning somewhere else.
fn frames() -> [Frame; 2] {
    let f = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
    };
    [
        f([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        f([40.0, -7.0, 3.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
    ]
}

/// `body` with its one spline wall, the net of an extrusion, as the extrusion itself: the net's
/// first row moved along the way between its ends.
fn as_extrusion(body: &Brep) -> Brep {
    let walls = body.faces().filter_map(|f| match f.surface() {
        Surface::Nurbs(n) => Some((f.id(), n.clone())),
        _ => None,
    });
    let walls: Vec<_> = walls.collect();
    let [(wall, net)] = &walls[..] else {
        panic!("{}", walls.len());
    };
    let (u, v) = (net.domain().x_interval(), net.domain().y_interval());
    let at = |v: f64| Surface::Nurbs(net.clone()).point(Point2::new(u.min(), v));
    let along = (at(v.max()) - at(v.min())) * (1.0 / v.length());
    let foot = net.iso(ParamAxis::V, v.min()).unwrap();
    let points = foot.points().iter().map(|p| {
        let q = Point3::new(p[0], p[1], p[2]) - along * v.min();
        [q.x, q.y, q.z]
    });
    let knots = KnotVector::new(foot.degree(), foot.knots().to_vec()).unwrap();
    let foot = NurbsCurve::new(knots, points.collect(), None).unwrap();
    let made = Extrusion::new(&Curve::Nurbs(Arc::new(foot)), u, along, v).unwrap();
    let mut draft = body.edit();
    draft.face_mut(*wall).unwrap().surface = Surface::from(Procedural::new(made).unwrap());
    draft.finish(&Document::default()).unwrap().0
}

/// The bodies, each with its name and its volume by hand.
fn bodies() -> Vec<(String, Brep, f64)> {
    let mut all = Vec::new();
    for (k, f) in frames().iter().enumerate() {
        let turn = |c: &Cubic, turn| run(|cx| revolve(&c.region(), f, turn, cx)).unwrap().body;
        let part = |from, to| Turn::Partial { from, to };
        for (name, c) in [("vase", &VASE), ("drop", &DROP)] {
            let whole = c.turned();
            all.push((format!("{name} {k}"), turn(c, Turn::Full), whole));
            for (from, to) in [(0.0, 1.0), (-0.5, 2.5), (1.0, 5.0)] {
                let body = turn(c, part(from, to));
                all.push((
                    format!("{name} {k} {from}..{to}"),
                    body,
                    whole * (to - from) / TAU,
                ));
            }
        }
        let mm = Length::from_mm;
        for (from, to) in [(0.0, 8.0), (-3.0, 5.0)] {
            let span = Span::new(mm(from), mm(to));
            let body = run(|cx| extrude(&VASE.region(), f, span, cx)).unwrap().body;
            let body = as_extrusion(&body);
            all.push((format!("plate {k} {from}"), body, VASE.area() * 8.0));
        }
    }
    all
}

fn model(b: &Brep) -> Model {
    run(|cx| write(b, cx)).unwrap().into_parts().0
}

fn is_swept(s: &SurfaceCarrier) -> bool {
    matches!(
        s,
        SurfaceCarrier::Revolution { .. } | SurfaceCarrier::Extrusion { .. }
    )
}

/// Reads `m` in both proof modes: one body of `volume`, with the faces of `was` and its area times
/// `size` squared, and nothing for the full check to find. Gives the body as proved.
fn holds(name: &str, m: &Model, was: &Brep, volume: f64, size: f64) -> Brep {
    let [_, large] = sizes(was);
    let mut bodies = [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let read = in_mode(proofs, |cx| read(m, Gaps::AsWritten, cx)).unwrap();
        let region = &read.bodies[0].outcome.as_ref().unwrap().regions[0];
        assert!(region.refused.is_empty(), "{name}: {:?}", region.refused);
        let loaded: &Loaded = region.outcome.as_ref().unwrap();
        let [v, a] = sizes(&loaded.body);
        assert!(
            (v - volume).abs() < 1e-8 * volume,
            "{name}: {v} not {volume}"
        );
        let large = large * size * size;
        assert!((a - large).abs() < 1e-8 * large, "{name}: {a} not {large}");
        assert_eq!(loaded.body.faces().count(), was.faces().count(), "{name}");
        let full = in_mode(proofs, |cx| {
            scx_check::check(&loaded.body, cx, scx_check::Scope::Full)
        });
        assert!(full.as_ref().unwrap().list.is_empty(), "{name}: {full:?}");
        Some(loaded.body.clone())
    });
    bodies[1].take().unwrap()
}

/// Written, read, written and read again, whole and part turns, on the axis and off it, standing and
/// leaning, and with the lengths in inches.
#[test]
fn turned_and_extruded_splines_are_read_as_written() {
    for (name, body, volume) in bodies() {
        let first = model(&body);
        let swept = first.surfaces.iter().filter(|s| is_swept(&s.carrier));
        assert_eq!(swept.count(), 1, "{name}");
        let once = holds(&name, &first, &body, volume, 1.0);
        holds(&name, &model(&once), &body, volume, 1.0);
        let mut inches = first;
        inches.units = LengthUnit::Inch;
        inches.tolerance = None;
        holds(&name, &inches, &body, volume * 25.4 * 25.4 * 25.4, 25.4);
    }
}

/// A line that leans past the axis turns to a surface without an end. On a face without an edge
/// nothing says how much of it is meant, and the face is refused by its surface's kind.
#[test]
fn a_face_whose_reach_nothing_tells_is_refused_by_name() {
    let body = run(|cx| revolve(&VASE.region(), &frames()[0], Turn::Full, cx))
        .unwrap()
        .body;
    let mut m = model(&body);
    let wall = m.surfaces.iter().find(|s| is_swept(&s.carrier)).unwrap();
    let SurfaceCarrier::Revolution { profile, .. } = &wall.carrier else {
        panic!("{wall:?}");
    };
    let (profile, wall) = (profile.clone(), wall.id.clone());
    let curve = m.curves.iter_mut().find(|c| c.id == profile).unwrap();
    curve.carrier = CurveCarrier::Line {
        origin: [5.0, 0.0, 0.0],
        direction: [0.0, 0.6, 0.8],
    };
    let face = m.faces.iter_mut().find(|f| f.surface == wall).unwrap();
    face.loops = FaceLoops::Unspecified(Vec::new());
    let name = face.id.clone();
    let read = run(|cx| read(&m, Gaps::AsWritten, cx)).unwrap();
    let region = &read.bodies[0].outcome.as_ref().unwrap().regions[0];
    let refused: Vec<(&str, String)> = region
        .refused
        .iter()
        .map(|r| (r.face.as_str(), r.cause.to_string()))
        .collect();
    assert_eq!(refused.len(), 1, "{refused:?}");
    assert_eq!(refused[0].0, name);
    assert!(refused[0].1.contains("revolution"), "{refused:?}");
}
