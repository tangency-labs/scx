// Written for solidcorex. Apache-2.0.
//! Turned and extruded walls in IGES files (#4949): a surface of revolution (120) and a tabulated
//! cylinder (122) written for a spline profile, and both read whichever way the file turns them.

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
use scx_curve::Curve;
use scx_iges::{Body, WriteOptions, import, write_bodies};
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_step::ReadOptions;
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

/// The bodies, each with its name, its volume by hand and the swept entities it is written with.
fn bodies() -> Vec<(String, Brep, f64, [usize; 2])> {
    let mut all = Vec::new();
    for (k, f) in frames().iter().enumerate() {
        let turn = |c: &Cubic, turn| run(|cx| revolve(&c.region(), f, turn, cx)).unwrap().body;
        let part = |from, to| Turn::Partial { from, to };
        for (name, c) in [("vase", &VASE), ("drop", &DROP)] {
            let whole = c.turned();
            all.push((format!("{name} {k}"), turn(c, Turn::Full), whole, [1, 0]));
            for (from, to) in [(0.0, 1.0), (-0.5, 2.5), (1.0, 5.0)] {
                let body = turn(c, part(from, to));
                let name = format!("{name} {k} {from}..{to}");
                all.push((name, body, whole * (to - from) / TAU, [1, 0]));
            }
        }
        let mm = Length::from_mm;
        for (from, to) in [(0.0, 8.0), (-3.0, 5.0)] {
            let span = Span::new(mm(from), mm(to));
            let body = run(|cx| extrude(&VASE.region(), f, span, cx)).unwrap().body;
            let body = as_extrusion(&body);
            all.push((format!("plate {k} {from}"), body, VASE.area() * 8.0, [0, 1]));
        }
    }
    all
}

fn text(name: &str, b: &Brep) -> String {
    let w = run(|cx| write_bodies(&[Body::new(name, b)], &WriteOptions::default(), cx));
    w.unwrap_or_else(|e| panic!("{name}: {e}")).into_parts().0
}

/// The parameters of each entity of the type `typ`.
fn entities(text: &str, typ: u32) -> Vec<Vec<f64>> {
    let (mut all, mut open) = (Vec::new(), String::new());
    for line in text.lines().filter(|l| l.as_bytes().get(72) == Some(&b'P')) {
        open += line[..64].trim_end();
        if open.ends_with(';') {
            let of = open.trim_end_matches(';').split(',');
            let of: Vec<f64> = of
                .map(|x| x.replace('D', "E").parse().unwrap_or(f64::NAN))
                .collect();
            if of[0] == f64::from(typ) {
                all.push(of[1..].to_vec());
            }
            open.clear();
        }
    }
    all
}

/// Reads `text` in both proof modes: one body of `volume`, as many faces as `was`, as large, and
/// with nothing for the full check to find.
fn holds(name: &str, text: &str, was: &Brep, volume: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let read = in_mode(proofs, |cx| import(text, &ReadOptions::default(), cx));
        let (read, _) = read.unwrap_or_else(|e| panic!("{name}: {e}"));
        let [built] = &read.built[..] else {
            panic!("{name}: {:?}", read.unbuilt);
        };
        let ([v, a], [_, area]) = (sizes(&built.body), sizes(was));
        assert!(
            (v - volume).abs() < 1e-7 * volume,
            "{name}: {v} not {volume}"
        );
        assert!((a - area).abs() < 1e-7 * area, "{name}: {a} not {area}");
        assert_eq!(built.body.faces().count(), was.faces().count(), "{name}");
        let full = in_mode(proofs, |cx| {
            scx_check::check(&built.body, cx, scx_check::Scope::Full)
        });
        assert!(full.as_ref().unwrap().list.is_empty(), "{name}: {full:?}");
    }
}

#[test]
fn turned_and_extruded_splines_are_written_and_read_back() {
    for (name, body, volume, swept) in bodies() {
        let text = text(&name, &body);
        let found = [120, 122].map(|typ| entities(&text, typ).len());
        assert_eq!(found, swept, "{name}");
        holds(&name, &text, &body, volume);
    }
}

/// A tilted oval off the axis, as two half ellipses, with Pappus' volume: its area, the semi-axes
/// `sqrt(40)` and half that, by the way of its centre.
#[test]
fn a_turned_oval_is_written_and_read_back_as_its_halves() {
    let (centre, major) = (Point2::new(20.0, 3.0), Vec2::new(6.0, 2.0));
    let (far, near) = (Point2::new(26.0, 5.0), Point2::new(14.0, 1.0));
    let half = |from, to| Segment::ellipse(centre, major, 0.5, [from, to], Sense::Forward);
    let sides = vec![half(far, near), half(near, far)];
    let region = Region::new(sides, Vec::new(), Document::default().resolution()).unwrap();
    for (k, f) in frames().iter().enumerate() {
        let turn = Turn::Partial { from: 0.0, to: 2.5 };
        let turned = run(|cx| revolve(&region, f, turn, cx)).unwrap().body;
        let (name, text) = (format!("oval {k}"), text("oval", &turned));
        assert_eq!(entities(&text, 120).len(), 2, "{name}");
        holds(&name, &text, &turned, 20.0 * PI * 20.0 * 2.5);
    }
}

/// A file may run the profile or the axis either way: the same surface, with its normal turned,
/// so the face's side and its loops are against it where they were with it. IGES 5.3 has the
/// first parameter along the profile and the second round the axis; the vase's wall, up along the
/// profile and round an axis that points down, has its normal out of the body.
#[test]
fn the_side_of_a_turned_wall_is_by_the_standard() {
    let body = run(|cx| revolve(&VASE.region(), &frames()[0], Turn::Full, cx))
        .unwrap()
        .body;
    let text = text("vase", &body);
    let wall = &entities(&text, 120)[0];
    assert_eq!(wall[2..4], [0.0, TAU]);
    let lines = entities(&text, 110);
    let axis = lines
        .iter()
        .find(|l| l[0] == 0.0 && l[1] == 0.0 && l[3] == 0.0 && l[4] == 0.0);
    let axis = axis.unwrap();
    let down = axis[5] - axis[2];
    let profile = &entities(&text, 126)[0];
    // Degree 3 with 4 points: 6 numbers, 8 knots, 4 weights, then the points.
    let up = profile[6 + 8 + 4 + 3 * 3 + 2] - profile[6 + 8 + 4 + 2];
    // At +x the turn about the axis is along +y times its z, and up x that is -x times both.
    let normal = -(up.signum() * down.signum());
    // The wall is the one face of the shell on a 120: its flag says its normal is outward.
    let shell = &entities(&text, 514)[0];
    assert_eq!(shell[0], 3.0);
    let flags: Vec<f64> = (0..3).map(|k| shell[2 + 2 * k]).collect();
    let on: Vec<f64> = (0..3).map(|k| shell[1 + 2 * k]).collect();
    let turned = entities(&text, 510);
    let at = turned
        .iter()
        .position(|f| f[0] == pointer(&text, 120))
        .unwrap();
    let faces = pointers(&text, 510);
    let k = on.iter().position(|p| *p == faces[at]).unwrap();
    assert_eq!(flags[k], if normal > 0.0 { 1.0 } else { 0.0 });
}

/// The directory pointers of the entities of the type `typ`, in order.
fn pointers(text: &str, typ: u32) -> Vec<f64> {
    let directory = text.lines().filter(|l| l.as_bytes().get(72) == Some(&b'D'));
    let first = directory.step_by(2).enumerate();
    let of = first.filter(|(_, l)| l[..8].trim() == typ.to_string());
    of.map(|(k, _)| (2 * k + 1) as f64).collect()
}

fn pointer(text: &str, typ: u32) -> f64 {
    pointers(text, typ)[0]
}

/// solidcore's files have the axis the other way round with the same side and loops, and name their
/// writer. They read as they are meant. So does a file by the standard whose axis is the other way
/// round: there the side and the loops of the wall are turned too.
#[test]
fn a_wall_turned_the_other_way_reads_as_the_same_body() {
    for (name, body, volume, swept) in bodies() {
        if swept != [1, 0] {
            continue;
        }
        let text = text(&name, &body);
        let reversed = axis_reversed(&text);
        let theirs = reversed.replace("solidcorex IGES 5.3", "SolidCraft IGES 5.3");
        assert_ne!(theirs, reversed);
        holds(&name, &theirs, &body, volume);
        holds(&name, &side_reversed(&reversed), &body, volume);
    }
}

/// `text` with the line a 120 turns about run backwards.
fn axis_reversed(text: &str) -> String {
    let axis = entities(text, 120)[0][0] as usize;
    rewritten(text, axis, |n| [&n[..1], &n[4..7], &n[1..4]].concat())
}

/// `text` with the face on a 120 turned over: its flag in its shell, and its loops.
fn side_reversed(text: &str) -> String {
    let on = pointer(text, 120);
    let faces = pointers(text, 510).into_iter().zip(entities(text, 510));
    let (face, of) = faces.into_iter().find(|(_, f)| f[0] == on).unwrap();
    let other = |flag: &String| if flag == "1" { "0" } else { "1" }.to_owned();
    let mut text = text.to_owned();
    for l in &of[3..] {
        text = rewritten(&text, *l as usize, |n| {
            let uses = n[2..]
                .chunks(5)
                .rev()
                .flat_map(|u| [&u[..3], &[other(&u[3])], &u[4..]].concat());
            n[..2].iter().cloned().chain(uses).collect()
        });
    }
    rewritten(&text, pointer(&text, 514) as usize, |n| {
        let mut n = n.to_vec();
        let at = n[2..].chunks(2).position(|f| f[0].parse() == Ok(face));
        let at = 3 + 2 * at.unwrap();
        n[at] = other(&n[at]);
        n
    })
}

/// `text` with the parameters of the entity at the directory pointer `de` (its type first) as
/// `edit` gives them, on as many lines as they had.
fn rewritten(text: &str, de: usize, edit: impl Fn(&[String]) -> Vec<String>) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    // The parameter lines of an entity name its directory entry in columns 66 to 72.
    let own: Vec<usize> = (0..lines.len())
        .filter(|&i| {
            let l = &lines[i];
            l.as_bytes().get(72) == Some(&b'P') && l[64..72].trim() == de.to_string()
        })
        .collect();
    let whole: String = own.iter().map(|&i| lines[i][..64].trim_end()).collect();
    let n: Vec<String> = whole
        .trim_end_matches(';')
        .split(',')
        .map(str::to_owned)
        .collect();
    let edited = edit(&n).join(",") + ";";
    let mut rows = vec![String::new()];
    for p in edited.split_inclusive(',') {
        if rows.last().unwrap().len() + p.len() > 64 {
            rows.push(String::new());
        }
        rows.last_mut().unwrap().push_str(p);
    }
    assert!(rows.len() <= own.len());
    rows.resize(own.len(), String::new());
    for (i, row) in own.into_iter().zip(rows) {
        let tail = lines[i][64..].to_owned();
        lines[i] = format!("{row:<64}{tail}");
    }
    lines.join("\n") + "\n"
}
