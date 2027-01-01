// Written for solidcorex. Apache-2.0.

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Finding, Findings, Scope, check};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{lies_on, runs_back};
use crate::OffsetError;

/// A block of 10 with one edge split, and the split moved `past` the edge's own end: the piece beyond
/// it runs back. Before the end where `past` is negative.
fn spiked(past: f64) -> (Brep, [EdgeId; 2]) {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let sides = [10.0; 3].map(Length::from_mm);
    let body = scx_make::block(&Frame::WORLD, sides, cx).unwrap().body;
    let edge = body.edges().next().unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape().clone() else {
        panic!("a line")
    };
    let (from, to) = (interval.min(), interval.max());
    let at = to + 0.1 * past * (to - from);
    let mut draft = body.edit();
    let (v, rest) = draft.split_edge(edge.id(), 0.5 * (from + to)).unwrap();
    let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    draft.vertex_mut(v).unwrap().point = curve.point(at);
    draft.edge_mut(edge.id()).unwrap().shape = EdgeShape::Curve {
        curve: curve.clone(),
        interval: over(from, at),
    };
    draft.edge_mut(rest).unwrap().shape = if past < 0.0 {
        EdgeShape::Curve {
            curve,
            interval: over(at, to),
        }
    } else {
        EdgeShape::Curve {
            curve: curve.reversed(),
            interval: over(-at, -to),
        }
    };
    let faces: Vec<_> = edge.fins().map(|f| f.face).collect();
    for f in faces {
        draft.write_pcurves(f, &doc).unwrap();
    }
    (draft.finish(&doc).unwrap().0, [edge.id(), rest])
}

/// The faces of `body` with an edge running back, and the work of asking all of them on `limit`.
fn asked(body: &Brep, limit: u64, stop: &Stop) -> (Result<usize, OffsetError>, u64) {
    let mut budget = Budget::new(limit);
    let mut found = 0;
    for f in body.faces() {
        match runs_back(f, body.resolution(), &mut budget, stop) {
            Ok(back) => found += usize::from(back),
            Err(e) => return (Err(e), budget.used()),
        }
    }
    (Ok(found), budget.used())
}

#[test]
fn a_piece_back_over_its_neighbour_is_found_and_one_that_goes_on_is_not() {
    let stop = Stop::new();
    for (past, want) in [(2.0, 2), (0.01, 2), (5e-5, 0), (-3.0, 0)] {
        let (body, pieces) = spiked(past);
        let (found, work) = asked(&body, u64::MAX, &stop);
        assert_eq!(found, Ok(want), "{past} {pieces:?}");
        let (found, _) = asked(&body, work, &stop);
        assert_eq!(found, Ok(want), "{past}");
        let (short, _) = asked(&body, work - 1, &stop);
        assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
    }
    let (body, _) = spiked(2.0);
    stop.set();
    let (stopped, work) = asked(&body, u64::MAX, &stop);
    assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
    assert_eq!(work, 0);
}

/// A unit for each corner of a block's faces, and nothing else: its edges meet square or go straight on.
#[test]
fn a_block_costs_its_corners() {
    let (body, _) = spiked(-3.0);
    let (found, work) = asked(&body, u64::MAX, &Stop::new());
    // 24, and the split edge's corner in both its faces
    assert_eq!((found, work), (Ok(0), 26));
}

#[test]
fn what_lies_on_a_stretch_is_told_on_lines_and_arcs() {
    let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let line = |p: Point3, q: Point3| Curve::from(Line::new(p, q - p).unwrap());
    let circle = |turn: f64, r: f64| {
        let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, x).unwrap();
        Curve::from(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let ask = |short: (&Curve, Extent1d), long: (&Curve, Extent1d), from: Point3| {
        let mut budget = Budget::unlimited();
        let (s, l) = ((short.0, &short.1), (long.0, &long.1));
        lies_on(s, l, from, [1e-4, 1e-5], &mut budget, &Stop::new()).unwrap()
    };
    let (o, unit) = (at(0.0, 0.0), over(0.0, 1.0));
    let along = line(o, at(10.0, 0.0));
    let back = line(at(4.0, 0.0), o);
    assert!(ask((&back, unit), (&along, unit), o));
    // the longer one does not lie on the shorter, nor one that goes on the other way
    assert!(!ask((&along, unit), (&back, unit), o));
    assert!(!ask((&line(o, at(-4.0, 0.0)), unit), (&along, unit), o));
    // a wedge has two sides, one within the resolution all the way and one a thousandth of it wide too
    assert!(!ask((&line(o, at(4.0, 4e-5)), unit), (&along, unit), o));
    assert!(!ask((&line(o, at(4.0, 4e-6)), unit), (&along, unit), o));
    assert!(!ask((&line(o, at(4.0, 1e-8)), unit), (&along, unit), o));
    assert!(!ask((&line(o, at(4.0, 1e-12)), unit), (&along, unit), o));
    // a hair of rounding is none
    assert!(ask((&line(o, at(4.0, 1e-14)), unit), (&along, unit), o));
    // nor is an angle one on a long edge, whichever of the two is the longer, nor far from the origin,
    // where the last digit of a coordinate is worth more
    for (by, far) in [(0.0, 5e4), (3e5, 5e4), (0.0, 1e6)] {
        let v = at(by, by);
        let (up, flat) = (line(v, at(by + far, by + 1e-8)), line(v, at(by + far, by)));
        let half = over(0.0, 0.5);
        assert!(!ask((&up, unit), (&flat, unit), v), "{by} {far}");
        assert!(!ask((&up, half), (&flat, unit), v), "{by} {far}");
        assert!(!ask((&flat, half), (&up, unit), v), "{by} {far}");
        assert!(ask((&flat, half), (&line(v, at(by + far, by)), unit), v));
    }
    // never past the zone, whatever the last digits would excuse
    let long = line(o, at(1e10, 0.0));
    assert!(!ask((&line(o, at(1e10, 1.2e-5)), unit), (&long, unit), o));
    // arcs of one circle on two records, and of two that touch at the vertex
    let (one, other) = (circle(0.0, 5.0), circle(1.1, 5.0));
    let vertex = at(5.0, 0.0);
    assert!(ask(
        (&other, over(-1.1, -0.6)),
        (&one, over(0.0, 2.0)),
        vertex
    ));
    assert!(!ask(
        (&other, over(-1.6, -1.1)),
        (&one, over(0.0, 2.0)),
        vertex
    ));
    let small = Frame::new(at(2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let small = Curve::from(Circle::new(small, Length::from_mm(3.0), Sense::Forward).unwrap());
    assert!(!ask(
        (&small, over(0.0, 0.5 * PI)),
        (&one, over(0.0, 2.0)),
        vertex
    ));
}

/// The flat face inside `ring`, each side a line of its own or, with `splines`, its exact spline copy. A
/// corner named twice is one vertex.
fn flat(ring: &[[f64; 2]], splines: bool) -> Brep {
    let (doc, mut d) = (Document::default(), Draft::new());
    let at: Vec<_> = ring.iter().map(|p| Point3::new(p[0], p[1], 0.0)).collect();
    let mut ids = Vec::new();
    for (i, &p) in at.iter().enumerate() {
        let met = at[..i].iter().position(|&q| q == p);
        ids.push(met.map_or_else(|| d.add_vertex(VertexRecord::new(p)).unwrap(), |k| ids[k]));
    }
    let sides = (0..at.len()).map(|i| {
        let j = (i + 1) % at.len();
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let mut curve = Curve::from(Line::new(at[i], at[j] - at[i]).unwrap());
        if splines {
            curve = Curve::from(curve.nurbs_over(interval).unwrap());
        }
        let shape = EdgeShape::Curve { curve, interval };
        let edge = d.add_edge(EdgeGeom::new(shape, [ids[i], ids[j]])).unwrap();
        (edge, Sense::Forward)
    });
    let sides: Vec<_> = sides.collect();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let loops = d.exact_loops(&on, &[sides], &doc).unwrap();
    d.add_face(FaceRecord::new(on, [shell, shell], loops))
        .unwrap();
    d.finish(&doc).unwrap().0
}

fn feature(body: &Brep) -> Findings {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(body, cx, Scope::Feature).unwrap()
}

/// What the gate's question leaves to the check after a feature (module docs): a spike moved aside by
/// more than rounding, and one of splines, are overlaps there; two edges that share both their ends are
/// not clean there.
#[test]
fn what_is_not_seen_here_the_feature_check_has() {
    for (aside, splines, here) in [
        (0.0, false, 1),
        (1e-12, false, 0),
        (2.3e-9, false, 0),
        (2.5e-9, false, 0),
        (3e-6, false, 0),
        (0.0, true, 0),
        (2.5e-9, true, 0),
    ] {
        // up the side x = 10 and back down it to y = 4
        let ring = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [10.0 + aside, 4.0],
            [0.0, 4.0],
        ];
        let body = flat(&ring, splines);
        let (found, _) = asked(&body, u64::MAX, &Stop::new());
        assert_eq!(found, Ok(here), "{aside} {splines}");
        let told = feature(&body);
        assert!(
            matches!(told.list[..], [Finding::EdgesOverlap { .. }]),
            "{aside} {splines}: {told:?}"
        );
    }
    // out from a corner for 5 and back to it
    let ring = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [15.0, 10.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ];
    let body = flat(&ring, false);
    let (found, _) = asked(&body, u64::MAX, &Stop::new());
    assert_eq!(found, Ok(0));
    let told = feature(&body);
    assert!(!told.is_clean(), "{told:?}");
}
