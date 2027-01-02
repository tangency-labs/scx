// Written for solidcorex. Apache-2.0.
//! Where a wall's own seam only passes a vertex that other edges end at (#4242).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::{EdgeGeom, UseGeom, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::cylinder;

use super::*;

const ZONE: f64 = 1e-5;

/// A rod's wall whose seam is cut in two at a vertex, with what an edge from there needs.
struct Cut {
    draft: Draft,
    wall: FaceId,
    pieces: [EdgeId; 2],
    at: VertexId,
    top: VertexId,
}

/// The seam of a rod of radius 2 and height 1 cut at the height 0.5.
fn cut() -> Cut {
    let doc = Document::default();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let rod = cylinder(&f, Length::from_mm(2.0), Length::from_mm(1.0), &doc).unwrap();
    let (body, wall) = (rod.body, rod.faces.wall);
    let seam = body
        .edges()
        .find(|e| e.fins().all(|f| f.face == wall))
        .unwrap();
    let EdgeShape::Curve { curve, interval } = seam.shape().clone() else {
        unreachable!()
    };
    let (ends, old) = (seam.ends(), seam.id());
    let mid = interval.mid();
    let halves = [
        Extent1d::new(interval.min(), mid).unwrap(),
        Extent1d::new(mid, interval.max()).unwrap(),
    ];
    let mut draft = body.edit();
    let at = draft
        .add_vertex(VertexRecord::new(curve.point(mid)))
        .unwrap();
    let pieces = [(halves[0], [ends[0], at]), (halves[1], [at, ends[1]])].map(|(t, ends)| {
        let shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: t,
        };
        draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    });
    let mut face = draft.face(wall).unwrap().record().clone();
    for l in &mut face.loops {
        let uses = core::mem::take(&mut l.uses);
        for u in uses {
            if u.edge != old {
                l.uses.push(u);
                continue;
            }
            for (edge, interval) in pieces.into_iter().zip(halves) {
                let mut part = u.clone();
                part.edge = edge;
                if let UseGeom::Pcurve { interval: t, .. } = &mut part.geom {
                    *t = interval;
                }
                l.uses.push(part);
            }
        }
    }
    let wall = draft.add_face(face).unwrap();
    let high = |v: VertexId| draft.vertex(v).unwrap().point().z;
    let top = if high(ends[0]) > high(ends[1]) {
        ends[0]
    } else {
        ends[1]
    };
    Cut {
        draft,
        wall,
        pieces,
        at,
        top,
    }
}

impl Cut {
    /// A straight edge from the vertex to `to`.
    fn edge(&mut self, to: VertexId) -> EdgeId {
        let [p, q] = [self.at, to].map(|v| self.draft.vertex(v).unwrap().point());
        let curve = Curve::Line(Line::new(p, q - p).unwrap());
        self.add(curve, 1.0, to)
    }

    /// A half circle from the vertex to `to`, over it or under it, out from the wall.
    fn bow(&mut self, to: VertexId) -> EdgeId {
        let [p, q] = [self.at, to].map(|v| self.draft.vertex(v).unwrap().point());
        let (mid, out) = (p + (q - p) * 0.5, Vec3::new(p.x, p.y, 0.0));
        let normal = (p - mid).cross(out);
        let frame = Frame::new(mid, normal, p - mid).unwrap();
        let radius = Length::from_mm(p.distance(mid));
        let circle = Circle::new(frame, radius, Sense::Forward).unwrap();
        self.add(Curve::Circle(circle), core::f64::consts::PI, to)
    }

    fn add(&mut self, curve: Curve, end: f64, to: VertexId) -> EdgeId {
        let interval = Extent1d::new(0.0, end).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        let geom = EdgeGeom::new(shape, [self.at, to]);
        self.draft.add_edge(geom).unwrap()
    }

    fn ask(&self, es: &[EdgeId]) -> Option<[EdgeId; 2]> {
        passing_seam(
            &self.draft,
            ZONE,
            es,
            &mut Visits::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }
}

/// The seam passes where an edge runs from the vertex along its wall to a corner of it, in whatever order the edges
/// come. It is held where the vertex's other edges all leave the wall, one to a point of the wall that is no corner of
/// it, where none leaves it, or where there are none: a body that touches the seam at a corner of its own keeps that corner.
#[test]
fn a_seam_passes_a_vertex_an_edge_runs_from_to_a_corner_of_its_wall() {
    let mut c = cut();
    let out = (c.draft)
        .add_vertex(VertexRecord::new(Point3::new(3.0, 0.1, 0.6)))
        .unwrap();
    let low = (c.draft)
        .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.7)))
        .unwrap();
    let (along, leaves, short) = (c.edge(c.top), c.edge(out), c.edge(low));
    let [a, b] = c.pieces;
    let sorted = |got: Option<[EdgeId; 2]>| {
        got.map(|mut e| {
            e.sort_unstable();
            e
        })
    };
    let both = sorted(Some([a, b]));
    for es in [
        [a, b, along, leaves],
        [along, a, leaves, b],
        [leaves, b, along, a],
        [b, along, leaves, a],
    ] {
        assert_eq!(sorted(c.ask(&es)), both, "{es:?}");
    }
    assert_eq!(c.ask(&[a, b, leaves]), None, "it leaves the wall");
    assert_eq!(c.ask(&[a, b, leaves, short]), None, "no corner of the wall");
    assert_eq!(c.ask(&[a, b, along]), None, "nothing leaves the wall");
    assert_eq!(c.ask(&[a, b]), None);
    assert_eq!(c.ask(&[a, along, leaves]), None, "one piece of the seam");
}

/// An edge that ends away from the wall's corners leaves the wall only where it is farther from it than the resolution: a chord
/// over a thousandth of a radian, 2.5e-7 mm off at most, doesn't, one over two hundredths, 1e-4 off, does.
/// And an edge to a corner can leave the wall on its way.
#[test]
fn an_edge_leaves_the_wall_only_where_it_is_proved_off_it() {
    let mut c = cut();
    let along = c.edge(c.top);
    let [a, b] = c.pieces;
    for (angle, off) in [(0.001_f64, false), (0.02, true)] {
        for turn in [angle, -angle] {
            let to = Point3::new(2.0 * fmath::cos(turn), 2.0 * fmath::sin(turn), 0.5);
            let to = c.draft.add_vertex(VertexRecord::new(to)).unwrap();
            let chord = c.edge(to);
            for es in [[a, b, along, chord], [chord, along, b, a]] {
                assert_eq!(c.ask(&es).is_some(), off, "{turn}");
            }
        }
    }
    let bow = c.bow(c.top);
    for es in [[a, b, along, bow], [bow, along, b, a]] {
        assert!(c.ask(&es).is_some(), "it leaves the wall on its way");
    }
    assert_eq!(c.ask(&[a, b, bow]), None, "nothing runs along the wall");
}

/// Edges that bow off the wall by about the resolution, a chord between two points of it and a shallow bow up to its
/// corner: the seam is held while they are within it, and where the bow's distance is not told either way, and let go
/// past it.
#[test]
fn an_edge_not_told_to_leave_the_wall_keeps_the_seam() {
    let mut c = cut();
    let along = c.edge(c.top);
    let [a, b] = c.pieces;
    for (scale, leaves) in [
        (0.98, false),
        (0.999_99, false),
        (1.0, false),
        (1.000_01, true),
        (1.02, true),
    ] {
        for side in [1.0, -1.0] {
            // off the wall's line by `scale` times the resolution in the middle, half its pole's
            let poles = vec![
                [2.0, 0.0, 0.5],
                [2.0 + 2.0 * scale * side * ZONE, 0.0, 0.75],
                [2.0, 0.0, 1.0],
            ];
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let bow = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
            let bow = c.add(Curve::Nurbs(std::sync::Arc::new(bow)), 1.0, c.top);
            let mut edges = vec![bow];
            // (the chord is rounded at the resolution itself, to either side of it)
            if scale != 1.0 {
                let turn = 2.0 * side * fmath::acos(1.0 - scale * ZONE / 2.0);
                let to = Point3::new(2.0 * fmath::cos(turn), 2.0 * fmath::sin(turn), 0.5);
                let to = c.draft.add_vertex(VertexRecord::new(to)).unwrap();
                edges.push(c.edge(to));
            }
            for (k, &e) in edges.iter().enumerate() {
                for es in [[a, b, along, e], [e, along, b, a]] {
                    assert_eq!(c.ask(&es).is_some(), leaves, "{scale} {side} {k}");
                }
            }
            if scale == 1.0 {
                let wall = c.draft.face(c.wall).unwrap();
                let edge = c.draft.edge(bow).unwrap();
                let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
                    unreachable!()
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let told = crate::faceface::window_stands(
                    curve,
                    *interval,
                    [0.0; 2],
                    wall.surface(),
                    ZONE,
                    &mut budget,
                    &stop,
                );
                // neither within the resolution nor past it
                assert!(!matches!(told, Ok(Some(_))), "{told:?}");
            }
        }
    }
}

/// The edges at the vertex, their fins and the wall's loops and uses are paid for before they are read: any grant under the whole
/// work is said to be spent, and a stop is heard first.
#[test]
fn a_passing_seam_is_paid_for_first() {
    let mut c = cut();
    let out = (c.draft)
        .add_vertex(VertexRecord::new(Point3::new(3.0, 0.1, 0.6)))
        .unwrap();
    let (along, leaves, other) = (c.edge(c.top), c.edge(out), c.edge(out));
    let uses = {
        let wall = c.draft.face(c.wall).unwrap();
        let loops = &wall.record().loops;
        loops.len() + loops.iter().map(|l| l.uses.len()).sum::<usize>()
    };
    let works = [1_usize, 3].map(|n| {
        // another face that uses the edge that leaves over and over
        let mut fan = c.draft.face(c.wall).unwrap().record().clone();
        let mut one = fan.loops[0].uses[0].clone();
        one.edge = leaves;
        fan.loops.truncate(1);
        fan.loops[0].uses = vec![one; 1600 * n];
        c.draft.add_face(fan).unwrap();
        let mut es = c.pieces.to_vec();
        es.extend([along, leaves]);
        // edges to no corner: one that leaves is enough
        es.extend(vec![other; 1600 * n]);
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = passing_seam(
                &c.draft,
                ZONE,
                &es,
                &mut Visits::default(),
                &mut budget,
                stop,
            );
            (got.map(|s| s.is_some()), budget.used())
        };
        let go = Stop::new();
        let (got, work) = ask(u64::MAX, &go);
        assert_eq!(got, Ok(true));
        let fins: usize = (es.iter())
            .map(|&e| c.draft.edge(e).unwrap().fins().len())
            .sum();
        assert!(work >= ((es.len() + fins + uses) / 16) as u64, "{work}");
        assert_eq!(ask(work, &go), (Ok(true), work));
        for limit in 0..work {
            let short = ask(limit, &go).0;
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{limit} of {work}: {short:?}"
            );
        }
        let halt = Stop::new();
        halt.set();
        assert_eq!(ask(work, &halt), (Err(BooleanError::Cancelled), 0));
        work
    });
    // 3,200 edges more, and 4,800 fins
    assert_eq!(works[1] - works[0], 500, "a unit for 16 of each");
}
