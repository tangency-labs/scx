// Written for solidcorex. Apache-2.0.
//! What a seam beside a section is proved to be, and what two points that are one place may drop.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::{Brep, Document};
use scx_curve::Line;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::{block, sphere};

use super::*;

const Z: f64 = 1e-5;

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The polyline through `net` in the plane y, z = 0, a unit of parameter a leg.
fn legs(net: &[[f64; 2]]) -> (Curve, Extent1d) {
    let last = (net.len() - 1) as f64;
    let mut knots = vec![0.0];
    knots.extend((0..net.len()).map(|i| i as f64));
    knots.push(last);
    let net = net.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    let c = NurbsCurve::new(knots, net, None).unwrap();
    (Curve::Nurbs(Arc::new(c)), span(0.0, last))
}

fn along_x(a: f64, b: f64) -> (Curve, Extent1d) {
    let l = Line::new(Point3::ORIGIN, Vec3::X).unwrap();
    (Curve::Line(l), span(a, b))
}

fn ask(a: &(Curve, Extent1d), b: &(Curve, Extent1d), places: [Point3; 2]) -> Option<f64> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    one_line((&a.0, a.1), (&b.0, b.1), places, [Z, Z], &mut budget, &stop).unwrap()
}

/// t2's case (1413N): every point of the section has a point of the seam near it, but the seam goes
/// 0.003 off the section and comes back between two of them. The section's direction alone proves it; both
/// do not. A seam that stays, by the same net, is one line with the section.
#[test]
fn a_seam_that_leaves_the_section_and_comes_back_is_not_one_line_with_it() {
    let section = along_x(9e-6, 0.002);
    let places = [Point3::ORIGIN, Point3::new(0.002, 0.0, 0.0)];
    let seam = |w: f64, h: f64| {
        legs(&[
            [0.0, 0.0],
            [0.0, h],
            [w, h],
            [w, 2e-7],
            [0.001, 2e-7],
            [0.002, 0.0],
        ])
    };
    let away = seam(14e-6, 0.003);
    let one_way = near(
        &away.0,
        away.1,
        &section.0,
        section.1,
        Z,
        &[],
        Z,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(one_way.unwrap().is_some());
    assert_eq!(ask(&away, &section, places), None);
    assert_eq!(ask(&seam(22e-6, 0.003), &section, places), None);
    assert!(ask(&seam(14e-6, 2e-6), &section, places).is_some());
}

/// A wedge between two lines that meet at one place and end `wide` apart at the other: one line up to the
/// coincidence, and past it only where all that is wider is within the coincidence of the place.
#[test]
fn a_lens_wider_than_the_coincidence_past_its_end_is_not_one_line() {
    let long = 2.6e-4;
    let wedge = |wide: f64| {
        let places = [
            Point3::new(0.0, 0.5 * wide, 0.0),
            Point3::new(long, 0.0, 0.0),
        ];
        let flat = legs(&[[0.0, 0.0], [long, 0.0]]);
        let slant = legs(&[[0.0, wide], [long, 0.0]]);
        let there = ask(&flat, &slant, places);
        assert_eq!(there.is_some(), ask(&slant, &flat, places).is_some());
        there
    };
    assert!(wedge(0.99 * Z).is_some_and(|d| d <= Z));
    assert!(wedge(1.000_09 * Z).is_some_and(|d| (1.000_09 * Z..=2.0 * Z).contains(&d)));
    assert_eq!(wedge(1.1 * Z), None);
    assert_eq!(wedge(1.9 * Z), None);
}

/// A ball, a block, the ball's seam and one of the block's edges with a face beside it.
struct Bodies {
    ball: Brep,
    block: Brep,
    seam: EdgeId,
    wall: FaceId,
    edge: EdgeId,
    face: FaceId,
}

fn bodies() -> Bodies {
    let doc = Document::default();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&f, Length::from_mm(10.0), &doc).unwrap().body;
    let block = block(&f, [Length::from_mm(1.0); 3], &doc).unwrap().body;
    let wall = ball.faces().next().unwrap().id();
    let seam = (ball.edges().find(|e| bounds_nothing(*e, wall)).unwrap()).id();
    let edge = block.edges().next().unwrap();
    let (edge, face) = (edge.id(), edge.fins().next().unwrap().face);
    Bodies {
        ball,
        block,
        seam,
        wall,
        edge,
        face,
    }
}

impl Bodies {
    const fn ops(&self) -> Operands<'_> {
        Operands {
            a: &self.ball,
            b: &self.block,
        }
    }

    /// A merged point at `x`, on the ball's seam (inside its wall, without `seam`), and on `on` of the
    /// block.
    fn point(&self, x: f64, seam: bool, on: On) -> Point {
        let mine = if seam {
            On::Edge {
                edge: self.seam,
                t: 0.1 + x,
            }
        } else {
            On::Face {
                face: self.wall,
                uv: Point2::new(0.0, 0.0),
            }
        };
        Point {
            at: Point3::new(x, 0.0, 0.0),
            anchor: None,
            gap: 0.0,
            on: [vec![mine], vec![on]],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        }
    }

    fn section(&self, (curve, t): (Curve, Extent1d), ends: [usize; 2]) -> Section {
        Section {
            faces: [self.wall, self.face],
            curve,
            t,
            contact: Contact::Transversal,
            ends: Some(ends),
            pcurves: [None, None],
            stated: None,
            gaps: [None, None],
            near: Length::ZERO,
            near_faces: false,
            sampled: None,
        }
    }

    /// [`one_place`] of these: how many points, sections and lying pieces are left.
    fn left(&self, points: &[Point], sections: Vec<Section>, lying: Vec<Lying>) -> [usize; 3] {
        let mut points = points.to_vec();
        let mut ff = FaceFace {
            sections,
            lying,
            ..FaceFace::default()
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut walk = Walk::default();
        one_place(
            self.ops(),
            &mut points,
            &mut ff,
            &mut walk,
            &mut budget,
            &stop,
        )
        .unwrap();
        [points.len(), ff.sections.len(), ff.lying.len()]
    }
}

/// A section whose start, middle and end are one point has no length only where it stays there: one that
/// goes 0.003 off and comes back twice keeps both its points, and so does anything of that kind beside one
/// that has none. Two points on no seam stay.
#[test]
fn a_short_chord_with_a_way_out_between_keeps_both_points() {
    let b = bodies();
    let w = 1.3e-5;
    let on = On::Face {
        face: b.face,
        uv: Point2::new(0.5, 0.5),
    };
    let points = [b.point(0.0, true, on), b.point(w, true, on)];
    let none = || b.section(along_x(w, w + 2e-18), [0, 1]);
    let out = |h: f64| {
        let way = legs(&[[0.0, 0.0], [0.0, h], [0.0, 0.0], [0.0, h], [0.0, 0.0]]);
        let [p, q, m] = [0.0, 4.0, 2.0].map(|t| way.0.point(t));
        assert!(p.distance(q) == 0.0 && p.distance(m) == 0.0);
        b.section(way, [0, 1])
    };
    let across = || b.section(along_x(0.0, w), [1, 0]);
    assert_eq!(b.left(&points, vec![none()], vec![]), [1, 0, 0]);
    assert_eq!(b.left(&points, vec![none(), across()], vec![]), [1, 0, 0]);
    assert_eq!(b.left(&points, vec![out(0.003)], vec![]), [2, 1, 0]);
    assert_eq!(b.left(&points, vec![none(), out(0.003)], vec![]), [2, 2, 0]);
    assert_eq!(b.left(&points, vec![across()], vec![]), [2, 1, 0]);
    let inside = [b.point(0.0, false, on), b.point(w, false, on)];
    assert_eq!(b.left(&inside, vec![none()], vec![]), [2, 1, 0]);
    // farther apart than the merge lets a point spread
    let far = [b.point(0.0, true, on), b.point(2.1e-5, true, on)];
    assert_eq!(b.left(&far, vec![none()], vec![]), [2, 1, 0]);
}

/// A short piece of the block's edge from the seam into the ball's wall is one place where nothing else
/// ends inside, and two where a section does, or where a section between the two goes out and back.
#[test]
fn an_edge_s_dead_end_beside_a_seam_is_one_place_and_a_real_end_is_not() {
    let b = bodies();
    let w = 1.1e-5;
    let on = |t: f64| On::Edge { edge: b.edge, t };
    let at = |x: f64, seam: bool| Point {
        at: b.ball_free(x),
        ..b.point(x, seam, on(x))
    };
    let points = [at(0.0, true), at(w, false), at(0.5, true)];
    let piece = Lying {
        side: Side::B,
        edge: b.edge,
        face: b.wall,
        t: span(0.0, w),
        along: None,
        ends: [0, 1],
    };
    let run = |ends| b.section(along_x(0.0, 0.5), ends);
    let out = b.section(legs(&[[0.0, 0.0], [0.0, 0.003], [w, 0.0]]), [0, 1]);
    assert_eq!(b.left(&points, vec![run([0, 2])], vec![piece]), [2, 1, 0]);
    let real = vec![run([0, 2]), run([1, 2])];
    assert_eq!(b.left(&points, real, vec![piece]), [3, 2, 1]);
    assert_eq!(
        b.left(&points, vec![run([0, 2]), out], vec![piece]),
        [3, 2, 1]
    );
    // alone at both ends: no corner of anything
    assert_eq!(b.left(&points, vec![], vec![piece]), [3, 0, 1]);
}

impl Bodies {
    /// The block's edge at the parameter `t`.
    fn ball_free(&self, t: f64) -> Point3 {
        let e = self.block.edge(self.edge).unwrap();
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            unreachable!()
        };
        curve.point(t)
    }
}

/// Many short sections at one seam are paid for, and four times as many cost about four times as much:
/// what is at a point, joined and lying is looked up, not walked through each time.
#[test]
fn many_places_at_a_seam_cost_in_proportion() {
    let b = bodies();
    let on = On::Face {
        face: b.face,
        uv: Point2::new(0.5, 0.5),
    };
    let cost = |n: usize, limit: Option<u64>| {
        let x = |i: usize| (i / 2) as f64 * 1e-3 + (i % 2) as f64 * 1.3e-5;
        let mut points: Vec<Point> = (0..2 * n).map(|i| b.point(x(i), true, on)).collect();
        let sections = (0..n)
            .map(|i| b.section(along_x(x(2 * i), x(2 * i + 1)), [2 * i, 2 * i + 1]))
            .collect();
        let mut ff = FaceFace {
            sections,
            ..FaceFace::default()
        };
        let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
        let done = passing_edges(b.ops(), &mut points, &mut ff, &mut budget, &Stop::new());
        (done, budget.used())
    };
    let (small, large) = (cost(100, None), cost(400, None));
    assert!(small.0.is_ok() && large.0.is_ok());
    assert!(small.1 >= 100, "{}", small.1);
    assert!(large.1 <= 5 * small.1, "{} {}", small.1, large.1);
    assert!(cost(400, Some(large.1)).0.is_ok());
    let short = cost(400, Some(large.1 - 1)).0;
    assert!(
        matches!(short, Err(BooleanError::Exhausted { .. })),
        "{short:?}"
    );
}
