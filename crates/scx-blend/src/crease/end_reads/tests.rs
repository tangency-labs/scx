// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, Edge};
use scx_curve::Curve;
use scx_make::{Span, extrude, polyhedron};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};

use super::*;
use crate::crease::{Reach, low_ends, narrow_ends};
use crate::flat::pay;
use crate::{BlendAsk, InsertError, Size};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(corners: &[[f64; 2]], depth: f64) -> Brep {
    let doc = Document::default();
    let p = |k: usize| Point2::new(corners[k % corners.len()][0], corners[k % corners.len()][1]);
    let sides = (0..corners.len())
        .map(|k| Segment::line(p(k), p(k + 1)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let on = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let span = Span::new(mm(0.0), mm(depth));
    extrude(&region, &on, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// What `read` answers, the units it paid, and the balance and stop it paid to: `grant` units, and the
/// stop set once `late` units are paid.
fn told<T>(
    grant: u64,
    late: u64,
    read: impl FnOnce(Paid<'_>) -> Result<T, Halt>,
) -> (Result<T, Halt>, u64) {
    let (mut budget, stop, mut n) = (Budget::new(grant), Stop::new(), 0);
    let answer = read(&mut |k| {
        if n >= late {
            stop.set();
        }
        pay(k, &mut budget, &stop)?;
        n += k;
        Ok(())
    });
    (answer, n)
}

/// A straight edge stored as a spline of many poles is read pole by pole: a short grant and a stop set
/// late in the read both end it where they come.
#[test]
fn a_long_straight_spline_is_paid_pole_by_pole() {
    const POLES: usize = 5000;
    let body = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]], 5.0);
    let e = body.edges().map(Edge::id).min().unwrap();
    let mut draft = body.edit();
    let shape = &mut draft.edge_mut(e).unwrap().shape;
    let EdgeShape::Curve { curve, interval } = shape else {
        unreachable!()
    };
    let (a, b) = (interval.min(), interval.max());
    let at = |k: usize| a + (b - a) * k as f64 / (POLES - 1) as f64;
    let knots = [a].into_iter().chain((0..POLES).map(at)).chain([b]);
    let knots = KnotVector::new(1, knots.collect()).unwrap();
    let poles = (0..POLES).map(|k| curve.point(at(k)).to_array()).collect();
    *curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
    let body = draft.finish(&Document::default()).unwrap().0;
    let v = body.edge(e).unwrap().ends()[0];
    let long = |grant, late| told(grant, late, |paid| along_line(&body, e, v, 1e-5, paid));
    let (way, all) = long(u64::MAX, u64::MAX);
    let length = body
        .edge(e)
        .map(|e| e.start().point().distance(e.end().point()));
    assert!((way.unwrap().unwrap().length() - length.unwrap()).abs() < 1e-9);
    assert!(all >= POLES as u64, "{all}");
    assert!(matches!(
        long(100, u64::MAX),
        (Err(Halt::Exhausted(_)), 100)
    ));
    assert!(matches!(long(u64::MAX, 4000), (Err(Halt::Stopped), 4000)));
}

/// The tip of a pyramid of many sides: neither read there walks more of it than tells the answer.
#[test]
fn a_corner_of_many_edges_is_left_at_the_first_face_too_many() {
    const SIDES: usize = 200;
    let mut points: Vec<Point3> = (0..SIDES)
        .map(|k| {
            let (s, c) = scx_num::fmath::sin_cos(core::f64::consts::TAU * k as f64 / SIDES as f64);
            Point3::new(50.0 * c, 50.0 * s, 0.0)
        })
        .collect();
    points.push(Point3::new(0.0, 0.0, 30.0));
    let mut rings: Vec<Vec<usize>> = (0..SIDES)
        .map(|k| vec![k, (k + 1) % SIDES, SIDES])
        .collect();
    rings.push((0..SIDES).rev().collect());
    let doc = Document::default();
    let body = polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let tip = body.vertices().find(|v| v.point().z > 1.0).unwrap();
    assert_eq!(tip.edges().count(), SIDES);
    let faces: Vec<FaceId> = tip.edges().next().unwrap().fins().map(|f| f.face).collect();
    let tip = tip.id();
    let (three, paid) = told(u64::MAX, u64::MAX, |p| three_edges(&body, tip, p));
    assert!(three.unwrap().is_none() && paid <= 10, "{paid}");
    let (below, paid) = told(u64::MAX, u64::MAX, |p| {
        below_corner(&body, tip, [faces[0], faces[1]], p)
    });
    assert!(below.unwrap().is_none() && paid <= 15, "{paid}");
    // a miss is paid too
    let (short, _) = told(2, u64::MAX, |p| three_edges(&body, tip, p));
    assert!(matches!(short, Err(Halt::Exhausted(_))));
}

/// A bar with `n` tables on it, each top 70 long and 4 high over sides that draw back, and the top's edge
/// on one side of each.
fn tables(n: usize) -> (Brep, Vec<BlendAsk>) {
    let mut corners = vec![
        [-20.0, -5.0],
        [100.0 * n as f64, -5.0],
        [100.0 * n as f64, 0.0],
    ];
    for k in (0..n).rev() {
        let of = [
            [56.0, 0.0],
            [70.0, 14.0],
            [70.0, 18.0],
            [0.0, 18.0],
            [0.0, 14.0],
            [14.0, 0.0],
        ];
        corners.extend(of.map(|[x, z]| [x + 100.0 * k as f64, z]));
    }
    corners.push([-20.0, 0.0]);
    let body = prism(&corners, 50.0);
    let top = |e: &Edge<'_>| {
        let [a, b] = [e.start().point(), e.end().point()];
        a.z > 17.0 && b.z > 17.0 && a.y.abs() < 1e-9 && b.y.abs() < 1e-9
    };
    let asks: Vec<BlendAsk> = body
        .edges()
        .filter(top)
        .map(|e| BlendAsk {
            edges: vec![e.id()],
            size: Size::Radius(mm(6.0)),
            section: scx_surface::blend::Section::Circle,
        })
        .collect();
    assert_eq!(asks.len(), n);
    (body, asks)
}

/// Many ends that have nothing to do with each other cost as much each as a few do; a balance a unit short
/// is spent, and a stop is heard.
#[test]
fn many_ends_are_read_in_proportion_to_them() {
    let read = |n: usize| {
        let (body, asks) = tables(n);
        let doc = Document::default();
        let tol = doc.resolution().approx();
        let clear = Stop::new();
        let mut free = Budget::unlimited();
        let plan = crate::plan::plan(&body, &asks, tol, &mut free, &clear).unwrap();
        let ends = |grant: u64, stop: &Stop| -> (Result<usize, InsertError>, u64) {
            let settings = scx_brep::op::Settings::new();
            let mut scratch = Scratch::new();
            let cx =
                scx_brep::op::Cx::new(&doc, &settings, &mut scratch, stop, &scx_brep::op::NoTrace);
            let (mut budget, links) = (Budget::new(grant), &mut EndLinks::default());
            let found = narrow_ends(&body, &plan, &asks, Reach::Every, links, &mut budget, &cx)
                .and_then(|narrow| {
                    assert!(narrow.is_empty());
                    low_ends(&body, &plan, &asks, links, &mut budget, &cx)
                })
                .map(|low| low.len());
            (found, budget.used())
        };
        let (found, work) = ends(u64::MAX, &clear);
        assert_eq!(found.unwrap(), 2 * n);
        for grant in [work / 3, work - 1] {
            let (short, _) = ends(grant, &clear);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        }
        let set = Stop::new();
        set.set();
        assert!(matches!(ends(u64::MAX, &set).0, Err(InsertError::Stopped)));
        work
    };
    let (few, many) = (read(5), read(40));
    assert!(many <= 9 * few, "{few} for 5, {many} for 40");
}
