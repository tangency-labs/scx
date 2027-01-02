// Written for solidcorex. Apache-2.0.
//! A boundary surface between two edges whose joints are at the same places but for a rounding
//! has one knot for each: no span of no length, in which neither the surface nor its edges have a
//! tangent that can be read.
//!
//! The edges run along the cubic (0, -80), (80, -1), (80, 1), (0, 80) between `y = -60` and 60, at
//! `z = 0` and `H`, each the end of a flat sheet. Held G1 to both, the surface is the edge moved
//! along its normal by `H v (1 - v) (1 - 2 v)` at the height `H (3 v^2 - 2 v^3)`. At `H = 300` that
//! is at most 28.87, less than the edge's least radius 30.755, so it has no fold. The move is odd
//! about `v = 1/2`, so what the edge's bend adds to the area on one side it takes on the other:
//! the area is the edge's length times the length of that profile.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::{EndOrder, Join, Made, RuledSide, ruled};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surfacing::bridge::{BoundaryCurve, BoundaryFace, CurveSource, boundary_surface};

/// The pieces each edge is written in.
const PIECES: usize = 64;
const HIGH: f64 = 300.0;

fn doc() -> Document {
    Document::default()
}

/// The bend's point and derivative at `t`.
fn bend(t: f64) -> [[f64; 2]; 2] {
    let q = [[0.0, -80.0], [80.0, -1.0], [80.0, 1.0], [0.0, 80.0]];
    let s = 1.0 - t;
    let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let d = [3.0 * s * s, 6.0 * s * t, 3.0 * t * t];
    let at = |i: usize| (0..4).map(|k| b[k] * q[k][i]).sum();
    let way = |i: usize| (0..3).map(|k| d[k] * (q[k + 1][i] - q[k][i])).sum();
    [[at(0), at(1)], [way(0), way(1)]]
}

/// The bend between `y = -60` and 60 by its length: its parameter at each joint's share of it, and
/// the length.
fn by_length(joint: impl Fn(usize) -> f64) -> (Vec<f64>, f64) {
    let (mut lo, mut hi) = (0.0, 0.5);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if bend(m)[0][1] < -60.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    let steps = 20_000;
    let h = (1.0 - 2.0 * lo) / f64::from(steps);
    let speed = |t: f64| {
        let [_, d] = bend(t);
        hypot(d[0], d[1])
    };
    let mut so_far = vec![0.0];
    for i in 0..steps {
        let a = lo + h * f64::from(i);
        let step = h / 6.0 * (speed(a) + 4.0 * speed(a + 0.5 * h) + speed(a + h));
        so_far.push(so_far.last().unwrap() + step);
    }
    let long = *so_far.last().unwrap();
    let at = (0..=PIECES)
        .map(|k| {
            let want = long * if k == PIECES { 1.0 } else { joint(k).max(0.0) };
            let i = so_far[1..so_far.len() - 1].partition_point(|x| *x <= want);
            let t = lo + h * i as f64;
            let rest = want - so_far[i];
            t + rest / speed(t + 0.5 * rest / speed(t))
        })
        .collect();
    (at, long)
}

/// The bend at the height `z`, run by its length in `PIECES` cubic pieces with its own point and
/// direction at each joint. Joint `k` is at `joint(k)`, held twice, or three times where `full` has
/// it.
fn edge(z: f64, joint: impl Fn(usize) -> f64, full: &[usize]) -> NurbsCurve<3> {
    let (at, long) = by_length(&joint);
    let share = |k: usize| {
        if k == 0 || k == PIECES {
            (k / PIECES) as f64
        } else {
            joint(k)
        }
    };
    let mut knots = vec![0.0; 4];
    let mut points = Vec::new();
    for (k, t) in at.iter().enumerate() {
        let [p, d] = bend(*t);
        // a third of a piece that goes from the share `a` to `b`, as a step of the parameter
        let third = |a: usize, b: usize| long * (share(b) - share(a)) / 3.0 / hypot(d[0], d[1]);
        let mut put = |by: f64| points.push([p[0] + by * d[0], p[1] + by * d[1], z]);
        let end = k == 0 || k == PIECES;
        if k > 0 {
            put(-third(k - 1, k));
        }
        if end || full.contains(&k) {
            put(0.0);
        }
        if k < PIECES {
            put(third(k, k + 1));
        }
        if !end {
            let held = if full.contains(&k) { 3 } else { 2 };
            knots.extend(core::iter::repeat_n(joint(k), held));
        }
    }
    knots.extend([1.0; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// Joint `k` at its share less `off` of what is left of the edge: the share of a length counted
/// from a start that far off.
fn shares(off: f64) -> impl Fn(usize) -> f64 {
    move |k| {
        let s = k as f64 / PIECES as f64;
        s - off * (1.0 - s)
    }
}

/// The flat sheet from `edge` to the line `x = to`, and `edge` as a curve of a boundary surface.
fn sheet(edge: NurbsCurve<3>, to: f64, order: EndOrder) -> (Brep, BoundaryCurve) {
    let z = edge.points()[0][2];
    let side = |c| RuledSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap());
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let line = NurbsCurve::new(kv, vec![[to, -60.0, z], [to, 60.0, z]], None).unwrap();
    let doc = doc();
    let (a, b) = if to < 0.0 { (line, edge) } else { (edge, line) };
    let body = ruled(&side(a), &side(b), Join::Same, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let bent = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            mid.distance(Point3::new(60.0, 0.0, z)) < 1e-3
        }
        EdgeShape::Collapsed => false,
    };
    let edge = body.edges().find(bent).unwrap().id();
    let curve = BoundaryCurve {
        source: CurveSource::Edge {
            body: body.clone(),
            edge,
        },
        order,
        strength: Some(1.0),
    };
    (body, curve)
}

fn made(u: &[BoundaryCurve], v: &[BoundaryCurve]) -> Made<BoundaryFace> {
    boundary_surface(u, v, &mut PlainCx::new().cx(&doc())).unwrap()
}

/// The full check's findings on `b`.
fn found(b: &Brep) -> Vec<String> {
    let doc = doc();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    found.list.iter().map(|f| format!("{f:?}")).collect()
}

/// The surface's breaks along the edges.
fn breaks(m: &Made<BoundaryFace>) -> Vec<f64> {
    let Surface::Nurbs(s) = m.body.face(m.faces.face).unwrap().surface() else {
        panic!("not a spline surface");
    };
    // along the edges run the more
    let of = |axis| -> Vec<f64> { s.knot_vector(axis).breakpoints().map(|b| b.0).collect() };
    let (u, v) = (of(ParamAxis::U), of(ParamAxis::V));
    if u.len() > v.len() { u } else { v }
}

fn narrowest(m: &Made<BoundaryFace>) -> f64 {
    let steps = breaks(m)
        .windows(2)
        .map(|w| w[1] - w[0])
        .collect::<Vec<_>>();
    steps.into_iter().fold(1.0, f64::min)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-6).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area by the closed form above: the edge's length times the profile's.
fn closed_form() -> f64 {
    let n = 20_000;
    let speed = |v: f64| HIGH * hypot(1.0 - 6.0 * v + 6.0 * v * v, 6.0 * v * (1.0 - v));
    let h = 1.0 / f64::from(n);
    let sum: f64 = (0..n).map(|i| speed(h * (f64::from(i) + 0.5))).sum();
    by_length(shares(0.0)).1 * sum * h
}

#[test]
fn a_surface_between_two_bends_has_one_knot_for_a_joint_of_both() {
    let want = closed_form();
    for (a, b, full) in [
        (0.0, 0.0, [vec![], vec![]]),
        (4.05e-16, 0.0, [vec![], vec![]]),
        (4.05e-16, 5e-15, [vec![], vec![]]),
        (4.05e-16, 4.2e-16, [vec![3, 4, 5], vec![]]),
        (0.0, 4.05e-16, [vec![3, 4, 5], vec![]]),
    ] {
        let low = sheet(edge(0.0, shares(a), &full[0]), -200.0, EndOrder::G1);
        let high = sheet(edge(HIGH, shares(b), &full[1]), 200.0, EndOrder::G1);
        assert_eq!(found(&low.0), Vec::<String>::new());
        assert_eq!(found(&high.0), Vec::<String>::new());
        for u in [
            [low.1.clone(), high.1.clone()],
            [high.1.clone(), low.1.clone()],
        ] {
            let m = made(&u, &[]);
            assert!(narrowest(&m) > 1e-4, "{a:e} {b:e}: {:e}", narrowest(&m));
            assert_eq!(found(&m.body), Vec::<String>::new(), "{a:e} {b:e}");
            // the tangents across are fitted to 1e-4 of their length, 300
            let got = area_of(&m.body);
            assert!((got - want).abs() < 1e-6 * want, "{got} for {want}");
        }
    }
}

#[test]
fn networks_over_such_edges_have_one_knot_for_a_joint_too() {
    let curve = |z, off| sheet(edge(z, shares(off), &[]), 200.0, EndOrder::G0).1;
    let u = [curve(0.0, 4.05e-16), curve(HIGH, 5e-15)];
    let (at, _) = by_length(shares(0.0));
    let bowed = |k: usize| {
        let [p, _] = bend(at[k]);
        let on = (0..=8).map(|i| {
            let v = f64::from(i) / 8.0;
            Point3::new(p[0] + 40.0 * v * (1.0 - v), p[1], HIGH * v)
        });
        BoundaryCurve {
            source: CurveSource::Points(on.collect()),
            order: EndOrder::G0,
            strength: Some(1.0),
        }
    };
    for v in [vec![], vec![0, 64], vec![0, 32, 64], vec![32]] {
        let across: Vec<_> = v.iter().map(|k| bowed(*k)).collect();
        let m = made(&u, &across);
        assert!(narrowest(&m) > 1e-4, "{v:?}: {:e}", narrowest(&m));
        assert_eq!(found(&m.body), Vec::<String>::new(), "{v:?}");
    }
}

#[test]
fn two_joints_that_lie_apart_stay_two() {
    // 2e-5 along the edge, twice the resolution, and a hundredth of it
    let (_, long) = by_length(shares(0.0));
    for apart in [2e-5 / long, 1e-7 / long] {
        let moved = move |k: usize| shares(0.0)(k) + if k == 20 { apart } else { 0.0 };
        let low = sheet(edge(0.0, shares(0.0), &[]), -200.0, EndOrder::G0).1;
        let high = sheet(edge(HIGH, moved, &[]), 200.0, EndOrder::G0).1;
        let all = breaks(&made(&[low, high], &[]));
        for joint in [shares(0.0)(20), moved(20)] {
            assert!(
                all.iter().any(|b| b.to_bits() == joint.to_bits()),
                "{apart:e}: no knot at {joint}"
            );
        }
    }
}
