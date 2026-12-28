// Written for solidcorex. Apache-2.0.
//! Corners a few floats from another column end. A box's edges along `x`, and their pcurves,
//! are splines that go over a large part of the edge on a span a few floats long. The start
//! lays no column that thin, so the span lies inside a wider cell, and the enclosure must
//! still take the cell apart at the span's ends. It held 90 and not 120.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document, Draft, EdgeId};
use scx_curve::{Chart, ChartKind, Curve, Curve2, OnChart, ParamShift, shifted_nurbs};
use scx_mass::{Settle, Sign, enclose_volume, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate, spline_block};

/// The box's volume.
const TRUTH: f64 = 120.0;

/// A spline along an edge over `[lo, hi]`: its degree, its inner knots, and at each control
/// point the part of the edge it lies at and its step off the edge, out of the box along `y`.
#[derive(Clone)]
struct Along {
    degree: usize,
    range: (f64, f64),
    knots: Vec<f64>,
    at: Vec<(f64, f64)>,
}

impl Along {
    fn new(degree: usize, range: (f64, f64), knots: &[f64], at: &[f64]) -> Self {
        Self {
            degree,
            range,
            knots: knots.to_vec(),
            at: at.iter().map(|&x| (x, 0.0)).collect(),
        }
    }

    fn knots(&self) -> KnotVector {
        let mut k = vec![self.range.0; self.degree + 1];
        k.extend(&self.knots);
        k.extend(vec![self.range.1; self.degree + 1]);
        KnotVector::new(self.degree, k).unwrap()
    }

    fn interval(&self) -> Extent1d {
        Extent1d::new(self.range.0, self.range.1).unwrap()
    }
}

/// The box `[0, 4] x [0, 5] x [0, 6]`.
fn block() -> Draft {
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let map = Affine::from_axes(
        Vec3::new(4.0, 0.0, 0.0),
        Vec3::new(0.0, 5.0, 0.0),
        Vec3::new(0.0, 0.0, 6.0),
        Point3::ORIGIN,
    );
    d.transform(&map, &Document::default()).unwrap();
    d
}

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The box with each edge along `x` the spline `edge`, its pcurve on the face across `z`
/// the spline `flat` and on the face across `y` the spline `side`.
fn splined(edge: &Along, flat: &Along, side: &Along) -> Brep {
    let (plain, mut d) = (finish(block()), block());
    let out = |y: f64| (y - 2.5).signum();
    // An edge along `x`: its ends and its own range.
    let ends = |id: EdgeId| {
        let e = plain.edges().find(|e| e.id() == id).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a box's edge is a curve");
        };
        let (a, b) = (interval.min(), interval.max());
        let (p, q) = (curve.point(a), curve.point(b));
        ((p.x - q.x).abs() > 1.0).then_some((p, q, a, b))
    };
    for e in plain.edges() {
        let Some((p, q, _, _)) = ends(e.id()) else {
            continue;
        };
        let points = edge.at.iter().map(|&(part, step)| {
            let x = p + (q - p) * part;
            [x.x, x.y + step * out(x.y), x.z]
        });
        let c = NurbsCurve::new(edge.knots(), points.collect(), None).unwrap();
        d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval: edge.interval(),
        };
    }
    for f in plain.faces() {
        let s = f.surface();
        let at = |u, v| s.point(Point2::new(u, v));
        let (o, du, dv) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
        let trim = if (du - o).cross(dv - o).z.abs() > 0.5 {
            flat
        } else {
            side
        };
        let rec = d.face_mut(f.id()).unwrap();
        for (lp, rl) in f.loops().zip(&mut rec.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let Some((_, _, a, b)) = ends(u.edge().id()) else {
                    continue;
                };
                let UseGeom::Pcurve { curve, .. } = ru.geom.clone() else {
                    panic!("a box's use has a pcurve");
                };
                let points = trim.at.iter().map(|&(part, step)| {
                    let q = curve.point(a + (b - a) * part);
                    let step = step * out(s.point(q).y);
                    [q.x + step * (du - o).y, q.y + step * (dv - o).y]
                });
                let c = NurbsCurve::new(trim.knots(), points.collect(), None).unwrap();
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c)),
                    interval: trim.interval(),
                };
            }
        }
    }
    finish(d)
}

/// The enclosure of `b` reaches each width asked and holds the box's volume.
fn holds(b: &Brep, name: &str) {
    for width in [1e-3, 1e-9] {
        let mut budget = Budget::new(1_000_000);
        let v = enclose_volume(b, width, &mut budget, &Stop::new()).unwrap();
        assert!(
            v.holds(TRUTH) && v.settle == Settle::Reached && v.width() <= width,
            "{name}, width {width:e}: {v:?}"
        );
    }
}

/// `x` moved up by `n` floats.
fn up(x: f64, n: u64) -> f64 {
    f64::from_bits(x.to_bits() + n)
}

const UNIT: (f64, f64) = (0.0, 1.0);

/// The edges and all their pcurves the polyline of the inner knots `knots` that comes to the
/// parts `at` there.
fn polyline(range: (f64, f64), knots: &[f64], at: &[f64]) -> Brep {
    let c = Along::new(1, range, knots, at);
    splined(&c, &c, &c)
}

#[test]
fn a_short_first_span_is_held() {
    for d in [1e-30, 2e-16, 1.5e-15, 1.7e-15, 1.8e-15, 1e-13] {
        holds(&polyline(UNIT, &[d], &[0.0, 0.25, 1.0]), &format!("{d:e}"));
    }
}

#[test]
fn a_short_last_span_is_held() {
    for n in [1, 2, 15, 16, 17, 100] {
        let k = f64::from_bits(1.0_f64.to_bits() - n);
        let b = polyline(UNIT, &[k], &[0.0, 0.75, 1.0]);
        holds(&b, &format!("{n} floats"));
    }
}

/// From an even and from an odd float: the middle of a span one float wide rounds onto one
/// end or the other, and at its far end a curve is read on the next span.
#[test]
fn a_short_span_inside_an_edge_is_held() {
    for k in [0.4, up(0.4, 1)] {
        for n in [1, 2, 3, 32, 33] {
            let b = polyline(UNIT, &[k, up(k, n)], &[0.0, 0.3, 0.55, 1.0]);
            holds(&b, &format!("{k:?}, {n} floats"));
        }
    }
}

#[test]
fn two_short_spans_together_are_held() {
    for (knots, at) in [
        (vec![7e-16, 1.4e-15], vec![0.0, 0.2, 0.3, 1.0]),
        (vec![1.5e-15, 3e-15], vec![0.0, 0.2, 0.3, 1.0]),
        (vec![1.5e-15, 1.0 - 1e-15], vec![0.0, 0.2, 0.8, 1.0]),
        (
            vec![0.4, up(0.4, 5), up(0.4, 9)],
            vec![0.0, 0.3, 0.4, 0.5, 1.0],
        ),
    ] {
        holds(&polyline(UNIT, &knots, &at), &format!("{knots:?}"));
    }
}

/// How close is too close grows with the parameter: far out a longer span is dropped.
#[test]
fn a_short_span_far_out_is_held() {
    for n in [1, 4, 15, 17] {
        let b = polyline((1e3, 1e3 + 1.0), &[up(1e3, n)], &[0.0, 0.25, 1.0]);
        holds(&b, &format!("1e3, {n} floats"));
        let k = 1e6 + 0.5;
        let b = polyline((1e6, 1e6 + 1.0), &[k, up(k, n)], &[0.0, 0.3, 0.55, 1.0]);
        holds(&b, &format!("1e6, {n} floats"));
    }
}

/// Quadratics: a double knot is a corner, a simple one a jump of the second derivative.
#[test]
fn a_short_span_of_a_quadratic_is_held() {
    let (d, k, l) = (1.5e-15, 0.4, up(0.4, 7));
    for (knots, at) in [
        (vec![d, d], vec![0.0, 0.1, 0.25, 0.7, 1.0]),
        (vec![d], vec![0.0, 0.1, 0.6, 1.0]),
        (vec![k, k, l, l], vec![0.0, 0.1, 0.25, 0.3, 0.5, 0.7, 1.0]),
        (vec![k, l, l], vec![0.0, 0.1, 0.25, 0.5, 0.7, 1.0]),
    ] {
        let c = Along::new(2, UNIT, &knots, &at);
        holds(&splined(&c, &c, &c), &format!("{knots:?}"));
    }
}

/// Corners of the edge alone: it steps off its line and back, and one pcurve or none goes with
/// it. The strips hold what lies between, though no column ends at the corners. Read as smooth
/// they held nothing there, and the enclosure was off by the step's area times the height.
#[test]
fn corners_of_an_edge_alone_are_held() {
    let straight = Along::new(1, UNIT, &[], &[0.0, 1.0]);
    for step in [1e-9, 1e-6, 5e-5] {
        let mut edge = Along::new(1, UNIT, &[0.1, 0.12, 0.14], &[0.0, 0.1, 0.12, 0.14, 1.0]);
        edge.at[2].1 = step;
        for flat in [&straight, &edge] {
            let b = splined(&edge, flat, &straight);
            holds(&b, &format!("{step:e}, {} knots", flat.knots.len()));
        }
    }
    // The same on two spans a few floats long, which the pcurves have too.
    let knots = [0.4, up(0.4, 5), up(0.4, 10)];
    let side = Along::new(1, UNIT, &knots, &[0.0, 0.1, 0.5, 0.9, 1.0]);
    let mut edge = side.clone();
    edge.at[2].1 = 5e-5;
    holds(&splined(&edge, &edge, &side), "short spans");
}

/// A cubic edge of many spans, off its line and back at each, whose pcurves are straight. A
/// strip's cell is the sum of its runs, so the knots cost a series each and not a cell each
/// (it took 1628 cells).
#[test]
fn an_edge_of_many_spans_takes_few_cells() {
    let knots: Vec<f64> = (1..200).map(|i| f64::from(i) / 200.0).collect();
    let mut edge = Along::new(3, UNIT, &knots, &[]);
    let k = edge.knots();
    let k = k.knots();
    let last = k.len() - 5;
    edge.at = (0..=last)
        .map(|i| {
            let part = (k[i + 1] + k[i + 2] + k[i + 3]) / 3.0;
            let off = i % 2 == 1 && i != last;
            (part, if off { 1e-6 } else { 0.0 })
        })
        .collect();
    let straight = Along::new(1, UNIT, &[], &[0.0, 1.0]);
    let b = splined(&edge, &straight, &straight);
    holds(&b, "200 spans");
    let v = enclose_volume(&b, 1e-9, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(v.cells <= 60, "{v:?}");
}

/// The box with each edge along `x` a polyline of one inner knot at `d`, a quarter of the way,
/// moved by `shift`, and its pcurves that polyline through the planes' charts, moved too: what
/// an edge put on another parameter has.
fn on_charts(d: f64, shift: ParamShift) -> Brep {
    let (plain, mut b) = (finish(block()), block());
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let on = shift.extent(unit).unwrap();
    let along = |id: EdgeId| {
        let e = plain.edges().find(|e| e.id() == id).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a box's edge is a curve");
        };
        let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
        let k = KnotVector::new(1, vec![0.0, 0.0, d, 1.0, 1.0]).unwrap();
        let points = [p, p + (q - p) * 0.25, q].map(|p| [p.x, p.y, p.z]);
        ((p.x - q.x).abs() > 1.0).then(|| NurbsCurve::new(k, points.to_vec(), None).unwrap())
    };
    for e in plain.edges() {
        if let Some(c) = along(e.id()) {
            b.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(shifted_nurbs(&c, shift).unwrap())),
                interval: on,
            };
        }
    }
    for f in plain.faces() {
        let Surface::Plane(p) = f.surface() else {
            panic!("a box's face is a plane");
        };
        let chart = Chart::new(*p.frame(), Sense::Forward, ChartKind::Plane).unwrap();
        let rec = b.face_mut(f.id()).unwrap();
        for (lp, rl) in f.loops().zip(&mut rec.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let Some(c) = along(u.edge().id()) else {
                    continue;
                };
                let c = Curve::Nurbs(Arc::new(c));
                let ends = [0.0, 1.0].map(|t| chart.inverse(c.point(t)));
                let c = OnChart::new(c, chart, unit, ends).unwrap();
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::OnChart(Arc::new(c.reparametrized(shift).unwrap())),
                    interval: on,
                };
            }
        }
    }
    finish(b)
}

/// The corner of a moved pcurve lies between two floats, and the part of a short span that is
/// a rounding long is no rounding of the edge. Width 1e-9 is out of reach there: it was
/// reached off the volume, by 7.5e-7 for the first body and 6.2e-7 for the second.
#[test]
fn a_corner_between_two_floats_is_held() {
    for (d, by, wide) in [(1.03e-9, 0.37, 1e-4), (1.03e-6, 1e3, 1e-4)] {
        let b = on_charts(d, ParamShift::try_affine(by, 1.0).unwrap());
        let v = enclose_volume(&b, wide, &mut Budget::new(1_000_000), &Stop::new()).unwrap();
        assert!(v.holds(TRUTH) && v.settle == Settle::Reached, "{v:?}");
        if let Ok(v) = enclose_volume(&b, 1e-9, &mut Budget::new(100_000), &Stop::new()) {
            assert!(v.holds(TRUTH), "{v:?}");
        }
    }
    // No short span: as narrow as at the edge's own parameter.
    let b = on_charts(0.3, ParamShift::try_affine(0.37, 0.3).unwrap());
    holds(&b, "a long span");
}

/// The sign's coarse columns over such a span are laid as span cells when they refine.
#[test]
fn a_body_with_short_spans_has_a_positive_sign() {
    let b = polyline(UNIT, &[1.5e-15], &[0.0, 0.25, 1.0]);
    for s in b.shells().filter(|s| s.region().is_solid()) {
        let (mut scratch, mut budget) = (Scratch::new(), Budget::new(1_000_000));
        let sign = volume_sign(&b, s.id(), &mut scratch, &mut budget, &Stop::new());
        assert_eq!(sign.unwrap(), Sign::Positive);
    }
}

/// The cylinder of radius 1 and height 2, each rim one closed edge: a rational quadratic of four
/// quarter arcs that meet at `knots`. Its pcurve is the same spline on the cap; the wall is the
/// net ruled between the two rims, with straight trims.
fn splined_cylinder(knots: [f64; 3]) -> Brep {
    let body = || generate(Kind::Cylinder, 0, 1).unwrap().draft;
    let (plain, mut d) = (finish(body()), body());
    let [a, b, c] = knots;
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, a, a, b, b, c, c, 1.0, 1.0, 1.0]).unwrap();
    let weight = |i: usize| {
        if i.is_multiple_of(2) {
            1.0
        } else {
            0.5_f64.sqrt()
        }
    };
    let over = Extent1d::new(0.0, 1.0).unwrap();
    // Each rim's control points, the lower rim first.
    let mut rims: Vec<(EdgeId, Vec<Point3>)> = Vec::new();
    for e in plain.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a cylinder's edge is a curve");
        };
        let Curve::Circle(_) = curve else { continue };
        let q = |i: usize| curve.point(interval.min() + interval.length() * i as f64 / 4.0);
        let points = (0..9).map(|i| match (q(i / 2), i % 2) {
            (p, 0) => p,
            // The tangents at an arc's ends meet across the arc from the centre.
            (p, _) => p + ((q(i / 2 + 1) - q(0)) - (q(2) - q(0)) * 0.5),
        });
        rims.push((e.id(), points.collect()));
    }
    rims.sort_by(|a, b| a.1[0].z.total_cmp(&b.1[0].z));
    assert_eq!(rims.len(), 2);
    for (id, points) in &rims {
        let at = points.iter().map(|p| [p.x, p.y, p.z]).collect();
        let c = NurbsCurve::new(kv(), at, Some((0..9).map(weight).collect())).unwrap();
        d.edge_mut(*id).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval: over,
        };
    }
    for f in plain.faces() {
        let s = f.surface();
        let rec = d.face_mut(f.id()).unwrap();
        let cap = matches!(s, Surface::Plane(_));
        let at = |u, v| s.point(Point2::new(u, v));
        let (o, du, dv) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
        // The wall's `u` at its seam and round from there.
        let turn = f.loops().flat_map(|lp| lp.uses()).flat_map(|u| {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                panic!("a use has a pcurve");
            };
            [interval.min(), interval.max()].map(|t| curve.point(t).x)
        });
        let (from, to) = turn.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
            (a.min(x), b.max(x))
        });
        for (lp, rl) in f.loops().zip(&mut rec.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let UseGeom::Pcurve { curve, interval } = ru.geom.clone() else {
                    panic!("a use has a pcurve");
                };
                let rim = rims.iter().find(|r| r.0 == u.edge().id());
                let interval = if rim.is_some() { over } else { interval };
                let c = if let (true, Some((_, points))) = (cap, rim) {
                    let flat = points
                        .iter()
                        .map(|&p| [(p - o).dot(du - o), (p - o).dot(dv - o)]);
                    let w = (0..9).map(weight).collect();
                    NurbsCurve::new(kv(), flat.collect(), Some(w))
                } else {
                    let UseGeom::Pcurve { interval: old, .. } = u.geom() else {
                        panic!("a use has a pcurve");
                    };
                    let ends = [old.min(), old.max()].map(|t| {
                        let q = curve.point(t);
                        let up = if s.point(q).z > 1.0 { 1.0 } else { 0.0 };
                        [
                            if q.x - from > 0.5 * (to - from) {
                                1.0
                            } else {
                                0.0
                            },
                            up,
                        ]
                    });
                    let (a, b) = (interval.min(), interval.max());
                    let k = KnotVector::new(1, vec![a, a, b, b]).unwrap();
                    NurbsCurve::new(k, ends.to_vec(), None)
                };
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c.unwrap())),
                    interval,
                };
            }
        }
        if !cap {
            let both = (0..9).flat_map(|i| [i, i]);
            let points = (0..9).flat_map(|i| [rims[0].1[i], rims[1].1[i]]);
            let net = Net::new(9, 2, points.map(|p| [p.x, p.y, p.z]).collect()).unwrap();
            let w = Net::new(9, 2, both.map(weight).collect()).unwrap();
            let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let wall = NurbsSurface::new(kv(), up, net, Some(w)).unwrap();
            rec.surface = Surface::Nurbs(Arc::new(wall));
        }
    }
    finish(d)
}

/// Closed rational trims: a quarter of each rim, or two, lies on a span a few floats long beside
/// the vertex. All but the first had a wrong volume, off by 0.02 to 1.57 of 6.28.
/// Away from the vertex the wall's own spans are as short, and the enclosure may run out of its
/// budget; what it states must hold.
#[test]
fn a_short_span_of_a_closed_trim_is_held() {
    let truth = 2.0 * std::f64::consts::PI;
    for (knots, reached) in [
        ([0.25, 0.5, 0.75], true),
        ([1.5e-15, 0.5, 0.75], true),
        ([4e-16, 0.5, 0.75], true),
        ([7e-16, 1.4e-15, 0.5], true),
        ([up(0.4, 1), up(0.4, 2), 0.75], false),
    ] {
        let b = splined_cylinder(knots);
        for width in [1e-3, 1e-9] {
            let mut budget = Budget::new(1_000_000);
            match enclose_volume(&b, width, &mut budget, &Stop::new()) {
                Ok(v) => assert!(
                    v.holds(truth) && (!reached || v.width() <= width),
                    "{knots:?}, width {width:e}: {v:?}"
                ),
                Err(e) => assert!(!reached, "{knots:?}, width {width:e}: {e:?}"),
            }
        }
    }
}

/// The body of [`splined`] with every pcurve and edge along `x` the spline `c`, each face across
/// `z` a net on its plane with a knot line at `x`, which those trims cross.
fn over_a_line(c: &Along, x: f64) -> Brep {
    let body = splined(c, c, c);
    let mut d = body.edit();
    for f in body.faces() {
        let s = f.surface();
        let at = |u, v| s.point(Point2::new(u, v));
        let (o, u, v) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
        let (du, dv) = (u - o, v - o);
        if du.cross(dv).z.abs() < 0.5 {
            continue;
        }
        // The coordinate that runs along `x` has the line there, the other one off the face.
        let line = |along: f64| {
            if along.abs() > 0.5 {
                (x - o.x) * along
            } else {
                15.0
            }
        };
        let (us, vs) = ([-20.0, line(du.x), 20.0], [-20.0, line(dv.x), 20.0]);
        let points = us.iter().flat_map(|&u| vs.map(|v| at(u, v)));
        let net = Net::new(3, 3, points.map(|p| [p.x, p.y, p.z]).collect()).unwrap();
        let kv = |k: [f64; 3]| KnotVector::new(1, vec![k[0], k[0], k[1], k[2], k[2]]).unwrap();
        let plane = NurbsSurface::new(kv(us), kv(vs), net, None).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(plane));
    }
    finish(d)
}

/// Corners beside the place where the trims cross a line of the face's net. The part of a column
/// about a crossing is read by the box form, which must join both sides of a corner in it.
#[test]
fn a_corner_beside_a_crossed_line_is_held() {
    for start in [0.0, 1e3] {
        let k: f64 = start + 0.4;
        for (n, m) in [(1, 1), (2, 5), (5, 5), (9, 1), (9, 17), (17, 9)] {
            let knots = [f64::from_bits(k.to_bits() - n), up(k, m)];
            // A quarter of the edge between the corners, or next to none of it.
            for at in [[0.0, 0.3, 0.55, 1.0], [0.0, 0.4 - 1e-9, 0.4 + 2e-9, 1.0]] {
                let c = Along::new(1, (start, start + 1.0), &knots, &at);
                holds(&over_a_line(&c, 1.6), &format!("{start} -{n} +{m} {at:?}"));
            }
        }
    }
}

/// The volume of a block over a polyline from `x = 0` to `10`, its back at `y = 5` and 3 high:
/// a trapezium for each step, the steps even in `x`.
fn under(ys: &[f64]) -> f64 {
    let step = 10.0 / (ys.len() - 1) as f64;
    let areas = ys.windows(2).map(|w| step * (5.0 - 0.5 * (w[0] + w[1])));
    3.0 * areas.sum::<f64>()
}

/// A wall over a polyline of 20 spans: the rims' corners lie on the wall's knot lines, which
/// their trims cross between two floats or at one. The columns end at the corners, and the
/// corners cost nothing (a strip that ends beside its corner took a run or a split for each).
#[test]
fn a_wall_over_a_spline_costs_no_more_for_its_corners() {
    let ys: Vec<f64> = (0..=20)
        .map(|i| 1.0 + 0.3 * f64::from(i * 7 % 5) / 4.0)
        .collect();
    let net: Vec<[f64; 2]> = ys
        .iter()
        .zip(0..)
        .map(|(&y, i)| [0.5 * f64::from(i), y])
        .collect();
    for shift in [ParamShift::NONE, ParamShift::try_affine(0.37, 0.3).unwrap()] {
        let mut k = vec![0.0];
        k.extend((0..=20).map(|i| f64::from(i) / 20.0));
        k.push(1.0);
        let doc = Document::default();
        let mut s = spline_block((1, &k), &net, 5.0, [0.0, 3.0], &doc).unwrap();
        if shift != ParamShift::NONE {
            let on = [(Extent1d::new(0.0, 1.0).unwrap(), shift)];
            s.draft.split_edge_into(s.foot, &on).unwrap();
        }
        let b = finish(s.draft);
        let mut budget = Budget::new(1_000_000);
        let v = enclose_volume(&b, 1e-9, &mut budget, &Stop::new()).unwrap();
        assert!(v.settle == Settle::Reached && v.cells <= 164, "{v:?}");
        // some 5,200 for the cells, and a unit for each piece the start reads
        assert!(budget.used() <= 5300, "{}", budget.used());
        // the closed form is rounded some ten times
        let miss = (v.lo - under(&ys)).max(under(&ys) - v.hi);
        assert!(miss < 1e-12, "{v:?}, {}", under(&ys));
    }
}

/// Where a corner at no float leaves a range wider than asked, the enclosure says so once
/// little else is left of it, and does not go on to the cell cap.
#[test]
fn a_width_out_of_reach_ends_soon() {
    for (d, by) in [(1.03e-9, 0.37), (1.03e-6, 1e3)] {
        let b = on_charts(d, ParamShift::try_affine(by, 1.0).unwrap());
        let mut budget = Budget::new(20_000);
        let v = enclose_volume(&b, 1e-9, &mut budget, &Stop::new()).unwrap();
        assert!(v.holds(TRUTH) && v.settle == Settle::Floor, "{v:?}");
        assert!(v.width() < 1e-4 && v.cells < 500, "{v:?}");
    }
}
