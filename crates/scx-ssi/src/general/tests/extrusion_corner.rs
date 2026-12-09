// Written for solidcorex. Apache-2.0.
//! A curve that turns where it crosses a profile corner of an extrusion stays one curve
//! (the pin's `a_corner_on_a_degree_1_knot_line_stays_one_curve`, #18488, and
//! `a_curve_across_profile_corners_is_one_component`).
//!
//! The pin gives a surface of extrusion the `C0` knot lines of its B-spline base
//! (`KnotLines::of_trace`): its knots in the profile's direction are the profile's, and the
//! trace turns its corner on one. scx's general method takes an extrusion only as its exact
//! NURBS image (a procedural operand is refused at once, [`crate::SsiError::Procedural`];
//! callers read the net), whose `u` knots are the generator's: the pin's base lines, which
//! the march already turns on (`March::corner`, row PF2261). These tests hold the answer
//! through the turn on that image, in either order (row PF2180, verified on main).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Extrusion, Procedural, Surface};

use crate::general::{Ends, Traced};
use crate::{Answer, intersect};

type Patch = (Surface, Extent2d);

const TOL: f64 = 1e-6;

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(TOL)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-9)).unwrap()
}

fn rect(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn traced(a: &Patch, b: &Patch) -> Traced {
    let mut budget = Budget::unlimited();
    let zone = scx_num::units::coincident(res(), acc()[0], acc()[1]);
    match intersect(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc(),
        res(),
        zone,
        &mut budget,
        &Stop::new(),
    ) {
        Ok(Answer::Traced(t)) => t,
        other => panic!("{other:?}"),
    }
}

fn nurbs((s, e): &Patch) -> Patch {
    (Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap())), *e)
}

/// The degree-1 polyline through `pts` (`z = 0`), `u` its knots `0, 1, .., n`, swept along
/// `along` over `v` in `[0, 1]`.
fn extruded(pts: &[[f64; 2]], along: Vec3) -> Patch {
    let n = pts.len() - 1;
    let last = f64::from(u32::try_from(n).unwrap());
    let knots: Vec<f64> = core::iter::once(0.0)
        .chain((0..=n).map(|i| f64::from(u32::try_from(i).unwrap())))
        .chain(core::iter::once(last))
        .collect();
    let c = NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        pts.iter().map(|p| [p[0], p[1], 0.0]).collect(),
        None,
    )
    .unwrap();
    let u = Extent1d::new(0.0, last).unwrap();
    let v = Extent1d::new(0.0, 1.0).unwrap();
    let e = Extrusion::new(&Curve::Nurbs(Arc::new(c)), u, along, v).unwrap();
    (
        Surface::Procedural(Arc::new(Procedural::new(e).unwrap())),
        rect(0.0, 0.0, last, 1.0),
    )
}

/// The bilinear net through the plane `z = f(x, y)` over `[x0, x1] x [y0, y1]`, so the
/// general intersection runs.
fn bilinear(f: impl Fn(f64, f64) -> f64, [x0, y0, x1, y1]: [f64; 4]) -> Patch {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = [(x0, y0), (x0, y1), (x1, y0), (x1, y1)]
        .iter()
        .map(|&(x, y)| [x, y, f(x, y)])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(2, 2, pts).unwrap(), None).unwrap();
    (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 1.0, 1.0))
}

fn point(b: &crate::general::Branch, t: f64) -> Point3 {
    let [x, y, z] = b.curve.point(t, Approach::Above).unwrap();
    Point3::new(x, y, z)
}

fn ends(b: &crate::general::Branch) -> [Point3; 2] {
    let ks = b.curve.knots();
    [point(b, ks[0]), point(b, ks[ks.len() - 1])]
}

/// Every point of `b`, 32 per span, within `TOL` of the polyline `legs`.
fn on_polyline(b: &crate::general::Branch, legs: &[Point3]) {
    let to_leg = |p: Point3, a: Point3, c: Point3| {
        let ac = c - a;
        let t = ((p - a).dot(ac) / ac.dot(ac)).clamp(0.0, 1.0);
        (p - (a + ac * t)).length()
    };
    let mut ks = b.curve.knots().to_vec();
    ks.dedup();
    for w in ks.windows(2) {
        for i in 0..=32 {
            let p = point(b, w[0] + (w[1] - w[0]) * f64::from(i) / 32.0);
            let d = legs
                .windows(2)
                .map(|l| to_leg(p, l[0], l[1]))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= TOL, "{p:?} is {d:e} off the polyline");
        }
    }
}

/// The pin's #18488 case: the V profile `(-1, 0) -> (0, 1) -> (1, 0)` swept 2 along z, cut by
/// the plane `z = 1 + 0.3 x + 0.2 y` (a bilinear net). Over the profile point `(x, y)` the
/// plane is at that height, so the intersection is the polyline `(-1, 0, 0.7) -> (0, 1, 1.2)
/// -> (1, 0, 1.3)`: one curve, from one end to the other, through the corner on the
/// profile's knot line `u = 1` (at `v = 0.6`). Either order, the extrusion as its exact
/// NURBS image.
#[test]
fn a_corner_on_a_profile_knot_line_stays_one_curve() {
    let s = extruded(
        &[[-1.0, 0.0], [0.0, 1.0], [1.0, 0.0]],
        Vec3::new(0.0, 0.0, 2.0),
    );
    let p = bilinear(|x, y| 1.0 + 0.3 * x + 0.2 * y, [-2.0, -1.0, 2.0, 2.0]);
    let (a, corner, b) = (
        Point3::new(-1.0, 0.0, 0.7),
        Point3::new(0.0, 1.0, 1.2),
        Point3::new(1.0, 0.0, 1.3),
    );
    let s = nurbs(&s);
    for (x, y, k) in [(s.clone(), p.clone(), 0), (p.clone(), s.clone(), 1)] {
        let t = traced(&x, &y);
        assert_eq!(t.branches.len(), 1, "{:?}", t.branches);
        let br = &t.branches[0];
        assert!(matches!(br.ends, Ends::Open { .. }), "{:?}", br.ends);
        let e = ends(br);
        let near = |p: Point3, q: Point3| (p - q).length() <= TOL;
        assert!(
            (near(e[0], a) && near(e[1], b)) || (near(e[0], b) && near(e[1], a)),
            "{e:?}"
        );
        on_polyline(br, &[a, corner, b]);
        // a knot of the curve at the corner, on the profile's knot line there
        let (at, gap) = br
            .curve
            .knots()
            .iter()
            .map(|&t| (t, (point(br, t) - corner).length()))
            .min_by(|p, q| p.1.total_cmp(&q.1))
            .unwrap();
        assert!(gap <= TOL, "no curve knot at the corner: {gap:e}");
        let Curve2::Nurbs(pc) = &br.pcurves[k] else {
            panic!("{:?}", br.pcurves[k]);
        };
        let [u, v] = pc.point(at, Approach::Above).unwrap();
        assert!((u - 1.0).abs() <= 1e-9, "{u} {v}");
        assert!((v - 0.6).abs() <= TOL, "{u} {v}");
    }
}

/// The pin's `a_curve_across_profile_corners_is_one_component`: the polyline through
/// `(0, 0)`, `(1, 1)`, `(2, -1)`, `(3, 0)` swept along z over `[0, 2]`, cut by
/// `z = 0.5 + x / 4` (a bilinear net), runs across both corners' knot lines as one curve from
/// the extrusion's `u = 0` edge to its `u = 3` edge, either order.
#[test]
fn a_curve_across_two_profile_corners_is_one_curve() {
    let pts = [[0.0, 0.0], [1.0, 1.0], [2.0, -1.0], [3.0, 0.0]];
    let s = extruded(&pts, Vec3::new(0.0, 0.0, 2.0));
    let f = |x: f64, _: f64| 0.5 + 0.25 * x;
    let p = bilinear(f, [-1.0, -2.0, 4.0, 2.0]);
    let legs: Vec<Point3> = pts
        .iter()
        .map(|q| Point3::new(q[0], q[1], f(q[0], q[1])))
        .collect();
    let s = nurbs(&s);
    for (x, y) in [(s.clone(), p.clone()), (p.clone(), s.clone())] {
        let t = traced(&x, &y);
        assert_eq!(t.branches.len(), 1, "{:?}", t.branches);
        let e = ends(&t.branches[0]);
        let near = |p: Point3, q: Point3| (p - q).length() <= TOL;
        let (a, b) = (legs[0], legs[3]);
        assert!(
            (near(e[0], a) && near(e[1], b)) || (near(e[0], b) && near(e[1], a)),
            "{e:?}"
        );
        on_polyline(&t.branches[0], &legs);
    }
}
