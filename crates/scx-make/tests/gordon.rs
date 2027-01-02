// Written for solidcorex. Apache-2.0.
//! Gordon surfaces (research 75 `MK11b`) judged against truth:
//!
//! - a network of lines on a hyperbolic paraboloid is the bilinear patch exactly, a curve
//!   given backwards included;
//! - a network of parabolas on `z = x^2 - y^2`, unevenly spaced, is that surface exactly;
//! - arcs and lines give the exact cylinder, the arcs' weights carried into the lines;
//! - a network whose crossings are not at common parameters is refitted, its curves proved
//!   within the zone and sampled on it;
//! - one curve across two sections builds through all three, exact or refitted, and is
//!   refused across opposite ends or an end and partway; two sections that meet at one end
//!   (exactly or to rounding) and the curve across their other ends give the side where they
//!   meet as that one point (#27655), the quarter disc of two radii and an arc its disc;
//! - a network whose surface turns back on itself is refused by name (#4531);
//! - a family's size, a pair not crossing or crossing twice and crossings out of order are
//!   refused, as are curves running together; a curve past the outer curves is cut at its
//!   outer crossings; the stop and the budget are honoured.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    GordonFaces, GordonFit, PatchError, PatchRefusal, PatchSide, gordon, gordon_or_flat,
    loft_curves, seamed, surface_turns_back, tube,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

fn doc() -> Document {
    Document::default()
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The quadratic Bezier curve of three points.
fn quadratic(a: Point3, b: Point3, c: Point3) -> PatchSide {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(k, vec![a.to_array(), b.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

/// The arc of radius `r` about the z axis at height `z`, from angle `a0` to `a1`.
fn arc(z: f64, r: f64, a0: f64, a1: f64) -> PatchSide {
    let frame = Frame::new(
        p(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(a0, a1).unwrap(),
    )
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Point3 {
    Point3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
}

fn bounded(b: SpanBound) -> f64 {
    match b {
        SpanBound::Bounded(x) => x.mm(),
        SpanBound::Unbounded => panic!("unbounded"),
    }
}

fn made(us: &[PatchSide], vs: &[PatchSide]) -> (NurbsSurface<3>, GordonFaces) {
    let m = gordon(us, vs, &mut PlainCx::new().cx(&doc())).unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    (s, m.faces)
}

#[track_caller]
fn all_within(f: &GordonFaces) {
    for &b in f.us.iter().chain(&f.vs) {
        assert!(bounded(b) <= zone(), "{b:?}");
    }
}

fn grid() -> impl Iterator<Item = (f64, f64)> {
    (0..=10).flat_map(|i| (0..=10).map(move |j| (f64::from(i) / 10.0, f64::from(j) / 10.0)))
}

#[test]
fn a_network_of_lines_is_the_bilinear_patch() {
    // z = x y over [0, 2] x [0, 1]; the middle v-curve given backwards.
    let us: Vec<_> = [0.0, 0.5, 1.0]
        .iter()
        .map(|&y| line(p(0.0, y, 0.0), p(2.0, y, 2.0 * y)))
        .collect();
    let vs = vec![
        line(p(0.0, 0.0, 0.0), p(0.0, 1.0, 0.0)),
        line(p(1.0, 1.0, 1.0), p(1.0, 0.0, 0.0)),
        line(p(2.0, 0.0, 0.0), p(2.0, 1.0, 2.0)),
    ];
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        let got = at(&s, u, v);
        let want = p(2.0 * u, v, 2.0 * u * v);
        assert!(got.distance(want) <= 1e-12, "{u} {v}: {got:?}");
    }
}

#[test]
fn a_network_of_parabolas_is_its_quadric() {
    // z = x^2 - y^2 over [-1, 1]^2, the v-curves at x = -1, 0.5, 1.
    let us: Vec<_> = [-1.0, 0.0, 1.0]
        .iter()
        .map(|&y| {
            let yy = y * y;
            quadratic(
                p(-1.0, y, 1.0 - yy),
                p(0.0, y, -1.0 - yy),
                p(1.0, y, 1.0 - yy),
            )
        })
        .collect();
    let vs: Vec<_> = [-1.0, 0.5, 1.0]
        .iter()
        .map(|&x| {
            let xx = x * x;
            quadratic(
                p(x, -1.0, xx - 1.0),
                p(x, 0.0, xx + 1.0),
                p(x, 1.0, xx - 1.0),
            )
        })
        .collect();
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!((q.x - (2.0 * u - 1.0)).abs() <= 1e-12);
        assert!((q.y - (2.0 * v - 1.0)).abs() <= 1e-12);
        assert!(
            (q.z - (q.x * q.x - q.y * q.y)).abs() <= 1e-12,
            "{u} {v}: {q:?}"
        );
    }
}

#[test]
fn arcs_and_lines_give_the_exact_cylinder() {
    let r = 2.0;
    let us: Vec<_> = [0.0, 1.0, 3.0]
        .iter()
        .map(|&z| arc(z, r, 0.0, FRAC_PI_2))
        .collect();
    let vs: Vec<_> = [0.0, FRAC_PI_4, FRAC_PI_2]
        .iter()
        .map(|&a| {
            let (x, y) = (r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a));
            line(p(x, y, 0.0), p(x, y, 3.0))
        })
        .collect();
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        let radius = scx_num::fmath::hypot(q.x, q.y);
        assert!((radius - r).abs() <= 1e-12, "{u} {v}: {radius}");
        assert!((-1e-12..=3.0 + 1e-12).contains(&q.z));
    }
}

#[test]
fn crossings_off_common_parameters_are_refitted() {
    // z = x y; the middle v-curve slants, so the u-curves cross it at x = 0.2, 0.5, 0.8.
    let us: Vec<_> = [0.0, 1.0, 2.0]
        .iter()
        .map(|&y| line(p(0.0, y, 0.0), p(1.0, y, y)))
        .collect();
    let slant = |y: f64| p(0.2 + 0.3 * y, y, (0.2 + 0.3 * y) * y);
    // The quadratic through slant(0), slant(1), slant(2) at 0, 1/2, 1 is slant itself.
    let mid = {
        let (a, m, b) = (slant(0.0), slant(1.0), slant(2.0));
        p(
            2.0 * m.x - 0.5 * (a.x + b.x),
            2.0 * m.y - 0.5 * (a.y + b.y),
            2.0 * m.z - 0.5 * (a.z + b.z),
        )
    };
    let vs = vec![
        line(p(0.0, 0.0, 0.0), p(0.0, 2.0, 0.0)),
        quadratic(slant(0.0), mid, slant(2.0)),
        line(p(1.0, 0.0, 0.0), p(1.0, 2.0, 2.0)),
    ];
    let (s, f) = made(&us, &vs);
    let GordonFit::Refitted { points } = f.fit else {
        panic!("not refitted: {:?}", f.fit);
    };
    assert!(points >= 8);
    all_within(&f);
    // The slant runs by its length, so the middle u-curve crosses it off its middle, and its
    // iso-curve is at the mean of the crossings' shares: where the left side reaches y = 1.
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let v = 0.5 * (lo + hi);
        if at(&s, 0.0, v).y < 1.0 {
            lo = v;
        } else {
            hi = v;
        }
    }
    let middle = 0.5 * (lo + hi);
    // Sampled: the middle u-curve's iso-curve is on the line y = 1, z = x, and the middle
    // v-curve's (at the mean crossing, u = 0.5) on the slant.
    let tol = zone() + 1e-12;
    for i in 0..=100 {
        let t = f64::from(i) / 100.0;
        let q = at(&s, t, middle);
        assert!(
            (q.y - 1.0).abs() <= tol && (q.z - q.x).abs() <= tol,
            "{q:?}"
        );
        let q = at(&s, 0.5, t);
        let want = slant(q.y);
        assert!(q.distance(want) <= 2.0 * tol, "{q:?} {want:?}");
    }
}

fn square(n: usize) -> (Vec<PatchSide>, Vec<PatchSide>) {
    let at = |i: usize| i as f64 / (n - 1) as f64;
    let us = (0..n)
        .map(|i| line(p(0.0, at(i), 0.0), p(1.0, at(i), 0.0)))
        .collect();
    let vs = (0..n)
        .map(|i| line(p(at(i), 0.0, 0.0), p(at(i), 1.0, 0.0)))
        .collect();
    (us, vs)
}

fn refusal(us: &[PatchSide], vs: &[PatchSide]) -> PatchRefusal {
    match gordon(us, vs, &mut PlainCx::new().cx(&doc())) {
        Err(PatchError::Refused(r)) => r,
        other => panic!("not refused: {:?}", other.map(|m| m.faces)),
    }
}

#[test]
fn a_flat_square_network_is_its_square() {
    let (us, vs) = square(4);
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        assert!(at(&s, u, v).distance(p(u, v, 0.0)) <= 1e-12);
    }
}

/// One curve each way is refused; one curve across two or more builds
/// (`one_curve_across_two_sections_builds_through_all_three`).
#[test]
fn one_curve_each_way_is_refused() {
    let (us, vs) = square(3);
    assert_eq!(
        refusal(&us[..1], &vs[..1]),
        PatchRefusal::Curves { us: 1, vs: 1 }
    );
}

#[test]
fn a_pair_that_does_not_cross_once_is_refused() {
    let (us, mut vs) = square(3);
    vs[1] = line(p(0.5, 0.0, 1.0), p(0.5, 1.0, 1.0));
    assert_eq!(
        refusal(&us, &vs),
        PatchRefusal::Crossings {
            u: 0,
            v: 1,
            count: 0
        }
    );
    // The middle v-curve bends back across the middle u-curve: twice.
    let (us, mut vs) = square(3);
    vs[1] = quadratic(p(0.4, 0.0, 0.0), p(0.5, 2.0, 0.0), p(0.6, 0.0, 0.0));
    assert!(matches!(
        refusal(&us, &vs),
        PatchRefusal::Crossings { count: 2, .. }
    ));
}

#[test]
fn curves_running_together_are_refused() {
    let (us, mut vs) = square(3);
    vs[1] = line(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    assert_eq!(refusal(&us, &vs), PatchRefusal::Touching { u: 0, v: 1 });
}

/// Curves given out of their order across the others are put in it (PF7807, the pin's `build`):
/// the square again, each curve within the zone of it.
#[test]
fn curves_given_out_of_order_are_the_square() {
    let (mut us, mut vs) = square(4);
    us.swap(2, 3);
    vs.swap(1, 2);
    let (s, f) = made(&us, &vs);
    assert_eq!((f.us.len(), f.vs.len()), (4, 4));
    all_within(&f);
    for (u, v) in grid() {
        assert!(at(&s, u, v).distance(p(u, v, 0.0)) <= 1e-12);
    }
}

/// Curves no order fits are refused: the inner v-curves `x = 0.3 + 0.4 y` and `x = 0.4` cross at
/// `y = 0.25`, so the u-curve at 0 meets them one way round and the one at 1/2 the other.
#[test]
fn crossings_in_no_one_order_are_refused() {
    let (us, mut vs) = square(3);
    vs[1] = line(p(0.3, 0.0, 0.0), p(0.7, 1.0, 0.0));
    vs.insert(2, line(p(0.4, 0.0, 0.0), p(0.4, 1.0, 0.0)));
    assert_eq!(refusal(&us, &vs), PatchRefusal::Order(1));
}

/// Curves that run on past the outer curves of the other family are cut at their outer
/// crossings, as the pin's network runs each curve from its first crossing to its last
/// (#24482): a middle u-curve from x = -0.5, an outer one on to x = 1.5 and an outer v-curve
/// from y = -1 give the unit square, its corners the outer crossings.
#[test]
fn curves_running_past_the_outer_curves_are_cut_at_their_crossings() {
    let (mut us, mut vs) = square(3);
    us[1] = line(p(-0.5, 0.5, 0.0), p(1.0, 0.5, 0.0));
    us[2] = line(p(0.0, 1.0, 0.0), p(1.5, 1.0, 0.0));
    vs[0] = line(p(0.0, -1.0, 0.0), p(0.0, 1.0, 0.0));
    let (s, f) = made(&us, &vs);
    all_within(&f);
    let corners: Vec<Point3> = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
        .iter()
        .map(|&(u, v)| at(&s, u, v))
        .collect();
    for c in [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(1.0, 1.0, 0.0),
    ] {
        assert!(
            corners.iter().any(|q| q.distance(c) <= zone()),
            "{c:?} not a corner of {corners:?}"
        );
    }
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!(q.z.abs() <= zone(), "{q:?}");
        assert!(
            (-zone()..=1.0 + zone()).contains(&q.x) && (-zone()..=1.0 + zone()).contains(&q.y),
            "{q:?}"
        );
    }
}

#[test]
fn the_stop_and_the_budget_are_honoured() {
    let (us, vs) = square(3);
    let stop = Stop::new();
    stop.set();
    let got = gordon(&us, &vs, &mut PlainCx::new().cx_stopping(&doc(), &stop));
    assert!(matches!(got, Err(PatchError::Stopped)));
    let got = gordon(&us, &vs, &mut PlainCx::with_budget(5).cx(&doc()));
    assert!(matches!(got, Err(PatchError::Exhausted(_))));
}

/// A side collapsed to the point `c` (the pin's `PointCurve`).
fn apex(c: Point3) -> PatchSide {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(k, vec![c.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

/// The area of `s` by the midpoint rule on an `n` by `n` grid, the derivatives by central
/// differences.
fn area(s: &NurbsSurface<3>, n: u32) -> f64 {
    let h = 1.0 / f64::from(n);
    let mut a = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (h * (f64::from(i) + 0.5), h * (f64::from(j) + 0.5));
            let su = (at(s, x + h / 4.0, y) - at(s, x - h / 4.0, y)) * (2.0 / h);
            let sv = (at(s, x, y + h / 4.0) - at(s, x, y - h / 4.0)) * (2.0 / h);
            a += su.cross(sv).length() * h * h;
        }
    }
    a
}

/// The pin's `three_sides_collapse_one_to_a_point`: a triangle of lines and a quarter disc (two
/// radii and the arc, the apex at the centre), one side a point, are filled flat, the whole
/// patch on their plane, the collapsed side at the apex, with the triangle's and the quarter
/// disc's areas; the point given as a v-curve makes the same patch.
#[test]
fn three_sides_collapse_one_to_a_point() {
    let (a, b, c) = (p(0.0, 0.0, 2.0), p(10.0, 0.0, 2.0), p(4.0, 8.0, 2.0));
    let (s, f) = made(&[line(a, b), apex(c)], &[line(a, c), line(c, b)]);
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!((q.z - 2.0).abs() < 1e-9, "{q:?} off the plane");
    }
    let corners = [
        at(&s, 0.0, 0.0),
        at(&s, 1.0, 0.0),
        at(&s, 0.0, 1.0),
        at(&s, 1.0, 1.0),
    ];
    assert_eq!(
        corners.iter().filter(|q| q.distance(c) < 1e-12).count(),
        2,
        "two corners at the apex: {corners:?}"
    );
    let tri = area(&s, 200);
    assert!((tri - 40.0).abs() < 1e-3, "triangle area {tri}");
    // The quarter disc of radius 10 about the origin.
    let r = 10.0;
    let o = p(0.0, 0.0, 0.0);
    let (s, f) = made(
        &[arc(0.0, r, 0.0, FRAC_PI_2), apex(o)],
        &[line(o, p(r, 0.0, 0.0)), line(p(0.0, r, 0.0), o)],
    );
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        let len = q.to_vec().length();
        assert!(
            q.z.abs() < 1e-9 && len <= r + 1e-4,
            "{q:?} off the quarter disc"
        );
    }
    let quarter = area(&s, 200);
    let want = core::f64::consts::PI * r * r / 4.0;
    assert!(
        (quarter - want).abs() < 2e-3 * want,
        "quarter disc area {quarter} vs {want}"
    );
    let (s2, _) = made(
        &[line(o, p(r, 0.0, 0.0)), line(p(0.0, r, 0.0), o)],
        &[arc(0.0, r, 0.0, FRAC_PI_2), apex(o)],
    );
    assert!((area(&s2, 200) - quarter).abs() < 1e-6);
}

/// The pin's `misplaced_points_are_refused` for a network: two points, a point in each
/// family, and a point between two curves of its family are refused.
#[test]
fn misplaced_points_are_refused() {
    let (a, b, c) = (p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(4.0, 8.0, 0.0));
    assert_eq!(
        refusal(&[line(a, b), apex(c)], &[apex(a), line(c, b)]),
        PatchRefusal::PointMisplaced
    );
    assert_eq!(
        refusal(&[apex(a), apex(c)], &[line(a, c), line(c, b)]),
        PatchRefusal::PointMisplaced
    );
    let (us, vs) = square(3);
    let mid = [us[0].clone(), apex(p(0.5, 0.5, 0.0)), us[2].clone()];
    assert_eq!(refusal(&mid, &vs), PatchRefusal::PointInside(1));
}

/// The arch in the plane `x` from `(x, 0, 0)` to `(x, 10, 0)`, its top `(x, 5, 3)`.
fn arch(x: f64) -> PatchSide {
    quadratic(p(x, 0.0, 0.0), p(x, 5.0, 6.0), p(x, 10.0, 0.0))
}

/// A family of one curve (the pin's `network_params` with one crossing, #24164): two
/// sections and one arch across them, at the sections' starts or partway along both. The
/// surface runs through both sections and the arch, each proved within the zone, its top on
/// it. Given the other way round (the arch the only u-curve), the same surface: with one curve
/// in a direction, the other direction counts as `u` (PF12267, #2640).
#[test]
fn one_curve_across_two_sections_builds_through_all_three() {
    let sections = || {
        vec![
            line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
            line(p(0.0, 10.0, 0.0), p(10.0, 10.0, 0.0)),
        ]
    };
    for x in [0.0, 4.0] {
        let (s, f) = made(&sections(), &[arch(x)]);
        all_within(&f);
        assert_eq!((f.us.len(), f.vs.len()), (2, 1));
        assert_eq!(f.fit, GordonFit::Exact);
        assert!(at(&s, x / 10.0, 0.5).distance(p(x, 5.0, 3.0)) <= zone());
        for (u, v) in grid() {
            let q = at(&s, u, v);
            assert!(
                (q.x - 10.0 * u).abs() <= zone(),
                "x = {x}: {q:?} at {u}, {v}"
            );
        }
        let (t, g) = made(&[arch(x)], &sections());
        all_within(&g);
        assert_eq!((g.us.len(), g.vs.len()), (1, 2));
        for (u, v) in grid() {
            assert!(at(&t, u, v).distance(at(&s, u, v)) <= zone());
        }
    }
}

/// Sections crossed at different places are placed through their mean and refitted, each
/// curve proved within the zone: the arch at x = 4 crosses the first section 0.4 along it
/// and the second, from x = 2, 0.2 along.
#[test]
fn one_curve_across_sections_crossed_at_different_places_is_refitted() {
    let sections = [
        line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
        line(p(2.0, 10.0, 0.0), p(12.0, 10.0, 0.0)),
    ];
    let (s, f) = made(&sections, &[arch(4.0)]);
    all_within(&f);
    assert!(matches!(f.fit, GordonFit::Refitted { .. }), "{:?}", f.fit);
    assert!(at(&s, 0.3, 0.5).distance(p(4.0, 5.0, 3.0)) <= zone());
}

/// One curve across the start of one section and the end of the other cannot line them up
/// (#24164): refused, naming the curve. Across the end of one and partway along the other,
/// likewise.
#[test]
fn one_curve_across_opposite_ends_or_an_end_and_partway_is_refused() {
    let opposite = [
        line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
        line(p(-10.0, 10.0, 0.0), p(0.0, 10.0, 0.0)),
    ];
    assert_eq!(
        refusal(&opposite, &[arch(0.0)]),
        PatchRefusal::CrossOppositeEnds { curve: 2 }
    );
    assert_eq!(
        refusal(&[arch(0.0)], &opposite),
        PatchRefusal::CrossOppositeEnds { curve: 0 }
    );
    let mixed = [
        line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
        line(p(-5.0, 10.0, 0.0), p(5.0, 10.0, 0.0)),
    ];
    assert_eq!(
        refusal(&mixed, &[arch(0.0)]),
        PatchRefusal::CrossEndAndPartway
    );
}

/// The pin's `curves_one_way_that_end_in_one_point_loft_to_a_side_that_is_that_point`
/// (#25336, solidcraft#24714): two lines one way that end in one point, `(0, -30, 0)`, the
/// second's end stored one unit in the last place of 140 away in every coordinate: the sides
/// of a flat triangle with corners `(-90, -80, 140)` and `(90, -80, 140)`. The loft has three
/// sides, and the side where the lines meet is the first line's end, stored once: every control
/// point of that side of the net is that point bit for bit, so the net has a pole there and not
/// a side 2.8e-14 long pointing where the rounding left it. The far side runs between the
/// lines' own starts, the surface is the triangle's plane, and each line lies on it within its
/// proved bound.
#[test]
fn curves_one_way_that_end_in_one_point_loft_to_a_side_that_is_that_point() {
    let (a, b, top) = (
        p(-90.0, -80.0, 140.0),
        p(90.0, -80.0, 140.0),
        p(0.0, -30.0, 0.0),
    );
    let e = 140.0_f64.next_up() - 140.0;
    let apart = p(e, -30.0 - e, e);
    assert!(top.distance(apart) > 0.0 && top.distance(apart) < 1.0e-13);
    let m = loft_curves(
        &[line(a, top), line(b, apart)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    let net = s.points();
    let (n, k) = (net.nrows(), net.ncols());
    let pt = |i: usize, j: usize| *net.get(i, j).unwrap();
    let sides: [Vec<[f64; 3]>; 4] = [
        (0..k).map(|j| pt(0, j)).collect(),
        (0..k).map(|j| pt(n - 1, j)).collect(),
        (0..n).map(|i| pt(i, 0)).collect(),
        (0..n).map(|i| pt(i, k - 1)).collect(),
    ];
    let one_point = |side: &Vec<[f64; 3]>| side.iter().all(|q| *q == [0.0, -30.0, 0.0]);
    assert_eq!(
        sides.iter().filter(|side| one_point(side)).count(),
        1,
        "{sides:?}"
    );
    let corners = [pt(0, 0), pt(n - 1, 0), pt(0, k - 1), pt(n - 1, k - 1)].map(Point3::from_array);
    for q in [a, b] {
        assert!(
            corners.iter().any(|c| c.distance(q) <= zone()),
            "{q:?} is no corner of the net: {corners:?}"
        );
    }
    // the plane through a, b and top: every control point on it
    let normal = (b - a).cross(top - a).normalized().unwrap();
    for q in net.points() {
        let d = (Point3::from_array(*q) - a).dot(*normal).abs();
        assert!(d <= 1e-9, "{q:?} is {d} off the triangle's plane");
    }
    for c in &m.faces.curves {
        assert!(bounded(*c) <= zone(), "{c:?}");
    }
}

/// The four sides of `s`'s control net, each as its points.
fn net_sides(s: &NurbsSurface<3>) -> [Vec<[f64; 3]>; 4] {
    let net = s.points();
    let (n, k) = (net.nrows(), net.ncols());
    let pt = |i: usize, j: usize| *net.get(i, j).unwrap();
    [
        (0..k).map(|j| pt(0, j)).collect(),
        (0..k).map(|j| pt(n - 1, j)).collect(),
        (0..n).map(|i| pt(i, 0)).collect(),
        (0..n).map(|i| pt(i, k - 1)).collect(),
    ]
}

/// The pin's `one_cross_curve_ending_on_a_curve_to_rounding_crosses_it_at_its_end` (#27655,
/// solidcraft#17053): two sections that meet at one end (a quarter arc and a line rising from
/// its end) and one curve across their other ends. Where that curve ends on the arc only to
/// rounding (a hair inside or outside its start), it crosses the arc at its end all the same:
/// the patch builds and passes through that corner. The side where the arc and the line meet
/// is that point, stored once in every control point of the side, not a side a rounding long
/// whose points zigzag. Sections that end apart keep the side between their ends, and a curve
/// ending well along the arc is refused (an end and partway).
#[test]
fn one_cross_curve_ending_on_a_curve_to_rounding_crosses_it_at_its_end() {
    let r = 1500.0;
    let quarter = || arc(0.0, r, FRAC_PI_2, core::f64::consts::PI);
    let (corner, top) = (p(-r, 0.0, 0.0), p(-3000.0, 1500.0, 5000.0));
    for dx in [0.0, 1e-9, -1e-12, -1e-9, -1e-6] {
        let end = p(dx, r, 0.0);
        let m = gordon(
            &[quarter(), line(corner, top)],
            &[line(top, end)],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("dx {dx}: {e:?}"));
        all_within(&m.faces);
        let s = nurbs_of(&m.body, m.faces.face);
        let sides = net_sides(&s);
        let one_point = |side: &Vec<[f64; 3]>| {
            side.iter().all(|q| *q == side[0])
                && Point3::from_array(side[0]).distance(corner) < 1e-9
        };
        assert_eq!(
            sides.iter().filter(|side| one_point(side)).count(),
            1,
            "dx {dx}: {sides:?}"
        );
        let corners = [
            at(&s, 0.0, 0.0),
            at(&s, 1.0, 0.0),
            at(&s, 0.0, 1.0),
            at(&s, 1.0, 1.0),
        ];
        for q in [p(0.0, r, 0.0), top] {
            assert!(
                corners.iter().any(|c| c.distance(q) <= zone()),
                "dx {dx}: {q:?} is no corner: {corners:?}"
            );
        }
    }
    // Sections that end apart (by more than the zone) keep the side between their ends.
    let lifted = p(-r, 0.0, 0.5);
    let (s, f) = made(
        &[quarter(), line(lifted, top)],
        &[line(top, p(0.0, r, 0.0))],
    );
    all_within(&f);
    for side in net_sides(&s) {
        assert!(side.iter().any(|q| *q != side[0]), "{side:?}");
    }
    // A curve across ending well along the arc crosses one section at its end and the other
    // partway: refused.
    let along = p(
        r * scx_num::fmath::cos(FRAC_PI_2 * 1.3),
        r * scx_num::fmath::sin(FRAC_PI_2 * 1.3),
        0.0,
    );
    assert_eq!(
        refusal(&[quarter(), line(corner, top)], &[line(top, along)]),
        PatchRefusal::CrossEndAndPartway
    );
}

/// The pin's `one_curved_cross_curve_over_two_curves_that_meet_fills_the_patch` (#27655,
/// solidcraft#17053): two radii of a quarter disc that meet at its centre, and the arc across
/// their other ends as the one curve across, fill the quarter disc: flat, inside it, with its
/// area. The side at the centre is that point; built from both radii's ends without that, the
/// arc's sag is carried along the patch to it and the patch is not the disc.
#[test]
fn one_curved_cross_curve_over_two_curves_that_meet_fills_the_patch() {
    let r = 10.0;
    let o = p(0.0, 0.0, 0.0);
    let (s, f) = made(
        &[line(o, p(r, 0.0, 0.0)), line(o, p(0.0, r, 0.0))],
        &[arc(0.0, r, 0.0, FRAC_PI_2)],
    );
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!(
            q.z.abs() < 1e-9 && q.to_vec().length() <= r + 1e-4,
            "{q:?} off the quarter disc"
        );
    }
    let quarter = area(&s, 200);
    let want = core::f64::consts::PI * r * r / 4.0;
    assert!(
        (quarter - want).abs() < 1e-3 * want,
        "quarter disc area {quarter} vs {want}"
    );
    // Given the other way round (the arc the only u-curve), the same patch.
    let (t, _) = made(
        &[arc(0.0, r, 0.0, FRAC_PI_2)],
        &[line(o, p(r, 0.0, 0.0)), line(o, p(0.0, r, 0.0))],
    );
    assert!((area(&t, 200) - quarter).abs() < 1e-6);
}

/// The unit circle at height `z` as four cubics (the usual controls, off the circle by 2.7e-4),
/// from (1, 0) round to (1.000008, 0): a ring whose ends are 8e-6 apart.
fn nearly_closed(z: f64) -> NurbsCurve<3> {
    let k = 0.552_284_749_8;
    let points = [
        [1.0, 0.0],
        [1.0, k],
        [k, 1.0],
        [0.0, 1.0],
        [-k, 1.0],
        [-1.0, k],
        [-1.0, 0.0],
        [-1.0, -k],
        [-k, -1.0],
        [0.0, -1.0],
        [k, -1.0],
        [1.0, -k],
        [1.000_008, 0.0],
    ]
    .map(|[x, y]| [x, y, z])
    .to_vec();
    let mut knots = vec![0.0; 4];
    knots.extend([0.25; 3]);
    knots.extend([0.5; 3]);
    knots.extend([0.75; 3]);
    knots.extend([1.0; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// A ring cut away from its start is joined there at the middle of its two ends, so the tube
/// passes both by half their distance: the bound returned is of the ring as given, and counts
/// it. The tube is the profile's extrusion, so an end is 4e-6 off it.
#[test]
fn a_rings_bound_covers_the_ends_it_was_given() {
    let [low, high] = [nearly_closed(0.0), nearly_closed(10.0)];
    assert!(8e-6 <= zone());
    // the seam at the joint opposite the opening, and inside a span
    for seam in [0.5, 0.35] {
        let [a, b] = [&low, &high].map(|c| {
            let [x, y, z] = c.point(seam, Approach::Above).unwrap();
            p(x, y, z)
        });
        let across = [line(a, b)];
        let whole = |c: &NurbsCurve<3>| {
            PatchSide::new(
                Curve::Nurbs(Arc::new(c.clone())),
                Extent1d::new(0.0, 1.0).unwrap(),
            )
        };
        let back = PatchSide::new(
            Curve::Nurbs(Arc::new(high.clone())).reversed(),
            Extent1d::new(-1.0, 0.0).unwrap(),
        );
        for (way, second) in [("alike", whole(&high)), ("reversed", back)] {
            let d = doc();
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&d);
            let s = seamed(&[whole(&low), second], &across, cx).unwrap();
            let m = tube(&s, cx).unwrap();
            assert_eq!(m.faces.us.len(), 2);
            for (k, got) in m.faces.us.iter().enumerate() {
                let got = bounded(*got);
                assert!(
                    (3.99e-6..=zone()).contains(&got),
                    "seam {seam}, {way}, ring {k}: {got:e}"
                );
            }
        }
    }
}

#[test]
fn an_open_curve_is_no_ring() {
    let d = doc();
    let turn = 4.0 * FRAC_PI_2;
    let got = seamed(
        &[arc(0.0, 1.0, 0.0, turn), arc(5.0, 1.0, 0.0, 0.75 * turn)],
        &[],
        &mut PlainCx::new().cx(&d),
    );
    assert!(
        matches!(got, Err(PatchError::Refused(PatchRefusal::Open(1)))),
        "{got:?}"
    );
}

/// A flat network with an inward corner folds over itself: [`gordon`] refuses it, and
/// [`gordon_or_flat`] hands it out for a caller that unfolds it. With that corner lifted it is a
/// saddle that bends sharply, but its normal is nowhere shorter than 20: both build it.
#[test]
fn a_flat_network_that_turns_back_is_left_to_who_asks_for_it() {
    for lift in [0.0, 1.0] {
        let us = [
            line(p(0.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
            line(p(0.0, 8.0, 0.0), p(14.4, 2.4, 0.4 * lift)),
            line(p(0.0, 20.0, 0.0), p(6.0, 6.0, lift)),
        ];
        let vs = [
            line(p(0.0, 0.0, 0.0), p(0.0, 20.0, 0.0)),
            line(p(20.0, 0.0, 0.0), p(6.0, 6.0, lift)),
        ];
        if lift == 0.0 {
            let why = refusal(&us, &vs);
            assert!(
                matches!(why, PatchRefusal::SurfaceTurnsBack { .. }),
                "{why:?}"
            );
        } else {
            made(&us, &vs);
        }
        let got = gordon_or_flat(&us, &vs, &mut PlainCx::new().cx(&doc())).map(|m| m.faces.us);
        assert!(got.is_ok(), "{lift}: {got:?}");
    }
}

/// A cubic spline at height `z` with five points and weights.
fn weighted(x: f64, z: f64, weights: [f64; 5]) -> PatchSide {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0];
    let points = [
        (x - 3.0, -6.0),
        (x, -4.0),
        (x + 1.0, 0.0),
        (x, 4.0),
        (x - 3.0, 6.0),
    ];
    let c = NurbsCurve::new(
        KnotVector::new(3, knots).unwrap(),
        points.map(|(x, y)| [x, y, z]).to_vec(),
        Some(weights.to_vec()),
    );
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c.unwrap())), whole)
}

/// The cubic through the points of `four` at the share `t` of each one's interval, at 0, 1/3, 2/3 and 1.
fn cubic_across(four: &[PatchSide; 4], t: f64) -> PatchSide {
    let [a, b, c, d] = four.each_ref().map(|s| {
        let (lo, hi) = (s.interval.min(), s.interval.max());
        s.curve.point(lo + (hi - lo) * t).to_array()
    });
    let each = |f: fn([f64; 4]) -> f64| core::array::from_fn(|k| f([a[k], b[k], c[k], d[k]]));
    let second = each(|[a, b, c, d]| (-5.0 * a + 18.0 * b - 9.0 * c + 2.0 * d) / 6.0);
    let third = each(|[a, b, c, d]| (2.0 * a - 9.0 * b + 18.0 * c - 5.0 * d) / 6.0);
    let knots = [[0.0; 4], [1.0; 4]].concat();
    let c = NurbsCurve::new(
        KnotVector::new(3, knots).unwrap(),
        vec![a, second, third, d],
        None,
    );
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c.unwrap())), whole)
}

/// Two splines of weights `w` at the heights 0 and 15, an arc of radius 9 and `h` rad each way close
/// over each.
fn close_pairs(w: [f64; 5], h: f64) -> [PatchSide; 4] {
    [
        weighted(8.0, 0.0, w),
        arc(2.0, 9.0, -h, h),
        weighted(8.0, 15.0, w),
        arc(16.0, 9.0, -h, h),
    ]
}

const MILD: [f64; 5] = [1.0, 0.7, 1.3, 0.8, 1.0];

/// An arc, a spline and two arcs, whose sides come within 0.45 mm of each other.
fn narrow_four() -> [PatchSide; 4] {
    [
        arc(0.0, 9.0, -0.2, 0.2),
        weighted(8.0, 7.5, MILD),
        arc(15.0, 9.0, -0.2, 0.2),
        arc(22.0, 6.0, -0.2, 0.2),
    ]
}

/// A network whose surface turns back on itself with its sections at their places by length is placed
/// again (#4531): through the four of [`close_pairs`] where the cubic through the crossings is the
/// curve across, and through an arc, a spline and two arcs, whose sides come within 0.45 mm, with the
/// end intervals halved. With a third curve across the first does not turn back.
#[test]
fn a_network_that_turns_back_is_placed_again() {
    let wide = close_pairs(MILD, 1.2);
    let narrow = narrow_four();
    for (four, across) in [
        (&wide, &[0.0][..]),
        (&wide, &[1.0]),
        (&wide, &[0.5]),
        (&wide, &[0.0, 1.0]),
        (&wide, &[0.0, 0.5, 1.0]),
        (&narrow, &[0.5]),
        (&narrow, &[0.0, 1.0]),
        (&narrow, &[0.0, 0.5, 1.0]),
    ] {
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(four, t)).collect();
        let (_, faces) = made(four, &vs);
        all_within(&faces);
    }
}

/// How the curve across is written is no part of the surface that is placed again: run at another
/// pace by its weights, or cut by knots it does not need, it gives the same points.
#[test]
fn a_network_placed_again_does_not_read_how_a_side_is_written() {
    let wide = close_pairs(MILD, 1.2);
    for (four, at) in [(&wide, 0.0), (&wide, 0.5), (&narrow_four(), 0.5)] {
        let plain = cubic_across(four, at);
        let Curve::Nurbs(c) = &plain.curve else {
            panic!("a cubic");
        };
        let weights = vec![1.0, 3.0, 9.0, 27.0];
        let paced = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), Some(weights));
        let cut = c.insert_knot(0.3, 1).unwrap().insert_knot(0.71, 3).unwrap();
        let (a, _) = made(four, core::slice::from_ref(&plain));
        for other in [paced.unwrap(), cut] {
            let other = PatchSide::new(Curve::Nurbs(Arc::new(other)), plain.interval);
            let (b, _) = made(four, &[other]);
            for (u, v) in grid() {
                let off = self::at(&a, u, v).distance(self::at(&b, u, v));
                assert!(off < 1e-5, "{at}: {off} at {u} {v}");
            }
        }
    }
}

/// Nor is the order the curves are given in, or the way round one is drawn.
#[test]
fn a_network_placed_again_does_not_read_the_order_of_its_curves() {
    let wide = close_pairs(MILD, 1.2);
    for (four, across) in [
        (&wide, &[0.0][..]),
        (&wide, &[0.5]),
        (&wide, &[0.0, 1.0]),
        (&narrow_four(), &[0.5]),
        (&narrow_four(), &[0.0, 1.0]),
    ] {
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(four, t)).collect();
        let (a, _) = made(four, &vs);
        let mut back = four.clone();
        back.reverse();
        let turned: Vec<PatchSide> = vs
            .iter()
            .map(|side| {
                let Curve::Nurbs(c) = &side.curve else {
                    panic!("a cubic");
                };
                let points = c.points().iter().rev().copied().collect();
                let c = NurbsCurve::new(c.knot_vector().clone(), points, None).unwrap();
                PatchSide::new(Curve::Nurbs(Arc::new(c)), side.interval)
            })
            .collect();
        for (us, vs, turns) in [(&back, &vs, false), (four, &turned, true)] {
            let (b, _) = made(us, vs);
            for (u, v) in grid() {
                let other = at(&b, u, if turns { 1.0 - v } else { v });
                let off = at(&a, u, v).distance(other);
                assert!(off < 1e-5, "{across:?} {turns}: {off} at {u} {v}");
            }
        }
    }
}

/// A budget that ends while a network is placed again is exhausted, not a network that turns back: with
/// more it is built. Its cost is enough and one unit less is not, with one curve across, with two, and
/// for a network that every place turns back.
#[test]
fn a_budget_that_ends_while_a_network_is_placed_again_is_exhausted() {
    for (h, across) in [(1.2, &[0.5][..]), (1.2, &[0.0, 1.0]), (2.0, &[0.0])] {
        let four = close_pairs(MILD, h);
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(&four, t)).collect();
        let mut cx = PlainCx::new();
        let whole = gordon(&four, &vs, &mut cx.cx(&doc())).is_ok();
        assert_eq!(whole, h < 2.0);
        let cost = cx.charged();
        let enough = gordon(&four, &vs, &mut PlainCx::with_budget(cost).cx(&doc()));
        match enough.map(|m| m.faces.us) {
            Ok(_) => assert!(whole, "{h} {across:?}"),
            Err(PatchError::Refused(PatchRefusal::SurfaceTurnsBack { .. })) => {
                assert!(!whole, "{h} {across:?}");
            }
            Err(why) => panic!("{h} {across:?}: {why:?}"),
        }
        for grant in (1..16).map(|k| cost * k / 16).chain([cost - 1]) {
            let got = gordon(&four, &vs, &mut PlainCx::with_budget(grant).cx(&doc()));
            let got = got.map(|m| m.faces.us);
            assert!(
                matches!(got, Err(PatchError::Exhausted(_))),
                "{h} {across:?} {grant} of {cost}: {got:?}"
            );
        }
    }
}

/// A network whose surface turns back on itself from every place is refused by name: with wider arcs
/// the curve across swings below the first section and back under sections that hardly differ, and
/// with narrower ones its sides run over each other.
#[test]
fn a_network_that_turns_back_is_refused() {
    for (h, across) in [
        (2.0, &[0.0][..]),
        (2.0, &[0.5]),
        (2.0, &[0.0, 1.0]),
        (0.1, &[0.5]),
        (0.1, &[0.0, 0.5, 1.0]),
    ] {
        let four = close_pairs(MILD, h);
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(&four, t)).collect();
        let why = refusal(&four, &vs);
        assert!(
            matches!(why, PatchRefusal::SurfaceTurnsBack { .. }),
            "{h} {across:?}: {why:?}"
        );
        let got = gordon_or_flat(&four, &vs, &mut PlainCx::new().cx(&doc())).map(|m| m.faces.us);
        let why = got.expect_err("only a flat one is handed out");
        assert!(
            matches!(
                why,
                PatchError::Refused(PatchRefusal::SurfaceTurnsBack { .. })
            ),
            "{h} {across:?}: {why:?}"
        );
    }
}

/// A network whose surface runs through itself without turning back is refused by name (#4531): two
/// pairs of weighted splines close together, the one with a cubic across through their starts, the
/// other with one through their ends too. Either family may come first. With the same curves 5 mm
/// apart the sheet stays clear of itself, and builds.
#[test]
fn a_network_that_runs_through_itself_is_refused() {
    type Row = (f64, f64, [f64; 5], [f64; 5]);
    #[rustfmt::skip]
    let networks: [(&[f64], [Row; 4]); 2] = [
        (&[0.0], [
            (0.0, 3.5, [7.5, 7.0, 6.5, 5.0, 8.0], [1.0, 1.0, 2.0, 0.5, 1.0]),
            (1.5, 4.5, [10.5, 11.0, 10.5, 9.0, 8.5], [1.0, 2.0, 0.5, 0.5, 2.0]),
            (9.0, 3.5, [7.0, 8.5, 9.0, 7.0, 9.0], [0.5, 2.0, 2.0, 2.0, 2.0]),
            (11.5, 3.0, [7.5, 7.0, 5.5, 8.0, 7.0], [1.0; 5]),
        ]),
        (&[0.0, 1.0], [
            (0.0, 3.5, [7.5, 5.5, 8.0, 5.5, 8.5], [1.0, 0.5, 2.0, 2.0, 0.5]),
            (1.0, 4.5, [7.0, 7.0, 8.5, 8.0, 6.0], [1.0, 1.0, 2.0, 1.0, 0.5]),
            (8.5, 3.0, [10.0, 11.0, 8.0, 10.0, 10.0], [0.5, 2.0, 1.0, 2.0, 0.5]),
            (10.5, 4.0, [10.0, 10.0, 8.5, 10.5, 9.0], [2.0, 0.5, 0.5, 1.0, 0.5]),
        ]),
    ];
    for ((across, rows), even) in networks.iter().flat_map(|n| [(n, false), (n, true)]) {
        let mut height = -5.0;
        let four = rows.map(|(z, half, x, weights)| {
            height += 5.0;
            let z = if even { height } else { z };
            let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
            let ys = [-1.0, -0.5, 0.0, 0.5, 1.0].map(|k| k * half);
            let points = x.into_iter().zip(ys).map(|(x, y)| [x, y, z]).collect();
            let knots = KnotVector::new(3, knots).unwrap();
            let c = NurbsCurve::new(knots, points, Some(weights.to_vec())).unwrap();
            PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
        });
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(&four, t)).collect();
        for (us, vs) in [(&four[..], &vs[..]), (&vs[..], &four[..])] {
            if even {
                let (_, faces) = made(us, vs);
                all_within(&faces);
                continue;
            }
            let flat = gordon_or_flat(us, vs, &mut PlainCx::new().cx(&doc())).map(|m| m.faces.us);
            let Err(PatchError::Refused(flat)) = flat else {
                panic!("only a flat one is handed out: {flat:?}");
            };
            for why in [refusal(us, vs), flat] {
                let PatchRefusal::SurfaceCrossesItself { at: [a, b], by } = why else {
                    panic!("{across:?}: {why:?}");
                };
                let apart = (a[0] - b[0]).abs().max((a[1] - b[1]).abs());
                assert!(by > 2.0 * zone() && apart > 0.05, "{a:?} {b:?} {by}");
            }
        }
    }
}

/// Three parabolas of half width `a` one over the other bend on a radius of `a^2 / 20`, 0.0005 to
/// 0.002 mm here, and the sheet through them never turns: its normal leans to one side along y all
/// over. It is built, either way round and turned in space, and from `a` 0.145 on, where the curves'
/// own radius is no fault, the full check finds nothing.
#[test]
fn a_network_over_a_tight_bend_is_built() {
    let (c, s) = (0.8, 0.6);
    for a in [0.10, 0.12, 0.14, 0.145, 0.15, 0.155, 0.157, 0.18, 0.20] {
        for turned in [false, true] {
            let at = |x: f64, y: f64, z: f64| {
                if turned {
                    let (x, y) = (c * x - s * y, s * x + c * y);
                    p(x, c * y - s * z, s * y + c * z)
                } else {
                    p(x, y, z)
                }
            };
            let rows = [0.0, 20.0, 40.0]
                .map(|z| quadratic(at(-a, 10.156_25, z), at(0.0, -10.0, z), at(a, 9.843_75, z)));
            let across =
                [(-a, 10.156_25), (a, 9.843_75)].map(|(x, y)| line(at(x, y, 0.0), at(x, y, 40.0)));
            for (us, vs) in [(&rows[..], &across[..]), (&across[..], &rows[..])] {
                let got = gordon(us, vs, &mut PlainCx::new().cx(&doc()));
                let m = got.unwrap_or_else(|e| panic!("{a} {turned}: {e:?}"));
                if a >= 0.145 {
                    let (d, mut plain) = (doc(), PlainCx::new());
                    let found =
                        scx_check::check(&m.body, &mut plain.cx(&d), scx_check::Scope::Full);
                    let found = found.unwrap();
                    assert!(
                        found.list.is_empty() && found.undecided.is_empty(),
                        "{a} {turned}: {found:?}"
                    );
                }
            }
        }
    }
}

/// The weights of a spline that bends very sharply at its second and fourth points.
const WILD: [f64; 5] = [1.0, 0.05, 20.0, 0.05, 1.0];

/// A strip along one edge has its normal turned over. It is less than a thousandth of the surface
/// wide, but wider than the resolution: refused, with the curve across at the start, at the end, at
/// both, and with the two families given the other way round.
#[test]
fn a_narrow_strip_turned_over_is_refused() {
    for (h, across) in [
        (0.2, &[0.0][..]),
        (0.2, &[1.0]),
        (0.1, &[0.0]),
        (0.35, &[0.0, 1.0]),
    ] {
        let four = close_pairs(WILD, h);
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(&four, t)).collect();
        for (us, vs) in [(&four[..], &vs[..]), (&vs[..], &four[..])] {
            let why = refusal(us, vs);
            let PatchRefusal::SurfaceTurnsBack { uv: [u, v] } = why else {
                panic!("{h} {across:?}: {why:?}");
            };
            let edge = [u, 1.0 - u, v, 1.0 - v].into_iter().fold(1.0, f64::min);
            assert!(edge < 1e-3, "{h} {across:?}: {u} {v}");
        }
    }
}

/// Where the sections can be placed so that there is no such strip, the network is built (#4531): the
/// look for a turn finds none any more, and the full check finds nothing.
#[test]
fn a_narrow_strip_turned_over_is_placed_again() {
    let four = close_pairs(WILD, 0.35);
    for at in [0.0, 1.0] {
        let across = cubic_across(&four, at);
        let m = gordon(&four, &[across], &mut PlainCx::new().cx(&doc())).unwrap();
        all_within(&m.faces);
        let s = nurbs_of(&m.body, m.faces.face);
        let turn = surface_turns_back(&s, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(turn, None, "{at}");
        let (d, mut plain) = (doc(), PlainCx::new());
        let found = scx_check::check(&m.body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{at}: {found:?}"
        );
    }
}

/// Placed again, this network's surface bends smoothly by more than 140 degrees within 0.01 mm, where
/// the full check finds that the sheet meets itself: it is no turn, and the network stays refused.
#[test]
fn a_network_placed_again_into_a_hairpin_stays_refused() {
    let four = close_pairs(WILD, 1.2);
    for across in [&[0.0][..], &[1.0], &[0.0, 1.0]] {
        let vs: Vec<PatchSide> = across.iter().map(|&t| cubic_across(&four, t)).collect();
        for (us, vs) in [(&four[..], &vs[..]), (&vs[..], &four[..])] {
            let why = refusal(us, vs);
            assert!(
                matches!(why, PatchRefusal::SurfaceTurnsBack { .. }),
                "{across:?}: {why:?}"
            );
        }
    }
}

/// A knot across that lies beside the lines' own is put on it only where the surface stays within
/// 0.00001 mm (#4463): a flat network `l` wide with one curve raised, its two lines cubics with
/// one inner knot `h`. Between the raised curve and the middle one the surface is `l / 8` high on
/// its own knots, and on the lines' it is higher by `3/16 l (h - 1/2)`.
#[test]
fn a_knot_is_put_on_the_lines_only_where_the_surface_stays() {
    for (l, off, taken) in [
        (1000.0, 1e-9, true),
        (1000.0, 1e-8, true),
        (1000.0, 9e-8, false),
        (2000.0, 9e-8, false),
        (1e6, 1e-9, false),
    ] {
        let h = 0.5 + off;
        let lines = [0.0, l].map(|y| {
            let x = [0.0, h / 3.0, (1.0 + h) / 3.0, (2.0 + h) / 3.0, 1.0];
            let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, h, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(k, x.map(|x| [l * x, y, 0.0]).to_vec(), None).unwrap();
            PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
        });
        let across = [0.0, 0.25, 0.5, 0.75, 1.0].map(|t| {
            let z = if t == 0.25 { l / 2.0 } else { 0.0 };
            let x = l * t;
            quadratic(p(x, 0.0, 0.0), p(x, l / 2.0, z), p(x, l, 0.0))
        });
        let (s, f) = made(&lines, &across);
        all_within(&f);
        let inner: Vec<f64> = s
            .knot_vector(scx_nurbs_surface::ParamAxis::U)
            .interior_breakpoints()
            .map(|(k, _)| k)
            .collect();
        let want = if taken { vec![h] } else { vec![0.5, h] };
        assert_eq!(inner, want, "{l} {off}");
        let moved = at(&s, 0.375, 0.5).z - l / 8.0;
        let by_hand = if taken { 3.0 / 16.0 * l * off } else { 0.0 };
        assert!((moved - by_hand).abs() < 1e-14 * l, "{l} {off}: {moved:e}");
    }
}

/// `side` at `k` times its size.
fn sized(side: &PatchSide, k: f64) -> PatchSide {
    match &side.curve {
        Curve::Nurbs(c) => {
            let points = c.points().iter().map(|p| p.map(|x| x * k)).collect();
            let weights = c.weights().map(<[f64]>::to_vec);
            let c = NurbsCurve::new(c.knot_vector().clone(), points, weights).unwrap();
            PatchSide::new(Curve::Nurbs(Arc::new(c)), side.interval)
        }
        Curve::Circle(c) => {
            let (z, r) = (c.frame().origin().z * k, c.radius().mm() * k);
            arc(z, r, side.interval.min(), side.interval.max())
        }
        other => panic!("{other:?}"),
    }
}

/// Networks whose surface, placed again, folds (the first), folds and runs through itself (the second)
/// or runs through itself where the full check finds nothing (the third), each with the places of its
/// curves across; and one of narrow sides, whose answer once depended on its size.
fn placed_into_itself() -> [([PatchSide; 4], Vec<f64>); 4] {
    let cubic = |z: f64, points: [[f64; 2]; 5], weights: [f64; 5]| {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let c = NurbsCurve::new(
            KnotVector::new(3, knots).unwrap(),
            points.map(|[x, y]| [x, y, z]).to_vec(),
            Some(weights.to_vec()),
        );
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        PatchSide::new(Curve::Nurbs(Arc::new(c.unwrap())), whole)
    };
    let spline = |z: f64| weighted(8.0, z, MILD);
    [
        (
            [
                spline(0.0),
                arc(2.0, 9.0, -1.2, 1.2),
                arc(15.0, 9.0, -1.2, 1.2),
                arc(16.0, 9.0, -1.2, 1.2),
            ],
            vec![0.5],
        ),
        (
            [
                arc(0.0, 9.0, -2.0, 2.0),
                spline(2.0),
                spline(15.0),
                spline(16.0),
            ],
            vec![0.0, 1.0],
        ),
        (
            [
                cubic(
                    0.0,
                    [[5.5, -4.0], [5.5, -2.0], [6.0, 0.0], [7.5, 2.0], [8.0, 4.0]],
                    [1.0, 1.0, 2.0, 1.0, 0.5],
                ),
                cubic(
                    3.0,
                    [[7.5, -4.0], [6.5, -2.0], [6.5, 0.0], [7.0, 2.0], [5.5, 4.0]],
                    [0.5, 1.0, 1.0, 1.0, 1.0],
                ),
                cubic(
                    14.0,
                    [[7.5, -2.0], [6.0, -1.0], [6.5, 0.0], [7.5, 1.0], [5.5, 2.0]],
                    [0.5, 2.0, 2.0, 1.0, 2.0],
                ),
                cubic(
                    16.0,
                    [[7.0, -6.0], [6.5, -3.0], [7.0, 0.0], [6.5, 3.0], [6.5, 6.0]],
                    [1.0, 1.0, 2.0, 1.0, 1.0],
                ),
            ],
            vec![1.0],
        ),
        (
            [
                arc(0.0, 9.0, -0.2, 0.2),
                spline(2.0),
                arc(15.0, 9.0, -0.2, 0.2),
                arc(16.0, 9.0, -0.2, 0.2),
            ],
            vec![0.0, 1.0],
        ),
    ]
}

/// A surface placed again that folds or runs through itself is not handed out (#4531): these stay
/// refused, at ten times the size too.
#[test]
fn a_network_placed_again_into_itself_stays_refused_at_every_size() {
    for (i, (four, at)) in placed_into_itself().iter().enumerate() {
        for k in [1.0, 10.0] {
            let four = four.each_ref().map(|side| sized(side, k));
            let vs: Vec<PatchSide> = at.iter().map(|&t| cubic_across(&four, t)).collect();
            let why = refusal(&four, &vs);
            assert!(
                matches!(why, PatchRefusal::SurfaceTurnsBack { .. }),
                "{i} at {k}: {why:?}"
            );
        }
    }
}

/// One that is placed again and lies open is built at ten times the size too.
#[test]
fn a_network_is_placed_again_at_every_size() {
    let wide = close_pairs(MILD, 1.2);
    let vs = [0.0, 1.0].map(|t| cubic_across(&wide, t));
    for k in [1.0, 10.0] {
        let (us, vs) = (
            wide.each_ref().map(|s| sized(s, k)),
            vs.each_ref().map(|s| sized(s, k)),
        );
        all_within(&made(&us, &vs).1);
    }
}
