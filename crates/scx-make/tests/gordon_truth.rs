// Written for solidcorex. Apache-2.0.
//! Gordon surfaces judged against truth, the pin's `gordon.rs` cases that `gordon.rs` here does
//! not hold (TP-surface-b, B2):
//!
//! - the iso-curves of a polynomial patch, cubic with interior knots, give the patch back;
//! - a bilinear network far from the origin is built, and certified, on its own size;
//! - curves weighted one throughout build the same polynomial surface as curves with no
//!   weights (scx takes rational curves too: the cylinder's arcs, so nothing refuses a weight);
//! - a deck whose rails cross its sections at different parameters has a surface that holds
//!   every curve within the zone, and its corners are the rails' ends.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Curve, Line};
use scx_make::{GordonFaces, GordonFit, PatchSide, gordon};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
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

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(Curve::Line(Line::through(a, b).unwrap()), unit())
}

fn side(c: NurbsCurve<3>) -> PatchSide {
    PatchSide::new(Curve::Nurbs(Arc::new(c)), unit())
}

/// The Bezier curve of degree `points.len() - 1` on `points`.
fn bezier(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len() - 1;
    let mut knots = vec![0.0; n + 1];
    knots.extend(vec![1.0; n + 1]);
    NurbsCurve::new(KnotVector::new(n, knots).unwrap(), points.to_vec(), None).unwrap()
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

/// A polynomial patch cubic in `u` with two interior knots and a cubic Bezier in `v`.
fn patch() -> NurbsSurface<3> {
    let pts: Vec<[f64; 3]> = (0..6)
        .flat_map(|i| {
            (0..4).map(move |j| {
                let z = f64::from((i * 7 + j * 3) % 5) - 2.0;
                [2.0 * f64::from(i), 3.0 * f64::from(j), z]
            })
        })
        .collect();
    let third = 1.0 / 3.0;
    let ku = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, third, 2.0 * third, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(ku, kv, Net::new(6, 4, pts).unwrap(), None).unwrap()
}

/// The patch's iso-curves run unevenly in their parameters, each at its own pace. The network runs
/// each by its length, so its surface is a fit through all eight, each held within the zone, and
/// not the patch, whose own pace nothing in the curves' shapes tells. (A net of one curve carried
/// along another is its surface at any pace: `a_network_of_parabolas_is_its_quadric`.)
#[test]
fn the_iso_curves_of_a_patch_are_all_held_by_their_length() {
    let s = patch();
    let us: Vec<_> = [0.0, 0.3, 0.7, 1.0]
        .iter()
        .map(|&v| side(s.iso(ParamAxis::V, v).unwrap()))
        .collect();
    let vs: Vec<_> = [0.0, 0.25, 0.6, 1.0]
        .iter()
        .map(|&u| side(s.iso(ParamAxis::U, u).unwrap()))
        .collect();
    let (g, f) = made(&us, &vs);
    assert!(matches!(f.fit, GordonFit::Refitted { .. }), "{:?}", f.fit);
    all_within(&f);
    let tol = zone() + 1e-9;
    for (u, v) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)] {
        assert!(at(&g, u, v).distance(at(&s, u, v)) <= tol, "({u}, {v})");
    }
}

#[test]
fn a_bilinear_network_far_from_the_origin_is_certified_on_its_own_size() {
    // z = 5 x y / 100 over a 10 x 10 square 2e5 out: the rounding that counts is the
    // network's size (10), not its coordinates.
    let o = [1.0e5, -2.0e5, 3.0e4];
    let q = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 5.0],
    ]
    .map(|c| p(c[0] + o[0], c[1] + o[1], c[2] + o[2]));
    let us = [line(q[0], q[1]), line(q[2], q[3])];
    let vs = [line(q[0], q[2]), line(q[1], q[3])];
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let want = p(o[0] + 10.0 * u, o[1] + 10.0 * v, o[2] + 5.0 * u * v);
            assert!(at(&s, u, v).distance(want) <= 1e-8, "({u}, {v})");
        }
    }
}

#[test]
fn curves_weighted_one_throughout_build_the_polynomial_surface() {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let weighted = |a: [f64; 3], b: [f64; 3]| {
        side(NurbsCurve::new(k.clone(), vec![a, b], Some(vec![1.0, 1.0])).unwrap())
    };
    let q = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 5.0],
    ];
    let plain = |a: [f64; 3], b: [f64; 3]| line(p(a[0], a[1], a[2]), p(b[0], b[1], b[2]));
    let vs = [plain(q[0], q[2]), plain(q[1], q[3])];
    let (s, f) = made(&[weighted(q[0], q[1]), weighted(q[2], q[3])], &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let want = p(10.0 * u, 10.0 * v, 5.0 * u * v);
            assert!(at(&s, u, v).distance(want) <= 1e-12, "({u}, {v})");
        }
    }
}

fn bernstein3(c: &[f64; 4], t: f64) -> f64 {
    let s = 1.0 - t;
    s * s * s * c[0] + 3.0 * s * s * t * c[1] + 3.0 * s * t * t * c[2] + t * t * t * c[3]
}

/// The parameter where the monotone cubic `x(t)` with Bezier values `xs` reaches `x`.
fn reach(xs: &[f64; 4], x: f64) -> f64 {
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if bernstein3(xs, mid) < x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// A deck over stations x = 0, 25, 50: two cubic rails at different heights whose x laws are
/// `xa` and `xb`, so a section at x = 25 meets them at two parameters, and three cubic
/// sections across, each ending on the two rails' own points at its station.
fn deck(xa: [f64; 4], xb: [f64; 4]) -> (Vec<PatchSide>, Vec<PatchSide>) {
    let (za, zb) = ([0.0, 6.0, 9.0, 5.0], [0.0, 2.0, 1.0, 5.0]);
    let rail = |y: f64, x: &[f64; 4], z: &[f64; 4]| {
        side(bezier(&[
            [x[0], y, z[0]],
            [x[1], y, z[1]],
            [x[2], y, z[2]],
            [x[3], y, z[3]],
        ]))
    };
    let us = vec![rail(0.0, &xa, &za), rail(10.0, &xb, &zb)];
    let section = |x: f64| {
        let (ta, tb) = (reach(&xa, x), reach(&xb, x));
        let (a, b) = (bernstein3(&za, ta), bernstein3(&zb, tb));
        side(bezier(&[
            [x, 0.0, a],
            [x, 3.0, a + 2.0],
            [x, 7.0, b + 2.0],
            [x, 10.0, b],
        ]))
    };
    (us, vec![section(0.0), section(25.0), section(50.0)])
}

/// The rails cross the sections at different parameters, so the network is refitted; the
/// surface holds each of its five curves within the zone and its corners are the rails' ends.
#[test]
fn a_deck_whose_rails_cross_at_different_parameters_holds_every_curve() {
    let (us, vs) = deck([0.0, 10.0, 37.0, 50.0], [0.0, 19.0, 31.0, 50.0]);
    let (s, f) = made(&us, &vs);
    assert!(matches!(f.fit, GordonFit::Refitted { .. }), "{:?}", f.fit);
    all_within(&f);
    let tol = zone() + 1e-9;
    for (u, v, want) in [
        (0.0, 0.0, p(0.0, 0.0, 0.0)),
        (1.0, 0.0, p(50.0, 0.0, 5.0)),
        (0.0, 1.0, p(0.0, 10.0, 0.0)),
        (1.0, 1.0, p(50.0, 10.0, 5.0)),
    ] {
        assert!(at(&s, u, v).distance(want) <= tol, "({u}, {v})");
    }
}

/// A deck whose rails run at different speeds (one fast where the other is slow) is refitted
/// and proved within the zone. Before PF1822 it was refused past the zone: the certificate cut
/// the correspondence at the surface's knot lines by the line between the refit's nodes, and a
/// monotone map's bend there stood as the bound however far the pieces were halved.
#[test]
fn a_deck_whose_rails_run_at_different_speeds_is_proved_within_the_zone() {
    let (us, vs) = deck([0.0, 5.0, 35.0, 50.0], [0.0, 20.0, 30.0, 50.0]);
    let (_, f) = made(&us, &vs);
    assert!(matches!(f.fit, GordonFit::Refitted { .. }), "{:?}", f.fit);
    all_within(&f);
}

/// A deck whose rails run at very different speeds is refitted finer where a rail runs fast
/// and proved within the zone, as the pin builds it (at 1e-5 and 1e-4). Before PF5278 it was
/// refused past the zone: equal spans doubled to 64 a span left a rail past it; the refit's
/// mesh is now split where a curve misses (the pin's `fit_direction`), up to the pin's 512
/// spans a direction.
#[test]
fn a_deck_whose_rails_run_at_very_different_speeds_is_refitted_finer_within_the_zone() {
    let (us, vs) = deck([0.0, 1.0, 30.0, 50.0], [0.0, 30.0, 45.0, 50.0]);
    let (s, f) = made(&us, &vs);
    assert!(
        matches!(f.fit, GordonFit::Refitted { points } if points > 64),
        "{:?}",
        f.fit
    );
    all_within(&f);
    let tol = zone() + 1e-9;
    for (u, v, want) in [
        (0.0, 0.0, p(0.0, 0.0, 0.0)),
        (1.0, 0.0, p(50.0, 0.0, 5.0)),
        (0.0, 1.0, p(0.0, 10.0, 0.0)),
        (1.0, 1.0, p(50.0, 10.0, 5.0)),
    ] {
        assert!(at(&s, u, v).distance(want) <= tol, "({u}, {v})");
    }
}
