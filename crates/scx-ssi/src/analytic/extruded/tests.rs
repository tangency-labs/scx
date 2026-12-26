// Written for solidcorex. Apache-2.0.
//! Truth for an extrusion lying in a plane: the regions' areas follow from the generator's
//! data in closed form (a parallelogram's base times its height), not from a run.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Closed, Extrusion, Plane, Procedural, Surface};

use super::super::{Intersection, Overlap, intersect};

fn acc(t: f64) -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(t)).unwrap();
    [a, a]
}

fn res(t: f64) -> Resolution {
    Resolution::new(Length::from_mm(t)).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
    Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
}

/// The plane `z = 0`, uv its `x` and `y`.
fn ground() -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
    ))
}

fn extrusion(c: &Curve, u: Extent1d, along: Vec3, v: Extent1d) -> (Surface, Extent2d) {
    let e = Extrusion::new(c, u, along, v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let x = rect(u.min(), v.min(), u.max(), v.max());
    (s, x)
}

/// The line `(-1, -1, z) + u x` over `[0, 2]` swept along `2 y` over `[0, 1]`: the square
/// `[-1, 1]^2` at height `z`.
fn square_at(z: f64) -> (Surface, Extent2d) {
    let line = Line::new(Point3::new(-1.0, -1.0, z), Vec3::X).unwrap();
    extrusion(
        &Curve::Line(line),
        ext(0.0, 2.0),
        Vec3::new(0.0, 2.0, 0.0),
        ext(0.0, 1.0),
    )
}

fn area(poly: &[Point2]) -> f64 {
    0.5 * poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(p, q)| p.x * q.y - p.y * q.x)
        .sum::<f64>()
}

fn pieces(got: Closed<Intersection>) -> Vec<Overlap> {
    match got {
        Closed::Solved(Intersection::Coincident(o)) => o,
        other => panic!("not coincident: {other:?}"),
    }
}

#[test]
fn a_swept_line_in_the_plane_is_its_square() {
    let (s, se) = square_at(0.0);
    let pe = rect(-0.5, -0.5, 0.5, 0.5);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    // The plane's half-square is all of the overlap: area 1 in the plane's uv, and the
    // extrusion's `[0.5, 1.5] x [0.25, 0.75]` in its own.
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    let on_a: f64 = o.iter().map(|p| area(&p.on_a).abs()).sum();
    assert!((on_b - 1.0).abs() < 1e-12, "{on_b}");
    assert!((on_a - 0.5).abs() < 1e-12, "{on_a}");
    for p in &o {
        assert_eq!(p.on_a.len(), p.on_b.len());
        for (a, b) in p.on_a.iter().zip(&p.on_b) {
            let q = s.point(*a);
            assert!((q - Point3::new(b.x, b.y, 0.0)).length() < 1e-12);
        }
    }
}

#[test]
fn the_plane_first_swaps_the_pieces() {
    let (s, se) = square_at(0.0);
    let pe = rect(-0.5, -0.5, 0.5, 0.5);
    let ab = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    let ba = pieces(intersect(&ground(), &pe, &s, &se, acc(1e-9), res(1e-9)));
    assert_eq!(ab.len(), ba.len());
    for (x, y) in ab.iter().zip(&ba) {
        // The plane's polygon is now first and the extrusion's second.
        assert_eq!(y.on_a.len(), x.on_b.len());
        assert!((area(&y.on_a).abs() - area(&x.on_b).abs()).abs() < 1e-12);
        assert!((area(&y.on_b).abs() - area(&x.on_a).abs()).abs() < 1e-12);
    }
}

#[test]
fn a_parabola_swept_in_its_plane_covers_its_base_times_its_height() {
    // `G(u)` from (0, 0) through (1, 0.2) to (2, 0) (one quadratic span), swept along `y`
    // over [0, 1]: each strip is a parallelogram of base `dx` and height 1, so the region
    // is 2 whatever the curve does in `y`.
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![[0.0, 0.0, 0.0], [1.0, 0.2, 0.0], [2.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let (s, se) = extrusion(
        &Curve::Nurbs(Arc::new(c)),
        ext(0.0, 1.0),
        Vec3::Y,
        ext(0.0, 1.0),
    );
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-6), res(1e-6)));
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    let on_a: f64 = o.iter().map(|p| area(&p.on_a).abs()).sum();
    assert!((on_b - 2.0).abs() < 1e-9, "{on_b}");
    assert!((on_a - 1.0).abs() < 1e-9, "{on_a}");
    // Each vertex pair is one point within the tolerance.
    for p in &o {
        for (a, b) in p.on_a.iter().zip(&p.on_b) {
            assert!((s.point(*a) - Point3::new(b.x, b.y, 0.0)).length() <= 1e-6);
        }
    }
}

#[test]
fn a_rational_point_off_the_plane_is_not_in_it() {
    // The middle control point lifted 1 mm: the curve leaves the plane, no certificate.
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0]],
        Some(vec![1.0, 0.5, 1.0]),
    )
    .unwrap();
    let (s, se) = extrusion(
        &Curve::Nurbs(Arc::new(c)),
        ext(0.0, 1.0),
        Vec3::Y,
        ext(0.0, 1.0),
    );
    let got = intersect(
        &s,
        &se,
        &ground(),
        &rect(-5.0, -5.0, 5.0, 5.0),
        acc(1e-6),
        res(1e-6),
    );
    assert!(!matches!(got, Closed::Solved(Intersection::Coincident(_))));
}

#[test]
fn lifted_or_tilted_is_not_coincident() {
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    // Lifted by a thousand tolerances.
    let (s, se) = square_at(1e-6);
    let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
    assert!(!matches!(got, Closed::Solved(Intersection::Coincident(_))));
    // In the plane at `v = 0`, swept a little out of it.
    let line = Line::new(Point3::new(-1.0, -1.0, 0.0), Vec3::X).unwrap();
    let (s, se) = extrusion(
        &Curve::Line(line),
        ext(0.0, 2.0),
        Vec3::new(0.0, 2.0, 1e-6),
        ext(0.0, 1.0),
    );
    let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
    assert!(!matches!(got, Closed::Solved(Intersection::Coincident(_))));
}

#[test]
fn in_the_plane_but_beside_its_extent_is_empty() {
    let (s, se) = square_at(0.0);
    let pe = rect(3.0, 3.0, 4.0, 4.0);
    let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
    assert!(
        matches!(got, Closed::Solved(Intersection::Empty)),
        "{got:?}"
    );
}

/// A rational quadratic in the plane `y = 0` (a quarter circle of radius 2 about the origin)
/// swept along a leaning `E` over `v` in `[-1, 3]`.
fn leaning_arc() -> (NurbsCurve<3>, Vec3, Surface, Extent2d) {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![[2.0, 0.0, 0.0], [2.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    let along = Vec3::new(0.3, 1.0, -0.2);
    let (s, se) = extrusion(
        &Curve::Nurbs(Arc::new(c.clone())),
        ext(0.0, 1.0),
        along,
        ext(-1.0, 3.0),
    );
    (c, along, s, se)
}

/// The plane `y = h`, its normal `-y`.
fn wall_at(h: f64) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, h, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap(),
    ))
}

fn one_curve(got: Closed<Intersection>) -> super::super::IntersectionCurve {
    match got {
        Closed::Solved(Intersection::Pieces { mut curves, points }) => {
            assert_eq!((curves.len(), points.len()), (1, 0));
            curves.pop().unwrap()
        }
        other => panic!("not one curve: {other:?}"),
    }
}

#[test]
fn a_plane_across_the_sweep_cuts_the_generator_carried_along_it() {
    // Truth: the section of `G(u) + v E` by `y = h` is `G(u) + (h / E_y) E`, every `u`.
    let (c, along, s, se) = leaning_arc();
    let h = 1.5;
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let got = one_curve(intersect(&s, &se, &wall_at(h), &pe, acc(1e-6), res(1e-6)));
    assert_eq!(got.contact, super::super::Contact::Transversal);
    let Curve::Nurbs(n) = &got.curve else {
        panic!("{:?}", got.curve)
    };
    let (a, b) = (got.span.min(), got.span.max());
    assert_eq!(b - a, 1.0);
    let reversed = a < 0.0;
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let u = if reversed { -t } else { t };
        let g = c.point(t, scx_nurbs::Approach::Above).unwrap();
        let want = Point3::new(g[0], g[1], g[2]) + along * (h / along.y);
        let p = n.point(u, scx_nurbs::Approach::Above).unwrap();
        assert!(
            (Point3::new(p[0], p[1], p[2]) - want).length() < 1e-12,
            "{t}"
        );
    }
    // The curve runs along `n_s x n_plane`, `n_s = G' x E`, the surface first.
    let [_, d] = n
        .derivs::<2>(0.5 * (a + b), scx_nurbs::Approach::Above)
        .unwrap();
    let side = [scx_nurbs::Approach::Above; 2];
    let ns = s.normal(Point2::new(0.5, h / along.y), side).unwrap();
    let np = Vec3::new(0.0, -1.0, 0.0);
    assert!(Vec3::from(d).dot(Vec3::from(ns).cross(np)) > 0.0);
}

/// A cubic B-spline with an inner knot (5 control points, knots `0 0 0 0 1/2 1 1 1 1`), not
/// planar, and a rational quarter arc, each swept along `E` over `v` in `[-1, 3]` and cut by
/// the plane `y = h` (normal `-y`), the sweep square to it (`E = y`) and leaning
/// (`E = (0.3, 1, -0.2)`). Truth (TG26, PF543): the cut's knots (and weights) are the
/// generator's, and its point at `t` is `G(t) + ((h - G_y(t)) / E_y) E`, which lies on the surface (at
/// `v = (h - G_y) / E_y`) and on the plane (`y = h`).
#[test]
fn a_knotted_cubic_and_a_rational_arc_cut_across_the_sweep_keep_their_knots() {
    let cubic = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 2.0],
            [2.0, 0.5, -1.0],
            [3.0, 0.0, 1.0],
            [4.0, 0.2, 0.0],
        ],
        None,
    )
    .unwrap();
    let (arc, _, _, _) = leaning_arc();
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    for (what, c) in [("cubic", cubic), ("arc", arc)] {
        for along in [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.3, 1.0, -0.2)] {
            let (s, se) = extrusion(
                &Curve::Nurbs(Arc::new(c.clone())),
                ext(0.0, 1.0),
                along,
                ext(-1.0, 3.0),
            );
            let h = 1.5;
            let got = one_curve(intersect(&s, &se, &wall_at(h), &pe, acc(1e-6), res(1e-6)));
            let Curve::Nurbs(n) = &got.curve else {
                panic!("{what}: {:?}", got.curve)
            };
            let reversed = got.span.min() < 0.0;
            let negate = |ks: &[f64]| -> Vec<f64> {
                if reversed {
                    ks.iter().rev().map(|k| -k).collect()
                } else {
                    ks.to_vec()
                }
            };
            assert_eq!(n.knots(), &negate(c.knots())[..], "{what} {along:?}");
            assert_eq!(n.weights().is_some(), c.weights().is_some(), "{what}");
            for i in 0..=16 {
                let t = f64::from(i) / 16.0;
                let u = if reversed { -t } else { t };
                let g = c.point(t, scx_nurbs::Approach::Above).unwrap();
                let v = (h - g[1]) / along.y;
                let want = Point3::new(g[0], g[1], g[2]) + along * v;
                let p = n.point(u, scx_nurbs::Approach::Above).unwrap();
                let p = Point3::new(p[0], p[1], p[2]);
                assert!((p - want).length() < 1e-12, "{what} {along:?} at {t}");
                // on the plane
                assert!(
                    (p.y - h).abs() < 1e-12,
                    "{what} {along:?} at {t}: y {}",
                    p.y
                );
                // on the surface: the extrusion's point at (t, v) is the same
                let on = s.point(Point2::new(t, v));
                assert!((on - p).length() < 1e-12, "{what} {along:?} at {t}");
            }
        }
    }
}

/// TG26: a plane exactly at the sweep's end (`y = 3`, where `v` reaches its top 3; `y = -1` at
/// its foot), as the leaning planar arc's every point sits at `v` equal to it. The section
/// is the whole arc, solved (the heights are inside the sweep's closed `[-1, 3]`), not empty
/// and not general; a plane 1e-3 past either end meets nothing.
#[test]
fn a_plane_exactly_at_the_sweeps_end_is_not_empty() {
    let (_, _, s, se) = leaning_arc();
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    for y in [3.0, -1.0] {
        let got = intersect(&s, &se, &wall_at(y), &pe, acc(1e-6), res(1e-6));
        let c = one_curve(got);
        assert_eq!(c.contact, super::super::Contact::Transversal, "{y}");
        let Curve::Nurbs(n) = &c.curve else { panic!() };
        assert!(n.points().iter().all(|p| (p[1] - y).abs() < 1e-12), "{y}");
    }
    for y in [3.0 + 1e-3, -1.0 - 1e-3] {
        let got = intersect(&s, &se, &wall_at(y), &pe, acc(1e-6), res(1e-6));
        assert!(
            matches!(got, Closed::Solved(Intersection::Empty)),
            "{y}: {got:?}"
        );
    }
}

#[test]
fn the_plane_first_runs_the_cut_the_other_way() {
    let (_, _, s, se) = leaning_arc();
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let first = one_curve(intersect(&s, &se, &wall_at(1.5), &pe, acc(1e-6), res(1e-6)));
    let second = one_curve(intersect(&wall_at(1.5), &pe, &s, &se, acc(1e-6), res(1e-6)));
    assert_eq!(first.span.min(), -second.span.max());
}

#[test]
fn a_plane_past_the_sweep_meets_nothing_and_one_through_its_end_stays_general() {
    let (_, _, s, se) = leaning_arc();
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    // `v` reaches 3 at `y = 3`: the plane `y = 4` is a whole unit away.
    let got = intersect(&s, &se, &wall_at(4.0), &pe, acc(1e-6), res(1e-6));
    assert!(
        matches!(got, Closed::Solved(Intersection::Empty)),
        "{got:?}"
    );
    // A plane extent that cuts the section leaves it to the general method.
    let small = rect(-10.0, -10.0, 1.0, 10.0);
    let got = intersect(&s, &se, &wall_at(1.5), &small, acc(1e-6), res(1e-6));
    assert!(matches!(got, Closed::General), "{got:?}");
}

#[test]
fn a_ruled_net_of_two_rows_one_vector_apart_is_cut_as_its_extrusion() {
    // The arc's net with a second row `4 E` along, over `v` in `[0, 1]`: the extrusion
    // `G(u) + 4 v E`, cut by `y = 1.5` at `G(u) + (1.5 / E_y) E`, as the procedural one is.
    let (c, along, s, se) = leaning_arc();
    let d = along * 4.0;
    let pts: Vec<[f64; 3]> = c
        .points()
        .iter()
        .flat_map(|p| [*p, [p[0] + d.x, p[1] + d.y, p[2] + d.z]])
        .collect();
    let w: Vec<f64> = c.weights().unwrap().iter().flat_map(|&w| [w, w]).collect();
    let net = scx_nurbs_surface::NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(3, 2, w).unwrap()),
    )
    .unwrap();
    let ruled = Surface::Nurbs(Arc::new(net));
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let unit = rect(0.0, 0.0, 1.0, 1.0);
    let want = one_curve(intersect(&s, &se, &wall_at(1.5), &pe, acc(1e-6), res(1e-6)));
    let got = one_curve(intersect(
        &ruled,
        &unit,
        &wall_at(1.5),
        &pe,
        acc(1e-6),
        res(1e-6),
    ));
    assert_eq!(got.span, want.span);
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (&got.curve, &want.curve) else {
        panic!("{got:?}")
    };
    for (p, q) in a.points().iter().zip(b.points()) {
        for k in 0..3 {
            assert!((p[k] - q[k]).abs() < 1e-12);
        }
    }
    // One row bent off the vector by more than the tolerance: not an extrusion.
    let mut bent = ruled_points(&c, d);
    bent[3][0] += 1e-3;
    let net = scx_nurbs_surface::NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, bent).unwrap(),
        None,
    )
    .unwrap();
    let got = intersect(
        &Surface::Nurbs(Arc::new(net)),
        &unit,
        &wall_at(1.5),
        &pe,
        acc(1e-6),
        res(1e-6),
    );
    assert!(matches!(got, Closed::General), "{got:?}");
}

#[test]
fn a_ruled_net_grown_along_its_sweep_is_cut_as_its_extrusion() {
    // The two-row net of the test above grown along its sweep (PF1514: the extended
    // closure's NURBS ring, `extend_sides`): four columns at the places 0, 1/4, 3/5 and 1, each
    // the arc moved by its place times `4 E`, is the same surface and the same section.
    let (c, along, s, se) = leaning_arc();
    let d = along * 4.0;
    let places = [0.0, 0.25, 0.6, 1.0];
    let grown = |shift: &dyn Fn(usize, usize) -> f64, drift: f64| {
        let pts: Vec<[f64; 3]> = c
            .points()
            .iter()
            .enumerate()
            .flat_map(|(i, p)| {
                places.iter().enumerate().map(move |(j, &g)| {
                    let g = g + shift(i, j);
                    [p[0] + g * d.x, p[1] + g * d.y, p[2] + g * d.z]
                })
            })
            .collect();
        // Each column's weights scaled by `1 + j drift`: rounding in an extension's arithmetic.
        let w: Vec<f64> = c
            .weights()
            .unwrap()
            .iter()
            .flat_map(|&w| (0..4_u8).map(move |j| w * (1.0 + f64::from(j) * drift)))
            .collect();
        let rows = c.points().len();
        let net = scx_nurbs_surface::NurbsSurface::new(
            c.knot_vector().clone(),
            KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.6, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(rows, 4, pts).unwrap(),
            Some(scx_nurbs_surface::Net::new(rows, 4, w).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    };
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let unit = rect(0.0, 0.0, 1.0, 1.0);
    let want = one_curve(intersect(&s, &se, &wall_at(1.5), &pe, acc(1e-6), res(1e-6)));
    let straight = grown(&|_, _| 0.0, 0.0);
    let got = one_curve(intersect(
        &straight,
        &unit,
        &wall_at(1.5),
        &pe,
        acc(1e-6),
        res(1e-6),
    ));
    assert_eq!(got.span, want.span);
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (&got.curve, &want.curve) else {
        panic!("{got:?}")
    };
    for (p, q) in a.points().iter().zip(b.points()) {
        for k in 0..3 {
            assert!((p[k] - q[k]).abs() < 1e-12);
        }
    }
    // One inner column moved along the vector by more than the tolerance: still a ruled
    // surface of translates, but not linear in its sweep parameter, so not this extrusion.
    let uneven = grown(&|_, j| if j == 2 { 1e-3 } else { 0.0 }, 0.0);
    let got = intersect(&uneven, &unit, &wall_at(1.5), &pe, acc(1e-6), res(1e-6));
    assert!(matches!(got, Closed::General), "{got:?}");
    // Weights along a row apart by rounding (the PF1514 ring's differ in the last bits): the
    // drift's bound is added and the section is the same; apart by more, not this extrusion.
    let rounded = grown(&|_, _| 0.0, 4.0 * f64::EPSILON);
    let got = one_curve(intersect(
        &rounded,
        &unit,
        &wall_at(1.5),
        &pe,
        acc(1e-6),
        res(1e-6),
    ));
    assert_eq!(got.span, want.span);
    let reweighted = grown(&|_, _| 0.0, 1e-6);
    let got = intersect(&reweighted, &unit, &wall_at(1.5), &pe, acc(1e-6), res(1e-6));
    assert!(matches!(got, Closed::General), "{got:?}");
}

/// Row PF8537: an arch written as a ruled net, its far row's end `1e-7` high, cut near its top by a
/// plane along the sweep. The line is within its figure of both surfaces, and the net's own
/// section at the far row is about twice that from it: the figure is claimed of the surfaces only.
#[test]
fn a_line_along_a_bent_sweep_claims_its_distance_from_the_surfaces_only() {
    let (c, ..) = leaning_arc();
    let bend = 1e-7;
    let mut pts = ruled_points(&c, Vec3::new(0.0, 4.0, 0.0));
    pts[5][2] += bend;
    let net = scx_nurbs_surface::NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let h = 1.99;
    let floor = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap(),
    ));
    let got = one_curve(intersect(
        &Surface::Nurbs(Arc::new(net)),
        &rect(0.0, 0.0, 1.0, 1.0),
        &floor,
        &rect(-10.0, -10.0, 10.0, 10.0),
        acc(1e-6),
        res(1e-6),
    ));
    assert!(matches!(got.curve, Curve::Line(_)), "{got:?}");
    assert_eq!(got.on_surfaces, Some(got.near));
    // The far row is `z = 4 u - (2 - bend) u^2`, `x = 2 - 2 u^2`.
    let k = 2.0 - bend;
    let u = (4.0 - (16.0 - 4.0 * k * h).sqrt()) / (2.0 * k);
    let off = (2.0 - 2.0 * u * u - got.curve.point(got.span.max()).x).abs();
    let near = got.near.mm();
    assert!((bend..1e-6).contains(&near), "{near:e}");
    assert!(off > 1.5 * near, "{off:e} {near:e}");
}

/// Row PF8537: a square whose last corner is `2^-39 sqrt(2)` short of its first is closed by moving
/// the cut's last point onto its first, and the figures pay for that beside the net's own offset,
/// `2^-44` at one corner: the last side as written is some ten times that offset off its wall.
#[test]
fn a_cut_closed_onto_its_first_point_states_how_far_that_moves_it() {
    let gap = 1.0 / f64::from(1_u32 << 20) / f64::from(1_u32 << 19);
    let dent = gap / 32.0;
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [gap, gap, 0.0],
        ],
        None,
    )
    .unwrap();
    let mut pts = ruled_points(&c, Vec3::new(0.0, 0.0, 8.0));
    pts[5][0] += dent;
    let net = scx_nurbs_surface::NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(5, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    // The wall over the last side.
    let wall = Vec3::new(1.0 - gap, gap, 0.0);
    let wall = wall * (1.0 / wall.length());
    for lean in [0.0_f64, 60.0] {
        let (sin, cos) = scx_num::fmath::sin_cos(lean.to_radians());
        let n = Vec3::new(sin, 0.0, cos);
        let p0 = Point3::new(0.0, 0.0, 4.0);
        let got = one_curve(intersect(
            &Surface::Nurbs(Arc::new(net.clone())),
            &rect(0.0, 0.0, 4.0, 1.0),
            &Surface::Plane(Plane::new(Frame::new(p0, n, Vec3::Y).unwrap())),
            &rect(-10.0, -10.0, 10.0, 10.0),
            acc(1e-5),
            res(1e-5),
        ));
        let Curve::Nurbs(curve) = &got.curve else {
            panic!("{got:?}")
        };
        assert_eq!(curve.points().first(), curve.points().last());
        let (mut each, mut far) = (0.0_f64, 0.0_f64);
        for k in 0..=64 {
            // The last side, whichever way the curve runs.
            let s = f64::from(k) / 64.0;
            let t = if got.span.min() < 0.0 {
                got.span.min() + s
            } else {
                got.span.max() - s
            };
            let p = got.curve.point(t);
            let a = (p - Point3::new(0.0, 1.0, 0.0)).dot(wall);
            let b = (p - p0).dot(n);
            each = each.max(a.abs()).max(b.abs());
            let m = wall.dot(n);
            let d = (a * a + b * b - 2.0 * a * b * m).max(0.0).sqrt();
            far = far.max(d / wall.cross(n).length());
        }
        let (walls, near) = (got.on_surfaces.unwrap().mm(), got.near.mm());
        assert!(each > 8.0 * dent, "{lean}: {each:e}");
        assert!(each <= walls && walls < 1e-11, "{lean}: {each:e} {walls:e}");
        assert!(far <= near && near < 1e-10, "{lean}: {far:e} {near:e}");
    }
}

/// Row PF8537: a net asked past its knots runs on there, and stands farther from the extrusion it is
/// read as than any of its own rows. `(u, d u v, v)`, its knots to 1, cut at `v = 2`: the section is
/// `(u, 2 d u, 2)`, twice as far from the curve as the net's far corner is.
#[test]
fn a_net_asked_past_its_knots_states_how_far_it_runs_from_its_sweep() {
    let d = 1.0 / f64::from(1_u32 << 20);
    // Degree two along `u`, so that only `v` can be read as the sweep, whichever comes first.
    let net = |slope: f64, turned: bool| {
        let two = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let three = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let low = [0.0, 0.5, 1.0].map(|x| [x, 0.0, 0.0]);
        let high = [0.0, 0.5, 1.0].map(|x| [x, slope * x, 1.0]);
        let net = if turned {
            let pts = scx_nurbs_surface::Net::new(2, 3, [low, high].concat()).unwrap();
            scx_nurbs_surface::NurbsSurface::new(two, three, pts, None)
        } else {
            let pts = low.iter().zip(&high).flat_map(|(a, b)| [*a, *b]).collect();
            let pts = scx_nurbs_surface::Net::new(3, 2, pts).unwrap();
            scx_nurbs_surface::NurbsSurface::new(three, two, pts, None)
        };
        Surface::Nurbs(Arc::new(net.unwrap()))
    };
    let (up, turned) = (net(d, false), net(d, true));
    let plane = |h: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
        Surface::Plane(Plane::new(at))
    };
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    for (wall, over, h) in [
        (&up, rect(0.0, 0.0, 1.0, 2.25), 2.0),
        (&turned, rect(0.0, 0.0, 2.25, 1.0), 2.0),
        (&up, rect(0.0, -1.25, 1.0, 1.0), -1.0),
        (&turned, rect(-1.25, 0.0, 1.0, 1.0), -1.0),
    ] {
        let floor = plane(h);
        for first in [false, true] {
            let (tol, fine) = (acc(1e-5), res(1e-5));
            let got = one_curve(if first {
                intersect(&floor, &pe, wall, &over, tol, fine)
            } else {
                intersect(wall, &over, &floor, &pe, tol, fine)
            });
            let mut far = 0.0_f64;
            for t in [got.span.min(), got.span.max()] {
                let p = got.curve.point(t);
                far = far.max((p.y - d * h * p.x).abs() / scx_num::fmath::hypot(d * h, 1.0));
            }
            let (walls, near) = (got.on_surfaces.unwrap(), got.near);
            assert!(far > 0.9 * d, "{h} {first}: {far:e}");
            assert!(
                far <= walls.mm() && far <= near.mm(),
                "{h}: {far:e} {got:?}"
            );
            assert!(near.mm() < 8.0 * d, "{near:?}");
        }
    }
    // A slope that is past the tolerance out there, though not at the knots, is no extrusion.
    let steep = net(8e-6, false);
    let over = rect(0.0, 0.0, 1.0, 2.25);
    let got = intersect(&steep, &over, &plane(2.0), &pe, acc(1e-5), res(1e-5));
    assert!(matches!(got, Closed::General), "{got:?}");
}

/// Row PF8537: a net's stored numerators are divided by its weights to be read, and far past its knots
/// the rounding of that is a distance. Here the top row reads `2^-36` along `y` and is stored `4/3` of it, so four
/// million lengths up the wall stands `2.03e-5` from the section the reading gives. No closed form
/// answers; near the knots the same net is cut as before.
#[test]
fn a_net_asked_far_past_its_knots_is_not_read_by_its_rounded_points() {
    let cell = f64::from(1_u32 << 16);
    let step = 1.0 / f64::from(1_u32 << 18) / f64::from(1_u32 << 18);
    let nick = 1.0 / f64::from(1_u32 << 30) / f64::from(1_u32 << 30);
    let xs = [(1.0, 1.0), (0.5, 0.5), (0.0, nick)];
    let rows = xs.map(|(b, t)| {
        let top = [t, cell + step, 1.0 / f64::from(1_u32 << 15)];
        [[b, cell, 0.0], top]
    });
    let net = scx_nurbs_surface::NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, rows.concat()).unwrap(),
        Some(scx_nurbs_surface::Net::new(3, 2, vec![3.0; 6]).unwrap()),
    )
    .unwrap();
    // The control is what it says: read back, the top row is one step up; stored, it is 4/3 of one.
    let (y, q) = (
        rows[0][1][1],
        net.weighted_points().unwrap().get(0, 1).unwrap()[1],
    );
    assert_eq!(q - 3.0 * cell, 4.0 * step);
    assert_eq!(q / 3.0, y);
    // The plane along that wall, through what is stored at `v = 2^22`: four steps in three off the
    // sweep as read, `6.1e-5`. The sweep tells nothing there, so no other form of its rulings is asked
    // and the whole wall is left open.
    let up = 4.0 / 3.0 * step * f64::from(1_u32 << 22);
    let beside =
        Plane::new(Frame::new(Point3::new(0.0, cell + up, 0.0), Vec3::Y, Vec3::X).unwrap());
    let long = rect(0.0, 0.0, 1.0, f64::from(1_u32 << 23));
    let room = rect(-1e4, -1e4, 1e4, 1e4);
    let open = super::may_meet(&net, &long, &beside, &room, 1e-5);
    assert!(!open.is_empty());
    assert!(super::is_along(&net, &long, &beside, 1e-5));
    let wall = Surface::Nurbs(Arc::new(net));
    let pe = rect(-10.0, -cell - 10.0, 10.0, cell + 10.0);
    let cut = |h: f64, v: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
        let floor = Surface::Plane(Plane::new(at));
        intersect(
            &wall,
            &rect(0.0, 0.0, 1.0, v),
            &floor,
            &pe,
            acc(1e-5),
            res(1e-5),
        )
    };
    let far = cut(128.0, f64::from(1_u32 << 23));
    assert!(matches!(far, Closed::General), "{far:?}");
    let near = one_curve(cut(1.0 / f64::from(1_u32 << 16), 1.0));
    // The stored wall is `y = Y + (4/3) step v`; the figure holds of it.
    let miss = (near.curve.point(near.span.mid()).y - cell - 2.0 / 3.0 * step).abs();
    assert!(miss <= near.on_surfaces.unwrap().mm(), "{miss:e} {near:?}");
}

/// Row PF8537: at `z = 2^35` a net's rows read `3` and `5` steps of `2^-17` up and are stored `8/3` and
/// `16/3`, so the sweep read as exact stops two steps under a plane that the stored wall passes by
/// `5/3`. That pair is not told apart, whichever comes first.
#[test]
fn a_net_whose_rounding_reaches_the_plane_is_not_told_apart_from_it() {
    let (big, step) = (f64::from(1_u32 << 31) * 16.0, 1.0 / f64::from(1_u32 << 17));
    let rows = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]]
        .map(|[x, y]| [[x, y, big + 3.0 * step], [x, y, big + 1.0 + 5.0 * step]]);
    let net = scx_nurbs_surface::NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, rows.concat()).unwrap(),
        Some(scx_nurbs_surface::Net::new(3, 2, vec![3.0; 6]).unwrap()),
    )
    .unwrap();
    // The control is what it says: the numerators are 8 and 16 steps up, and read back 3 and 5.
    let q = |j: usize| net.weighted_points().unwrap().get(0, j).unwrap()[2];
    assert_eq!(q(0) - 3.0 * big, 8.0 * step);
    assert_eq!(q(1) - 3.0 * (big + 1.0), 16.0 * step);
    assert_eq!([q(0) / 3.0, q(1) / 3.0], [rows[0][0][2], rows[0][1][2]]);
    let wall = Surface::Nurbs(Arc::new(net));
    let at = Point3::new(0.0, 0.0, big + 6.0 + 17.0 * step);
    let floor = Surface::Plane(Plane::new(Frame::new(at, Vec3::Z, Vec3::X).unwrap()));
    let (over, pe) = (rect(0.0, 0.0, 1.0, 6.0), rect(-10.0, -10.0, 10.0, 10.0));
    let (tol, fine) = (acc(1e-5), res(1e-5));
    let first = intersect(&wall, &over, &floor, &pe, tol, fine);
    let second = intersect(&floor, &pe, &wall, &over, tol, fine);
    assert!(matches!(first, Closed::General), "{first:?}");
    assert!(matches!(second, Closed::General), "{second:?}");
}

/// Row PF8537: weights near the least double round the numerators the curve is evaluated from. The
/// height `0.5 + 2^-25` is lost at the first end, and the figures say how far that puts it off.
#[test]
fn a_cut_whose_weights_lose_its_height_states_how_far_off_the_plane_it_is() {
    let two = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let dent = 1.0 / f64::from(1_u32 << 17) / f64::from(1_u32 << 17);
    let h = 0.5 + 1.0 / f64::from(1_u32 << 25);
    let small = f64::MIN_POSITIVE / f64::from(1_u32 << 28);
    let pts = vec![[0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [1.0, dent, 1.0]];
    let weights = vec![small, small, 1024.0 * small, 1024.0 * small];
    let net = scx_nurbs_surface::NurbsSurface::new(
        two(),
        two(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 2, weights).unwrap()),
    )
    .unwrap();
    let floor = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
    let got = one_curve(intersect(
        &Surface::Nurbs(Arc::new(net)),
        &rect(0.0, 0.0, 1.0, 1.0),
        &Surface::Plane(Plane::new(floor)),
        &rect(-10.0, -10.0, 10.0, 10.0),
        acc(1e-5),
        res(1e-5),
    ));
    let off = [got.span.min(), got.span.max()].map(|t| (got.curve.point(t).z - h).abs());
    let off = off[0].max(off[1]);
    let walls = got.on_surfaces.unwrap().mm();
    assert!(off > 100.0 * dent, "{off:e}");
    assert!(off <= walls && walls <= got.near.mm(), "{off:e} {got:?}");
    assert!(got.near.mm() < 4.0 * off, "{off:e} {got:?}");
}

fn ruled_points(c: &NurbsCurve<3>, d: Vec3) -> Vec<[f64; 3]> {
    c.points()
        .iter()
        .flat_map(|p| [*p, [p[0] + d.x, p[1] + d.y, p[2] + d.z]])
        .collect()
}

/// A polyline in `z = 0` (degree 1, a knot per corner, `u` from 0 to the corner count less
/// one) swept along `y` over `[0, 1]`.
fn polyline(corners: &[[f64; 2]]) -> (Surface, Extent2d) {
    let n = corners.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    let pts = corners.iter().map(|&[x, y]| [x, y, 0.0]).collect();
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap();
    extrusion(
        &Curve::Nurbs(Arc::new(c)),
        ext(0.0, (n - 1) as f64),
        Vec3::Y,
        ext(0.0, 1.0),
    )
}

#[test]
fn a_sweep_turned_back_on_its_generator_covers_its_square() {
    // The line from (-1, 1) along `x` swept along `-2 y`: the square `[-1, 1]^2` again, its
    // parallelograms turning the other way in the plane's uv.
    let line = Line::new(Point3::new(-1.0, 1.0, 0.0), Vec3::X).unwrap();
    let (s, se) = extrusion(
        &Curve::Line(line),
        ext(0.0, 2.0),
        Vec3::new(0.0, -2.0, 0.0),
        ext(0.0, 1.0),
    );
    let pe = rect(-0.5, -0.5, 0.5, 0.5);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    assert!((on_b - 1.0).abs() < 1e-12, "{on_b}");
    // A plane extent beside the square, within the tolerance of its side, only touches it:
    // a piece of no width, as for the square swept the other way.
    for (s, se) in [(s, se), square_at(0.0)] {
        let beside = rect(1.0 + 1e-10, -0.5, 2.0, 0.5);
        let o = pieces(intersect(&s, &se, &ground(), &beside, acc(1e-9), res(1e-9)));
        assert!(o.iter().all(|p| area(&p.on_b).abs() < 1e-18), "{o:?}");
    }
}

#[test]
fn a_generator_folded_back_across_the_sweep_keeps_both_legs() {
    // (0, 0) to (2, 0), then back to (1, 3): the second leg runs back across the sweep, so
    // its parallelogram (base 1, height 1) turns the other way; with the first (base 2) the
    // pieces hold 3 in the plane's uv, overlapping where the legs' images meet.
    let (s, se) = polyline(&[[0.0, 0.0], [2.0, 0.0], [1.0, 3.0]]);
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    let on_a: f64 = o.iter().map(|p| area(&p.on_a).abs()).sum();
    assert!((on_b - 3.0).abs() < 1e-12, "{on_b}");
    assert!((on_a - 2.0).abs() < 1e-12, "{on_a}");
    for p in &o {
        for (a, b) in p.on_a.iter().zip(&p.on_b) {
            assert!((s.point(*a) - Point3::new(b.x, b.y, 0.0)).length() < 1e-12);
        }
    }
}

/// The pin's `flat_stretch_shorter_than_the_sweep_gives_its_copies`: a step along the sweep
/// of 0.5, the sweep 1 long. The region is the two legs' squares (base 1 each, height 1),
/// the step's image on the edges they share with it.
#[test]
fn a_flat_stretch_shorter_than_the_sweep_is_its_neighbours_edges() {
    let (s, se) = polyline(&[[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [2.0, 0.5]]);
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    assert_eq!(o.len(), 2);
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    assert!((on_b - 2.0).abs() < 1e-12, "{on_b}");
    // The squares' edges at `x = 1` run over `y` in [0, 1] and [0.5, 1.5]: they meet along
    // the step, whose image is `y` in [0, 1.5].
    let at_one = |p: &Overlap| -> Vec<f64> {
        p.on_b
            .iter()
            .filter(|q| (q.x - 1.0).abs() < 1e-12)
            .map(|q| q.y)
            .collect()
    };
    let mut ys: Vec<f64> = o.iter().flat_map(at_one).collect();
    ys.sort_by(f64::total_cmp);
    assert_eq!(ys, vec![0.0, 0.5, 1.0, 1.5]);
}

/// The pin's `flat_stretch_longer_than_the_sweep_declines`, and a flat stretch at the end of
/// the range (Open): the surfaces share a line no piece with area holds.
#[test]
fn a_flat_stretch_as_long_as_the_sweep_or_at_an_end_stays_general() {
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    for corners in [
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 3.0], [2.0, 3.0]],
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 1.0]],
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 0.5]],
        vec![[0.0, 0.0], [0.0, 0.5], [1.0, 0.5]],
    ] {
        let (s, se) = polyline(&corners);
        let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
        assert!(matches!(got, Closed::General), "{corners:?}: {got:?}");
    }
}
