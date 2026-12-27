// Written for solidcorex. Apache-2.0.
//! A NURBS surface's nearest point through [`Surface::invert`] (63 §4.2, research 66):
//! - on random surfaces of every knot and weight kind, the foot is no farther than any of a
//!   dense uv sample, it is the surface's own point at its `uv`, and an interior foot is a
//!   stationary point (the residual is normal to the surface);
//! - on an unclamped B-spline, the same;
//! - on exact rational NURBS of a sphere, a torus and a cylinder, the distance is the
//!   analytic one, also for a query at the sphere's centre, where every point is nearest;
//! - the charge counts the patches a query reaches, far fewer than a big face has, and on
//!   a face of 16384 patches the distance is the closed form's;
//! - the budget and the stop flag end the search with errors, and a search that finishes
//!   returns the same bits under any budget that lets it and any warm start's place;
//! - many points through [`Surface::distances_along`]: no entry is nearer than the nearest
//!   distance, and along close points beside a cylinder and a sphere each is the closed form's.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_base::hash::Rng;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Foot, Inversion, Surface, SurfaceError};
use scx_testkit::sample::{self, Knots, Spec, Weights};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn build(
    (pu, pv): (usize, usize),
    ku: Vec<f64>,
    kv: Vec<f64>,
    points: Vec<[f64; 3]>,
    weights: Option<Vec<f64>>,
) -> NurbsSurface<3> {
    let u = KnotVector::new(pu, ku).unwrap();
    let v = KnotVector::new(pv, kv).unwrap();
    let (rows, cols) = (u.point_count(), v.point_count());
    let w = weights.map(|w| Net::new(rows, cols, w).unwrap());
    NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), w).unwrap()
}

/// Random surfaces of every knot and weight kind.
fn randoms(seed: u64) -> Vec<NurbsSurface<3>> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    for (pu, pv) in [(1, 1), (2, 2), (3, 3), (2, 4), (5, 1)] {
        for knots in [
            Knots::Uniform,
            Knots::Random,
            Knots::Clustered,
            Knots::Multiple,
        ] {
            for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                let spec = |degree| Spec {
                    degree,
                    count: degree + 3,
                    knots,
                };
                let d = sample::surface::<3>(&mut rng, (spec(pu), spec(pv)), weights);
                let u = KnotVector::new(d.degrees.0, d.knots_u.clone());
                let v = KnotVector::new(d.degrees.1, d.knots_v.clone());
                let (Ok(u), Ok(v)) = (u, v) else { continue };
                let (rows, cols) = (u.point_count(), v.point_count());
                let w = d.weights.clone().map(|w| Net::new(rows, cols, w).unwrap());
                let points = Net::new(rows, cols, d.points.clone()).unwrap();
                if let Ok(n) = NurbsSurface::new(u, v, points, w) {
                    out.push(n);
                }
            }
        }
    }
    assert!(out.len() > 40, "{}", out.len());
    out
}

fn solve(n: &NurbsSurface<3>, p: Point3, near: Option<Point2>) -> (Foot<Point2>, u64) {
    let mut b = Budget::unlimited();
    let s = Surface::from(n.clone());
    let f = s.invert(p, near, None, &mut b, &Stop::new()).unwrap();
    assert!(f.is_inside(), "{f:?}");
    (f.into_foot(), b.used())
}

fn point(n: &NurbsSurface<3>, uv: Point2) -> Point3 {
    let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
    Point3::new(x, y, z)
}

/// The least distance from `p` over a `k x k` grid of the domain.
fn sampled(n: &NurbsSurface<3>, p: Point3, k: usize) -> f64 {
    let e = n.domain();
    let (lo, hi) = (e.min(), e.max());
    let mut best = f64::INFINITY;
    for i in 0..=k {
        for j in 0..=k {
            let t = |a: f64, b: f64, s: usize| a + (b - a) * s as f64 / k as f64;
            let q = point(n, Point2::new(t(lo.x, hi.x, i), t(lo.y, hi.y, j)));
            best = best.min((p - q).length());
        }
    }
    best
}

/// The foot is the surface's point at its `uv`, no farther than a dense sample, and, inside
/// the domain, a stationary point.
fn check_foot(n: &NurbsSurface<3>, p: Point3, f: &Foot<Point2>, scale: f64) {
    assert_eq!(f.point, point(n, f.at), "{f:?}");
    assert_eq!(f.distance, (p - f.point).length());
    let s = sampled(n, p, 60);
    assert!(
        f.distance <= s + 1e-12 * scale,
        "foot {} sample {s} at {p:?}",
        f.distance
    );
    // Along each direction where the foot is not at a knot or the domain's edge (where the
    // surface may crease or end), the residual is normal to the surface.
    if f.distance <= 1e-6 * scale {
        return;
    }
    let j = n.jet::<1>(f.at.to_array(), ABOVE).unwrap();
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let r = f.point - p;
    for (axis, t, d) in [
        (ParamAxis::U, f.at.x, v(j.get(1, 0).unwrap())),
        (ParamAxis::V, f.at.y, v(j.get(0, 1).unwrap())),
    ] {
        let knots = n.knots(axis);
        let span = knots.last().unwrap() - knots.first().unwrap();
        if knots.iter().any(|&k| (k - t).abs() <= 1e-9 * span) {
            continue;
        }
        // A collapsed edge (a tiny weight's): the surface hardly moves along the direction,
        // whose partial is rounding.
        if d.length() <= 1e-6 * scale {
            continue;
        }
        let e = n.domain();
        let (lo, hi) = match axis {
            ParamAxis::U => (e.min().x, e.max().x),
            ParamAxis::V => (e.min().y, e.max().y),
        };
        if t <= lo + 1e-9 * span || t >= hi - 1e-9 * span {
            continue;
        }
        let c = r.dot(d) / (r.length() * d.length());
        assert!(c.abs() < 1e-6, "cos {c} along {axis:?} at {f:?}");
    }
}

#[test]
fn random_surfaces_give_the_global_nearest() {
    let mut rng = Rng::new(0x54);
    let mut work = Vec::new();
    for n in randoms(0x66) {
        for _ in 0..6 {
            let p = Point3::new(
                1.6 * rng.next_signed_unit(),
                1.6 * rng.next_signed_unit(),
                1.6 * rng.next_signed_unit(),
            );
            let (f, used) = solve(&n, p, None);
            check_foot(&n, p, &f, 4.0);
            work.push(used);
        }
    }
    work.sort_unstable();
    let at = |q: usize| work[(work.len() - 1) * q / 100];
    println!(
        "nurbs invert work over {} queries: median {} p90 {} max {}",
        work.len(),
        at(50),
        at(90),
        at(100)
    );
}

#[test]
fn an_unclamped_bspline_gives_the_global_nearest() {
    // A bicubic on uniform knots 0..=9 with no end multiplicity: the domain is [3, 6]^2.
    let mut rng = Rng::new(9);
    let knots: Vec<f64> = (0..10).map(f64::from).collect();
    let points = (0..36)
        .map(|_| {
            [
                rng.next_signed_unit(),
                rng.next_signed_unit(),
                rng.next_signed_unit(),
            ]
        })
        .collect();
    let n = build((3, 3), knots.clone(), knots, points, None);
    assert_eq!(n.domain().min().to_array(), [3.0, 3.0]);
    for _ in 0..20 {
        let p = Point3::new(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        );
        let (f, _) = solve(&n, p, None);
        check_foot(&n, p, &f, 2.0);
    }
}

// ---------------------------------------------------------------- exact analytic NURBS

/// The unit circle in four quarter arcs over `[0, 1]`: knots, `(cos, sin)` points, weights.
fn circle() -> (Vec<f64>, Vec<(f64, f64)>, Vec<f64>) {
    let w = FRAC_1_SQRT_2;
    (
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        vec![
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ],
        vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    )
}

/// `f(v) (cos, sin)(u) + g(v) z` about the world `z` axis, the profile `(f, g)` a rational
/// curve given as knots, degree, points and weights.
fn revolve(pv: usize, kv: Vec<f64>, prof: &[(f64, f64)], wv: &[f64]) -> NurbsSurface<3> {
    let (ku, around, wu) = circle();
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for (&(c, s), &a) in around.iter().zip(&wu) {
        for (&(f, g), &b) in prof.iter().zip(wv) {
            pts.push([f * c, f * s, g]);
            ws.push(a * b);
        }
    }
    build((2, pv), ku, kv, pts, Some(ws))
}

fn sphere(r: f64) -> NurbsSurface<3> {
    let w = FRAC_1_SQRT_2;
    let prof = [(0.0, -r), (r, -r), (r, 0.0), (r, r), (0.0, r)];
    revolve(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        &prof,
        &[1.0, w, 1.0, w, 1.0],
    )
}

fn torus(major: f64, minor: f64) -> NurbsSurface<3> {
    let (kv, c, wv) = circle();
    let prof: Vec<(f64, f64)> = c
        .iter()
        .map(|&(a, b)| (major + minor * a, minor * b))
        .collect();
    revolve(2, kv, &prof, &wv)
}

fn cylinder(r: f64, h: f64) -> NurbsSurface<3> {
    revolve(1, vec![-h, -h, h, h], &[(r, -h), (r, h)], &[1.0, 1.0])
}

#[test]
fn exact_analytic_nurbs_give_the_analytic_distance() {
    let mut rng = Rng::new(0xa7);
    let (s, t, c) = (sphere(1.5), torus(2.0, 0.5), cylinder(1.0, 2.0));
    let mut q = || {
        Point3::new(
            3.0 * rng.next_signed_unit(),
            3.0 * rng.next_signed_unit(),
            3.0 * rng.next_signed_unit(),
        )
    };
    for _ in 0..40 {
        let p = q();
        let (f, _) = solve(&s, p, None);
        let want = ((p - Point3::ORIGIN).length() - 1.5).abs();
        assert!(
            (f.distance - want).abs() <= 1e-11,
            "sphere {} want {want} at {p:?}",
            f.distance
        );
        check_foot(&s, p, &f, 3.0);

        let (f, _) = solve(&t, p, None);
        let rho = (p.x * p.x + p.y * p.y).sqrt();
        let want = (fmath::hypot(rho - 2.0, p.z) - 0.5).abs();
        assert!(
            (f.distance - want).abs() <= 1e-11,
            "torus {} want {want} at {p:?}",
            f.distance
        );
        check_foot(&t, p, &f, 5.0);

        let p = Point3::new(p.x, p.y, p.z / 2.0);
        let (f, _) = solve(&c, p, None);
        let want = ((p.x * p.x + p.y * p.y).sqrt() - 1.0).abs();
        assert!(
            (f.distance - want).abs() <= 1e-11,
            "cylinder {} want {want} at {p:?}",
            f.distance
        );
    }
}

#[test]
fn a_query_at_the_sphere_centre_is_certified_at_once() {
    let s = sphere(1.5);
    let (f, used) = solve(&s, Point3::ORIGIN, None);
    assert!((f.distance - 1.5).abs() <= 1e-14, "{f:?}");
    // Every patch's bound is the radius at its root: no subdivision is needed.
    assert!(used < 200, "work {used}");
    println!("sphere centre: work {used}");
}

// ---------------------------------------------------------------- budget, stop, determinism

fn wavy() -> NurbsSurface<3> {
    randoms(0x66).swap_remove(30)
}

#[test]
fn the_budget_ends_the_search() {
    let n = Surface::from(wavy());
    let p = Point3::new(0.3, -0.2, 0.9);
    let mut full = Budget::unlimited();
    let want = n.invert(p, None, None, &mut full, &Stop::new()).unwrap();
    let used = full.used();
    // Exactly the work used finishes with the same bits; one unit less does not finish.
    let mut b = Budget::new(used);
    assert_eq!(n.invert(p, None, None, &mut b, &Stop::new()), Ok(want));
    let mut b = Budget::new(used - 1);
    let e = n.invert(p, None, None, &mut b, &Stop::new());
    assert_eq!(
        e,
        Err(SurfaceError::Exhausted(Exhausted { limit: used - 1 }))
    );
    let mut b = Budget::new(0);
    assert!(matches!(
        n.invert(p, None, None, &mut b, &Stop::new()),
        Err(SurfaceError::Exhausted(_))
    ));
}

/// A bicubic of `m` x `m` uniform spans over the unit square, with low bumps.
fn many_spans(m: usize) -> NurbsSurface<3> {
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let mut points = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
            points.push([x, y, 0.05 * fmath::sin(7.0 * x) * fmath::cos(5.0 * y)]);
        }
    }
    build((3, 3), knots.clone(), knots, points, None)
}

#[test]
fn the_charge_counts_the_patches_a_query_reaches() {
    // The search walks the surface's patch tree and builds only the patches near the query
    // (research 88 PF33): a query near a face of 900 patches is charged less than one
    // unit a patch, and one unit less than its work does not finish.
    let m = 30;
    let n = many_spans(m);
    let p = Point3::new(0.4, 0.6, 0.08);
    let (foot, _) = solve(&n, p, None);
    let (again, used) = solve(&n, p, Some(foot.at));
    assert_eq!(again.at, foot.at);
    assert!(0 < used && used < (m * m / 2) as u64, "{used}");
    let s = Surface::from(n);
    let mut b = Budget::new(used - 1);
    assert!(matches!(
        s.invert(p, Some(foot.at), None, &mut b, &Stop::new()),
        Err(SurfaceError::Exhausted(_))
    ));
}

#[test]
fn on_a_flat_face_of_16384_patches_the_distance_is_the_height() {
    // A bicubic of 128 x 128 spans whose net lies in z = 0: the plane, over a curved
    // parametrisation of the unit square. Over the square the nearest distance is the
    // query's height; past its corner, the distance to the corner.
    let m = 128;
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let mut points = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            points.push([i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64, 0.0]);
        }
    }
    let n = build((3, 3), knots.clone(), knots, points, None);
    for (x, y, z) in [
        (0.31, 0.77, 0.25),
        (0.5, 0.5, -1e-3),
        (0.999, 0.001, 2.0),
        (0.123, 0.876, 0.0),
    ] {
        let (f, used) = solve(&n, Point3::new(x, y, z), None);
        assert!((f.distance - z.abs()).abs() <= 1e-12, "{x} {y} {z}: {f:?}");
        assert!(
            (f.point.x - x).abs() < 1e-9 && (f.point.y - y).abs() < 1e-9,
            "{f:?}"
        );
        assert!(used < 2000, "{used}");
    }
    let (f, _) = solve(&n, Point3::new(1.3, 1.4, 1.2), None);
    let want = (0.3_f64 * 0.3 + 0.4 * 0.4 + 1.2 * 1.2).sqrt();
    assert!((f.distance - want).abs() <= 1e-12, "{f:?}");
}

#[test]
fn the_stop_flag_ends_the_search_and_a_clear_one_changes_nothing() {
    let n = Surface::from(wavy());
    let p = Point3::new(-0.4, 0.5, 0.1);
    let stop = Stop::new();
    let a = n
        .invert(p, None, None, &mut Budget::unlimited(), &stop)
        .unwrap();
    let b = n
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert_eq!(a, b);
    stop.set();
    assert_eq!(
        n.invert(p, None, None, &mut Budget::unlimited(), &stop),
        Err(SurfaceError::Stopped)
    );
    // The analytic arms take neither.
    let plane = Surface::from(scx_surface::Plane::new(scx_num::frame::Frame::WORLD));
    assert!(
        plane
            .invert(p, None, None, &mut Budget::new(0), &stop)
            .is_ok()
    );
}

#[test]
fn a_warm_start_moves_only_the_work() {
    let n = wavy();
    let mut rng = Rng::new(3);
    for _ in 0..10 {
        let p = Point3::new(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        );
        let (f, cold) = solve(&n, p, None);
        let (g, warm) = solve(&n, p, Some(f.at));
        assert!(
            (f.distance - g.distance).abs() <= 1e-12 * 4.0,
            "{f:?} {g:?}"
        );
        let (h, _) = solve(&n, p, Some(Point2::new(9.0, -9.0)));
        assert!(
            (f.distance - h.distance).abs() <= 1e-12 * 4.0,
            "{f:?} {h:?}"
        );
        println!("cold {cold} warm {warm}");
    }
}

#[test]
fn the_foot_is_placed_against_the_domain() {
    let s = Surface::from(sphere(1.0));
    let mut b = Budget::unlimited();
    let stop = Stop::new();
    let p = Point3::new(0.0, 0.0, 3.0); // nearest the north pole, v = 1
    let low = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.5).unwrap();
    let f = s.invert(p, None, Some(&low), &mut b, &stop).unwrap();
    assert!(matches!(f, Inversion::Outside(_)), "{f:?}");
    assert!((f.foot().distance - 2.0).abs() <= 1e-12);
    let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    assert!(
        s.invert(p, None, Some(&all), &mut b, &stop)
            .unwrap()
            .is_inside()
    );
    let nan = s
        .invert(Point3::new(f64::NAN, 0.0, 0.0), None, None, &mut b, &stop)
        .unwrap();
    assert!(!nan.is_inside() && nan.foot().distance.is_nan());
}

// ---------------------------------------------------------------- RY3b: rings and far frames

fn framed(o: [f64; 3]) -> scx_num::frame::Frame {
    scx_num::frame::Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The NURBS image of a cylinder of radius 1.2 and height 2.5, and of a sphere of radius
/// 1.3, on `frame`.
fn analytic_images(o: [f64; 3]) -> (Surface, Surface) {
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Sphere};
    let f = framed(o);
    let c = Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.2), Sense::Forward).unwrap());
    let over = Extent2d::from_bounds(0.0, 0.0, 1.2 * 2.0 * core::f64::consts::PI, 2.5).unwrap();
    let c = Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()));
    let s = Surface::Sphere(Sphere::new(f, Length::from_mm(1.3), Sense::Forward).unwrap());
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let s = Surface::Nurbs(std::sync::Arc::new(s.to_nurbs(&over).unwrap()));
    (c, s)
}

/// The distance and the work of `s.invert` at `p`, under a budget that fails a search that
/// does not finish quickly.
fn work(s: &Surface, p: Point3) -> (f64, u64) {
    let mut b = Budget::new(5_000);
    let f = s.invert(p, None, None, &mut b, &Stop::new()).unwrap();
    (f.into_foot().distance, b.used())
}

#[test]
fn a_query_on_an_axis_or_at_a_centre_finishes_in_any_frame() {
    for o in [[0.0; 3], [3.1, -2.7, 1.9], [12000.0, -8000.0, 5000.0]] {
        let (c, s) = analytic_images(o);
        let at = |d: [f64; 3]| Point3::new(o[0] + d[0], o[1] + d[1], o[2] + d[2]);
        // The floor on the gap is a few dozen ulps of the largest coordinate.
        let tol = 1e-11 + 64.0 * f64::EPSILON * o.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        for z in [0.4, 1.0, 2.2] {
            let (d, used) = work(&c, at([0.0, 0.0, z]));
            assert!((d - 1.2).abs() <= tol, "{o:?} axis {z}: {d}");
            assert!(used < 2_000, "{o:?} axis {z}: work {used}");
        }
        let (d, used) = work(&s, at([0.0; 3]));
        assert!((d - 1.3).abs() <= tol, "{o:?} centre: {d}");
        assert!(used < 2_000, "{o:?} centre: work {used}");
    }
}

#[test]
fn a_far_curved_face_gives_the_analytic_distance_in_few_units() {
    let o = [12000.0, -8000.0, 5000.0];
    let (c, s) = analytic_images(o);
    let tol = 1e-11 + 64.0 * f64::EPSILON * 12000.0;
    let (d, used) = work(&c, Point3::new(o[0] + 0.5, o[1] + 0.3, o[2] + 1.0));
    assert!((d - (0.34_f64.sqrt() - 1.2).abs()).abs() <= tol, "{d}");
    assert!(used < 2_000, "work {used}");
    let (d, used) = work(&s, Point3::new(o[0] + 0.5, o[1] + 0.3, o[2] + 0.2));
    assert!((d - (0.38_f64.sqrt() - 1.3).abs()).abs() <= tol, "{d}");
    assert!(used < 2_000, "work {used}");
}

#[test]
fn distances_along_a_chain_are_never_understated() {
    let mut rng = Rng::new(0x63);
    for n in randoms(0x66).into_iter().step_by(5) {
        let s = Surface::from(n.clone());
        let e = n.domain();
        let (lo, hi) = (e.min(), e.max());
        let ps: Vec<Point3> = (0..24)
            .map(|i| {
                let t = f64::from(i) / 23.0;
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * t,
                    lo.y + (hi.y - lo.y) * (0.5 + 0.4 * rng.next_signed_unit()),
                );
                let off = Vec3::new(
                    rng.next_signed_unit(),
                    rng.next_signed_unit(),
                    rng.next_signed_unit(),
                );
                point(&n, uv) + off * 0.05
            })
            .collect();
        let got = s
            .distances_along(&ps, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(got.len(), ps.len());
        for (&p, &d) in ps.iter().zip(&got) {
            // the certified search alone
            let inv = s
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let nearest = (s.point(inv.foot().at) - p).length();
            // the foot is a point of the surface: never nearer than the nearest by more than
            // the search's own resolution
            assert!(d >= nearest - 1e-9, "{d} {nearest}");
        }
    }
}

#[test]
fn distances_along_close_points_beside_a_smooth_surface_are_the_nearest() {
    let (c, s) = analytic_images([0.0; 3]);
    let f = framed([0.0; 3]);
    let (x, y, z): (Vec3, Vec3, Vec3) = (f.x().into(), f.y().into(), f.z().into());
    // three quarters of a turn, rising, each point its own distance off, in and out
    let walk = |r: f64, rise: f64, round: bool| -> (Vec<Point3>, Vec<f64>) {
        (0..200)
            .map(|i| {
                let t = f64::from(i) / 199.0;
                let off = 1e-3 * (f64::from(i % 7) - 3.0);
                let (sin, cos) = fmath::sin_cos(0.3 + 4.7 * t);
                let up = 0.1 + rise * t;
                let flat = x * cos + y * sin;
                let p = if round {
                    let (su, cu) = fmath::sin_cos(up);
                    (flat * cu + z * su) * (r + off)
                } else {
                    flat * (r + off) + z * up
                };
                (Point3::ORIGIN + p, off.abs())
            })
            .unzip()
    };
    for (surface, (ps, truth)) in [(c, walk(1.2, 2.0, false)), (s, walk(1.3, 1.0, true))] {
        let got = surface
            .distances_along(&ps, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(got.len(), truth.len());
        for (d, t) in got.iter().zip(&truth) {
            assert!((d - t).abs() < 1e-9, "{d} {t}");
        }
    }
}

/// Pin #23428 (tangency-labs/solidcore#3446): a minimize that converges to a saddle of the
/// distance reported it as the nearest point. The saddle `z = 2 x y` over `[-1, 1]²` (the
/// exact twisted bilinear patch `S(u, v) = (2u - 1, 2v - 1, 2 (2u - 1)(2v - 1))`) and the
/// point `P = (0, 0, 1)` above its centre: the centre is a stationary point of the distance, 1
/// away, and the nearest points are `(±1/2, ±1/2, 1/2)`, `√3 / 2` away, at `(u, v)` `(3/4,
/// 3/4)` or `(1/4, 1/4)`. The search here is global (branch and bound over the patches), so a
/// warm start at the saddle cannot hold it; also far from the origin (moved by `1e6`). The
/// paraboloid `(u, v, u² + v²)` started at its round maximum of the distance from `(0, 0, 1)`
/// goes to the circle `u² + v² = 1/2`, `√3 / 2` away; the quartic ridge
/// `(u, v, 150 u² - 100 u⁴)` from the same point to `u = ±0.0816941811425684873`,
/// `0.0817633827650059730` away (the pin's root, bisected to 50 digits).
#[test]
fn a_warm_start_at_a_saddle_of_the_distance_still_finds_the_nearest_point() {
    let half = 0.75_f64.sqrt();
    for shift in [0.0, 1e6] {
        let at = |x: f64, y: f64, z: f64| [x + shift, y + shift, z + shift];
        let n = build(
            (1, 1),
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                at(-1.0, -1.0, 2.0),
                at(-1.0, 1.0, -2.0),
                at(1.0, -1.0, -2.0),
                at(1.0, 1.0, 2.0),
            ],
            None,
        );
        let [x, y, z] = at(0.0, 0.0, 1.0);
        let (f, _) = solve(&n, Point3::new(x, y, z), Some(Point2::new(0.5, 0.5)));
        let tol = 1e-9 * (1.0 + shift);
        assert!((f.distance - half).abs() < tol, "{shift}: {f:?}");
        let (u, v) = (f.at.x, f.at.y);
        assert!(
            (u - v).abs() < 1e-6 && ((u - 0.75).abs() < 1e-6 || (u - 0.25).abs() < 1e-6),
            "{shift}: ({u}, {v})"
        );
    }
    // the paraboloid: Bezier net along each of u, v at -1, 0, 1 with z the sum of u², v²
    let (line, square) = ([-1.0, 0.0, 1.0], [1.0, -1.0, 1.0]);
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            points.push([line[i], line[j], square[i] + square[j]]);
        }
    }
    let k = vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
    let n = build((2, 2), k.clone(), k, points, None);
    let (f, _) = solve(&n, Point3::new(0.0, 0.0, 1.0), Some(Point2::new(0.0, 0.0)));
    assert!((f.distance - half).abs() < 1e-9, "{f:?}");
    assert!(
        (f.at.x * f.at.x + f.at.y * f.at.y - 0.5).abs() < 1e-6,
        "{f:?}"
    );
    // the quartic ridge: along u x at -2, -1, 0, 1, 2 and z -1000, 1600, -1800, 1600, -1000
    let z = [-1000.0, 1600.0, -1800.0, 1600.0, -1000.0];
    let mut points = Vec::new();
    for (i, &zi) in z.iter().enumerate() {
        for y in [-1.0, 1.0] {
            points.push([i as f64 - 2.0, y, zi]);
        }
    }
    let n = build(
        (4, 1),
        vec![-2.0, -2.0, -2.0, -2.0, -2.0, 2.0, 2.0, 2.0, 2.0, 2.0],
        vec![-1.0, -1.0, 1.0, 1.0],
        points,
        None,
    );
    let (f, _) = solve(&n, Point3::new(0.0, 0.0, 1.0), Some(Point2::new(0.0, 0.0)));
    assert!(
        (f.distance - 0.081_763_382_765_005_973).abs() < 1e-9,
        "{f:?}"
    );
    assert!(
        (f.at.x.abs() - 0.081_694_181_142_568_487).abs() < 1e-6,
        "{f:?}"
    );
    assert!(f.at.y.abs() < 1e-6, "{f:?}");
}

// ------------------------------------------------- the pin's #22991 and #24997 drops

/// The pin's helical band (#22991, `surface_point_solve/p2.rs` tests): a quadratic rail of
/// radius 10, 100 degrees and 0.5 / 3.6 of rise a control point, moved 0.125 along the axis
/// for the band's other edge. Its turns lie closer together than its control net's cells
/// are wide, so a solve seeded at the nearest net cell lands on the next turn; the pin
/// starts again from each other local minimum of the net's distance
/// (`SurfPtGlobalSolver::nearer_net_minimum`). The certified search has no seed to lose.
/// `along_v` puts the rail along `v` (the pin's first test), else along `u` (its transposed
/// one).
fn helical_band(along_v: bool) -> NurbsSurface<3> {
    let rail: Vec<[f64; 3]> = (0..36)
        .map(|i| {
            let a = f64::from(i) * 100f64.to_radians();
            let (sin, cos) = fmath::sin_cos(a);
            [10.0 * cos, 10.0 * sin, 0.5 * a / core::f64::consts::TAU]
        })
        .collect();
    let lift = |p: [f64; 3], w: f64| [p[0], p[1], p[2] + w];
    let rail_knots: Vec<f64> = [
        vec![0.0; 3],
        (1..34).map(f64::from).collect(),
        vec![34.0; 3],
    ]
    .concat();
    let across = vec![0.0, 0.0, 1.0, 1.0];
    if along_v {
        let points = [0.0, 0.125]
            .into_iter()
            .flat_map(|w| rail.iter().map(move |&p| lift(p, w)))
            .collect();
        build((1, 2), across, rail_knots, points, None)
    } else {
        let points = rail
            .iter()
            .flat_map(|&p| [0.0, 0.125].into_iter().map(move |w| lift(p, w)))
            .collect();
        build((2, 1), rail_knots, across, points, None)
    }
}

/// The pin's `a_point_on_a_helical_band_drops_onto_its_own_turn` and its transposed twin
/// (#22991): twenty points of the band's middle line over one 3.6 span of the rail each
/// invert onto themselves, on their own turn: the foot is the point, at its own `uv`.
#[test]
fn a_point_on_a_helical_band_drops_onto_its_own_turn() {
    for along_v in [true, false] {
        let n = helical_band(along_v);
        for i in 0..20 {
            let t = 15.0 + 3.6 * f64::from(i) / 19.0;
            let uv = if along_v {
                Point2::new(0.5, t)
            } else {
                Point2::new(t, 0.5)
            };
            let p = point(&n, uv);
            let (f, _) = solve(&n, p, None);
            assert!(f.distance < 1e-9, "along v {along_v}, t {t}: {f:?}");
            // the band's turns are 0.5 apart along the axis, its width 0.125: a foot on
            // another turn is that far from the point, so the place is the point's own
            assert!(
                (f.at - uv).length() < 1e-6,
                "along v {along_v}, t {t}: {f:?} not at {uv:?}"
            );
        }
    }
}

/// The outline of the pin's #24997 part: a closed clamped cubic of eight Bezier spans (its
/// seam at (30, 0)), extruded 25 along z (`surface_point_solve/p2.rs` tests).
fn closed_outline_extrusion() -> NurbsSurface<3> {
    let outline: [[f64; 2]; 25] = [
        [30.0, 0.0],
        [30.673825483413076, 5.32064353123241],
        [27.23978185386842, 11.828872446190253],
        [22.7, 15.1],
        [16.50571183334128, 19.563277609017522],
        [8.252855916670642, 18.0],
        [0.0, 18.0],
        [-8.252855916670642, 18.0],
        [-16.50571183334128, 19.563277609017522],
        [-22.7, 15.1],
        [-27.23978185386842, 11.828872446190253],
        [-30.673825483413076, 5.32064353123241],
        [-30.0, 0.0],
        [-29.330500117178946, -5.286487834579224],
        [-24.60570250002315, -9.400588676408523],
        [-19.7, -13.1],
        [-13.336278602242025, -17.898909636068662],
        [-6.668139301121012, -22.0],
        [0.0, -22.0],
        [6.668139301121012, -22.0],
        [13.336278602242025, -17.898909636068662],
        [19.7, -13.1],
        [24.60570250002315, -9.400588676408523],
        [29.330500117178946, -5.286487834579224],
        [30.0, 0.0],
    ];
    let inner: [f64; 7] = [
        1.0,
        2.3644462148286856,
        3.7288924296573707,
        4.72889242965737,
        5.72247296245332,
        7.011354564409313,
        8.300236166365305,
    ];
    let u: Vec<f64> = [
        vec![0.0; 4],
        inner.iter().flat_map(|&x| [x; 3]).collect(),
        vec![9.293816699161257; 4],
    ]
    .concat();
    let points = outline
        .iter()
        .flat_map(|p| [0.0, 25.0].into_iter().map(move |z| [p[0], p[1], z]))
        .collect();
    build((3, 1), u, vec![0.0, 0.0, 25.0, 25.0], points, None)
}

/// The pin's `a_drop_onto_a_face_keeps_its_foot_over_a_nearer_extension_past_the_seam`
/// (#24997): a point 0.74 inside the rim near the seam. The pin drops it over the face's
/// domain extended past its ends, where the outline carried on past its seam curves back
/// into the material 0.648 from the point, and keeps the face's own foot (u 9.075, 0.740 off)
/// only because its first answer lay on the face. The surface here is the net over its own
/// domain, which has no extension to lose the foot to: the global nearest is the face's
/// foot, inside the domain, at the pin's distance.
#[test]
fn a_point_near_a_closed_outline_seam_inverts_onto_the_face_not_past_it() {
    let n = closed_outline_extrusion();
    let q = Point3::new(28.34122083966302, -3.011142800628438, 12.0);
    let (f, _) = solve(&n, q, None);
    assert!((f.distance - 0.740_083_445).abs() < 1e-6, "{f:?}");
    assert!((f.at.x - 9.075).abs() < 1e-3, "{f:?}");
    assert!((f.at.y - 12.0).abs() < 1e-6, "{f:?}");
    check_foot(&n, q, &f, 30.0);
}

/// The bilinear `p(u, v) = (u, u v, 0)`, whose side `u = 0` is one point, the origin.
fn collapsed_bilinear() -> NurbsSurface<3> {
    let n = build(
        (1, 1),
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
        None,
    );
    assert_eq!(point(&n, Point2::new(1.0, 1.0)), Point3::new(1.0, 1.0, 0.0));
    assert_eq!(point(&n, Point2::new(1.0, 0.0)), Point3::new(1.0, 0.0, 0.0));
    n
}

/// The pin's `near_singularity_trimmed_domain_stays_inside_domain` (#25890), its first case:
/// a point at the collapsed side `u = 0`, with a face's domain `v` in `[0.7, 1]`, has its
/// foot at the side's one point, which the domain holds (every `v` there is the same point).
/// The foot is placed inside the domain, at the pole's distance.
#[test]
fn a_foot_at_a_collapsed_side_is_inside_a_domain_that_holds_the_side() {
    let n = collapsed_bilinear();
    let s = Surface::from(n.clone());
    let trimmed = Extent2d::from_bounds(0.0, 0.7, 1.0, 1.0).unwrap();
    let test = Point3::new(0.0, -1e-13, 0.0);
    let near = Point2::new(1e-9, 0.7001);
    let f = s
        .invert(
            test,
            Some(near),
            Some(&trimmed),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(f.is_inside(), "{f:?}");
    let f = f.into_foot();
    assert!(trimmed.contains_point(f.at, 0.0), "{f:?}");
    assert!(f.distance <= 1e-12, "{f:?}");
}

/// The same test's second case: where the nearest point lies outside the domain
/// (`(0.8, 0.56, 0)`, at `uv = (0.8, 0.7)`, against `[0, 0.5] x [0.5, 1]`) and no point of the
/// domain is as near, the foot is the nearest point, not moved into the domain, and is outside.
#[test]
fn a_nearest_point_outside_the_domain_is_not_moved_into_it() {
    let n = collapsed_bilinear();
    let s = Surface::from(n.clone());
    let trimmed = Extent2d::from_bounds(0.0, 0.5, 0.5, 1.0).unwrap();
    let test = Point3::new(0.8, 0.56, 0.0);
    let f = s
        .invert(
            test,
            Some(Point2::new(1e-9, 0.7001)),
            Some(&trimmed),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(!f.is_inside(), "{f:?}");
    let f = f.into_foot();
    assert!(f.distance <= 1e-12, "{f:?}");
    assert!(
        (f.at.x - 0.8).abs() <= 1e-9 && (f.at.y - 0.7).abs() <= 1e-9,
        "{f:?}"
    );
}
