// Written for solidcorex. Apache-2.0.
//! Truth for pairs along one sweep: the rulings where a profile meets a circle or a line,
//! in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, FRAC_PI_8, TAU};

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::Net;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Cylinder, Plane, Surface};

use super::super::section::Order;
use super::super::{Contact, Intersection, IntersectionCurve};
use super::{cylinder, plane, revolution};

const TOL: f64 = 1e-5;
const RES: f64 = 1e-5;

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
    Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
}

/// The profile `points` (on `[0, 1]`, one Bezier span, weighted by `weights`) swept along
/// `z` over `[0, 5]` by a cubic in `u` (four rows): the sweep along `u`, the profile along
/// `v`.
fn swept(points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsSurface<3> {
    let q = points.len();
    let mut net = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        let z = 5.0 * f64::from(i) / 3.0;
        for (j, p) in points.iter().enumerate() {
            net.push([p[0], p[1], p[2] + z]);
            ws.push(weights.map_or(1.0, |w| w[j]));
        }
    }
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut vk = vec![0.0; q];
    vk.extend(vec![1.0; q]);
    let v = KnotVector::new(q - 1, vk).unwrap();
    let weights = weights.map(|_| Net::new(4, q, ws).unwrap());
    NurbsSurface::new(u, v, Net::new(4, q, net).unwrap(), weights).unwrap()
}

/// The cylinder of radius `r` about the `z` axis, and its extent over heights `[-10, 10]`.
fn unit_cylinder(r: f64) -> (Surface, Cylinder, Extent2d) {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    (Surface::Cylinder(c), c, rect(0.0, -10.0, TAU * r, 10.0))
}

fn curves(x: Intersection) -> Vec<IntersectionCurve> {
    match x {
        Intersection::Pieces { curves, points } => {
            assert!(points.is_empty(), "{points:?}");
            curves
        }
        other => panic!("{other:?}"),
    }
}

/// The ruling's point at height 0 (`x`, `y`) and its span's length.
fn ruling(c: &IntersectionCurve) -> ([f64; 2], f64) {
    let Curve::Line(l) = &c.curve else {
        panic!("{:?}", c.curve)
    };
    let o = l.origin();
    let d = l.direction();
    let t = -o.z / d.z;
    let p = o + d * t;
    ([p.x, p.y], c.span.max() - c.span.min())
}

/// A straight profile across the unit circle at `y = 1/2`: two rulings where it crosses,
/// at `x = +- sqrt(3)/2`, the whole sweep long.
#[test]
fn a_profile_across_a_cylinder_meets_it_along_two_rulings() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    let mut got: Vec<_> = curves(x)
        .iter()
        .map(|c| {
            assert_eq!(c.contact, Contact::Transversal);
            ruling(c)
        })
        .collect();
    got.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    let h = 3.0_f64.sqrt() / 2.0;
    assert_eq!(got.len(), 2);
    for (([x, y], len), want) in got.into_iter().zip([-h, h]) {
        assert!(
            (x - want).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
            "{x} {y}"
        );
        assert!((len - 5.0).abs() < 1e-12, "{len}");
    }
}

/// The profile `y = 1` touches the unit circle at `(0, 1)`: one tangent ruling there,
/// within the band the tolerance allows (`x^2 / 2 <= tol`).
#[test]
fn a_profile_touching_a_cylinder_meets_it_along_one_tangent_ruling() {
    let n = swept(
        &[
            [-2.0, 1.0, 0.0],
            [-2.0 / 3.0, 1.0, 0.0],
            [2.0 / 3.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1);
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Tangent);
    let ([x, y], _) = ruling(one);
    assert!(
        x.abs() <= (2.0 * TOL).sqrt() && (y - 1.0).abs() <= TOL,
        "{x} {y}"
    );
}

/// The #18166 shape: a quarter of the circle of radius 1/2 about `(0, 3/2)` ends where it
/// touches the unit circle, at `(0, 1)`. The pair meets along that end ruling only, once.
#[test]
fn a_profile_ending_where_it_touches_a_cylinder_meets_it_along_its_end_ruling() {
    let n = swept(
        &[[0.5, 1.5, 0.0], [0.5, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(&[1.0, FRAC_1_SQRT_2, 1.0]),
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1, "{got:?}");
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Tangent);
    let ([x, y], len) = ruling(one);
    assert!(x.abs() <= 1e-12 && (y - 1.0).abs() <= 1e-12, "{x} {y}");
    assert!((len - 5.0).abs() < 1e-12, "{len}");
}

/// A profile apart from the cylinder by more than the tolerance: empty.
#[test]
fn a_profile_clear_of_a_cylinder_misses_it() {
    let n = swept(
        &[
            [-2.0, 1.1, 0.0],
            [-2.0 / 3.0, 1.1, 0.0],
            [2.0 / 3.0, 1.1, 0.0],
            [2.0, 1.1, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    assert_eq!(x, Intersection::Empty);
}

/// A plane `x = 0.3` along the sweep crosses the straight profile along one ruling.
#[test]
fn a_plane_along_the_sweep_meets_the_profile_along_a_ruling() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let p = Plane::new(Frame::new(Point3::new(0.3, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let x = plane(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        &p,
        &pe,
        TOL,
        RES,
        Order::PlaneSecond,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1);
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Transversal);
    let ([x, y], _) = ruling(one);
    assert!(
        (x - 0.3).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
        "{x} {y}"
    );
}

/// Rows that are not translates of the first (the last row turned): no extrusion, the pair
/// falls through.
#[test]
fn a_net_whose_rows_are_not_translates_falls_through() {
    let mut n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let mut pts = n.points().points().to_vec();
    if let Some(p) = pts.last_mut() {
        p[1] += 1e-3;
    }
    n = NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        Net::new(4, 4, pts).unwrap(),
        None,
    )
    .unwrap();
    let (s, c, ce) = unit_cylinder(1.0);
    assert!(cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).is_none());
}

/// A quarter turn about `z` (one rational quadratic piece in the turn) of the outer half of
/// the circle of radius `rho` centred `big` from the axis (two quarter arcs): a ring torus's
/// patch as a NURBS net, the turn along `u`, or along `v` when `swap`.
fn torus_patch(big: f64, rho: f64, swap: bool) -> NurbsSurface<3> {
    let h = FRAC_1_SQRT_2;
    let meridian = [
        ([big, -rho], 1.0),
        ([big + rho, -rho], h),
        ([big + rho, 0.0], 1.0),
        ([big + rho, rho], h),
        ([big, rho], 1.0),
    ];
    let turn = [([1.0, 0.0], 1.0), ([1.0, 1.0], h), ([0.0, 1.0], 1.0)];
    let (mut net, mut ws) = (Vec::new(), Vec::new());
    let cell = |i: usize, j: usize| {
        let (([x, z], wm), ([c, s], wt)) = (meridian[j], turn[i]);
        ([x * c, x * s, z], wm * wt)
    };
    let (rows, cols) = if swap { (5, 3) } else { (3, 5) };
    for r in 0..rows {
        for k in 0..cols {
            let (p, w) = if swap { cell(k, r) } else { cell(r, k) };
            net.push(p);
            ws.push(w);
        }
    }
    let t = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let m = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let (u, v) = if swap { (m, t) } else { (t, m) };
    NurbsSurface::new(
        u,
        v,
        Net::new(rows, cols, net).unwrap(),
        Some(Net::new(rows, cols, ws).unwrap()),
    )
    .unwrap()
}

/// Each circle's radius, height, least and greatest angle (in `(-pi, pi]`, the arcs here
/// within one half turn) and turn.
fn parallels(cs: &[IntersectionCurve]) -> Vec<(f64, f64, [f64; 2], f64)> {
    let mut out: Vec<_> = cs
        .iter()
        .map(|c| {
            let Curve::Circle(k) = &c.curve else {
                panic!("{:?}", c.curve)
            };
            let (t0, t1) = (c.span.min(), c.span.max());
            let p = c.curve.point(t0);
            let q = c.curve.point(0.5 * (t0 + t1));
            assert!((q.z - p.z).abs() < 1e-12);
            let e = c.curve.point(t1);
            let (a, b) = (fmath::atan2(p.y, p.x), fmath::atan2(e.y, e.x));
            (k.radius().mm(), p.z, [a.min(b), a.max(b)], t1 - t0)
        })
        .collect();
    out.sort_by(|a, b| a.1.total_cmp(&b.1));
    out
}

/// The torus patch (tube 3 about a centre circle of radius 10) against the coaxial
/// cylinder of radius 11 meets it in two parallels at heights `+- 2 sqrt 2`
/// (`10 + 3 cos phi = 11`), each the patch's quarter turn, crossing; against the cylinder of
/// radius 13 it touches along its equator; either way round, the net turning along `u` or
/// `v`, and each crossing runs along `n_a x n_b` (row PF2241).
#[test]
fn a_revolution_net_meets_a_coaxial_cylinder_in_its_parallels() {
    let z = 2.0 * 2.0_f64.sqrt();
    for swap in [false, true] {
        let n = torus_patch(10.0, 3.0, swap);
        let ns = Surface::Nurbs(std::sync::Arc::new(n.clone()));
        let ne = rect(0.0, 0.0, 1.0, 1.0);
        for first in [true, false] {
            let (s, c, ce) = unit_cylinder(11.0);
            let x = revolution((&ns, &n), &ne, (&s, &c), &ce, TOL, RES, first).unwrap();
            let cs = curves(x);
            let got = parallels(&cs);
            assert_eq!(got.len(), 2, "{got:?}");
            for ((r, h, [a, b], turn), want) in got.into_iter().zip([-z, z]) {
                assert!(
                    (r - 11.0).abs() < 1e-12 && (h - want).abs() < 1e-9,
                    "{r} {h}"
                );
                assert!(a.abs() < 1e-9 && (b - FRAC_PI_2).abs() < 1e-9, "{a} {b}");
                assert!((turn - FRAC_PI_2).abs() < 1e-9, "{turn}");
            }
            // The net's normal is the torus's outward normal times one sign, read at the
            // patch's middle.
            let mid = n.point([0.5, 0.5], [Approach::Above; 2]).unwrap();
            let mid = Point3::new(mid[0], mid[1], mid[2]);
            let outward = |p: Point3| {
                let k = Vec3::new(p.x, p.y, 0.0).normalized().unwrap();
                p.to_vec() - Vec3::from(k) * 10.0
            };
            let at = scx_num::vector2d::Point2::new(0.5, 0.5);
            let sign = Vec3::from(ns.normal(at, [Approach::Above; 2]).unwrap())
                .dot(outward(mid))
                .signum();
            for k in &cs {
                assert_eq!(k.contact, Contact::Transversal);
                let t = 0.5 * (k.span.min() + k.span.max());
                let p = k.curve.point(t);
                let d = k.curve.point(t + 1e-6) - k.curve.point(t - 1e-6);
                let nn = outward(p) * sign;
                let nc = Vec3::new(p.x, p.y, 0.0);
                let along = if first { nn.cross(nc) } else { nc.cross(nn) };
                assert!(along.dot(d) > 0.0, "swap {swap} first {first}");
            }
            let (s, c, ce) = unit_cylinder(13.0);
            let x = revolution((&ns, &n), &ne, (&s, &c), &ce, TOL, RES, first).unwrap();
            let cs = curves(x);
            let got = parallels(&cs);
            assert_eq!(got.len(), 1, "{got:?}");
            let (r, h, [a, b], turn) = got[0];
            assert!(a.abs() < 1e-9 && (b - FRAC_PI_2).abs() < 1e-9, "{a} {b}");
            assert!((r - 13.0).abs() < 1e-12 && h.abs() < 1e-9 && (turn - FRAC_PI_2).abs() < 1e-9);
            assert_eq!(cs[0].contact, Contact::Tangent);
        }
    }
}

/// The patch's extent over half its turn (`u` in `[0, 1/2]`, an eighth of a turn: the
/// quarter arc's middle weight is symmetric) and a cylinder extent over the angles
/// `[pi/8, 3 pi/8]` (STEP's angles) keep the arcs over `[pi/8, pi/4]`; a cylinder whose axis stands off the
/// net's falls through (row PF2241).
#[test]
fn a_revolution_nets_parallels_are_cut_to_both_extents() {
    let n = torus_patch(10.0, 3.0, false);
    let ns = Surface::Nurbs(std::sync::Arc::new(n.clone()));
    let ne = rect(0.0, 0.0, 0.5, 1.0);
    let (s, c, _) = unit_cylinder(11.0);
    let lo = c.from_step(scx_num::vector2d::Point2::new(FRAC_PI_8, -10.0));
    let hi = c.from_step(scx_num::vector2d::Point2::new(3.0 * FRAC_PI_8, 10.0));
    let ce = rect(lo.x, lo.y, hi.x, hi.y);
    let x = revolution((&ns, &n), &ne, (&s, &c), &ce, TOL, RES, true).unwrap();
    let got = parallels(&curves(x));
    assert_eq!(got.len(), 2, "{got:?}");
    for (_, _, [a, b], turn) in got {
        assert!(
            (a - FRAC_PI_8).abs() < 1e-9 && (b - FRAC_PI_4).abs() < 1e-9,
            "{a} {b}"
        );
        assert!((turn - FRAC_PI_8).abs() < 1e-9, "{turn}");
    }
    let f = Frame::new(Point3::new(1e-3, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(11.0), Sense::Forward).unwrap();
    let s = Surface::Cylinder(c);
    let ce = rect(0.0, -10.0, TAU * 11.0, 10.0);
    assert!(
        revolution(
            (&ns, &n),
            &rect(0.0, 0.0, 1.0, 1.0),
            (&s, &c),
            &ce,
            TOL,
            RES,
            true
        )
        .is_none()
    );
}
