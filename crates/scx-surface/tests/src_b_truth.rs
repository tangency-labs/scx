// Written for solidcorex. Apache-2.0.
//! What the pin's `surface/surface` tests assert about geometry, against closed forms
//! (TP-src-b, 81 §53). The pin's drop, curve-lift, local-line and geometric-property tests
//! check `evaluate_geometric`, `lift_second_derivative`, `local_line_intersect` and the
//! drop-from-a-guess solver; here:
//! - a straight uv line on a cylinder has the chain-rule jet to order 3, as its closed form;
//! - the normal curvature of a torus, swept over every tangent direction, is Euler's formula
//!   in its two principal curvatures, whose directions are orthogonal (the pairing the pin
//!   reads off `principle_curvature_vector1/2`);
//! - an analytic kind's nearest point does not depend on the guess, a NURBS patch's foot is
//!   never farther than its guess's own point and leaves the point perpendicular to the
//!   patch, and the point on a sphere's axis takes the pole at the domain's start;
//! - a line through a bilinear patch (planar and twisted) hits where the closed form says,
//!   at the closed form's uv.
//!
//! No pin output is used: every expected value is a closed form of the surface.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;

use scx_base::hash::Rng;
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    CurveOnSurface, CurveSurfaceHit, Cylinder, Inversion, Sphere, Surface, Torus, intersect_curve,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Budget, &Stop) -> T) -> T {
    f(&mut Budget::unlimited(), &Stop::new())
}

/// A straight uv line `(u0 + a t, v0 + b t)` on a surface: the chain rule's terms are
/// the binomial ones, `d1 = a S_u + b S_v`, `d2 = a^2 S_uu + 2ab S_uv + b^2 S_vv`,
/// `d3 = a^3 S_uuu + 3 a^2 b S_uuv + 3 a b^2 S_uvv + b^3 S_vvv`, from the surface's own
/// partials. Taken on a cylinder, a sphere and a torus (partials already checked against the
/// exact NURBS in `truth.rs`), at parameters inside one arc piece.
#[test]
fn a_straight_uv_line_on_a_surface_has_the_binomial_chain_rule_jet() {
    let mut rng = Rng::new(0x52b1);
    let side = [Approach::Above; 2];
    let surfaces = [
        Surface::from(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap()),
        Surface::from(Sphere::new(Frame::WORLD, mm(3.0), Sense::Reversed).unwrap()),
        Surface::from(Torus::new(Frame::WORLD, mm(5.0), mm(1.5), Sense::Forward).unwrap()),
    ];
    for s in &surfaces {
        for _ in 0..20 {
            // interior of the first quarter arc of each parameter, a short run
            let (u0, v0) = (0.1 + 0.3 * rng.next_f64(), 0.1 + 0.3 * rng.next_f64());
            let (a, b) = (0.2 * rng.next_f64() - 0.1, 0.2 * rng.next_f64() - 0.1);
            let line = Line2::through(Point2::new(u0, v0), Point2::new(u0 + a, v0 + b)).unwrap();
            let c = CurveOnSurface::new(Curve2::from(line), s.clone());
            let t = 0.5;
            let uv = Point2::new(u0 + a * t, v0 + b * t);
            let j = c.jet::<3>(t, Approach::Above);
            let sj = s.jet::<3>(uv, side);
            let p = |i, k| sj.get(i, k).unwrap();
            let w = [
                p(1, 0) * a + p(0, 1) * b,
                p(2, 0) * (a * a) + p(1, 1) * (2.0 * a * b) + p(0, 2) * (b * b),
                p(3, 0) * (a * a * a)
                    + p(2, 1) * (3.0 * a * a * b)
                    + p(1, 2) * (3.0 * a * b * b)
                    + p(0, 3) * (b * b * b),
            ];
            assert!((j.point - s.point(uv)).length() < 1e-13);
            for (k, want) in w.iter().enumerate() {
                let scale = 1.0 + want.length();
                assert!(
                    (j.d[k] - *want).length() < 1e-11 * scale,
                    "d{}: {:?} vs {want:?}",
                    k + 1,
                    j.d[k]
                );
            }
        }
    }
}

/// On a torus `(R, r)` at the tube angle `v` the principal curvatures about the outward
/// normal are `-1/r` along the tube and `-cos v / (R + r cos v)` along the ring (the sign
/// is the normal's: both bend away from it on the outside). Over every tangent direction
/// `theta` from the ring direction the normal curvature is Euler's
/// `k_ring cos^2 + k_tube sin^2`, so its extremes are at the ring and tube directions, which are
/// orthogonal, and `largest` is the larger magnitude.
#[test]
fn a_torus_normal_curvature_is_eulers_formula_in_its_two_orthogonal_principal_directions() {
    let (big, small) = (5.0, 1.5);
    let s = Surface::from(Torus::new(Frame::WORLD, mm(big), mm(small), Sense::Forward).unwrap());
    let side = [Approach::Above; 2];
    for (u, v) in [(0.3, 0.2), (1.9, 1.0), (4.0, 2.3), (5.5, 4.1), (0.8, 5.9)] {
        let uv = Point2::new(u, v);
        // The surface's own frame: the u-partial is the ring direction, the v-partial the tube's.
        let j = s.jet::<1>(uv, side);
        let (su, sv) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
        let ring = su * (1.0 / su.length());
        let tube = sv * (1.0 / sv.length());
        assert!(ring.dot(tube).abs() < 1e-12, "the partials are orthogonal");
        let n = s.normal(uv, side).unwrap().as_vec();
        let k_ring = s.normal_curvature(uv, side, ring).unwrap().along;
        let k_tube = s.normal_curvature(uv, side, tube).unwrap().along;
        // The tube curvature is the circle of radius r about the normal: magnitude 1/r.
        assert!((k_tube.abs() - 1.0 / small).abs() < 1e-11, "{k_tube}");
        // The ring curvature is the normal's horizontal part over the ring's radius:
        // the ring through the point has radius rho = |p_xy|, and its curvature vector
        // points to the axis, so its normal part is -n_xy . (unit toward the axis) / rho.
        let p = s.point(uv);
        let rho = p.x.hypot(p.y);
        let to_axis = Vec3::new(-p.x / rho, -p.y / rho, 0.0);
        let want_ring = n.dot(to_axis) / rho;
        // the normal curvature is positive where the surface bends toward the normal
        // (the pin's and the kind's sign): the curve bends toward `to_axis`, so
        // k = (curve curvature vector) . n of the surface curve in that direction.
        assert!(
            (k_ring.abs() - want_ring.abs()).abs() < 1e-11,
            "{k_ring} vs {want_ring}"
        );
        // Euler over the sweep: every direction's curvature is the mix of the two, so none
        // is beyond the principal pair and the sweep reaches them at the ring and tube directions.
        let (kmax, kmin) = (k_ring.max(k_tube), k_ring.min(k_tube));
        let mut seen = (f64::MAX, f64::MIN);
        for i in 0..72 {
            let th = TAU * f64::from(i) / 72.0;
            let d = ring * th.cos() + tube * th.sin();
            let k = s.normal_curvature(uv, side, d).unwrap().along;
            let euler = k_ring * th.cos().powi(2) + k_tube * th.sin().powi(2);
            assert!((k - euler).abs() < 1e-11, "theta {th}: {k} vs {euler}");
            assert!(kmin - 1e-11 <= k && k <= kmax + 1e-11);
            seen = (seen.0.min(k), seen.1.max(k));
        }
        assert!((seen.0 - kmin).abs() < 1e-11 && (seen.1 - kmax).abs() < 1e-11);
        let largest = s.normal_curvature(uv, side, ring).unwrap().largest;
        assert!((largest - k_ring.abs().max(k_tube.abs())).abs() < 1e-11);
    }
}

fn patch(points: [[f64; 3]; 4]) -> (Surface, Extent2d) {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    // the net's index is `2 u + v`: `points` are given as the corners (u, v) = (0,0) (1,0) (0,1) (1,1)
    let [a, b, c, d] = points;
    let n = NurbsSurface::new(k(), k(), Net::new(2, 2, vec![a, c, b, d]).unwrap(), None).unwrap();
    (
        Surface::from(n),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

fn vertical(x: f64, y: f64) -> Curve {
    Curve::Line(Line::new(Point3::new(x, y, -10.0), Vec3::Z).unwrap())
}

fn hits(c: &Curve, s: &(Surface, Extent2d)) -> Vec<CurveSurfaceHit> {
    let res = Resolution::new(mm(1e-9)).unwrap();
    let ce = Extent1d::new(-100.0, 100.0).unwrap();
    run(|b, st| intersect_curve(c, &ce, &s.0, &s.1, res, b, st)).unwrap()
}

/// A bilinear patch `S(u, v) = (1-v)((1-u) A + u B) + v((1-u) C + u D)` and a vertical line
/// through `(x, y)`. For the planar patch `(0,0,0) (2,0,0) (0,3,0) (2,3,0)` the line through
/// `(1, 1.5)` meets it at `z = 0`, `(u, v) = (0.5, 0.5)`; tilted (z = 0.4 x - 0.25 y) the
/// height is that plane's; twisted (`z = u v`, a hyperbolic paraboloid) the hit is at the
/// height `u v` of the line's `(x, y) = (u, v)`.
#[test]
fn a_vertical_line_meets_a_bilinear_patch_at_its_closed_form_height_and_uv() {
    let one = |h: &[CurveSurfaceHit]| match h {
        [CurveSurfaceHit::Point { t, uv, point, .. }] => (*t, *uv, *point),
        _ => panic!("one crossing wanted, got {h:?}"),
    };
    let flat = patch([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
        [2.0, 3.0, 0.0],
    ]);
    let (t, uv, p) = one(&hits(&vertical(1.0, 1.5), &flat));
    assert!((t - 10.0).abs() < 1e-9 && p.z.abs() < 1e-9, "{t} {p:?}");
    assert!(
        (uv.x - 0.5).abs() < 1e-9 && (uv.y - 0.5).abs() < 1e-9,
        "{uv:?}"
    );

    let plane = |x: f64, y: f64| 0.4 * x - 0.25 * y;
    let tilt = patch([
        [0.0, 0.0, plane(0.0, 0.0)],
        [2.0, 0.0, plane(2.0, 0.0)],
        [0.0, 3.0, plane(0.0, 3.0)],
        [2.0, 3.0, plane(2.0, 3.0)],
    ]);
    for (x, y) in [(0.3, 0.2), (1.7, 2.6), (1.0, 1.5)] {
        let (t, uv, p) = one(&hits(&vertical(x, y), &tilt));
        assert!((t - (10.0 + plane(x, y))).abs() < 1e-9, "{t}");
        assert!((p.z - plane(x, y)).abs() < 1e-9);
        assert!(
            (uv.x - x / 2.0).abs() < 1e-9 && (uv.y - y / 3.0).abs() < 1e-9,
            "{uv:?}"
        );
    }

    let twist = patch([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    ]);
    for (x, y) in [(0.25, 0.75), (0.9, 0.9), (0.5, 0.5)] {
        let (t, uv, p) = one(&hits(&vertical(x, y), &twist));
        assert!(
            (p.z - x * y).abs() < 1e-9 && (t - (10.0 + x * y)).abs() < 1e-9,
            "{p:?}"
        );
        assert!((uv.x - x).abs() < 1e-9 && (uv.y - y).abs() < 1e-9, "{uv:?}");
    }
    // outside the patch's footprint: nothing
    assert!(hits(&vertical(2.5, 1.0), &flat).is_empty());
}

fn free_guess() -> Option<Point2> {
    None
}

/// The nearest point of an analytic kind is the kind's: a guess changes only the work, never
/// the foot (the pin re-solves from a guess and compares distances; here there is no solve).
#[test]
fn an_analytic_foot_does_not_depend_on_the_guess() {
    let mut rng = Rng::new(0x52b2);
    let kinds = [
        Surface::from(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap()),
        Surface::from(Sphere::new(Frame::WORLD, mm(2.0), Sense::Reversed).unwrap()),
        Surface::from(Torus::new(Frame::WORLD, mm(5.0), mm(1.5), Sense::Forward).unwrap()),
    ];
    for s in &kinds {
        for _ in 0..30 {
            let p = Point3::new(
                12.0 * rng.next_f64() - 6.0,
                12.0 * rng.next_f64() - 6.0,
                8.0 * rng.next_f64() - 4.0,
            );
            let plain = run(|b, st| s.invert(p, free_guess(), None, b, st)).unwrap();
            for _ in 0..4 {
                let g = Point2::new(rng.next_f64() * 6.0, rng.next_f64() * 6.0);
                let with = run(|b, st| s.invert(p, Some(g), None, b, st)).unwrap();
                assert_eq!(plain, with, "{p:?} from {g:?}");
            }
        }
    }
}

/// A NURBS patch's foot of a point, from a guess: never farther than the guess's own point
/// (the pin's `a result at its guess is not farther than it`), and where it lies inside the
/// patch the vector from the foot to the query is perpendicular to both partials.
#[test]
fn a_nurbs_foot_is_never_farther_than_its_guess_and_is_perpendicular() {
    let (s, dom) = patch([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.5],
        [0.0, 3.0, 0.2],
        [2.0, 3.0, 1.0],
    ]);
    let mut rng = Rng::new(0x52b3);
    for _ in 0..40 {
        let p = Point3::new(
            2.0 * rng.next_f64(),
            3.0 * rng.next_f64(),
            2.0 * rng.next_f64() - 0.5,
        );
        let g = Point2::new(rng.next_f64(), rng.next_f64());
        let inv = run(|b, st| s.invert(p, Some(g), Some(&dom), b, st)).unwrap();
        let foot = *inv.foot();
        // on a gentle patch and a near query the nearest point is unique: a guess changes
        // only where the search starts, not what it finds
        let free = *run(|b, st| s.invert(p, None, Some(&dom), b, st))
            .unwrap()
            .foot();
        assert!(
            (free.distance - foot.distance).abs() < 1e-7,
            "{} against {}",
            free.distance,
            foot.distance
        );
        let guess_gap = (s.point(g) - p).length();
        assert!(
            foot.distance <= guess_gap + 1e-12,
            "{} vs {guess_gap}",
            foot.distance
        );
        assert!((s.point(foot.at) - foot.point).length() < 1e-12);
        if let Inversion::Inside(f) = inv {
            let j = s.jet::<1>(f.at, [Approach::Above; 2]);
            let r = p - f.point;
            if f.at.x > 1e-6 && f.at.x < 1.0 - 1e-6 && f.at.y > 1e-6 && f.at.y < 1.0 - 1e-6 {
                for d in [j.get(1, 0).unwrap(), j.get(0, 1).unwrap()] {
                    assert!(r.dot(d).abs() < 1e-8 * (1.0 + r.length()), "{r:?} . {d:?}");
                }
            }
        }
    }
}

/// A query on a sphere's axis is nearest to the pole whatever `u`; the foot reports the
/// pole at the domain's start in `u`, for a domain starting at 0 and one starting elsewhere.
#[test]
fn a_query_on_a_spheres_axis_takes_the_pole_at_the_domains_start() {
    let s = Surface::from(Sphere::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let p = Point3::new(0.0, 0.0, 7.0);
    for u0 in [0.0, 0.31, -0.4] {
        let dom = Extent2d::from_bounds(u0, -0.2, u0 + 1.0, 0.2).unwrap();
        let inv = run(|b, st| s.invert(p, None, Some(&dom), b, st)).unwrap();
        let f = inv.foot();
        assert!(
            (f.point - Point3::new(0.0, 0.0, 2.0)).length() < 1e-12,
            "{f:?}"
        );
        assert!((f.distance - 5.0).abs() < 1e-12);
        assert!(
            (f.at.x - u0).abs() < 1e-12,
            "u {} at a domain from {u0}",
            f.at.x
        );
    }
}
