// Written for solidcorex. Apache-2.0.
//! The error forms against closed forms: a plane's exact offset bounds to its rounding, a fit
//! moved along the normal or across it bounds at least the move; the routing; and the
//! adversarial nets of condition (a) (88, PF2628), where every bound the forms give holds
//! against a dense interval sample of `|F - S|`, the fit is certified within the aim, and the
//! interval measure proves no point of it past the aim.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Def, Source, net_bound};
use super::*;
use crate::Surface;
use crate::approximate::{SurfaceAim, SurfaceFn, approximate_by_pieces};

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn clamped(p: usize) -> KnotVector {
    let mut k = vec![0.0; p + 1];
    k.extend(vec![1.0; p + 1]);
    KnotVector::new(p, k).unwrap()
}

/// The bilinear plane `z = 0` over `[0, 2] x [0, 3]`.
fn plane() -> NurbsSurface<3> {
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 3.0, 0.0],
    ];
    NurbsSurface::new(clamped(1), clamped(1), Net::new(2, 2, pts).unwrap(), None).unwrap()
}

/// The bicubic net of the plane `n` moved by `m(u, v)`, a bilinear map of the corners.
fn moved(n: &NurbsSurface<3>, m: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
    let k = |p| clamped(p);
    let mut pts = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (u, v) = (f64::from(i) / 3.0, f64::from(j) / 3.0);
            pts.push(m(n.point([u, v], [Approach::Above; 2]).unwrap()));
        }
    }
    NurbsSurface::new(k(3), k(3), Net::new(4, 4, pts).unwrap(), None).unwrap()
}

fn def(base: &Surface, d: f64) -> Def<'_> {
    Def {
        base,
        distance: d,
        place: &Affine::IDENTITY,
        flip: [false, false],
        poles: &[],
    }
}

fn proof(base: &Surface, d: f64, fit: &NurbsSurface<3>, uv: Extent2d) -> PieceProof {
    piece(&Source::new(def(base, d), uv).unwrap(), fit, uv)
}

/// The bound of the piece of `fit` over `uv`: the smaller of the whole piece's and its
/// quarters' (the pin's `patch_proof`).
fn piece(source: &Source<'_>, fit: &NurbsSurface<3>, uv: Extent2d) -> PieceProof {
    let forms = source.forms(fit, uv).unwrap();
    let whole = source.proof(&forms);
    let (bound, rounding) = source
        .quarters(&forms)
        .iter()
        .map(|q| source.proof(q))
        .fold((0.0, 0.0), |(b, r): (f64, f64), q| {
            (b.max(q.bound), r.max(q.rounding))
        });
    if bound < whole.bound {
        PieceProof {
            bound,
            rounding,
            ..whole
        }
    } else {
        whole
    }
}

#[test]
fn a_planes_exact_offset_bounds_to_its_rounding() {
    let base = Surface::Nurbs(Arc::new(plane()));
    let fit = moved(&plane(), |p| [p[0], p[1], p[2] + 0.5]);
    let p = proof(&base, 0.5, &fit, boxed(0.0, 0.0, 1.0, 1.0));
    assert!(p.bound >= 0.0 && p.bound < 1e-12, "{p:?}");
    assert!(p.rounding <= p.bound, "{p:?}");
}

#[test]
fn a_fit_off_the_offset_bounds_at_least_its_distance_and_little_more() {
    let base = Surface::Nurbs(Arc::new(plane()));
    let uv = boxed(0.0, 0.0, 1.0, 1.0);
    // Along the normal: |a - d| = 0.01 exactly.
    let fit = moved(&plane(), |p| [p[0], p[1], p[2] + 0.51]);
    let p = proof(&base, 0.5, &fit, uv);
    assert!(p.bound >= 0.01 && p.bound < 0.0103, "{p:?}");
    // Across it: |t| = 0.01, and |a - d| <= tau^2 / d.
    let fit = moved(&plane(), |p| [p[0] + 0.01, p[1], p[2] + 0.5]);
    let p = proof(&base, 0.5, &fit, uv);
    assert!(p.bound >= 0.01 && p.bound < 0.0103, "{p:?}");
    // The other side.
    let fit = moved(&plane(), |p| [p[0], p[1], p[2] - 0.5]);
    let p = proof(&base, -0.5, &fit, uv);
    assert!(p.bound < 1e-12, "{p:?}");
}

#[test]
fn a_fit_on_the_wrong_side_is_not_bounded() {
    let base = Surface::Nurbs(Arc::new(plane()));
    let fit = moved(&plane(), |p| [p[0], p[1], p[2] - 0.5]);
    let p = proof(&base, 0.5, &fit, boxed(0.0, 0.0, 1.0, 1.0));
    assert_eq!(p.bound, f64::INFINITY);
}

#[test]
fn the_forms_apply_to_a_net_unplaced_without_poles_inside_its_knots() {
    let base = Surface::Nurbs(Arc::new(plane()));
    let inside = boxed(0.0, 0.0, 1.0, 1.0);
    assert!(applies(&def(&base, 0.5), inside));
    assert!(!applies(&def(&base, 0.5), boxed(0.0, 0.0, 1.5, 1.0)));
    assert!(!applies(&def(&base, 0.0), inside));
    let moved = Affine::translation(scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0));
    let placed = Def {
        place: &moved,
        ..def(&base, 0.5)
    };
    assert!(!applies(&placed, inside));
    let flipped = Def {
        flip: [true, false],
        ..def(&base, 0.5)
    };
    assert!(applies(&flipped, boxed(-1.0, 0.0, 0.0, 1.0)));
    assert!(!applies(&flipped, inside));
}

/// A bicubic rational patch, a wave whose weights run from `lo` to `hi` (condition (a): large
/// and near-degenerate weights).
fn wavy(lo: f64, hi: f64) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (f64::from(i), f64::from(j));
            pts.push([x, y, 0.3 * (fmath::sin(x * 1.3) + fmath::cos(y * 0.7))]);
            // Each weight a different power between lo and hi.
            let t = f64::from((i * 5 + j * 3) % 7) / 6.0;
            ws.push(lo * fmath::powf(hi / lo, t));
        }
    }
    NurbsSurface::new(
        clamped(3),
        clamped(3),
        Net::new(4, 4, pts).unwrap(),
        Some(Net::new(4, 4, ws).unwrap()),
    )
    .unwrap()
}

/// The largest `|F - S|` over a dense grid of the box, as an interval sample: `F` the
/// offset's enclosure at the point, `S` the fit's, the distance's upper end.
fn sampled(source: &Source<'_>, fit: &NurbsSurface<3>, uv: Extent2d, n: u32) -> f64 {
    let mut worst = 0.0_f64;
    for i in 0..=n {
        for j in 0..=n {
            let u = uv.x_min() + (uv.x_max() - uv.x_min()) * f64::from(i) / f64::from(n);
            let v = uv.y_min() + (uv.y_max() - uv.y_min()) * f64::from(j) / f64::from(n);
            let (iu, iv) = (Ivl::from(u), Ivl::from(v));
            let f = source.eval(iu, iv);
            let s = fit.point_over([iu, iv], [Approach::Above; 2]);
            let d2 = f
                .iter()
                .zip(s)
                .fold(Ivl::from(0.0), |a, (&x, y)| a + (x - y) * (x - y));
            worst = worst.max(d2.sqrt().hi);
        }
    }
    worst
}

/// The partials read from the hodograph are the piece's Bernstein derivatives over its width
/// (`d/ds = (b - a) d/du`), along `u` and `v`, for the coordinates and the weight.
#[test]
fn the_partials_are_the_pieces_derivatives() {
    let n = wavy(0.5, 3.0);
    let uv = boxed(0.2, 0.3, 0.5, 0.9);
    let (p, w) = forms_of(&n, uv).unwrap();
    let h = homogeneous(&n, uv).unwrap();
    let w = w.unwrap();
    let close = |a: &Bounded, b: &Bounded, scale: f64| {
        let (a, b) = (a.f.coefficients(), b.f.coefficients());
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b) {
            assert!((x - scale * y).abs() <= 1e-12 * (1.0 + x.abs()), "{x} {y}");
        }
    };
    for (got, by, scale) in [(&h.du, true, 0.3), (&h.dv, false, 0.6)] {
        let d = |b: &Bounded| if by { b.deriv_u() } else { b.deriv_v() };
        close(&d(&p.x), &got.0.x, scale);
        close(&d(&p.y), &got.0.y, scale);
        close(&d(&p.z), &got.0.z, scale);
        close(&d(&w), got.1.as_ref().unwrap(), scale);
    }
}

/// Condition (a) of the review: on adversarial nets every bound the forms prove holds
/// against a dense interval sample, piece by piece and over the fit, and the interval
/// measure agrees: it proves no point past the aim, and on unit weights proves the fit
/// within it.
#[test]
fn the_forms_bound_holds_on_heavy_and_near_degenerate_weights() {
    // (weights lo..hi, distance, aim, whether the interval measure decides the fit)
    for (lo, hi, d, aim, decides) in [
        (1.0, 1.0, 0.2, 1e-3, true),
        (1.0, 1.0, -0.2, 1e-4, true),
        (1.0, 4.0, 0.2, 1e-3, false),
        (1.0, 1e3, 0.2, 1e-3, false),
        (1e-3, 1.0, -0.2, 1e-3, false),
        (1e-2, 1e2, 0.15, 1e-4, false),
    ] {
        let base = Surface::Nurbs(Arc::new(wavy(lo, hi)));
        let over = boxed(0.0, 0.0, 1.0, 1.0);
        let source = Source::new(def(&base, d), over).unwrap();
        let mut budget = Budget::new(200_000_000);
        let fit = approximate_by_pieces(
            &source,
            &SurfaceAim {
                within: aim,
                degrees: (3, 3),
            },
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(fit.bound.is_certified(), "{lo} {hi}: {:?}", fit.bound);
        assert!(
            fit.bound.value() <= aim,
            "{lo} {hi}: {:?} {:?} {}",
            fit.bound,
            fit.ended,
            fit.fits
        );
        let net = &fit.surface;
        // Every piece of the fit: its proof against the sample over it.
        let line = |axis| {
            let mut k: Vec<f64> = net.knots(axis).to_vec();
            k.dedup();
            k
        };
        let (ku, kv) = (line(ParamAxis::U), line(ParamAxis::V));
        for wu in ku.windows(2) {
            for wv in kv.windows(2) {
                let uv = boxed(wu[0], wv[0], wu[1], wv[1]);
                let p = piece(&source, net, uv);
                let seen = sampled(&source, net, uv, 12);
                assert!(
                    seen <= p.bound,
                    "{lo} {hi} {uv:?}: sampled {seen} past {p:?}"
                );
            }
        }
        let proved = net_bound(&source, net, aim, &mut budget, &Stop::new()).unwrap();
        // The interval measure never proves a point past the aim; on the milder weights it
        // proves the fit within it too. On the heavy ones its enclosures stay wide within its
        // piece cap (the base's weight runs a thousandfold over one patch).
        assert!(!proved.past, "{lo} {hi}: {}", proved.bound);
        if decides {
            assert!(proved.bound <= aim, "{lo} {hi}: {}", proved.bound);
        }
    }
}

/// A piece the forms bound past a sampled distance: the forms are an upper bound, so a fit
/// far off the offset bounds past its sample.
#[test]
fn a_far_fit_bounds_past_its_sample() {
    let base = Surface::Nurbs(Arc::new(wavy(1e-2, 1e2)));
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let source = Source::new(def(&base, 0.2), over).unwrap();
    let fit = moved(&plane(), |p| [0.5 * p[0], p[1] / 3.0, 0.5]);
    for uv in [over, boxed(0.25, 0.5, 0.5, 0.75)] {
        let p = piece(&source, &fit, uv);
        let seen = sampled(&source, &fit, uv, 16);
        assert!(seen <= p.bound, "{uv:?}: sampled {seen} past {p:?}");
    }
}
