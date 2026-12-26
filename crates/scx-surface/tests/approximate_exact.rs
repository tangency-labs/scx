// Written for solidcorex. Apache-2.0.
//! A surface that is already a polynomial of the aim's degrees is its own approximation
//! (TP-surface-c, research 81 §21; 83 §5): the fit interpolates it at the Greville points, so
//! every sample matches the closed form to rounding and the bound is certified within the aim
//! (a bilinear one in one cell, the bound near zero; a bicubic one needs the certificate's
//! interval enclosure to tighten, which takes several fits). This is the pin's "a bilinear patch elevated to bicubic is
//! reproduced" read as a truth, for a bilinear and a bicubic source.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::trig::Trig;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    ApproximateError, Ended, SurfaceAim, SurfaceFn, SurfaceFnF64, approximate, approximate_sampled,
};

/// `(u, v, z(u, v))` over `[0, 1]^2` with `z` a polynomial of degree at most 3 in each.
struct Poly(fn(f64, f64) -> f64, fn(f64, f64) -> [f64; 4]);

fn bilinear(u: f64, v: f64) -> f64 {
    0.3 * u * v + 0.2 * u - 0.1 * v + 0.05
}

fn bicubic(u: f64, v: f64) -> f64 {
    0.5 * u * u * u * v * v * v - 0.7 * u * u * v + 0.2 * v * v * v + 0.1 * u
}

impl SurfaceFn<3> for Poly {
    fn domain(&self) -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }
    fn breaks(&self, _: ParamAxis) -> &[f64] {
        &[]
    }
    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let c = |x: f64| T::lift(x);
        let z = if self.1(0.0, 0.0)[0] == 0.0 {
            c(0.3) * u * v + c(0.2) * u - c(0.1) * v + c(0.05)
        } else {
            c(0.5) * u * u * u * v * v * v - c(0.7) * u * u * v + c(0.2) * v * v * v + c(0.1) * u
        };
        [u, v, z]
    }
}

fn check(f: &Poly, one_cell: bool) {
    let aim = SurfaceAim {
        within: 1e-6,
        degrees: (3, 3),
    };
    let a = approximate(f, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(a.ended, Ended::Within);
    assert!(a.bound.is_certified());
    assert!(a.bound.value() <= 1e-6, "{:?}", a.bound);
    if one_cell {
        assert_eq!(a.fits, 1, "no second pass");
        assert_eq!(a.cells.len(), 1, "one cell");
        assert!(a.bound.value() < 1e-10, "{:?}", a.bound);
    }
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let side = |x: f64| {
                if x >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                }
            };
            let s = a.surface.point([u, v], [side(u), side(v)]).unwrap();
            assert!(
                (s[0] - u).abs() < 1e-13 && (s[1] - v).abs() < 1e-13,
                "({u}, {v})"
            );
            assert!(
                (s[2] - f.0(u, v)).abs() < 1e-12,
                "z at ({u}, {v}): {} against {}",
                s[2],
                f.0(u, v)
            );
        }
    }
}

/// The marker on the second field picks the formula (its first entry is 0 for the bilinear).
#[test]
fn a_bilinear_patch_is_reproduced_by_one_bicubic_cell() {
    check(&Poly(bilinear, |_, _| [0.0; 4]), true);
}

#[test]
fn a_bicubic_patch_is_reproduced_within_the_aim_and_certified() {
    check(&Poly(bicubic, |_, _| [1.0; 4]), false);
}

/// A sheet with a step at `u = 0.3`, which it does not state.
struct Step;

impl SurfaceFnF64<3> for Step {
    fn domain(&self) -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }
    fn eval(&self, u: f64, v: f64) -> [f64; 3] {
        [u, v, if u > 0.3 { 1.0 } else { 0.0 }]
    }
}

/// Row `PF1992`: no fit follows a step, so the halving runs in on it until its breaks are a few
/// roundings apart. The search ends there by name, not as a defect: refused where the knots' averages
/// fall together (degree 2), or with its last fit and what it is off by where a span has no middle
/// before that.
#[test]
fn a_search_that_runs_in_on_a_step_ends_by_name() {
    for degree in [2, 3, 5] {
        let aim = SurfaceAim {
            within: 1e-6,
            degrees: (degree, degree),
        };
        let e = approximate_sampled(&Step, &aim, &mut Budget::unlimited(), &Stop::new());
        let named = match &e {
            Err(e) => *e == ApproximateError::RunsIn,
            Ok(a) => degree > 2 && a.ended == Ended::NoRoom && a.bound.value() > 0.1,
        };
        assert!(named, "degree {degree}: {e:?}");
    }
}
