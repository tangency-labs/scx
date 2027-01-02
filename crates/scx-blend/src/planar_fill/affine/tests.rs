// Written for solidcorex. Apache-2.0.
//! The affine curvature determinants against the direct ones of the moved net (the pin's
//! `affine_fundamentals` test on a rational patch with random shares).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::Bernstein2;
use scx_base::Rng;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;

use super::AffinePatch;
use crate::planar_fill::certify::fundamentals;
use crate::planar_fill::{HomNet, Work};

/// A rational patch of degrees (3, 4) near the plane `z = 0`, weights in `[0.5, 1.5]`, with
/// three unknowns' shares.
fn patch(rng: &mut Rng) -> AffinePatch {
    let (p, q) = (3, 4);
    let mut pts = Vec::new();
    for i in 0..=p {
        for j in 0..=q {
            let w = 0.5 + rng.next_f64();
            let (x, y) = (
                i as f64 + 0.2 * rng.next_f64(),
                j as f64 + 0.2 * rng.next_f64(),
            );
            let z = 0.3 * (x * x + y * y) + 0.1 * rng.next_f64();
            pts.push([x * w, y * w, z * w, w]);
        }
    }
    let shares = (0..3)
        .map(|k| {
            let c = (0..(p + 1) * (q + 1))
                .map(|_| rng.next_f64() - 0.5)
                .collect();
            (2 * k, Bernstein2::new(p, q, c).unwrap())
        })
        .collect();
    AffinePatch {
        base: HomNet { p, q, pts },
        shares,
    }
}

#[test]
fn affine_determinants_are_the_moved_nets() {
    let mut rng = Rng::new(14460);
    let e = Vec3::new(0.3, -0.2, 1.0);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let work = &mut Work { budget, stop };
    for _ in 0..4 {
        let a = patch(&mut rng);
        let f = a.fundamentals(e, work).unwrap();
        let y: Vec<f64> = (0..6).map(|_| rng.next_f64() - 0.5).collect();
        let direct = fundamentals(&a.net(&y, e).unwrap(), e).unwrap();
        for s in 0..=4 {
            for t in 0..=4 {
                let (u, v) = (f64::from(s) / 4.0, f64::from(t) / 4.0);
                for k in 0..3 {
                    let mut affine = f.at_zero[k].eval(u, v);
                    for ((unknown, _), share) in a.shares.iter().zip(&f.per_unknown[k]) {
                        affine += y[*unknown] * share.eval(u, v);
                    }
                    let truth = direct[k].f.eval(u, v);
                    let scale = 1.0 + direct[k].f.max_abs_coefficient();
                    assert!(
                        (affine - truth).abs() <= 1.0e-12 * scale,
                        "{k} {affine} {truth}"
                    );
                }
                // o does not move
                let (o, truth) = (f.o.eval(u, v), direct[3].f.eval(u, v));
                assert!(
                    (o - truth).abs() <= 1.0e-12 * (1.0 + truth.abs()),
                    "{o} {truth}"
                );
            }
        }
    }
}

#[test]
fn the_unknowns_at_zero_leave_the_base() {
    let mut rng = Rng::new(7);
    let a = patch(&mut rng);
    assert_eq!(a.net(&[0.0; 6], Vec3::new(0.0, 0.0, 1.0)).unwrap(), a.base);
    assert!(a.net(&[0.0; 2], Vec3::new(0.0, 0.0, 1.0)).is_err());
}
