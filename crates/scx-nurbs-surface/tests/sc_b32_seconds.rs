// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's `bspline_surface_second_derivatives_match_finite_differences`
//! and `nurbs_surface_second_derivatives_match_finite_differences`
//! (`crates/kernel-solidcore/src/surface_second_derivative_tests.rs` at 3ca17ff6e4, #763),
//! restated on [`NurbsSurface::jet`]: a surface's second partials `S_uu` and `S_vv`, for
//! degrees 2 to 5 each way and for a rational surface, against second differences of its own
//! points, central inside and one-sided at the ends.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};

type P = [f64; 3];

/// A degree-`p` x degree-`q` surface's knots and its net of `p + 3` x `q + 3` points with
/// interior knots each way, bent in z (row `i` along u).
fn net(p: usize, q: usize) -> (KnotVector, KnotVector, Vec<P>, usize, usize) {
    let knots = |d: usize, n: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend((1..n - d).map(|i| i as f64 / (n - d) as f64));
        k.extend(vec![1.0; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let (nu, nv) = (p + 3, q + 3);
    let mut pts = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let (x, y) = (i as f64 * 2.0, j as f64 * 1.5);
            pts.push([x + 0.3 * y, y, 0.4 * x * x - 0.2 * y * y + 0.1 * x * y]);
        }
    }
    (knots(p, nu), knots(q, nv), pts, nu, nv)
}

fn side(t: f64) -> Approach {
    if t < 1.0 {
        Approach::Above
    } else {
        Approach::Below
    }
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> P {
    s.point([u, v], [side(u), side(v)]).unwrap()
}

fn comb(terms: &[(f64, P)], over: f64) -> P {
    let mut r = [0.0; 3];
    for (c, p) in terms {
        for k in 0..3 {
            r[k] += c * p[k];
        }
    }
    r.map(|x| x / over)
}

/// The second difference of `f` at `t` along its parameter line.
fn second(f: impl Fn(f64) -> P, t: f64) -> P {
    let h = 1e-4;
    let hh = h * h;
    if t < 2.0 * h {
        comb(
            &[
                (2.0, f(t)),
                (-5.0, f(t + h)),
                (4.0, f(t + 2.0 * h)),
                (-1.0, f(t + 3.0 * h)),
            ],
            hh,
        )
    } else if t > 1.0 - 2.0 * h {
        comb(
            &[
                (2.0, f(t)),
                (-5.0, f(t - h)),
                (4.0, f(t - 2.0 * h)),
                (-1.0, f(t - 3.0 * h)),
            ],
            hh,
        )
    } else {
        comb(&[(1.0, f(t - h)), (-2.0, f(t)), (1.0, f(t + h))], hh)
    }
}

fn dist(a: P, b: P) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn len(a: P) -> f64 {
    dist(a, [0.0; 3])
}

fn check(s: &NurbsSurface<3>, uvs: &[(f64, f64)], what: &str) {
    for &(u, v) in uvs {
        let uu = second(|t| at(s, t, v), u);
        let vv = second(|t| at(s, u, t), v);
        let jet = s.jet::<2>([u, v], [side(u), side(v)]).unwrap();
        let (suu, svv) = (jet.get(2, 0).unwrap(), jet.get(0, 2).unwrap());
        let scale = len(uu).max(len(vv)).max(1.0);
        assert!(
            dist(suu, uu) < 1e-4 * scale,
            "{what}: S_uu at ({u}, {v}): {suu:?} vs {uu:?}"
        );
        assert!(
            dist(svv, vv) < 1e-4 * scale,
            "{what}: S_vv at ({u}, {v}): {svv:?} vs {vv:?}"
        );
    }
}

#[test]
fn bspline_surface_second_derivatives_match_finite_differences() {
    for p in 2..=5 {
        for q in 2..=5 {
            let (u, v, pts, nu, nv) = net(p, q);
            let s = NurbsSurface::new(u, v, Net::new(nu, nv, pts).unwrap(), None).unwrap();
            check(
                &s,
                &[
                    (0.0, 0.0),
                    (0.37, 0.0),
                    (0.5, 0.61),
                    (1.0, 0.2),
                    (0.13, 1.0),
                ],
                &format!("degree ({p}, {q})"),
            );
        }
    }
}

/// A rational surface's second partials come from its homogeneous B-spline's by the quotient
/// rule: they are right too.
#[test]
fn nurbs_surface_second_derivatives_match_finite_differences() {
    let (u, v, pts, nu, nv) = net(3, 3);
    let mut weighted = Vec::new();
    let mut weights = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let w = 1.0 + 0.3 * ((i + 2 * j) % 3) as f64;
            let p = pts[i * nv + j];
            weighted.push(p.map(|x| x * w));
            weights.push(w);
        }
    }
    let s = NurbsSurface::from_homogeneous(
        u,
        v,
        Net::new(nu, nv, weighted).unwrap(),
        Net::new(nu, nv, weights).unwrap(),
    )
    .unwrap();
    check(
        &s,
        &[(0.0, 0.0), (0.37, 0.0), (0.5, 0.61), (1.0, 0.2)],
        "rational",
    );
}
