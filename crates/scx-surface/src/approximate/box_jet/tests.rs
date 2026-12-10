// Written for solidcorex. Apache-2.0.
//! Every partial of a [`BoxJet`] over a box holds the closed form's at points of the box,
//! each operation in turn; the pure partials are the univariate jet's.

use super::*;
use scx_num::fmath;
use scx_num::jet::Jet2;

/// `f`'s partials over `[u0, u1] x [v0, v1]` hold `truth(u, v)[k]` (the partials in
/// [`SurfaceJet::from_fn`]'s order) at a grid of points inside the box.
fn holds(
    f: impl Fn(BoxJet, BoxJet) -> BoxJet,
    truth: impl Fn(f64, f64) -> [f64; 10],
    [u0, u1, v0, v1]: [f64; 4],
) {
    let j = f(
        BoxJet::variable(Ivl::new(u0, u1), 0),
        BoxJet::variable(Ivl::new(v0, v1), 1),
    );
    let p = BoxJet::partials::<1, 3>(&[j]);
    // strictly inside, so a difference's error never meets an enclosure tight at an edge
    for a in 1..8 {
        for b in 1..8 {
            let u = u0 + (u1 - u0) * f64::from(a) / 8.0;
            let v = v0 + (v1 - v0) * f64::from(b) / 8.0;
            let want = truth(u, v);
            let mut k = 0;
            for i in 0..=3 {
                for jj in 0..=3 - i {
                    let got = p.get(i, jj).expect("order 3")[0];
                    let w = want[k];
                    assert!(
                        got.lo <= w && w <= got.hi,
                        "({i}, {jj}) at ({u}, {v}): {w} not in {got:?}"
                    );
                    k += 1;
                }
            }
        }
    }
}

#[test]
fn products_quotients_and_functions_hold_the_closed_forms() {
    let boxed = [0.3, 0.45, -0.6, -0.4];
    // u^2 v: partials (0,0) u^2 v, (0,1) u^2, (0,2) 0, (0,3) 0, (1,0) 2uv, (1,1) 2u, (1,2) 0,
    // (2,0) 2v, (2,1) 2, (3,0) 0 (from_fn's order: i ascending, then j).
    holds(
        |u, v| u * u * v,
        |u, v| {
            [
                u * u * v,
                u * u,
                0.0,
                0.0,
                2.0 * u * v,
                2.0 * u,
                0.0,
                2.0 * v,
                2.0,
                0.0,
            ]
        },
        boxed,
    );
    // sin(u v).
    holds(
        |u, v| (u * v).sin_cos().0,
        |u, v| {
            let (s, c) = fmath::sin_cos(u * v);
            let w = u * v;
            [
                s,
                u * c,
                -u * u * s,
                -u * u * u * c,
                v * c,
                c - w * s,
                -2.0 * u * s - u * w * c,
                -v * v * s,
                -2.0 * v * s - v * w * c,
                -v * v * v * c,
            ]
        },
        boxed,
    );
    // 1 / (1 + u^2 + v^2) through the quotient, against differences of the closed form.
    let g = |u: f64, v: f64| 1.0 / (1.0 + u * u + v * v);
    holds(
        |u, v| BoxJet::lift(1.0) / (BoxJet::lift(1.0) + u.sqr() + v.sqr()),
        |u, v| differences(g, u, v),
        boxed,
    );
    // sqrt(2 + u v), cosh(u - v) and atan2(v, u).
    let r = |u: f64, v: f64| (2.0 + u * v).sqrt();
    holds(
        |u, v| (BoxJet::lift(2.0) + u * v).sqrt(),
        |u, v| differences(r, u, v),
        boxed,
    );
    // 1 / sqrt(2 + u v) by its own series, and no wider than the quotient of the root.
    let rr = |u: f64, v: f64| 1.0 / (2.0 + u * v).sqrt();
    holds(
        |u, v| (BoxJet::lift(2.0) + u * v).recip_sqrt(),
        |u, v| differences(rr, u, v),
        boxed,
    );
    let (bu, bv) = (
        BoxJet::<4>::variable(Ivl::new(boxed[0], boxed[1]), 0),
        BoxJet::<4>::variable(Ivl::new(boxed[2], boxed[3]), 1),
    );
    let x = BoxJet::lift(2.0) + bu * bv;
    let (series, quotient) = (x.recip_sqrt(), BoxJet::lift(1.0) / x.sqrt());
    for (sr, qr) in series.c.iter().zip(&quotient.c) {
        for (s, q) in sr.iter().zip(qr) {
            assert!(s.hi - s.lo <= q.hi - q.lo, "{s:?} against {q:?}");
        }
    }
    let ch = |u: f64, v: f64| fmath::sinh_cosh(u - v).1;
    holds(
        |u, v| (u - v).sinh_cosh().1,
        |u, v| differences(ch, u, v),
        boxed,
    );
    let t = |u: f64, v: f64| fmath::atan2(v, u);
    holds(
        |u, v| BoxJet::atan2(v, u),
        |u, v| differences(t, u, v),
        boxed,
    );
}

/// The ten partials of `g` by central differences, step `1e-3`: each off by `O(1e-6)`, so
/// the checks above run on boxes whose enclosures are wider than that.
fn differences(g: impl Fn(f64, f64) -> f64, u: f64, v: f64) -> [f64; 10] {
    let h = 1e-3;
    let d = |i: usize, j: usize| -> f64 {
        // the (i, j) mixed central difference
        let w = |k: usize, n: usize| -> f64 {
            // the binomial weights of the n-th central difference at offset k
            let b = (1..=k).fold(1.0, |acc, m| acc * (n + 1 - m) as f64 / m as f64);
            if k.is_multiple_of(2) { b } else { -b }
        };
        let mut s = 0.0;
        for a in 0..=i {
            for b in 0..=j {
                let du = (i as f64 / 2.0 - a as f64) * h;
                let dv = (j as f64 / 2.0 - b as f64) * h;
                s += w(a, i) * w(b, j) * g(u + du, v + dv);
            }
        }
        s / (0..i + j).fold(1.0, |p, _| p * h)
    };
    let mut out = [0.0; 10];
    let mut k = 0;
    for i in 0..=3 {
        for j in 0..=3 - i {
            out[k] = d(i, j);
            k += 1;
        }
    }
    out
}

#[test]
fn the_pure_partials_are_the_univariate_jet() {
    let (u, v) = (Ivl::new(0.2, 0.3), Ivl::new(1.0, 1.25));
    let f = |u: BoxJet, v: BoxJet| (u * v).sin_cos().1 + u.sqr() / v;
    let j = BoxJet::partials::<1, 3>(&[f(BoxJet::variable(u, 0), BoxJet::variable(v, 1))]);
    let g = |u: Jet2, v: Jet2| (u * v).sin_cos().1 + u.sqr() / v;
    let a = g(Jet2::variable(u), Jet2::lift_ivl(v));
    let width = |x: Ivl| x.hi - x.lo;
    for (got, jet) in [(j.get(1, 0), a.d1), (j.get(2, 0), a.d2)] {
        let got = got.expect("order 3")[0];
        assert!(
            width(got) <= 1.01 * width(jet) + 1e-15,
            "{got:?} against {jet:?}"
        );
    }
}

/// The product visits only the terms inside its factors' reaches, and is bit for bit the
/// Cauchy product over every pair (exact zeros skipped): jets in `u` alone, in `v` alone,
/// constants, zeros and full jets, each against each.
#[test]
fn the_product_by_reach_is_every_pair_s() {
    fn every_pair<const W: usize>(x: BoxJet<W>, y: BoxJet<W>) -> BoxJet<W> {
        let mut c = [[zero(); W]; W];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, out) in row.iter_mut().enumerate().take(W - i) {
                let mut s: Option<Ivl> = None;
                for a in 0..=i {
                    for b in 0..=j {
                        let (p, q) = (x.at(a, b), y.at(i - a, j - b));
                        if is_zero(p) || is_zero(q) {
                            continue;
                        }
                        let t = p * q;
                        s = Some(s.map_or(t, |s| s + t));
                    }
                }
                *out = s.unwrap_or_else(zero);
            }
        }
        BoxJet { c }
    }
    let (u, v) = (
        BoxJet::<4>::variable(Ivl::new(0.2, 0.3), 0),
        BoxJet::<4>::variable(Ivl::new(1.0, 1.25), 1),
    );
    let jets = [
        u,
        v,
        BoxJet::lift(-2.5),
        BoxJet::lift(0.0),
        BoxJet::constant(Ivl::new(-0.5, 0.75)),
        u.sin_cos().0,
        u.sqrt() / (u + BoxJet::lift(1.0)),
        (v * v).sin_cos().1,
        (u * v).sin_cos().1 + u.sqr() / v,
        <BoxJet as Trig>::atan2(v, u),
        BoxJet::undefined(),
    ];
    for x in jets {
        for y in jets {
            let (got, want) = (x * y, every_pair(x, y));
            for (gr, wr) in got.c.iter().zip(&want.c) {
                for (g, w) in gr.iter().zip(wr) {
                    assert_eq!(
                        (g.lo.to_bits(), g.hi.to_bits()),
                        (w.lo.to_bits(), w.hi.to_bits()),
                        "{x:?} * {y:?}"
                    );
                }
            }
        }
    }
}
