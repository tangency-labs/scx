// Written for solidcorex. Apache-2.0.
//! Radial order across a NURBS face's `C^0` knot line (weld-review-5 F1): the faces of a
//! block edge bumped so they truly cross along it (as in `radial_order.rs`), one of them
//! reparameterised along the edge with a knot of full multiplicity, the same point set (the
//! bodies of `src/radial/kinked.rs`). The face's normal jumps in length at the knot, and the
//! centred form, which holds `S` only where it is continuous, must not decide the pieces
//! across it: no such body is called kept, and each swap found is bracketed about a true
//! crossing, a root of `K |g(s)| = 1`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Findings, Scope, Undecided, check};
use scx_num::budget::Stop;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::{Kind, generate};

#[path = "../src/radial/kinked.rs"]
mod kinked;

use kinked::Cfg;

fn found(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, Scope::Import).unwrap()
}

/// The roots of `K |g(s)| = 1` on `(0, A)`, `g(s) = s^2 (1 - s)^2 (s - A)`, by bisection
/// about `g`'s extreme there.
fn roots(k: f64, a: f64) -> [f64; 2] {
    let f = |s: f64| k * (s * s * (1.0 - s) * (1.0 - s) * (s - a)).abs() - 1.0;
    let peak = (1..1000)
        .map(|i| i as f64 * a / 1000.0)
        .fold(0.0, |b: f64, s| if f(s) > f(b) { s } else { b });
    assert!(f(peak) > 0.0, "K {k} A {a}: no crossing");
    let solve = |mut lo: f64, mut hi: f64| {
        let up = f(hi) > f(lo);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if (f(m) > 0.0) == up { hi = m } else { lo = m }
        }
        0.5 * (lo + hi)
    };
    [solve(1e-9, peak), solve(a - 1e-9, peak)]
}

/// The edge's parameter `t` as the fraction of the way along the (straight) edge.
fn fraction(body: &Brep, edge: EdgeId, t: f64) -> f64 {
    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape() else {
        panic!("a curve edge");
    };
    let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
    let d: Vec3 = p1 - p0;
    (curve.point(t) - p0).dot(d) / d.length_squared()
}

/// Two edges of a block, five bumps, the break at five places along the edge and joined at
/// three: every body is found or left undecided, never kept, and a swap found holds a root.
/// (weld-review-5's scan ran 1260 such bodies on the branch it reviewed: 0 kept, but 23
/// decided across the knot by the centred form.)
#[test]
fn a_swap_across_a_c0_knot_line_is_never_kept() {
    let b = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }) && e.fins().len() == 2)
        .map(scx_brep::Edge::id)
        .take(2)
        .collect();
    let mut wrong = Vec::new();
    let mut runs = 0;
    for &edge in &edges {
        for (k, a) in [
            (110.0, 0.6),
            (90.0, 0.6),
            (150.0, 0.6),
            (110.0, 0.55),
            (130.0, 0.65),
        ] {
            let r = roots(k, a);
            for tau in [0.1, 0.3, 0.45, 0.55, 0.7] {
                for beta in [0.02, 0.5, 0.98] {
                    let s = kinked::swapped(
                        &b,
                        edge,
                        Cfg {
                            k,
                            a,
                            kink: Some((tau, beta)),
                        },
                    );
                    let f = found(&s);
                    runs += 1;
                    let tag = format!("edge {edge:?} K {k} A {a} tau {tau} beta {beta}");
                    let list: Vec<&Finding> = f
                        .list
                        .iter()
                        .filter(|x| matches!(x, Finding::RadialOrder { edge: e, .. } if *e == edge))
                        .collect();
                    let open = f
                        .undecided
                        .iter()
                        .any(|x| matches!(x, Undecided::RadialOrder { edge: e, .. } if *e == edge));
                    match list.first() {
                        Some(Finding::RadialOrder { at, .. }) => {
                            let (lo, hi) = (fraction(&s, edge, at.lo), fraction(&s, edge, at.hi));
                            let (lo, hi) = (lo.min(hi), lo.max(hi));
                            if !r.iter().any(|&x| lo - 1e-9 <= x && x <= hi + 1e-9) {
                                wrong.push(format!("{tag}: [{lo}, {hi}] holds neither of {r:?}"));
                            }
                        }
                        Some(other) => wrong.push(format!("{tag}: {other:?}")),
                        None if open => {}
                        None => wrong.push(format!("{tag}: kept")),
                    }
                }
            }
        }
    }
    assert_eq!(runs, 150);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
