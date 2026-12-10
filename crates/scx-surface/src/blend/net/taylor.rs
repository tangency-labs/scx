// Written for solidcorex. Apache-2.0.
//! A NURBS support's point over a ring of series, by the piece's Taylor form about a home
//! point ([`point`]). The series certificate needs it ([`super::surface_series`]).
//!
//! The basis-sum form (`NurbsSurface::point_over`) encloses each basis function apart, so
//! the enclosure widens by the points' size times the share of the span the run sweeps; de
//! Boor's triangle in difference form (research 80, `BL8n` decision 2) widens by the
//! points' differences instead, but over series each step divides by the knot interval
//! once more, and on knot intervals of 1e-5 among 0.1 that swamped the higher orders (row
//! PF2589). The Taylor form carries the piece's exact partials at the home point, enclosed,
//! and only the series' own powers.

use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::ser::{D1, Ser};

/// The point of `n`'s piece holding `home` at the series `(u, v)`, with its first partials,
/// by the piece's Taylor form about `home` ([`NurbsSurface::expansion`]): `Σ H^(a,b) / (a!
/// b!) du^a dv^b` in homogeneous coordinates about the piece's point `c` at `home`, `du = u -
/// home.x`, `dv = v - home.y`, each `H^(a,b)` the piece's exact partial at `home` enclosed.
/// The form is exact for the polynomial piece, and continues it past the piece (research 80,
/// `BL8n` decision 1).
///
/// Why not de Boor's triangle over the series (the route before row PF2589): a step `b + alpha (c - b)` on a knot interval of
/// length `w` takes `alpha`'s coefficients `u_k / w` and the difference `c - b` of two
/// enclosures that do not know they move together, so each order past the first carries
/// the points' widths over `w` once more. On a lofted wall whose sections' knots were put on
/// one vector (knot intervals of 1e-5 among intervals of 0.1) the feet's fourth coefficient
/// came out 1e9 to 1e12 times the true one (4th differences of solved stations), and the
/// rail's march, which sizes its steps by it, crept to its span cap (row PF2589,
/// SolidCraft's six-section loft's foot round). In the Taylor form the coefficients are the
/// piece's own partials, tight, and only the powers of `du`, `dv` (the feet's own series,
/// small about `home`) carry the run.
pub(super) fn point(n: &NurbsSurface<3>, home: Point2, u: Ser, v: Ser) -> Option<[D1<Ser>; 3]> {
    // the centre: any point serves (the form is exact about it); the piece's own at `home`
    // keeps the homogeneous coordinates small
    let c = n.point([home.x, home.y], [Approach::Above; 2]).ok()?;
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let su = ku.span(home.x, Approach::Above).ok()?;
    let sv = kv.span(home.y, Approach::Above).ok()?;
    let (p, q) = (ku.degree(), kv.degree());
    let at = [Ivl::from(home.x), Ivl::from(home.y)];
    // a point box holds the orders to `N` only: to the degree, every order there is
    let ex = n
        .expansion::<{ scx_nurbs::MAX_ORDER }>([su, sv], at, About::Point(c))
        .ok()?;
    let du = u - Ser::lift(home.x);
    let dv = v - Ser::lift(home.y);
    let powers = |d: Ser, deg: usize| {
        let mut out = Vec::with_capacity(deg + 1);
        let mut x = Ser::lift(1.0);
        for _ in 0..=deg {
            out.push(x);
            x = x * d;
        }
        out
    };
    let (pu, pv) = (powers(du, p), powers(dv, q));
    let fact = |k: usize| (1..=k).fold(Ivl::from(1.0), |f, i| f * Ivl::from(i as f64));
    // per homogeneous coordinate (x, y, z less c w; w): the value and its two partials
    let zero = Ser::lift(0.0);
    let mut h = [[zero; 3]; 4];
    let mut any_w = false;
    for a in 0..=p {
        for b in 0..=q {
            let (x, w) = ex.homogeneous(a, b)?;
            let k = fact(a) * fact(b);
            let coef: [Ivl; 4] = [x[0] / k, x[1] / k, x[2] / k, w / k];
            let mono = *pu.get(a)? * *pv.get(b)?;
            let mono_u = if a > 0 {
                Some(*pu.get(a - 1)? * *pv.get(b)? * Ser::lift(a as f64))
            } else {
                None
            };
            let mono_v = if b > 0 {
                Some(*pu.get(a)? * *pv.get(b - 1)? * Ser::lift(b as f64))
            } else {
                None
            };
            for (e, (slot, &ce)) in h.iter_mut().zip(&coef).enumerate() {
                if ce.lo == 0.0 && ce.hi == 0.0 {
                    continue;
                }
                if e == 3 {
                    any_w = true;
                }
                let ce = Ser::constant(ce);
                slot[0] = slot[0].plus(mono * ce);
                if let Some(m) = mono_u {
                    slot[1] = slot[1].plus(m * ce);
                }
                if let Some(m) = mono_v {
                    slot[2] = slot[2].plus(m * ce);
                }
            }
        }
    }
    let dual = |s: [Ser; 3]| D1 {
        f: s[0],
        u: s[1],
        v: s[2],
    };
    let [hx, hy, hz, hw] = h.map(dual);
    let lift = |x: f64| D1::<Ser>::lift(x);
    if !any_w {
        return None;
    }
    let back = |x: D1<Ser>, o: f64| {
        if n.is_rational() {
            x / hw + lift(o)
        } else {
            x + lift(o)
        }
    };
    Some([back(hx, c[0]), back(hy, c[1]), back(hz, c[2])])
}
