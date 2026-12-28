// Written for solidcorex. Apache-2.0.
//! A NURBS support's point over a ring of series, by the piece's Taylor form about a home
//! point ([`Piece::point`]). The series certificate needs it ([`super::foot_series`]).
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

use super::super::corrected::Off;
use super::ser::{D1, Ser};
use crate::patch::OnCopy;

/// One Taylor expansion per support and station. All orders of the
/// implicit solve share this knot span, its side, copy and correction.
pub(super) struct Piece<'a> {
    surface: &'a NurbsSurface<3>,
    copy: OnCopy,
    home: Point2,
    centre: [f64; 3],
    terms: Vec<[Ivl; 4]>,
}

impl<'a> Piece<'a> {
    /// The point of `n`'s piece holding `home` (its knot spans taken from `sides` where `home`
    /// lies on a knot line, as [`crate::patch::Patch::at_from`] takes them) at the series `(u, v)`, with its first partials,
    /// by the piece's Taylor form about `home` ([`NurbsSurface::expansion`]): `Σ H^(a,b) / (a!
    /// b!) du^a dv^b` in homogeneous coordinates about the piece's point `c` at `home`, `du = u -
    /// home.x`, `dv = v - home.y`, each `H^(a,b)` the piece's exact partial at `home` enclosed.
    /// The form is exact for the polynomial piece, and continues it past the piece (research 80,
    /// `BL8n` decision 1). With `off`, the partials are widened to hold those of the corrected wall
    /// beside the piece too (row PF6407).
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
    pub(super) fn new(
        n: &'a NurbsSurface<3>,
        home: Point2,
        sides: [Approach; 2],
        off: Option<&Off>,
    ) -> Option<Self> {
        // the centre: any point serves (the form is exact about it); the piece's own at `home`
        // keeps the homogeneous coordinates small
        let c = n.point([home.x, home.y], sides).ok()?;
        let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
        // on the net's own copy, where the piece's formula is (row PF7502)
        let piece = OnCopy::of(n, home, sides)?;
        let home = piece.home(n, home);
        let (p, q) = (ku.degree(), kv.degree());
        let at = [Ivl::from(home.x), Ivl::from(home.y)];
        // a point box holds the orders to `N` only: to the degree, every order there is
        let ex = n
            .formula()
            .expansion::<{ scx_nurbs::MAX_ORDER }>(piece.spans, at, About::Point(c))
            .ok()?;
        let fact = |k: usize| (1..=k).fold(Ivl::from(1.0), |f, i| f * Ivl::from(i as f64));
        let mut terms = Vec::with_capacity((p + 1) * (q + 1));
        for a in 0..=p {
            for b in 0..=q {
                let (mut x, w) = ex.homogeneous(a, b)?;
                if let Some(off) = off {
                    for (x, e) in x.iter_mut().zip(off.homogeneous(a, b)) {
                        *x = *x + e;
                    }
                }
                let k = fact(a) * fact(b);
                terms.push([x[0], x[1], x[2], w].map(|z| z / k));
            }
        }
        Some(Self {
            surface: n,
            copy: piece,
            home,
            centre: c,
            terms,
        })
    }

    pub(super) fn point(&self, u: Ser, v: Ser) -> Option<[D1<Ser>; 3]> {
        let (n, piece, home, c) = (self.surface, self.copy, self.home, self.centre);
        let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        let (mut u, mut v) = (u, v);
        let [u0, v0] = piece.own(n, [u.value(), v.value()]);
        let ([cu, ..], [cv, ..]) = (&mut u.c, &mut v.c);
        (*cu, *cv) = (u0, v0);
        let du = u - Ser::lift(home.x);
        let dv = v - Ser::lift(home.y);
        let mut terms = self.terms.iter();
        // per homogeneous coordinate (x, y, z less c w; w): the value and its two partials
        let zero = Ser::lift(0.0);
        let mut h = [[zero; 3]; 4];
        // The polynomial case never divides by w, so only accumulate the three coordinates.
        let mut any_w = !n.is_rational();
        let coords = if n.is_rational() { 4 } else { 3 };
        monomials(du, dv, p, q, |_, _, mono, mono_u, mono_v| {
            let coeff = terms.next()?;
            for (e, (slot, &ce)) in h.iter_mut().take(coords).zip(coeff).enumerate() {
                if ce.lo == 0.0 && ce.hi == 0.0 {
                    continue;
                }
                any_w |= e == 3;
                slot[0] = slot[0].plus(mono.scaled(ce));
                if let Some(m) = mono_u {
                    slot[1] = slot[1].plus(m.scaled(ce));
                }
                if let Some(m) = mono_v {
                    slot[2] = slot[2].plus(m.scaled(ce));
                }
            }
            Some(())
        })?;
        if !any_w {
            return None;
        }
        let dual = |s: [Ser; 3]| D1 {
            f: s[0],
            u: s[1],
            v: s[2],
        };
        let [hx, hy, hz, hw] = h.map(dual);
        let lift = |x: f64| D1::<Ser>::lift(x);
        let back = |x: D1<Ser>, o: f64| {
            if n.is_rational() {
                x / hw + lift(o)
            } else {
                x + lift(o)
            }
        };
        Some([back(hx, c[0]), back(hy, c[1]), back(hz, c[2])])
    }
}

/// Visit du^a dv^b and its two partials in summation order. Before column b is
/// overwritten it holds du^(a-1) dv^b, and the previous column in this row gave
/// du^a dv^(b-1). Reuse those products *before* scaling, so the interval operations
/// and their rounding are identical to evaluating both partials separately.
fn monomials(
    du: Ser,
    dv: Ser,
    p: usize,
    q: usize,
    mut visit: impl FnMut(usize, usize, Ser, Option<Ser>, Option<Ser>) -> Option<()>,
) -> Option<()> {
    let one = Ser::lift(1.0);
    let mut row = Vec::with_capacity(q + 1);
    let mut v = one;
    for b in 0..=q {
        if b > 0 {
            v = v * dv;
        }
        row.push((v, None));
    }
    let mut u = one;
    for a in 0..=p {
        if a > 0 {
            u = u * du;
        }
        let mut left = None;
        for (b, (power, above)) in row.iter_mut().enumerate() {
            let mono = u * *power;
            let mono_u = above
                .replace(mono)
                .map(|m: Ser| m.scaled(Ivl::from(a as f64)));
            let mono_v = left
                .replace(mono)
                .map(|m: Ser| m.scaled(Ivl::from(b as f64)));
            visit(a, b, mono, mono_u, mono_v)?;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::super::ser::K;
    use super::*;

    /// Compare each monomial and both partials independently, including the first
    /// row and column, unequal degrees and different orders held by the two feet.
    #[test]
    fn neighbouring_products_match_direct_partials() {
        let series = |d: f64| {
            Ser::of(core::array::from_fn(|i| {
                let x = d * (i as f64 - 2.0);
                Ivl::new(x - 0.125, x + 0.25)
            }))
        };
        let pow = |x: Ser, k| (0..k).fold(Ser::lift(1.0), |p, _| p * x);
        let bits = |s: Ser| (s.order(), s.c.map(|x| [x.lo.to_bits(), x.hi.to_bits()]));
        for (nu, nv) in (1..=K).map(|k| (k, K + 1 - k)).chain([(K, K)]) {
            let u = series(-0.5).to_order(nu);
            let v = series(0.25).to_order(nv);
            for (p, q) in [(1, 3), (3, 1), (4, 5)] {
                let mut next = 0;
                let done = monomials(u, v, p, q, |a, b, m, mu, mv| {
                    assert_eq!((a, b), (next / (q + 1), next % (q + 1)));
                    next += 1;
                    let at = |i, j| pow(u, i) * pow(v, j);
                    assert_eq!(bits(m), bits(at(a, b)));
                    assert_eq!(
                        mu.map(bits),
                        (a > 0).then(|| bits(at(a - 1, b) * Ser::lift(a as f64)))
                    );
                    assert_eq!(
                        mv.map(bits),
                        (b > 0).then(|| bits(at(a, b - 1) * Ser::lift(b as f64)))
                    );
                    Some(())
                });
                assert_eq!(done, Some(()));
                assert_eq!(next, (p + 1) * (q + 1));
            }
        }
    }
}
