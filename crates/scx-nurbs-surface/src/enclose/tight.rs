// Written for solidcorex. Apache-2.0.
//! The Bernstein form of a piece's partials over a box (PF1554), and
//! [`NurbsSurface::partials_over_piece_tight`], its meet with the Taylor form.
//!
//! The Taylor form ([`NurbsSurface::partials_over_piece`]) divides by the weight function in
//! intervals, one order after another, so on a rational piece each order's width carries the
//! last's: over the box `[0, 0.352]^2` of a quarter-torus corner patch (weights 1, 0.71, 0.5)
//! the partials `S_u`, `S_v` come out 4.1 and 2.3 wide, and the chart determinant built from
//! them `[-1.06, 21.3]` where it is `[4.0, 5.8]`.
//!
//! The Bernstein form takes the dependence out. Over the box mapped to the unit square
//! (`u = u0 + Δu s`, `v = v0 + Δv t`), each partial of `S = A / w` is a quotient of
//! polynomials,
//!
//! `∂s^a ∂t^b S = P_(a,b) / w^k`, `k = a + b + 1`, `P_(0,0) = A`,
//! `P_(a+1,b) = ∂s P_(a,b) · w - k ∂s w · P_(a,b)` (and the same in `t`),
//!
//! and a quotient of Bernstein polynomials of one degree whose denominator's coefficients are
//! all positive lies in the hull of its coefficients' ratios: `P / W = Σ (W_l B_l / W) (P_l /
//! W_l)` is a convex combination (the rational convex-hull property, Farin, *Curves and
//! Surfaces for CAGD*, §13). So `P_(a,b)`, raised to the degree of `w^k`, over `w^k` bounds the
//! partial with no interval division between orders, and the width shrinks with the box to
//! second order. A polynomial piece is `w = 1`: the partials' own Bernstein coefficients (the
//! derivative patch's control points).
//!
//! The coefficients are exact but for rounding: the homogeneous partials at the box's corner
//! are taken in intervals (A2.3 at a point, as the Taylor form takes them at the middle), the
//! piece's power form in `(s, t)` follows exactly from them, and its Bernstein form by the
//! positive sums `b_k = Σ_(i <= k) C(k, i) / C(n, i) c_i`; the products, derivatives and
//! raises are `scx_algo::bernstein::Bounded`'s, which carry their rounding.
//!
//! [`NurbsSurface::partials_over_piece_tight`] meets the two forms: each holds the true
//! partials, so their meet does, and it is never wider than the Taylor form. The Bernstein
//! form costs the products: measured (instructions per call, PF1554) the order-2 jet of a
//! biquadratic rational piece 69k -> 903k (13x), of a degree (2, 3) rational piece 101k ->
//! 1.20M (12x), of a degree (2, 3) polynomial piece 75k -> 256k (3.4x); the first partials
//! 6.6x, 5.9x and 3.2x. So only the callers that ask for a tight enclosure pay it.

use scx_algo::bernstein::{Bernstein2, Bounded, binomial};
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::SurfaceJet;

use super::{AXES, About, IZ, Layout, check_order, check_piece, check_range, scratch};
use crate::{NurbsSurface, ParamAxis, Result};

impl<const D: usize> NurbsSurface<D> {
    /// [`NurbsSurface::partials_over_piece`] about the middle ([`About::Middle`]), met with the
    /// Bernstein form of the piece over the box (module docs): every interval holds the
    /// partial at every point of the box, and is no wider than the Taylor form's, and on a
    /// wide box of a rational piece much narrower. Costs the Bernstein form's products on top
    /// of the Taylor form (module docs).
    ///
    /// Where the Bernstein form is not available (a direction one point wide, the weight's
    /// coefficients not proved positive, a value not finite) the result is the Taylor form's:
    /// both are taken up front for every box, neither after the other fails.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::partials_over_piece`].
    pub fn partials_over_piece_tight<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
    ) -> Result<SurfaceJet<[Ivl; D], N>> {
        let taylor = self.partials_over_piece::<N>(span, uv, About::Middle)?;
        Ok(match self.bernstein_partials::<N>(span, uv) {
            Some(b) => meet_jets(&taylor, &b),
            None => taylor,
        })
    }

    /// The Bernstein form of the partials over `uv` (module docs), or `None` where it is not
    /// available (as [`NurbsSurface::partials_over_piece_tight`] lists).
    pub(crate) fn bernstein_partials<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; D], N>> {
        self.bernstein_partials_by::<N>(span, uv, None)
    }

    /// The partials over `uv` of the surface mapped by the linear map `m` (row `i` of the
    /// image is `m[i] . S`), from the Bernstein form (module docs) of the piece's coordinates
    /// mapped before any partial is taken: the hull of each mapped coordinate's coefficients,
    /// not the image of the hull of each original one. A map that turns the piece's own frame
    /// onto the axes keeps a partial that runs along one direction narrow in the others, where
    /// the axis-aligned box of the original coordinates takes all of its length in every
    /// direction. The map's sums carry their rounding (`Bounded`), so the enclosure is of the
    /// map with `m`'s numbers exactly. `None` where the Bernstein form is not available (as
    /// [`NurbsSurface::partials_over_piece_tight`] lists); there is no Taylor form here to
    /// fall back to.
    pub fn partials_over_piece_mapped<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        m: &[[f64; D]; D],
    ) -> Option<SurfaceJet<[Ivl; D], N>> {
        self.bernstein_partials_by::<N>(span, uv, Some(m))
    }

    /// [`Self::bernstein_partials`], the coordinates' forms mapped by `m` first when given.
    fn bernstein_partials_by<const N: usize>(
        &self,
        span: [usize; 2],
        uv: [Ivl; 2],
        m: Option<&[[f64; D]; D]>,
    ) -> Option<SurfaceJet<[Ivl; D], N>> {
        check_order::<N>().ok()?;
        for (axis, k) in AXES.into_iter().zip(span) {
            check_piece(axis, self.knot_vector(axis), k).ok()?;
        }
        for (axis, t) in AXES.into_iter().zip(uv) {
            check_range(axis, t).ok()?;
        }
        let [u, v] = uv;
        // The steps, rounded up: the unit square then covers the box (the piece continued a
        // rounding past its far side, as the Taylor form continues it), and `∂u = ∂s / Δu`
        // holds exactly for the double `Δu`.
        let (hu, hv) = (round_up(u.hi - u.lo), round_up(v.hi - v.lo));
        if !(hu > 0.0 && hv > 0.0 && hu.is_finite() && hv.is_finite()) {
            return None;
        }
        let (p, q) = (
            self.knot_vector(ParamAxis::U).degree(),
            self.knot_vector(ParamAxis::V).degree(),
        );
        let lay = Layout::new(p, q, D);
        let lanes = D + 1;
        // H^(i,j) at the corner `(u.lo, v.lo)`, every `i <= p`, `j <= q`.
        let hm: Vec<Ivl> = scratch(lay.bases() + lay.hm, |buf| {
            let (bases, hm) = buf.split_at_mut(lay.bases());
            let hm = hm.get_mut(..lay.hm).unwrap_or_default();
            // `N` is read only along a point-wide direction, and none is here.
            self.homogeneous::<N>(
                span,
                [u.lo, v.lo],
                [false, false],
                About::Origin,
                lay,
                bases,
                hm,
                true,
            );
            hm.to_vec()
        });
        let rational = self.weights().is_some();
        // perf: the factors and the room for the sums are the same for every lane.
        let (fu, fv) = (power_factors(hu, p), power_factors(hv, q));
        let mut rows = vec![IZ; (p + 1) * (q + 1)];
        let mut coords: Vec<Bounded> = (0..if rational { lanes } else { D })
            .map(|e| power_to_bernstein(&hm, lanes, e, (p, q), [&fu, &fv], &mut rows))
            .collect::<Option<_>>()?;
        // The weight's lane is the last.
        let weight = if rational { coords.pop() } else { None };
        let Some(m) = m else {
            return partials(coords, weight, (hu, hv));
        };
        let mapped = m
            .iter()
            .map(|row| {
                let mut terms = row.iter().zip(&coords);
                let (&x, first) = terms.next()?;
                terms.try_fold(first.scale(x), |acc, (&x, c)| acc.plus_scaled(c, x).ok())
            })
            .collect::<Option<Vec<Bounded>>>()?;
        partials(mapped, weight, (hu, hv))
    }
}

/// The factors `C(k, i) / C(n, i) · h^i / i!`, `i <= k <= n`, that take the partials of a
/// polynomial of degree `n` at 0 to its Bernstein coefficients over `[0, h]`: the row of each
/// coefficient `k` after the one before ([`factors_of`]).
fn power_factors(h: f64, n: usize) -> Vec<Ivl> {
    // h^i / i!, i <= n.
    let mut scale = Vec::with_capacity(n + 1);
    let mut x = Ivl::from(1.0);
    for i in 0..=n {
        if i > 0 {
            x = x * Ivl::from(h) / Ivl::from(i as f64);
        }
        scale.push(x);
    }
    let mut out = Vec::with_capacity((n + 1) * (n + 2) / 2);
    for k in 0..=n {
        for (i, &x) in scale.iter().enumerate().take(k + 1) {
            out.push(Ivl::from(binomial(k, i)) / Ivl::from(binomial(n, i)) * x);
        }
    }
    out
}

/// Row `k` of [`power_factors`], its `k + 1` factors.
fn factors_of(factors: &[Ivl], k: usize) -> Option<&[Ivl]> {
    let start = k * (k + 1) / 2;
    factors.get(start..=start + k)
}

/// The Bernstein form of lane `e` of the piece in `(s, t)` on the unit square, from its
/// homogeneous partials `hm` at the corner: power coefficients `c_ij = H^(i,j) Δu^i Δv^j / (i!
/// j!)`, then `b_kl = Σ_(i <= k, j <= l) C(k, i) / C(p, i) · C(l, j) / C(q, j) c_ij`, in
/// intervals; the midpoints with the largest radius as the bound. `fu` and `fv` are the two
/// directions' [`power_factors`]; `rows` has `(p + 1) (q + 1)` places, all written here before
/// they are read.
fn power_to_bernstein(
    hm: &[Ivl],
    lanes: usize,
    e: usize,
    (p, q): (usize, usize),
    [fu, fv]: [&[Ivl]; 2],
    rows: &mut [Ivl],
) -> Option<Bounded> {
    let at = |i: usize, j: usize| hm.get((i * (q + 1) + j) * lanes + e).copied().unwrap_or(IZ);
    // One direction at a time: in u, then in v.
    for j in 0..=q {
        for k in 0..=p {
            let mut b = IZ;
            for (i, &f) in factors_of(fu, k)?.iter().enumerate() {
                b = b + f * at(i, j);
            }
            *rows.get_mut(k * (q + 1) + j)? = b;
        }
    }
    let mut mids = Vec::with_capacity((p + 1) * (q + 1));
    let mut err = 0.0_f64;
    for k in 0..=p {
        for l in 0..=q {
            let mut b = IZ;
            for (j, &f) in factors_of(fv, l)?.iter().enumerate() {
                b = b + f * rows.get(k * (q + 1) + j).copied()?;
            }
            if !b.is_finite() {
                return None;
            }
            let m = b.mid();
            err = err.max(round_up(b.hi - m)).max(round_up(m - b.lo));
            mids.push(m);
        }
    }
    let f = Bernstein2::new(p, q, mids).ok()?;
    Some(Bounded { f, err })
}

/// The partials `S^(a,b)`, `a + b <= N`, over the box from the forms of the coordinates (of
/// `w P` when `weight` is given) on the unit square (module docs).
fn partials<const D: usize, const N: usize>(
    coords: Vec<Bounded>,
    weight: Option<Bounded>,
    (hu, hv): (f64, f64),
) -> Option<SurfaceJet<[Ivl; D], N>> {
    // P_(a,b) for each coordinate, a + b <= N, at `a (N + 1) + b`.
    let idx = |a: usize, b: usize| a * (N + 1) + b;
    let mut ps: Vec<Option<Vec<Bounded>>> = vec![None; (N + 1) * (N + 1)];
    *ps.get_mut(0)? = Some(coords);
    let step = |prev: &[Bounded], along_u: bool, k: usize| -> Option<Vec<Bounded>> {
        let d = |x: &Bounded| if along_u { x.deriv_u() } else { x.deriv_v() };
        match &weight {
            None => Some(prev.iter().map(d).collect()),
            Some(w) => {
                let dw = d(w);
                prev.iter()
                    .map(|x| {
                        let a = d(x).mul(w).ok()?;
                        let b = dw.mul(x).ok()?.scale(k as f64);
                        a.sub(&b).ok()
                    })
                    .collect()
            }
        }
    };
    for a in 0..=N {
        if a > 0 {
            let next = step(ps.get(idx(a - 1, 0))?.as_ref()?, true, a)?;
            *ps.get_mut(idx(a, 0))? = Some(next);
        }
        for b in 1..=N - a {
            let next = step(ps.get(idx(a, b - 1))?.as_ref()?, false, a + b)?;
            *ps.get_mut(idx(a, b))? = Some(next);
        }
    }
    // w^k, k <= N + 1.
    let powers: Vec<Bounded> = match weight {
        None => Vec::new(),
        Some(w) => {
            let mut out = vec![w];
            for _ in 1..=N {
                let next = out.last()?.mul(out.first()?).ok()?;
                out.push(next);
            }
            out
        }
    };
    let mut out: SurfaceJet<[Ivl; D], N> = SurfaceJet::from_fn(|_, _| [IZ; D]);
    for a in 0..=N {
        for b in 0..=N - a {
            let pab = ps.get(idx(a, b))?.as_ref()?;
            // 1 / (Δu^a Δv^b): the partials in `(s, t)` back to `(u, v)`.
            let mut back = Ivl::from(1.0);
            for _ in 0..a {
                back = back / Ivl::from(hu);
            }
            for _ in 0..b {
                back = back / Ivl::from(hv);
            }
            let mut entry = [IZ; D];
            for (slot, x) in entry.iter_mut().zip(pab) {
                let range = match powers.get(a + b) {
                    None => coefficient_hull(x)?,
                    Some(wk) => {
                        if a + b > 0 {
                            let ones = Bernstein2::new(a, b, vec![1.0; (a + 1) * (b + 1)]).ok()?;
                            ratio_hull(&x.mul(&Bounded::exact(ones)).ok()?, wk)?
                        } else {
                            ratio_hull(x, wk)?
                        }
                    }
                };
                *slot = range * back;
                if !slot.is_finite() {
                    return None;
                }
            }
            *out.get_mut(a, b)? = entry;
        }
    }
    Some(out)
}

/// `x`'s value, `f ± err`, as an interval rounded outward.
fn widened(f: f64, err: f64) -> Ivl {
    Ivl::from(f) + Ivl::new(-err, err)
}

/// The hull of a polynomial's coefficients, each widened by the bound: its range on the
/// square.
fn coefficient_hull(x: &Bounded) -> Option<Ivl> {
    let c = x.f.coefficients();
    let lo = c.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = c.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let r = widened(lo, x.err).hull(widened(hi, x.err));
    r.is_finite().then_some(r)
}

/// The hull of the ratios `x_l / w_l` of two forms of one degree, every `w_l` proved
/// positive: the range of `x / w` on the square. `None` when a `w_l` is not.
fn ratio_hull(x: &Bounded, w: &Bounded) -> Option<Ivl> {
    if x.f.degrees() != w.f.degrees() {
        return None;
    }
    let mut out: Option<Ivl> = None;
    for (&n, &d) in x.f.coefficients().iter().zip(w.f.coefficients()) {
        let den = widened(d, w.err);
        if den.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let r = widened(n, x.err) / den;
        out = Some(out.map_or(r, |o| o.hull(r)));
    }
    out.filter(|r| r.is_finite())
}

/// The meet of two enclosures of the same partials, entry by entry. Each holds the truth, so
/// the meet is never empty but for a defect; an empty meet keeps the first's entry.
fn meet_jets<const D: usize, const N: usize>(
    a: &SurfaceJet<[Ivl; D], N>,
    b: &SurfaceJet<[Ivl; D], N>,
) -> SurfaceJet<[Ivl; D], N> {
    SurfaceJet::from_fn(|i, k| match (a.get(i, k), b.get(i, k)) {
        (Some(x), Some(y)) => core::array::from_fn(|e| {
            let (x, y) = (
                x.get(e).copied().unwrap_or(IZ),
                y.get(e).copied().unwrap_or(IZ),
            );
            let m = Ivl::new(x.lo.max(y.lo), x.hi.min(y.hi));
            debug_assert!(
                m.lo <= m.hi,
                "two enclosures of one partial miss each other"
            );
            if m.lo <= m.hi { m } else { x }
        }),
        (Some(x), None) => x,
        _ => [IZ; D],
    })
}

#[cfg(test)]
mod tests;
