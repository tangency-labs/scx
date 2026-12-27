// Written for solidcorex. Apache-2.0.
//! The pin's error forms (`offset/construction/sheets.rs`, `ErrorForms`, `error_forms_for_patch`,
//! `patch_proof`): the closed bound of the distance of a polynomial piece of an offset's fit from
//! the offset of a net, which [`approximate_by_pieces`] bounds every cell by
//! ([`PieceBound`]; 88 "offset-errorform-1 slice 1: design", PF2628).
//!
//! On a box inside one span of the fit and one of the base, the fit is a bicubic `G` and the
//! base the homogeneous patch `P` (weights `w`, `S = P / w`). With `D' = G w - P = w (G - S)`,
//! `A_u = P_u w - P w_u` and `A_v` alike (`P_u`, `P_v` for a polynomial base),
//! - `e = D'.D' - d^2 w^2`,
//! - `T = |A_v|^2 r_u^2 - 2 (A_u.A_v) r_u r_v + |A_u|^2 r_v^2`, `r_u = D'.A_u`, `r_v = D'.A_v`,
//! - `x2 = |A_u x A_v|^2`, `side = sign(d) D'.(A_u x A_v)`.
//!
//! Write `G - S = a n + t`, `t` tangent. `T = w^2 |t|^2 x2`, so `|t| <= tau` with
//! `tau^2 = max T / (min x2 min w^2)`; `side > 0` gives `a` the sign of `d`, so
//! `|a - d| = |a^2 - d^2| / (|a| + |d|)`, with `|a^2 - d^2| <= E = max |e| / min w^2 + tau^2`
//! and `|a| >= sqrt(d^2 - E)`, at most `E / (|d| + sqrt(d^2 - E))` (the pin's `E / |d|` is
//! twice that near the aim); and, `t` and `(a - d) n` being orthogonal,
//! `|G - (S + d n)| = sqrt(|t|^2 + (a - d)^2)` (the pin adds the two bounds, up to `sqrt 2`
//! times as much). That is the same-parameter distance a cell's bound states. Each coefficient bound is the convex hull of the Bernstein basis; the bound is
//! infinite unless `w`, `x2` and `side` are proved positive.
//!
//! Against the pin: the forms are [`Bounded`] (each with a running bound of its rounding), from
//! patches whose every coefficient carries its own bound ([`bezier::patch_on`], blossomed at the
//! box's ends), and the bound is evaluated in [`Ivl`]: the pin's plain `f64` bound leaves its
//! rounding out. As the pin's, the quarters are taken on a piece whose bound is above the aim,
//! and the bound is the smaller of the whole piece's and the quarters', both upper bounds.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, MAX_DEGREE, Poly3};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{self, Patch};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Def, Source};
use crate::approximate::{ApproximateError, PieceBound, PieceProof};

/// The least share of a box's width a piece between a break and an end of the box may take
/// for the forms to bound it: a narrower piece's derivatives fall to its rounding.
pub(super) const SLIVER: f64 = 1e-6;

/// Whether the offset `def` over `over` (its uv) is bounded by the error forms
/// ([`approximate_by_pieces`](crate::approximate::approximate_by_pieces)), decided from the
/// geometry before any fit: a base whose points are a net, no place, no smooth pole (the pin's
/// pole forms are a later slice), the box inside the net's knots through the flips, and forms
/// within [`MAX_DEGREE`] (`T` is of degree `10 m + 4` for a base of degree `m`). Any other
/// offset keeps the interval certificate.
pub(super) fn applies(def: &Def<'_>, over: Extent2d) -> bool {
    let Some(net) = def.base.exact_net() else {
        return false;
    };
    let m = net.degree(ParamAxis::U).max(net.degree(ParamAxis::V));
    let fits = |axis, lo: f64, hi: f64, flip: bool| {
        let (a, b) = net.knot_vector(axis).ends();
        let (lo, hi) = if flip { (-hi, -lo) } else { (lo, hi) };
        a <= lo && hi <= b
    };
    let [fu, fv] = def.flip;
    *def.place == Affine::IDENTITY
        && def.poles.is_empty()
        && m.saturating_mul(10).saturating_add(4) <= MAX_DEGREE
        && fits(ParamAxis::U, over.x_min(), over.x_max(), fu)
        && fits(ParamAxis::V, over.y_min(), over.y_max(), fv)
        && def.distance.is_finite()
        && def.distance != 0.0
}

/// `x` raised past the rounding of the few operations that computed it from nonnegative terms,
/// and past underflow (`scx_algo::bernstein`'s own rule).
fn rounded_up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// The forms of one piece (module docs), and the offset's distance they bound for.
#[derive(Debug, Clone)]
pub(crate) struct Forms {
    e: Bounded,
    t: Bounded,
    x2: Bounded,
    side: Bounded,
    w: Option<Bounded>,
    d: f64,
}

/// One coordinate (`k`, of `(w x, w y, w z, w)`) of a patch as a bounded form: the patch's
/// coefficients and the largest of their bounds.
fn coordinate(patch: &Patch, k: usize) -> Result<Bounded, ApproximateError> {
    let (p, q) = patch.degrees;
    let c = patch.net.iter().map(|(h, _)| bezier::at(h, k)).collect();
    let err = patch
        .net
        .iter()
        .fold(0.0_f64, |m, (_, e)| m.max(bezier::at(e, k)));
    let f =
        Bernstein2::new(p, q, c).map_err(|_| defect("a patch's degrees are within the forms'"))?;
    Ok(Bounded { f, err })
}

const fn defect(why: &'static str) -> ApproximateError {
    ApproximateError::Defect { why }
}

/// `p(1 - s, t)`, with the same bounds.
fn flip_u(p: &Bounded) -> Bounded {
    p.transpose_uv().flip_v().transpose_uv()
}

impl Forms {
    /// The forms of the fit's piece `g` against the base's piece `p` (homogeneous) and `w`.
    fn new(base: &Homogeneous, g: &Bounded3, d: f64) -> Result<Self, ApproximateError> {
        let Homogeneous { p, w, du, dv } = base;
        let w = match (w, &du.1, &dv.1) {
            (None, _, _) => None,
            (Some(w), Some(wu), Some(wv)) => Some((w, wu, wv)),
            _ => return Err(defect("a rational piece's partials carry its weight's")),
        };
        let all =
            |r: scx_num::Result<Self>| r.map_err(|_| defect("the forms are within MAX_DEGREE"));
        all((|| {
            let (pu, pv) = (&du.0, &dv.0);
            let (au, av, dn) = match w {
                None => (pu.clone(), pv.clone(), g.sub(p)?),
                Some((w, wu, wv)) => (
                    pu.mul_each(w)?.sub(&p.mul_each(wu)?)?,
                    pv.mul_each(w)?.sub(&p.mul_each(wv)?)?,
                    g.mul_each(w)?.sub(p)?,
                ),
            };
            let ax = au.cross(&av)?;
            let dd = dn.dot(&dn)?;
            let e = match w {
                None => dd.add_scaled(&Bounded::exact(Bernstein2::constant(1.0)), -d * d)?,
                Some((w, _, _)) => dd.add_scaled(&w.mul(w)?, -d * d)?,
            };
            let ru = dn.dot(&au)?;
            let rv = dn.dot(&av)?;
            let t = av
                .dot(&av)?
                .mul(&ru.mul(&ru)?)?
                .add_scaled(&au.dot(&av)?.mul(&ru.mul(&rv)?)?, -2.0)?
                .add(&au.dot(&au)?.mul(&rv.mul(&rv)?)?)?;
            Ok(Self {
                e,
                t,
                x2: ax.dot(&ax)?,
                side: dn.dot(&ax)?.scale(d.signum()),
                w: w.map(|(w, _, _)| w.clone()),
                d,
            })
        })())
    }

    /// The certified bound on the piece (infinite where `w`, `x2` or `side` is not proved
    /// positive), and the share of it that is rounding.
    fn bound(&self) -> (f64, f64) {
        let d = self.d;
        let lo = |b: &Bounded| (Ivl::from(b.f.min_coefficient()) - Ivl::from(b.err)).lo;
        let wlo = self.w.as_ref().map_or(1.0, lo);
        let (x2lo, slo) = (lo(&self.x2), lo(&self.side));
        if !(wlo > 0.0 && x2lo > 0.0 && slo > 0.0) {
            return (f64::INFINITY, 0.0);
        }
        let (e, t) = (
            self.e.f.max_abs_coefficient(),
            self.t.f.max_coefficient().max(0.0),
        );
        // tau^2 bounds |t|^2 and E = max |e| / min w^2 + tau^2 bounds |a^2 - d^2|; a^2 is
        // at least d^2 - E, so |a - d| = |a^2 - d^2| / (|a| + |d|) is at most
        // E / (|d| + sqrt(d^2 - E)) (the pin divides by |d| alone, twice this near the aim).
        let with = |e: f64, t: f64, w: f64, x2: f64| -> Ivl {
            let w2 = Ivl::from(w) * Ivl::from(w);
            let tau2 = Ivl::from(t) / (Ivl::from(x2) * w2);
            let tau2 = Ivl::new(tau2.lo.max(0.0), tau2.hi.max(0.0));
            let big = Ivl::from(e) / w2 + tau2;
            let ad = Ivl::from(d.abs());
            let rest = ad * ad - big;
            let rest = Ivl::new(rest.lo.max(0.0), rest.hi.max(0.0));
            // t is tangent and (a - d) n normal: |G - O|^2 = |t|^2 + (a - d)^2 (the pin adds
            // the two bounds, up to sqrt 2 times this).
            let off = big / (ad + rest.sqrt());
            (tau2 + off * off).sqrt()
        };
        let up = |m: f64, b: &Bounded| (Ivl::from(m) + Ivl::from(b.err)).hi;
        let bound = with(up(e, &self.e), up(t, &self.t), wlo, x2lo).hi;
        // The rounding share: what the numerators' bounds add with the denominators taken
        // as computed. A small denominator's own bound is left out: halving the piece moves
        // it off zero, so it is no floor of the search (`Ended::Floor`).
        let (wc, x2c) = (
            self.w.as_ref().map_or(1.0, |w| w.f.min_coefficient()),
            self.x2.f.min_coefficient(),
        );
        let share = with(up(e, &self.e), up(t, &self.t), wc, x2c).hi - with(e, t, wc, x2c).lo;
        (bound, share.max(0.0).min(bound))
    }

    /// The halves `[0, 1/2]` and `[1/2, 1]` of the first parameter (`along_u`) or the second,
    /// each reparametrised to the unit square: one de Casteljau split of each form, its
    /// direction's degree in levels that each halve exactly and add with one rounding, convex
    /// combinations that carry the bound unchanged.
    fn halves(&self, along_u: bool) -> [Self; 2] {
        let split = |b: &Bounded| -> [Bounded; 2] {
            let ((lo, hi), (du, dv)) = if along_u {
                (b.f.split_u(0.5), b.f.degrees())
            } else {
                (b.f.split_v(0.5), b.f.degrees())
            };
            let levels = if along_u { du } else { dv };
            let err = rounded_up(b.err + gamma(levels) * b.f.max_abs_coefficient());
            [Bounded { f: lo, err }, Bounded { f: hi, err }]
        };
        let [e0, e1] = split(&self.e);
        let [t0, t1] = split(&self.t);
        let [x0, x1] = split(&self.x2);
        let [s0, s1] = split(&self.side);
        let (w0, w1) = match self.w.as_ref().map(split) {
            Some([w0, w1]) => (Some(w0), Some(w1)),
            None => (None, None),
        };
        [
            Self {
                e: e0,
                t: t0,
                x2: x0,
                side: s0,
                w: w0,
                d: self.d,
            },
            Self {
                e: e1,
                t: t1,
                x2: x1,
                side: s1,
                w: w1,
                d: self.d,
            },
        ]
    }

    /// How the error bends along `u` and `v` over the piece, steering the knots: along the
    /// normal it is `e / (2 d w^2)` to first order, so each direction's is `max |e_ss| / 8`
    /// (`e_tt`) over `2 |d| min w^2`, the chord term the interval measure reads from `g_uu`
    /// (`box_bound`). Infinite both ways where `bound` is.
    fn bends(&self, bound: f64) -> (f64, f64) {
        if !bound.is_finite() {
            return (f64::INFINITY, f64::INFINITY);
        }
        let wlo = self.w.as_ref().map_or(1.0, |w| w.f.min_coefficient());
        let scale = 8.0 * 2.0 * self.d.abs() * wlo * wlo;
        let bend = |f: Bernstein2| f.max_abs_coefficient() / scale;
        (
            bend(self.e.f.deriv_u().deriv_u()),
            bend(self.e.f.deriv_v().deriv_v()),
        )
    }

    /// The four quarters: `(u, v)` halves `(low, low)`, `(low, high)`, `(high, low)` and
    /// `(high, high)`, each reparametrised to the unit square.
    fn quarters(&self) -> [Self; 4] {
        let [low_u, high_u] = self.halves(true);
        let [q00, q01] = low_u.halves(false);
        let [q10, q11] = high_u.halves(false);
        [q00, q01, q10, q11]
    }
}

/// The span of `n` along `axis` holding `[lo, hi]`, read from above at `lo`.
fn span(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64) -> Result<usize, ApproximateError> {
    n.knot_vector(axis)
        .span(lo, Approach::Above)
        .map_err(ApproximateError::Knots)
}

/// A net's homogeneous piece as bounded forms: the coordinates `p` (`w S`), the weight `w`
/// of a rational net, and the partials `(p_u, w_u)` and `(p_v, w_v)`, each read from the net's
/// hodograph ([`bezier::patch_deriv_on`]) so its bound is relative to its own size: the
/// Bernstein derivative of `p` would carry the points' rounding over the piece's width.
struct Homogeneous {
    p: Bounded3,
    w: Option<Bounded>,
    du: (Bounded3, Option<Bounded>),
    dv: (Bounded3, Option<Bounded>),
}

/// A patch's coordinates as bounded forms, and its weight if `rational`.
fn split(patch: &Patch, rational: bool) -> Result<(Bounded3, Option<Bounded>), ApproximateError> {
    let p = Poly3::new(
        coordinate(patch, 0)?,
        coordinate(patch, 1)?,
        coordinate(patch, 2)?,
    );
    let w = if rational {
        Some(coordinate(patch, 3)?)
    } else {
        None
    };
    Ok((p, w))
}

/// The span pair of `n` holding `uv` and its corners.
fn place(
    n: &NurbsSurface<3>,
    uv: Extent2d,
) -> Result<((usize, usize), Point2, Point2), ApproximateError> {
    let (lo, hi) = (uv.min(), uv.max());
    let su = span(n, ParamAxis::U, lo.x)?;
    let sv = span(n, ParamAxis::V, lo.y)?;
    Ok(((su, sv), Point2::new(lo.x, lo.y), Point2::new(hi.x, hi.y)))
}

const OUTSIDE: ApproximateError = ApproximateError::Defect {
    why: "a piece lies inside one span of its net",
};

/// The homogeneous patch of `n` over `uv` (inside one span each way) as bounded forms.
fn forms_of(
    n: &NurbsSurface<3>,
    uv: Extent2d,
) -> Result<(Bounded3, Option<Bounded>), ApproximateError> {
    let ((su, sv), lo, hi) = place(n, uv)?;
    let patch = bezier::patch_on(n, su, sv, lo, hi).ok_or(OUTSIDE)?;
    split(&patch, n.weights().is_some())
}

/// [`Homogeneous`] of `n` over `uv` (inside one span each way).
fn homogeneous(n: &NurbsSurface<3>, uv: Extent2d) -> Result<Homogeneous, ApproximateError> {
    let ((su, sv), lo, hi) = place(n, uv)?;
    let rational = n.weights().is_some();
    let patch = bezier::patch_on(n, su, sv, lo, hi).ok_or(OUTSIDE)?;
    let du = bezier::patch_deriv_on(n, ParamAxis::U, (su, sv), lo, hi).ok_or(OUTSIDE)?;
    let dv = bezier::patch_deriv_on(n, ParamAxis::V, (su, sv), lo, hi).ok_or(OUTSIDE)?;
    let (p, w) = split(&patch, rational)?;
    Ok(Homogeneous {
        p,
        w,
        du: split(&du, rational)?,
        dv: split(&dv, rational)?,
    })
}

impl PieceBound for Source<'_> {
    type Forms = Forms;

    fn forms(&self, fit: &NurbsSurface<3>, uv: Extent2d) -> Result<Forms, ApproximateError> {
        let net = self
            .def
            .base
            .exact_net()
            .ok_or(defect("the error forms read a net's offset"))?;
        if fit.weights().is_some() {
            return Err(defect("the error forms read a polynomial fit"));
        }
        let [fu, fv] = self.def.flip;
        let (lo, hi) = (uv.min(), uv.max());
        let (u0, u1) = if fu { (-hi.x, -lo.x) } else { (lo.x, hi.x) };
        let (v0, v1) = if fv { (-hi.y, -lo.y) } else { (lo.y, hi.y) };
        let base_uv = Extent2d::from_bounds(u0, v0, u1, v1).ok_or(defect("a piece has width"))?;
        let base = homogeneous(net, base_uv)?;
        // The fit's piece in the base's orientation, so the normal is the base's.
        let (g, _) = forms_of(fit, uv)?;
        let g = g.map(|c| {
            let c = if fu { flip_u(c) } else { c.clone() };
            if fv { c.flip_v() } else { c }
        });
        Forms::new(&base, &g, self.def.distance)
    }

    fn proof(&self, forms: &Forms) -> PieceProof {
        let (bound, rounding) = forms.bound();
        let (bend_u, bend_v) = forms.bends(bound);
        PieceProof {
            bound,
            bend_u,
            bend_v,
            rounding,
        }
    }

    fn quarters(&self, forms: &Forms) -> [Forms; 4] {
        let [q00, q01, q10, q11] = forms.quarters();
        // In the fit's orientation: a flipped direction's low half is the base's high one.
        let [fu, fv] = self.def.flip;
        match (fu, fv) {
            (false, false) => [q00, q01, q10, q11],
            (false, true) => [q01, q00, q11, q10],
            (true, false) => [q10, q11, q00, q01],
            (true, true) => [q11, q10, q01, q00],
        }
    }
}

#[cfg(test)]
mod tests;
