// Written for solidcorex. Apache-2.0.
//! The Gⁿ section's rational Bézier form: its weights and, for each foot's jet, that jet's
//! coefficient in each weighted control point.
//!
//! From the pin's `blend/fillet_section/form.rs` (`binom`, `bern_mul`, `bern_pow`,
//! `gn_form_t`, `gn_form_normalized`). Changes: `form` is `f64` and `form_in` any ring (the
//! feet's series over a span, row `BL3b`); the Hermite curves along the rails are not
//! ported (they build the surface, row BL3).

use scx_algo::bernstein::binomial;
use scx_num::ring::Ring;

/// The product of two Bernstein polynomials (degree `p + q`), each term
/// `C(p, i) C(q, j) / C(p + q, i + j) a_i b_j` added into `r[i + j]`; an empty factor gives
/// an empty product. In `f64` it is [`scx_num::binomial::bernstein_product`] bit for bit; it stays
/// for a section along a spine, whose coefficients are series of intervals.
pub(crate) fn bern_mul<Z: Ring>(a: &[Z], b: &[Z]) -> Vec<Z> {
    let (Some(p), Some(q)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Vec::new();
    };
    let mut r = vec![Z::lift(0.0); p + q + 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            let c = binomial(p, i) * binomial(q, j) / binomial(p + q, i + j);
            if let Some(x) = r.get_mut(i + j) {
                *x = *x + Z::lift(c) * ai * bj;
            }
        }
    }
    r
}

/// `a^n` (the constant 1 for `n = 0`), multiplied up from 1.
pub(crate) fn bern_pow<Z: Ring>(a: &[Z], n: usize) -> Vec<Z> {
    let mut r = vec![Z::lift(1.0)];
    for _ in 0..n {
        r = bern_mul(&r, a);
    }
    r
}

/// How a section crosses from its first foot's Taylor polynomial to its second's:
/// `f = a / (a + b)`, `b(t) = a(1 - t)`. Either way `1 - f` leaves the first foot, and `f` the
/// second, at order `n + 1`, so the section meets both supports to order `n`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Crossing {
    /// `a = (1-t)^(n+1)`: every section but a short lead-in's.
    Plain,
    /// `a = (1-t)^(n+1) (1 - t + e t)`, `e` above 1: it leaves the feet `e` times as fast and is
    /// the flatter between them for it ([`super::lead_in`]).
    Soft(f64),
}

impl Crossing {
    /// The degree in `t` of the section of order `n`.
    pub(crate) const fn degree(self, n: usize) -> usize {
        match self {
            Self::Plain => 3 * n + 1,
            Self::Soft(_) => 3 * n + 2,
        }
    }
}

/// The section of order `n` and weight `w` over the common denominator: its weights `W_j`
/// and, for each foot `i` and jet `k`, the coefficient `g[i][k][j]` of the jet `c_ik` in
/// `W_j P_j` (`j = 0..=3n+1`), all over `W_0` so that the first weight is 1:
/// `W = ((1-t)^(n+1) + t^(n+1)) (1 - w + w t)^n (1 - w t)^n`,
/// `g_0k = (1-t)^(n+1) (1 - w t)^n (-t)^k (1 - w + w t)^(n-k)`,
/// `g_1k = t^(n+1) (1 - w + w t)^n (t - 1)^k (1 - w t)^(n-k)`; under [`Crossing::Soft`] its `a`
/// and `b` in place of `(1-t)^(n+1)` and `t^(n+1)`, and one more control point.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Form<Z = f64> {
    pub(crate) w: Vec<Z>,
    pub(crate) g: [Vec<Vec<Z>>; 2],
}

/// [`Form`] of order `n` at weight `w` (`w < 1`), of the plain crossing.
#[cfg(test)]
pub(crate) fn form(n: usize, w: f64) -> Form {
    form_in(n, Crossing::Plain, w)
}

/// [`Form`] of order `n`, `crossing` and weight `w` in any ring: the weight a series, say, for a
/// section along a spine.
pub(crate) fn form_in<Z: Ring>(n: usize, crossing: Crossing, w: Z) -> Form<Z> {
    let (zero, one) = (Z::lift(0.0), Z::lift(1.0));
    let mut a = vec![zero; n + 2];
    let mut b = vec![zero; n + 2];
    if let Some(a0) = a.first_mut() {
        *a0 = one; // (1 - t)^(n+1)
    }
    if let Some(bn) = b.last_mut() {
        *bn = one; // t^(n+1)
    }
    if let Crossing::Soft(e) = crossing {
        let e = Z::lift(e);
        a = bern_mul(&a, &[one, e]); // (1 - t) + e t
        b = bern_mul(&b, &[e, one]); // e (1 - t) + t
    }
    let one_minus_wt = [one, one - w];
    let one_minus_w_p_wt = [one - w, one];
    let minus_t = [zero, zero - one];
    let t_minus_1 = [zero - one, zero];
    let ab: Vec<Z> = a.iter().zip(&b).map(|(&x, &y)| x + y).collect();
    let mut weights = bern_mul(
        &bern_mul(&ab, &bern_pow(&one_minus_w_p_wt, n)),
        &bern_pow(&one_minus_wt, n),
    );
    let mut g0 = Vec::new();
    let mut g1 = Vec::new();
    for k in 0..=n {
        g0.push(bern_mul(
            &bern_mul(&a, &bern_pow(&one_minus_wt, n)),
            &bern_mul(&bern_pow(&minus_t, k), &bern_pow(&one_minus_w_p_wt, n - k)),
        ));
        g1.push(bern_mul(
            &bern_mul(&b, &bern_pow(&one_minus_w_p_wt, n)),
            &bern_mul(&bern_pow(&t_minus_1, k), &bern_pow(&one_minus_wt, n - k)),
        ));
    }
    let w0 = weights.first().copied().unwrap_or(one);
    for x in &mut weights {
        *x = *x / w0;
    }
    for gk in g0.iter_mut().chain(g1.iter_mut()) {
        for x in gk {
            *x = *x / w0;
        }
    }
    Form {
        w: weights,
        g: [g0, g1],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A Bernstein polynomial's value at t (de Casteljau).
    fn eval(b: &[f64], t: f64) -> f64 {
        let mut c = b.to_vec();
        for r in 1..c.len() {
            for i in 0..c.len() - r {
                c[i] = (1.0 - t) * c[i] + t * c[i + 1];
            }
        }
        c[0]
    }

    fn powi(x: f64, n: usize) -> f64 {
        (0..n).fold(1.0, |p, _| p * x)
    }

    /// The pin's `product_and_power_are_the_polynomials`.
    #[test]
    fn product_and_power_are_the_polynomials() {
        let a = [1.0, 2.0];
        let b = [3.0, 1.0, 5.0];
        let ab = bern_mul(&a, &b);
        assert_eq!(ab.len(), 4);
        for t in [0.0, 0.25, 0.6, 1.0] {
            assert!((eval(&ab, t) - eval(&a, t) * eval(&b, t)).abs() < 1e-14);
        }
        let p = bern_pow(&a, 3);
        for t in [0.0, 0.3, 1.0] {
            assert!((eval(&p, t) - powi(eval(&a, t), 3)).abs() < 1e-13);
        }
        assert_eq!(bern_pow(&a, 0), vec![1.0]);
        assert!(bern_mul(&[], &a).is_empty());
    }

    /// The pin's `form_is_the_section_of_its_definition`: `g_ik / W` is `f (-p1)^k` for
    /// foot 0 and `(1 - f) (p2 - 1)^k` for foot 1, and the first weight is 1.
    #[test]
    fn form_is_the_section_of_its_definition() {
        for n in 2..=4_usize {
            for w in [-0.9, -0.5252124, 0.0, 0.0342934, 0.5] {
                let form = form(n, w);
                assert_eq!(form.w.len(), 3 * n + 2);
                assert!(form.w.iter().all(|&x| x > 0.0));
                assert_eq!(form.w[0], 1.0);
                for t in [0.1_f64, 0.4, 0.5, 0.9] {
                    let a = powi(1.0 - t, n + 1);
                    let b = powi(t, n + 1);
                    let f = a / (a + b);
                    let p1 = t / (1.0 - w + w * t);
                    let p2 = t * (1.0 - w) / (1.0 - w * t);
                    let ww = eval(&form.w, t);
                    for k in 0..=n {
                        let g0 = eval(&form.g[0][k], t) / ww;
                        let g1 = eval(&form.g[1][k], t) / ww;
                        assert!((g0 - f * powi(-p1, k)).abs() < 1e-13, "{n} {w} {t} {k}");
                        assert!(
                            (g1 - (1.0 - f) * powi(p2 - 1.0, k)).abs() < 1e-13,
                            "{n} {w} {t} {k}"
                        );
                    }
                }
            }
        }
    }
}
