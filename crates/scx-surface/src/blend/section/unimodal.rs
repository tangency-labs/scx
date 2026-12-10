// Written for solidcorex. Apache-2.0.
//! The unimodal Gⁿ section weight: the unique weight `w < 1` at which the symmetric section
//! between two planes has zero curvature second derivative at its midpoint (`kappa''(1/2) = 0`),
//! eliminating the double-hump curvature overshoot of `Fullness::EqualArea`.
//!
//! # Derivation
//!
//! Between two planes whose unit normals towards the ball have cosine `x = m_1 . m_2` in
//! `(-1, 1)` (half-angle `u` between the radii, `x = cos(2 u)`, dihedral angle `2 a = pi - 2 u`,
//! `T = tan(u) = cot(a)` so `T^2 = (1 - x) / (1 + x)`), place the apex at the origin and the
//! feet at `(±1, -T)`. The order-`n` section of [`super::form`] has symmetric coordinates
//! `X(t) = B(t) - A(t)` and `Y(t) = -T (A(t) + B(t))` where `A(t) = f(t) (1 - p_1(t))` and
//! `B(t) = A(1 - t)`. Expanding about `t = 1/2` in `s = 2 t - 1` with `q = w / (2 - w)` in
//! `(-1, 1)` (so `w = 2 q / (1 + q)` in `(-inf, 1)`), `m = n + 1`, and `C = m (m^2 - 1) / 3`:
//!
//! - `X_1(q) = q + m + 1`,
//! - `Y_2(q) = (q + 1)(q + m)`,
//! - `X_3(q) = -C + q (q + 1)(q + m)`,
//! - `Y_4(q) = (q + 1)(-C + q^2 (q + m))`.
//!
//! The midpoint curvature satisfies `kappa''(1/2) = 0` iff
//! `T^2 = (X_1^2 Y_4 - 2 X_1 X_3 Y_2) / Y_2^3`. Dividing numerator and denominator by `(q + 1)`
//! and substituting `T^2 = (1 - x) / (1 + x)` cancels the `q^5`, `q^4` and `q^3` terms in the
//! sum of numerator and denominator, leaving the exact rational law:
//!
//! ```text
//! F_n(q) = 2 (q + 1)^2 (q + m)^3 / S_n(q) - 1 = x,
//! S_n(q) = (m^3 + C (m^2 - 1)) + (m^2 + 2 m C) q + C q^2.
//! ```
//!
//! For `q in (-1, 1)` and `n >= 2`, `S_n(q) > 0` and `(d/dq) ln(F_n(q) + 1) > 0`, so `F_n` is
//! strictly increasing and any root in `(-1, 1)` is unique. For `n = 2` (G2), `F_2(-1) = -1` and
//! `F_2(1) = 89/39 > 1`, so every cosine `x in (-1, 1)` has a unique root `q in (-1, 0.6463)`
//! (`w < 0.7852`). For `n = 3` and `n = 4`, `F_n(1) < 1`; cosines at or above `F_n(1)` have no
//! unimodal root with `w < 1` and return [`WeightFailure::Undecided`].

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::ring::Ring;

use super::area::WeightFailure;
use super::tay::{self, Tay};

/// Upper bound on `q = w / (2 - w)`: `q = 1` is `w = 1`, the top of the weights a Gⁿ section takes.
const Q_TOP: f64 = 1.0;
/// Maximum Newton/bisection steps for the `f64` seed.
const NEWTON_STEPS: usize = 64;
/// Maximum bracket widenings when certifying the interval enclosure.
const PROOF_TRIES: usize = 8;

/// The quadratic denominator `S_n(q)` and rational map `F_n(q)` in any [`Ring`].
pub(crate) fn cosine_of<Z: Ring>(n: usize, q: Z) -> Z {
    let m = (n + 1) as f64;
    let c = m * (m * m - 1.0) / 3.0;
    let a0 = Z::lift(m * m * m + c * (m * m - 1.0));
    let a1 = Z::lift(m * m + 2.0 * m * c);
    let a2 = Z::lift(c);
    let q1 = q + Z::lift(1.0);
    let qm = q + Z::lift(m);
    let num = Z::lift(2.0) * q1 * q1 * qm * qm * qm;
    let den = a0 + q * (a1 + q * a2);
    num / den - Z::lift(1.0)
}

/// Converts `q = w / (2 - w)` to `w = 2 q / (1 + q)` in any [`Ring`].
pub(crate) fn weight_of<Z: Ring>(q: Z) -> Z {
    (Z::lift(2.0) * q) / (Z::lift(1.0) + q)
}

/// Solves `F_n(q) = x` for a single cosine `x in (-1, 1)` and returns `(q, q_proved)` where
/// `q_proved` is certified by interval arithmetic to contain the exact root.
fn solve_q(n: usize, x: f64) -> Result<(f64, Ivl), WeightFailure> {
    if !(x > -1.0 && x < 1.0) {
        return Err(WeightFailure::NoWedge);
    }
    let f_top = cosine_of(n, Ivl::from(Q_TOP));
    if !(f_top.lo > x) {
        return Err(WeightFailure::Undecided);
    }
    let mut lo = -1.0_f64;
    let mut hi = Q_TOP;
    let mut q = 0.0_f64;
    for _ in 0..NEWTON_STEPS {
        let jet = cosine_of(n, Tay::<f64, 2>::of_terms(q, 1.0));
        let f = jet.at(0) - x;
        let df = jet.at(1);
        if f < 0.0 {
            lo = q;
        } else if f > 0.0 {
            hi = q;
        } else {
            break;
        }
        if hi - lo <= 2.0 * f64::EPSILON * (1.0 + q.abs()) {
            break;
        }
        let next = if df > 0.0 {
            q - f / df
        } else {
            0.5 * (lo + hi)
        };
        q = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
    }

    // Certify `F_n(q - d) < x < F_n(q + d)` in interval arithmetic.
    let mut d = 4.0 * f64::EPSILON * (1.0 + q.abs());
    for _ in 0..PROOF_TRIES {
        let ql = (q - d).max(-1.0 + f64::EPSILON);
        let qh = (q + d).min(Q_TOP);
        let fl = cosine_of(n, Ivl::from(ql));
        let fh = cosine_of(n, Ivl::from(qh));
        if fl.hi < x && fh.lo > x {
            return Ok((q, Ivl::new(ql, qh)));
        }
        d *= 4.0;
    }
    Err(WeightFailure::Undecided)
}

/// The unimodal weight `w` and its certified interval enclosure for order `n` and cosine
/// `x = m_1 . m_2` in `(-1, 1)`.
pub(crate) fn unimodal_weight(n: usize, x: f64) -> Result<(f64, Ivl), WeightFailure> {
    let (q, q_proved) = solve_q(n, x)?;
    let w = weight_of(q);
    let w_proved = weight_of(q_proved);
    if !(w.is_finite() && w_proved.is_finite()) {
        return Err(WeightFailure::Undecided);
    }
    Ok((w, w_proved))
}

/// An interval certified to contain `q(x)` for every `x` in `x_ivl`.
fn q_over(n: usize, x_ivl: Ivl) -> Result<Ivl, WeightFailure> {
    if !(x_ivl.lo > -1.0 && x_ivl.hi < 1.0) {
        return Err(WeightFailure::NoWedge);
    }
    let (_, q_lo) = solve_q(n, x_ivl.lo)?;
    let (_, q_hi) = solve_q(n, x_ivl.hi)?;
    Ok(Ivl::new(q_lo.lo, q_hi.hi))
}

/// The Taylor series of the unimodal weight `w(s)` along the spine from the cosine series
/// `x(s) = m_1(s) . m_2(s)`, with every coefficient enclosed in [`Ivl`].
pub(crate) fn weight_series<const K: usize>(n: usize, x: [Ivl; K]) -> Option<[Ivl; K]> {
    let q_proved = q_over(n, x[0]).ok()?;
    let d: Tay<Ivl, K> = cosine_of(n, Tay::of_terms(q_proved, Ivl::from(1.0)));
    if !(d.at(1).lo > 0.0) {
        return None;
    }
    let qs = tay::invert(&Tay { c: x }, &d, q_proved);
    let ws = weight_of(qs);
    ws.c.iter().all(|c| c.is_finite()).then_some(ws.c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blend::section::form::form;

    fn eval_bern(b: &[f64], t: f64) -> f64 {
        let mut c = b.to_vec();
        for r in 1..c.len() {
            for i in 0..c.len() - r {
                c[i] = (1.0 - t) * c[i] + t * c[i + 1];
            }
        }
        c[0]
    }

    /// Evaluates the symmetric G2 section between two planes with half-angle `u` (cosine
    /// `x = cos(2 u)`) at parameter `t`, using `form(2, w)`.
    fn eval_planar_g2(w: f64, x: f64, t: f64) -> (f64, f64) {
        let tan_u = ((1.0 - x) / (1.0 + x)).sqrt();
        let f = form(2, w);
        let ww = eval_bern(&f.w, t);
        // Feet at (-1, -tan_u) and (1, -tan_u); apex at (0, 0), so c_{i,0} = c_{i,1} = F_i.
        let mut px = 0.0;
        let mut py = 0.0;
        for k in 0..=1 {
            let g0 = eval_bern(&f.g[0][k], t) / ww;
            let g1 = eval_bern(&f.g[1][k], t) / ww;
            px += -g0 + g1;
            py += -tan_u * (g0 + g1);
        }
        (px, py)
    }

    fn curvature_planar_g2(w: f64, x: f64, t: f64) -> f64 {
        let h = 1.0e-5;
        let (x0, y0) = eval_planar_g2(w, x, t);
        let (xm, ym) = eval_planar_g2(w, x, t - h);
        let (xp, yp) = eval_planar_g2(w, x, t + h);
        let dx = (xp - xm) / (2.0 * h);
        let dy = (yp - ym) / (2.0 * h);
        let ddx = (xp - 2.0 * x0 + xm) / (h * h);
        let ddy = (yp - 2.0 * y0 + ym) / (h * h);
        (dx * ddy - dy * ddx).abs() / scx_num::fmath::powf(dx * dx + dy * dy, 1.5)
    }

    #[test]
    fn unimodal_weight_solves_and_certifies_across_angles() {
        for deg in [15.0_f64, 30.0, 60.0, 90.0, 120.0, 150.0, 170.0] {
            let x = -scx_num::fmath::cos(deg.to_radians());
            let (w, proved) = unimodal_weight(2, x).expect("n=2 unimodal root exists for all x");
            assert!(
                proved.lo <= w && w <= proved.hi,
                "deg={deg}: {w} not in {proved:?}"
            );
            let q = w / (2.0 - w);
            let res = (cosine_of(2, q) - x).abs();
            assert!(res < 1.0e-13, "deg={deg}: residual {res}");
            assert!(w < 0.8, "deg={deg}: w={w}");
        }
        // Out-of-domain cosines return NoWedge.
        assert!(matches!(
            unimodal_weight(2, -1.0),
            Err(WeightFailure::NoWedge)
        ));
        assert!(matches!(
            unimodal_weight(2, 1.0),
            Err(WeightFailure::NoWedge)
        ));
    }

    #[test]
    fn unimodal_g2_section_is_flat_crowned_without_double_hump() {
        for deg in [30.0_f64, 60.0, 90.0, 120.0, 150.0] {
            let x = -scx_num::fmath::cos(deg.to_radians());
            let (w, _) = unimodal_weight(2, x).expect("root");
            let k_mid = curvature_planar_g2(w, x, 0.5);
            let k_max = (1..=100)
                .map(|i| curvature_planar_g2(w, x, 0.5 * f64::from(i) / 100.0))
                .fold(0.0_f64, f64::max);
            assert!(
                k_mid / k_max > 0.9999,
                "deg={deg}: expected unimodal crown, got k_mid/k_max = {}",
                k_mid / k_max
            );
            // Curvature rises monotonically from near-zero at the foot to the flat crown
            // peak (no double-hump overshoot).
            let samples = [0.02, 0.1, 0.2, 0.35, 0.5];
            let ks: Vec<f64> = samples
                .iter()
                .map(|&t| curvature_planar_g2(w, x, t))
                .collect();
            for pair in ks.windows(2) {
                assert!(
                    pair[1] > pair[0],
                    "deg={deg}: curvature should rise monotonically, got {ks:?}"
                );
            }
        }
    }

    #[test]
    fn unimodal_weight_series_encloses_true_derivatives() {
        // x(s) = 0.1 + 0.3 s - 0.05 s^2 on s in [-0.01, 0.01].
        let s_ivl = Ivl::new(-0.01, 0.01);
        let x0 = Ivl::from(0.1) + Ivl::from(0.3) * s_ivl - Ivl::from(0.05) * s_ivl * s_ivl;
        let x1 = Ivl::from(0.3) - Ivl::from(0.1) * s_ivl;
        let x2 = Ivl::from(-0.05);
        let series =
            weight_series::<5>(2, [x0, x1, x2, Ivl::from(0.0), Ivl::from(0.0)]).expect("series");
        let w_at = |s: f64| -> f64 {
            let x = 0.1 + 0.3 * s - 0.05 * s * s;
            unimodal_weight(2, x).expect("root").0
        };
        let h = 1.0e-5;
        let w0 = w_at(0.0);
        let dw1 = (w_at(h) - w_at(-h)) / (2.0 * h);
        let dw2 = (w_at(h) - 2.0 * w0 + w_at(-h)) / (h * h) * 0.5;
        assert!(
            series[0].lo <= w0 && w0 <= series[0].hi,
            "w0={w0} not in {:?}",
            series[0]
        );
        assert!(
            series[1].lo <= dw1 && dw1 <= series[1].hi,
            "dw1={dw1} not in {:?}",
            series[1]
        );
        assert!(
            series[2].lo <= dw2 && dw2 <= series[2].hi,
            "dw2={dw2} not in {:?}",
            series[2]
        );
    }
}
