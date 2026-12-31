// Written for solidcorex. Apache-2.0.
//! `erfc`, the complementary error function `2/sqrt(pi) int_x^inf e^(-t^2) dt`.
//!
//! Below 1/2 in size, `1 - erf x` with `erf`'s Taylor series. From there `erfc a = e^(-a^2) G(a)`
//! with `G(a) = e^(a^2) erfc a`, which falls slowly from 0.62 to 0.02: its Taylor series at the
//! centre of each quarter of a binade, times the double-double exponential at the exact `a^2`.
//! For `x < 0`, `2 - erfc |x|`.
//!
//! The code here follows a version with a proof (research note 70, section 4.2b, says where it is
//! and what it covers), so the names, the expressions and the order of the operations stay as they
//! are. Each value that [`erfc_phases`] gives is the double nearest to the true value. For the
//! other arguments, the last phase in `accurate` has a proof too.

use super::accurate;
use super::dd::{self, round_if, round_scaled_if};
use super::exp::exp_core;
use super::tables::{ERF, ERF_TAIL, ERFCX};
use crate::eft::two_prod;

/// Up to this magnitude `erfc x = 1 - 1.13 x + ...` rounds to 1: it lies above
/// `1 - 2^-54.8`, and 1's neighbours are `2^-53` below it and `2^-52` above.
const TINY: f64 = 2.7755575615628914e-17; // 2^-55

/// Below this, `erf`'s series; from here on, the exponential.
const SERIES: f64 = 0.5;

/// Below this, `erfc x = 2 - erfc |x|` rounds to 2: `erfc 6 < 2^-55`, and 2's neighbour
/// below is `2^-52` away.
const TWO: f64 = -6.0;

/// Above this, `erfc x < 2^-1080`, which rounds to 0.
const ZERO: f64 = 27.3;

/// The rounding test's error radii (`docs/research/70-fmath-correct-rounding.md`), each at
/// least twice its bound.
///
/// `erf a` from the series is within `2^-72 a`, and `1 -+ erf a` is not below 0.47.
const SERIES_ERR: f64 = 8.470329472543003e-22; // 2^-70
/// `G` is within `2^-70` ([`scaled`]) and `e^(-a^2)` within `2^-68.4`, of their own size:
/// just above `2^-68` together.
const TAIL_ERR: f64 = 1.3552527156068805e-20; // 2^-66
/// `2 - erfc a` for `a >= 1/2`: `erfc a < 0.81` carries the same error to a value above 1.19.
const REFLECTED_ERR: f64 = 6.776263578034403e-21; // 2^-67

/// `erfc x`.
pub(super) fn erfc(x: f64) -> f64 {
    match erfc_phases(x) {
        Some(r) => r,
        None => accurate::erfc(x),
    }
}

/// [`erfc`], with `None` where it needs the multi-precision phase.
#[inline]
fn erfc_phases(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    if x > ZERO {
        return Some(0.0);
    }
    if x < TWO {
        return Some(2.0);
    }
    let a = x.abs();
    if a <= TINY {
        return Some(1.0);
    }
    if a < SERIES {
        let (h, l) = dd::mul(erf_ratio(a), (-x, 0.0));
        let (h, l) = dd::add((1.0, 0.0), (h, l));
        return round_if(h, l, SERIES_ERR);
    }
    let (p, e) = two_prod(a, a);
    let (gauss, m) = exp_core(-p, -e);
    let (h, l) = dd::mul(gauss, scaled(a));
    if x > 0.0 {
        return round_scaled_if(h, l, TAIL_ERR, m);
    }
    // a <= 6, so e^(-a^2) > 2^-52.
    let s = dd::pow2(m);
    let (h, l) = dd::add((2.0, 0.0), (-h * s, -l * s));
    round_if(h, l, REFLECTED_ERR)
}

/// `erf(a) / a` for `0 < a <= 1/2`: the terms to `a^8` in double-double, those to `a^28` in
/// doubles.
#[expect(
    clippy::indexing_slicing,
    reason = "the loops stay as in the version with a proof, which covers each index"
)]
fn erf_ratio(a: f64) -> (f64, f64) {
    let t = two_prod(a, a);
    let mut tail = 0.0;
    let mut k = ERF_TAIL.len();
    while k > 0 {
        k -= 1;
        let c = ERF_TAIL[k];
        tail = c + t.0 * tail;
    }
    let mut s = (tail, 0.0);
    let mut k = ERF.len();
    while k > 0 {
        k -= 1;
        let (c, d) = ERF[k];
        s = dd::add((c, d), dd::mul(s, t));
    }
    s
}

/// `G(a) = e^(a^2) erfc a` for `1/2 <= a < 28`, within `2^-70` of itself.
///
/// The top bits of `a` pick its quarter of a binade `[2^e (1 + q/4), 2^e (1 + (q + 1)/4))`,
/// with centre `c`; `h = a - c` is exact and `|h| <= 2^e / 8`. The terms to `h^5` are summed in
/// double-double, those to `h^22` in doubles. The bound holds for each of the 23 intervals:
///
/// - `G(a) = 2/sqrt(pi) int_0^inf e^(-s^2 - 2 a s) ds`, so its derivatives alternate in sign and fall
///   in size as `a` grows. The rest of the series is then at most the rest at the interval's lower
///   end. There all terms are positive, so the proof takes `G` less the sum of the terms.
/// - The proof adds the rounding errors of Horner's rule, step by step, for each row of the table.
#[expect(
    clippy::indexing_slicing,
    reason = "the loops stay as in the version with a proof, which covers each index"
)]
fn scaled(a: f64) -> (f64, f64) {
    let quarter = a.to_bits() >> 50;
    let c = f64::from_bits((quarter << 50) | (1 << 49));
    let h = a - c;
    // 1/2 is quarter 0: its biased exponent is 1022.
    let Some((lead, tail)) = ERFCX.get((quarter as usize).wrapping_sub(4 * 1022)) else {
        return (f64::NAN, 0.0);
    };
    let mut low = 0.0;
    let mut k = tail.len();
    while k > 0 {
        k -= 1;
        let g = tail[k];
        low = g + h * low;
    }
    let mut s = (low, 0.0);
    let mut k = lead.len();
    while k > 0 {
        k -= 1;
        let (g, d) = lead[k];
        s = dd::add((g, d), dd::mul(s, (h, 0.0)));
    }
    s
}

#[cfg(test)]
mod tests {
    use super::super::big::Big;
    use super::super::fast_check::uniform;
    use super::*;
    use scx_base::hash::Rng;

    /// The largest `|dd / big - 1|` over 1,500 inputs a range against 512 bits, as a power
    /// of two, stays inside each stated bound.
    #[test]
    fn the_double_double_path_is_within_its_bounds() {
        let mut rng = Rng::new(0x522);
        let off = |(h, l): (f64, f64), want: Big| {
            let got = Big::from_f64(h, 8).add(Big::from_f64(l, 8));
            crate::fmath::log2(got.sub(want).div(want).to_f64().abs().max(1e-40))
        };
        let (mut series, mut tail) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for i in 0..1500 {
            let a = uniform(&mut rng, 1e-9, 0.5);
            let erf = accurate::erf_series(a, 8);
            series = series.max(off(dd::mul(erf_ratio(a), (a, 0.0)), erf));
            // every interval in turn, its ends included
            let q = 2044 * 2 + i % 23;
            let lo = f64::from_bits(q << 50);
            let hi = f64::from_bits((q + 1) << 50).next_down();
            let a = match i / 23 {
                0 => lo,
                1 => hi,
                _ => uniform(&mut rng, lo, hi),
            };
            let x = Big::from_f64(a, 8);
            let g = accurate::erfc_big(a, 8).mul(accurate::exp_big(x.mul(x), 8));
            tail = tail.max(off(scaled(a), g));
        }
        println!("erf series 2^{series:.2}, G 2^{tail:.2}");
        assert!(series < -71.9, "{series}");
        assert!(tail < -68.9, "{tail}");
    }

    /// `e^(-a^2) G(a)` is within half of [`TAIL_ERR`] of `erfc a` at 512 bits, the subnormal
    /// results included.
    #[test]
    fn the_product_is_within_half_its_radius() {
        let mut rng = Rng::new(0x533);
        let mut most = 0.0f64;
        for i in 0..1500 {
            let top = if i % 2 == 0 { 3.0 } else { ZERO };
            let a = uniform(&mut rng, SERIES, top);
            let (p, e) = two_prod(a, a);
            let (gauss, m) = exp_core(-p, -e);
            let (h, l) = dd::mul(gauss, scaled(a));
            let got = Big::from_f64(h, 8).add(Big::from_f64(l, 8));
            let want = accurate::erfc_big(a, 8).mul_pow2(-i64::from(m));
            let off = got.sub(want).div(want).to_f64().abs();
            most = most.max(off / TAIL_ERR);
        }
        println!("of the radius: {most:.3}");
        assert!(most <= 0.5, "{most}");
    }

    /// At the edges of each range and of each quarter of a binade, [`erfc`] has the bits of the last
    /// phase alone. That phase takes no 0 and nothing from 28.
    #[test]
    fn the_edges_agree_with_the_last_phase() {
        let mut edges = vec![TINY, SERIES, -TWO, 26.543, 27.226, ZERO];
        edges.extend((0..23).map(|q| f64::from_bits((4 * 1022 + q) << 50)));
        let mut decided = 0;
        for b in edges {
            for a in [b.next_down(), b, b.next_up()] {
                for x in [a, -a] {
                    let want = accurate::erfc(x);
                    assert_eq!(erfc(x).to_bits(), want.to_bits(), "{x:e}");
                    if let Some(r) = erfc_phases(x) {
                        decided += 1;
                        assert_eq!(r.to_bits(), want.to_bits(), "{x:e}");
                    }
                }
            }
        }
        // The last phase alone would also pass the first comparison.
        assert!(decided > 150, "{decided}");
    }

    /// `erf`'s series, recomputed at 512 bits: `c_k = 2/sqrt(pi) (-1)^k / (k! (2k + 1))`.
    #[test]
    fn the_series_of_erf_is_its_taylor_series() {
        let mut over_factorial = accurate::two_over_sqrt_pi(8);
        for k in 0..ERF.len() + ERF_TAIL.len() {
            if k > 0 {
                over_factorial = over_factorial.div_small(k as u64).neg();
            }
            let c = over_factorial.div_small(2 * k as u64 + 1);
            let hi = c.to_f64();
            if let Some(&pair) = ERF.get(k) {
                assert_eq!(pair, (hi, c.sub(Big::from_f64(hi, 8)).to_f64()), "{k}");
            } else {
                assert_eq!(ERF_TAIL[k - ERF.len()], hi, "{k}");
            }
        }
    }

    /// Every row of the table is the Taylor series at its centre, recomputed at 512 bits:
    /// `g_1 = 2 c g_0 - 2/sqrt(pi)` and `(k + 1) g_(k+1) = 2 c g_k + 2 g_(k-1)`, from
    /// `G' = 2 x G - 2/sqrt(pi)`.
    #[test]
    fn the_table_is_the_taylor_series() {
        let two_over_root_pi = accurate::two_over_sqrt_pi(8);
        for (i, (lead, tail)) in ERFCX.iter().enumerate() {
            let c = f64::from_bits(((4 * 1022 + i as u64) << 50) | (1 << 49));
            let x = Big::from_f64(c, 8);
            let mut g = accurate::erfc_big(c, 8).mul(accurate::exp_big(x.mul(x), 8));
            let mut before = two_over_root_pi.neg().mul_pow2(-1);
            for k in 0..23u64 {
                let hi = g.to_f64();
                if let Some(&(h, l)) = lead.get(k as usize) {
                    assert_eq!(
                        (h, l),
                        (hi, g.sub(Big::from_f64(hi, 8)).to_f64()),
                        "{c} {k}"
                    );
                } else {
                    assert_eq!(tail[k as usize - 6], hi, "{c} {k}");
                }
                let next = x.mul(g).add(before).mul_pow2(1).div_small(k + 1);
                (before, g) = (g, next);
            }
        }
    }
}
