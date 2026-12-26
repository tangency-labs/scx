// Written for solidcorex. Apache-2.0.
//! `ln_gamma`, the logarithm of the gamma function's magnitude.
//!
//! One series holds the middle: `ln Gamma(2 + z) = z B(z)` for `|z| <= 1/2`, which keeps its
//! relative accuracy at the zero at 2. `Gamma(x + 1) = x Gamma(x)` brings every other `x`
//! between -1/2 and 16 there, the factors as one or two logarithms; next to the zero at 1
//! that leaves `z B(z) - ln(1 + z)`, accurate there too. From 16 the Stirling series serves.
//! Below -1/2, among the poles and the zeros between them, the accurate phase does it all
//! (some hundred times slower).

use super::accurate;
use super::dd::{self, round_ball_or, round_or, round_scaled_or};
use super::log::{LN_1P_ERR, ln_1p_dd, ln_dd, ln_radius};
use super::tables::{HALF_LN_2PI_LESS_HALF, LN_GAMMA_2, LN_GAMMA_2_TAIL};
use crate::eft::two_sum;

/// From here `ln Gamma(x) > x (ln x - 1) > 2^1024`, which rounds to infinity.
const HUGE: f64 = 3.511119404027961e305; // 2^1015

/// From here the Stirling series.
const STIRLING: f64 = 16.0;

/// From here [`stirling`] works on `x 2^-DOWN`, as its product may overflow.
const LARGE: f64 = 8.452712498170644e270; // 2^900
const DOWN: i32 = 200;

/// Below this, `ln(1 + x)` is within `2^-109` of `x`.
const TINY: f64 = 5.551115123125783e-17; // 2^-54

/// The rounding tests' error radii (`docs/research/70-fmath-correct-rounding.md`), each at
/// least twice its bound: [`series`]'s `2^-70.5`, relative.
const SERIES_ERR: f64 = 1.6940658945086007e-21; // 2^-69
/// The double-double sums, and [`below_16`]'s product (up to 13 factors, each within
/// `2^-102`), against the size of the parts: `2^-97`.
const PARTS_ERR: f64 = 2.524354896707238e-29; // 2^-95
/// [`stirling`]'s: at 16, the worst, `ln x` within `2^-73.5` gives `2^-74.3` of the value, the
/// first term left out `2^-75.2` and the terms in doubles, within 9 units of `2^-53` of
/// `1/(360 x^3)`, `2^-75.1`; together `2^-73.2`.
const STIRLING_ERR: f64 = 2.117582368135751e-22; // 2^-72

/// `1/12` as a double-double.
const TWELFTH: (f64, f64) = (1.0 / 12.0, 4.625_929_269_271_485e-18);

/// `ln |Gamma(x)|`.
pub(super) fn ln_gamma(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    // The poles: zero, the negative integers (every double from -2^52 down) and -infinity.
    if x >= HUGE || (x <= 0.0 && x == x.floor()) {
        return f64::INFINITY;
    }
    if x == 1.0 || x == 2.0 {
        return 0.0;
    }
    if x >= STIRLING {
        return stirling(x);
    }
    if x > -0.5 {
        let (h, l, err) = below_16(x);
        return round_ball_or(h, l, err, || accurate::ln_gamma(x));
    }
    accurate::ln_gamma(x)
}

/// `B(z) = ln Gamma(2 + z) / z` for `|z| <= 1/2`, within `2^-70.5` of itself: the Taylor series,
/// its terms to `z^8` in double-double and to `z^33` in doubles. `B` rises from 0.2415 at
/// -1/2; against that the terms left out (`(zeta(n) - 1) / n |z|^(n-1)` from `n = 35`) are
/// below `2^-71.6`, and the doubles' roundings, `2 (n - 9) + 2` units of `2^-53` for the term in
/// `z^n`, below `2^-71.5`.
fn series(z: f64) -> (f64, f64) {
    let tail = LN_GAMMA_2_TAIL.iter().rev().fold(0.0, |s, b| b + z * s);
    LN_GAMMA_2
        .iter()
        .rev()
        .fold((tail, 0.0), |s, &b| dd::add(b, dd::mul(s, (z, 0.0))))
}

/// `ln |Gamma(x)|` for `-1/2 < x < 16` but 0, 1 and 2: `ln Gamma(2 + z)` and the logarithms of the
/// factors between, `z` exact in each case: the value as a double-double, and the rounding
/// test's radius. That is absolute, from each part's size, so what cancels between the parts
/// is counted.
fn below_16(x: f64) -> (f64, f64, f64) {
    let of = |z: f64| dd::mul(series(z), (z, 0.0));
    if (1.5..2.5).contains(&x) {
        let (h, l) = of(x - 2.0);
        return (h, l, SERIES_ERR * h.abs());
    }
    let (s, a, b, b_err);
    if x < 0.5 {
        // Gamma(x) = Gamma(2 + x) / (x (1 + x))
        s = of(x);
        a = neg(ln_dd(x.abs()));
        b = if x.abs() < TINY {
            (-x, 0.0)
        } else {
            neg(ln_1p_dd(x, 0.0))
        };
        b_err = LN_1P_ERR * b.0.abs();
    } else if x < 1.5 {
        // Gamma(x) = Gamma(1 + x) / x
        s = of(x - 1.0);
        a = neg(ln_dd(x));
        (b, b_err) = ((0.0, 0.0), 0.0);
    } else {
        // Gamma(x) = (x - 1) (x - 2) ... y Gamma(y), y in [1.5, 2.5)
        let mut y = x - 1.0;
        let mut product = (y, 0.0);
        while y >= 2.5 {
            y -= 1.0;
            product = dd::mul(product, (y, 0.0));
        }
        s = of(y - 2.0);
        a = ln_dd(product.0);
        // ln(p + q) = ln p + q/p, but for (q/p)^2 < 2^-104
        (b, b_err) = ((product.1 / product.0, 0.0), 0.0);
    }
    let (h, l) = dd::add(dd::add(s, a), b);
    let err = SERIES_ERR * s.0.abs()
        + ln_radius(a.0)
        + b_err
        + PARTS_ERR * (s.0.abs() + a.0.abs() + b.0.abs());
    (h, l, err)
}

fn neg((h, l): (f64, f64)) -> (f64, f64) {
    (-h, -l)
}

/// `ln Gamma(x)` for `16 <= x < 2^1015`, rounded.
fn stirling(x: f64) -> f64 {
    let accurate = || accurate::ln_gamma(x);
    if x >= LARGE {
        // The other terms are below 2^-890 of this one.
        let u = dd::add(ln_dd(x), (-1.0, 0.0));
        let (h, l) = dd::mul(u, (x * dd::pow2(-DOWN), 0.0));
        return round_scaled_or(h, l, STIRLING_ERR, DOWN, accurate);
    }
    let (h, l) = stirling_sum(x);
    round_or(h, l, STIRLING_ERR, accurate)
}

/// `ln Gamma(x)` for `16 <= x < 2^900`, within half of [`STIRLING_ERR`]:
/// `(x - 1/2) (ln x - 1) + (ln(2 pi) - 1)/2 + 1/(12 x) - 1/(360 x^3) + ...`, eight terms of the
/// series, the first of them in double-double. The first term left out, `43867/(244188 x^17)`,
/// bounds the rest.
fn stirling_sum(x: f64) -> (f64, f64) {
    let u = dd::add(ln_dd(x), (-1.0, 0.0));
    let main = dd::mul(u, two_sum(x, -0.5));
    let w = dd::recip((x, 0.0));
    let t = w.0 * w.0;
    let rest = -1.0 / 360.0
        + t * (1.0 / 1260.0
            + t * (-1.0 / 1680.0
                + t * (1.0 / 1188.0
                    + t * (-691.0 / 360_360.0 + t * (1.0 / 156.0 + t * (-3617.0 / 122_400.0))))));
    let first = dd::mul(TWELFTH, w);
    let small = dd::add(HALF_LN_2PI_LESS_HALF, (first.0, first.1 + w.0 * t * rest));
    dd::add(main, small)
}

#[cfg(test)]
mod tests {
    use super::super::big::Big;
    use super::super::fast_check::uniform;
    use super::*;
    use crate::hash::Rng;

    /// The largest `|dd / big - 1|` of `z B(z)` against 512 bits stays inside its bound.
    #[test]
    fn the_series_is_within_its_bound() {
        let mut rng = Rng::new(0x522);
        let mut most = f64::NEG_INFINITY;
        for i in 0..400 {
            let z = match i {
                0 => -0.5,
                1 => 0.5,
                _ => uniform(&mut rng, -0.5, 0.5),
            };
            // 2 + z, exactly
            let x = 2.0 + z;
            let z = x - 2.0;
            let (h, l) = dd::mul(series(z), (z, 0.0));
            let want = accurate::ln_gamma_big(x, 8);
            let got = Big::from_f64(h, 8).add(Big::from_f64(l, 8));
            let off = got.sub(want).div(want).to_f64().abs();
            most = most.max(crate::fmath::log2(off.max(1e-40)));
        }
        println!("ln Gamma(2 + z) 2^{most:.2}");
        assert!(most < -70.5, "{most}");
    }

    /// Each double-double value is within half of its rounding test's radius of the value at
    /// 512 bits: what the test needs, and random inputs alone would not show, as few lie near
    /// a halfway point.
    #[test]
    fn the_sums_are_within_half_their_radii() {
        let mut rng = Rng::new(0x533);
        let (mut below, mut above) = (0.0f64, 0.0f64);
        let of_radius = |(h, l): (f64, f64), radius: f64, x: f64| {
            let got = Big::from_f64(h, 8).add(Big::from_f64(l, 8));
            let off = got.sub(accurate::ln_gamma_big(x, 8)).to_f64().abs();
            off / radius
        };
        for i in 0..600 {
            let near = dd::pow2(-(i % 50)) * uniform(&mut rng, -0.5, 0.5);
            for x in [uniform(&mut rng, -0.5, 16.0), 1.0 + near, 2.0 + near, near] {
                if x != 0.0 && x != 1.0 && x != 2.0 {
                    let (h, l, radius) = below_16(x);
                    below = below.max(of_radius((h, l), radius, x));
                }
            }
            let far = dd::pow2(4 + (7 * i) % 896) * uniform(&mut rng, 1.0, 2.0);
            for x in [uniform(&mut rng, 16.0, 40.0), far] {
                let (h, l) = stirling_sum(x);
                above = above.max(of_radius((h, l), STIRLING_ERR * h.abs(), x));
            }
        }
        println!("of the radius: below 16 {below:.3}, from 16 {above:.3}");
        assert!(below <= 0.5 && above <= 0.5, "{below} {above}");
    }

    /// The smallest size `ln |Gamma(x)|` has at a double other than 1 and 2: at the doubles beside
    /// its zeros, for the reasons given at [`accurate::ln_gamma`].
    #[test]
    fn no_logarithm_of_gamma_is_tiny() {
        let mut least = (f64::INFINITY, 0.0);
        let mut see = |x: f64| {
            let v = accurate::ln_gamma_big(x, 8).to_f64();
            if v.abs() < least.0 {
                least = (v.abs(), x);
            }
            v
        };
        for zero in [1.0f64, 2.0] {
            see(zero.next_down());
            see(zero.next_up());
        }
        for n in 2..18 {
            let pole = f64::from(n);
            for (inside, middle) in [
                (pole.next_up(), pole + 0.5),
                ((pole + 1.0).next_down(), pole + 0.5),
            ] {
                assert!(see(-middle) < 0.0, "{middle}");
                // From above zero (else the zero lies between the pole and the first double).
                let (mut above, mut below) = (inside, middle);
                if see(-above) < 0.0 {
                    continue;
                }
                while above.to_bits().abs_diff(below.to_bits()) > 1 {
                    let x = f64::from_bits(u64::midpoint(above.to_bits(), below.to_bits()));
                    if see(-x) > 0.0 {
                        above = x;
                    } else {
                        below = x;
                    }
                }
            }
        }
        assert_eq!(least, (5.619_192_358_950_097e-17, -2.457_024_738_220_800_6));
        assert!(least.0 > dd::pow2(-54));
    }

    /// Where the sums of [`zeta_less_one`] and [`euler`] stop and the Euler-Maclaurin formula
    /// takes over, and the Bernoulli numbers `B_2` to `B_20` it uses: the first term left out
    /// is below `2^-160` of the result.
    const N: u64 = 256;
    const BERNOULLI: [(u64, u64); 10] = [
        (1, 6),
        (1, 30),
        (1, 42),
        (1, 30),
        (5, 66),
        (691, 2730),
        (7, 6),
        (3617, 510),
        (43867, 798),
        (174_611, 330),
    ];

    /// `|B_2j|`, negated for an even `j`, at 512 bits.
    fn bernoulli(j: usize) -> Big {
        let (n, d) = BERNOULLI[j - 1];
        Big::from_u64(n, 8)
            .div_small(d)
            .with_sign(j.is_multiple_of(2))
    }

    /// `k^-n` at 512 bits.
    fn inverse_power(k: u64, n: u64) -> Big {
        (0..n).fold(accurate::one(8), |v, _| v.div_small(k))
    }

    /// `zeta(n) - 1 = 2^-n + 3^-n + ...`.
    fn zeta_less_one(n: u64) -> Big {
        let mut sum = (2..N).fold(Big::zero(8), |s, k| s.add(inverse_power(k, n)));
        sum = sum.add(inverse_power(N, n - 1).div_small(n - 1));
        sum = sum.add(inverse_power(N, n).mul_pow2(-1));
        // n (n + 1) ... (n + 2j - 2) / (2j)! N^(1 - n - 2j)
        let mut factor = inverse_power(N, n + 1).mul_small(n).mul_pow2(-1);
        for j in 1..=BERNOULLI.len() {
            sum = sum.add(factor.mul(bernoulli(j)));
            let (j, two_j) = (j as u64, 2 * j as u64);
            factor = factor.mul_small(n + two_j - 1).mul_small(n + two_j);
            factor = factor.div_small(two_j + 1).div_small(2 * (j + 1));
            factor = factor.div_small(N).div_small(N);
        }
        sum
    }

    /// Euler's constant: `1 + 1/2 + ... + 1/(N - 1) + 1/(2 N) - ln N + B_2/(2 N^2) + ...`.
    fn euler() -> Big {
        let mut sum = (1..N).fold(Big::zero(8), |s, k| s.add(inverse_power(k, 1)));
        sum = sum.add(inverse_power(N, 1).mul_pow2(-1));
        sum = sum.sub(accurate::ln_big(N as f64, 8));
        for j in 1..=BERNOULLI.len() {
            let two_j = 2 * j as u64;
            sum = sum.add(bernoulli(j).mul(inverse_power(N, two_j)).div_small(two_j));
        }
        sum
    }

    /// The tables, recomputed at 512 bits: `1 - gamma`, `(-1)^n (zeta(n) - 1) / n` for `n` from
    /// 2, and `ln(2 pi)/2 - 1/2 = ln Gamma(1/2) + ln(2)/2 - 1/2`, as `Gamma(1/2) = sqrt(pi)`.
    #[test]
    fn the_tables_are_what_they_say() {
        let pair = |v: Big| {
            let hi = v.to_f64();
            (hi, v.sub(Big::from_f64(hi, 8)).to_f64())
        };
        let one = accurate::one(8);
        for i in 0..LN_GAMMA_2.len() + LN_GAMMA_2_TAIL.len() {
            let n = i as u64 + 1;
            let want = if i == 0 {
                one.sub(euler())
            } else {
                zeta_less_one(n).div_small(n).with_sign(n % 2 == 1)
            };
            if let Some(&got) = LN_GAMMA_2.get(i) {
                assert_eq!(got, pair(want), "{i}");
            } else {
                assert_eq!(LN_GAMMA_2_TAIL[i - LN_GAMMA_2.len()], want.to_f64(), "{i}");
            }
        }
        let half_ln_pi = accurate::ln_gamma_big(0.5, 8);
        let half_ln_2 = accurate::ln_big(2.0, 8).mul_pow2(-1);
        let want = half_ln_pi.add(half_ln_2).sub(one.mul_pow2(-1));
        assert_eq!(HALF_LN_2PI_LESS_HALF, pair(want));
    }
}
