// Written for solidcorex. Apache-2.0.
//! `ln_gamma`, the logarithm of the gamma function's magnitude.
//!
//! One series holds the middle: `ln Gamma(2 + z) = z B(z)` for `|z| <= 1/2`, which keeps its
//! relative accuracy at the zero at 2. `Gamma(x + 1) = x Gamma(x)` brings every other `x`
//! between -1/2 and 16 there, the factors as one or two logarithms; next to the zero at 1
//! that leaves `z B(z) - ln(1 + z)`, accurate there too. From 16 the Stirling series serves.
//! Below -1/2, among the poles and the zeros between them, the accurate phase does it all
//! (some hundred times slower).
//!
//! The code here follows a version with a proof (research note 70, section 4.2b, says where it is
//! and what it covers), so the names, the expressions and the order of the operations stay as they
//! are. Each value of a double-double phase is the double nearest to the true value. The last
//! phase in `accurate` has a proof too.

use super::accurate;
use super::dd::{self, at, round_if, round_scaled_if};
use super::log::{LN_1P_ERR, ln_1p_dd, ln_dd, ln_radius};
use super::tables::{HALF_LN_2PI_LESS_HALF, LN_GAMMA_2, LN_GAMMA_2_TAIL};
use crate::eft::two_sum;

/// From here `ln Gamma(x) > x (ln x - 1) > 2^1024`, which rounds to infinity.
const HUGE: f64 = 3.511119404027961e305; // 2^1015

/// From here the Stirling series.
const STIRLING: f64 = 16.0;

/// From here [`stirling`] works on `x 2^-DOWN`, as its product may overflow.
const LARGE: f64 = f64::from_bits(0x7830_0000_0000_0000); // 2^900
const DOWN: i32 = 200;

/// Below this, `ln(1 + x)` is within `2^-109` of `x`.
const TINY: f64 = 5.551115123125783e-17; // 2^-54

/// The rounding tests' error radii (`docs/research/70-fmath-correct-rounding.md`), each at
/// least twice its bound, but for [`STIRLING_ERR`]: [`series`]'s `2^-70.5`, relative.
const SERIES_ERR: f64 = 1.6940658945086007e-21; // 2^-69
/// The double-double sums, and [`below_16`]'s product (up to 13 factors, each within
/// `2^-102`), against the size of the parts: `2^-97`.
const PARTS_ERR: f64 = 2.524354896707238e-29; // 2^-95
/// [`stirling`]'s. This radius is less than twice the proved bound. 16 is the worst argument.
/// There the parts are, in units of `2^-76` of the value: `ln x`, within `2^-72.76`, gives 5.3,
/// the first term left out gives 1.7, and the terms in doubles give 5.5 at most. Together they
/// are below 14 units, which is 7/8 of the radius. The rounding test is safe up to that part.
const STIRLING_ERR: f64 = f64::from_bits(0x3b70_0000_0000_0000); // 2^-72

/// `1/12` as a double-double.
const TWELFTH: (f64, f64) = (
    f64::from_bits(0x3fb5_5555_5555_5555),
    f64::from_bits(0x3c55_5555_5555_5555),
);
/// The next coefficients of the Stirling series: `-1/360`, `1/1260`, `-1/1680`, `1/1188`,
/// `-691/360360`, `1/156` and `-3617/122400`.
const REST_0: f64 = f64::from_bits(0xbf66_c16c_16c1_6c17);
const REST_1: f64 = f64::from_bits(0x3f4a_01a0_1a01_a01a);
const REST_2: f64 = f64::from_bits(0xbf43_8138_1381_3814);
const REST_3: f64 = f64::from_bits(0x3f4b_951e_2b18_ff23);
const REST_4: f64 = f64::from_bits(0xbf5f_6ab0_d999_3c7d);
const REST_5: f64 = f64::from_bits(0x3f7a_41a4_1a41_a41a);
const REST_6: f64 = f64::from_bits(0xbf9e_4286_cb0f_5398);
const MINUS_ONE: f64 = -1.0;
const MINUS_HALF: f64 = -0.5;
const ZERO: f64 = 0.0;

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
        return match dd::round_ball(h, l, err) {
            Some(v) => v,
            None => accurate::ln_gamma(x),
        };
    }
    accurate::ln_gamma(x)
}

/// `B(z) = ln Gamma(2 + z) / z` for `|z| <= 1/2`, within `2^-70.5` of itself: the Taylor series,
/// its terms to `z^8` in double-double and to `z^33` in doubles. `B` rises from 0.2415 at
/// -1/2; against that the terms left out (`(zeta(n) - 1) / n |z|^(n-1)` from `n = 35`) are
/// below `2^-71.6`, and the doubles' roundings, `2 (n - 9) + 2` units of `2^-53` for the term in
/// `z^n`, below `2^-71.5`.
fn series(z: f64) -> (f64, f64) {
    let mut tail = 0.0;
    let mut i = LN_GAMMA_2_TAIL.len();
    while i > 0 {
        i -= 1;
        tail = f64::from_bits(at(&LN_GAMMA_2_TAIL, i)) + z * tail;
    }
    let mut sum = (tail, 0.0);
    let mut n = LN_GAMMA_2.len();
    while n > 0 {
        n -= 1;
        sum = with_term(n, sum, z);
    }
    sum
}

/// `b_n + z sum`, with `b_n` from [`LN_GAMMA_2`].
#[inline]
fn with_term(n: usize, sum: (f64, f64), z: f64) -> (f64, f64) {
    let (high, low) = at(&LN_GAMMA_2, n);
    dd::add((high, low), dd::mul(sum, (z, 0.0)))
}

/// `ln Gamma(2 + z)` for `|z| <= 1/2`.
#[inline]
fn near_2(z: f64) -> (f64, f64) {
    dd::mul(series(z), (z, 0.0))
}

/// `ln |Gamma(x)|` for `-1/2 < x < 16` but 0, 1 and 2: `ln Gamma(2 + z)` and the logarithms of the
/// factors between, `z` exact in each case: the value as a double-double, and the rounding
/// test's radius. That is absolute, from each part's size, so what cancels between the parts
/// is counted.
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
fn below_16(x: f64) -> (f64, f64, f64) {
    if 1.5 <= x && x < 2.5 {
        let (h, l) = near_2(x - 2.0);
        return (h, l, SERIES_ERR * h.abs());
    }
    if x < 0.5 {
        // Gamma(x) = Gamma(2 + x) / (x (1 + x))
        let b = if x.abs() < TINY {
            (-x, 0.0)
        } else {
            neg(ln_1p_dd(x, 0.0))
        };
        return joined(near_2(x), neg(ln_dd(x.abs())), b, LN_1P_ERR * b.0.abs());
    }
    if x < 1.5 {
        // Gamma(x) = Gamma(1 + x) / x
        return joined(near_2(x - 1.0), neg(ln_dd(x)), (0.0, 0.0), 0.0);
    }
    let (y, product) = lowered(x);
    // ln(p + q) = ln p + q/p, but for (q/p)^2 < 2^-104
    joined(
        near_2(y - 2.0),
        ln_dd(product.0),
        (product.1 / product.0, 0.0),
        0.0,
    )
}

/// `y` in `[1.5, 2.5)` and the product with `Gamma(x) = (x - 1) (x - 2) ... y Gamma(y)`.
#[inline]
fn lowered(x: f64) -> (f64, (f64, f64)) {
    let mut y = x - 1.0;
    let mut product = (y, 0.0);
    while y >= 2.5 {
        y -= 1.0;
        product = dd::mul(product, (y, 0.0));
    }
    (y, product)
}

/// The sum of the three parts, and the radius from the size of each.
#[inline]
fn joined(s: (f64, f64), a: (f64, f64), b: (f64, f64), b_err: f64) -> (f64, f64, f64) {
    let (h, l) = dd::add(dd::add(s, a), b);
    let err = SERIES_ERR * s.0.abs()
        + ln_radius(a.0)
        + b_err
        + PARTS_ERR * (s.0.abs() + a.0.abs() + b.0.abs());
    (h, l, err)
}

#[inline]
fn neg(v: (f64, f64)) -> (f64, f64) {
    (-v.0, -v.1)
}

/// `ln Gamma(x)` for `16 <= x < 2^1015`, rounded.
fn stirling(x: f64) -> f64 {
    match stirling_phase(x) {
        Some(v) => v,
        None => accurate::ln_gamma(x),
    }
}

/// [`stirling`], with `None` where the rounding test needs the accurate phase.
#[inline]
fn stirling_phase(x: f64) -> Option<f64> {
    if x >= LARGE {
        let (h, l) = stirling_large(x);
        return round_scaled_if(h, l, STIRLING_ERR, DOWN);
    }
    let (h, l) = stirling_sum(x);
    round_if(h, l, STIRLING_ERR)
}

/// `x (ln x - 1) 2^-DOWN` for `x >= 2^900`. The other terms of `ln Gamma(x)` are below `2^-890`
/// of this one.
#[inline]
fn stirling_large(x: f64) -> (f64, f64) {
    let u = dd::add(ln_dd(x), (MINUS_ONE, ZERO));
    dd::mul(u, (x * dd::pow2(-DOWN), ZERO))
}

/// `ln Gamma(x)` for `16 <= x < 2^900`, within 7/8 of [`STIRLING_ERR`]:
/// `(x - 1/2) (ln x - 1) + (ln(2 pi) - 1)/2 + 1/(12 x) - 1/(360 x^3) + ...`, eight terms of the
/// series, the first of them in double-double. The first term left out, `43867/(244188 x^17)`,
/// bounds the rest.
fn stirling_sum(x: f64) -> (f64, f64) {
    let u = dd::add(ln_dd(x), (MINUS_ONE, ZERO));
    let main = dd::mul(u, two_sum(x, MINUS_HALF));
    let w = dd::recip((x, ZERO));
    let t = w.0 * w.0;
    let rest = REST_0
        + t * (REST_1 + t * (REST_2 + t * (REST_3 + t * (REST_4 + t * (REST_5 + t * REST_6)))));
    let first = dd::mul(TWELFTH, w);
    let small = dd::add(HALF_LN_2PI_LESS_HALF, (first.0, first.1 + w.0 * t * rest));
    dd::add(main, small)
}

#[cfg(test)]
mod tests {
    use super::super::big::Big;
    use super::super::fast_check::uniform;
    use super::*;
    use scx_base::hash::Rng;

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
                let got = f64::from_bits(LN_GAMMA_2_TAIL[i - LN_GAMMA_2.len()]);
                assert_eq!(got, want.to_f64(), "{i}");
            }
        }
        let half_ln_pi = accurate::ln_gamma_big(0.5, 8);
        let half_ln_2 = accurate::ln_big(2.0, 8).mul_pow2(-1);
        let want = half_ln_pi.add(half_ln_2).sub(one.mul_pow2(-1));
        assert_eq!(HALF_LN_2PI_LESS_HALF, pair(want));
    }
}
