// Written for solidcorex. Apache-2.0.
//! `powf`, and the rare path of `powi`, whose fast path is in `whole_power`. All of them follow a
//! version with a proof: research note 70, section 4.6, says where it is and what it covers.
//!
//! # The fast path of `powf`
//!
//! [`powf`] first tries [`fast_power`], which joins the fast paths of `ln` and `exp`. MEASURED
//! 2026-12-26, off the repository, on a Ryzen 9 3900X, one core pinned, before and after:
//! 59 ns and 26 ns for `x` in `[0, 10]` and `y` in `[-10, 10]` (wasm32: 88 ns and 36 ns). `y = 0`
//! and `x = 1` have their result at once, in 3 ns (before: 2 ns). The same section has the times
//! where the fast path gives nothing, and the time of the slowest calls. The figures for `powf`
//! in the docs of `fmath` are of the function before.

use super::accurate;
use super::dd::{self, pow2, round_scaled_if};
use super::exp::{exp_core, fast_exp};
use super::log::{fast_ln, ln_dd};
use crate::eft::{fast_two_sum, two_prod, two_prod_err};

/// `2^-400` and `2^400`, the band [`powi_rare`] keeps its running products in.
const BELOW: f64 = 3.8725919148493183e-121;
const ABOVE: f64 = 2.5822498780869086e120;

/// `x^n` by squaring, the running products kept as double-doubles with their exponents
/// apart, so nothing overflows or underflows before the one final rounding, which is
/// tested ([`powi_err`]) before the multi-precision fallback. `x` is not a NaN, and `n` is
/// not 0: `whole_power::powi` has these cases.
#[cold]
#[inline(never)]
pub(super) fn powi_rare(x: f64, n: i32) -> f64 {
    let below = x.is_sign_negative() && n & 1 == 1;
    let a = x.abs();
    if a == 0.0 || a == f64::INFINITY {
        let big = (a == 0.0) == (n < 0);
        return signed(if big { f64::INFINITY } else { 0.0 }, below);
    }
    let r = match powi_phase(a, n) {
        Some(v) => v,
        None => accurate::powi(x, n),
    };
    signed(r, below)
}

/// `-r` if `below`, else `r`.
#[inline]
fn signed(r: f64, below: bool) -> f64 {
    if below { -r } else { r }
}

/// `a^n` rounded, for a finite positive `a` and a nonzero `n`, where the rounding test passes.
#[inline]
fn powi_phase(a: f64, n: i32) -> Option<f64> {
    let (p, pe) = raised(a, n.unsigned_abs());
    // 1/(p 2^pe), with 1/p near the band
    let (v, e) = if n < 0 { (dd::recip(p), -pe) } else { (p, pe) };
    // v.0 is between 2^-401 and 2^401.
    if e > 2000 {
        return Some(f64::INFINITY);
    }
    if e < -2000 {
        return Some(0.0);
    }
    round_scaled_if(v.0, v.1, powi_err(n), e as i32)
}

/// `a^count` as `(v, e)` for `(v.0 + v.1) 2^e`, for a finite positive `a`.
#[inline]
fn raised(a: f64, count: u32) -> ((f64, f64), i64) {
    // a = m 2^e with m in [1, 2), exactly (also for e = 1023 and the subnormals).
    let mut base = (dd::mantissa(a), 0.0);
    let mut base_e = i64::from(dd::exponent(a));
    let mut acc = (1.0, 0.0);
    let mut acc_e = 0i64;
    let mut k = count;
    while k > 0 {
        if k & 1 == 1 {
            let (v, e) = in_band(dd::mul(acc, base), acc_e + base_e);
            acc = v;
            acc_e = e;
        }
        k >>= 1;
        if k > 0 {
            let (v, e) = in_band(dd::mul(base, base), 2 * base_e);
            base = v;
            base_e = e;
        }
    }
    (acc, acc_e)
}

/// `(v, e)` with `v.0` in `[2^-400, 2^400]`: a pair outside moves to `[1, 2)`, exactly. So a
/// product of two such pairs stays far inside the normal range.
#[inline]
fn in_band(v: (f64, f64), e: i64) -> ((f64, f64), i64) {
    if BELOW <= v.0 && v.0 <= ABOVE {
        return (v, e);
    }
    let s = dd::exponent(v.0);
    let p = pow2(-s);
    ((v.0 * p, v.1 * p), e + i64::from(s))
}

/// The relative error radius of [`powi_phase`]'s double-double, for its proved bound of
/// `(|n| + 1) (2^-103 + 2^-142)`; the test accepts 7/8 of the radius. Each [`dd::mul`] of
/// normalised pairs is within `2^-103 + 2^-143` (the dropped `lo lo` and five roundings of terms
/// below `2^-52` of the product), and the renormalisations are exact. Squaring doubles a relative
/// error, so the `j`-th square of the exact `x` is within `2^j - 1` such errors; the products of
/// those for the set bits of `|n|`, one multiplication each, sum to at most `|n|`, and the
/// reciprocal adds one more.
fn powi_err(n: i32) -> f64 {
    let size = f64::from(n.unsigned_abs());
    (size + 1.0) * 1.972_152_263_052_529_5e-31 // 2^-102
}

/// Whether a finite `y` is an integer.
#[inline]
fn is_whole(y: f64) -> bool {
    y.trunc() == y
}

/// Whether an integer `y` that is not 0 is odd: `y / 2` is exact, and is no integer.
#[inline]
fn is_odd(y: f64) -> bool {
    let half = y * 0.5;
    !is_whole(half)
}

// The estimate of `fast_power` has the form of `pow_t` and `fast_pow_near` in Fushimi
// (https://github.com/mattiasgronlund/fushimi, commit 2a14f1be, `src/dyadic/pow.rs`), with
// `fast_ln` as its logarithm. The upper limit and the rounding test are not Fushimi's. A value
// that `fast_power` returns is `x^y` rounded to nearest, ties to even, with a proof.

const ONE: f64 = 1.0;
/// `2^-60` and 700: between these, `|y ln x|` is in the range of [`fast_power`].
const LEAST_POWER: f64 = f64::from_bits(0x3c30_0000_0000_0000);
const MOST_POWER: f64 = 700.0;
/// The margin of the rounding test is `1 + BASE + SLOPE |y ln x|`: `2^-12` and `1.25 2^-12`.
const BASE: f64 = f64::from_bits(0x3f30_0000_0000_0000);
const SLOPE: f64 = f64::from_bits(0x3f34_0000_0000_0000);

/// `x^y` for a normal `x` above 0 where the rounding test passes, else `None`: `e^(y ln x)` from
/// the estimates of `ln` and `exp`. The error of the logarithm grows with `|y ln x|`, and so does
/// the margin of the test.
///
/// The limits of `size` come before [`two_prod_err`]. `h` is the logarithm of a normal number
/// that is not 1, so `|h|` is in `[2^-54, 2^10]`. Then `y` is a normal number below `2^64`, and
/// the factors and their product lie in the range that [`two_prod_err`] asks for.
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the comparisons stay as in the copy that is proved"
)]
fn fast_power(x: f64, y: f64) -> Option<f64> {
    if f64::MIN_POSITIVE <= x && x <= f64::MAX {
        let (h, l) = fast_ln(x.to_bits());
        let z = y * h;
        let size = z.abs();
        if LEAST_POWER <= size
            && size <= MOST_POWER
            && let Some((a, b, e)) = fast_exp(z, two_prod_err(y, h, z) + y * l)
            && a + b * (ONE + (BASE + SLOPE * size)) == a
        {
            return Some(a * pow2(e));
        }
    }
    None
}

/// `x^y`, with C99's special values: 1 at once for `y = 0` and for `x = 1`, else that of
/// [`fast_power`], else [`powf_rare`].
#[inline]
pub(super) fn powf(x: f64, y: f64) -> f64 {
    if y == 0.0 || x == 1.0 {
        return 1.0;
    }
    if let Some(v) = fast_power(x, y) {
        return v;
    }
    powf_rare(x, y)
}

/// [`powf`] where [`fast_power`] gives nothing: C99's special values, the double-double phase,
/// else `accurate::pow`.
#[cold]
#[inline(never)]
fn powf_rare(x: f64, y: f64) -> f64 {
    if let Some(v) = special_power(x, y) {
        return v;
    }
    // Here y is whole if x is below 0.
    let below = x < 0.0 && is_odd(y);
    let a = x.abs();
    let r = match powf_phase(a, y) {
        Some(v) => v,
        None => accurate::pow(x, y),
    };
    signed(r, below)
}

/// C99's special values. `None` for finite `x` and `y` that are not 0, with a whole `y` if `x` is
/// below 0.
#[inline]
fn special_power(x: f64, y: f64) -> Option<f64> {
    if y == 0.0 || x == 1.0 {
        return Some(1.0);
    }
    if x.is_nan() || y.is_nan() {
        return Some(f64::NAN);
    }
    let a = x.abs();
    if y.abs() == f64::INFINITY {
        return Some(if a == 1.0 {
            1.0
        } else if (a < 1.0) == (y > 0.0) {
            0.0
        } else {
            f64::INFINITY
        });
    }
    if a == 0.0 || a == f64::INFINITY {
        let big = (a == 0.0) == (y < 0.0);
        let below = x.is_sign_negative() && is_whole(y) && is_odd(y);
        return Some(signed(if big { f64::INFINITY } else { 0.0 }, below));
    }
    if x < 0.0 && !is_whole(y) {
        return Some(f64::NAN);
    }
    None
}

/// `a^y` rounded, for a finite positive `a` and a finite nonzero `y`, where the rounding test
/// passes: z = y ln(a) as a double-double, then e^z.
#[inline]
fn powf_phase(a: f64, y: f64) -> Option<f64> {
    let (lh, ll) = ln_dd(a);
    // Range first, so no product below overflows: e^710 > MAX and e^-746 < 2^-1075.
    let z = y * lh;
    if z > 710.0 {
        return Some(f64::INFINITY);
    }
    if z < -746.0 {
        return Some(0.0);
    }
    let (p, pe) = two_prod(y, lh);
    let (zh, zl) = fast_two_sum(p, pe + y * ll);
    let ((h, l), m) = exp_core(zh, zl);
    // exp_core is within 3 2^-70, relative. The absolute error of z is a relative one of e^z:
    // that of ln_dd, at most 9.4 2^-76 (2^-72.76), times |y|, and z's own roundings, below 2^-90.
    let err = POW_ERR + POW_ERR_LN * y.abs();
    if err > POW_ERR_MAX {
        return pow_wide(y, lh, zh, h, l, m);
    }
    round_scaled_if(h, l, err, m)
}

/// [`powf_phase`] for `|y|` above about `2^15.5`, where the absolute bound on `ln_dd` is weak.
/// Near 1 (`|ln a| < 2^-9`) the error of `ln_dd` is at most `2.4 2^-53 |ln a|^3 + 2^-75 |ln a|`,
/// below `2^-69.69 |ln a|`, so that of `z` is within `2^-69.69 |z|`.
///
/// Elsewhere the error `d` is large. With the radius `r`, the test accepts an error of
/// `r / (1 + 2^54 r)`, which is 7/8 of a small `r`, but only 4/5 of `2^-56`. So the radius here is
/// `d (1 + 4/3 2^54 d)`, which is enough for each `d` up to `2^-56`.
#[cold]
#[inline(never)]
fn pow_wide(y: f64, lh: f64, zh: f64, h: f64, l: f64, m: i32) -> Option<f64> {
    if lh.abs() < POW_NEAR_1 {
        return round_scaled_if(h, l, POW_ERR + POW_ERR_NEAR * zh.abs(), m);
    }
    let d = POW_BOUND + POW_BOUND_LN * y.abs();
    if d > POW_BOUND_MAX {
        return None;
    }
    round_scaled_if(h, l, d * (1.0 + d * POW_SPREAD), m)
}

/// `2^-66.9`. The proved error is `3 2^-70` (`2^-68.4`), and a bit for the roundings of z.
const POW_ERR: f64 = 7.262_619_478_088_474e-21;
/// `2^-72.5`, for the proved bound `9.4 2^-76` (`2^-72.76`).
const POW_ERR_LN: f64 = 1.497_356_852_229_857_6e-22;
/// `2^-57`. A radius below it accepts 7/8 of itself as the error.
const POW_ERR_MAX: f64 = 6.938_893_903_907_228e-18;
/// `2^-9`.
const POW_NEAR_1: f64 = 0.001_953_125;
/// `2^-69.4`, for the proved bound `2^-69.69`. The radius is below `2^-59`, as `|z| <= 746`.
const POW_ERR_NEAR: f64 = 1.283_861_870_533_466_3e-21;
/// `3.25 2^-70` and `9.5 2^-76`: the proved error of the power, and a bit more.
const POW_BOUND: f64 = 2.752_857_078_576_476e-21;
const POW_BOUND_LN: f64 = 1.257_314_531_080_602e-22;
/// `2^-56`.
const POW_BOUND_MAX: f64 = 1.387_778_780_781_445_7e-17;
/// `4/3 2^54`.
const POW_SPREAD: f64 = 24_019_198_012_642_644.0;

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, log_uniform, parse_hex, ulps, uniform};
    use super::super::ln;
    use super::*;
    use scx_base::hash::Rng;

    /// `powf` bit for bit against its rare path, [`powf_rare`].
    fn same(x: f64, y: f64) {
        let (got, want) = (powf(x, y), powf_rare(x, y));
        assert_eq!(got.to_bits(), want.to_bits(), "powf({x:e}, {y:e})");
    }

    /// Whether `accurate::pow` takes these arguments. It has no sign.
    fn has_last(x: f64, y: f64) -> bool {
        let z = y * ln(x.abs());
        let whole = x > 0.0 || y == y.trunc();
        x != 0.0 && y != 0.0 && x.is_finite() && whole && z.abs() < 740.0
    }

    /// [`same`], and also against the last phase, forced.
    fn same_as_last(x: f64, y: f64) {
        same(x, y);
        if has_last(x, y) {
            let (got, want) = (powf(x, y).abs(), accurate::pow(x, y));
            assert_eq!(got.to_bits(), want.to_bits(), "accurate::pow({x:e}, {y:e})");
        }
    }

    /// Whether `|y ln x|` is in the range of the fast path, by the function `ln`.
    fn in_range(x: f64, y: f64) -> bool {
        x >= f64::MIN_POSITIVE && (LEAST_POWER..=MOST_POWER).contains(&(y * ln(x)).abs())
    }

    /// Random arguments over the whole domain, dense near 1, near ties and at the ends of the
    /// range. The share of the calls that the rounding test leaves must be near its margin.
    fn run(calls: u64) {
        let mut r = Rng::new(0x2195_9014);
        let (mut inside, mut left, mut expected) = ([0u64; 3], [0u64; 3], [0.0; 3]);
        for i in 0..calls {
            let any = log_uniform(&mut r, -1022.0, 1023.0).abs();
            let near_one = ulps(1.0, (r.next_u64() >> (12 + r.next_u64() % 52)) as i64 + 1);
            let end = |r: &mut Rng, end: f64| ulps(end, (r.next_u64() % 64) as i64 - 32) / ln(any);
            for (group, (x, y)) in [
                (uniform(&mut r, 0.0, 10.0), uniform(&mut r, -10.0, 10.0)),
                (any, log_uniform(&mut r, -62.0, 9.5) / ln(any)),
                (near_one, log_uniform(&mut r, -3.0, 9.5) / ln(near_one)),
                (any, end(&mut r, MOST_POWER)),
                (any, end(&mut r, LEAST_POWER)),
                (any, uniform(&mut r, 700.0, 746.0) / ln(any)),
                (any, uniform(&mut r, -746.0, -700.0) / ln(any)),
                (-any, uniform(&mut r, -20.0, 20.0).floor()),
                (f64::from_bits(r.next_u64()), f64::from_bits(r.next_u64())),
                // Powers that are doubles or halfway between two doubles
                (
                    (r.next_u64() % 4096) as f64 + 1.0,
                    (r.next_u64() % 40) as f64 * 0.25,
                ),
            ]
            .into_iter()
            .enumerate()
            {
                if i % 32 == 0 || group == 9 && i % 4 == 0 {
                    same_as_last(x, y);
                } else {
                    same(x, y);
                }
                if group < 3 && in_range(x, y) {
                    inside[group] += 1;
                    left[group] += u64::from(fast_power(x, y).is_none());
                    expected[group] += BASE + SLOPE * (y * ln(x)).abs();
                }
            }
        }
        println!(
            "powf: {left:?} of {inside:?} calls left to the slow path, {expected:.0?} expected"
        );
        for (left, expected) in left.into_iter().zip(expected) {
            assert!((left as f64) < 1.5 * expected + 10.0);
        }
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(50_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_long() {
        run(count(20_000_000));
    }

    /// The fast path reads neither a sign nor a clause of C99, so it must leave these arguments.
    #[test]
    fn the_fast_path_leaves_the_special_arguments() {
        let all = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            -2.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE.next_down(),
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        let powers = [0.5, 2.0, 3.0, 1e300, -1e300];
        for x in all {
            for y in powers.into_iter().chain(all) {
                assert_eq!(fast_power(x, y), None, "powf({x:e}, {y:e})");
                same(x, y);
            }
        }
        for y in [0.0, -0.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for x in [f64::MIN_POSITIVE, 0.5, 2.0, f64::MAX] {
                assert_eq!(fast_power(x, y), None, "powf({x:e}, {y:e})");
                same(x, y);
            }
        }
    }

    /// The doubles beside each limit: those of `x`, the ends of the range of `|y ln x|`, and where
    /// the result becomes subnormal, 0 or infinite.
    #[test]
    fn the_doubles_beside_each_limit() {
        let (mut fast, mut slow) = (0, 0);
        for x in [f64::MIN_POSITIVE, 0.5, 1.0, 2.0, 10.0, f64::MAX] {
            for x in (-3..=3).map(|k| ulps(x, k)) {
                for size in [
                    LEAST_POWER,
                    MOST_POWER,
                    708.396_418_532_264_1,
                    709.782_712_893_384,
                    744.440_071_921_381_3,
                    745.133_219_101_941_1,
                    746.0,
                ] {
                    let end = size / ln(x);
                    // For `x` of 1 or infinity there is no such exponent.
                    if !end.is_normal() {
                        same(x, size);
                        continue;
                    }
                    for y in (-8..=8).map(|k| ulps(end, k)) {
                        same_as_last(x, y);
                        same_as_last(x, -y);
                        if size == MOST_POWER || size == LEAST_POWER {
                            if in_range(x, y) {
                                fast += 1;
                            } else {
                                slow += 1;
                            }
                        }
                    }
                }
            }
        }
        println!("powf: {fast} arguments inside the range at its ends, {slow} outside");
        assert!(fast > 100 && slow > 100);
    }

    /// The vendored worst cases of CORE-MATH: the rounding test leaves those beside a halfway
    /// point (the others lie beside a double, for the directed roundings), and the last phase
    /// gives the same result.
    #[test]
    fn the_worst_cases_reach_the_slow_path() {
        let text = include_str!("../../tests/data/core-math/pow.wc");
        let (mut n, mut inside, mut left) = (0, 0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let (x, y) = line.split_once(',').expect("two numbers");
            let number = |s: &str| parse_hex(s.trim()).expect("a hex float");
            let (x, y) = (number(x), number(y));
            same_as_last(x, y);
            n += 1;
            if in_range(x, y) {
                inside += 1;
                left += u32::from(fast_power(x, y).is_none());
            }
        }
        println!(
            "powf: {n} worst cases, {inside} in the range, {left} of those left to the slow path"
        );
        assert!(left > 100, "{left} of {inside}");
    }
}
