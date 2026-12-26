// Written for solidcorex. Apache-2.0.
//! `powi` and `powf`.

//! # The fast path of `powf`
//!
//! [`powf`] first tries [`fast_power`], which joins the fast paths of `ln` and `exp`. MEASURED
//! 2026-12-26, off the repository, on a Ryzen 9 3900X, one core pinned, before and after:
//! 59 ns and 26 ns for `x` in `[0, 10]` and `y` in `[-10, 10]` (wasm32: 88 ns and 36 ns). The
//! slowest call seen: 32 µs, as before (research note 70, section 4.6). `y = 0` and `x = 1` have
//! their result at once, in 3 ns (before: 2 ns). `powf` is slower than before where the fast path
//! gives nothing: 64 ns for a negative `x` with a whole `y` (before: 61 ns), and 35 ns for an
//! overflow or an underflow (before: 24 ns). The figures for `powf` in the docs of `fmath` are of
//! the function before.

use super::accurate;
use super::dd::{self, pow2, round_scaled_or};
use super::exp::{exp_core, fast_exp};
use super::log::{fast_ln, ln_dd};
use crate::eft::{fast_two_sum, two_prod, two_prod_err};

/// `2^-400` and `2^400`, the band `powi` keeps its running products in.
const BELOW: f64 = 3.8725919148493183e-121;
const ABOVE: f64 = 2.5822498780869086e120;

/// `x^n` by squaring, the running products kept as double-doubles with their exponents
/// apart, so nothing overflows or underflows before the one final rounding, which is
/// tested ([`powi_err`]) before the multi-precision fallback.
pub(super) fn powi(x: f64, n: i32) -> f64 {
    if n == 0 {
        return 1.0;
    }
    if x.is_nan() {
        return f64::NAN;
    }
    match n {
        1 => return x,
        2 => return x * x,
        -1 => return 1.0 / x,
        _ => {}
    }
    let odd = n & 1 == 1;
    let neg = x.is_sign_negative() && odd;
    let a = x.abs();
    if a == 0.0 || a == f64::INFINITY {
        let big = (a == 0.0) == (n < 0);
        let r = if big { f64::INFINITY } else { 0.0 };
        return if neg { -r } else { r };
    }
    // a = m 2^e with m in [1, 2), exactly (also for e = 1023 and the subnormals).
    let mut base = (dd::mantissa(a), 0.0);
    let mut base_e = i64::from(dd::exponent(a));
    let mut acc = (1.0, 0.0);
    let mut acc_e = 0i64;
    let mut k = n.unsigned_abs();
    // Renormalise a double-double to hi in [1, 2), moving the power of two out, once it
    // leaves [2^-400, 2^400] (a product of two such stays far inside the normal range).
    let norm = |v: (f64, f64), ve: i64| -> ((f64, f64), i64) {
        if (BELOW..=ABOVE).contains(&v.0) {
            return (v, ve);
        }
        let s = dd::exponent(v.0);
        let p = pow2(-s);
        ((v.0 * p, v.1 * p), ve + i64::from(s))
    };
    loop {
        if k & 1 == 1 {
            (acc, acc_e) = norm(dd::mul(acc, base), acc_e + base_e);
        }
        k >>= 1;
        if k == 0 {
            break;
        }
        (base, base_e) = norm(dd::mul(base, base), 2 * base_e);
    }
    if n < 0 {
        // 1/(acc 2^acc_e), with 1/acc inside the band again.
        acc = dd::recip(acc);
        acc_e = -acc_e;
    }
    let e = acc_e.clamp(-4000, 4000) as i32;
    let r = round_scaled_or(acc.0, acc.1, powi_err(n), e, || accurate::powi(x, n));
    if neg { -r } else { r }
}

/// The relative error radius of [`powi`]'s double-double, twice its bound of
/// `(|n| + 1) 2^-103`. Each [`dd::mul`] of normalised pairs is within `2^-103` (the
/// dropped `lo lo` and five roundings of terms below `2^-52` of the product), and the
/// renormalisations are exact. Squaring doubles a relative error, so the `j`-th square
/// of the exact `x` is within `(2^j - 1) 2^-103`; the products of those for the set
/// bits of `|n|`, one multiplication each, sum to at most `|n| 2^-103`, and the
/// reciprocal adds one more (second-order terms, below `n^2 2^-206`, are far inside the
/// rounding of the constant).
fn powi_err(n: i32) -> f64 {
    (f64::from(n.unsigned_abs()) + 1.0) * 1.972_152_263_052_529_5e-31 // 2^-102
}

/// Whether a finite `y` is an integer, and whether it is odd.
fn integer_parity(y: f64) -> (bool, bool) {
    if y != y.trunc() {
        (false, false)
    } else if y.abs() >= 9_007_199_254_740_992.0 {
        (true, false)
    } else {
        (true, (y as i64) & 1 == 1)
    }
}

// The estimate of `fast_power` has the form of `pow_t` and `fast_pow_near` in Fushimi
// (https://github.com/mattiasgronlund/fushimi, commit 2a14f1be, `src/dyadic/pow.rs`), with
// `fast_ln` as its logarithm. The upper limit and the rounding test are not Fushimi's. The code
// from here to `powf` follows a version with a proof (research note 70, section 4.6, says where
// it is and what it covers): a value that `fast_power` returns is `x^y` rounded to nearest, ties
// to even.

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
    if y == 0.0 || x == 1.0 {
        return 1.0;
    }
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    let a = x.abs();
    if y.is_infinite() {
        return if a == 1.0 {
            1.0
        } else if (a < 1.0) == (y > 0.0) {
            0.0
        } else {
            f64::INFINITY
        };
    }
    let (int, odd) = integer_parity(y);
    let neg = x.is_sign_negative() && odd;
    let sign = |r: f64| if neg { -r } else { r };
    if a == 0.0 || a == f64::INFINITY {
        let big = (a == 0.0) == (y < 0.0);
        return sign(if big { f64::INFINITY } else { 0.0 });
    }
    if x < 0.0 && !int {
        return f64::NAN;
    }
    // z = y ln(a) as a double-double, then e^z.
    let (lh, ll) = ln_dd(a);
    // Range first, so no product below overflows: e^710 > MAX and e^-746 < 2^-1075.
    let z = y * lh;
    if z > 710.0 {
        return sign(f64::INFINITY);
    }
    if z < -746.0 {
        return sign(0.0);
    }
    let (zh, ze) = two_prod(y, lh);
    let (zh, zl) = fast_two_sum(zh, ze + y * ll);
    let ((h, l), m) = exp_core(zh, zl);
    // The error radius, twice the bound: exp_core's 2^-68 relative, and z's absolute
    // error, which is e^z's relative one: ln_dd's (within 2^-73.5 absolute plus 2^-100
    // relative) times |y|, and z's own roundings (2^-104 |z|). With |z| <= 746 the
    // relative terms fold into the constant.
    let err = POW_ERR + POW_ERR_LN * y.abs();
    if err > POW_ERR_MAX {
        return sign(pow_wide(x, y, lh, zh, (h, l), m));
    }
    sign(round_scaled_or(h, l, err, m, || accurate::pow(x, y)))
}

/// [`powf_rare`] for `|y|` above about `2^16.5`, where the absolute bound on `ln_dd` is too
/// weak. Near 1 (`|ln a| < 2^-9`, so `c = 1` and `|r| < 2^-8.99`) the error of `ln_dd`
/// is the tail's `2^-52.5 |r|^3`, at most `2^-52.5 r^2 / (1 - |r|) |ln a| < 2^-70.4
/// |ln a|` (with the `2^-100` of the sums), so that of `z` within `2^-70.4 |z|`; elsewhere
/// the multi-precision fallback.
#[cold]
#[inline(never)]
fn pow_wide(x: f64, y: f64, lh: f64, zh: f64, (h, l): (f64, f64), m: i32) -> f64 {
    let err = POW_ERR + POW_ERR_NEAR * zh.abs();
    if lh.abs() < POW_NEAR_1 && err <= POW_ERR_MAX {
        round_scaled_or(h, l, err, m, || accurate::pow(x, y))
    } else {
        accurate::pow(x, y)
    }
}

/// `2^-66.9`: twice `2^-68` plus `2^-100 + 2^-104` of `|z| <= 746`.
const POW_ERR: f64 = 7.262_619_478_088_474e-21;
/// `2^-72.5`, twice `2^-73.5`.
const POW_ERR_LN: f64 = 1.497_356_852_229_857_6e-22;
/// `2^-9`.
const POW_NEAR_1: f64 = 0.001_953_125;
/// `2^-69.4`, twice `2^-70.4`.
const POW_ERR_NEAR: f64 = 1.283_861_870_533_466_3e-21;
/// `2^-56`, the largest radius [`dd::round_scaled_or`] takes.
const POW_ERR_MAX: f64 = 1.387_778_780_781_445_7e-17;

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, log_uniform, parse_hex, ulps, uniform};
    use super::super::ln;
    use super::*;
    use crate::hash::Rng;

    /// `powf` bit for bit against the function before the fast path, which is now [`powf_rare`].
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
    /// gives the result of before.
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
