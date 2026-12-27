// Written for solidcorex. Apache-2.0.
//! `ln`, `log2`, `log10`, `log` to any base and `ln(1 + x)`, and the double-double logarithms
//! `powf` and the inverse hyperbolic functions build on.
//!
//! Reduction: `x = 2^e m`, with `m` in `[1, 2)` folded to `m/2` above `1 + 53/128` so
//! that `m` lies in `[0.70, 1.42)`. The top 7 bits of the mantissa pick `c` near `1/m`
//! from a table, so `r = m c - 1` is exact (one two-product) with `|r| < 1/128`, and
//! `ln(x) = e ln(2) - ln(c) + log1p(r)`, the series to `r^11`. The two intervals next
//! to 1 use `c = 1`, so `ln` keeps its relative accuracy near 1.
//!
//! [`ln`], [`log2`] and [`log10`] first try [`fast_ln`], which has a table of its own.
//!
//! The speed of these three, before that and after. MEASURED 2026-12-26, off the repository, on
//! a Ryzen 9 3900X, one core pinned, random inputs in `(0, 20)`: `ln` 21 ns and 10 ns, `log2`
//! 25 ns and 12 ns, `log10` 26 ns and 12 ns (wasm32: 27 ns and 13 ns, 35 ns and 16 ns, 35 ns and
//! 16 ns). Research note 70, section 4.2, has the time of the slowest calls. The tables in the
//! docs of `fmath` are of the functions before.
//!
//! [`ln_1p`] and [`log`] also first try [`fast_ln`]: [`ln_1p`] for `|x|` from `2^-7` to `2^1000`,
//! and [`log`] for two normal arguments above 0 that are not 1. Their speed, measured in the same
//! way: `ln_1p` 26 ns and 13 ns, `log` 51 ns and 19 ns (wasm32: 41 ns and 19 ns, 64 ns and 28 ns).
//! Section 4.2a of the note has the time of their slowest calls.
//!
//! All functions here follow a version with a proof. Sections 4.2 and 4.2a of the note say where
//! it is and what it covers.

use super::accurate;
use super::dd::{self, at};
use super::ln_table::LN_PARTS;
use super::tables::{
    INV_LN2, INV_LN10, LN_FOLD, LN_TAB, LN2_HI42, LN2_LO42, LOG10_2_HI42, LOG10_2_LO42,
};
use super::wave::quotient;
use crate::eft::{fast_two_sum, two_prod, two_prod_err, two_sum};

/// `ln(x) = e ln(2) + lm` for a finite positive `x`, as `(e, lm)` with `lm` a
/// double-double and `|lm| <= 0.37`. Its error is below `9.4 2^-76`, that is `2^-72.7`. For
/// `c = 1` it is also below `2.3 2^-53 |r|^3 + 2^-76 |r|`, that is `2^-65.7 |r|` for
/// `|r| <= 2^-7`: the tail `r^3 (1/3 - ...)` is evaluated in doubles (the largest errors
/// seen: `2^-74.7` and `2^-66.95 |r|`). Research note 70, section 4.2, says where the proof of
/// these bounds is.
fn split(x: f64) -> (f64, (f64, f64)) {
    let (x, bias) = if x < f64::MIN_POSITIVE {
        (x * TWO_54, LOW_BIAS)
    } else {
        (x, WHOLE_BIAS)
    };
    let bits = x.to_bits();
    // The bias is an `i32`: as a double or as an `i64`, it makes subnormal arguments slower.
    let e = (bits >> 52) as i32 - bias;
    let i = ((bits >> 45) & 127) as usize;
    let (c, nlc_hi, nlc_lo) = at(&LN_TAB, i);
    let m = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) + 0x3ff0_0000_0000_0000);
    let (m, e): (f64, i32) = if i >= LN_FOLD {
        (m * 0.5, e + 1)
    } else {
        (m, e)
    };
    // r = m c - 1 exactly: m c lies within 1/128 of 1, so p - 1 is exact (Sterbenz).
    let (p, pe) = two_prod(m, c);
    let (rh, rl) = fast_two_sum(p - 1.0, pe);
    (f64::from(e), near_one((nlc_hi, nlc_lo), rh, rl))
}

/// `start + ln(1 + rh + rl)` for `|rh| < 2^-7`, with [`split`]'s error (its `c = 1` when
/// `start` is zero).
#[inline]
fn near_one(start: (f64, f64), rh: f64, rl: f64) -> (f64, f64) {
    // log1p(r) = r - r^2/2 + r^3 (1/3 - r/4 + ... + r^8/11), the polynomial by Estrin's
    // scheme (a shorter dependency chain than Horner's).
    let (s, se) = two_prod(rh, rh);
    let s_lo = se + 2.0 * rh * rl;
    let s2 = s * s;
    let p01 = THIRD - 0.25 * rh;
    let p23 = FIFTH - SIXTH * rh;
    let p45 = SEVENTH - 0.125 * rh;
    let p67 = NINTH - 0.1 * rh;
    let poly = (p01 + s * p23) + s2 * ((p45 + s * p67) + s2 * ELEVENTH);
    let tail = s * rh * poly;
    let (a, ae) = two_sum(start.0, rh);
    let (b, be) = two_sum(a, -0.5 * s);
    fast_two_sum(b, ae + be + start.1 + rl - 0.5 * s_lo + tail)
}

/// The special values every logarithm shares: `Some` for NaN, negative, zero or infinite
/// input.
fn special(x: f64) -> Option<f64> {
    if x.is_nan() || x < 0.0 {
        Some(f64::NAN)
    } else if x == 0.0 {
        Some(f64::NEG_INFINITY)
    } else if x == f64::INFINITY {
        Some(f64::INFINITY)
    } else {
        None
    }
}

/// `ln(x)` as a double-double `(h, l)` for a finite positive `x`. The error is below
/// `9.4 2^-76`, that is `2^-72.7`, and below `2.32 2^-67 |h|`, that is `2^-65.7 |h|`. For
/// `|h| <= 1/500` it is below `2.4 2^-53 |h|^3 + 2^-75 |h|`. All three have a proof.
pub(super) fn ln_dd(x: f64) -> (f64, f64) {
    let (e, lm) = split(x);
    ln_join(e, lm)
}

/// `e ln 2 + lm`.
#[inline]
fn ln_join(e: f64, lm: (f64, f64)) -> (f64, f64) {
    // e LN2_HI42 is exact (|e| < 2^11).
    let (s, se) = two_sum(e * LN2_HI42, lm.0);
    fast_two_sum(s, se + lm.1 + e * LN2_LO42)
}

/// The relative radius of [`radius`] near 1, and the double-double part of [`round_log`].
const NEAR: f64 = 1.9166167708542177e-20; // 2^-65.5
const REL: f64 = 3.1554436208840472e-30; // 2^-98

/// The rounded logarithm `h + l` (`e` from [`split`]), or `None` near a tie. A value is the
/// nearest double, with a proof.
///
/// For `e != 0`, `|h| >= 0.139` (log10 has the smallest), so the error is below
/// `29.4 2^-76 |h|`, that is `2^-71.1 |h|`, for each of the three functions. That is less than
/// 7/8 of [`FAR_LOG`]. For `e = 0`, the error is at most 8/9 of [`radius`]. There `|h| < 2^-9`
/// occurs only for `c = 1`, where the bound is relative. The tests need no more than that.
///
/// log2 passes `(s, se + l)` unnormalised, with `|se + l| <= 2^-51 |s|`: for `e = 0` it is
/// `(h, l)`, because the `two_sum` with zero is exact. The two tests permit such a pair.
#[inline]
fn round_log(h: f64, l: f64, e: f64, abs: f64) -> Option<f64> {
    if e != 0.0 {
        return dd::round_if(h, l, FAR_LOG);
    }
    dd::round_ball(h, l, radius(h, abs))
}

/// True if [`round_log`] gives `h` by its first test, for `e != 0`. The callers do this test
/// first, because a return without the `Option` is faster.
#[inline]
fn is_clear(h: f64, l: f64, e: f64) -> bool {
    e != 0.0 && dd::rounds_to_hi(h, l, 1.0 + FAR_LOG * TWO_54)
}

/// The relative error radius of [`round_log`] for `e != 0`.
const FAR_LOG: f64 = 5.036488037582692e-22; // 2^-70.75

/// The absolute error radius of [`round_log`] for `e = 0`, and for [`ln_dd`]'s logarithm `h`
/// whatever its `e` (then `|h| >= 0.3`, where `abs` holds): at least 9/8 of the bound.
#[inline]
fn radius(h: f64, abs: f64) -> f64 {
    let a = h.abs();
    if a < 0.001953125 {
        NEAR * a
    } else {
        abs + REL * a
    }
}

/// [`radius`] for [`ln_dd`]'s logarithm `h`, for a sum it is a part of.
pub(super) fn ln_radius(h: f64) -> f64 {
    radius(h, LN_ABS)
}

// The table's cut, the reduction and the series of `fast_ln` follow `split`, `reduce` and
// `evaluate_wide` of Rattle's logarithm (https://github.com/anthropics/rattle, commit 3237c149,
// `rattle/library/core/src/num/elementary/log.rt`, Apache-2.0), which follows Arm's optimized
// routines and CORE-MATH (MIT). `NOTICE` has the notices. Changed for solidcorex: Rattle has
// fused multiply-adds where the products here are exact without them.

/// The bits of the first double of part 0 of [`LN_PARTS`], 0.708984375.
const FIRST: u64 = 0x3fe6_b000_0000_0000;
/// The bits of 1 less [`FIRST`].
const TO_FIRST: u64 = 0x0009_5000_0000_0000;
const BIAS: f64 = 1023.0;
/// `1.5 2^28`: a double near 1 plus this keeps its first 24 places.
const GRID: f64 = 402_653_184.0;
/// `1 + 129 2^-18`: the factor of the low part in the rounding test of [`ln`].
const CLEAR: f64 = f64::from_bits(0x3ff0_0204_0000_0000);
const THIRD: f64 = f64::from_bits(0x3fd5_5555_5555_5555);
const FIFTH: f64 = f64::from_bits(0x3fc9_9999_9999_999a);
const SIXTH: f64 = f64::from_bits(0x3fc5_5555_5555_5555);
const SEVENTH: f64 = f64::from_bits(0x3fc2_4924_9249_2492);
const NINTH: f64 = f64::from_bits(0x3fbc_71c7_1c71_c71c);
const ELEVENTH: f64 = f64::from_bits(0x3fb7_45d1_745d_1746);
/// `2^54`: a subnormal double times this is normal, and exact.
const TWO_54: f64 = 18_014_398_509_481_984.0;
/// [`BIAS`] as an integer.
const WHOLE_BIAS: i32 = 1023;
/// [`WHOLE_BIAS`] plus 54, for a subnormal double times [`TWO_54`].
const LOW_BIAS: i32 = 1077;

/// `ln(x)` as `(h, l)` from the bits of a normal `x` above 0, within `2^-65` of it relative.
///
/// `x = 2^k m` with `m` in `[0.708, 1.418)`, and `ln(x) = k ln(2) - ln(c) + ln(1 + r)` with
/// `r = m c - 1` and `|r| < 0.0053`. No step needs a fused multiply-add: `m` splits into 24
/// places and a rest, so both products with `c` are exact, and so is the half square of `a`.
#[inline]
pub(super) fn fast_ln(bits: u64) -> (f64, f64) {
    let shifted = bits.wrapping_add(TO_FIRST);
    let k = f64::from((shifted >> 52) as u32) - BIAS;
    let m = f64::from_bits((shifted & 0x000f_ffff_ffff_ffff) + FIRST);
    let [c, high, low] = at(&LN_PARTS, ((shifted >> 45) & 127) as usize).map(f64::from_bits);
    // r = a + b, each part exact.
    let mh = (m + GRID) - GRID;
    let a = mh * c - 1.0;
    let b = (m - mh) * c;
    let r = a + b;
    let whole = k * LN2_HI42 + high;
    let small = k * LN2_LO42 + low;
    // ln(1 + r) = r - r^2/2 + r^3 (1/3 - r/4 + ... + r^6/9)
    let s = r * r;
    let first = THIRD - r * 0.25;
    let second = FIFTH - r * SIXTH;
    let third = SEVENTH - r * 0.125;
    let series = first + s * (second + s * (third + s * NINTH));
    let (h, e) = fast_two_sum(whole, r);
    // r^2/2 = a^2/2 + b (a + r)/2, where the first part is exact.
    let half = (a * a) * 0.5;
    let (h, f) = fast_two_sum(h, -half);
    let rest = (b * (a + r)) * 0.5;
    fast_two_sum(h, (s * r) * series + ((small + e) + (f - rest)))
}

/// The natural logarithm, correctly rounded: that of [`fast_ln`] when its rounding test
/// passes, else [`ln_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn ln(x: f64) -> f64 {
    if f64::MIN_POSITIVE <= x && x <= f64::MAX {
        let (h, l) = fast_ln(x.to_bits());
        if h + l * CLEAR == h {
            return h;
        }
    }
    ln_rare(x)
}

/// [`ln`] where its rounding test fails, and for the arguments that are not normal or not
/// above 0: the double-double phase, else `accurate::ln`.
#[cold]
#[inline(never)]
fn ln_rare(x: f64) -> f64 {
    if let Some(v) = special(x) {
        return v;
    }
    let (e, lm) = split(x);
    let (h, l) = ln_join(e, lm);
    if is_clear(h, l, e) {
        return h;
    }
    match round_log(h, l, e, LN_ABS) {
        Some(v) => v,
        None => accurate::ln(x),
    }
}

/// `2^-72.5` for ln, and that divided by `ln 2` and `ln 10` (rounded up) for log2 and log10.
/// Each is at least 9/8 of the bound of [`round_log`]'s argument for `e = 0`.
const LN_ABS: f64 = 1.4973568522298576e-22; // 2^-72.5
const LOG2_ABS: f64 = 2.2e-22; // 2^-71.94
const LOG10_ABS: f64 = 6.6e-23; // 2^-73.68

const INV_LN2_HIGH: f64 = f64::from_bits(0x3ff7_1547_652b_82fe);
const INV_LN2_LOW: f64 = f64::from_bits(0x3c77_77d0_ffda_0d24);
const INV_LN10_HIGH: f64 = f64::from_bits(0x3fdb_cb7b_1526_e50e);
const INV_LN10_LOW: f64 = f64::from_bits(0x3c69_5355_baaa_fad3);

/// The product of `h + l` and `high + low` as a pair, within `2^-98` of it relative for a
/// result of [`fast_ln`] and either of the two constants.
///
/// `h` is zero, where the error of the product is zero too, or has a size in `[2^-53, 2^10]`,
/// and `high` is in `[2^-2, 2]`: so they lie in the range that [`two_prod_err`] asks for.
#[inline]
fn times(h: f64, l: f64, high: f64, low: f64) -> (f64, f64) {
    let p = h * high;
    let e = two_prod_err(h, high, p);
    fast_two_sum(p, e + (h * low + l * high))
}

/// The logarithm to base 2, correctly rounded: that of [`fast_ln`] over `ln(2)` when its
/// rounding test passes, else [`log2_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn log2(x: f64) -> f64 {
    if f64::MIN_POSITIVE <= x && x <= f64::MAX {
        let (h, l) = fast_ln(x.to_bits());
        let (h, l) = times(h, l, INV_LN2_HIGH, INV_LN2_LOW);
        if h + l * CLEAR == h {
            return h;
        }
    }
    log2_rare(x)
}

/// The logarithm to base 10, as [`log2`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn log10(x: f64) -> f64 {
    if f64::MIN_POSITIVE <= x && x <= f64::MAX {
        let (h, l) = fast_ln(x.to_bits());
        let (h, l) = times(h, l, INV_LN10_HIGH, INV_LN10_LOW);
        if h + l * CLEAR == h {
            return h;
        }
    }
    log10_rare(x)
}

/// [`log2`] where its rounding test fails, and for the arguments that are not normal or not
/// above 0, as [`ln_rare`].
#[cold]
#[inline(never)]
fn log2_rare(x: f64) -> f64 {
    if let Some(v) = special(x) {
        return v;
    }
    let (e, lm) = split(x);
    let (h, l) = dd::mul(lm, INV_LN2);
    let (s, se) = two_sum(e, h);
    let l = se + l;
    if is_clear(s, l, e) {
        return s;
    }
    match round_log(s, l, e, LOG2_ABS) {
        Some(v) => v,
        None => accurate::log2(x),
    }
}

/// [`log10`] where its rounding test fails, and for the arguments that are not normal or not
/// above 0, as [`ln_rare`].
#[cold]
#[inline(never)]
fn log10_rare(x: f64) -> f64 {
    if let Some(v) = special(x) {
        return v;
    }
    let (e, lm) = split(x);
    let (h, l) = dd::mul(lm, INV_LN10);
    let (s, se) = two_sum(e * LOG10_2_HI42, h);
    let (s, se) = fast_two_sum(s, se + l + e * LOG10_2_LO42);
    if is_clear(s, se, e) {
        return s;
    }
    match round_log(s, se, e, LOG10_ABS) {
        Some(v) => v,
        None => accurate::log10(x),
    }
}

/// The radius for [`ln_1p_dd`] and for the inverse hyperbolic functions, whose relative error is
/// below `3.37 2^-67`. That is less than 7/8 of this radius, and the test needs no more.
pub(super) const LN_1P_ERR: f64 = 2.710505431213761e-20; // 2^-65

/// `ln(1 + th + tl)` as a double-double, for a double-double above -1 with `2^-54 <= |th|`
/// (and `tl = 0` below zero). Relative error below `3.35 2^-67`, that is `2^-65.2`, with a proof
/// (research note 70, section 4.2a).
///
/// Below `2^-7`, [`split`]'s series on `t` itself. Above, `1 + t = s + d` exactly but for
/// `tl`, and `ln s + d/s`: `|d/s| <= 2^-52`, so its square is below `2^-104`, against a
/// logarithm of at least `2^-7.01`. There the error is mostly that of [`ln_dd`].
pub(super) fn ln_1p_dd(th: f64, tl: f64) -> (f64, f64) {
    if th.abs() < 0.0078125 {
        return near_one((0.0, 0.0), th, tl);
    }
    let (s, e) = two_sum(1.0, th);
    let (h, l) = ln_dd(s);
    fast_two_sum(h, l + (e + tl) / s)
}

/// `ln(2 a)` as a double-double for a finite positive `a` (`2 a` may overflow). Error as
/// [`ln_dd`]'s.
pub(super) fn ln_twice_dd(a: f64) -> (f64, f64) {
    let (e, lm) = split(a);
    ln_join(e + 1.0, lm)
}

const ONE: f64 = 1.0;
/// Below `2^-7`, the series of [`near_one`] is faster than [`fast_ln`].
const SERIES: f64 = 0.0078125;
/// `2^1000`: no step of [`two_sum`] overflows up to here.
const FAR: f64 = f64::from_bits(0x7e70_0000_0000_0000);

/// `ln(1 + x)`, correctly rounded: with `1 + x = s + e`, it is `ln(s) + e/s` when its rounding
/// test passes, else [`ln_1p_rare`]. The next term is below `2^-106`.
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn ln_1p(x: f64) -> f64 {
    let a = x.abs();
    if SERIES <= a && a <= FAR && -ONE < x {
        let (s, e) = two_sum(ONE, x);
        let (h, l) = fast_ln(s.to_bits());
        let (h, l) = fast_two_sum(h, l + e / s);
        if h + l * CLEAR == h {
            return h;
        }
    }
    ln_1p_rare(x)
}

/// [`ln_1p`] where its rounding test fails, and for the arguments that it does not take: the
/// double-double phase, else `accurate::ln_1p`. It is not `#[cold]`, because each argument
/// below `2^-7` in size comes here.
#[inline(never)]
fn ln_1p_rare(x: f64) -> f64 {
    match ln_1p_phase(x) {
        Some(v) => v,
        None => accurate::ln_1p(x),
    }
}

/// The double-double phase of [`ln_1p_rare`], with the special values: the rounded
/// `ln(1 + x)`, or `None` where its rounding test fails.
#[inline]
fn ln_1p_phase(x: f64) -> Option<f64> {
    // Below 2^-54, x - x^2/2 rounds to x.
    if x.abs() < 5.551115123125783e-17 {
        return Some(x);
    }
    if x.is_nan() || x < -1.0 {
        return Some(f64::NAN);
    }
    if x == -1.0 {
        return Some(f64::NEG_INFINITY);
    }
    if x == f64::INFINITY {
        return Some(x);
    }
    let (h, l) = ln_1p_dd(x, 0.0);
    dd::round_if(h, l, LN_1P_ERR)
}

/// `1 + 129 2^-17`: the factor of the low part in the rounding test of [`fast_log`]. It allows an
/// error of `2^-64` of the result.
const CLEAR_RATIO: f64 = f64::from_bits(0x3ff0_0408_0000_0000);

/// `ln(x) / ln(base)`, rounded once, for a normal `x` and a normal `base` above 0 that are not
/// 1, or `None` where the rounding test fails, 1 time in 1,000. Each logarithm is within `2^-66`
/// and the quotient within `2^-64.6`, relative.
///
/// [`quotient`] multiplies its result `q` by the logarithm of `base`. The size of each logarithm
/// is in `[2^-53, 2^10]`, so `q` is in `[2^-63, 2^63]`. These lie in the range that
/// [`two_prod_err`] asks for.
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the comparisons stay as in the copy that is proved"
)]
fn fast_log(x: f64, base: f64) -> Option<f64> {
    if f64::MIN_POSITIVE <= x
        && x <= f64::MAX
        && x != ONE
        && f64::MIN_POSITIVE <= base
        && base <= f64::MAX
        && base != ONE
    {
        let (h, l) = fast_ln(x.to_bits());
        let (g, m) = fast_ln(base.to_bits());
        let (h, l) = quotient(h, l, g, m);
        if h + l * CLEAR_RATIO == h {
            return Some(h);
        }
    }
    None
}

/// The logarithm to any base, correctly rounded: [`fast_log`], else [`log_rare`].
#[inline]
pub(super) fn log(x: f64, base: f64) -> f64 {
    if let Some(r) = fast_log(x, base) {
        return r;
    }
    log_rare(x, base)
}

/// [`log`] where its rounding test fails, and for the arguments that [`fast_log`] does not take:
/// the double-double phase, else `accurate::log`.
#[cold]
#[inline(never)]
fn log_rare(x: f64, base: f64) -> f64 {
    match log_phase(x, base) {
        Some(v) => v,
        None => accurate::log(x, base),
    }
}

/// The radius for the quotient, whose relative error is below `2^-64.7`: `2^-65.7` for each
/// logarithm.
const LOG_ERR: f64 = 5.421010862427522e-20; // 2^-64

/// The double-double phase of [`log_rare`], as [`ln_1p_phase`].
#[inline]
fn log_phase(x: f64, base: f64) -> Option<f64> {
    if ordinary(x) && ordinary(base) {
        let (h, l) = dd::div(ln_dd(x), ln_dd(base));
        return dd::round_if(h, l, LOG_ERR);
    }
    // A logarithm that is zero, infinite or NaN: IEEE 754's quotient.
    let q = like_ln(x) / like_ln(base);
    Some(if q.is_nan() { f64::NAN } else { q })
}

/// Whether `ln(v)` is finite and not zero.
#[inline]
fn ordinary(v: f64) -> bool {
    0.0 < v && v < f64::INFINITY && v != 1.0
}

/// `ln(v)` where [`ordinary`] is false, else a finite number with the sign of `ln(v)`. That
/// is enough for a quotient with a zero, an infinity or a NaN.
#[inline]
fn like_ln(v: f64) -> f64 {
    match special(v) {
        Some(l) => l,
        None => v - 1.0,
    }
}

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, hard_cases, log_uniform, parse_hex, ulps};
    use super::*;
    use scx_base::hash::Rng;

    /// One function: with the fast path, its rare path alone, its last phase, and the pair of the
    /// fast path.
    struct Log {
        name: &'static str,
        now: fn(f64) -> f64,
        rare: fn(f64) -> f64,
        last: fn(f64) -> f64,
        pair: fn(u64) -> (f64, f64),
    }

    const LOGS: [Log; 3] = [
        Log {
            name: "log",
            now: ln,
            rare: ln_rare,
            last: accurate::ln,
            pair: fast_ln,
        },
        Log {
            name: "log2",
            now: log2,
            rare: log2_rare,
            last: accurate::log2,
            pair: |bits| {
                let (h, l) = fast_ln(bits);
                times(h, l, INV_LN2_HIGH, INV_LN2_LOW)
            },
        },
        Log {
            name: "log10",
            now: log10,
            rare: log10_rare,
            last: accurate::log10,
            pair: |bits| {
                let (h, l) = fast_ln(bits);
                times(h, l, INV_LN10_HIGH, INV_LN10_LOW)
            },
        },
    ];

    impl Log {
        /// Checks the function bit for bit against its rare path. Says whether the fast path
        /// left `x`.
        fn check(&self, x: f64) -> bool {
            let (got, want) = ((self.now)(x), (self.rare)(x));
            assert_eq!(got.to_bits(), want.to_bits(), "{}({x:e})", self.name);
            let (h, l) = (self.pair)(x.to_bits());
            !(f64::MIN_POSITIVE..=f64::MAX).contains(&x) || h + l * CLEAR != h
        }

        /// [`Log::check`], and the last phase, forced, against the function.
        fn check_last(&self, x: f64) -> bool {
            if 0.0 < x && x < f64::INFINITY {
                let (got, want) = ((self.last)(x), (self.now)(x));
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "accurate {}({x:e})",
                    self.name
                );
            }
            self.check(x)
        }
    }

    /// Random inputs over the whole domain and near 1, the doubles beside each limit and beside
    /// each part of the table, and the hard cases of `FMATH_HARD_DIR` if given.
    fn run(n: u64) {
        let mut r = Rng::new(0x2195_01e5);
        let mut left = [0u64; 3];
        for i in 0..n {
            let most = if i % 2 == 0 { 1022.0 } else { 2.0 };
            let x = log_uniform(&mut r, -most, most).abs();
            // Here more logarithms lie near a tie, because `x - 1` has few bits.
            let near_one = 1.0 + log_uniform(&mut r, -53.0, -4.0);
            let subnormal = log_uniform(&mut r, -1074.0, -1022.0).abs();
            for (f, left) in LOGS.iter().zip(&mut left) {
                *left += u64::from(f.check(x));
                f.check(near_one);
                if i % 16 == 0 {
                    f.check_last(x);
                    f.check_last(near_one);
                    f.check_last(subnormal);
                }
            }
        }
        println!("ln, log2, log10: {left:?} of {n} inputs left by the fast path");
        assert!(left.iter().all(|&k| k < n / 500 + 10));
        for f in &LOGS {
            for part in 0..=128 {
                for binade in [0, 1, 2, 1022, 1023, 1024, 2045] {
                    let first = (FIRST - (1022 << 52)) + (part << 45) + (binade << 52);
                    (-3..=3).for_each(|i| {
                        f.check(ulps(f64::from_bits(first), i));
                    });
                }
            }
            for i in 0..=200 {
                f.check_last(ulps(f64::MAX, -i));
                f.check_last(ulps(f64::from_bits(1), i));
                f.check_last(ulps(f64::MIN_POSITIVE, i));
                f.check_last(ulps(f64::MIN_POSITIVE, -i));
                f.check_last(ulps(1.0, i));
                f.check_last(ulps(1.0, -i));
            }
            for x in hard_cases(f.name) {
                f.check(x);
            }
            for x in [0.0, -0.0, -1.0, f64::INFINITY, -f64::INFINITY, f64::NAN] {
                f.check(x);
            }
        }
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
    }

    /// The results that are integers, and the constants, which the two paths have in two forms.
    #[test]
    fn exact_results() {
        for k in -1022..=1023 {
            assert_eq!(log2(dd::pow2(k)), f64::from(k));
        }
        let mut power = 1.0;
        for k in 0..=22 {
            assert_eq!(log10(power), f64::from(k));
            power *= 10.0;
        }
        for f in &LOGS {
            assert_eq!((f.now)(1.0).to_bits(), 0, "{}(1)", f.name);
        }
        assert_eq!((INV_LN2_HIGH, INV_LN2_LOW), INV_LN2);
        assert_eq!((INV_LN10_HIGH, INV_LN10_LOW), INV_LN10);
    }

    /// The vendored worst cases of CORE-MATH: the fast path leaves those beside a halfway point,
    /// about half of them (the others lie beside a double, for the directed roundings), and the
    /// last phase gives the result of the function.
    #[test]
    fn the_worst_cases_reach_the_last_phase() {
        let texts = [
            include_str!("../../tests/data/core-math/log.wc"),
            include_str!("../../tests/data/core-math/log2.wc"),
            include_str!("../../tests/data/core-math/log10.wc"),
        ];
        for (f, text) in LOGS.iter().zip(texts) {
            let (mut n, mut left) = (0, 0);
            for line in text
                .lines()
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
            {
                n += 1;
                left += u32::from(f.check_last(parse_hex(line).expect("a hex float")));
            }
            println!(
                "{}: {left} of {n} worst cases left by the fast path",
                f.name
            );
            assert!(left > 400, "{}: {left} of {n}", f.name);
        }
    }

    /// Checks `ln_1p` bit for bit against its rare path, and the last phase, forced, against it if
    /// `last`. Says whether the fast path left `x`.
    fn check_1p(x: f64, last: bool) -> bool {
        let got = ln_1p(x);
        assert_eq!(got.to_bits(), ln_1p_rare(x).to_bits(), "ln_1p({x:e})");
        // The last phase takes a finite argument above -1 that is not zero.
        if last && x > -1.0 && x < f64::INFINITY && x != 0.0 {
            let forced = accurate::ln_1p(x).to_bits();
            assert_eq!(forced, got.to_bits(), "accurate ln_1p({x:e})");
        }
        let (s, e) = two_sum(1.0, x);
        let (h, l) = fast_ln(s.to_bits());
        let (h, l) = fast_two_sum(h, l + e / s);
        !(x > -1.0 && (SERIES..=FAR).contains(&x.abs()) && h + l * CLEAR == h)
    }

    /// Random arguments of `ln_1p` over the whole domain, near -1 and near 0, the doubles beside
    /// each limit, and the hard cases of `FMATH_HARD_DIR` if given.
    fn run_1p(n: u64) {
        let mut r = Rng::new(0x2195_01e6);
        let mut left = 0;
        for i in 0..n {
            let last = i % 16 == 0;
            left += u64::from(check_1p(log_uniform(&mut r, -7.0, 10.0).abs(), last));
            check_1p(log_uniform(&mut r, -7.0, 0.0), last);
            check_1p(log_uniform(&mut r, -60.0, 1024.0), last);
            check_1p(log_uniform(&mut r, -53.0, 0.0).abs() - 1.0, last);
        }
        println!("ln_1p: {left} of {n} inputs left by the fast path");
        assert!(left < n / 500 + 10);
        let tiny = 5.551115123125783e-17;
        for x in [SERIES, FAR, tiny, 0.5, 1.0, f64::MAX, f64::MIN_POSITIVE] {
            for x in (-200..=200).flat_map(|i| [ulps(x, i), -ulps(x, i)]) {
                check_1p(x, true);
            }
        }
        for x in [0.0, -0.0, f64::INFINITY, -f64::INFINITY, f64::NAN] {
            check_1p(x, false);
        }
        for x in hard_cases("log1p") {
            check_1p(x, false);
        }
    }

    #[test]
    fn fast_path_changes_no_bit_of_ln_1p() {
        run_1p(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_of_ln_1p_long() {
        run_1p(count(100_000_000));
    }

    /// The vendored worst cases of CORE-MATH for `ln_1p`, as for the three functions above.
    #[test]
    fn the_worst_cases_of_ln_1p_reach_the_last_phase() {
        let text = include_str!("../../tests/data/core-math/log1p.wc");
        let (mut n, mut left, mut inside) = (0, 0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let x = parse_hex(line).expect("a hex float");
            let is_left = check_1p(x, true);
            n += 1;
            left += u32::from(is_left);
            inside += u32::from(is_left && x > -1.0 && (SERIES..=FAR).contains(&x.abs()));
        }
        println!("ln_1p: {left} of {n} worst cases left by the fast path, {inside} in its range");
        assert!(inside > 200, "{inside} of {n}");
    }

    /// Checks `log` bit for bit against its rare path, and the last phase, forced, against it if
    /// `last`. Says whether the fast path left the arguments.
    fn check_log(x: f64, base: f64, last: bool) -> bool {
        let got = log(x, base);
        let want = log_rare(x, base).to_bits();
        assert_eq!(got.to_bits(), want, "log({x:e}, {base:e})");
        let ordinary = |v: f64| 0.0 < v && v < f64::INFINITY && v != 1.0;
        if last && ordinary(x) && ordinary(base) {
            let forced = accurate::log(x, base).to_bits();
            assert_eq!(forced, got.to_bits(), "accurate log({x:e}, {base:e})");
        }
        fast_log(x, base).is_none()
    }

    /// Random arguments of `log` over the whole domain and near 1, whole powers and the doubles
    /// beside them, and the doubles beside each limit.
    fn run_log(n: u64) {
        let mut r = Rng::new(0x2195_01e7);
        let mut left = 0;
        for i in 0..n {
            let last = i % 32 == 0;
            let most = if i % 2 == 0 { 1022.0 } else { 4.0 };
            let x = log_uniform(&mut r, -most, most).abs();
            let base = log_uniform(&mut r, -most, most).abs();
            let near_one = 1.0 + log_uniform(&mut r, -53.0, -4.0);
            let near_one_too = 1.0 + log_uniform(&mut r, -53.0, -4.0);
            left += u64::from(check_log(x, base, last));
            check_log(near_one, base, last);
            check_log(x, near_one, last);
            check_log(near_one, near_one_too, last);
            for b in [2.0, 3.0, 10.0, 0.5] {
                check_log(x, b, false);
            }
        }
        println!("log: {left} of {n} inputs left by the fast path");
        assert!(left < n / 250 + 10);
        for root in [2.0, 3.0, 5.0, 10.0] {
            let power = |k: i32| (0..k).fold(1.0, |p, _| p * root);
            for (j, k) in (1..=8).flat_map(|j| (1..=15).map(move |k| (j, k))) {
                let (x, base) = (power(k), power(j));
                let want = f64::from(k) / f64::from(j);
                assert_eq!(log(x, base), want, "log({x}, {base})");
                for i in -3..=3 {
                    check_log(ulps(x, i), base, false);
                    check_log(x, ulps(base, i), false);
                }
            }
        }
        assert_eq!(log(0.125, 4.0), -1.5);
        let ends = [f64::MAX, f64::MIN_POSITIVE, 1.0, 2.0, f64::from_bits(1)];
        let others = [0.0, -0.0, -1.0, f64::INFINITY, -f64::INFINITY, f64::NAN];
        let beside = |v: f64| (-3..=3).map(move |i| ulps(v, i));
        let all: Vec<f64> = ends.into_iter().flat_map(beside).chain(others).collect();
        for &x in &all {
            for &base in &all {
                check_log(x, base, true);
            }
        }
    }

    #[test]
    fn fast_path_changes_no_bit_of_log() {
        run_log(count(5_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_of_log_long() {
        run_log(count(20_000_000));
    }

    /// Arguments whose quotient is so near to a halfway point that only the 512 bits of the last
    /// phase decide: `2^-82` of the value or nearer, where 128 bits resolve `2^-80`. A search for
    /// this test found them. A computation with 160 decimal digits, outside this repository, gave
    /// the results. CORE-MATH has no worst cases for a logarithm to any base.
    #[test]
    fn log_at_hard_cases() {
        let cases: [(u64, u64, u64); 20] = [
            // Random windows of `x`, for bases that are 2, 3, 10 or random.
            (
                0x427f_d419_69c8_f465,
                0x4008_0000_0000_0000,
                0x4039_dcfc_9086_3c64,
            ),
            (
                0x4007_5a58_609e_1965,
                0x4008_0000_0000_0000,
                0x3fef_3431_51b9_7f60,
            ),
            (
                0x2d30_0d13_8948_71d1,
                0x4000_0000_0000_0000,
                0xc072_bfed_2a37_f758,
            ),
            (
                0x3e1c_3fd0_98f2_b785,
                0x4000_0000_0000_0000,
                0xc03d_2e0b_2c1e_b7fe,
            ),
            (
                0x3fef_f69c_1848_bbf7,
                0x4000_0000_0000_0000,
                0xbf5b_1c2e_b6b3_62f2,
            ),
            (
                0x5f3d_c34e_63cf_0662,
                0x4008_0000_0000_0000,
                0x4073_c07a_3875_1ac3,
            ),
            (
                0x400e_0ca6_789c_1cd5,
                0x4024_0000_0000_0000,
                0x3fe2_6451_cceb_2ed8,
            ),
            (
                0x3fc3_0397_1487_2088,
                0x406b_b0d6_391f_ef65,
                0xbfd6_98f4_9700_4fb4,
            ),
            (
                0x4009_f8e4_e66a_55e1,
                0x4008_0000_0000_0000,
                0x3ff1_2671_a7b2_5e9c,
            ),
            (
                0x4027_0fc5_a6a0_21d0,
                0x3fe6_b1d4_b4a6_314c,
                0xc01c_7689_c88f_faca,
            ),
            // Both arguments next to 1. The first is `2^-154.5` of its value from a halfway point.
            (
                0x3fef_ffff_ffff_fffe,
                0x3ff0_0000_0000_0004,
                0xbfd0_0000_0000_0003,
            ),
            (
                0x3fef_ffff_ffff_fffa,
                0x3ff0_0000_0000_000c,
                0xbfd0_0000_0000_0008,
            ),
            (
                0x3fef_ffff_ffff_fff6,
                0x3ff0_0000_0000_0014,
                0xbfd0_0000_0000_000d,
            ),
            (
                0x3fef_ffff_ffff_fff2,
                0x3ff0_0000_0000_001c,
                0xbfd0_0000_0000_0012,
            ),
            (
                0x3fef_ffff_ffff_ffff,
                0x3fef_ffff_ffff_fffe,
                0x3fdf_ffff_ffff_ffff,
            ),
            (
                0x3ff0_0000_0000_0001,
                0x3fef_ffff_ffff_ffff,
                0xbfff_ffff_ffff_ffff,
            ),
            (
                0x3fef_ffff_ffff_fffe,
                0x3ff0_0000_0000_0002,
                0xbfe0_0000_0000_0002,
            ),
            (
                0x3fef_ffff_ffff_ffff,
                0x3fef_ffff_ffff_fffc,
                0x3fcf_ffff_ffff_fffe,
            ),
            (
                0x3ff0_0000_0000_0001,
                0x3ff0_0000_0000_0002,
                0x3fe0_0000_0000_0000,
            ),
            (
                0x3fef_ffff_ffff_fffa,
                0x3fef_ffff_ffff_fffb,
                0x3ff3_3333_3333_3334,
            ),
        ];
        for (x, base, want) in cases {
            let (x, base) = (f64::from_bits(x), f64::from_bits(base));
            assert!(check_log(x, base, true), "log({x:e}, {base:e})");
            assert_eq!(log(x, base).to_bits(), want, "log({x:e}, {base:e})");
        }
    }
}
