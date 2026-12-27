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
//! 16 ns). The slowest call seen: 29 µs, before 28 µs (research note 70, section 4.2). The tables
//! in the docs of `fmath` are of the functions before.
//!
//! [`ln_1p`] and [`log`] also first try [`fast_ln`]: [`ln_1p`] for `|x|` from `2^-7` to `2^1000`,
//! and [`log`] for two normal arguments above 0 that are not 1. Their speed, measured in the same
//! way: `ln_1p` 26 ns and 13 ns, `log` 51 ns and 19 ns (wasm32: 41 ns and 19 ns, 64 ns and 28 ns).
//! The slowest call seen: 30 µs for `ln_1p` and 54 µs for `log`, as before.

use super::accurate;
use super::dd::{self, at};
use super::ln_table::LN_PARTS;
use super::tables::{
    INV_LN2, INV_LN10, LN_FOLD, LN_TAB, LN2_HI42, LN2_LO42, LOG10_2_HI42, LOG10_2_LO42,
};
use super::wave::quotient;
use crate::eft::{fast_two_sum, two_prod, two_prod_err, two_sum};

/// `ln(x) = e ln(2) + lm` for a finite positive `x`, as `(e, lm)` with `lm` a
/// double-double and `|lm| < 0.35`. Its error is below `2^-73.5` absolute plus `2^-100`
/// relative, and below `2^-66.5` relative for `c = 1` (where `|lm| < 2^-7`, the other
/// intervals giving `|lm| >= ln(1 + 1/128) > 2^-7.01`): the tail `r^3 (1/3 - ...)`,
/// at most `0.34 |r|^3`, is evaluated in doubles to `2^-51` of itself, so within
/// `2^-52.5 |r|^3`, below `2^-73.5` and below `2^-66.5 |r|` for `|r| < 2^-7` (the largest
/// seen: `2^-74.7` and `2^-66.95`).
fn split(x: f64) -> (f64, (f64, f64)) {
    let (x, bias) = if x < f64::MIN_POSITIVE {
        (x * dd::pow2(54), -54)
    } else {
        (x, 0)
    };
    let bits = x.to_bits();
    let mut e = ((bits >> 52) as i32) - 1023 + bias;
    let i = ((bits >> 45) & 127) as usize;
    let mut m = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    if i >= LN_FOLD {
        m *= 0.5;
        e += 1;
    }
    let (c, nlc_hi, nlc_lo) = at(&LN_TAB, i);
    // r = m c - 1 exactly: m c lies within 1/128 of 1, so p - 1 is exact (Sterbenz).
    let (p, pe) = two_prod(m, c);
    let (rh, rl) = fast_two_sum(p - 1.0, pe);
    (f64::from(e), near_one((nlc_hi, nlc_lo), rh, rl))
}

/// `start + ln(1 + rh + rl)` for `|rh| < 2^-7`, with [`split`]'s error (its `c = 1` when
/// `start` is zero).
#[inline]
fn near_one((nlc_hi, nlc_lo): (f64, f64), rh: f64, rl: f64) -> (f64, f64) {
    // log1p(r) = r - r^2/2 + r^3 (1/3 - r/4 + ... + r^8/11), the polynomial by Estrin's
    // scheme (a shorter dependency chain than Horner's).
    let (s, se) = two_prod(rh, rh);
    let s_lo = se + 2.0 * rh * rl;
    let s2 = s * s;
    let p01 = 1.0 / 3.0 - 0.25 * rh;
    let p23 = 0.2 - (1.0 / 6.0) * rh;
    let p45 = 1.0 / 7.0 - 0.125 * rh;
    let p67 = 1.0 / 9.0 - 0.1 * rh;
    let poly = (p01 + s * p23) + s2 * ((p45 + s * p67) + s2 * (1.0 / 11.0));
    let tail = s * rh * poly;
    let (a, ae) = two_sum(nlc_hi, rh);
    let (b, be) = two_sum(a, -0.5 * s);
    fast_two_sum(b, ae + be + nlc_lo + rl - 0.5 * s_lo + tail)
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

/// `ln(x)` as a double-double for a finite positive `x`. Error as [`split`]'s, the `e ln 2`
/// part adding below `2^-86`.
pub(super) fn ln_dd(x: f64) -> (f64, f64) {
    let (e, lm) = split(x);
    ln_join(e, lm)
}

/// `e ln 2 + lm`.
#[inline]
fn ln_join(e: f64, (lh, ll): (f64, f64)) -> (f64, f64) {
    // e LN2_HI42 is exact (|e| < 2^11).
    let (s, se) = two_sum(e * LN2_HI42, lh);
    fast_two_sum(s, se + ll + e * LN2_LO42)
}

/// Twice [`split`]'s relative bound for `c = 1`, and the double-double part of [`round_log`].
const NEAR: f64 = 1.9166167708542177e-20; // 2^-65.5
const REL: f64 = 3.1554436208840472e-30; // 2^-98

/// The rounded logarithm `h + l` (`e` from [`split`]), else `accurate()`, the test's radius
/// twice [`split`]'s bound carried through (`abs`: its `2^-73.5`, twice, in the
/// function's units), plus `2^-98 |h|` for the double-double products and sums.
///
/// For `e != 0`, `|h| >= 0.149` (`|lm| < 0.35`; log10's `log10(2) - 0.35/ln 10` is the
/// smallest), so `abs <= 2^-70.93 |h|` for each of the three, and the relative test with
/// `2^-70.75` holds it. For `e = 0`, `|h| < 2^-9` only for `c = 1` (`|lm| < 2^-7.8`,
/// the other intervals giving `|lm| > 2^-7.01`), where the bound is relative.
///
/// log2 passes `(s, se + l)` unnormalised: for `e = 0` it is `(h, l)` (the
/// `two_sum` with zero is exact), and for `e != 0` `|se + l| < 2^-51 |s|`. Neither
/// test needs a normalised pair: [`dd::rounds_to_hi`]'s derivation bounds `lo` from the
/// test itself, and the ball's `lo -+ err` rounds within `2^-104 |s|`, inside the
/// factor-two margin.
#[inline]
fn round_log(h: f64, l: f64, e: f64, abs: f64, accurate: impl FnOnce() -> f64) -> f64 {
    const FAR: f64 = 5.036488037582692e-22; // 2^-70.75
    if e != 0.0 {
        return dd::round_or(h, l, FAR, accurate);
    }
    dd::round_ball_or(h, l, radius(h, abs), accurate)
}

/// The absolute error radius of [`round_log`] for `e = 0`, and for [`ln_dd`]'s logarithm `h`
/// whatever its `e` (then `|h| >= 0.149`, where `abs` holds): twice the bound.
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
// fused multiply-adds where the products here are exact without them. All from `fast_ln` to
// `log10`, without the three `*_rare` functions, is the text that has a proof: research note
// 70, section 4.2, says where it is and what it covers.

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
    round_log(h, l, e, LN_ABS, || accurate::ln(x))
}

/// Twice [`split`]'s `2^-73.5` for ln, and that divided by `ln 2` and `ln 10` (rounded
/// up) for log2 and log10.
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
    round_log(s, se + l, e, LOG2_ABS, || accurate::log2(x))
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
    round_log(s, se, e, LOG10_ABS, || accurate::log10(x))
}

/// Twice the relative error of [`ln_1p_dd`] (`2^-66.4`), rounded up.
pub(super) const LN_1P_ERR: f64 = 2.710505431213761e-20; // 2^-65

/// `ln(1 + th + tl)` as a double-double, for a double-double above -1 with `2^-54 <= |th|`
/// (and `tl = 0` below zero). Relative error below `2^-66.4`.
///
/// Below `2^-7`, [`split`]'s series on `t` itself. Above, `1 + t = s + d` exactly but for
/// `tl`, and `ln s + d/s`: `|d/s| <= 2^-52`, so its square is below `2^-105`, against a
/// logarithm of at least `2^-7.01`, where [`ln_dd`]'s error is below `2^-66.4` of it.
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

// `ln_1p`, `fast_log`, `log` and their constants are also text that has a proof, without the two
// `*_rare` functions: research note 70, section 4.2a.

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
    // Below 2^-54, x - x^2/2 rounds to x.
    if x.abs() < 5.551115123125783e-17 {
        return x;
    }
    if x.is_nan() || x < -1.0 {
        return f64::NAN;
    }
    if x == -1.0 {
        return f64::NEG_INFINITY;
    }
    if x == f64::INFINITY {
        return x;
    }
    let (h, l) = ln_1p_dd(x, 0.0);
    dd::round_or(h, l, LN_1P_ERR, || accurate::ln_1p(x))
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
    /// Twice the quotient's relative error: `2^-66.4` for each logarithm, `2^-65.4` for both.
    const ERR: f64 = 5.421010862427522e-20; // 2^-64
    let ordinary = |v: f64| special(v).is_none() && v != 1.0;
    if !(ordinary(x) && ordinary(base)) {
        // A logarithm that is zero, infinite or NaN: IEEE 754's quotient.
        let q = ln(x) / ln(base);
        return if q.is_nan() { f64::NAN } else { q };
    }
    let (h, l) = dd::div(ln_dd(x), ln_dd(base));
    dd::round_or(h, l, ERR, || accurate::log(x, base))
}

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, hard_cases, log_uniform, parse_hex, ulps};
    use super::*;
    use crate::hash::Rng;

    /// One function: with the fast path, as it was before (now its `*_rare`), its last phase,
    /// and the pair and the rounding test of the fast path.
    struct Log {
        name: &'static str,
        now: fn(f64) -> f64,
        before: fn(f64) -> f64,
        last: fn(f64) -> f64,
        pair: fn(u64) -> (f64, f64),
    }

    const LOGS: [Log; 3] = [
        Log {
            name: "log",
            now: ln,
            before: ln_rare,
            last: accurate::ln,
            pair: fast_ln,
        },
        Log {
            name: "log2",
            now: log2,
            before: log2_rare,
            last: accurate::log2,
            pair: |bits| {
                let (h, l) = fast_ln(bits);
                times(h, l, INV_LN2_HIGH, INV_LN2_LOW)
            },
        },
        Log {
            name: "log10",
            now: log10,
            before: log10_rare,
            last: accurate::log10,
            pair: |bits| {
                let (h, l) = fast_ln(bits);
                times(h, l, INV_LN10_HIGH, INV_LN10_LOW)
            },
        },
    ];

    impl Log {
        /// Checks the function bit for bit against the one before the fast path. Says whether
        /// the fast path left `x`.
        fn check(&self, x: f64) -> bool {
            let (got, want) = ((self.now)(x), (self.before)(x));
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
    /// last phase gives the result that the function had before.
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

    /// Checks `ln_1p` bit for bit against the function before its fast path, and the last phase,
    /// forced, against it if `last`. Says whether the fast path left `x`.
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

    /// Checks `log` bit for bit against the function before its fast path, and the last phase,
    /// forced, against it if `last`. Says whether the fast path left the arguments.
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
