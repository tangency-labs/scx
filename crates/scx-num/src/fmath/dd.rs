// Written for solidcorex. Apache-2.0.
//! Double-double helpers for `fmath`: a value `hi + lo` with `|lo| <= ulp(hi)/2` once
//! normalised, built only from the error-free transformations in [`crate::eft`].
//!
//! Each operation's relative error is a few units of `2^-104` unless noted; none is a
//! correctly rounded double-double operation, which `fmath` does not need.

use crate::eft::{fast_two_sum, two_prod, two_sum};

/// `1.5 * 2^52`: adding and subtracting it rounds a double of magnitude below `2^51` to
/// the nearest integer, ties to even.
pub(super) const ROUND_SHIFT: f64 = 6_755_399_441_055_744.0;

/// `x` rounded to the nearest integer (ties to even), for `|x| < 2^51`.
#[inline]
pub(super) fn round_int(x: f64) -> f64 {
    (x + ROUND_SHIFT) - ROUND_SHIFT
}

/// `2^k` for `k` in `-1022..=1023` (a normal power of two).
#[inline]
pub(super) fn pow2(k: i32) -> f64 {
    f64::from_bits(((1023 + i64::from(k)) as u64) << 52)
}

/// `x * 2^k` for any `k`, rounding once: exact whenever the result is normal, correctly
/// rounded when it is subnormal, infinite when it overflows. Zero, infinities and NaN come
/// back unchanged (no sign is read from a NaN).
// perf: exact sums (`expansion`) call it tens of millions of times in one sweep, where a call
// instead of the few operations of `scale_normal` is 1.5% of the whole sweep.
#[inline]
pub(crate) fn scale(x: f64, k: i32) -> f64 {
    match scale_normal(x, k) {
        Some(r) => r,
        None => scale_far(x, k),
    }
}

/// [`scale`] in full.
#[cold]
#[inline(never)]
fn scale_far(x: f64, k: i32) -> f64 {
    // y is exact, so only the product rounds.
    if k < 0 {
        if let Some(y) = scale_normal(x, k + 1000) {
            return y * pow2(-1000);
        }
    } else if let Some(y) = scale_normal(x, k - 1000) {
        return y * pow2(1000);
    }
    let a = x.abs();
    if a < f64::MIN_POSITIVE
        && k > 54
        && let Some(y) = scale_normal(x * TWO_54, k - 54)
    {
        // x 2^54 is exact for a subnormal x.
        return y;
    }
    if 0.0 < a && a <= f64::MAX {
        return scale_parts(x, k);
    }
    x
}

/// [`scale`] for a finite nonzero `x`, by its significand and its exponent.
fn scale_parts(x: f64, k: i32) -> f64 {
    // x = m * 2^exponent(x) with |m| in [1, 2), exactly.
    let t = exponent(x).saturating_add(k);
    let m = mantissa(x);
    if t > 1023 {
        // |m| is at least 1, so this overflows.
        m * pow2(1000) * pow2(1000)
    } else if t >= -1022 {
        m * pow2(t)
    } else if t >= -1080 {
        // m * 2^-1022 is exact; the second product rounds once into the subnormals.
        m * pow2(-1022) * pow2(t + 1022)
    } else {
        // Zero with the sign of x.
        m * pow2(-1022) * pow2(-1022)
    }
}

/// The exponent's field of the bits `b`: 0 for zero and the subnormals, 0x7ff for infinities
/// and NaN.
#[inline]
fn field(b: u64) -> i32 {
    ((b >> 52) & 0x7ff) as i32
}

/// `x * 2^k` by moving the exponent field, when `x` and the result are both normal (the
/// common case, and exact); `None` otherwise.
#[inline]
fn scale_normal(x: f64, k: i32) -> Option<f64> {
    let b = x.to_bits();
    let from = field(b);
    let t = from.wrapping_add(k);
    if from != 0 && from != 0x7ff && (1..=0x7fe).contains(&t) {
        let moved = b.wrapping_add(i64::from(k).cast_unsigned() << 52);
        Some(f64::from_bits(moved))
    } else {
        None
    }
}

/// The double nearest `(hi + lo) * 2^k` (ties to even), for a normalised pair
/// (`hi = fl(hi + lo)`) with `2^-1000 <= |hi| <= 2^1001` and any `k`: one rounding, also
/// when the result is subnormal or overflows.
pub(crate) fn round_scaled(hi: f64, lo: f64, k: i32) -> f64 {
    if let Some(r) = scale_normal(hi, k) {
        return r;
    }
    let r = scale(hi, k);
    let e = exponent(hi).saturating_add(k);
    if e >= -1022 {
        // It overflows, and so does hi alone.
        return r;
    }
    if e < -1075 {
        // Below half the least subnormal: zero, for hi alone too.
        return r;
    }
    // Subnormal: r is hi alone on the subnormal grid. lo decides only where hi is exactly
    // half-way between two grid points.
    let d = hi - scale(r, -k);
    let half = scale(1.0, -1075 - k);
    if lo > 0.0 && d == half {
        // hi rounded down; lo is beyond the half.
        r + LEAST
    } else if lo < 0.0 && d == -half {
        // hi rounded up; lo is short of the half.
        r - LEAST
    } else {
        r
    }
}

/// The least subnormal double, `2^-1074`.
const LEAST: f64 = f64::from_bits(1);

/// `x / 2^exponent(x)`, the significand in `[1, 2)` with the sign of `x`, exactly, for a
/// finite nonzero `x` (also subnormal). It moves the exponent's field: `2^-exponent(x)` is no
/// normal double for exponents 1023 and below -1022, so no multiplication by [`pow2`] reaches it.
#[inline]
pub(crate) fn mantissa(x: f64) -> f64 {
    if let Some(m) = scale_normal(x, -exponent(x)) {
        return m;
    }
    // Subnormal: x 2^54 is normal and exact, with the same significand.
    let y = x * TWO_54;
    match scale_normal(y, -exponent(y)) {
        Some(m) => m,
        None => y,
    }
}

/// The unbiased binary exponent of a finite nonzero double (`floor(log2 |x|)`), also for
/// subnormals.
#[inline]
pub(crate) fn exponent(x: f64) -> i32 {
    let biased = field(x.to_bits());
    if biased != 0 {
        return biased - 1023;
    }
    exponent_low(x)
}

/// [`exponent`] of a subnormal `x`: x 2^54 is normal and exact.
#[cold]
#[inline(never)]
fn exponent_low(x: f64) -> i32 {
    field((x * TWO_54).to_bits()) - 1077
}

/// `(a + b)` for two double-doubles, normalised.
#[inline]
pub(crate) fn add(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (s, e) = two_sum(a.0, b.0);
    fast_two_sum(s, e + a.1 + b.1)
}

/// `a * b` for two double-doubles, normalised.
#[inline]
pub(crate) fn mul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (p, e) = two_prod(a.0, b.0);
    fast_two_sum(p, e + (a.0 * b.1 + a.1 * b.0))
}

/// `a / b` for two double-doubles, normalised.
#[inline]
pub(crate) fn div(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let q = a.0 / b.0;
    let (p, e) = two_prod(q, b.0);
    let r = (a.0 - p) - e + a.1 - q * b.1;
    fast_two_sum(q, r / b.0)
}

/// `1 / b` for a double-double, normalised.
#[inline]
pub(super) fn recip(b: (f64, f64)) -> (f64, f64) {
    let q = 1.0 / b.0;
    let (p, e) = two_prod(q, b.0);
    let r = (1.0 - p) - e - q * b.1;
    fast_two_sum(q, r / b.0)
}

/// `sqrt(a)` for a positive double-double, normalised.
#[inline]
pub(crate) fn sqrt(a: (f64, f64)) -> (f64, f64) {
    let s = a.0.sqrt();
    let (p, e) = two_prod(s, s);
    let r = (a.0 - p) - e + a.1;
    fast_two_sum(s, r / (2.0 * s))
}

/// Ziv's rounding test, in the form `CRlibm` uses (Ziv, "Fast evaluation of elementary
/// mathematical functions with correctly rounded last bit", ACM TOMS 17, 1991; de
/// Dinechin, Lauter and Muller, "Fast and correctly rounded logarithms in
/// double-precision", RAIRO-ITA 41, 2007), with its constant derived here: whether every
/// real within `eps |hi|` of `hi + lo` rounds to `hi`, for a normal nonzero `hi`, a `lo`
/// whose product with `e` does not underflow, and `e > (1 + 2^-53) / (1 - 2^54 eps)`.
///
/// Derivation (round to nearest). Let `w = fl(lo e)`, so `|lo| e <= |w| (1 + 2^-53)`.
/// The test `hi + w == hi` holds only if `|w|` is at most half the gap `g` between `hi`
/// and its neighbour on the side of `lo`, so `|lo| <= (g/2)(1 + 2^-53)/e`. For
/// `hi` in `[2^k, 2^(k+1))` that half-gap is `2^(k-53)`, or `2^(k-54)` below an exact
/// power of two, and so never below `2^-54 |hi|`. A real `v` with `|v - hi - lo| <= eps
/// |hi|` then has `|v - hi| <= (g/2)(1 + 2^-53)/e + eps |hi| < g/2` exactly when
/// `eps |hi| < (g/2)(1 - (1 + 2^-53)/e)`, which `eps < 2^-54 (1 - (1 + 2^-53)/e)`
/// guarantees: `v` is strictly inside the rounding interval of `hi`, no tie included.
///
/// Each fast path below states its own `eps` and the `e` it uses. The `eps` covers the
/// fast path's error and the double-double path's together, both against the same exact
/// value, so a passing test means the double-double path rounds to the same `hi`: the
/// fast path changes no result, only how often the slow path runs.
#[inline]
pub(super) fn rounds_to_hi(hi: f64, lo: f64, e: f64) -> bool {
    hi + lo * e == hi
}

/// The rounded `hi + lo` when every real within `r |hi|` of it rounds the same way, else
/// `accurate()`. For a normalised pair with a finite nonzero `hi`, a normal result, and
/// `r` above the pair's proven relative error bound by the margin below, `r <= 2^-56`.
///
/// First [`rounds_to_hi`] with `e = 1 + 2^54 r`, whose `eps = 2^-54 (1 - (1 + 2^-53)/e)`
/// is above `r (1 - 2^54 r) - 2^-107`. The bound must be below that: half of `r` always is,
/// and for a smaller `r` nearly all of it. Three operations. When it fails, [`round_ball`] (whether the ends' bits agree, a little
/// sharper), then the accurate phase.
#[inline]
pub(super) fn round_or(hi: f64, lo: f64, r: f64, accurate: impl FnOnce() -> f64) -> f64 {
    match round_if(hi, lo, r) {
        Some(v) => v,
        None => accurate(),
    }
}

/// [`round_or`], with `None` where it needs `accurate()`.
#[inline]
pub(super) fn round_if(hi: f64, lo: f64, r: f64) -> Option<f64> {
    if rounds_to_hi(hi, lo, 1.0 + r * TWO_54) {
        return Some(hi);
    }
    round_ball_far(hi, lo, r * hi.abs())
}

/// [`round_ball`], after the first test of [`round_if`].
#[inline] // A call returns the `Option` through memory, which made `cosh` and `sinh` slower on wasm32.
fn round_ball_far(hi: f64, lo: f64, err: f64) -> Option<f64> {
    round_ball(hi, lo, err)
}

/// [`round_ball`], else `accurate()`, for an error stated absolutely (`err` as [`round_ball`]
/// needs it).
#[inline]
pub(super) fn round_ball_or(hi: f64, lo: f64, err: f64, accurate: impl FnOnce() -> f64) -> f64 {
    match round_ball(hi, lo, err) {
        Some(v) => v,
        None => cold(accurate),
    }
}

#[cold]
#[inline(never)]
fn cold(accurate: impl FnOnce() -> f64) -> f64 {
    accurate()
}

/// [`round_or`] for `(hi + lo) 2^k`, any `k`, also when the result is subnormal or
/// overflows (the test is on the unscaled pair; [`round_ball_scaled`] then rounds the
/// ends as scaled reals).
#[allow(clippy::inline_always)] // `#[inline]` left it out of line in `powf` (7 instructions a call)
#[inline(always)]
pub(super) fn round_scaled_or(
    hi: f64,
    lo: f64,
    r: f64,
    k: i32,
    accurate: impl FnOnce() -> f64,
) -> f64 {
    match round_scaled_if(hi, lo, r, k) {
        Some(v) => v,
        None => accurate(),
    }
}

/// [`round_scaled_or`], with `None` where it needs `accurate()`.
#[allow(clippy::inline_always)] // As `round_scaled_or`.
#[inline(always)]
pub(super) fn round_scaled_if(hi: f64, lo: f64, r: f64, k: i32) -> Option<f64> {
    if rounds_to_hi(hi, lo, 1.0 + r * TWO_54)
        && let Some(v) = scale_normal(hi, k)
    {
        return Some(v);
    }
    round_ball_scaled(hi, lo, r * hi.abs(), k)
}

const TWO_54: f64 = 18_014_398_509_481_984.0;

/// `hi` rounded with `lo`, if every real within `err` of `hi + lo` rounds to the same
/// double; `None` when one might not. For a normalised pair with `hi` finite and `err`
/// well below `ulp(hi)`.
///
/// Rounding is monotone, so it suffices that the two ends round alike. The ends are
/// computed: `lo -/+ err` is rounded once (by at most `2^-53 (|lo| + err)`, below `2^-104
/// |hi|`), and each caller's `err` exceeds its proven bound by more than that (research
/// note 70, section 4, has the margins), so the computed ends lie outside the exact
/// ones; `hi + (lo -/+ err)` then rounds them as the reals they are.
#[inline]
pub(super) fn round_ball(hi: f64, lo: f64, err: f64) -> Option<f64> {
    let a = hi + (lo - err);
    let b = hi + (lo + err);
    if a == b { Some(a) } else { None }
}

/// [`round_ball`] for `(hi + lo) 2^k`, also when the result is subnormal or overflows
/// (`err` for the unscaled pair, any `k`): then each end is rounded by [`round_scaled`],
/// the one rounding of the scaled real.
#[inline] // As `round_ball_far`.
pub(super) fn round_ball_scaled(hi: f64, lo: f64, err: f64, k: i32) -> Option<f64> {
    let l0 = lo - err;
    let l1 = lo + err;
    let a = hi + l0;
    if a == hi + l1
        && let Some(r) = scale_normal(a, k)
    {
        return Some(r);
    }
    let (ah, al) = fast_two_sum(hi, l0);
    let (bh, bl) = fast_two_sum(hi, l1);
    let ra = round_scaled(ah, al, k);
    let rb = round_scaled(bh, bl, k);
    if ra.to_bits() == rb.to_bits() {
        Some(ra)
    } else {
        None
    }
}

/// A table entry, with a zero fallback that a masked index never reaches (library code
/// may not index unchecked).
#[inline]
pub(super) fn at<T: Copy + Default, const N: usize>(table: &[T; N], i: usize) -> T {
    table.get(i).copied().unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounding_and_powers() {
        assert_eq!(round_int(2.5), 2.0);
        assert_eq!(round_int(3.5), 4.0);
        assert_eq!(round_int(-2.5), -2.0);
        assert_eq!(pow2(-1022), f64::MIN_POSITIVE);
        assert_eq!(pow2(0), 1.0);
        assert_eq!(exponent(1.0), 0);
        assert_eq!(exponent(f64::from_bits(1)), -1074);
        assert_eq!(exponent(f64::MIN_POSITIVE), -1022);
        assert_eq!(exponent(-3.0), 1);
        // The significand from the bits, at both ends of the exponent range.
        assert_eq!(mantissa(f64::MAX), 2.0 - f64::EPSILON);
        assert_eq!(mantissa(-f64::MAX), -(2.0 - f64::EPSILON));
        assert_eq!(mantissa(f64::from_bits(1)), 1.0);
        assert_eq!(mantissa(f64::from_bits(3)), 1.5);
        assert_eq!(mantissa(f64::MIN_POSITIVE), 1.0);
        assert_eq!(mantissa(-0.75), -1.5);
    }

    #[test]
    fn scaling_rounds_once() {
        let tiny = f64::from_bits(1);
        assert_eq!(scale(1.0, -1074), tiny);
        assert_eq!(scale(1.5, -1075), tiny);
        assert_eq!(scale(f64::from_bits(3), 1074), 3.0);
        assert_eq!(scale(f64::MAX, -2099), 0.0);
        assert_eq!(scale(1.0, -1076), 0.0);
        assert_eq!(scale(1.0, 1024), f64::INFINITY);
        assert_eq!(scale(0.75, 1024), 0.75 * pow2(1023) * 2.0);
        assert_eq!(scale(3.0, -2000), 0.0);
        // The largest exponent (2^-1023 is no normal double) scaled into the subnormals:
        // (2 - 2^-52) 2^-1023 is half-way below 2^-1022 and ties to it (even); the others
        // round to the nearest grid point.
        assert_eq!(scale(f64::MAX, -2046), f64::MIN_POSITIVE);
        assert_eq!(scale(f64::MAX, -2050), f64::from_bits(1 << 48));
        assert_eq!(scale(f64::MAX, -2097), 2.0 * tiny);
        assert_eq!(scale(-f64::MAX, -2098), -tiny);
        assert_eq!(scale(f64::MAX, -2099), 0.0);
        assert_eq!(scale(f64::MAX, -1000), f64::MAX * pow2(-1000));
        // Non-finite values pass through.
        assert!(scale(f64::NAN, -2000).is_nan());
        assert_eq!(scale(f64::INFINITY, -2000), f64::INFINITY);
        assert_eq!(scale(f64::NEG_INFINITY, 2000), f64::NEG_INFINITY);
        // A half-way hi that lo pushes up, and one it pushes down.
        assert_eq!(round_scaled(1.0, 1e-20, -1075), tiny);
        assert_eq!(round_scaled(1.0, -1e-20, -1075), 0.0);
        assert_eq!(round_scaled(1.0, 0.0, -1075), 0.0);
        assert_eq!(round_scaled(1.5, 0.0, -1074), 2.0 * tiny);
        assert_eq!(round_scaled(1.5, -1e-20, -1074), tiny);
        assert_eq!(round_scaled(-1.5, 1e-20, -1074), -tiny);
        assert_eq!(round_scaled(1.25, 1e-20, -1073), 3.0 * tiny);
        assert_eq!(round_scaled(1.0, 0.0, 1024), f64::INFINITY);
        assert_eq!(round_scaled(1.5, 0.0, 1023), 1.5 * pow2(1023));
        assert_eq!(round_scaled(1.0, 0.0, -1022), f64::MIN_POSITIVE);
    }
}
