// Written for solidcorex. Apache-2.0.
//! The slow paths of `atan`, `atan2`, `asin` and `acos` (the fast ones are in `angle`), all on
//! one double-double arctangent of a ratio in `[0, 1]`.
//!
//! Kernel: `t = c + (t - c)` with `c = i/64` the nearest table point, and
//! `atan(t) = atan(c) + atan(d)`, `d = (t - c)/(1 + t c)`, `|d| <= 1/128`; `atan(d)` is
//! its series to `d^9` (truncation below `2^-73`).
//!
//! Rounding: each function rounds that kernel's double-double with a Ziv test
//! ([`FAST_ERR`]); when it fails, again with the series carried in double-double
//! ([`PRECISE_ERR`]); then the multi-precision fallback. `acos` starts with the second.
//!
//! All here follows a version with a proof (research note 70, section 4.4, says where it is), so
//! the names, the expressions and the order of the operations stay as they are. Each value that
//! [`atan_phases`], [`atan2_phases`], [`asin_phases`] and [`acos_phases`] give is the double
//! nearest to the true angle. The multi-precision fallback in `accurate` has a proof too.

use super::accurate;
use super::dd::{self, at, round_int};
use super::tables::{ATAN_TAB, PI, PI3O4, PIO2, PIO4};
use crate::eft::{fast_two_sum, two_prod, two_sum};

/// `atan(t)` as a double-double for a double-double `t` in `[0, 1 + 1/128)`, the series by
/// [`finish`] (`P` false) or [`finish_precise`] (`P` true).
fn atan_dd<const P: bool>(t: (f64, f64)) -> (f64, f64) {
    let (th, tl) = t;
    let i = round_int(th * 64.0);
    let c = i * STEP;
    // d = (t - c) / (1 + t c); th - c is exact.
    let num = fast_two_sum(th - c, tl);
    let (p, pe) = two_prod(th, c);
    let (s, se) = fast_two_sum(1.0, p);
    let den = fast_two_sum(s, se + pe + tl * c);
    finish_any::<P>(i, dd::div(num, den))
}

/// `atan(n/d)` as a double-double for double-doubles with `n/d` in `[0, 1 + 1/128)`
/// and `|d| >= 2^-500`, without forming the ratio: `d' = (n - c d)/(d + c n)`, one
/// division where `atan_dd(n/d)` would take two.
fn atan_ratio<const P: bool>(n: (f64, f64), d: (f64, f64)) -> (f64, f64) {
    let i = round_int(n.0 / d.0 * 64.0);
    let c = i * STEP;
    let (p, pe) = two_prod(c, d.0);
    let num = dd::add(n, (-p, -(pe + c * d.1)));
    let (q, qe) = two_prod(c, n.0);
    let den = dd::add(d, (q, qe + c * n.1));
    finish_any::<P>(i, dd::div(num, den))
}

#[allow(clippy::inline_always)] // a const generic per phase: inlined, `P = false` drops the precise tail
#[inline(always)]
fn finish_any<const P: bool>(i: f64, d: (f64, f64)) -> (f64, f64) {
    if P {
        finish_precise(i, d)
    } else {
        finish(i, d)
    }
}

/// The relative error of the double-double results with [`finish`], twice its bound. The
/// series' tail, below `|d|^3/3 <= 2^-15.6 |d|`, is in doubles to `2^-50.7` of itself
/// (five roundings): `2^-66.3 |d|`. The dropped `-dl d^2` of `atan(dh + dl)` is below
/// `2^-67 |d|`, the final low sum's roundings below `2^-68.6 |d|`, the truncation
/// (`d^11/11`) below `2^-73.5 |d|`, the ratio `d` (one corrected division of
/// double-double sums) within `2^-91` in the proof. So `2^-65.3 |d|`, and `|d| <=
/// 1.0003 atan(t)`; the table and the `pi/2 -` and `pi -` steps, which take a value at most
/// the result, add far less. The proof has `2^-65.3` for the results of all the functions.
const FAST_ERR: f64 = 4.4032290636799467e-20; // 2^-64.3

/// [`FAST_ERR`] with [`finish_precise`]: twice `2^-79`. The proof has `2^-79.7` for that
/// function, and `2^-79.2` with the ratio, the steps and, for `asin` and `acos`, the
/// `2^-101` of `sqrt(1 - a^2)`.
const PRECISE_ERR: f64 = 3.308722450212111e-24; // 2^-78

/// The distance of two table points.
const STEP: f64 = 1.0 / 64.0;

const FIFTH: f64 = 0.2;
const SEVENTH: f64 = f64::from_bits(0x3fc2492492492492); // 1/7
const NINTH: f64 = 1.0 / 9.0;
const ELEVENTH: f64 = 1.0 / 11.0;

/// `1/3` as a double-double.
const THIRD: (f64, f64) = (
    f64::from_bits(0x3fd5555555555555),
    f64::from_bits(0x3c75555555555555),
);

/// [`finish`] with the series' `d^3 (-1/3 + w)` in double-double: `w` (below `2^-16.3`)
/// within `2^-67.3`, so the tail within `2^-81.3 |d|`; the truncation (`d^13/13`) below
/// `2^-87.7 |d|`; the low sum adds only values below `2^-51 |d|`, and `dl` enters with
/// its `1 - d^2`. By hand that is `2^-81 |d|`; the proof has `2^-79.7 |d|`.
#[inline(never)]
fn finish_precise(i: f64, d: (f64, f64)) -> (f64, f64) {
    let (dh, dl) = d;
    let (d2, d2e) = two_prod(dh, dh);
    let w = d2 * (FIFTH + d2 * (-SEVENTH + d2 * (NINTH - d2 * ELEVENTH)));
    let (ph, pe) = two_sum(-THIRD.0, w);
    let (c3, c3e) = two_prod(d2, dh);
    let tail = dd::mul((c3, c3e + d2e * dh), (ph, pe - THIRD.1));
    let (ah, al) = at(&ATAN_TAB, i as usize);
    let (s, se) = two_sum(ah, dh);
    let (s2, s2e) = two_sum(s, tail.0);
    fast_two_sum(s2, se + s2e + al + tail.1 + dl * (1.0 - d2))
}

/// `atan(i/64) + atan(d)` for `|d| <= 1/128`.
fn finish(i: f64, d: (f64, f64)) -> (f64, f64) {
    let (dh, dl) = d;
    let d2 = dh * dh;
    let tail = dh * d2 * (-THIRD.0 + d2 * (FIFTH + d2 * (-SEVENTH + d2 * NINTH)));
    let (ah, al) = at(&ATAN_TAB, i as usize);
    let (s, se) = two_sum(ah, dh);
    fast_two_sum(s, se + al + dl + tail)
}

/// `a - b` for two double-doubles.
fn sub(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    dd::add(a, (-b.0, -b.1))
}

/// Below this, `atan x` and `asin x` round to `x`.
const TINY: f64 = 7.450580596923828e-9; // 2^-27

/// Below this, `atan2(y, x)` for `x > 0` is `y/x` rounded: `y/x` is itself rounded, so
/// the series' next term must be far below an ulp, not just below half of one.
const RATIO_TINY: f64 = 8.673_617_379_884_035e-19; // 2^-60

/// Above this, `atan x` rounds to `pi/2`.
const BIG: f64 = 1_152_921_504_606_846_976.0; // 2^60

/// `atan(x)` where the rounding test of `angle::atan` fails, and for the arguments that it
/// does not take.
#[cold]
#[inline(never)]
pub(super) fn atan_rare(x: f64) -> f64 {
    match atan_phases(x) {
        Some(r) => r,
        None => accurate::atan(x.abs()).copysign(x),
    }
}

/// [`atan_rare`], with `None` where it needs the multi-precision phase: `2^-27 <= |x| <= 2^60`.
#[inline]
fn atan_phases(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    let a = x.abs();
    if a < TINY {
        return Some(x);
    }
    let r = if a > BIG {
        // pi/2 - 1/a rounds to pi/2.
        PIO2.0
    } else if let Some(r) = atan_fast(a) {
        r
    } else {
        atan_slow(a)?
    };
    Some(r.copysign(x))
}

/// `atan(a)` for `a` in `[2^-27, 2^60]`.
#[allow(clippy::inline_always)] // inlined into each phase, so `P` folds away
#[inline(always)]
fn atan_pos<const P: bool>(a: f64) -> (f64, f64) {
    if a > 1.0 {
        // atan(a) = pi/2 - atan(1/a).
        sub(PIO2, atan_ratio::<P>((1.0, 0.0), (a, 0.0)))
    } else {
        atan_dd::<P>((a, 0.0))
    }
}

/// Phase 1 of `atan(a)`.
#[inline]
fn atan_fast(a: f64) -> Option<f64> {
    let (h, l) = atan_pos::<false>(a);
    dd::round_if(h, l, FAST_ERR)
}

/// Phase 2 of `atan(a)`.
#[inline(never)]
fn atan_slow(a: f64) -> Option<f64> {
    let (h, l) = atan_pos::<true>(a);
    dd::round_if(h, l, PRECISE_ERR)
}

/// `atan2(y, x)`, with C99's special values, where the rounding test of `angle::atan2` fails,
/// and for the arguments that it does not take.
#[cold]
#[inline(never)]
pub(super) fn atan2_rare(y: f64, x: f64) -> f64 {
    match atan2_phases(y, x) {
        Some(r) => r,
        None => accurate::atan2(y, x),
    }
}

/// [`atan2_rare`], with `None` where it needs the multi-precision phase: `x` and `y` are then
/// finite and not zero.
#[inline]
fn atan2_phases(y: f64, x: f64) -> Option<f64> {
    if x.is_nan() || y.is_nan() {
        return Some(f64::NAN);
    }
    let (ax, ay) = (x.abs(), y.abs());
    let x_neg = x.is_sign_negative();
    let r = if ay == 0.0 {
        if x_neg { PI.0 } else { 0.0 }
    } else if ax == 0.0 {
        PIO2.0
    } else if ay == f64::INFINITY {
        if ax == f64::INFINITY {
            if x_neg { PI3O4.0 } else { PIO4.0 }
        } else {
            PIO2.0
        }
    } else if ax == f64::INFINITY {
        if x_neg { PI.0 } else { 0.0 }
    } else if ax < ay * RATIO_TINY {
        // pi/2 - x/y rounds to pi/2.
        PIO2.0
    } else if ay < ax * RATIO_TINY {
        if !x_neg {
            return small_ratio(y, x);
        }
        // pi - y/x rounds to pi.
        PI.0
    } else if let Some(r) = atan2_fast(ay, ax, x_neg) {
        r
    } else {
        atan2_slow(ay, ax, x_neg)?
    };
    Some(r.copysign(y))
}

/// `atan2(y, x)` for finite `y` and `x`, `0 < x`, `y` not zero and `|y/x| < 2^-60`: `y/x`, or `None`
/// where that is not certain.
///
/// atan(t) = t (1 - t^2/3 + ...) with t^2/3 below 2^-121. A normal y/x is no midpoint, and no
/// closer to one than 2^-108 of itself (a midpoint m has 54 significant bits, so y - m x is a
/// multiple of the last place of m x, or of that of y, and it is not 0): atan(y/x) rounds as y/x
/// does. A subnormal ratio can be a midpoint, and one just below 2^-1022 can round up to it, so
/// only a quotient above it passes.
#[inline]
fn small_ratio(y: f64, x: f64) -> Option<f64> {
    let q = y / x;
    if q.abs() > f64::MIN_POSITIVE {
        Some(q)
    } else {
        None
    }
}

/// Phase 1 of `atan2(ay, ax)`, or of `atan2(ay, -ax)` for `x_neg`.
#[inline]
fn atan2_fast(ay: f64, ax: f64, x_neg: bool) -> Option<f64> {
    let (h, l) = atan2_finite::<false>(ay, ax, x_neg);
    dd::round_if(h, l, FAST_ERR)
}

/// Phase 2 of [`atan2_fast`]'s angle.
#[inline(never)]
fn atan2_slow(ay: f64, ax: f64, x_neg: bool) -> Option<f64> {
    let (h, l) = atan2_finite::<true>(ay, ax, x_neg);
    dd::round_if(h, l, PRECISE_ERR)
}

/// `atan2(ay, ax)` for finite positive `ay` and `ax`, mirrored to `pi - ...` when `x`
/// was negative, before the sign of `y`: a result of at least `2^-60` (the tiny ratios
/// are handled before), so normal.
#[allow(clippy::inline_always)] // inlined into each phase, so `P` folds away
#[inline(always)]
fn atan2_finite<const P: bool>(ay: f64, ax: f64, x_neg: bool) -> (f64, f64) {
    let (mn, mx) = if ay > ax { (ax, ay) } else { (ay, ax) };
    // Far from 1, scale the larger into [1, 2), so the error terms of the products cannot
    // underflow. This is exact, because the smaller is at least 2^-62 of the larger.
    let e = dd::exponent(mx);
    let (mn, mx) = if (-300..=300).contains(&e) {
        (mn, mx)
    } else {
        (dd::scale(mn, -e), dd::scale(mx, -e))
    };
    let mut th = atan_ratio::<P>((mn, 0.0), (mx, 0.0));
    if ay > ax {
        th = sub(PIO2, th);
    }
    if x_neg {
        th = sub(PI, th);
    }
    th
}

/// `sqrt(1 - a^2)` as a double-double for `a` in `[0, 1]`, with `a^2` exact.
fn cos_of_sin(a: f64) -> ((f64, f64), f64) {
    let (p, pe) = two_prod(a, a);
    let w = dd::add(two_sum(1.0, -p), (-pe, 0.0));
    (if w.0 <= 0.0 { (0.0, 0.0) } else { dd::sqrt(w) }, p)
}

/// `asin(x)` where the rounding test of `angle::asin` fails, and for the arguments that it
/// does not take.
#[cold]
#[inline(never)]
pub(super) fn asin_rare(x: f64) -> f64 {
    match asin_phases(x) {
        Some(r) => r,
        None => accurate::asin(x.abs()).copysign(x),
    }
}

/// [`asin_rare`], with `None` where it needs the multi-precision phase: `2^-27 <= |x| <= 1`.
#[inline]
fn asin_phases(x: f64) -> Option<f64> {
    let a = x.abs();
    if x.is_nan() || a > 1.0 {
        return Some(f64::NAN);
    }
    if a < TINY {
        return Some(x);
    }
    let r = if let Some(r) = asin_fast(a) {
        r
    } else {
        asin_slow(a)?
    };
    Some(r.copysign(x))
}

/// `asin(a)` for `a` in `[2^-27, 1]`.
#[allow(clippy::inline_always)] // inlined into each phase, so `P` folds away
#[inline(always)]
fn asin_pos<const P: bool>(a: f64) -> (f64, f64) {
    let (c, p) = cos_of_sin(a);
    if p <= 0.5 {
        atan_ratio::<P>((a, 0.0), c)
    } else {
        sub(PIO2, atan_ratio::<P>(c, (a, 0.0)))
    }
}

/// Phase 1 of `asin(a)`.
#[inline]
fn asin_fast(a: f64) -> Option<f64> {
    let (h, l) = asin_pos::<false>(a);
    dd::round_if(h, l, FAST_ERR)
}

/// Phase 2 of `asin(a)`.
#[inline(never)]
fn asin_slow(a: f64) -> Option<f64> {
    let (h, l) = asin_pos::<true>(a);
    dd::round_if(h, l, PRECISE_ERR)
}

/// `acos(x)` where the rounding test of `angle::acos` fails, and for the arguments that it
/// does not take: [`acos_dd`] with [`PRECISE_ERR`], else the multi-precision fallback.
#[cold]
#[inline(never)]
pub(super) fn acos_rare(x: f64) -> f64 {
    match acos_phases(x) {
        Some(r) => r,
        None => accurate::acos(x),
    }
}

/// [`acos_rare`], with `None` where it needs the multi-precision phase: `2^-60 <= |x| <= 1`.
#[inline]
fn acos_phases(x: f64) -> Option<f64> {
    let a = x.abs();
    if x.is_nan() || a > 1.0 {
        return Some(f64::NAN);
    }
    if a < RATIO_TINY {
        // pi/2 - x rounds to pi/2.
        return Some(PIO2.0);
    }
    let (h, l) = acos_dd(x, a);
    // acos(1) is 0 exactly, which passes; otherwise the result is above 2^-27.
    let r = dd::round_if(h, l, PRECISE_ERR)?;
    Some(r)
}

/// `acos(x)` for `x` in `[-1, 1]` (`a = |x|`) in double-double, with the precise series.
fn acos_dd(x: f64, a: f64) -> (f64, f64) {
    let (c, p) = cos_of_sin(a);
    // acos(a) for a = |x|, then pi - that for negative x.
    let r = if p <= 0.5 {
        sub(PIO2, atan_ratio::<true>((a, 0.0), c))
    } else {
        atan_ratio::<true>(c, (a, 0.0))
    };
    if x < 0.0 { sub(PI, r) } else { r }
}
