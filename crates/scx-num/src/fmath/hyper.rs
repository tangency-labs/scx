// Written for solidcorex. Apache-2.0.
//! The paths of the hyperbolic functions and their inverses for the arguments that the fast paths
//! (in `hyper_fast` and `hyper_inverse`) leave: the `*_rare` functions. Each is a whole function:
//! it is right for every argument.
//!
//! `sinh`, `cosh`, both at once, `tanh` and `e^x - 1`, from the double-double exponential;
//! near zero, from their series. `asinh`, `acosh` and `atanh`, from the double-double `ln(1 + t)`.
//!
//! The double-double phase of each function (`*_dd` or `*_phase`) also has the special values. It
//! gives `None` where its rounding test fails, and then the last phase in `accurate` decides. All
//! of this follows a version with a proof: research note 70, sections 4.1 and 4.2a, says where it
//! is and what it covers.

use super::accurate;
use super::dd::{self, round_ball, round_if, round_scaled_if};
use super::exp::{EXP_ERR, exp_core};
use super::log::{LN_1P_ERR, ln_1p_dd, ln_twice_dd};
use crate::eft::{fast_two_sum, two_prod, two_sum};

/// Below this, `sinh x` and `tanh x` round to `x` and `cosh x` to 1.
const TINY: f64 = 7.450580596923828e-9; // 2^-27

/// Below this, the series; above, `e^x` and `e^-x` (whose difference then loses at most
/// three bits).
const SERIES: f64 = 0.125;

/// Above this, `e^-x` is below `2^-104` of `e^x`.
const ONE_SIDED: f64 = 36.0;

/// The rounding test's error radii (`docs/research/70-fmath-correct-rounding.md`), each
/// at least twice its bound: the series of `sinh` below `2^-69` relative (the doubles' tail, about
/// `2^-19` of the result, to `2^-52` of itself), its quotient by that of `cosh` (within
/// `2^-67.4`) below `2^-67`, and `cosh`
/// through `e^a` below `2^-68` (it adds and loses nothing). `sinh` and `tanh` through
/// `e^a` state theirs absolutely, from `e^a`'s `2^-68` (`EXP_ERR` is twice it): their
/// subtraction cancels, by up to `coth a < 8.1` and `2q / tanh a < 7.1`.
const SERIES_ERR: f64 = 6.776263578034403e-21; // 2^-67
const TANH_SERIES_ERR: f64 = 1.3552527156068805e-20; // 2^-66
const COSH_ERR: f64 = 6.776263578034403e-21; // 2^-67
/// The double-double sums' and reciprocals' part, `2^-100`, twice over.
const DD_ERR: f64 = 1.5777218104420236e-30; // 2^-99

/// `1/6` as a double-double.
const SIXTH: f64 = 1.0 / 6.0;
const SIXTH_LOW: f64 = 9.251_858_538_542_97e-18;
/// `1/5!`, `1/7!` and so on, rounded: the rest of the series of `sinh`.
const S5: f64 = 1.0 / 120.0;
const S7: f64 = 1.0 / 5040.0;
const S9: f64 = 1.0 / 362_880.0;
const S11: f64 = 1.0 / 39_916_800.0;
const S13: f64 = 1.605_904_383_682_161_3e-10;
/// `1/4!`, `1/6!` and so on, rounded: the rest of the series of `cosh`.
const C4: f64 = 1.0 / 24.0;
const C6: f64 = 1.0 / 720.0;
const C8: f64 = 1.0 / 40_320.0;
const C10: f64 = 2.755_731_922_398_589e-7;
const C12: f64 = 1.0 / 479_001_600.0;

/// `sinh(x)` for `|x| < 1/8` as a double-double: `x + x^3/6` in double-double, the
/// rest of the series to `x^13/13!` in doubles (truncation below `2^-68` relative).
fn sinh_series(x: f64) -> (f64, f64) {
    let x2 = two_prod(x, x);
    let x3 = dd::mul(x2, (x, 0.0));
    let lead = dd::mul(x3, (SIXTH, SIXTH_LOW));
    let t = x2.0;
    let rest = x3.0 * t * (S5 + t * (S7 + t * (S9 + t * (S11 + t * S13))));
    let (s, e) = fast_two_sum(x, lead.0);
    fast_two_sum(s, e + lead.1 + rest)
}

/// `cosh(x)` for `|x| < 1/8` as a double-double: `1 + x^2/2` in double-double, the rest
/// of the series to `x^12/12!` in doubles.
fn cosh_series(x: f64) -> (f64, f64) {
    let (th, tl) = two_prod(x, x);
    let rest = th * th * cosh_tail(th);
    let (s, e) = fast_two_sum(1.0, 0.5 * th);
    fast_two_sum(s, e + 0.5 * tl + rest)
}

/// `(cosh x - 1 - t/2) / t^2` for `t = x^2 < 1/64`: the series to `x^12/12!`.
#[inline]
fn cosh_tail(t: f64) -> f64 {
    C4 + t * (C6 + t * (C8 + t * (C10 + t * C12)))
}

/// `e^a` as a double-double, for `0 <= a <= 64`.
fn exp_dd(a: f64) -> (f64, f64) {
    let ((h, l), m) = exp_core(a, 0.0);
    let p = dd::pow2(m);
    (h * p, l * p)
}

/// `e^a / 2` rounded, for `a > ONE_SIDED` (`cosh a`, and `sinh a` for `a > 0`), where the rounding
/// test passes.
#[inline]
fn half_exp(a: f64) -> Option<f64> {
    if a > 711.0 {
        return Some(f64::INFINITY);
    }
    let ((h, l), m) = exp_core(a, 0.0);
    round_scaled_if(h, l, EXP_ERR, m - 1)
}

/// `(e + r) / 2` rounded, for `e = e^a` and `r = e^-a`, where the rounding test passes.
#[inline]
fn half_sum(e: (f64, f64), r: (f64, f64)) -> Option<f64> {
    let (h, l) = dd::add(e, r);
    round_if(0.5 * h, 0.5 * l, COSH_ERR)
}

/// `(e - r) / 2` rounded, as [`half_sum`], for `a >= SERIES`.
#[inline]
fn half_difference(e: (f64, f64), r: (f64, f64)) -> Option<f64> {
    let (h, l) = dd::add(e, (-r.0, -r.1));
    // e^a and e^-a each within 2^-68 (relative), the sum within 2^-104.
    let err = EXP_ERR * 0.5 * (e.0 + r.0) + DD_ERR * h;
    round_ball(0.5 * h, 0.5 * l, err)
}

/// `sinh(a)` rounded, for `TINY <= a < SERIES`, where the rounding test passes.
#[inline]
fn sinh_low(a: f64) -> Option<f64> {
    let (h, l) = sinh_series(a);
    round_if(h, l, SERIES_ERR)
}

/// `r` with the sign of `x`.
#[inline]
fn signed(r: Option<f64>, x: f64) -> Option<f64> {
    let v = r?;
    Some(v.copysign(x))
}

/// `sinh(x)`.
#[cold]
#[inline(never)]
pub(super) fn sinh_rare(x: f64) -> f64 {
    match sinh_dd(x) {
        Some(r) => r,
        None => accurate::sinh(x.abs()).copysign(x),
    }
}

/// `sinh(x)` for the special values and where the rounding test of the double-double phase
/// passes; `None` for the arguments that `accurate::sinh` takes.
#[inline]
fn sinh_dd(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    if x.is_infinite() {
        return Some(x);
    }
    let a = x.abs();
    if a < TINY {
        return Some(x);
    }
    if a < SERIES {
        return signed(sinh_low(a), x);
    }
    if a <= ONE_SIDED {
        let e = exp_dd(a);
        return signed(half_difference(e, dd::recip(e)), x);
    }
    signed(half_exp(a), x)
}

/// `cosh(x)`.
#[cold]
#[inline(never)]
pub(super) fn cosh_rare(x: f64) -> f64 {
    match cosh_dd(x) {
        Some(r) => r,
        None => accurate::cosh(x.abs()),
    }
}

/// `cosh(x)`, as [`sinh_dd`].
#[inline]
fn cosh_dd(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    let a = x.abs();
    if a < TINY {
        return Some(1.0);
    }
    if a <= ONE_SIDED {
        let e = exp_dd(a);
        return half_sum(e, dd::recip(e));
    }
    half_exp(a)
}

/// `(sinh(x), cosh(x))`, each with the bits of [`sinh_rare`] and [`cosh_rare`] (the same rounding
/// tests and fallbacks), the exponential and its reciprocal taken once for both.
#[cold]
#[inline(never)]
pub(super) fn sinh_cosh_rare(x: f64) -> (f64, f64) {
    let (s, c) = sinh_cosh_dd(x);
    let s = match s {
        Some(r) => r,
        None => accurate::sinh(x.abs()).copysign(x),
    };
    let c = match c {
        Some(r) => r,
        None => accurate::cosh(x.abs()),
    };
    (s, c)
}

/// The results of [`sinh_dd`] and [`cosh_dd`].
#[inline]
fn sinh_cosh_dd(x: f64) -> (Option<f64>, Option<f64>) {
    if x.is_nan() {
        return (Some(f64::NAN), Some(f64::NAN));
    }
    if x.is_infinite() {
        return (Some(x), Some(f64::INFINITY));
    }
    let a = x.abs();
    if a < TINY {
        return (Some(x), Some(1.0));
    }
    if a <= ONE_SIDED {
        let e = exp_dd(a);
        let r = dd::recip(e);
        let c = half_sum(e, r);
        if a < SERIES {
            return (signed(sinh_low(a), x), c);
        }
        return (signed(half_difference(e, r), x), c);
    }
    let r = half_exp(a);
    (signed(r, x), r)
}

/// `tanh(x)`.
#[cold]
#[inline(never)]
pub(super) fn tanh_rare(x: f64) -> f64 {
    match tanh_dd(x) {
        Some(r) => r,
        None => accurate::tanh(x.abs()).copysign(x),
    }
}

/// `tanh(x)`, as [`sinh_dd`].
#[inline]
fn tanh_dd(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    let a = x.abs();
    if a < TINY {
        return Some(x);
    }
    if a > 22.0 {
        // 1 - tanh(a) < 2e^-44 < 2^-54.
        return signed(Some(1.0), x);
    }
    if a < SERIES {
        return signed(tanh_low(a), x);
    }
    signed(tanh_high(a), x)
}

/// `tanh(a)` rounded, for `TINY <= a < SERIES`, from `sinh` and `cosh` by their series, where the
/// rounding test passes.
#[inline]
fn tanh_low(a: f64) -> Option<f64> {
    let (h, l) = dd::div(sinh_series(a), cosh_series(a));
    round_if(h, l, TANH_SERIES_ERR)
}

/// `tanh(a) = 1 - 2 / (e^(2a) + 1)` rounded, for `SERIES <= a <= 22`, where the rounding test passes.
#[inline(never)]
fn tanh_high(a: f64) -> Option<f64> {
    let e = exp_dd(2.0 * a);
    let d = dd::add(e, (1.0, 0.0));
    let q = dd::recip(d);
    let (h, l) = dd::add((1.0, 0.0), (-2.0 * q.0, -2.0 * q.1));
    // q within 2^-68 of 1/(e^(2a) + 1) (relative), the rest within 2^-100.
    let err = EXP_ERR * 2.0 * q.0 + DD_ERR * h;
    round_ball(h, l, err)
}

/// `e^x - 1`.
#[cold]
#[inline(never)]
pub(super) fn exp_m1_rare(x: f64) -> f64 {
    match exp_m1_dd(x) {
        Some(r) => r,
        None => accurate::exp_m1(x),
    }
}

/// Below it in magnitude, `e^x - 1` rounds to `x`, but for 0.
const TINY_M1: f64 = 5.551115123125783e-17; // 2^-54

/// `e^x - 1`, as [`sinh_dd`].
#[inline]
fn exp_m1_dd(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    let a = x.abs();
    // Below 2^-54, x + x^2/2 rounds to x.
    if a < TINY_M1 {
        return Some(x);
    }
    if x < -38.0 {
        // e^-38 < 2^-54, half the step from -1 towards zero.
        return Some(-1.0);
    }
    if x > 710.0 {
        return Some(f64::INFINITY);
    }
    if a < SERIES {
        return exp_m1_low(x);
    }
    if x > 64.0 {
        // The 1 is below 2^-92 of e^x, inside the radius's margin.
        let ((h, l), m) = exp_core(x, 0.0);
        return round_scaled_if(h, l, EXP_ERR, m);
    }
    exp_m1_high(x)
}

/// `e^x - 1` rounded, for `TINY_M1 <= |x| < SERIES`, as `sinh x + (cosh x - 1)`, where the rounding
/// test passes.
#[inline]
fn exp_m1_low(x: f64) -> Option<f64> {
    // cosh x - 1 from x^2/2 in double-double and the rest of its series in doubles. The proof
    // (research note 70, section 4.1) shows that all errors together are below 9/16 of `err`.
    let (th, tl) = two_prod(x, x);
    let rest = th * th * cosh_tail(th);
    let (h, l) = dd::add(sinh_series(x), (0.5 * th, 0.5 * tl + rest));
    let err = SERIES_ERR * h.abs() + TINY_M1 * th * th;
    round_ball(h, l, err)
}

/// `e^x - 1` rounded, for `x` in `[-38, 64]` and `|x| >= SERIES`, where the rounding test passes.
#[inline]
fn exp_m1_high(x: f64) -> Option<f64> {
    let e = exp_dd(x);
    let (h, l) = dd::add(e, (-1.0, 0.0));
    // e^x within 2^-68 (relative), the sum within 2^-103 of the larger term.
    let err = EXP_ERR * e.0 + DD_ERR * (1.0 + e.0);
    round_ball(h, l, err)
}

/// From here on, `asinh a` and `acosh a` are `ln(2a) + 1/(4 a^2)` and `ln(2a) - 1/(4 a^2)` within
/// `2^-114` by the series. The proof uses only the bound `2^-80`, which is sufficient.
const FAR: f64 = 268_435_456.0; // 2^28

/// `ln(2a) + sign / (4 a^2)`, for `a >= FAR`.
fn far(a: f64, sign: f64) -> (f64, f64) {
    let (h, l) = ln_twice_dd(a);
    fast_two_sum(h, l + sign * 0.25 / a / a)
}

/// `asinh(x)` where the rounding test of the fast path fails, and for the arguments that it does
/// not take.
#[cold]
#[inline(never)]
pub(super) fn asinh_rare(x: f64) -> f64 {
    match asinh_phase(x) {
        Some(v) => v,
        None => accurate::asinh(x),
    }
}

/// The double-double phase of [`asinh_rare`], with the special values: the rounded `asinh(x)`,
/// or `None` where its rounding test fails.
#[inline]
fn asinh_phase(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    let a = x.abs();
    // Below TINY, x - x^3/6 rounds to x.
    if a < TINY || a == f64::INFINITY {
        return Some(x);
    }
    let (h, l) = if a >= FAR {
        far(a, 1.0)
    } else {
        // ln(1 + a + a^2 / (1 + sqrt(1 + a^2))): nothing cancels, so the argument is within
        // 2^-97 of itself and its logarithm within as much.
        let one = (1.0, 0.0);
        let a2 = two_prod(a, a);
        let root = dd::sqrt(dd::add(one, a2));
        let (th, tl) = dd::add((a, 0.0), dd::div(a2, dd::add(one, root)));
        ln_1p_dd(th, tl)
    };
    let v = round_if(h, l, LN_1P_ERR)?;
    Some(v.copysign(x))
}

/// `acosh(x)`, as [`asinh_rare`].
#[cold]
#[inline(never)]
pub(super) fn acosh_rare(x: f64) -> f64 {
    match acosh_phase(x) {
        Some(v) => v,
        None => accurate::acosh(x),
    }
}

/// The double-double phase of [`acosh_rare`], as [`asinh_phase`].
#[inline]
fn acosh_phase(x: f64) -> Option<f64> {
    if x.is_nan() || x < 1.0 {
        return Some(f64::NAN);
    }
    if x == 1.0 {
        return Some(0.0);
    }
    if x.is_infinite() {
        return Some(x);
    }
    let (h, l) = if x >= FAR {
        far(x, -1.0)
    } else {
        // ln(1 + d + sqrt(d (x + 1))), d = x - 1 exactly: nothing cancels.
        let d = two_sum(x, -1.0);
        let root = dd::sqrt(dd::mul(d, two_sum(x, 1.0)));
        let (th, tl) = dd::add(d, root);
        ln_1p_dd(th, tl)
    };
    round_if(h, l, LN_1P_ERR)
}

/// `atanh(x)`, as [`asinh_rare`].
#[cold]
#[inline(never)]
pub(super) fn atanh_rare(x: f64) -> f64 {
    match atanh_phase(x) {
        Some(v) => v,
        None => accurate::atanh(x),
    }
}

/// The double-double phase of [`atanh_rare`], as [`asinh_phase`].
#[inline]
fn atanh_phase(x: f64) -> Option<f64> {
    let a = x.abs();
    if x.is_nan() || a > 1.0 {
        return Some(f64::NAN);
    }
    // Below TINY, x + x^3/3 rounds to x.
    if a < TINY {
        return Some(x);
    }
    if a == 1.0 {
        return Some(f64::INFINITY.copysign(x));
    }
    // (ln(1 + a) - ln(1 - a)) / 2, two terms of one sign.
    let (mh, ml) = ln_1p_dd(-a, 0.0);
    let (h, l) = dd::add(ln_1p_dd(a, 0.0), (-mh, -ml));
    let v = round_if(0.5 * h, 0.5 * l, LN_1P_ERR)?;
    Some(v.copysign(x))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;

    fn same(x: f64) {
        let (s, c) = sinh_cosh_rare(x);
        assert_eq!(s.to_bits(), sinh_rare(x).to_bits(), "sinh {x:e}");
        assert_eq!(c.to_bits(), cosh_rare(x).to_bits(), "cosh {x:e}");
    }

    #[test]
    fn sinh_cosh_has_the_bits_of_each() {
        let edges = [TINY, SERIES, ONE_SIDED, 711.0, 710.0];
        for e in edges {
            for x in [e, e.next_up(), e.next_down()] {
                same(x);
                same(-x);
            }
        }
        for x in [
            0.0,
            -0.0,
            1e-300,
            5e-324,
            f64::INFINITY,
            -f64::INFINITY,
            1e300,
        ] {
            same(x);
        }
        let (s, c) = sinh_cosh_rare(f64::NAN);
        assert!(s.is_nan() && c.is_nan());
        let mut r = Rng::new(3);
        for _ in 0..20_000 {
            let x = r.next_signed_unit() * crate::fmath::exp2(r.next_signed_unit() * 12.0);
            same(x);
        }
    }
}
