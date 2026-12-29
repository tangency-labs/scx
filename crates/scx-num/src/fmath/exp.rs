// Written for solidcorex. Apache-2.0.
//! `exp` and `exp2`, and the double-double exponential that `powf` and the hyperbolic
//! functions build on. The fast paths of the hyperbolic functions (`hyper_fast`) take [`fast_exp`].
//!
//! `exp` and `exp2` share a fast path of their own ([`fast_exp`]); the rest share
//! [`exp_core`].
//!
//! Reduction there: `x = k ln(2)/128 + r` with `k` an integer and `|r| <= ln(2)/256`, so
//! `e^x = 2^(k/128) e^r`; the table holds `2^(j/128)` for `j = k mod 128` as a
//! double-double, and `e^r - 1` is a polynomial to `r^6` (truncation below `2^-71`).
//!
//! Speed of `exp2`, MEASURED 2026-12-26, off the repository, on a Ryzen 9 3900X, one core
//! pinned, 4,096 random inputs in `[-10, 10]`, before and after: 16 ns and 13 ns
//! (`x86-64-v3`: 12 ns and 9 ns; wasm32: 28 ns and 19 ns). Research note 70, section 4.1, has the
//! time of the slowest calls. The speed of `exp` is in the docs of `fmath`.
//!
//! All functions here follow a version with a proof. The same section says where it is and what it
//! covers.

use super::accurate;
use super::dd::{at, pow2};
use super::tables::{EXP2_I, EXP2_J, INV_LN2_128, LN2_128_HI, LN2_128_LO};
use crate::eft::{fast_two_sum, two_prod, two_prod_err, two_sum};

/// `e^(rh + rl) * 2^(k/128)` as `((hi, lo), m)`, meaning `(hi + lo) * 2^m`, for `n = k + 128 * 4096`,
/// `|rh| <= ln(2)/256` (a little over is harmless) and `|rl| <= 2^-60`. `hi` lies in `[0.99, 2.01]`.
fn exp_reduced(n: u64, rh: f64, rl: f64) -> ((f64, f64), i32) {
    // e^r - 1 = r + r^2/2 + r^3/6 + ... + r^6/720 (the next term is below 2^-71).
    let q = rh * rh * (0.5 + rh * (P3 + rh * (P4 + rh * (P5 + rh * P6))));
    let (ph, pl) = fast_two_sum(rh, rl + q + rh * rl);
    let (th, tl) = at(&EXP2_J, (n & 127) as usize);
    // 2^(j/128) (1 + p) = th + (tl + t p).
    let (a, ae) = two_prod(th, ph);
    let lo = tl + th * pl + tl * ph + ae;
    let (hi, e1) = fast_two_sum(th, a);
    (fast_two_sum(hi, e1 + lo), (n >> 7) as i32 - 4096)
}

/// `e^(xh + xl)` as `((hi, lo), m)`, meaning `(hi + lo) * 2^m`, for a double-double with
/// `|xh| < 1400` and `|xl| <= 2^-40`. Relative error below `3 2^-70`, that is `2^-68.4` (the
/// largest seen is `2^-69.2`).
#[inline] // without it, wasm32 calls it out of line, and `sinh` of 50 to 700 takes 10 ns more
pub(super) fn exp_core(xh: f64, xl: f64) -> ((f64, f64), i32) {
    let ks = xh * INV_LN2_128 + SHIFTER;
    let k = ks - SHIFTER;
    // ks is the integer SHIFTER + k, and its bits count from those of SHIFTER: n = k + 128 * 4096.
    let n = ks.to_bits() - FROM_128;
    // k * LN2_128_HI is exact (35 + 18 bits) and xh - k * LN2_128_HI is exact
    // (Sterbenz), so r = xh + xl - k ln(2)/128 to about 2^-78.
    let r1 = xh - k * LN2_128_HI;
    let (p, pe) = two_prod(k, LN2_128_LO);
    let (s, e) = two_sum(r1, -p);
    let (rh, rl) = fast_two_sum(s, e - pe + xl);
    exp_reduced(n, rh, rl)
}

// The fast path of `exp` and `exp2` is Fushimi's (https://github.com/mattiasgronlund/fushimi,
// commit 2a14f1be, `src/dyadic/exp.rs` and `src/dyadic/fast.rs`): the functions and constants
// below keep its names, expressions and order of operations, but for the count of steps, which
// starts at `FROM` so that it is never negative, and for `by_ln2`, which is the product in its
// `fast_exp_by`. All from `fast_exp` to `exp_edge` and from `by_ln2` to `exp2_edge` follows a
// version with a proof (research note 70, section 4.1, says where it is and what it covers):
// a value that they return for a finite `x` is `e^x` or `2^x` rounded to nearest, ties to even.
// `accurate::exp` and `accurate::exp2` take the arguments that the rounding test leaves. They
// have a proof too.
//
// The reduction and the split into two tables are those of CORE-MATH's `exp` (P. Zimmermann
// et al., `src/binary64/exp/exp.c`, MIT licence); no constant or table is copied from it.

/// `2^-54`: below it in magnitude, `e^x` rounds to 1.
const TINY_EXP: f64 = f64::EPSILON / 4.0;

/// The largest double below `ln(2^1024 - 2^970)` = 709.78271289338397..., from which `e^x`
/// rounds to infinity.
const MAX_ARG: f64 = f64::from_bits(0x4086_2e42_fefa_39ef);

/// `c = ln(2)/4096` cut to 31 bits, so that `k C1` is exact for `|k| < 2^22`.
const C1: f64 = f64::from_bits(0x3f26_2e42_fec0_0000);
/// `c - C1`, rounded.
const C2: f64 = f64::from_bits(0x3d3d_1cf7_9abc_9e3b);
/// `1/c`, rounded.
const INV: f64 = f64::from_bits(0x40b7_1547_652b_82fe);
/// `1/6` and `1/24`, rounded.
const P3: f64 = f64::from_bits(0x3fc5_5555_5555_5555);
const P4: f64 = f64::from_bits(0x3fa5_5555_5555_5555);
/// `1/120` and `1/720`, rounded.
const P5: f64 = 1.0 / 120.0;
const P6: f64 = 1.0 / 720.0;
/// `64 ln(2)` and `4 ln(2)`, high and low; each high part is a multiple of `2^-43`, so
/// adding it to an `x` that [`fast_exp_edge`] takes is exact.
const LN2_64_HIGH: f64 = f64::from_bits(0x4046_2e42_fefa_39f0);
const LN2_64_LOW: f64 = f64::from_bits(0xbcf9_50d8_7131_9ff0);
const LN2_4_HIGH: f64 = f64::from_bits(0x4006_2e42_fefa_3a00);
const LN2_4_LOW: f64 = f64::from_bits(0xbd00_ca86_c389_8d00);
/// `1.5 * 2^52`: adding it to `|t| < 2^51` rounds `t` to an integer, held in the low bits.
const SHIFTER: f64 = 6_755_399_441_055_744.0;
/// The bits of [`SHIFTER`], less `4096 * 1200`, so that the count of steps is never negative.
const FROM: u64 = SHIFTER.to_bits() - 4_915_200;
/// The same for the steps of [`exp_core`]: less `128 * 4096`.
const FROM_128: u64 = SHIFTER.to_bits() - 524_288;

/// `2^-53 - 2^-68` and `2^-54 - 2^-68`: half the gap from `h` to the next double, for a gap of
/// `2^-52` and of `2^-53`, less the error bound of [`fast_exp`].
const NEAR1: f64 = 32_767.0 / 295_147_905_179_352_825_856.0;
const NEAR0: f64 = 16_383.0 / 295_147_905_179_352_825_856.0;
/// `2^-53 - 2^-67` and `2^-53 + 2^-67`, the bounds of [`round_near_sub`].
const SUB_NEAR: f64 = 16_383.0 / 147_573_952_589_676_412_928.0;
const SUB_FAR: f64 = 16_385.0 / 147_573_952_589_676_412_928.0;

/// `e^(zh + zl)` as `(h, l, e)`, with `e^z 2^-e` within `2^-68` of `h + l`, `h = fl(h + l)`,
/// `1/2 < h < 2` and `e` in `-1021..=1022`, for `zh` in `[-707, 709]` and `|zl| <= 2^-40`;
/// `None` for any other `zh`, NaN too.
///
/// `z = k ln(2)/4096 + r` with `k = 4096 e + 64 j + i` and `|r| < 2^-13`, so
/// `e^z = 2^e 2^(j/64) 2^(i/4096) e^r`.
#[inline]
pub(super) fn fast_exp(zh: f64, zl: f64) -> Option<(f64, f64, i32)> {
    if !(-707.0..=709.0).contains(&zh) {
        return None;
    }
    let ks = zh * INV + SHIFTER;
    let kf = ks - SHIFTER;
    // ks is the integer SHIFTER + k, and its bits count from those of SHIFTER: n = k + 4096 * 1200.
    let n = ks.to_bits() - FROM;
    let rh = zh - kf * C1; // exact
    let rl = zl - kf * C2;
    // e^r - 1 - r, by its Taylor polynomial of degree 4.
    let rr = rh + rl;
    let q = rr * rr * (0.5 + rr * (P3 + rr * P4));
    let (s, t) = fast_two_sum(1.0, rh);
    let pl = (t + rl) + q;
    let (a1h, a1l) = at(&EXP2_I, (n & 63) as usize);
    let (a2h, a2l) = at(&EXP2_J, (((n >> 6) & 63) << 1) as usize); // 2^(j/64)
    let th = a1h * a2h;
    let tl = two_prod_err(a1h, a2h, th) + (a1h * a2l + a1l * a2h);
    let ph = s * th;
    let low = two_prod_err(s, th, ph) + (s * tl + pl * th);
    let (h, l) = fast_two_sum(ph, low);
    Some((h, l, (n >> 12) as i32 - 1200))
}

/// [`fast_exp`] for the `zh` in `(-746, -706)` and `(708, 710)`, with `e` in `-1085..=1026`,
/// from `e^z = 2^-64 e^(z + 64 ln 2)` and `e^z = 2^4 e^(z - 4 ln 2)`.
fn fast_exp_edge(zh: f64, zl: f64) -> Option<(f64, f64, i32)> {
    if zh < 0.0 {
        let (h, l, e) = fast_exp(zh + LN2_64_HIGH, zl + LN2_64_LOW)?;
        Some((h, l, e - 64))
    } else {
        let (h, l, e) = fast_exp(zh - LN2_4_HIGH, zl - LN2_4_LOW)?;
        Some((h, l, e + 4))
    }
}

/// `y 2^e` rounded to nearest, for `y` within `2^-68` of `h + l`, `1/2 < h < 2` and `e` in
/// `-1021..=1023`, or -1022 with `h > 1` (the result is normal); `None` where `l` does not
/// decide it.
#[inline]
fn round_near(h: f64, l: f64, e: i32) -> Option<f64> {
    let above = if h >= 1.0 { NEAR1 } else { NEAR0 };
    let below = if h > 1.0 { NEAR1 } else { NEAR0 };
    (l < above && l > -below).then(|| h * pow2(e))
}

/// [`round_near`] for `e` in `-1085..=-1022`, where the result can be subnormal: rounds
/// `C + y` once, for `C = 2^(-1022 - e)`, whose doubles up to `2C` are as far apart as the
/// subnormals are in units of `2^e`. The bits of the result are those of the rounded sum
/// less those of `C`.
fn round_near_sub(h: f64, l: f64, e: i32) -> Option<f64> {
    let c = pow2(-1022 - e);
    let (s, t) = fast_two_sum(c, h);
    let u = t + l;
    let b = c * SUB_NEAR;
    let r = if s >= 2.0 * c {
        return None;
    } else if u < b && u > -b {
        s.to_bits()
    } else if u > c * SUB_FAR {
        s.to_bits() + 1
    } else if u < -(c * SUB_FAR) {
        s.to_bits() - 1
    } else {
        return None;
    };
    Some(f64::from_bits(r - c.to_bits()))
}

/// [`round_near`] for any `e` that [`fast_exp_edge`] gives.
fn round_near_wide(h: f64, l: f64, e: i32) -> Option<f64> {
    if e > 1023 {
        None
    } else if e < -1022 || (e == -1022 && h <= 1.0) {
        round_near_sub(h, l, e)
    } else {
        round_near(h, l, e)
    }
}

/// `e^x`.
#[inline]
pub(super) fn exp(x: f64) -> f64 {
    if x.abs() < TINY_EXP {
        return 1.0;
    }
    // fast_exp_near
    if let Some((h, l, e)) = fast_exp(x, 0.0)
        && let Some(r) = round_near(h, l, e)
    {
        return r;
    }
    exp_rare(x)
}

/// [`exp`] where its rounding test fails (3 calls in 10^5) and outside `[-707, 709]`.
#[cold]
#[inline(never)]
fn exp_rare(x: f64) -> f64 {
    match exp_edge(x) {
        Some(r) => r,
        None => accurate::exp(x),
    }
}

/// `e^x` for the special values, where it is 0 or infinity, and outside `[-707, 709]` where the
/// rounding test passes; `None` for the arguments that [`accurate::exp`] takes.
#[inline]
fn exp_edge(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    // Fushimi's rule starts at 710 and leaves the overflows below it to its slow phase.
    if x > MAX_ARG {
        return Some(f64::INFINITY);
    }
    if x <= -746.0 {
        return Some(0.0);
    }
    if !(-707.0..=709.0).contains(&x)
        && let Some((h, l, e)) = fast_exp_edge(x, 0.0)
    {
        return round_near_wide(h, l, e);
    }
    None
}

/// The error radius of [`exp_core`] and [`exp_reduced`] for the rounding test, relative
/// (`hi` is positive): `2^-67`, twice the bound.
pub(super) const EXP_ERR: f64 = 6.776263578034403e-21; // 2^-67

/// `ln(2)`, high and low.
const LN2_HIGH: f64 = f64::from_bits(0x3fe6_2e42_fefa_39ef);
const LN2_LOW: f64 = f64::from_bits(0x3c7a_bc9e_3b39_803f);
/// Between these, `x ln(2)` is in the range of [`fast_exp`].
const LEAST_EXP2: f64 = -1019.0;
const MOST_EXP2: f64 = 1022.0;

/// `x ln(2)` as a high and a low part, within `2^-95`, for `|x| <= 1100`.
///
/// From `2^-900` up in size, and for 0, `x` is in the range where [`two_prod_err`] is exact on each
/// target. Below that, its error is at most `2^-800`, so the bound holds without an exact error.
#[inline]
fn by_ln2(x: f64) -> (f64, f64) {
    let high = x * LN2_HIGH;
    (high, two_prod_err(x, LN2_HIGH, high) + x * LN2_LOW)
}

/// `2^x`.
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn exp2(x: f64) -> f64 {
    if LEAST_EXP2 <= x && x <= MOST_EXP2 {
        let (zh, zl) = by_ln2(x);
        if let Some((h, l, e)) = fast_exp(zh, zl)
            && let Some(r) = round_near(h, l, e)
        {
            return r;
        }
    }
    exp2_rare(x)
}

/// [`exp2`] where its rounding test fails (3 calls in 10^5) and outside `[-1019, 1022]`.
#[cold]
#[inline(never)]
fn exp2_rare(x: f64) -> f64 {
    match exp2_edge(x) {
        Some(r) => r,
        None => accurate::exp2(x),
    }
}

/// `2^x` for the special values, where it is 0 or infinity, and outside `[-1019, 1022]` where
/// the rounding test passes; `None` for the arguments that [`accurate::exp2`] takes.
#[inline]
fn exp2_edge(x: f64) -> Option<f64> {
    if x.is_nan() {
        return Some(f64::NAN);
    }
    if x >= 1024.0 {
        return Some(f64::INFINITY);
    }
    if x < -1076.0 {
        return Some(0.0);
    }
    if !(LEAST_EXP2..=MOST_EXP2).contains(&x) {
        let (zh, zl) = by_ln2(x);
        if let Some((h, l, e)) = fast_exp_edge(zh, zl) {
            return round_near_wide(h, l, e);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::super::dd::{round_int, round_scaled_if};
    use super::super::fast_check::{count, hard_cases, log_uniform, ulps, uniform};
    use super::*;
    use scx_base::hash::Rng;
    use scx_testkit::mp;

    /// The function as it was before the fast path: [`exp_core`], its rounding test, and then
    /// `accurate::exp`.
    fn exp_before(x: f64) -> f64 {
        if x.is_nan() {
            return f64::NAN;
        }
        if x > 710.0 {
            return f64::INFINITY;
        }
        if x < -746.0 {
            return 0.0;
        }
        let ((hi, lo), m) = exp_core(x, 0.0);
        round_scaled_if(hi, lo, EXP_ERR, m).unwrap_or_else(|| accurate::exp(x))
    }

    /// Whether `exp(x)` takes its last phase, `accurate::exp`.
    fn is_left(x: f64) -> bool {
        let near = fast_exp(x, 0.0).and_then(|(h, l, e)| round_near(h, l, e));
        x.abs() >= TINY_EXP && near.is_none() && exp_edge(x).is_none()
    }

    /// Checks `exp` bit for bit against the function before the fast path, and its last phase,
    /// forced, against both. Where the fast path leaves an input, the test kit's `mp::exp` is a
    /// reference that shares no code with them. Says whether the fast path left it.
    fn check(x: f64) -> bool {
        let got = exp(x).to_bits();
        assert_eq!(got, exp_before(x).to_bits(), "exp({x:e})");
        if x.abs() < 746.0 && x <= MAX_ARG {
            assert_eq!(accurate::exp(x).to_bits(), got, "accurate::exp({x:e})");
        }
        let left = is_left(x);
        if left {
            let want = mp::exp(x).expect("a finite input");
            assert_eq!(got, want.to_bits(), "exp({x:e}) in the last phase");
        }
        left
    }

    /// Random inputs over the whole domain and the two ends that [`fast_exp_edge`] takes, the
    /// doubles next to each limit, and the hard cases of `FMATH_HARD_DIR` if given.
    fn run(n: u64) {
        let mut r = Rng::new(0x0e5b_f0c5);
        let left = (0..n)
            .filter(|_| check(uniform(&mut r, -707.0, 709.0)))
            .count();
        println!("exp: {left} of {n} inputs left to the last phase");
        for _ in 0..n / 4 {
            check(uniform(&mut r, -746.0, -707.0));
            check(uniform(&mut r, 709.0, 710.0));
            check(log_uniform(&mut r, -60.0, 9.0));
        }
        for end in [
            -746.0,
            -745.133_219_101_941_1,
            -708.396_418_532_264_1,
            -707.0,
            709.0,
            MAX_ARG,
            710.0,
            TINY_EXP,
            -TINY_EXP,
        ] {
            (-200..=200).for_each(|k| {
                check(ulps(end, k));
            });
        }
        for x in hard_cases("exp") {
            check(x);
        }
    }

    /// `exp2` as it was before the fast path: a reduction by `ln(2)/128`, the rounding test of
    /// [`exp_reduced`], and then `accurate::exp2`.
    fn exp2_before(x: f64) -> f64 {
        if x.is_nan() {
            return f64::NAN;
        }
        if x >= 1024.0 {
            return f64::INFINITY;
        }
        if x < -1076.0 {
            return 0.0;
        }
        let k = round_int(x * 128.0);
        let f = x - k * (1.0 / 128.0);
        let (rh, e) = two_prod(f, LN2_HIGH);
        let (rh, rl) = fast_two_sum(rh, e + f * LN2_LOW);
        let n = (k as i64 + 128 * 4096).cast_unsigned();
        let ((hi, lo), m) = exp_reduced(n, rh, rl);
        round_scaled_if(hi, lo, EXP_ERR, m).unwrap_or_else(|| accurate::exp2(x))
    }

    /// Whether `exp2(x)` takes its last phase, `accurate::exp2`.
    fn is_left_exp2(x: f64) -> bool {
        let near = if (LEAST_EXP2..=MOST_EXP2).contains(&x) {
            let (zh, zl) = by_ln2(x);
            fast_exp(zh, zl).and_then(|(h, l, e)| round_near(h, l, e))
        } else {
            None
        };
        near.is_none() && exp2_edge(x).is_none()
    }

    /// [`check`] for `exp2`.
    fn check_exp2(x: f64) -> bool {
        let got = exp2(x).to_bits();
        assert_eq!(got, exp2_before(x).to_bits(), "exp2({x:e})");
        if (-1076.0..1024.0).contains(&x) {
            let last = accurate::exp2(x).to_bits();
            assert_eq!(last, got, "accurate::exp2({x:e})");
        }
        let left = is_left_exp2(x);
        if left {
            let want = mp::exp2(x).expect("a finite input");
            assert_eq!(got, want.to_bits(), "exp2({x:e}) in the last phase");
        }
        left
    }

    /// [`run`] for `exp2`, and all whole numbers of its domain, whose results are exact.
    fn run_exp2(n: u64) {
        let mut r = Rng::new(0x0e5b_f0c6);
        let left = (0..n)
            .filter(|_| check_exp2(uniform(&mut r, LEAST_EXP2, MOST_EXP2)))
            .count();
        println!("exp2: {left} of {n} inputs left to the last phase");
        for _ in 0..n / 4 {
            check_exp2(uniform(&mut r, -1076.0, LEAST_EXP2));
            check_exp2(uniform(&mut r, MOST_EXP2, 1024.0));
            check_exp2(log_uniform(&mut r, -60.0, 10.0));
        }
        for end in [
            -1076.0, -1075.0, -1074.0, -1023.0, -1022.0, LEAST_EXP2, MOST_EXP2, 1023.0, 1024.0,
            TINY_EXP, -TINY_EXP,
        ] {
            (-200..=200).for_each(|k| {
                check_exp2(ulps(end, k));
            });
        }
        for k in -1077..=1024 {
            let x = f64::from(k);
            check_exp2(x);
            if (-1022..1024).contains(&k) {
                assert_eq!(exp2(x).to_bits(), pow2(k).to_bits(), "exp2({x})");
            }
        }
        for x in [0.0, -0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            check_exp2(x);
        }
        for x in hard_cases("exp2") {
            check_exp2(x);
        }
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
        run_exp2(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
        run_exp2(count(100_000_000));
    }

    /// Checks each vendored worst case of CORE-MATH in `text`, and returns how many the fast
    /// path left.
    fn worst_cases(name: &str, text: &str, check: fn(f64) -> bool) -> u32 {
        let (mut n, mut left) = (0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let x = super::super::fast_check::parse_hex(line).expect("a hex float");
            n += 1;
            left += u32::from(check(x));
        }
        println!("{name}: {left} of {n} worst cases left to the last phase");
        left
    }

    /// The vendored worst cases of CORE-MATH: the fast path leaves more than 400 of each list,
    /// and the last phase gives the result that the function had before.
    #[test]
    fn the_worst_cases_reach_the_last_phase() {
        let exp = include_str!("../../tests/data/core-math/exp.wc");
        let exp2 = include_str!("../../tests/data/core-math/exp2.wc");
        assert!(worst_cases("exp", exp, check) > 400);
        assert!(worst_cases("exp2", exp2, check_exp2) > 400);
    }
}
