// Written for solidcorex. Apache-2.0.
//! The accurate phase of every `fmath` function: the value recomputed in [`Big`] at 128
//! bits, then 512 ([`ziv`]), when the double-double result's rounding test fails, and
//! the exact checks that decide the cases no precision can (`powf`'s exact powers, the
//! midpoints of `unit2`; `exact_root` has those of `hypot` and `cbrt`). Each function is `#[cold]`: it runs for about one input in
//! 10^3 to 10^4 (`docs/research/70-fmath-correct-rounding.md`).
//!
//! The formulas are chosen so nothing cancels badly: `e^z = 2^k (1 + t)` with `t` from the
//! series of `e^r - 1` at `r 2^-s` and `s` doublings; `ln` from `2 atanh((m-1)/(m+1))`;
//! `sinh`, `cosh` and `tanh` from `E = e^|x| - 1`, their inverses from `ln(1 + t)`; the trigonometric functions from an
//! exact Payne-Hanek reduction with as many bits of `2/pi` as the precision needs, then
//! their series; the inverse ones from one arctangent series after three halvings of the
//! argument. Every step loses at most a few units of `2^(1 - 64p)`, which the error
//! constant [`C`] (`2^C` such units) covers with room to spare.

use super::big::{Big, LADDER, ziv, ziv_abs, ziv_on};
use super::dd;
use super::tables::{INV_LN2, LN2_BIG, LN10_BIG, PIO2_BIG, TWO_OVER_PI_BITS};

/// The error constant of every accurate value: within `2^(C - 1 - 64p)` relative of the
/// true one, `2^47` units of the last place. The largest budget that the proofs give is
/// `2^34`, for the product of up to `2^31` factors in [`powi`].
const C: i64 = 48;

pub(super) fn one(p: usize) -> Big {
    Big::from_u64(1, p)
}

/// Whether `term` no longer changes a sum of magnitude about `sum` at precision `p`.
fn negligible(term: &Big, sum: &Big, p: usize) -> bool {
    term.is_zero() || term.exponent() < sum.exponent() - 64 * p as i64 - 4
}

/// `k ln 2`.
fn ln2_times(k: i64, p: usize) -> Big {
    Big::constant(&LN2_BIG, p)
        .mul_small(k.unsigned_abs())
        .with_sign(k < 0)
}

/// `e^z = 2^k (1 + t)` as `(k, t)`, `|t| < 0.42`, for `|z| < 2^20`.
///
/// `k = round(z / ln 2)` and `r = z - k ln 2` (error `|k| 2^(1-64p)`, absolute), then
/// `e^r - 1` by its series at `r 2^-s` and `s` doublings `t (t + 2)`, each relative error
/// carried through once and a few units added (`3s` in all).
pub(super) fn exp_parts(z: Big, p: usize) -> (i64, Big) {
    let k = dd::round_int(z.to_f64() * INV_LN2.0) as i64;
    let r = z.sub(ln2_times(k, p));
    let s = 2 * p as i64 + 6;
    let r = r.mul_pow2(-s);
    let mut t = r;
    let mut term = r;
    let mut n = 2u64;
    loop {
        term = term.mul(r).div_small(n);
        if negligible(&term, &t, p) {
            break;
        }
        t = t.add(term);
        n += 1;
    }
    let two = Big::from_u64(2, p);
    for _ in 0..s {
        t = t.mul(t.add(two));
    }
    (k, t)
}

/// `e^z - 1`, relative error a few units, also for small `z`.
pub(super) fn expm1(z: Big, p: usize) -> Big {
    let (k, t) = exp_parts(z, p);
    if k == 0 {
        t
    } else {
        t.add(one(p)).mul_pow2(k).sub(one(p))
    }
}

/// `e^z`, for `|z| < 2^20`.
pub(super) fn exp_big(z: Big, p: usize) -> Big {
    let (k, t) = exp_parts(z, p);
    t.add(one(p)).mul_pow2(k)
}

/// `e^x`, correctly rounded, for `|x| <= 2^20`.
#[cold]
#[inline(never)]
pub(super) fn exp(x: f64) -> f64 {
    ziv(C, |p| exp_at(x, p))
}

/// The value of [`exp`] at `p` limbs.
fn exp_at(x: f64, p: usize) -> Big {
    exp_big(Big::from_f64(x, p), p)
}

/// `2^x`, correctly rounded, for `x` in `[-1100, 1100]`.
#[cold]
#[inline(never)]
pub(super) fn exp2(x: f64) -> f64 {
    let k = dd::round_int(x);
    if k == x {
        // An exact power of two (rounded once: 2^-1075 ties to 0).
        return Big::from_u64(1, 1).mul_pow2(k as i64).to_f64();
    }
    // x - k is exact.
    let f = x - k;
    let n = k as i64;
    ziv(C, |p| exp2_at(f, n, p))
}

/// The value of `2^(n + f)` at `p` limbs, for `|f| <= 1/2`.
fn exp2_at(f: f64, n: i64, p: usize) -> Big {
    let z = Big::from_f64(f, p).mul(Big::constant(&LN2_BIG, p));
    exp_big(z, p).mul_pow2(n)
}

/// `sinh x`, correctly rounded, for `|x| <= 2^20`: `E (E + 2) / (2 (E + 1))` with `E = e^|x| - 1`.
#[cold]
#[inline(never)]
pub(super) fn sinh(x: f64) -> f64 {
    let a = x.abs();
    let r = ziv(C, |p| sinh_at(a, p));
    if x < 0.0 { -r } else { r }
}

/// The value of [`sinh`] at `p` limbs, for `a >= 0`.
fn sinh_at(a: f64, p: usize) -> Big {
    let e = expm1(Big::from_f64(a, p), p);
    let two = Big::from_u64(2, p);
    e.mul(e.add(two)).div(e.add(one(p)).mul_pow2(1))
}

/// `cosh x`, correctly rounded, for `|x| <= 2^20`: `1 + E^2 / (2 (E + 1))` with `E = e^|x| - 1`.
#[cold]
#[inline(never)]
pub(super) fn cosh(x: f64) -> f64 {
    let a = x.abs();
    ziv(C, |p| cosh_at(a, p))
}

/// The value of [`cosh`] at `p` limbs, for `a >= 0`.
fn cosh_at(a: f64, p: usize) -> Big {
    let e = expm1(Big::from_f64(a, p), p);
    one(p).add(e.mul(e).div(e.add(one(p)).mul_pow2(1)))
}

/// `tanh x`, correctly rounded, for `|x| <= 2^19`: `F / (F + 2)` with `F = e^(2|x|) - 1`.
#[cold]
#[inline(never)]
pub(super) fn tanh(x: f64) -> f64 {
    let a = x.abs();
    let twice = a + a;
    let r = ziv(C, |p| tanh_at(twice, p));
    if x < 0.0 { -r } else { r }
}

/// The value of `tanh(twice / 2)` at `p` limbs, for `twice >= 0`.
fn tanh_at(twice: f64, p: usize) -> Big {
    let f = expm1(Big::from_f64(twice, p), p);
    f.div(f.add(Big::from_u64(2, p)))
}

/// `ln x = e ln 2 + ln m` for a finite positive `x`, as `(e, ln m)`, with `m` in
/// `[sqrt(2)/2, sqrt(2))`: `ln m = 2 atanh(s)`, `s = (m - 1)/(m + 1)`, `|s| < 0.172`.
pub(super) fn ln_parts(x: f64, p: usize) -> (i64, Big) {
    let mut e = i64::from(dd::exponent(x));
    let mut m = dd::mantissa(x);
    if m > core::f64::consts::SQRT_2 {
        m *= 0.5;
        e += 1;
    }
    let mb = Big::from_f64(m, p);
    (e, twice_atanh(mb.sub(one(p)).div(mb.add(one(p))), p))
}

/// `2 atanh(s)` for `|s| < 0.172`, by its series.
fn twice_atanh(s: Big, p: usize) -> Big {
    let s2 = s.mul(s);
    let mut sum = s;
    let mut term = s;
    let mut n = 1u64;
    loop {
        term = term.mul(s2);
        let q = term.div_small(2 * n + 1);
        if negligible(&q, &sum, p) {
            break;
        }
        sum = sum.add(q);
        n += 1;
    }
    sum.mul_pow2(1)
}

/// `ln x` in [`Big`], for a finite positive `x`.
pub(super) fn ln_big(x: f64, p: usize) -> Big {
    let (e, lm) = ln_parts(x, p);
    ln2_times(e, p).add(lm)
}

/// `ln x`, correctly rounded, for a finite positive `x`.
#[cold]
#[inline(never)]
pub(super) fn ln(x: f64) -> f64 {
    ziv(C, |p| ln_big(x, p))
}

/// `ln(1 + t)` for `t > -1`, relative error a few units, also for small `t`.
///
/// Below 1/4, `2 atanh(t / (t + 2))`. Above, [`ln_of`]: its sum `k ln 2 + ln m` is at least
/// 0.22, so it cancels under three bits.
fn ln1p_big(t: Big, p: usize) -> Big {
    let m = t.add(one(p));
    if t.exponent() <= -2 {
        return twice_atanh(t.div(m.add(one(p))), p);
    }
    ln_of(m, p)
}

/// `ln v` for a positive `v = 2^k m`, `m` in `[1/2, 1)`: `k ln 2 + ln c + 2 atanh((m - c) /
/// (m + c))` for `c` the double next to `m`. Its error is a few units of `max(|k|, 1)`,
/// absolute.
fn ln_of(v: Big, p: usize) -> Big {
    let k = v.exponent();
    let m = v.mul_pow2(-k);
    let c = m.to_f64();
    let cb = Big::from_f64(c, p);
    let rest = twice_atanh(m.sub(cb).div(m.add(cb)), p);
    ln2_times(k, p).add(ln_big(c, p)).add(rest)
}

/// `e^x - 1`, correctly rounded, for a nonzero `x` with `|x| <= 2^20`.
#[cold]
#[inline(never)]
pub(super) fn exp_m1(x: f64) -> f64 {
    ziv(C, |p| exp_m1_at(x, p))
}

/// The value of [`exp_m1`] at `p` limbs.
fn exp_m1_at(x: f64, p: usize) -> Big {
    expm1(Big::from_f64(x, p), p)
}

/// `ln(1 + x)`, correctly rounded, for a finite nonzero `x > -1`.
#[cold]
#[inline(never)]
pub(super) fn ln_1p(x: f64) -> f64 {
    ziv(C, |p| ln_1p_big(x, p))
}

fn ln_1p_big(x: f64, p: usize) -> Big {
    ln1p_big(Big::from_f64(x, p), p)
}

/// `ln x / ln base`, correctly rounded, for finite positive `x` and `base`, neither of them 1.
///
/// The ladder always decides: a quotient halfway between two doubles would be `m / 2^q`
/// with `m` odd and above `2^53`, so `x^(2^q) = base^m` and `x` would be the `m`-th power
/// of a rational other than 1, which no double is.
#[cold]
#[inline(never)]
pub(super) fn log(x: f64, base: f64) -> f64 {
    ziv(C, |p| log_big(x, base, p))
}

fn log_big(x: f64, base: f64, p: usize) -> Big {
    ln_big(x, p).div(ln_big(base, p))
}

/// `asinh x`, correctly rounded, for a finite nonzero `x`:
/// `ln(1 + a + a^2 / (1 + sqrt(1 + a^2)))`, `a = |x|`.
#[cold]
#[inline(never)]
pub(super) fn asinh(x: f64) -> f64 {
    let r = ziv(C, |p| asinh_big(x, p));
    if x < 0.0 { -r } else { r }
}

/// `asinh |x|`.
fn asinh_big(x: f64, p: usize) -> Big {
    let a = Big::from_f64(x.abs(), p);
    let a2 = a.mul(a);
    let root = a2.add(one(p)).sqrt();
    ln1p_big(a.add(a2.div(root.add(one(p)))), p)
}

/// `acosh x`, correctly rounded, for a finite `x > 1`: `ln(1 + d + sqrt(d (x + 1)))`,
/// `d = x - 1`.
#[cold]
#[inline(never)]
pub(super) fn acosh(x: f64) -> f64 {
    ziv(C, |p| acosh_big(x, p))
}

fn acosh_big(x: f64, p: usize) -> Big {
    let x = Big::from_f64(x, p);
    let d = x.sub(one(p));
    ln1p_big(d.add(d.mul(x.add(one(p))).sqrt()), p)
}

/// `atanh x`, correctly rounded, for `0 < |x| < 1`: `ln(1 + 2a / (1 - a)) / 2`, `a = |x|`.
#[cold]
#[inline(never)]
pub(super) fn atanh(x: f64) -> f64 {
    let r = ziv(C, |p| atanh_big(x, p));
    if x < 0.0 { -r } else { r }
}

/// `atanh |x|`.
fn atanh_big(x: f64, p: usize) -> Big {
    let a = Big::from_f64(x.abs(), p);
    ln1p_big(a.mul_pow2(1).div(one(p).sub(a)), p).mul_pow2(-1)
}

/// `log2 x`, correctly rounded, for a finite positive `x`.
#[cold]
#[inline(never)]
pub(super) fn log2(x: f64) -> f64 {
    ziv(C, |p| log2_big(x, p))
}

fn log2_big(x: f64, p: usize) -> Big {
    let (e, lm) = ln_parts(x, p);
    Big::from_i64(e, p).add(lm.div(Big::constant(&LN2_BIG, p)))
}

/// `log10 x`, correctly rounded, for a finite positive `x`.
#[cold]
#[inline(never)]
pub(super) fn log10(x: f64) -> f64 {
    ziv(C, |p| log10_big(x, p))
}

fn log10_big(x: f64, p: usize) -> Big {
    ln_big(x, p).div(Big::constant(&LN10_BIG, p))
}

/// The words of the product in [`reduce`]: `p + 3` of them, for up to 8 limbs.
const WORDS: usize = 11;

/// Word `i` of `s`, zero past its end.
#[inline]
fn limb(s: &[u64], i: usize) -> u64 {
    s.get(i).copied().unwrap_or(0)
}

/// Word `i` of `s` becomes `w`. Past the end of `s` nothing changes.
#[inline]
fn put(s: &mut [u64], i: usize, w: u64) {
    if let Some(x) = s.get_mut(i) {
        *x = w;
    }
}

/// Word `i` of 128 zero bits and then the bits of `2/pi = 0.b_1 b_2 ...`.
fn two_over_pi_word(i: usize) -> u64 {
    if i < 2 {
        0
    } else {
        limb(&TWO_OVER_PI_BITS, i - 2)
    }
}

/// The 64 bits of `2/pi` up to `b_(k - 64)`, that bit lowest. The bits before `b_1` are zeros.
fn two_over_pi_chunk(k: usize) -> u64 {
    let (w, off) = (k / 64, k % 64);
    (two_over_pi_word(w) << off) + ((two_over_pi_word(w + 1) >> 1) >> (63 - off))
}

/// `mant W` modulo `2^(64 n)` as `n` words, the highest first, where `W` has the bits of `2/pi`
/// up to `b_(first + 64 n - 128)`.
fn times_two_over_pi(mant: u64, first: usize, n: usize) -> [u64; WORDS] {
    let mut r = [0u64; WORDS];
    let mut carry = 0;
    let mut i = n;
    while i > 0 {
        i -= 1;
        let word = two_over_pi_chunk(first + 64 * i);
        let wide = u128::from(mant) * u128::from(word) + carry;
        put(&mut r, i, (wide % 0x1_0000_0000_0000_0000) as u64);
        carry = wide >> 64;
    }
    r
}

/// The number in the first `n` words of `r` is taken from `2^(64 n)`. It must not be zero.
fn complement(r: &mut [u64; WORDS], n: usize) {
    let mut carry = 1;
    let mut i = n;
    while i > 0 {
        i -= 1;
        let wide = 0xffff_ffff_ffff_ffff - u128::from(limb(r, i)) + carry;
        put(r, i, (wide % 0x1_0000_0000_0000_0000) as u64);
        carry = wide >> 64;
    }
}

/// `(n mod 4, y)` with `a = n pi/2 + y`, `|y| <= pi/4`, for a finite `a >= 0`.
///
/// Payne-Hanek, exactly: `a = mant 2^(j - 53)` with `mant` and `j` whole numbers. With the bits
/// of `2/pi` up to `b_(j + F)`, for `F = 64p + 80`, the product has `53 + F = 64 (p + 2) + 5`
/// bits after the point, and the bits that are left out add less than `2^-F`. The first of
/// `p + 3` words has the first 5 bits of the fraction, below the count of quarter turns. The
/// words above it only add multiples of 4 to that count. No double lies within `2^-62` of a
/// multiple of `pi/2` (`docs/research/70`), so `y` keeps `64p + 17` bits.
pub(super) fn reduce(a: f64, p: usize) -> (u32, Big) {
    if a < 0.78 {
        return (0, Big::from_f64(a, p));
    }
    let bits = a.to_bits();
    let mant = bits % 0x10_0000_0000_0000 + 0x10_0000_0000_0000;
    // The exponent field is j + 1022, and the first word ends 48 bits before b_j.
    let mut r = times_two_over_pi(mant, (bits >> 52) as usize - 1006, p + 3);
    let top = limb(&r, 0) % 128;
    put(&mut r, 0, top % 32);
    // From a half up, the rest is taken from the next quarter turn.
    let up = top / 16 % 2 == 1;
    if up {
        complement(&mut r, p + 3);
        let first = limb(&r, 0) % 32;
        put(&mut r, 0, first);
    }
    let f = Big::from_parts(up, 59, &r, p);
    let n = ((top + 16) / 32 % 4) as u32;
    (n, f.mul(Big::constant(&PIO2_BIG, p)))
}

/// `sin y` by its series, for `|y| <= pi/4`.
pub(super) fn sin_series(y: Big, p: usize) -> Big {
    let y2 = y.mul(y);
    let mut s = y;
    let mut term = y;
    let mut k = 1u64;
    loop {
        term = term.mul(y2).div_small((2 * k) * (2 * k + 1)).neg();
        if negligible(&term, &s, p) {
            return s;
        }
        s = s.add(term);
        k += 1;
    }
}

/// `cos y` by its series, for `|y| <= pi/4`.
pub(super) fn cos_series(y: Big, p: usize) -> Big {
    let y2 = y.mul(y);
    let mut c = one(p);
    let mut term = one(p);
    let mut k = 1u64;
    loop {
        term = term.mul(y2).div_small((2 * k - 1) * (2 * k)).neg();
        if negligible(&term, &c, p) {
            return c;
        }
        c = c.add(term);
        k += 1;
    }
}

/// `sin(x + quarters pi/2)`, correctly rounded, for a finite nonzero `x`.
#[cold]
#[inline(never)]
pub(super) fn sin_quadrant(x: f64, quarters: u32) -> f64 {
    ziv(C, |p| sin_big(x, quarters, p))
}

/// `sin(y + quarters pi/2)`, for `|y| <= pi/4`.
fn sin_from(y: Big, quarters: u32, p: usize) -> Big {
    match quarters % 4 {
        0 => sin_series(y, p),
        1 => cos_series(y, p),
        2 => sin_series(y, p).neg(),
        _ => cos_series(y, p).neg(),
    }
}

/// `sin(x + quarters pi/2)` at precision `p`, within the error of [`C`], for a finite `x`.
fn sin_big(x: f64, quarters: u32, p: usize) -> Big {
    let (n, y) = reduce(x.abs(), p);
    if x < 0.0 {
        // sin(-a + q pi/2) = -sin(a - q pi/2) = -sin(a + (4 - q) pi/2)
        sin_from(y, n + 4 - quarters % 4, p).neg()
    } else {
        sin_from(y, n + quarters % 4, p)
    }
}

/// `sin(x + quarters pi/2)` as the sum of three doubles, for a finite `x`: at 256 bits, within
/// `2^-209` of it, then its three leading doubles, which leave at most `2^-159`.
#[cold]
#[inline(never)]
pub(super) fn sin_quadrant_terms(x: f64, quarters: u32) -> [f64; 3] {
    let all = sin_big(x, quarters, 4);
    let first = all.to_f64();
    let rest = all.sub(Big::from_f64(first, 4));
    let second = rest.to_f64();
    let last = rest.sub(Big::from_f64(second, 4));
    [first, second, last.to_f64()]
}

/// `sin(a + quarters 90 deg)` for `a = 90 n + r` degrees, correctly rounded: `r` a nonzero
/// double with `|r| <= 45`, `n` its quadrant.
#[cold]
#[inline(never)]
pub(super) fn sin_quadrant_deg(n: u32, r: f64, quarters: u32) -> f64 {
    ziv(C, |p| sin_deg_big(n % 4 + quarters % 4, r, p))
}

/// `sin(r deg + quarters pi/2)` at precision `p`. `y = r pi/180` in [`Big`] (`pi/2` truncated to
/// `p` limbs, divided by 90, multiplied by `r`: each a unit or two of `2^(1 - 64p)`, far
/// inside [`C`]), then the series.
fn sin_deg_big(quarters: u32, r: f64, p: usize) -> Big {
    let y = Big::from_f64(r, p).mul(Big::constant(&PIO2_BIG, p).div_small(90));
    sin_from(y, quarters, p)
}

/// `tan x`, correctly rounded, for a finite nonzero `x`.
#[cold]
#[inline(never)]
pub(super) fn tan(x: f64) -> f64 {
    ziv(C, |p| tan_big(x, p))
}

/// `tan x` at precision `p`, within the error of [`C`], for a finite nonzero `x`.
fn tan_big(x: f64, p: usize) -> Big {
    let (n, y) = reduce(x.abs(), p);
    let (s, c) = (sin_series(y, p), cos_series(y, p));
    let v = if n % 2 == 0 { s.div(c) } else { c.div(s).neg() };
    if x < 0.0 { v.neg() } else { v }
}

/// `atan t` for `t >= 0`: `pi/2 - atan(1/t)` above 1, three halvings
/// `t / (1 + sqrt(1 + t^2))` to below `tan(pi/32)`, then the series.
pub(super) fn atan_big(t: Big, p: usize) -> Big {
    if t.is_zero() {
        return t;
    }
    if t.cmp_mag(&one(p)) == core::cmp::Ordering::Greater {
        Big::constant(&PIO2_BIG, p).sub(atan_flat(t.recip(), p))
    } else {
        atan_flat(t, p)
    }
}

/// `atan t` for `0 < t <= 1.01`.
fn atan_flat(t: Big, p: usize) -> Big {
    let u = halved_slope(halved_slope(halved_slope(t, p), p), p);
    atan_series(u, p).mul_pow2(3)
}

/// `tan(a / 2)` for `t = tan a`.
fn halved_slope(t: Big, p: usize) -> Big {
    t.div(one(p).add(one(p).add(t.mul(t)).sqrt()))
}

/// `atan u` for `0 < u <= 1/8`: `u - u^3/3 + u^5/5 - ..`.
fn atan_series(u: Big, p: usize) -> Big {
    let u2 = u.mul(u);
    let mut sum = u;
    let mut term = u;
    let mut k = 1u64;
    loop {
        term = term.mul(u2).neg();
        let q = term.div_small(2 * k + 1);
        if negligible(&q, &sum, p) {
            break;
        }
        sum = sum.add(q);
        k += 1;
    }
    sum
}

/// `atan x`, correctly rounded, for a finite nonzero `x`.
#[cold]
#[inline(never)]
pub(super) fn atan(x: f64) -> f64 {
    let a = x.abs();
    let r = ziv(C, |p| atan_at(a, p));
    if x < 0.0 { -r } else { r }
}

/// `atan a` for a finite `a > 0`.
fn atan_at(a: f64, p: usize) -> Big {
    atan_big(Big::from_f64(a, p), p)
}

/// `asin x`, correctly rounded, for `0 < |x| <= 1`: `atan(|x| / sqrt((1 - |x|)(1 + |x|)))`.
#[cold]
#[inline(never)]
pub(super) fn asin(x: f64) -> f64 {
    let a = x.abs();
    let r = ziv(C, |p| asin_at(a, p));
    if x < 0.0 { -r } else { r }
}

/// `asin a` for `0 < a <= 1`.
fn asin_at(a: f64, p: usize) -> Big {
    if a == 1.0 {
        return Big::constant(&PIO2_BIG, p);
    }
    let ab = Big::from_f64(a, p);
    let c = one(p).sub(ab).mul(one(p).add(ab)).sqrt();
    atan_big(ab.div(c), p)
}

/// `acos x`, correctly rounded, for `|x| <= 1`: `2 atan(sqrt((1 - x)/(1 + x)))`.
#[cold]
#[inline(never)]
pub(super) fn acos(x: f64) -> f64 {
    ziv(C, |p| acos_at(x, p))
}

/// `acos x` for `|x| <= 1`.
fn acos_at(x: f64, p: usize) -> Big {
    if x == -1.0 {
        return Big::constant(&PIO2_BIG, p).mul_pow2(1);
    }
    let xb = Big::from_f64(x, p);
    let t = one(p).sub(xb).div(one(p).add(xb)).sqrt();
    atan_big(t, p).mul_pow2(1)
}

/// `atan2(y, x)`, correctly rounded, for finite nonzero `y` and `x`.
#[cold]
#[inline(never)]
pub(super) fn atan2(y: f64, x: f64) -> f64 {
    let (a, b) = (y.abs(), x.abs());
    if x > 0.0 && a < b {
        // q = |y|/x, and t is q to within q 2^-187 (3 limbs). Where t is below 2^-61, atan q is
        // below q by less than q^3/3 < q 2^-123. q may be a midpoint of two doubles (if it is
        // subnormal), which no ball around atan q decides, so what is rounded is t (1 - 2^-115).
        // It is below q, as atan q is: 2^-115 is far above the error of t. And no midpoint m is
        // between it and q: |y| - m x is a whole number of units, and m x is below 2^107 of these,
        // as m has at most 54 bits and x has 53. So a q that is not m is a part in 2^107 above it at
        // least, and 2^-115 is far below that. Both numbers then round alike.
        let t = Big::from_f64(a, 3).div(Big::from_f64(b, 3));
        if t.exponent() < -60 {
            let r = t.sub(t.mul_pow2(-115)).to_f64();
            return if y < 0.0 { -r } else { r };
        }
    }
    let r = ziv(C, |p| atan2_at(a, b, x < 0.0, p));
    if y < 0.0 { -r } else { r }
}

/// The angle of the point `(b, a)`, or of `(-b, a)` if `left`, for finite `a > 0` and `b > 0`.
fn atan2_at(a: f64, b: f64, left: bool, p: usize) -> Big {
    let (ab, bb) = (Big::from_f64(a, p), Big::from_f64(b, p));
    let pio2 = Big::constant(&PIO2_BIG, p);
    let th = if a <= b {
        atan_big(ab.div(bb), p)
    } else {
        pio2.sub(atan_big(bb.div(ab), p))
    };
    if left { pio2.mul_pow2(1).sub(th) } else { th }
}

/// `x^y` in [`Big`] for a finite positive `x`: `e^(y ln x)`, for `|y ln x| < 2^20`.
pub(super) fn pow_big(x: f64, y: f64, p: usize) -> Big {
    exp_big(Big::from_f64(y, p).mul(ln_big(x, p)), p)
}

/// `x = mant 2^e` with `mant` odd, for a finite nonzero `x` (sign dropped).
fn odd_split(x: f64) -> (u64, i64) {
    let b = x.to_bits();
    let field = (b >> 52) % 0x800;
    let frac = b % 0x10_0000_0000_0000;
    let (m, e) = if field == 0 {
        (frac, -1074)
    } else {
        (frac + 0x10_0000_0000_0000, field as i64 - 1075)
    };
    let tz = m.trailing_zeros();
    (m >> tz, e + i64::from(tz))
}

/// `r` with `r^2 = m`, if `m` is a perfect square, for `m` below `2^53`.
fn exact_sqrt(m: u64) -> Option<u64> {
    let r = dd::round_int((m as f64).sqrt()) as u64;
    if r * r == m { Some(r) } else { None }
}

/// The root of order `2^k` of `m 2^e`, as `(r, d)` for `r 2^d`, if it is such a number.
fn exact_root(m: u64, e: i64, k: i64) -> Option<(u64, i64)> {
    let mut r = m;
    let mut d = e;
    let mut left = k;
    while left > 0 {
        if d % 2 != 0 {
            return None;
        }
        r = exact_sqrt(r)?;
        d /= 2;
        left -= 1;
    }
    Some((r, d))
}

/// `r^n`, if it is below `2^64`.
fn small_power(r: u64, n: u64) -> Option<u64> {
    let mut w = 1u64;
    let mut left = n;
    while left > 0 {
        w = w.checked_mul(r)?;
        left -= 1;
    }
    Some(w)
}

/// `(m 2^e)^y` as `(w, g)` for `w 2^g`, for `y = n 2^f`, or `-n 2^f` if `below`, and odd `m` and `n`.
///
/// Such a `w` is odd. If `m` is 1, then `w` is 1, and `e y` must be an integer. For a larger `m` no power below 0
/// is dyadic, and for `f = -k` below 0 the root of order `2^k` of `m 2^e` must be dyadic too, as `n` is odd.
/// `None` says that the power is no `w 2^g` with `w < 2^54` and `|g| <= 1200`. So it is no double and no
/// midpoint of two doubles.
fn exact_parts(m: u64, e: i64, n: u64, f: i64, below: bool) -> Option<(u64, i64)> {
    if m == 1 && e == 0 {
        return Some((1, 0));
    }
    // |e| < 2^11, and m < 2^53 has no root of order 2^11.
    if f > 11 || -f > 10 {
        return None;
    }
    let (r, d) = exact_root(m, e, -f)?;
    let n = if f > 0 { n << f } else { n };
    // r 2^d is not 1, so its power has |g| or w above the limit.
    if n > 3000 {
        return None;
    }
    let g = d * n as i64;
    if r == 1 {
        if g.abs() > 3000 {
            return None;
        }
        return Some((1, if below { -g } else { g }));
    }
    if below {
        return None;
    }
    Some((small_power(r, n)?, g))
}

/// `|x|^y` rounded, where it can be a double or half-way between two doubles, which no precision decides, for
/// finite nonzero `x` and `y`. `None` says that it is neither ([`exact_parts`]).
fn exact_pow(x: f64, y: f64) -> Option<f64> {
    let (m, e) = odd_split(x);
    let (n, f) = odd_split(y);
    let (w, g) = exact_parts(m, e, n, f, y < 0.0)?;
    Some(Big::from_u64(w, 1).mul_pow2(g).to_f64())
}

/// `|x|^y`, correctly rounded, for finite nonzero `x` and `y` with `|y ln |x||` below
/// 750: the exact check, then the accurate phase.
#[cold]
#[inline(never)]
pub(super) fn pow(x: f64, y: f64) -> f64 {
    let a = x.abs();
    if let Some(r) = exact_pow(a, y) {
        return r;
    }
    // From 192 bits: z's 2^12 more units (|z| < 2^10) leave 128 bits a ball of 2^-69,
    // no better than the fast path's.
    ziv_on(&[3, LADDER[1]], C + 12, |p| pow_big(a, y, p))
}

/// The error constant of [`erfc`]. The proof gives an error of [`erf_series`] below 30000 units.
/// `1 - erf x` turns that into an absolute error of a value that is at least `erfc 6 > 2^-56`.
/// So the error is below `30000 * 2^56 < 2^71 - 1` units of the result, which is just inside
/// the constant.
const ERFC_C: i64 = C + 24;

/// Above this, `erfc` takes its continued fraction; below, `1 - erf`.
const ERFC_TAIL: f64 = 6.0;

/// `erfc x`, correctly rounded, for a finite nonzero `x < 28`.
#[cold]
#[inline(never)]
pub(super) fn erfc(x: f64) -> f64 {
    // From 192 bits: 128 would leave a ball no smaller than that of the double-double path,
    // where `1 - erf x` cancels.
    ziv_on(&[3, LADDER[1]], ERFC_C, |p| erfc_big(x, p))
}

/// `erfc x` at precision `p`, within the error of [`ERFC_C`], for a finite nonzero `x < 28`.
pub(super) fn erfc_big(x: f64, p: usize) -> Big {
    let a = x.abs();
    if x >= ERFC_TAIL {
        erfc_tail(a, p)
    } else {
        one(p).add(erf_series(a, p).with_sign(x > 0.0))
    }
}

/// `e^(-a^2) / sqrt(pi)`, for `0 < a < 28`. `a^2` is exact from two limbs.
fn gauss(a: Big, p: usize) -> Big {
    let (k, t) = exp_parts(a.mul(a).neg(), p);
    let root = Big::constant(&PIO2_BIG, p).mul_pow2(1).sqrt();
    t.add(one(p)).mul_pow2(k).div(root)
}

/// `erf a = 2a e^(-a^2) / sqrt(pi) (1 + 2a^2/3 + (2a^2)^2/(3 5) + ...)`, for `0 < a <= 28`.
/// Every term is positive, so nothing cancels: three units a term, below 600 terms up to 6.
pub(super) fn erf_series(a: f64, p: usize) -> Big {
    let a = Big::from_f64(a, p);
    let t2 = a.mul(a).mul_pow2(1);
    let mut sum = one(p);
    let mut term = one(p);
    let mut n = 1u64;
    loop {
        term = term.mul(t2).div_small(2 * n + 1);
        sum = sum.add(term);
        // Past the largest term, and falling by half or more: the rest is below this term.
        if negligible(&term, &sum, p) {
            break;
        }
        n += 1;
    }
    sum.mul(gauss(a, p)).mul(a).mul_pow2(1)
}

/// `erfc a` for `6 <= a < 28`, by Laplace's continued fraction
/// `e^(-a^2) / sqrt(pi) / (a + (1/2)/(a + 1/(a + (3/2)/(a + ...))))`.
///
/// Its partial numerators and denominators are positive, so the convergents `A_n / B_n` lie
/// on alternating sides of the value: `|A_n/B_n - A_(n-1)/B_(n-1)| = n!'/(B_n B_(n-1))`, with
/// `n!'` the product of the partial numerators, bounds the rest. The loop stops where that is below
/// `2^-64p` of the fraction, which is above `1/(2a)`: 541 steps at 6, the most, at 512 bits. `A_n`
/// and `B_n` are sums of positive terms, three units a step.
fn erfc_tail(a: f64, p: usize) -> Big {
    let x = Big::from_f64(a, p);
    let (mut a0, mut a1) = (Big::zero(p), one(p));
    let (mut b0, mut b1) = (one(p), x);
    let mut numerators = one(p);
    let mut n = 1u64;
    loop {
        // The next partial numerator is n/2.
        let a2 = x.mul(a1).add(a0.mul_small(n).mul_pow2(-1));
        let b2 = x.mul(b1).add(b0.mul_small(n).mul_pow2(-1));
        numerators = numerators.mul_small(n).mul_pow2(-1);
        let step = numerators.exponent() - b1.exponent() - b2.exponent() + 2;
        (a0, a1) = (a1, a2);
        (b0, b1) = (b1, b2);
        if step < -x.exponent() - 1 - 64 * p as i64 {
            break;
        }
        n += 1;
    }
    gauss(x, p).mul(a1.div(b1))
}

/// The Stirling series' terms kept, and the least argument it is used from, at up to 3
/// limbs: the first term left out, which bounds the error, is below `2^-192`.
const STIRLING_192: (usize, u64) = (20, 64);

/// [`STIRLING_192`] at more limbs: the first term left out is below `2^-512`.
const STIRLING_512: (usize, u64) = (51, 192);

/// The most terms of the Stirling series.
const STIRLING_TERMS: usize = 51;

/// `ln |Gamma(x)|`, correctly rounded, for a finite `x` that is neither zero, a negative
/// integer, 1 nor 2.
///
/// The error is stated against `1 + |v|`, as the value has zeros (at 1, at 2 and between
/// the integers below -2) next to which its terms cancel. The proof gives an error of
/// [`ln_gamma_big`] below `2^45` units of `2^(-64p) (1 + |v|)`, and below `2^34` for `x > 0`.
/// The ball of [`C`] has `2^47` units of `2^(-64p) max(|v|, 1)`, so it contains the value. If no
/// rung decides, the result is the rounding of a number within `2^-467 (1 + |v|)` of the value.
///
/// The rest is tested and not proved.
/// No value here is below `2^-54` in size, so that error stays far below the spacing of the
/// doubles at the result, whether or not a rung decides:
///
/// - For `x > 0` the function is convex with its zeros at 1 and 2, so the smallest values are at
///   the doubles next to these.
/// - For `x = -a`, `|Gamma(-a)| = pi / (|sin(pi a)| Gamma(1 + a))`. Below `a = 2`,
///   `Gamma(1 + a) <= 2` makes that at least `pi/2`. From `a = 18`, `a` is `2^-48` or more from
///   an integer, so it is at most `2^47 pi / 18! < 0.07`. The logarithm is above 0.4 in size in both.
/// - Between two poles from -2 to -18 it is convex again, rises to infinity at both and is
///   negative halfway, so it has one zero in each half, and its smallest values are at the
///   doubles beside those. The test `no_logarithm_of_gamma_is_tiny` finds them all; the least is
///   `5.6e-17`, at `-0x1.3a7fc9600f86cp+1`.
#[cold]
#[inline(never)]
pub(super) fn ln_gamma(x: f64) -> f64 {
    // From 192 bits: 128 would leave a ball no smaller than that of the double-double path,
    // where the sum of logarithms cancels.
    ziv_abs(&[3, LADDER[1]], C, |p| ln_gamma_big(x, p))
}

/// `ln |Gamma(x)|` at precision `p`, within the error [`ln_gamma`] states.
///
/// Below zero, by the reflection `|Gamma(-a)| = pi / (a sin(pi f) Gamma(a))` with `f` the
/// distance from `a` to an integer, exactly: a double's fractional part is one, and so is 1
/// less it from a half up.
pub(super) fn ln_gamma_big(x: f64, p: usize) -> Big {
    if x > 0.0 {
        return ln_gamma_positive(x, p);
    }
    let a = -x;
    let f = a - a.floor();
    let f = if f > 0.5 { 1.0 - f } else { f };
    let pi = Big::constant(&PIO2_BIG, p).mul_pow2(1);
    let s = if f <= 0.25 {
        sin_series(pi.mul(Big::from_f64(f, p)), p)
    } else {
        cos_series(pi.mul(Big::from_f64(0.5 - f, p)), p)
    };
    ln_of(pi.div(s.mul(Big::from_f64(a, p))), p).sub(ln_gamma_positive(a, p))
}

/// `ln Gamma(x)` for a finite `x > 0`: `Gamma(x) = Gamma(y) / (x (x + 1) ... (y - 1))` with `y`
/// from where the Stirling series serves, and
/// `ln Gamma(y) = (y - 1/2) ln y - y + ln(2 pi)/2 + 1/(12 y) - 1/(360 y^3) + ...`.
fn ln_gamma_positive(x: f64, p: usize) -> Big {
    let (terms, least) = if p <= 3 { STIRLING_192 } else { STIRLING_512 };
    let (y, product, k) = raised(Big::from_f64(x, p), Big::from_u64(least, p), p);
    let half = one(p).mul_pow2(-1);
    let two_pi = Big::constant(&PIO2_BIG, p).mul_pow2(2);
    let mut v = y.sub(half).mul(ln_of(y, p)).sub(y);
    v = v.add(ln_of(two_pi, p).mul_pow2(-1));
    v = v.add(stirling_series(y, terms, p));
    if k == 0 { v } else { v.sub(ln_of(product, p)) }
}

/// The first `y = x + k` from `least` on, with `x (x + 1) ... (y - 1)` and `k`.
fn raised(x: Big, least: Big, p: usize) -> (Big, Big, u64) {
    let mut y = x;
    let mut product = one(p);
    let mut k = 0u64;
    while y.cmp_mag(&least) == core::cmp::Ordering::Less {
        product = product.mul(y);
        k += 1;
        y = x.add(Big::from_u64(k, p));
    }
    (y, product, k)
}

/// `1/(12 y) - 1/(360 y^3) + ...`, `terms` terms: the `k`-th is `B_2k / (2k (2k - 1) y^(2k - 1))`
/// `= ±T_k / ((2k - 1) 4^k (4^k - 1) y^(2k - 1))`, with `T_k` the tangent numbers 1, 2, 16, 272.
#[expect(
    clippy::indexing_slicing,
    reason = "the loop stays as in the version with a proof, which covers each index"
)]
fn stirling_series(y: Big, terms: usize, p: usize) -> Big {
    let tangent = tangent_numbers(terms, p);
    let y1 = y.recip();
    let y2 = y1.mul(y1);
    let mut power = y1;
    let mut sum = Big::zero(p);
    let mut i = 0;
    while i < terms {
        let term = stirling_term(tangent[i], power, i, p);
        if negligible(&term, &y, p) {
            break;
        }
        sum = sum.add(term.with_sign(i % 2 == 1));
        power = power.mul(y2);
        i += 1;
    }
    sum
}

/// `t power / ((2k - 1) 4^k (4^k - 1))`, `k = i + 1`.
fn stirling_term(t: Big, power: Big, i: usize, p: usize) -> Big {
    let k = i as i64 + 1;
    let below = one(p)
        .mul_pow2(2 * k)
        .sub(one(p))
        .mul_small(2 * i as u64 + 1);
    t.mul(power).div(below).mul_pow2(-2 * k)
}

/// The first `terms` tangent numbers, by the recurrence of R. P. Brent and D. Harvey, "Fast
/// computation of Bernoulli, tangent and secant numbers" (2013), which adds positive terms
/// only: eight units a step, along at most `2 terms` steps.
#[expect(
    clippy::indexing_slicing,
    reason = "the loops stay as in the version with a proof, which covers each index"
)]
fn tangent_numbers(terms: usize, p: usize) -> [Big; STIRLING_TERMS] {
    let mut tangent = [one(p); STIRLING_TERMS];
    let mut k = 1;
    while k < terms {
        tangent[k] = tangent[k - 1].mul_small(k as u64);
        k += 1;
    }
    k = 1;
    while k < terms {
        tangent_pass(&mut tangent, k, terms, p);
        k += 1;
    }
    tangent
}

/// One pass of the recurrence, from place `k` on.
#[expect(
    clippy::indexing_slicing,
    reason = "the loop stays as in the version with a proof, which covers each index"
)]
fn tangent_pass(tangent: &mut [Big; STIRLING_TERMS], k: usize, terms: usize, p: usize) {
    let mut before = Big::zero(p);
    let mut j = k;
    while j < terms {
        let d = (j - k) as u64;
        before = before.mul_small(d).add(tangent[j].mul_small(d + 2));
        tangent[j] = before;
        j += 1;
    }
}

/// `|x|^n`, correctly rounded, for a finite nonzero `x` and a nonzero `n`: the exact check, then
/// squaring in [`Big`].
#[cold]
#[inline(never)]
pub(super) fn powi(x: f64, n: i32) -> f64 {
    let a = x.abs();
    if let Some(r) = exact_pow(a, f64::from(n)) {
        return r;
    }
    ziv(C, |p| powi_big(a, n, p))
}

/// `a^n` in [`Big`] for a finite positive `a`: at most 62 products and a reciprocal. A square doubles the
/// error of its base, so the error is up to `4 |n| + 18` units, below `2^34`.
fn powi_big(a: f64, n: i32, p: usize) -> Big {
    let mut base = Big::from_f64(a, p);
    let mut acc = one(p);
    let mut k = n.unsigned_abs();
    while k > 0 {
        if k & 1 == 1 {
            acc = acc.mul(base);
        }
        k >>= 1;
        if k > 0 {
            base = base.mul(base);
        }
    }
    if n < 0 { acc.recip() } else { acc }
}

/// The double nearest `sqrt(a^2 + b^2)`, given `r` within one ulp of it, for finite
/// nonnegative `a` and `b` (not both zero): `r` moved to a neighbour while the square of
/// the midpoint between them says the root lies past it, a tie to even. Exact: the sum of
/// squares spans under 240 bits and the midpoints' squares 108, inside 320. The reference of
/// `hypot`'s tests; `hypot` itself ends in `exact_root`.
#[cfg(test)]
pub(super) fn hypot_exact(a: f64, b: f64, r: f64) -> f64 {
    const P: usize = 5;
    let (ba, bb) = (Big::from_f64(a, P), Big::from_f64(b, P));
    let s = ba.mul(ba).add(bb.mul(bb));
    // s - mid^2 for the midpoint between r and its neighbour above (up) or below.
    let past = |r: f64, up: bool| -> Big {
        let mid = midpoint(r, up, P);
        s.sub(mid.mul(mid))
    };
    nearest_root(r, past)
}

/// The double nearest `c / sqrt(sx^2 + sn^2)` for the scaled components of
/// [`super::root::unit2`] (`c` one of `sx`, `sn`; both normal, within `2^61` of each
/// other), given `r` within one ulp of it: as [`hypot_exact`], each midpoint `mid` against
/// the value by the sign of `c^2 - mid^2 (sx^2 + sn^2)`, exactly (the sum spans under 230
/// bits, times the 108-bit square of a midpoint, inside 384), a tie to even.
#[cold]
#[inline(never)]
pub(super) fn unit_exact(c: f64, sx: f64, sn: f64, r: f64) -> f64 {
    const P: usize = 6;
    let (bx, bn) = (Big::from_f64(sx, P), Big::from_f64(sn, P));
    let s = bx.mul(bx).add(bn.mul(bn));
    let bc = Big::from_f64(c, P);
    let c2 = bc.mul(bc);
    nearest_root(r, |r, up| {
        let mid = midpoint(r, up, P);
        c2.sub(mid.mul(mid).mul(s))
    })
}

/// Whether `t = fl(mn / mx)`, positive and at most the least normal, came from a quotient lying
/// exactly on a midpoint below that number (an odd multiple of `2^-1075`): `mn = mid mx`
/// exactly, for the midpoint on either side of `t`.
#[cold]
#[inline(never)]
pub(super) fn is_midpoint_ratio(mn: f64, mx: f64, t: f64) -> bool {
    const P: usize = 2;
    let (bn, bm) = (Big::from_f64(mn, P), Big::from_f64(mx, P));
    [true, false]
        .into_iter()
        .any(|up| bn.sub(midpoint(t, up, P).mul(bm)).is_zero())
}

/// For [`is_midpoint_ratio`]'s case: the double just below the midpoint that `mn / mx`
/// equals (the neighbour of `t` toward zero when `t` was rounded up to it, else `t`).
#[cold]
#[inline(never)]
pub(super) fn below_midpoint(mn: f64, mx: f64, t: f64) -> f64 {
    const P: usize = 2;
    let (bn, bm) = (Big::from_f64(mn, P), Big::from_f64(mx, P));
    if bn.sub(midpoint(t, false, P).mul(bm)).is_zero() {
        // The midpoint lies below t: t was the even neighbour above it.
        f64::from_bits(t.to_bits() - 1)
    } else {
        t
    }
}

/// The double nearest `cbrt(x)` for a finite positive `x`, given `r` within one ulp of
/// it, as [`hypot_exact`]: the cube of a 54-bit midpoint is 162 bits, inside 256, and
/// never equals a double, so no tie arises. The reference of `cbrt`'s tests, as [`hypot_exact`].
#[cfg(test)]
pub(super) fn cbrt_exact(x: f64, r: f64) -> f64 {
    const P: usize = 4;
    let bx = Big::from_f64(x, P);
    nearest_root(r, |r, up| {
        let mid = midpoint(r, up, P);
        bx.sub(mid.mul(mid).mul(mid))
    })
}

/// The midpoint between a positive finite `r` and its neighbour above (`up`) or below,
/// exactly (the one above `f64::MAX` is `2^1024 - 2^970`).
fn midpoint(r: f64, up: bool, p: usize) -> Big {
    let bits = r.to_bits();
    let field = (bits >> 52) as i64;
    let ulp_exp = field.max(1) - 1075;
    // Below a power of two (not the least normal) the gap is half as wide.
    let half = if !up && bits.trailing_zeros() >= 52 && field > 1 {
        ulp_exp - 2
    } else {
        ulp_exp - 1
    };
    let h = Big::from_u64(1, p).mul_pow2(half);
    let rb = Big::from_f64(r, p);
    if up { rb.add(h) } else { rb.sub(h) }
}

/// Steps `r` (positive, or infinite: read as `f64::MAX`) to the nearest double, where
/// `past(r, up)` is the value minus the midpoint's power (positive: the value lies above
/// that midpoint).
fn nearest_root(r: f64, past: impl Fn(f64, bool) -> Big) -> f64 {
    let mut r = if r.is_finite() { r } else { f64::MAX };
    for _ in 0..4 {
        let d = past(r, true);
        if d.is_zero() {
            // a tie between r and the next: to even
            let next = f64::from_bits(r.to_bits() + 1);
            return if r.to_bits() & 1 == 0 { r } else { next };
        }
        if !d.is_neg() {
            r = f64::from_bits(r.to_bits() + 1);
            if r.is_infinite() {
                return r;
            }
            continue;
        }
        if r.to_bits() > 0 {
            let d = past(r, false);
            if d.is_zero() {
                let prev = f64::from_bits(r.to_bits() - 1);
                return if r.to_bits() & 1 == 0 { r } else { prev };
            }
            if d.is_neg() {
                r = f64::from_bits(r.to_bits() - 1);
                continue;
            }
        }
        return r;
    }
    r
}

/// `2 / sqrt(pi)`, for the tests of the tables.
#[cfg(test)]
pub(super) fn two_over_sqrt_pi(p: usize) -> Big {
    let pi = Big::constant(&PIO2_BIG, p).mul_pow2(1);
    pi.sqrt().recip().mul_pow2(1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_testkit::mp;

    /// The inputs of a CORE-MATH `.wc` file: `x` or `x,y` per line.
    fn inputs(text: &str) -> Vec<(f64, f64)> {
        let num = |s: &str| mp::parse_f64(s.split_whitespace().next().unwrap_or("")).unwrap();
        text.lines()
            .filter_map(|l| {
                let d = l.split('#').next()?.trim();
                if d.is_empty() {
                    return None;
                }
                let mut it = d.split(',');
                let x = num(it.next()?);
                Some((x, it.next().map_or(0.0, num)))
            })
            .collect()
    }

    macro_rules! wc {
        ($name:literal) => {
            inputs(include_str!(concat!(
                "../../tests/data/core-math/",
                $name,
                ".wc"
            )))
        };
    }

    /// Checks `got` against `want` at every input where `want` decides it.
    fn agree(
        name: &str,
        xs: &[(f64, f64)],
        ok: impl Fn(f64, f64) -> bool,
        got: impl Fn(f64, f64) -> f64,
        want: impl Fn(f64, f64) -> Option<f64>,
    ) {
        let mut bad = Vec::new();
        let mut n = 0;
        for &(x, y) in xs {
            if !ok(x, y) {
                continue;
            }
            let Some(w) = want(x, y) else { continue };
            n += 1;
            let g = got(x, y);
            if g.to_bits() != w.to_bits() {
                bad.push(format!("{name}({x:e}, {y:e}): got {g:e}, want {w:e}"));
            }
        }
        assert!(n > 0, "{name}: nothing checked");
        assert!(
            bad.is_empty(),
            "{} of {n} wrong:\n{}",
            bad.len(),
            bad.join("\n")
        );
    }

    fn fin(x: f64) -> bool {
        x.is_finite() && x != 0.0
    }

    #[test]
    fn exponentials_at_the_worst_cases() {
        agree(
            "exp",
            &wc!("exp"),
            |x, _| fin(x) && x.abs() < 1000.0,
            |x, _| exp(x),
            |x, _| mp::exp(x),
        );
        agree(
            "exp2",
            &wc!("exp2"),
            |x, _| fin(x) && x.abs() < 1100.0,
            |x, _| exp2(x),
            |x, _| mp::exp2(x),
        );
        let h = |x: f64, _| fin(x) && x.abs() < 1000.0;
        agree("sinh", &wc!("sinh"), h, |x, _| sinh(x), |x, _| mp::sinh(x));
        agree("cosh", &wc!("cosh"), h, |x, _| cosh(x), |x, _| mp::cosh(x));
        agree("tanh", &wc!("tanh"), h, |x, _| tanh(x), |x, _| mp::tanh(x));
    }

    #[test]
    fn logarithms_at_the_worst_cases() {
        let pos = |x: f64, _| fin(x) && x > 0.0;
        agree("ln", &wc!("log"), pos, |x, _| ln(x), |x, _| mp::ln(x));
        agree(
            "log2",
            &wc!("log2"),
            pos,
            |x, _| log2(x),
            |x, _| mp::log2(x),
        );
        agree(
            "log10",
            &wc!("log10"),
            pos,
            |x, _| log10(x),
            |x, _| mp::log10(x),
        );
    }

    #[test]
    fn trigonometric_at_the_worst_cases() {
        let f = |x: f64, _| fin(x);
        agree(
            "sin",
            &wc!("sin"),
            f,
            |x, _| sin_quadrant(x, 0),
            |x, _| mp::sin(x),
        );
        agree(
            "cos",
            &wc!("cos"),
            f,
            |x, _| sin_quadrant(x, 1),
            |x, _| mp::cos(x),
        );
        agree("tan", &wc!("tan"), f, |x, _| tan(x), |x, _| mp::tan(x));
    }

    #[test]
    fn inverse_at_the_worst_cases() {
        agree(
            "atan",
            &wc!("atan"),
            |x, _| fin(x),
            |x, _| atan(x),
            |x, _| mp::atan(x),
        );
        let unit = |x: f64, _| fin(x) && x.abs() <= 1.0;
        agree(
            "asin",
            &wc!("asin"),
            unit,
            |x, _| asin(x),
            |x, _| mp::asin(x),
        );
        agree(
            "acos",
            &wc!("acos"),
            |x, _| x.abs() <= 1.0,
            |x, _| acos(x),
            |x, _| mp::acos(x),
        );
        agree(
            "atan2",
            &wc!("atan2"),
            |y, x| fin(x) && fin(y),
            atan2,
            mp::atan2,
        );
    }

    /// `(y, x, atan2(y, x))` as bits, where `y/x` is very near a midpoint of two doubles or is one:
    /// `y 2^k = m x + d` for an odd `m` and a small `d`, solved modulo `2^k`. The results are from exact
    /// fractions.
    #[test]
    fn atan2_where_the_quotient_is_near_a_midpoint() {
        const ROWS: [(u64, u64, u64); 12] = [
            // subnormal quotients, a part in 2^105 above
            (0x0353a0aae43eab44, 0x4333c5fd414c343d, 0x000fe1ccea107e76),
            (0x03535a8550d4c48b, 0x433f1ca27311d8a3, 0x0009f3fa7a22327b),
            (0x0352449025fdb146, 0x433c7950d5f4b3b3, 0x000a43d8af526643),
            (0x035774d195159647, 0x433885c77204e52d, 0x000f4de77c9226ae),
            // normal quotients, a part in 2^105 or 2^106 above
            (0x1dd774ecafcf1f8a, 0x5d7b03f5f0261886, 0x004bc8df2fefafcb),
            (0x01e309927fe9f901, 0x22aaef92084f3dd7, 0x1f269dd90f9cfd0d),
            (0x12b54152ee7b9436, 0x2ff36179f72f2bb9, 0x22b18c24acd04abc),
            // below, by a part in 2^82 and in 2^106
            (0x1bdf3ed15a880900, 0x5cd54596a107b750, 0x00000005e01d5b4b),
            (0x024fddb12548051e, 0x42175d68e65a8149, 0x0025d24af53b207c),
            // midpoints: the angle is below each
            (0x0000000000000001, 0x4000000000000000, 0x0000000000000000),
            (0x0000000000000003, 0x4000000000000000, 0x0000000000000001),
            (0x001fffffffffffff, 0x4000000000000000, 0x000fffffffffffff),
        ];
        for (y, x, want) in ROWS {
            for sign in [0, 1 << 63] {
                let (y, x, want) = (f64::from_bits(y | sign), f64::from_bits(x), want | sign);
                for (name, got) in [
                    ("accurate::atan2", atan2(y, x)),
                    ("fmath::atan2", crate::fmath::atan2(y, x)),
                ] {
                    assert_eq!(got.to_bits(), want, "{name}({y:e}, {x:e})");
                }
                if let Some(r) = mp::atan2(y, x) {
                    assert_eq!(r.to_bits(), want, "mp::atan2({y:e}, {x:e})");
                }
            }
        }
    }

    #[test]
    fn roots_and_powers_at_the_worst_cases() {
        agree(
            "cbrt",
            &wc!("cbrt"),
            |x, _| fin(x),
            |x, _| {
                let r = cbrt_exact(x.abs(), crate::fmath::cbrt(x).abs());
                if x < 0.0 { -r } else { r }
            },
            |x, _| mp::cbrt(x),
        );
        agree(
            "hypot",
            &wc!("hypot"),
            |x, y| fin(x) && fin(y),
            |x, y| hypot_exact(x.abs(), y.abs(), crate::fmath::hypot(x, y)),
            mp::hypot,
        );
        agree(
            "pow",
            &wc!("pow"),
            |x, y| fin(x) && x > 0.0 && fin(y) && (y * crate::fmath::ln(x)).abs() < 740.0,
            pow,
            mp::pow,
        );
        for (x, y) in [(1781.0, 5.0), (194701.5625, 2.5), (dd::pow2(-537), 2.0)] {
            assert_eq!(
                pow(x, y).to_bits(),
                mp::pow(x, y).unwrap().to_bits(),
                "{x} {y}"
            );
        }
    }

    /// Random inputs over each function's whole range (bit patterns, so every binade),
    /// against the reference.
    #[test]
    fn random_inputs_over_the_ranges() {
        let mut st = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        let mut any = |lo: f64, hi: f64| -> f64 {
            loop {
                let x = f64::from_bits(next());
                if x.is_finite() && x != 0.0 && x.abs() >= lo && x.abs() <= hi {
                    return x;
                }
            }
        };
        let mut xs = Vec::new();
        for _ in 0..300 {
            xs.push((any(0.0, 1000.0), any(0.0, 1000.0)));
            xs.push((any(0.0, f64::MAX), any(0.0, f64::MAX)));
            xs.push((any(0.0, 1.0), any(0.0, 20.0)));
        }
        let f = |x: f64, _| fin(x);
        let small = |x: f64, _| fin(x) && x.abs() < 1000.0;
        let pos = |x: f64, _| fin(x) && x > 0.0;
        let below_28 = |x: f64, _| fin(x) && x.abs() < 28.0;
        agree("exp", &xs, small, |x, _| exp(x), |x, _| mp::exp(x));
        agree("exp2", &xs, small, |x, _| exp2(x), |x, _| mp::exp2(x));
        agree("sinh", &xs, small, |x, _| sinh(x), |x, _| mp::sinh(x));
        agree("cosh", &xs, small, |x, _| cosh(x), |x, _| mp::cosh(x));
        agree("tanh", &xs, small, |x, _| tanh(x), |x, _| mp::tanh(x));
        agree("ln", &xs, pos, |x, _| ln(x), |x, _| mp::ln(x));
        agree("log2", &xs, pos, |x, _| log2(x), |x, _| mp::log2(x));
        agree("log10", &xs, pos, |x, _| log10(x), |x, _| mp::log10(x));
        agree("sin", &xs, f, |x, _| sin_quadrant(x, 0), |x, _| mp::sin(x));
        agree("cos", &xs, f, |x, _| sin_quadrant(x, 1), |x, _| mp::cos(x));
        agree("tan", &xs, f, |x, _| tan(x), |x, _| mp::tan(x));
        agree("atan", &xs, f, |x, _| atan(x), |x, _| mp::atan(x));
        let unit = |x: f64, _| fin(x) && x.abs() <= 1.0;
        agree("asin", &xs, unit, |x, _| asin(x), |x, _| mp::asin(x));
        agree("acos", &xs, unit, |x, _| acos(x), |x, _| mp::acos(x));
        agree("atan2", &xs, |y, x| fin(x) && fin(y), atan2, mp::atan2);
        agree("erfc", &xs, below_28, |x, _| erfc(x), |x, _| mp::erfc(x));
        agree(
            "ln_gamma",
            &xs,
            f,
            |x, _| ln_gamma(x),
            |x, _| mp::ln_gamma(x),
        );
        agree(
            "pow",
            &xs,
            |x, y| fin(x) && x > 0.0 && fin(y) && (y * crate::fmath::ln(x)).abs() < 740.0,
            pow,
            mp::pow,
        );
    }
}
