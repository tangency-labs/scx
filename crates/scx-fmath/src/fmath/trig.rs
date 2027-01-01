// Written for solidcorex. Apache-2.0.
//! The paths of `sin`, `cos`, `sin_cos` and `tan` for the arguments that their fast paths
//! (in `wave`) leave: `sin_rare`, `cos_rare`, `sin_cos_rare` and `tan_rare`. They take every
//! argument. `degrees` uses the two kernels here for `sind` and `cosd`.
//!
//! They follow a version with a proof (research note 70, section 4.3, says where it is), so the
//! names, the expressions and the order of the operations stay as they are. Each value that
//! [`sin_if`], [`cos_if`], [`sin_cos_if`] and [`tan_if`] give is the double nearest to the true
//! value. For the other arguments, the last phase in `accurate` has a proof too.
//!
//! Reduction to `x = n pi/2 + y` with `|y| <= pi/4` (a hair over is harmless): below
//! `2^20` by Cody-Waite with `pi/2` in four pieces (152 bits); above, by Payne-Hanek with
//! a 192-bit window of the bits of `2/pi` and exact integer products. `y` is a
//! double-double within `2^-102 |y|` plus `2^-127` of the true reduced argument
//! (Cody-Waite: the one rounded sum `ae + be - k PIO2_4`, below `2^-52 |y| + 2^-84`, and
//! the `2^-137` of `k` times `PIO2_4`'s rounding; Payne-Hanek: the fraction truncated to
//! 128 bits of a quadrant, and the window's end). No double lies closer than `2^-60.89`
//! to a multiple of `pi/2` (at `6381956970095103 2^797`; Muller, "Elementary Functions",
//! ch. 11). The proof uses only `|y| >= 2^-63`, so `y` is within `2^-63.9 |y|` (the largest
//! seen: `2^-68.2`).
//!
//! Kernels: `y = i/64 + h` with `|h| <= 1/128`; `sin` and `cos` of `i/64` come from a
//! double-double table, and of `h` from short series.
//!
//! Rounding: a fast kernel in doubles with a Ziv test, then the double-double kernel
//! with its own, then the multi-precision fallback.

use super::accurate;
use super::dd::{self, ROUND_SHIFT, at};
use super::tables::{INV_PIO2, PIO2, PIO2_1, PIO2_2, PIO2_3, PIO2_4, SINCOS_TAB, TWO_OVER_PI};
use crate::eft::{fast_two_sum, two_prod, two_sum};

/// `2^20`: below it, the products of the Cody-Waite reduction are exact.
const NEAR: f64 = 1_048_576.0;

/// `(n mod 4, y)` with `x = n pi/2 + y`, for finite `x`.
#[inline]
fn reduce(x: f64) -> (u64, (f64, f64)) {
    let size = x.abs();
    if size < NEAR {
        return cody_waite(x);
    }
    let (n, y) = payne_hanek(size);
    if x < 0.0 {
        ((4 - n) & 3, neg(y))
    } else {
        (n, y)
    }
}

/// [`reduce`] for `|x| < 2^20`.
#[inline]
fn cody_waite(x: f64) -> (u64, (f64, f64)) {
    // k * PIO2_1, k * PIO2_2 and k * PIO2_3 are exact (33 + 20 bits), and so is
    // x - k * PIO2_1 (Sterbenz). The last bits of `shifted` are those of the whole number k.
    let shifted = x * INV_PIO2 + ROUND_SHIFT;
    let k = shifted - ROUND_SHIFT;
    let (a, ae) = two_sum(x - k * PIO2_1, -(k * PIO2_2));
    let (b, be) = two_sum(a, -(k * PIO2_3));
    (shifted.to_bits() & 3, two_sum(b, (ae + be) - k * PIO2_4))
}

/// `2^61`: a half in the highest word of [`turns`].
const HALF_TURN: u64 = 0x2000_0000_0000_0000;

/// Payne-Hanek reduction of a finite `x >= 2^20`.
fn payne_hanek(x: f64) -> (u64, (f64, f64)) {
    // x = mant * 2^ex, mant an integer below 2^53, ex >= -32.
    let bits = x.to_bits();
    let mant = (bits & 0x000f_ffff_ffff_ffff) | 0x0010_0000_0000_0000;
    // x * 2/pi mod 4 needs the bits of 2/pi of weight 2^(1 - ex) down: global bit index
    // ex + 62 counts from the top of word 0 (weight 2^63).
    let (r2, r1, r0) = turns(mant, (bits >> 52) - 1013);
    // The top two bits are n mod 4, and the others the fraction. A half more rounds n to the
    // nearest, and moves the fraction from -1/2..1/2 to 0..1.
    let moved = r2.wrapping_add(HALF_TURN);
    (moved >> 62, dd::mul(fraction(moved, r1, r0), PIO2))
}

/// `mant` times the 192 bits of `2/pi` from place `start`, mod `2^192`, from the highest word. For
/// `x = mant 2^ex` and `start = ex + 62`, `x * 2/pi mod 4` is that times `2^-190`.
#[inline]
fn turns(mant: u64, start: u64) -> (u64, u64, u64) {
    let (q, sh) = ((start / 64) as usize, start % 64);
    let m = u128::from(mant);
    let p0 = m * u128::from(window(q + 2, sh));
    let p1 = m * u128::from(window(q + 1, sh)) + (p0 >> 64);
    let p2 = m * u128::from(window(q, sh)) + (p1 >> 64);
    (low_word(p2), low_word(p1), low_word(p0))
}

/// The 64 bits of `2/pi` from bit `sh` of word `i`.
#[inline]
fn window(i: usize, sh: u64) -> u64 {
    let high = at(&TWO_OVER_PI, i);
    if sh == 0 {
        high
    } else {
        (high << sh) | (at(&TWO_OVER_PI, i + 1) >> (64 - sh))
    }
}

#[inline]
fn low_word(wide: u128) -> u64 {
    (wide % 0x1_0000_0000_0000_0000) as u64
}

const TWO_42: f64 = 4_398_046_511_104.0;
/// `2^-43`, `2^-86` and `2^-128`.
const UNIT_43: f64 = f64::from_bits(0x3d40_0000_0000_0000);
const UNIT_86: f64 = f64::from_bits(0x3a90_0000_0000_0000);
const UNIT_128: f64 = f64::from_bits(0x37f0_0000_0000_0000);

/// The fraction of [`payne_hanek`], less the half that its highest word has more, as a pair: its
/// first 128 bits, cut in parts of 43, 43 and 42 bits, which are exact doubles.
#[inline]
fn fraction(moved: u64, r1: u64, r0: u64) -> (f64, f64) {
    let a = (moved % 0x4000_0000_0000_0000 / 0x8_0000) as f64;
    let b = (moved % 0x8_0000 * 0x100_0000 + r1 / 0x100_0000_0000) as f64;
    let c = (r1 % 0x100_0000_0000 * 4 + r0 / 0x4000_0000_0000_0000) as f64;
    let (h, e) = fast_two_sum((a - TWO_42) * UNIT_43, b * UNIT_86);
    two_sum(h, e + c * UNIT_128)
}

/// 64 places in one unit of the angle, and the size of one.
const PLACES: f64 = 64.0;
const SLOT: f64 = 0.015_625;

/// `(i, h)` with `y = i/64 + h` and `|h| <= 1/128`, for `y` in `0..=0.8`. `h` is exact.
#[inline]
fn placed(y: f64) -> (usize, f64) {
    let shifted = y * PLACES + ROUND_SHIFT;
    let i = shifted - ROUND_SHIFT;
    ((shifted.to_bits() & 63) as usize, y - i * SLOT)
}

/// `1/6` as a double-double.
const SIXTH_HIGH: f64 = f64::from_bits(0x3fc5555555555555);
const SIXTH_LOW: f64 = f64::from_bits(0x3c65555555555555);
/// The other coefficients of the series.
const INV_24: f64 = 1.0 / 24.0;
const INV_120: f64 = 1.0 / 120.0;
const INV_720: f64 = 1.0 / 720.0;
const INV_5040: f64 = 1.0 / 5040.0;
const INV_40320: f64 = 1.0 / 40_320.0;
const INV_362880: f64 = 1.0 / 362_880.0;

/// `sin t`, for `t2 = t^2`.
#[inline]
fn small_sine(t: (f64, f64), t2: (f64, f64)) -> (f64, f64) {
    let u = t2.0;
    let w = u * (INV_120 + u * (u * INV_362880 - INV_5040));
    let (p, e) = two_sum(-SIXTH_HIGH, w);
    dd::add(t, dd::mul(dd::mul(t2, t), (p, e - SIXTH_LOW)))
}

/// `cos t - 1`, for `t2 = t^2`.
#[inline]
fn small_cosine(t2: (f64, f64)) -> (f64, f64) {
    let u = t2.0;
    let v = u * (INV_24 + u * (u * INV_40320 - INV_720));
    dd::mul(t2, two_sum(-0.5, v))
}

/// `(sin y, cos y)` as double-doubles, for the reduced `|y| <= 0.8`: `|y| = a + t` with
/// `a = i/64` from the table and `t = h + yl` (`|h| <= 1/128`), and
/// `sin(a + t) = sin a + sin a (cos t - 1) + cos a sin t`,
/// `cos(a + t) = cos a + cos a (cos t - 1) - sin a sin t`.
///
/// Error, relative to `sin y` and `cos y` of the double-double `y`: the proof has `2^-82.4` for
/// the sine and `2^-83.5` for the cosine. By hand it is below `2^-82.6` for the two.
/// With `u = fl(t^2)`, `sin t - t = t^3 (-1/6 + w)` and `cos t - 1 = t^2 (-1/2 + v)`,
/// `w` and `v` in doubles: both within `2^-51.2` of themselves (four roundings), so
/// `sin t` within `2^-85.9 |t|` (`|w| <= 2^-20.9`, `t^2/6 <= 2^-16.6`) and `cos t - 1`
/// within `2^-83.8` (`|v| <= 2^-18.6`, `t^2 <= 2^-14`). The series stop at `t^9/9!` and
/// `t^8/8!` (dropped: `2^-95.2 |t|` and `2^-91.8`). `sin a <= 2 |sin y|` and `cos y >=
/// 0.69`, so the `cos t - 1` term gives at most `2^-82.8` of either result and `sin t`
/// `2^-85.4`; the double-double products and sums (about `2^-104` each, of terms below
/// `2 |sin y|`) and the table's `2^-106` add below `2^-97`.
#[inline]
fn precise(y: (f64, f64)) -> ((f64, f64), (f64, f64)) {
    let p = Precise::new(y);
    (p.sin(), p.cos())
}

/// The parts [`precise`] shares between `sin y` and `cos y`.
#[derive(Clone, Copy)]
pub(super) struct Precise {
    neg: bool,
    /// `sin a`, `cos a`, `sin t` and `cos t - 1`.
    sa: (f64, f64),
    ca: (f64, f64),
    st: (f64, f64),
    cm: (f64, f64),
}

impl Precise {
    pub(super) fn new(y: (f64, f64)) -> Self {
        let neg_y = y.0 < 0.0;
        let (yh, yl) = if neg_y { neg(y) } else { y };
        let (i, h) = placed(yh);
        let (sh, sl, ch, cl) = at(&SINCOS_TAB, i);
        let t = two_sum(h, yl);
        let t2 = dd::mul(t, t);
        Self {
            neg: neg_y,
            sa: (sh, sl),
            ca: (ch, cl),
            st: small_sine(t, t2),
            cm: small_cosine(t2),
        }
    }

    pub(super) fn sin(&self) -> (f64, f64) {
        let (sa, ca) = (self.sa, self.ca);
        let sin = dd::add(sa, dd::add(dd::mul(sa, self.cm), dd::mul(ca, self.st)));
        if self.neg { neg(sin) } else { sin }
    }

    pub(super) fn cos(&self) -> (f64, f64) {
        let (sa, ca) = (self.sa, self.ca);
        dd::add(ca, dd::add(dd::mul(ca, self.cm), neg(dd::mul(sa, self.st))))
    }
}

#[inline]
pub(super) fn neg(v: (f64, f64)) -> (f64, f64) {
    (-v.0, -v.1)
}

/// The sine or the cosine for quadrant `q`, with its sign.
#[inline]
fn turned(q: u64, v: (f64, f64)) -> (f64, f64) {
    if q >= 2 { neg(v) } else { v }
}

/// `sin(y + q pi/2)` rounded, if a test of one of the two kernels passes: first the fast kernel,
/// then [`slow`]. `y` is a reduced argument, for `q` in `0..=3`.
#[allow(clippy::inline_always)] // one call site per function; out of line it costs a call on the fast path
#[inline(always)]
fn quadrant(q: u64, y: (f64, f64)) -> Option<f64> {
    let pair = if q & 1 == 0 { fast_sin(y) } else { fast_cos(y) };
    round_quadrant(q, y, pair)
}

/// Round the chosen approximation, keeping the quadrant for the slow path.
#[inline]
fn round_quadrant(q: u64, y: (f64, f64), pair: (f64, f64)) -> Option<f64> {
    let (hi, lo) = turned(q, pair);
    if dd::rounds_to_hi(hi, lo, FAST_TEST) {
        return Some(hi);
    }
    slow(q, y)
}

/// [`quadrant`] by [`precise`]. The test's radius is nearly twice the bound: [`precise`]'s
/// `2^-82.4`, with the reduction's `2^-102 |y|` relative (moving `sin y` and `cos y` by no
/// more, relatively) and `2^-127` absolute (by no more, absolutely).
#[inline]
fn slow(q: u64, y: (f64, f64)) -> Option<f64> {
    let p = Precise::new(y);
    let (h, l) = turned(q, if q & 1 == 0 { p.sin() } else { p.cos() });
    dd::round_ball(h, l, PRECISE_ERR * h.abs() + RED_ABS)
}

/// `2^-81.5`.
pub(super) const PRECISE_ERR: f64 = 2.9245251020114406e-25;
/// `2^-126`, twice the reduction's absolute error.
const RED_ABS: f64 = 1.1754943508222875e-38;

/// Below this, `sin x` rounds to `x` and `cos x` to 1.
const TINY: f64 = 7.450580596923828e-9; // 2^-27

/// `sin(x)`, where the rounding test of `wave::sin` fails, and for the arguments that it does
/// not take.
#[cold]
#[inline(never)]
pub(super) fn sin_rare(x: f64) -> f64 {
    match sin_if(x) {
        Some(v) => v,
        None => accurate::sin_quadrant(x, 0),
    }
}

/// `sin(x)`, if a double-double decides it.
#[inline]
fn sin_if(x: f64) -> Option<f64> {
    if !x.is_finite() {
        return Some(f64::NAN);
    }
    if x.abs() < TINY {
        return Some(x);
    }
    let (n, y) = reduce(x);
    quadrant(n, y)
}

/// `cos(x)`, as `sin(x + pi/2)`, like [`sin_rare`].
#[cold]
#[inline(never)]
pub(super) fn cos_rare(x: f64) -> f64 {
    match cos_if(x) {
        Some(v) => v,
        None => accurate::sin_quadrant(x, 1),
    }
}

/// `cos(x)`, like [`sin_if`].
#[inline]
fn cos_if(x: f64) -> Option<f64> {
    if !x.is_finite() {
        return Some(f64::NAN);
    }
    if x.abs() < TINY {
        return Some(1.0);
    }
    let (n, y) = reduce(x);
    quadrant((n + 1) & 3, y)
}

/// The rounding-test constant for [`fast_sin`] and [`fast_cos`]: `1 + 2^-6`, good for
/// `eps < 2^-54 (1 - (1 + 2^-53)/(1 + 2^-6)) = 2^-60.02` ([`dd::rounds_to_hi`]). Against
/// the true value their error is at most `2^-61.3` for the fast kernel plus the reduction's
/// `2^-63.9`. The proof takes `2^-61` for the two: a margin of 1.9 (the largest seen: `2^-65.4`).
/// The test fails for about 1.5% of arguments in `[-4, 4]`.
pub(super) const FAST_TEST: f64 = 1.015_625;

/// The table index, the offset and the two short series shared by [`fast_sin`] and
/// [`fast_cos`]: `|y| = i/64 + h + yl` with `|h| <= 1/128`, `ds = sin(h + yl) - h` and
/// `dc = cos(h + yl) - 1`, in doubles.
///
/// Error, absolute: `ds` has its truncation (`h^9/9!`, below `2^-81`), the dropped
/// `yl (cos h - 1)` (below `2^-68 |y|`) and four roundings of a value below
/// `h^3/6 <= 2^-16.6 |h|`, so is within `2^-67 |h|`. `dc` has its truncation (`h^8/8!`,
/// below `2^-71.3`) and three roundings of a value below `h^2/2 <= 2^-15`: within
/// `2^-65.9`.
#[inline]
fn fast_parts(y: (f64, f64)) -> (usize, f64, f64, f64) {
    let (yh, yl) = if y.0 < 0.0 { neg(y) } else { y };
    let (i, h) = placed(yh);
    let h2 = h * h;
    let ds = h * h2 * (h2 * (INV_120 - h2 * INV_5040) - SIXTH_HIGH) + yl;
    let dc = h2 * (h2 * (INV_24 - h2 * INV_720) - 0.5) - h * yl;
    (i, h, ds, dc)
}

/// `sin y` as an unevaluated `hi + lo` (`|lo|` near `ulp(hi)/2`), for the reduced `y`,
/// in doubles but for one exact product:
/// `sin(a + h) = sin a + cos a h + sin a dc + cos a ds`, with `cos a h` exact and the rest, below
/// `2^-13.7 |sin y|`, summed plainly. The proof has a relative error of `2^-61.3`. By hand it is
/// at most `2^-62`: `2^-64.1` from the eight roundings of the small terms, `2^-64.9` from `dc` (times `sin a <= 2 |sin y|`), `2^-66.7` from
/// `ds`, `2^-67` from the dropped `sl dc`, and the table's `2^-106`.
#[inline]
pub(super) fn fast_sin(y: (f64, f64)) -> (f64, f64) {
    let (i, h, ds, dc) = fast_parts(y);
    let (sh, sl, ch, cl) = at(&SINCOS_TAB, i);
    let (p, pe) = two_prod(ch, h);
    // |sh| >= sin(1/64) > 1/128 >= |p| unless sh is 0.
    let (s, se) = fast_two_sum(sh, p);
    let sin = fast_two_sum(s, (se + pe) + (((sl + cl * h) + sh * dc) + ch * ds));
    if y.0 < 0.0 { neg(sin) } else { sin }
}

/// `cos y` as [`fast_sin`] gives `sin y`:
/// `cos(a + h) = cos a - sin a h + cos a dc - sin a ds`, with `sin a h` exact. The proof has a
/// relative error of `2^-62.2`. By hand it is at most `2^-63`: the small terms are below `2^-14.5 |cos y|` (`cos y >= 0.7`), their six roundings
/// `2^-64.9`, `dc` `2^-65.4`, the rest below `2^-68`.
#[inline]
pub(super) fn fast_cos(y: (f64, f64)) -> (f64, f64) {
    let (i, h, ds, dc) = fast_parts(y);
    let (sh, sl, ch, cl) = at(&SINCOS_TAB, i);
    let (p, pe) = two_prod(sh, h);
    // ch >= cos(0.8) > |p|.
    let (c, ce) = fast_two_sum(ch, -p);
    fast_two_sum(c, (ce - pe) + (((cl - sl * h) + ch * dc) - sh * ds))
}

/// `(sin x, cos x)`, like [`sin_rare`].
#[cold]
#[inline(never)]
pub(super) fn sin_cos_rare(x: f64) -> (f64, f64) {
    let (sin, cos) = sin_cos_if(x);
    (
        match sin {
            Some(v) => v,
            None => accurate::sin_quadrant(x, 0),
        },
        match cos {
            Some(v) => v,
            None => accurate::sin_quadrant(x, 1),
        },
    )
}

/// `(sin x, cos x)`, each like [`sin_if`].
#[inline]
fn sin_cos_if(x: f64) -> (Option<f64>, Option<f64>) {
    if !x.is_finite() {
        return (Some(f64::NAN), Some(f64::NAN));
    }
    if x.abs() < TINY {
        return (Some(x), Some(1.0));
    }
    let (n, y) = reduce(x);
    // Evaluate both kernels together so they share the table lookup and
    // short series. Each result still has its own rounding test and fallback.
    let (s, c) = (fast_sin(y), fast_cos(y));
    let (a, b) = if n & 1 == 0 { (s, c) } else { (c, s) };
    (round_quadrant(n, y, a), round_quadrant((n + 1) & 3, y, b))
}

/// `tan(x)`, for the same arguments as [`sin_rare`].
#[cold]
#[inline(never)]
pub(super) fn tan_rare(x: f64) -> f64 {
    match tan_if(x) {
        Some(v) => v,
        None => accurate::tan(x),
    }
}

/// `s / c` or `-c / s`, for the sine and the cosine of the reduced argument.
#[inline]
fn ratio(n: u64, s: (f64, f64), c: (f64, f64)) -> (f64, f64) {
    if n & 1 == 0 {
        dd::div(s, c)
    } else {
        neg(dd::div(c, s))
    }
}

/// `tan(x)`, like [`sin_if`]: `sin y / cos y` or `-cos y / sin y` by the fast kernel when its test
/// passes ([`FAST_TEST`]: the fast pair's `2^-61.3` and `2^-62.2`, the division's `2^-104` and the
/// reduction's error are below the `2^-60.09` that the proof takes, a margin of 1.05), else by
/// [`precise`].
#[inline]
fn tan_if(x: f64) -> Option<f64> {
    if !x.is_finite() {
        return Some(f64::NAN);
    }
    if x.abs() < TINY {
        return Some(x);
    }
    let (n, y) = reduce(x);
    let (hi, lo) = ratio(n, fast_sin(y), fast_cos(y));
    if dd::rounds_to_hi(hi, lo, FAST_TEST) {
        return Some(hi);
    }
    tan_slow(n, y)
}

/// `2^-80.5` and `2^-125`.
const TAN_REL: f64 = 5.849050204022881e-25;
const TAN_ABS: f64 = 2.350988701644575e-38;

/// [`tan_if`] by [`precise`]: the sine within `2^-82.4` and the cosine within `2^-83.5`, the
/// quotient within `2^-81.6`; the reduction's error moves `tan` by at most `2.25` times its
/// relative error in `y`, which `2^-127` absolute makes at most `2.25 2^-127 (1 + tan^2)`
/// absolute (`|tan y|/|y| <= 1 + tan^2 y` and `|cot y|/|y| <= 1 + cot^2 y`). The radius has twice
/// the first, and 1.7 times the second, which is what the proof needs. `|tan x|` lies in
/// `[2^-61, 2^61]`, so the result is normal.
#[inline]
fn tan_slow(n: u64, y: (f64, f64)) -> Option<f64> {
    let (s, c) = precise(y);
    let (h, l) = ratio(n, s, c);
    dd::round_ball(h, l, TAN_REL * h.abs() + TAN_ABS * (h * h + 1.0))
}

#[cfg(test)]
mod tests {
    use super::super::fast_check::{Stats, count, hard_cases, log_uniform, ulps, uniform};
    use super::*;
    use scx_base::hash::Rng;

    /// `cos_rare`, `sin_rare`, `sin_cos_rare` and `tan_rare` against their slow paths alone, bit
    /// for bit.
    fn check(x: f64, st: &mut Stats) {
        let (s, c) = sin_cos_rare(x);
        for (quarters, got, paired) in [(1, cos_rare(x), c), (0, sin_rare(x), s)] {
            let want = if !x.is_finite() {
                f64::NAN
            } else if x.abs() < TINY {
                if quarters == 1 { 1.0 } else { x }
            } else {
                let (n, y) = reduce(x);
                match slow((n + quarters) & 3, y) {
                    Some(v) => v,
                    None => accurate::sin_quadrant(x, quarters as u32),
                }
            };
            assert_eq!(
                paired.to_bits(),
                want.to_bits(),
                "sin_cos({x:e}), shift {quarters}"
            );
            assert_eq!(
                got.to_bits(),
                want.to_bits(),
                "sin(x + {quarters} pi/2), x = {x:e}"
            );
        }
        let want = if !x.is_finite() {
            f64::NAN
        } else if x.abs() < TINY {
            x
        } else {
            let (n, y) = reduce(x);
            match tan_slow(n, y) {
                Some(v) => v,
                None => accurate::tan(x),
            }
        };
        assert_eq!(tan_rare(x).to_bits(), want.to_bits(), "tan({x:e})");
        if x.is_finite() && x.abs() >= TINY {
            let (n, y) = reduce(x);
            let (ks, kc) = precise(y);
            let ((fh, fl), dd) = if n & 1 == 0 {
                (fast_cos(y), kc)
            } else {
                (fast_sin(y), ks)
            };
            st.add((fh, fl), dd::rounds_to_hi(fh, fl, FAST_TEST), dd);
        }
    }

    fn run(n: u64) {
        let mut st = Stats::default();
        let mut r = Rng::new(0x2195_C051);
        let pio2 = PIO2.0;
        for i in 0..n {
            let x = match i % 4 {
                // the cubic's arguments, and every scale Cody-Waite covers
                0 => uniform(&mut r, -4.0, 4.0),
                1 => log_uniform(&mut r, -27.0, 20.0),
                // near a multiple of pi/2, where y loses its leading bits
                2 => {
                    let k = log_uniform(&mut r, 0.0, 20.0).round();
                    ulps(k * pio2, (r.next_u64() % 17) as i64 - 8)
                }
                // Payne-Hanek's range
                _ => log_uniform(&mut r, 20.0, 1024.0),
            };
            check(x, &mut st);
        }
        for x in hard_cases("cos") {
            check(x, &mut st);
        }
        st.report("cos");
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    /// The long run (release): `FMATH_FAST_N` inputs and the hard cases.
    #[test]
    #[ignore = "long: run in release with FMATH_FAST_N and FMATH_HARD_DIR"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
    }
}
