// Written for solidcorex. Apache-2.0.
//! Binary floating point with up to 512 bits of significand, for the accurate phase of
//! Ziv's strategy: what every `fmath` function falls back to when the rounding test of
//! its double-double result fails (`docs/research/70-fmath-correct-rounding.md`).
//!
//! A [`Big`] is `±0.m 2^exp` with `m` a significand of `p` 64-bit limbs, most significant
//! first, its top bit set (`m` in `[1/2, 1)`), or zero. Every operation truncates its
//! exact result toward zero to `p` limbs, so its relative error is below `2^(1 - 64p)`,
//! and is exact when the exact result fits (sums and products of a few doubles, which the
//! exact fallbacks of `hypot`, `cbrt` and `powf` rely on). One exception: a sum drops what the
//! smaller operand has below `2^-1088` of the larger one, so a difference can be that much
//! above the exact one. [`Big::to_f64`] rounds
//! correctly (to nearest, ties to even, subnormals and overflow included), and
//! [`round_ball`] rounds only when every value within a stated error does so the same way.
//!
//! Integer arithmetic only, but for the start of [`Big::recip`] and [`Big::sqrt`], so the bits
//! do not depend on the platform; the exponent is an `i64`, so nothing overflows or underflows
//! on the way (`sinh 710` squares `e^710`).
//!
//! This file has a proof, up to [`round_ball_abs`] (research note 70, section 4.0, says where).

use core::cmp::Ordering;

/// The most limbs a [`Big`] carries.
pub(super) const LIMBS: usize = 8;

/// The limbs of a product.
const WIDE: usize = 2 * LIMBS;

/// The working buffer of a sum: one limb of carry, the larger operand, and room for the
/// smaller one shifted by up to `64 (BUF - 1 - LIMBS)` bits before its tail is dropped.
const BUF: usize = 2 * LIMBS + 2;

/// The precisions of the accurate phase: 128 bits, which decides all but the inputs within
/// about `2^-80` of a midpoint, then 512, which decides every input known.
pub(super) const LADDER: [usize; 2] = [2, 8];

/// `±0.m 2^exp` (see the module notes).
#[derive(Clone, Copy, Debug)]
pub(super) struct Big {
    neg: bool,
    /// The value lies in `[2^(exp - 1), 2^exp)` in magnitude.
    exp: i64,
    /// The significand, most significant limb first; the limbs from `p` on are zero.
    m: [u64; LIMBS],
    /// Limbs in use, `1..=LIMBS`.
    p: usize,
}

/// Limb `i` of `s`, zero past its end.
#[inline]
fn limb(s: &[u64], i: usize) -> u64 {
    s.get(i).copied().unwrap_or(0)
}

/// Limb `i` of `s` becomes `w`. Past the end of `s` nothing changes.
#[inline]
fn put(s: &mut [u64], i: usize, w: u64) {
    if let Some(x) = s.get_mut(i) {
        *x = w;
    }
}

#[inline]
fn low_word(wide: u128) -> u64 {
    (wide % 0x1_0000_0000_0000_0000) as u64
}

/// The low and the high word of `a b + c + d`.
#[inline]
fn mul_add(a: u64, b: u64, c: u64, d: u64) -> (u64, u64) {
    let wide = u128::from(a) * u128::from(b) + u128::from(c) + u128::from(d);
    (low_word(wide), (wide >> 64) as u64)
}

/// Adds `a` times the first `p` limbs of `row` to `r`, with their last limb at limb `i + p`.
/// Limb `i` of `r` takes the carry.
#[inline]
fn add_row(r: &mut [u64; WIDE], row: &[u64; LIMBS], a: u64, i: usize, p: usize) {
    let mut carry = 0;
    let mut j = p;
    while j > 0 {
        let (low, high) = mul_add(a, limb(row, j - 1), limb(r, i + j), carry);
        put(r, i + j, low);
        carry = high;
        j -= 1;
    }
    put(r, i, carry);
}

/// `x / k` and `x % k`, for `x` below `2^32 k`, where `inverse` is `(2^64 - 1) / k`.
#[inline]
fn quotient_and_rest(x: u64, k: u64, inverse: u64) -> (u64, u64) {
    // The high word of `x inverse`, from halves: wasm32 makes a call for a product of 128
    // bits. It is the quotient or one less.
    let (a, b) = (x >> 32, x % 0x1_0000_0000);
    let (c, d) = (inverse >> 32, inverse % 0x1_0000_0000);
    let guess = (a * inverse + b * c + ((b * d) >> 32)) >> 32;
    let rest = x - guess * k;
    if rest < k {
        (guess, rest)
    } else {
        (guess + 1, rest - k)
    }
}

/// `2^64 rem + w` divided by `k`, and what is left, for `rem < k`, where `inverse` is
/// `(2^64 - 1) / k`. A `k` below `2^32`, as the series have, needs no division here: the two
/// halves of the quotient come from products, in turn.
#[inline]
fn divide(rem: u64, w: u64, k: u64, inverse: u64) -> (u64, u64) {
    if k < 0x1_0000_0000 {
        let (high, rest) = quotient_and_rest((rem << 32) + (w >> 32), k, inverse);
        let (low, rest) = quotient_and_rest((rest << 32) + w % 0x1_0000_0000, k, inverse);
        ((high << 32) + low, rest)
    } else {
        let wide = (u128::from(rem) << 64) + u128::from(w);
        let times = wide / u128::from(k);
        (times as u64, (wide - times * u128::from(k)) as u64)
    }
}

/// The first `p` limbs of `m` after one limb of carry, moved right by `d` bits. What goes past
/// the buffer's end is dropped.
#[inline]
fn shifted(m: &[u64; LIMBS], p: usize, d: u64) -> [u64; BUF] {
    let (q, r) = ((d / 64) as usize, d % 64);
    let mut y = [0u64; BUF];
    let mut low = 0;
    let mut j = 0;
    while j <= p && q + j + 1 < BUF {
        let w = limb(m, j);
        put(&mut y, q + j + 1, low + (w >> r));
        low = (w << 1) << (63 - r);
        j += 1;
    }
    y
}

/// `x + y`, where the sum fits.
#[inline]
fn add_to(x: &mut [u64; BUF], y: &[u64; BUF]) {
    let mut carry = 0;
    let mut i = BUF;
    while i > 0 {
        i -= 1;
        let wide = u128::from(limb(x, i)) + u128::from(limb(y, i)) + carry;
        put(x, i, low_word(wide));
        carry = wide >> 64;
    }
}

/// `x - y`, where `x` is not less than `y`.
#[inline]
fn take_from(x: &mut [u64; BUF], y: &[u64; BUF]) {
    let mut kept = 1;
    let mut i = BUF;
    while i > 0 {
        i -= 1;
        // One less than 2^64, and one more unless the limb after this one had to borrow.
        let wide = 0xffff_ffff_ffff_ffff + kept + u128::from(limb(x, i)) - u128::from(limb(y, i));
        put(x, i, low_word(wide));
        kept = wide >> 64;
    }
}

/// Whether `a` is less than `b`, as fractions.
#[inline]
fn is_less(a: &[u64; LIMBS], b: &[u64; LIMBS]) -> bool {
    let mut i = 0;
    while i < LIMBS {
        let (x, y) = (limb(a, i), limb(b, i));
        if x != y {
            return x < y;
        }
        i += 1;
    }
    false
}

/// Whether every limb after the first is zero.
#[inline]
fn ends(m: &[u64; LIMBS]) -> bool {
    let mut i = 1;
    while i < LIMBS {
        if limb(m, i) != 0 {
            return false;
        }
        i += 1;
    }
    true
}

impl Big {
    /// Zero at precision `p`.
    pub(super) fn zero(p: usize) -> Self {
        Self {
            neg: false,
            exp: 0,
            m: [0; LIMBS],
            p: if p == 0 { 1 } else { p.min(LIMBS) },
        }
    }

    /// `±0.buf 2^exp` for limbs `buf` (most significant first, any length, leading zeros
    /// allowed), truncated to `p` limbs.
    pub(super) fn from_parts(neg: bool, exp: i64, buf: &[u64], p: usize) -> Self {
        let zero = Self::zero(p);
        let mut z = 0;
        while z < buf.len() && limb(buf, z) == 0 {
            z += 1;
        }
        if z == buf.len() {
            return zero;
        }
        let p = zero.p;
        let lz = limb(buf, z).leading_zeros();
        let mut m = [0; LIMBS];
        let mut high = limb(buf, z) << lz;
        let mut i = 0;
        // Always all limbs: the compiler then makes no loop, and keeps the limbs in registers.
        while i < LIMBS {
            let next = limb(buf, z + i + 1);
            let w = high + ((next >> 1) >> (63 - lz));
            put(&mut m, i, if i < p { w } else { 0 });
            high = next << lz;
            i += 1;
        }
        let exp = exp - 64 * z as i64 - i64::from(lz);
        Self { neg, exp, m, p }
    }

    /// `x` exactly, for a finite `x`.
    pub(super) fn from_f64(x: f64, p: usize) -> Self {
        let b = x.to_bits();
        let field = (b >> 52) % 0x800;
        let frac = b % 0x10_0000_0000_0000;
        // |x| = mant 2^(e - 64) with mant an integer below 2^53.
        let (mant, e) = if field == 0 {
            (frac, -1010)
        } else {
            (frac + 0x10_0000_0000_0000, field as i64 - 1011)
        };
        Self::from_parts(b >> 63 == 1, e, &[mant], p)
    }

    /// `k`.
    pub(super) fn from_u64(k: u64, p: usize) -> Self {
        Self::from_parts(false, 64, &[k], p)
    }

    /// `k`.
    pub(super) fn from_i64(k: i64, p: usize) -> Self {
        Self::from_u64(k.unsigned_abs(), p).with_sign(k < 0)
    }

    /// A constant from the tables (`0.m 2^e` to 640 bits), truncated to `p` limbs.
    pub(super) fn constant(c: &(i64, [u64; 10]), p: usize) -> Self {
        Self::from_parts(false, c.0, &c.1, p)
    }

    /// Whether the value is zero.
    pub(super) fn is_zero(&self) -> bool {
        limb(&self.m, 0) == 0
    }

    /// Whether the value is below zero.
    pub(super) fn is_neg(&self) -> bool {
        self.neg && !self.is_zero()
    }

    /// The value lies in `[2^(e - 1), 2^e)` in magnitude, for `e` this (zero: 0).
    pub(super) fn exponent(&self) -> i64 {
        self.exp
    }

    /// `-self`.
    #[must_use]
    pub(super) fn neg(self) -> Self {
        self.with_sign(!self.neg)
    }

    /// `|self|`, negated when `neg`.
    #[must_use]
    pub(super) fn with_sign(self, neg: bool) -> Self {
        let mut x = self;
        x.neg = neg;
        x
    }

    /// `self 2^k`, exactly.
    #[must_use]
    pub(super) fn mul_pow2(self, k: i64) -> Self {
        let mut x = self;
        if !x.is_zero() {
            x.exp += k;
        }
        x
    }

    /// Whether `|self| < |o|`.
    fn is_smaller(&self, o: &Self) -> bool {
        if self.is_zero() || o.is_zero() {
            return self.is_zero() && !o.is_zero();
        }
        if self.exp != o.exp {
            return self.exp < o.exp;
        }
        is_less(&self.m, &o.m)
    }

    /// `|self|` against `|o|`.
    pub(super) fn cmp_mag(&self, o: &Self) -> Ordering {
        if self.is_smaller(o) {
            Ordering::Less
        } else if o.is_smaller(self) {
            Ordering::Greater
        } else {
            Ordering::Equal
        }
    }

    /// `self + o`.
    #[must_use]
    pub(super) fn add(self, o: Self) -> Self {
        if o.is_zero() {
            return self;
        }
        if self.is_zero() {
            return o;
        }
        let (a, b) = if self.is_smaller(&o) {
            (&o, &self)
        } else {
            (&self, &o)
        };
        let d = a.exp - b.exp;
        if d >= 64 * (BUF as i64 - 1) {
            // b is below the buffer's last bit: below 2^-1087 of a.
            return *a;
        }
        // 0.x 2^(a.exp + 64) and 0.y 2^(a.exp + 64): one limb of carry, then a's limbs, and
        // b's moved right by d.
        let mut x = shifted(&a.m, a.p, 0);
        let y = shifted(&b.m, b.p, d as u64);
        if a.neg == b.neg {
            add_to(&mut x, &y);
        } else {
            take_from(&mut x, &y);
        }
        Self::from_parts(a.neg, a.exp + 64, &x, a.p)
    }

    /// `self - o`.
    #[must_use]
    pub(super) fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }

    /// `self o`.
    // Not inline: a copy in each caller makes `erfc` and `ln_gamma` slower.
    #[must_use]
    #[inline(never)]
    pub(super) fn mul(self, o: Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero(self.p);
        }
        // Schoolbook product of the two significands, 2p limbs.
        let mut r = [0u64; WIDE];
        let p = self.p.min(LIMBS);
        let mut i = p;
        while i > 0 {
            i -= 1;
            add_row(&mut r, &o.m, limb(&self.m, i), i, p);
        }
        Self::from_parts(self.neg != o.neg, self.exp + o.exp, &r, self.p)
    }

    /// `self k`.
    #[must_use]
    pub(super) fn mul_small(self, k: u64) -> Self {
        let mut out = [0u64; LIMBS + 1];
        // `add_row` for a row of zeros.
        let p = self.p.min(LIMBS);
        let mut carry = 0;
        let mut i = p;
        while i > 0 {
            let (low, high) = mul_add(k, limb(&self.m, i - 1), 0, carry);
            put(&mut out, i, low);
            carry = high;
            i -= 1;
        }
        put(&mut out, 0, carry);
        Self::from_parts(self.neg, self.exp + 64, &out, self.p)
    }

    /// `self / k`, for `k >= 1`.
    #[must_use]
    pub(super) fn div_small(self, k: u64) -> Self {
        let k = k.max(1);
        let inverse = 0xffff_ffff_ffff_ffff / k;
        let mut out = [0u64; LIMBS + 2];
        let mut rem = 0;
        let mut i = 0;
        while i < self.p + 2 {
            let (times, rest) = divide(rem, limb(&self.m, i), k, inverse);
            put(&mut out, i, times);
            rem = rest;
            i += 1;
        }
        Self::from_parts(self.neg, self.exp, &out, self.p)
    }

    /// The first 53 bits of the significand, a double in `[1/2, 1)`, for a starting guess. The
    /// value must not be zero.
    fn lead(&self) -> f64 {
        f64::from_bits(1021 * 0x10_0000_0000_0000 + (limb(&self.m, 0) >> 11))
    }

    /// `1 / self`, for a nonzero value: Newton's iteration `y + y (1 - self y)` from a
    /// double, each step doubling the correct bits (53, 106, 212, 424, 848), to `2^(4-64p)`.
    #[must_use]
    pub(super) fn recip(self) -> Self {
        let p = self.p;
        let one = Self::from_u64(1, p);
        let start = Self::from_f64(1.0 / self.lead(), p).with_sign(self.neg);
        let mut y = start.mul_pow2(-self.exp);
        let mut good = 52;
        while good < 64 * p + 4 {
            y = y.add(y.mul(one.sub(self.mul(y))));
            good *= 2;
        }
        y
    }

    /// `self / o`, for a nonzero `o`.
    #[must_use]
    pub(super) fn div(self, o: Self) -> Self {
        self.mul(o.recip())
    }

    /// `sqrt(self)`, for a positive value: Newton's iteration for the inverse root,
    /// `y + y (1 - self y^2) / 2`, then `self y`.
    #[must_use]
    pub(super) fn sqrt(self) -> Self {
        let p = self.p;
        if self.is_zero() {
            return self;
        }
        let f = self.lead();
        let e = self.exp;
        // self = g 2^h with h even.
        let (g, h) = if e % 2 == 0 { (f, e) } else { (2.0 * f, e - 1) };
        let one = Self::from_u64(1, p);
        let mut y = Self::from_f64(1.0 / g.sqrt(), p).mul_pow2(-h / 2);
        let mut good = 50;
        while good < 64 * p + 4 {
            let r = one.sub(self.mul(y).mul(y));
            y = y.add(y.mul(r).mul_pow2(-1));
            good *= 2;
        }
        self.mul(y)
    }

    /// The double nearest the value (ties to even), with subnormals and overflow to
    /// infinity as IEEE 754 rounds them.
    pub(super) fn to_f64(self) -> f64 {
        let size = f64::from_bits(self.size_bits());
        if self.neg { -size } else { size }
    }

    /// The bits of the double nearest `|self|`.
    fn size_bits(&self) -> u64 {
        if self.is_zero() || self.exp < -1074 {
            // Below 2^-1075: rounds to zero.
            return 0;
        }
        if self.exp > 1024 {
            return 0x7ff0_0000_0000_0000;
        }
        // Bits kept: 53 for a normal result, down to the weight 2^-1074 for a subnormal.
        let q = (self.exp + 1074).min(53) as u64;
        let twos = (self.exp + 1021).max(0) as u64;
        let first = limb(&self.m, 0);
        let halves = first >> (63 - q);
        let kept = halves / 2;
        let below = first % (1 << (63 - q));
        let up = halves % 2 == 1 && (kept % 2 == 1 || below != 0 || !ends(&self.m));
        // A carry out of the significand goes into the exponent, and past the top it gives
        // the bits of infinity.
        twos * 0x10_0000_0000_0000 + if up { kept + 1 } else { kept }
    }
}

/// The rounded value of `v`, if every real within `2^(c - 1 - 64p) |v|` of it rounds to
/// the same double (`c >= 2`); `None` when some do not, and a more precise `v` is needed.
///
/// The ends `v ∓ 2^(c - 64p) |v|` are summed with truncation, which moves each by below
/// one unit of `2^(1 - 64p) |v|`, so the interval they bound holds every real within
/// `2^(c - 1 - 64p) |v|` of `v`; rounding is monotone, so when both ends round to the same
/// double so does all of it.
pub(super) fn round_ball(v: &Big, c: i64) -> Option<f64> {
    if v.is_zero() {
        return Some(v.to_f64());
    }
    let r = v.with_sign(false).mul_pow2(c - 64 * v.p as i64);
    let lo = v.sub(r).to_f64();
    let hi = v.add(r).to_f64();
    (lo.to_bits() == hi.to_bits()).then_some(lo)
}

/// [`round_ball`] for a value whose error is stated against `max(|v|, 1)`: a sum whose terms
/// may cancel. The rounded value of `v`, if every real within `2^(c - 1 - 64p) max(|v|, 1)`
/// of it rounds to the same double (`c >= 2`).
///
/// The ends are summed with truncation as there, which moves each by below `2^(1 - 64p)`
/// of the larger of `|v|` and the radius, so by less than half the radius.
fn round_ball_abs(v: &Big, c: i64) -> Option<f64> {
    let size = if v.exponent() > 0 {
        v.with_sign(false)
    } else {
        Big::from_u64(1, v.p)
    };
    let r = size.mul_pow2(c - 64 * v.p as i64);
    let lo = v.sub(r).to_f64();
    let hi = v.add(r).to_f64();
    (lo.to_bits() == hi.to_bits()).then_some(lo)
}

/// Ziv's accurate phase: `f(p)` at each precision of [`LADDER`] until [`round_ball`]
/// decides it with error constant `c`, else the last one rounded (see the research note:
/// no input known needs it).
pub(super) fn ziv(c: i64, f: impl Fn(usize) -> Big) -> f64 {
    ziv_on(&LADDER, c, f)
}

/// [`ziv`] on the precisions `ladder` (ascending, the last [`LADDER`]'s).
pub(super) fn ziv_on(ladder: &[usize], c: i64, f: impl Fn(usize) -> Big) -> f64 {
    climb(ladder, |v| round_ball(v, c), f)
}

/// [`ziv_on`] for a value whose error is stated against `max(|v|, 1)` ([`round_ball_abs`]).
pub(super) fn ziv_abs(ladder: &[usize], c: i64, f: impl Fn(usize) -> Big) -> f64 {
    climb(ladder, |v| round_ball_abs(v, c), f)
}

/// `f(p)` at each precision of `ladder` until `test` decides it, else [`undecided`]: at most
/// one evaluation a precision.
fn climb(ladder: &[usize], test: impl Fn(&Big) -> Option<f64>, f: impl Fn(usize) -> Big) -> f64 {
    let mut last = Big::zero(1);
    for &p in ladder {
        last = f(p);
        if let Some(r) = test(&last) {
            return r;
        }
    }
    undecided(last)
}

/// The result where no precision decided: the most precise value, rounded. The true value and
/// `last` then lie within the last radius of a halfway point, so this is one of the two doubles
/// next to it, at worst the neighbour of the correct one, and the same one on every platform.
/// That needs a radius far below the spacing of the doubles there. It is at most `2^-440` of the
/// value for [`round_ball`], and `2^-464` of `max(|v|, 1)` for `ln_gamma`, whose results are
/// zero or above `2^-54` in size (shown at `accurate::ln_gamma`), so spaced by `2^-106` or more.
///
/// For most functions a theorem or an exact check keeps every input from here. For `erfc` and
/// `ln_gamma` only a search for the nearest cases does (research note 70, section 5).
#[cold]
fn undecided(last: Big) -> f64 {
    last.to_f64()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn b(x: f64) -> Big {
        Big::from_f64(x, 3)
    }

    #[test]
    fn exact_round_trip_and_ops() {
        for x in [
            1.0,
            -1.5,
            f64::MAX,
            f64::MIN_POSITIVE,
            f64::from_bits(1),
            f64::from_bits(0x000f_ffff_ffff_ffff),
            3.0e-310,
            0.1,
            -7.25e200,
        ] {
            assert_eq!(b(x).to_f64().to_bits(), x.to_bits(), "{x:e}");
        }
        assert_eq!(b(0.1).add(b(0.2)).to_f64(), 0.1 + 0.2);
        assert_eq!(b(0.1).mul(b(0.2)).to_f64(), 0.1 * 0.2);
        assert!(b(1.0).sub(b(1.0)).is_zero());
        assert_eq!(b(3.0).sub(b(5.0)).to_f64(), -2.0);
        assert_eq!(b(1.0).div(b(3.0)).to_f64(), 1.0 / 3.0);
        assert_eq!(b(2.0).sqrt().to_f64(), 2.0f64.sqrt());
        assert_eq!(b(7.0).div_small(3).to_f64(), 7.0 / 3.0);
        assert_eq!(b(7.0).mul_small(3).to_f64(), 21.0);
        assert_eq!(b(1e300).mul(b(1e300)).to_f64(), f64::INFINITY);
        assert_eq!(b(1e-300).mul(b(1e-300)).to_f64(), 0.0);
        // Exact: (2^53 + 1)^2 needs 107 bits.
        let t = 9_007_199_254_740_993u64;
        let sq = Big::from_u64(t, 3).mul(Big::from_u64(t, 3));
        let back = sq.sub(Big::from_u64(t, 3).mul_small(t));
        assert!(back.is_zero());
    }

    #[test]
    fn rounding_ties_and_subnormals() {
        // 1 + 2^-53 is a tie: to even (1); a hair more rounds up.
        let one = b(1.0);
        let tie = one.add(b(1.0).mul_pow2(-53));
        assert_eq!(tie.to_f64(), 1.0);
        let up = tie.add(b(1.0).mul_pow2(-150));
        assert_eq!(up.to_f64(), 1.0 + f64::EPSILON);
        // 1.5 2^-1074 ties to 2^-1073; 2^-1075 ties to 0; a hair more is 2^-1074.
        assert_eq!(b(1.5).mul_pow2(-1074).to_f64(), f64::from_bits(2));
        assert_eq!(b(1.0).mul_pow2(-1075).to_f64(), 0.0);
        assert_eq!(
            b(1.0).mul_pow2(-1075).add(b(1.0).mul_pow2(-1200)).to_f64(),
            f64::from_bits(1)
        );
        // MAX + half an ulp ties to even: infinity.
        let half_ulp = b(1.0).mul_pow2(970);
        assert_eq!(b(f64::MAX).add(half_ulp).to_f64(), f64::INFINITY);
        assert_eq!(b(f64::MAX).add(half_ulp).sub(b(1.0)).to_f64(), f64::MAX);
        assert_eq!(round_ball(&tie, 8), None);
        assert_eq!(round_ball(&up, 8), Some(1.0 + f64::EPSILON));
        // An error of 2^(c - 1 - 64p) absolute decides 1, and no value as small as itself.
        assert_eq!(round_ball_abs(&up, 8), Some(1.0 + f64::EPSILON));
        assert_eq!(round_ball_abs(&up.mul_pow2(-140), 8), None);
        assert!(round_ball(&up.mul_pow2(-140), 8).is_some());
        assert_eq!(round_ball_abs(&Big::zero(3), 8), None);
    }

    /// A value no precision decides (a halfway point) ends after one evaluation at each, as
    /// one of the two doubles beside it.
    #[test]
    fn an_undecided_value_ends_beside_its_halfway_point() {
        use core::sync::atomic::Ordering::Relaxed;
        let half_ulp = f64::EPSILON / 2.0;
        let calls = core::sync::atomic::AtomicUsize::new(0);
        for run in [ziv_on, ziv_abs] {
            calls.store(0, Relaxed);
            let r = run(&LADDER, 8, |p| {
                calls.fetch_add(1, Relaxed);
                Big::from_u64(1, p).add(Big::from_f64(half_ulp, p))
            });
            assert_eq!(calls.load(Relaxed), LADDER.len());
            assert!(r == 1.0 || r == 1.0f64.next_up(), "{r:e}");
        }
    }
}
