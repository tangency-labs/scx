// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide/exact_rat.rs`
// (pin 22ba5d37ce, new at #4547), which has no upstream.
// Changes: the type is public here as [`Rational`] (the pin's `ExactRat`); each operation
// returns a typed [`Refusal`] where the pin returns `None` (the 16,384-bit cap, a zero
// divisor, a value that is not finite, a power of two past `i32`), never panics. The
// pin's `to_f64_upper_mag` is not moved (its boundary-curve user is not ported yet).
// An integer of up to 128 bits is held in place, a longer one in `u64` limbs (the pin's are all
// vectors of `u32` limbs), an exact quotient is found from its lowest limb up, and the bound is
// read off a value's own bits (the pin's left shift counts one spare limb).
// Written here: `Refusal`, the names `try_*` (typed) and `checked_*` (the pin's `Option`) of
// the operations (the pin's `mul`, `div`, `add`, `sub`, `cmp_val`), and the tests beyond the
// pin's two.
//! [`Rational`]: exact rational numbers `(-1)^neg * (num / den) * 2^exp2` with a bounded
//! size, for exact algebraic certificates where expansions cannot go (a quotient).
//!
//! Every finite double converts without loss, extreme exponents included (`2^600` and
//! `2^-600` stay one limb, the power of two held apart in `exp2`). The numerator and
//! denominator are held odd and coprime, so two equal values are equal structurally. Any
//! intermediate past [`MAX_BITS`] refuses with [`Refusal::TooLarge`]: the run time is
//! bounded and a result is never wrong, only absent.

use core::cmp::Ordering;

/// The bound on a numerator's or a denominator's size, in bits (the pin's `512` limbs of `32`).
pub const MAX_BITS: usize = MAX_LIMBS * 64;

/// Maximum `u64` limbs per `BigUint` (`256 * 64 = 16,384` bits).
const MAX_LIMBS: usize = 256;

/// Why a [`Rational`] operation gave no value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    /// An intermediate passed [`MAX_BITS`], or the power of two passed `i32`.
    TooLarge,
    /// A quotient by zero.
    DivideByZero,
    /// A double that is NaN or infinite.
    NotFinite,
}

impl core::fmt::Display for Refusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::TooLarge => "exact rational past its size bound",
            Self::DivideByZero => "exact rational divided by zero",
            Self::NotFinite => "a double that is not finite has no exact rational",
        })
    }
}

impl std::error::Error for Refusal {}

/// Fallible preallocation: a capacity that cannot be had refuses, never aborts.
fn try_vec<T>(capacity: usize) -> Option<Vec<T>> {
    let mut out = Vec::new();
    out.try_reserve_exact(capacity).ok()?;
    Some(out)
}

/// Unsigned integer of at most [`MAX_BITS`] bits, held in one way only (so two equal values are
/// equal structurally): up to 128 bits in place, past that in little-endian base-`2^64` limbs,
/// at least three, the last one not zero.
///
/// perf: a double's 53 bits and the product of two are in place, with no allocation; the pin
/// holds every value in a vector of `u32` limbs.
#[derive(Clone, Debug, PartialEq, Eq)]
enum BigUint {
    Small(u128),
    Big(Vec<u64>),
}

/// The two limbs of a value held in place.
const fn split(v: u128) -> [u64; 2] {
    [v as u64, (v >> 64) as u64]
}

/// `a + b + carry` and the carry out.
const fn carrying_add(a: u64, b: u64, carry: bool) -> (u64, bool) {
    let (s, c0) = a.overflowing_add(b);
    let (s, c1) = s.overflowing_add(carry as u64);
    (s, c0 | c1)
}

/// `a - b - borrow` and the borrow out.
const fn borrowing_sub(a: u64, b: u64, borrow: bool) -> (u64, bool) {
    let (d, b0) = a.overflowing_sub(b);
    let (d, b1) = d.overflowing_sub(borrow as u64);
    (d, b0 | b1)
}

/// `limbs` without its zero limbs at the end.
fn trimmed(mut limbs: &[u64]) -> &[u64] {
    while let Some((&0, rest)) = limbs.split_last() {
        limbs = rest;
    }
    limbs
}

/// The order of two trimmed limb strings.
fn cmp_limbs(a: &[u64], b: &[u64]) -> Ordering {
    a.len()
        .cmp(&b.len())
        .then_with(|| a.iter().rev().cmp(b.iter().rev()))
}

/// `a -= b` in place for `a >= b`.
fn sub_in_place(a: &mut [u64], b: &[u64]) {
    let mut borrow = false;
    let mut b = b.iter();
    for x in a {
        let y = match b.next() {
            Some(&y) => y,
            None if borrow => 0,
            None => return,
        };
        (*x, borrow) = borrowing_sub(*x, y, borrow);
    }
}

/// `a >>= bits` in place, the zero limbs this leaves at the end taken off.
fn shr_in_place(a: &mut Vec<u64>, bits: usize) {
    let (words, bits) = (bits / 64, bits % 64);
    a.drain(..words.min(a.len()));
    if bits > 0 {
        let mut above = 0;
        for x in a.iter_mut().rev() {
            let low = *x << (64 - bits);
            *x = (*x >> bits) | above;
            above = low;
        }
    }
    a.truncate(trimmed(a).len());
}

/// The zero bits below the lowest set one (of a zero string, all of them).
fn trailing_zeros(limbs: &[u64]) -> usize {
    let mut total = 0;
    for &w in limbs {
        total += w.trailing_zeros() as usize;
        if w != 0 {
            break;
        }
    }
    total
}

impl BigUint {
    const fn zero() -> Self {
        Self::Small(0)
    }

    const fn one() -> Self {
        Self::Small(1)
    }

    const fn is_zero(&self) -> bool {
        matches!(self, Self::Small(0))
    }

    const fn is_one(&self) -> bool {
        matches!(self, Self::Small(1))
    }

    /// The value of `limbs`; `None` past [`MAX_BITS`].
    fn of(mut limbs: Vec<u64>) -> Option<Self> {
        limbs.truncate(trimmed(&limbs).len());
        Some(match *limbs.as_slice() {
            [] => Self::zero(),
            [lo] => Self::Small(u128::from(lo)),
            [lo, hi] => Self::Small(u128::from(lo) | (u128::from(hi) << 64)),
            _ if limbs.len() > MAX_LIMBS => return None,
            _ => Self::Big(limbs),
        })
    }

    /// The limbs, those of a value held in place written to `room`; trimmed.
    fn limbs<'a>(&'a self, room: &'a mut [u64; 2]) -> &'a [u64] {
        match self {
            Self::Small(v) => {
                *room = split(*v);
                trimmed(room)
            }
            Self::Big(limbs) => limbs,
        }
    }

    fn bit_len(&self) -> usize {
        match self {
            Self::Small(v) => (128 - v.leading_zeros()) as usize,
            Self::Big(limbs) => {
                let top = limbs.last().map_or(0, |w| w.leading_zeros() as usize);
                limbs.len() * 64 - top
            }
        }
    }

    /// The zero bits below the lowest set one; 0 for zero.
    fn trailing_zeros(&self) -> usize {
        match self {
            Self::Small(0) => 0,
            Self::Small(v) => v.trailing_zeros() as usize,
            Self::Big(limbs) => trailing_zeros(limbs),
        }
    }

    fn shl_bits(&self, bits: usize) -> Option<Self> {
        if self.is_zero() || bits == 0 {
            return Some(self.clone());
        }
        if let Self::Small(v) = self
            && bits <= v.leading_zeros() as usize
        {
            return Some(Self::Small(v << bits));
        }
        if self.bit_len().checked_add(bits)? > MAX_BITS {
            return None;
        }
        let mut room = [0; 2];
        let limbs = self.limbs(&mut room);
        let (words, bits) = (bits / 64, bits % 64);
        let mut out = try_vec(limbs.len().checked_add(words)?.checked_add(1)?)?;
        out.resize(words, 0);
        if bits == 0 {
            out.extend_from_slice(limbs);
        } else {
            let mut below = 0;
            for &w in limbs {
                out.push((w << bits) | below);
                below = w >> (64 - bits);
            }
            out.push(below);
        }
        Self::of(out)
    }

    fn shr_bits(self, bits: usize) -> Self {
        match self {
            Self::Small(v) => Self::Small(
                u32::try_from(bits)
                    .ok()
                    .and_then(|b| v.checked_shr(b))
                    .unwrap_or(0),
            ),
            Self::Big(mut limbs) => {
                shr_in_place(&mut limbs, bits);
                match *limbs.as_slice() {
                    [] => Self::zero(),
                    [lo] => Self::Small(u128::from(lo)),
                    [lo, hi] => Self::Small(u128::from(lo) | (u128::from(hi) << 64)),
                    _ => Self::Big(limbs),
                }
            }
        }
    }

    fn cmp_val(&self, other: &Self) -> Ordering {
        match (self, other) {
            (Self::Small(a), Self::Small(b)) => a.cmp(b),
            (Self::Small(_), Self::Big(_)) => Ordering::Less,
            (Self::Big(_), Self::Small(_)) => Ordering::Greater,
            (Self::Big(a), Self::Big(b)) => cmp_limbs(a, b),
        }
    }

    fn add(&self, other: &Self) -> Option<Self> {
        if let (Self::Small(a), Self::Small(b)) = (self, other)
            && let Some(sum) = a.checked_add(*b)
        {
            return Some(Self::Small(sum));
        }
        let (mut ra, mut rb) = ([0; 2], [0; 2]);
        let (a, b) = (self.limbs(&mut ra), other.limbs(&mut rb));
        let (a, b) = if a.len() < b.len() { (b, a) } else { (a, b) };
        let mut out = try_vec(a.len().checked_add(1)?)?;
        let mut carry = false;
        for (x, y) in a.iter().zip(b.iter().chain(core::iter::repeat(&0))) {
            let (s, c) = carrying_add(*x, *y, carry);
            out.push(s);
            carry = c;
        }
        out.push(u64::from(carry));
        Self::of(out)
    }

    /// Computes `self - other`; returns `None` if `self < other`.
    fn sub(&self, other: &Self) -> Option<Self> {
        match (self, other) {
            (Self::Small(a), Self::Small(b)) => a.checked_sub(*b).map(Self::Small),
            (Self::Small(_), Self::Big(_)) => None,
            (Self::Big(a), _) => {
                if self.cmp_val(other) == Ordering::Less {
                    return None;
                }
                let mut out = try_vec(a.len())?;
                out.extend_from_slice(a);
                sub_in_place(&mut out, other.limbs(&mut [0; 2]));
                Self::of(out)
            }
        }
    }

    fn mul(&self, other: &Self) -> Option<Self> {
        if let (Self::Small(a), Self::Small(b)) = (self, other)
            && let Some(product) = a.checked_mul(*b)
        {
            return Some(Self::Small(product));
        }
        let (mut ra, mut rb) = ([0; 2], [0; 2]);
        let (a, b) = (self.limbs(&mut ra), other.limbs(&mut rb));
        // The product has one limb fewer than this at the least.
        let len = a.len().checked_add(b.len())?;
        if len > MAX_LIMBS + 1 {
            return None;
        }
        let mut out = try_vec(len)?;
        out.resize(len, 0u64);
        for (i, &x) in a.iter().enumerate() {
            let mut carry = 0u64;
            let row = out.get_mut(i..)?;
            for (slot, &y) in row.iter_mut().zip(b.iter().chain(core::iter::once(&0))) {
                let [lo, hi] =
                    split(u128::from(x) * u128::from(y) + u128::from(*slot) + u128::from(carry));
                *slot = lo;
                carry = hi;
            }
        }
        Self::of(out)
    }

    /// Exact integer division `self / divisor` by an odd `divisor`; `None` if it is even or
    /// does not divide `self`.
    ///
    /// perf: past 128 bits the quotient is found from its lowest limb up by the divisor's
    /// inverse modulo `2^64`, one multiplication a limb pair, where the pin shifts and
    /// subtracts once a bit.
    fn div_exact(&self, divisor: &Self) -> Option<Self> {
        if divisor.is_one() {
            return Some(self.clone());
        }
        if let (Self::Small(a), Self::Small(b)) = (self, divisor) {
            if let (Ok(a), Ok(b)) = (u64::try_from(*a), u64::try_from(*b)) {
                return (a.checked_rem(b)? == 0).then_some(Self::Small(u128::from(a / b)));
            }
            return (a.checked_rem(*b)? == 0).then_some(Self::Small(a / b));
        }
        if self.is_zero() {
            return Some(Self::zero());
        }
        let mut room = [0; 2];
        let d = divisor.limbs(&mut room);
        let &low = d.first()?;
        if low & 1 == 0 {
            return None;
        }
        // Newton's step doubles the good bits: `low` inverts itself modulo 8.
        let mut inverse = low;
        for _ in 0..5 {
            inverse = inverse.wrapping_mul(2u64.wrapping_sub(low.wrapping_mul(inverse)));
        }
        let mut rem_room = [0; 2];
        let mut rem = self.limbs(&mut rem_room).to_vec();
        let count = (rem.len() + 1).checked_sub(d.len())?;
        let mut quotient = try_vec(count)?;
        for i in 0..count {
            let tail = rem.get_mut(i..)?;
            let q = tail.first()?.wrapping_mul(inverse);
            quotient.push(q);
            let (mut carry, mut borrow) = (0u64, false);
            for (slot, &y) in tail.iter_mut().zip(d.iter().chain(core::iter::repeat(&0))) {
                let [lo, hi] = split(u128::from(q) * u128::from(y) + u128::from(carry));
                (*slot, borrow) = borrowing_sub(*slot, lo, borrow);
                carry = hi;
            }
            if carry != 0 || borrow {
                return None;
            }
        }
        if !trimmed(&rem).is_empty() {
            return None;
        }
        Self::of(quotient)
    }

    /// The greatest common divisor of two nonzero odd integers.
    fn gcd_odd(a: &Self, b: &Self) -> Option<Self> {
        if a.is_zero() || b.is_zero() {
            return None;
        }
        if a.is_one() || b.is_one() {
            return Some(Self::one());
        }
        if let (Self::Small(a), Self::Small(b)) = (a, b) {
            return Some(Self::Small(gcd_small(*a, *b)));
        }
        // Stein's steps in place until both are held in 128 bits.
        let (mut ra, mut rb) = ([0; 2], [0; 2]);
        let (mut u, mut v) = (a.limbs(&mut ra).to_vec(), b.limbs(&mut rb).to_vec());
        while u.len() > 2 || v.len() > 2 {
            match cmp_limbs(&u, &v) {
                Ordering::Equal => return Self::of(u),
                Ordering::Less => core::mem::swap(&mut u, &mut v),
                Ordering::Greater => {}
            }
            sub_in_place(&mut u, &v);
            let zeros = trailing_zeros(&u);
            shr_in_place(&mut u, zeros);
        }
        let join = |w: &[u64]| {
            w.iter()
                .rev()
                .fold(0, |v: u128, &limb| (v << 64) | u128::from(limb))
        };
        Some(Self::Small(gcd_small(join(&u), join(&v))))
    }

    /// Approximate conversion to `f64` using the top 64 bits and shift exponent.
    #[allow(clippy::cast_precision_loss)]
    fn to_f64_with_shift(&self) -> (f64, i32) {
        let shift = self.bit_len().saturating_sub(64);
        let top = match self {
            Self::Small(v) => (v >> shift) as u64,
            Self::Big(limbs) => {
                let (words, bits) = (shift / 64, shift % 64);
                let lo = limbs.get(words).copied().unwrap_or(0);
                let hi = limbs.get(words + 1).copied().unwrap_or(0);
                ((u128::from(lo) | (u128::from(hi) << 64)) >> bits) as u64
            }
        };
        (top as f64, shift as i32)
    }
}

/// The greatest common divisor of two nonzero integers (Euclid).
fn gcd_small(mut u: u128, mut v: u128) -> u128 {
    loop {
        if let (Ok(mut u), Ok(mut v)) = (u64::try_from(u), u64::try_from(v)) {
            while v != 0 {
                (u, v) = (v, u % v);
            }
            return u128::from(u);
        }
        if v == 0 {
            return u;
        }
        (u, v) = (v, u % v);
    }
}

/// An exact rational `(-1)^neg * (num / den) * 2^exp2`, held canonical: zero is
/// `neg = false, num = 0, den = 1, exp2 = 0`; any other value has `num` and `den` odd,
/// positive and coprime. Equal values are therefore equal structurally (`==`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rational {
    neg: bool,
    num: BigUint,
    den: BigUint,
    exp2: i32,
}

/// The pin's `None` from a limb-level step, read as the size bound (the steps that are not
/// a size failure are guarded before they are reached).
fn big<T>(x: Option<T>) -> Result<T, Refusal> {
    x.ok_or(Refusal::TooLarge)
}

/// Where the top bit of an integer of `bits` bits lies once it is scaled by `2^exp2`.
fn top_bit(bits: usize, exp2: i32) -> Option<i64> {
    Some(i64::try_from(bits).ok()? + i64::from(exp2))
}

/// The order of `a 2^ea` and `b 2^eb`, neither zero. Only the side with the greater power is
/// shifted, and only if the top bits agree: it is then as long as the other, so within the bound.
fn cmp_scaled((a, ea): (&BigUint, i32), (b, eb): (&BigUint, i32)) -> Option<Ordering> {
    let by = |up: i32, down: i32| usize::try_from(i64::from(up) - i64::from(down)).ok();
    Some(
        match top_bit(a.bit_len(), ea)?.cmp(&top_bit(b.bit_len(), eb)?) {
            Ordering::Equal => match ea.cmp(&eb) {
                Ordering::Equal => a.cmp_val(b),
                Ordering::Greater => a.shl_bits(by(ea, eb)?)?.cmp_val(b),
                Ordering::Less => a.cmp_val(&b.shl_bits(by(eb, ea)?)?),
            },
            ord => ord,
        },
    )
}

impl Rational {
    /// Zero.
    #[must_use]
    pub fn zero() -> Self {
        Self {
            neg: false,
            num: BigUint::zero(),
            den: BigUint::one(),
            exp2: 0,
        }
    }

    /// One.
    #[must_use]
    pub fn one() -> Self {
        Self {
            neg: false,
            num: BigUint::one(),
            den: BigUint::one(),
            exp2: 0,
        }
    }

    /// The integer `v`.
    #[must_use]
    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let tz = v.trailing_zeros();
        let odd = v >> tz;
        Self {
            neg: false,
            num: BigUint::Small(odd),
            den: BigUint::one(),
            exp2: tz as i32,
        }
    }

    /// `x` exactly, subnormals and extreme exponents included; [`Refusal::NotFinite`] for
    /// NaN or an infinity.
    pub fn from_f64(x: f64) -> Result<Self, Refusal> {
        if !x.is_finite() {
            return Err(Refusal::NotFinite);
        }
        let bits = x.to_bits();
        if bits.trailing_zeros() >= 63 {
            return Ok(Self::zero());
        }
        let neg = (bits >> 63) != 0;
        let biased = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & 0x000f_ffff_ffff_ffff;
        let (mut sig, mut exp2) = if biased == 0 {
            (frac, -1074_i32)
        } else {
            ((1u64 << 52) | frac, biased - 1075_i32)
        };
        let tz = sig.trailing_zeros();
        sig >>= tz;
        exp2 += tz as i32;
        Ok(Self {
            neg,
            num: BigUint::Small(u128::from(sig)),
            den: BigUint::one(),
            exp2,
        })
    }

    /// Whether this is zero.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    /// `-1`, `0` or `1`.
    #[must_use]
    pub fn signum(&self) -> i8 {
        if self.is_zero() {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }

    /// `-self`.
    #[must_use]
    pub fn negated(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                num: self.num.clone(),
                den: self.den.clone(),
                exp2: self.exp2,
            }
        }
    }

    /// `|self|`.
    #[must_use]
    pub fn abs(&self) -> Self {
        if self.neg {
            self.negated()
        } else {
            self.clone()
        }
    }

    fn canonicalize(neg: bool, mut num: BigUint, mut den: BigUint, mut exp2: i32) -> Option<Self> {
        if den.is_zero() {
            return None;
        }
        if num.is_zero() {
            return Some(Self::zero());
        }
        let tz_n = num.trailing_zeros();
        if tz_n > 0 {
            num = num.shr_bits(tz_n);
            exp2 = exp2.checked_add(i32::try_from(tz_n).ok()?)?;
        }
        let tz_d = den.trailing_zeros();
        if tz_d > 0 {
            den = den.shr_bits(tz_d);
            exp2 = exp2.checked_sub(i32::try_from(tz_d).ok()?)?;
        }
        let g = BigUint::gcd_odd(&num, &den)?;
        if !g.is_one() {
            num = num.div_exact(&g)?;
            den = den.div_exact(&g)?;
        }
        Some(Self {
            neg,
            num,
            den,
            exp2,
        })
    }

    /// The bits its numerator and denominator take together. Exact sums and products take time
    /// that grows with the square of it, so a loop that adds many should charge by it.
    #[must_use]
    pub fn bits(&self) -> usize {
        self.num.bit_len() + self.den.bit_len()
    }

    /// `self * other`, exactly.
    pub fn try_mul(&self, other: &Self) -> Result<Self, Refusal> {
        big(self.mul_opt(other))
    }

    fn mul_opt(&self, other: &Self) -> Option<Self> {
        if self.is_zero() || other.is_zero() {
            return Some(Self::zero());
        }
        let neg = self.neg ^ other.neg;
        let exp2 = self.exp2.checked_add(other.exp2)?;
        if self.num.is_one() && self.den.is_one() {
            return Some(Self {
                neg,
                num: other.num.clone(),
                den: other.den.clone(),
                exp2,
            });
        }
        if other.num.is_one() && other.den.is_one() {
            return Some(Self {
                neg,
                num: self.num.clone(),
                den: self.den.clone(),
                exp2,
            });
        }
        let g1 = BigUint::gcd_odd(&self.num, &other.den)?;
        let g2 = BigUint::gcd_odd(&other.num, &self.den)?;
        let n1 = if g1.is_one() {
            self.num.clone()
        } else {
            self.num.div_exact(&g1)?
        };
        let d2 = if g1.is_one() {
            other.den.clone()
        } else {
            other.den.div_exact(&g1)?
        };
        let n2 = if g2.is_one() {
            other.num.clone()
        } else {
            other.num.div_exact(&g2)?
        };
        let d1 = if g2.is_one() {
            self.den.clone()
        } else {
            self.den.div_exact(&g2)?
        };
        let num = n1.mul(&n2)?;
        let den = d1.mul(&d2)?;
        Some(Self {
            neg,
            num,
            den,
            exp2,
        })
    }

    /// `self / other`, exactly; [`Refusal::DivideByZero`] where `other` is zero.
    pub fn try_div(&self, other: &Self) -> Result<Self, Refusal> {
        if other.is_zero() {
            return Err(Refusal::DivideByZero);
        }
        if self.is_zero() {
            return Ok(Self::zero());
        }
        let recip = Self {
            neg: other.neg,
            num: other.den.clone(),
            den: other.num.clone(),
            exp2: big(other.exp2.checked_neg())?,
        };
        self.try_mul(&recip)
    }

    /// `self + other`, exactly.
    pub fn try_add(&self, other: &Self) -> Result<Self, Refusal> {
        big(self.add_opt(other))
    }

    fn add_opt(&self, other: &Self) -> Option<Self> {
        if self.is_zero() {
            return Some(other.clone());
        }
        if other.is_zero() {
            return Some(self.clone());
        }
        let min_exp = self.exp2.min(other.exp2);
        let shift_a = usize::try_from(i64::from(self.exp2) - i64::from(min_exp)).ok()?;
        let shift_b = usize::try_from(i64::from(other.exp2) - i64::from(min_exp)).ok()?;
        let g_den = BigUint::gcd_odd(&self.den, &other.den)?;
        let d1_red = if g_den.is_one() {
            self.den.clone()
        } else {
            self.den.div_exact(&g_den)?
        };
        let d2_red = if g_den.is_one() {
            other.den.clone()
        } else {
            other.den.div_exact(&g_den)?
        };
        let t1 = self.num.mul(&d2_red)?.shl_bits(shift_a)?;
        let t2 = other.num.mul(&d1_red)?.shl_bits(shift_b)?;
        let common_den = self.den.mul(&d2_red)?;
        let (neg, sum) = if self.neg == other.neg {
            (self.neg, t1.add(&t2)?)
        } else {
            match t1.cmp_val(&t2) {
                Ordering::Equal => return Some(Self::zero()),
                Ordering::Greater => (self.neg, t1.sub(&t2)?),
                Ordering::Less => (other.neg, t2.sub(&t1)?),
            }
        };
        Self::canonicalize(neg, sum, common_den, min_exp)
    }

    /// `self - other`, exactly.
    pub fn try_sub(&self, other: &Self) -> Result<Self, Refusal> {
        self.try_add(&other.negated())
    }

    /// The exact order of two rationals (the pin's `cmp_val`).
    pub fn try_cmp(&self, other: &Self) -> Result<Ordering, Refusal> {
        big(self.cmp_opt(other))
    }

    fn cmp_opt(&self, other: &Self) -> Option<Ordering> {
        match self.signum().cmp(&other.signum()) {
            Ordering::Equal => {}
            ord => return Some(ord),
        }
        if self.is_zero() {
            return Some(Ordering::Equal);
        }
        // The bits of `num * other.den` are these or one fewer, for either side.
        let left = self.num.bit_len() + other.den.bit_len();
        let right = other.num.bit_len() + self.den.bit_len();
        // perf: most pairs need no product. Only where both surely fit, so that a pair past the
        // size bound is refused as its products are.
        let fits = left.max(right) <= MAX_BITS;
        let ahead = top_bit(left, self.exp2)? - top_bit(right, other.exp2)?;
        let mag_ord = if fits && ahead.abs() >= 2 {
            ahead.cmp(&0)
        } else if fits && self.den == other.den {
            cmp_scaled((&self.num, self.exp2), (&other.num, other.exp2))?
        } else {
            let lhs = self.num.mul(&other.den)?;
            let rhs = other.num.mul(&self.den)?;
            cmp_scaled((&lhs, self.exp2), (&rhs, other.exp2))?
        };
        Some(if self.neg { mag_ord.reverse() } else { mag_ord })
    }

    /// [`Self::try_add`], the refusal dropped.
    #[must_use]
    pub fn checked_add(&self, other: &Self) -> Option<Self> {
        self.add_opt(other)
    }

    /// [`Self::try_sub`], the refusal dropped.
    #[must_use]
    pub fn checked_sub(&self, other: &Self) -> Option<Self> {
        self.add_opt(&other.negated())
    }

    /// [`Self::try_mul`], the refusal dropped.
    #[must_use]
    pub fn checked_mul(&self, other: &Self) -> Option<Self> {
        self.mul_opt(other)
    }

    /// [`Self::try_div`], the refusal dropped.
    #[must_use]
    pub fn checked_div(&self, other: &Self) -> Option<Self> {
        self.try_div(other).ok()
    }

    /// [`Self::try_cmp`], the refusal dropped.
    #[must_use]
    pub fn checked_cmp(&self, other: &Self) -> Option<Ordering> {
        self.cmp_opt(other)
    }

    /// A double near this value (top 64 bits of each part, then one division): for
    /// reporting and for candidates only, never inside an exact decision.
    #[must_use]
    pub fn to_f64_approx(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let (nf, ns) = self.num.to_f64_with_shift();
        let (df, ds) = self.den.to_f64_with_shift();
        let ratio = nf / df;
        let total_exp = i64::from(self.exp2) + i64::from(ns) - i64::from(ds);
        let scaled = scale_by_pow2(ratio, total_exp);
        if self.neg { -scaled } else { scaled }
    }
}

/// `x 2^exp` in `f64` without `ldexp` (the same on every target): exact unless the result
/// overflows or falls below the normal range (it is then the rounded steps' product).
#[must_use]
pub fn scale_by_pow2(mut x: f64, mut exp: i64) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    while exp > 1023 {
        x *= f64::from_bits(0x7fe0_0000_0000_0000); // 2^1023
        exp -= 1023;
        if !x.is_finite() {
            return x;
        }
    }
    while exp < -1022 {
        x *= f64::from_bits(0x0010_0000_0000_0000); // 2^-1022
        exp += 1022;
        if x == 0.0 {
            return x;
        }
    }
    let factor = f64::from_bits(((exp + 1023) as u64) << 52);
    x * factor
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `2^e`, exactly (a normal double).
    fn pow2(e: i64) -> f64 {
        f64::from_bits(((e + 1023) as u64) << 52)
    }

    // The pin's `exact_rat_handles_extreme_gauges_and_tiny_shifts`.
    #[test]
    fn extreme_gauges_and_tiny_shifts_stay_exact() -> Result<(), Refusal> {
        let big = Rational::from_f64(pow2(600))?;
        let small = Rational::from_f64(pow2(-600))?;
        assert_eq!(big.try_mul(&small)?, Rational::one());
        assert!(big.try_sub(&big)?.is_zero());

        let a = Rational::from_f64(1000.0)?;
        let shift = pow2(-38);
        let b = Rational::from_f64(1000.0 + shift)?;
        let diff = b.try_sub(&a)?;
        assert!(!diff.is_zero());
        assert_eq!(diff, Rational::from_f64(shift)?);
        Ok(())
    }

    // The pin's `exact_rat_matches_i128_arithmetic`.
    #[test]
    fn field_laws_and_order_match_the_doubles() -> Result<(), Refusal> {
        let vals = [
            0.0,
            1.0,
            -1.0,
            0.5,
            -0.375,
            16384.0,
            1e-10,
            1e10,
            0.3,
            1.0 / 3.0,
        ];
        for &a in &vals {
            let ra = Rational::from_f64(a)?;
            assert!((ra.to_f64_approx() - a).abs() <= 1e-15 * a.abs().max(1.0));
            for &b in &vals {
                let rb = Rational::from_f64(b)?;
                let sum = ra.try_add(&rb)?;
                assert_eq!(sum.try_sub(&rb)?, ra);
                assert_eq!(ra.try_add(&rb)?, rb.try_add(&ra)?);
                assert_eq!(ra.try_mul(&rb)?, rb.try_mul(&ra)?);
                if !rb.is_zero() {
                    assert_eq!(ra.try_mul(&rb)?.try_div(&rb)?, ra);
                }
                assert_eq!(ra.try_cmp(&rb)?, a.total_cmp(&b));
            }
        }
        Ok(())
    }

    #[test]
    fn thirds_are_exact_and_canonical() -> Result<(), Refusal> {
        let three = Rational::from_u128(3);
        let third = Rational::one().try_div(&three)?;
        let sum = third.try_add(&third)?.try_add(&third)?;
        assert_eq!(sum, Rational::one());
        assert_eq!(
            Rational::from_u128(2).try_div(&Rational::from_u128(6))?,
            third
        );
        Ok(())
    }

    #[test]
    fn refusals_are_typed_never_panics() -> Result<(), Refusal> {
        assert_eq!(Rational::from_f64(f64::NAN), Err(Refusal::NotFinite));
        assert_eq!(Rational::from_f64(f64::INFINITY), Err(Refusal::NotFinite));
        assert_eq!(
            Rational::one().try_div(&Rational::zero()),
            Err(Refusal::DivideByZero)
        );
        // An odd numerator squared past the size bound.
        let mut x = Rational::from_u128(u128::MAX);
        let mut refused = None;
        for _ in 0..16 {
            match x.try_mul(&x) {
                Ok(y) => x = y,
                Err(e) => {
                    refused = Some(e);
                    break;
                }
            }
        }
        assert_eq!(refused, Some(Refusal::TooLarge));
        // Powers of two alone never grow a limb, but past `i32` they refuse.
        let tiny = Rational::from_f64(f64::from_bits(1))?;
        let mut p = tiny.clone();
        let mut refused = None;
        for _ in 0..40 {
            match p.try_mul(&p) {
                Ok(y) => p = y,
                Err(e) => {
                    refused = Some(e);
                    break;
                }
            }
        }
        assert_eq!(refused, Some(Refusal::TooLarge));
        Ok(())
    }

    /// Integers of up to six limbs, their limbs thin, full or random, from a fixed sequence.
    fn integers() -> Vec<BigUint> {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut out = vec![BigUint::zero(), BigUint::one()];
        for limbs in 1..=6 {
            for kind in 0..4 {
                let mut limb = |i: usize| match kind {
                    0 => next(),
                    1 => u64::MAX,
                    2 => u64::from(i + 1 == limbs),
                    _ => next() >> 40,
                };
                out.extend(BigUint::of((0..limbs).map(&mut limb).collect()));
            }
        }
        out
    }

    /// `x` modulo the prime `2^61 - 1`, read off its limbs.
    fn residue(x: &BigUint) -> u128 {
        const P: u128 = (1 << 61) - 1;
        x.limbs(&mut [0; 2])
            .iter()
            .rev()
            .fold(0, |r, &w| ((r << 64) | u128::from(w)) % P)
    }

    /// Sum, difference, product, shift, exact quotient and greatest common divisor over values
    /// held in place and in limbs, and across the two: the ring operations are read against
    /// their residues modulo a prime, worked out apart from them, and each value is held in one
    /// way only.
    #[test]
    fn integers_past_128_bits_keep_the_ring_laws() -> Result<(), Refusal> {
        const P: u128 = (1 << 61) - 1;
        let all = integers();
        for a in &all {
            if let BigUint::Big(limbs) = a {
                assert!(limbs.len() > 2 && limbs.last() != Some(&0));
            }
            for b in &all {
                let (ra, rb) = (residue(a), residue(b));
                let sum = big(a.add(b))?;
                let product = big(a.mul(b))?;
                assert_eq!(residue(&sum), (ra + rb) % P);
                assert_eq!(residue(&product), ra * rb % P);
                assert_eq!(sum.sub(b).as_ref(), Some(a));
                assert_eq!(a.sub(&sum).is_some(), b.is_zero());
                assert_eq!(a.cmp_val(b), b.cmp_val(a).reverse());
                assert_eq!(a.cmp_val(b) == Ordering::Less, a.sub(b).is_none());
                let odd = b.clone().shr_bits(b.trailing_zeros());
                if odd.is_zero() {
                    continue;
                }
                let multiple = big(a.mul(&odd))?;
                assert_eq!(multiple.div_exact(&odd).as_ref(), Some(a));
                if !odd.is_one() {
                    assert_eq!(big(multiple.add(&BigUint::one()))?.div_exact(&odd), None);
                }
            }
            for bits in [0, 1, 63, 64, 65, 127, 128, 200] {
                let up = big(a.shl_bits(bits))?;
                assert_eq!(up.clone().shr_bits(bits), *a);
                assert_eq!(
                    up.bit_len(),
                    if a.is_zero() { 0 } else { a.bit_len() + bits }
                );
            }
        }
        Ok(())
    }

    /// The common divisor of `g a` and `g b` for odd `a`, `b` and `g`: it divides both, `g`
    /// divides it, and the two quotients have none left.
    #[test]
    fn common_divisors_past_128_bits_are_the_greatest() -> Result<(), Refusal> {
        let odd: Vec<BigUint> = integers()
            .into_iter()
            .filter(|x| !x.is_zero())
            .map(|x| {
                let zeros = x.trailing_zeros();
                x.shr_bits(zeros)
            })
            .collect();
        for a in &odd {
            for b in &odd {
                for g in odd.iter().step_by(5) {
                    let (ga, gb) = (big(g.mul(a))?, big(g.mul(b))?);
                    let d = big(BigUint::gcd_odd(&ga, &gb))?;
                    assert!(d.div_exact(g).is_some());
                    let (qa, qb) = (big(ga.div_exact(&d))?, big(gb.div_exact(&d))?);
                    assert!(big(BigUint::gcd_odd(&qa, &qb))?.is_one());
                }
            }
        }
        Ok(())
    }

    /// The bound is on the bits of a value, however it is reached.
    #[test]
    fn an_integer_ends_at_the_bound() -> Result<(), Refusal> {
        let top = big(BigUint::one().shl_bits(MAX_BITS - 1))?;
        assert_eq!(top.bit_len(), MAX_BITS);
        assert_eq!(BigUint::one().shl_bits(MAX_BITS), None);
        assert_eq!(top.add(&top), None);
        assert_eq!(top.mul(&BigUint::Small(2)), None);
        let half = big(BigUint::one().shl_bits(MAX_BITS / 2))?;
        assert_eq!(half.mul(&half), None);
        Ok(())
    }

    /// The order by both products and both shifts, whatever the sizes.
    fn cmp_plain(a: &Rational, b: &Rational) -> Option<Ordering> {
        if a.signum() != b.signum() || a.is_zero() {
            return Some(a.signum().cmp(&b.signum()));
        }
        let (x, y) = (a.num.mul(&b.den)?, b.num.mul(&a.den)?);
        let top = |v: &BigUint, e: i32| v.bit_len() as i64 + i64::from(e);
        let ord = top(&x, a.exp2).cmp(&top(&y, b.exp2)).then_with(|| {
            let low = a.exp2.min(b.exp2);
            let up = |v: &BigUint, e: i32| v.shl_bits(e.abs_diff(low) as usize).unwrap();
            up(&x, a.exp2).cmp_val(&up(&y, b.exp2))
        });
        Some(if a.neg { ord.reverse() } else { ord })
    }

    /// `+-num / den * 2^exp2` of any two integers that are not zero.
    fn fraction(neg: bool, num: &BigUint, den: &BigUint, exp2: i32) -> Option<Rational> {
        Rational::canonicalize(neg, num.clone(), den.clone(), exp2)
    }

    /// Every pair is put in the order its products and their difference give: both signs, zero,
    /// equal values, values a bit apart at the last place and at the top, denominators alike and
    /// not, short and long, and powers of two as far apart as `i32` goes.
    #[test]
    fn an_order_read_off_the_sizes_is_that_of_the_products() -> Result<(), Refusal> {
        let all = integers();
        let tops = [
            i32::MIN + 400,
            -1100,
            -64,
            -1,
            0,
            1,
            2,
            63,
            130,
            i32::MAX - 400,
        ];
        let mut vals = vec![Rational::zero()];
        for (i, num) in all.iter().enumerate().skip(1) {
            // one denominator in three is 1 (a double has it), one in three is shared
            let den = match i % 3 {
                0 => &BigUint::one(),
                1 => &all[9],
                _ => &all[(i * 7) % (all.len() - 1) + 1],
            };
            for (j, &exp2) in tops.iter().enumerate() {
                // the same top bit at each power, whatever the lengths: near pairs of unlike powers
                let level = exp2 + den.bit_len() as i32 - num.bit_len() as i32;
                let exp2 = if j % 2 == 0 { level } else { exp2 };
                vals.extend(fraction((i + j) % 4 == 0, num, den, exp2));
            }
        }
        let near: Vec<_> = vals.iter().step_by(5).cloned().collect();
        for x in near {
            let bit = fraction(false, &BigUint::one(), &BigUint::one(), x.exp2);
            vals.extend(bit.and_then(|bit| x.checked_add(&bit)));
        }
        let mut seen = [0_usize; 3];
        for a in &vals {
            for b in &vals {
                let ord = a.try_cmp(b)?;
                assert_eq!(Some(ord), cmp_plain(a, b), "{a:?} {b:?}");
                assert_eq!(ord == Ordering::Equal, a == b);
                if a.exp2.abs_diff(b.exp2) < 400 {
                    assert_eq!(ord, a.try_sub(b)?.signum().cmp(&0), "{a:?} {b:?}");
                }
                seen[(ord as i8 + 1) as usize] += 1;
            }
        }
        assert!(
            vals.len() > 250 && seen.iter().all(|&n| n >= vals.len()),
            "{seen:?}"
        );
        Ok(())
    }

    /// A pair is refused exactly where one of its products passes the bound, however far apart
    /// its two values are and also where they share their denominator.
    #[test]
    fn an_order_is_refused_where_a_product_passes_the_bound() -> Result<(), Refusal> {
        // odd integers of `bits` bits: the least, whose products are short, and the greatest
        let least = |bits: usize| big(big(BigUint::one().shl_bits(bits - 1))?.add(&BigUint::one()));
        let greatest = |bits: usize| {
            big(big(BigUint::one().shl_bits(bits - 1))?.sub(&BigUint::one()))
                .and_then(|x| big(big(x.shl_bits(1))?.add(&BigUint::one())))
        };
        let held = |num: &BigUint, den: &BigUint, exp2: i32| Rational {
            neg: false,
            num: num.clone(),
            den: den.clone(),
            exp2,
        };
        let (mut fit, mut refused) = (0, 0);
        for n in [200, 8192, 16_184] {
            // together a bit short of the bound, at it, and one and two past it
            for past in 0..4 {
                let d = MAX_BITS - 1 - n + past;
                for (long, den, short) in [
                    (least(n)?, least(d)?, true),
                    (greatest(n)?, greatest(d)?, false),
                ] {
                    assert_eq!((long.bit_len(), den.bit_len()), (n, d));
                    // the product has a bit fewer than its factors together if they are the least
                    let fits = past <= 1 + usize::from(short);
                    assert_eq!(long.mul(&den).is_some(), fits);
                    for exp2 in [i32::MIN, -5, 0, 5, i32::MAX] {
                        let x = held(&long, &BigUint::one(), exp2);
                        let over = held(&BigUint::Small(3), &den, 0);
                        let alike = [held(&long, &den, exp2), held(&BigUint::Small(5), &den, 0)];
                        for (a, b) in [(&x, &over), (&alike[0], &alike[1]), (&alike[0], &alike[0])]
                        {
                            for (a, b) in [(a, b), (b, a)] {
                                let ord = a.checked_cmp(b);
                                assert_eq!(ord.is_some(), fits, "{n} {past} {exp2}");
                                assert_eq!(ord, cmp_plain(a, b));
                                assert_eq!(
                                    a.try_cmp(b).err(),
                                    (!fits).then_some(Refusal::TooLarge)
                                );
                                let back = a.negated().checked_cmp(&b.negated());
                                assert_eq!(back, ord.map(Ordering::reverse));
                                // zero and the other sign need no product
                                assert_eq!(a.checked_cmp(&b.negated()), Some(Ordering::Greater));
                                assert_eq!(Rational::zero().checked_cmp(a), Some(Ordering::Less));
                                if fits { fit += 1 } else { refused += 1 }
                            }
                        }
                    }
                }
            }
        }
        assert!(fit > 100 && refused > 100, "{fit} {refused}");
        Ok(())
    }
}
