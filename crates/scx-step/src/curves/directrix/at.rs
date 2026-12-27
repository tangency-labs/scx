// Written for solidcorex. Apache-2.0.
//! A parameter of a directrix, kept closely enough to tell two of them apart that differ by little
//! and are large: a segment may take 2²⁶ of the parameter and the one after it 2⁻²⁵.

use scx_num::eft::{fast_two_sum, two_prod, two_sum};

/// More than any sum, product or quotient here is off by, for one of its size: two doubles hold it to
/// about 2⁻¹⁰⁴.
const ROUNDING: f64 = 1.0 / (1_u128 << 99) as f64;

/// More than what the numbers of one [`At`] lose together where they are less than a normal double: at
/// most half of the least of all, 2⁻¹⁰⁷⁴, each time one is scaled or rounded.
const LEAST: f64 = f64::from_bits(16);

/// `x` times 2ᵏ, rounded once where that is less than a normal double, or a little more often.
fn scaled(mut x: f64, mut k: i32) -> f64 {
    const LARGE: f64 = (1_u128 << 100) as f64;
    while k >= 100 && x.is_finite() && x != 0.0 {
        x *= LARGE;
        k -= 100;
    }
    while k <= -100 && x != 0.0 {
        x /= LARGE;
        k += 100;
    }
    // Less than 100 is left, unless `x` is none that more would change.
    let k = k.clamp(-99, 99);
    let by = (1_u128 << k.unsigned_abs()) as f64;
    if k < 0 { x / by } else { x * by }
}

/// The k for which `x`, not zero, is 2ᵏ times a number from 1 up to 2.
fn exponent(x: f64) -> i32 {
    let of = |x: f64| ((x.to_bits() >> 52) & 0x7ff) as i32;
    match of(x) {
        0 => of(scaled(x, 100)) - 1123,
        e => e - 1023,
    }
}

/// The sum of two doubles, and how far (`off`) the number may be from it. One of the file is exact.
#[derive(Clone, Copy, Debug)]
pub(super) struct At {
    hi: f64,
    lo: f64,
    off: f64,
}

impl At {
    pub const ZERO: Self = Self::of(0.0);

    pub const fn of(t: f64) -> Self {
        Self {
            hi: t,
            lo: 0.0,
            off: 0.0,
        }
    }

    /// The nearest double.
    pub const fn value(self) -> f64 {
        self.hi
    }

    /// How far it may be from what it stands for.
    pub const fn off(self) -> f64 {
        self.off
    }

    /// The same, `by` more in doubt.
    pub fn within(self, by: f64) -> Self {
        let off = self.off + by;
        Self { off, ..self }
    }

    /// `sum`, off by `off` and, where it is not `exact`, by what it was rounded by. One past all doubles
    /// may be anywhere.
    fn made((hi, lo): (f64, f64), off: f64, exact: bool) -> Self {
        let lost = if exact && off == 0.0 {
            0.0
        } else {
            hi.abs() * ROUNDING + LEAST
        };
        let off = off * (1.0 + 4.0 * f64::EPSILON) + lost;
        if hi.is_finite() && lo.is_finite() && !off.is_nan() {
            return Self { hi, lo, off };
        }
        let off = f64::INFINITY;
        Self { hi, lo: 0.0, off }
    }

    pub fn plus(self, other: Self) -> Self {
        let (s, e) = two_sum(self.hi, other.hi);
        let (t, f) = two_sum(self.lo, other.lo);
        let (s, e) = fast_two_sum(s, e + t);
        // Two doubles are the sum of any other two.
        let exact = self.lo == 0.0 && other.lo == 0.0;
        Self::made(fast_two_sum(s, e + f), self.off + other.off, exact)
    }

    pub fn minus(self, other: Self) -> Self {
        let (hi, lo) = (-other.hi, -other.lo);
        self.plus(Self { hi, lo, ..other })
    }

    /// Of numbers from [`At::apart`], so that no part of the product is less than a normal double, or
    /// what is lost of it is far less than `off`.
    fn times(self, other: Self) -> Self {
        let (p, e) = two_prod(self.hi, other.hi);
        let off = self.hi.abs() * other.off + other.hi.abs() * self.off + self.off * other.off;
        let e = e + (self.hi * other.lo + self.lo * other.hi);
        let exact = self.lo == 0.0 && other.lo == 0.0;
        Self::made(fast_two_sum(p, e), off * 1.5, exact)
    }

    /// As [`At::times`]; in any doubt where `other` may be zero.
    fn divided(self, other: Self) -> Self {
        let least = other.hi.abs() * 0.5 - other.off;
        if least.is_nan() || least <= 0.0 {
            let off = f64::INFINITY;
            return Self { off, ..self };
        }
        let exact = Self { off: 0.0, ..other };
        let first = self.hi / other.hi;
        let left = self.minus(exact.times(Self::of(first)));
        let second = left.hi / other.hi;
        let left = left.minus(exact.times(Self::of(second)));
        let third = left.hi / other.hi;
        let (hi, lo) = fast_two_sum(first, second);
        // `left` is off by what `self` is, too.
        let off = (left.off + (hi.abs() * 1.5) * other.off) / least;
        let whole = left.hi == 0.0 && left.lo == 0.0;
        Self::made(fast_two_sum(hi, lo + third), off, whole)
    }

    /// It over 2ᵏ, and k: the larger of its size and its doubt is from 1 up to 2 then.
    fn apart(self) -> (Self, i32) {
        let k = exponent(self.hi.abs().max(self.off));
        (self.shifted(-k), k)
    }

    /// It times 2ᵏ.
    fn shifted(self, k: i32) -> Self {
        let [hi, lo, off] = [self.hi, self.lo, self.off].map(|x| scaled(x, k));
        // Its own doubt, which may be less than any double once it is scaled.
        let exact = scaled(hi, -k) == self.hi && scaled(lo, -k) == self.lo && self.off == 0.0;
        let off = if exact { 0.0 } else { off + LEAST };
        Self::made((hi, lo), off, exact)
    }

    /// `by` of it for each `of`. The product alone, or what is left of a division, may be less than any
    /// double, or more, where this is not: so the powers of two are kept apart until the end.
    ///
    /// In any doubt where `of` may be zero.
    pub fn times_over(self, by: Self, of: Self) -> Self {
        let zero = |a: Self| a.hi == 0.0 && a.off == 0.0;
        if [self, by, of].iter().any(|a| !a.off.is_finite()) || zero(of) {
            let off = f64::INFINITY;
            return Self { off, ..self };
        }
        if zero(self) || zero(by) {
            return Self::ZERO;
        }
        let [(a, i), (b, j), (c, k)] = [self, by, of].map(Self::apart);
        a.times(b).divided(c).shifted(i + j - k)
    }

    /// As [`At::times_over`].
    pub fn over(self, other: Self) -> Self {
        self.times_over(Self::of(1.0), other)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a double does not hold is held, with no doubt of it or as much as it is off by.
    #[test]
    fn small_beside_large() {
        let (large, small) = (67_108_864.0, 1.0 / 134_217_728.0);
        let whole = At::of(large).plus(At::of(5.0 * small));
        let left = whole.minus(At::of(large));
        assert_eq!(left.value(), 5.0 * small);
        assert!(left.off() < 1e-20, "{left:?}");
        let end = At::of(large + 4.0 * small);
        assert_eq!(whole.minus(end).value(), small);
        // A third, and three of them: one again, but for the doubt.
        let third = At::of(1.0).over(At::of(3.0));
        let one = third.times_over(At::of(3.0), At::of(1.0));
        let one = one.minus(At::of(1.0));
        assert!(
            one.value().abs() <= one.off() && one.off() < 1e-28,
            "{one:?}"
        );
        // A half in doubt by a tenth, of two.
        let half = At::of(1.0).within(0.2).over(At::of(2.0));
        assert_eq!(half.value(), 0.5);
        assert!((0.1..0.5).contains(&half.off()), "{half:?}");
        let none = At::of(1.0).over(At::ZERO).off();
        assert!(none.is_nan() || none.is_infinite(), "{none}");
    }

    /// Half of a length that is scaled by another and back is half of it, however small or large they
    /// are, or in as much doubt as it is off by: also where their product is no double.
    #[test]
    fn a_product_that_no_double_holds() {
        for (by, of) in [
            (1e-200, 1e-200),
            (1e-160, 1e-160),
            (1e-160, 3e-160),
            (1e300, 1e300),
            (1e-300, 1e-8),
            (1e-300, 1e300),
            (0.1, 0.3),
        ] {
            let half = At::of(of / 2.0).times_over(At::of(by), At::of(of));
            let off = half.minus(At::of(by / 2.0));
            assert!(off.value().abs() <= off.off(), "{by} {of}: {half:?}");
            assert!(half.off() <= 1e-28 * by + 1e-321, "{by} {of}: {half:?}");
        }
        // Half of the least of all is no double, and in more doubt than it is large.
        let least = f64::from_bits(1);
        let half = At::of(least).times_over(At::of(1.0), At::of(2.0));
        assert!(half.off() > least && half.off() < 1e-321, "{half:?}");
        // A doubt that is less than any double itself is still one.
        let third = At::of(1.0).over(At::of(3.0));
        let small = third.times_over(At::of(1e-300), At::of(1.0));
        assert!(small.off() > 0.0, "{small:?}");
        // And past all of them nothing is.
        let none = At::of(1e300).times_over(At::of(1e300), At::of(1.0));
        assert!(none.off().is_infinite(), "{none:?}");
        let none = At::of(1e300).times_over(At::of(1e-300), At::of(1e-320).within(1e-320));
        assert!(none.off().is_infinite(), "{none:?}");
    }
}
