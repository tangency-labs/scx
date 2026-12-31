// Written for solidcorex. Apache-2.0.
//! Doubles whose exponent has no limit ([`Wide`]), for the inputs whose products leave the range
//! of the doubles, and what a computation written once for both asks of its numbers
//! ([`Number`]).

use core::iter::Sum;
use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_fmath::internal::{exponent, scale};

/// A number of a reduction: a double, or a [`Wide`].
pub(crate) trait Number:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + Sum
{
    const ZERO: Self;
    const ONE: Self;
    const TWO: Self;
    fn root(self) -> Self;
    fn is_zero(self) -> bool;
    /// The absolute value.
    fn size(self) -> Self;
    /// `self > o`, not for a NaN.
    fn above(self, o: Self) -> bool;
}

impl Number for f64 {
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const TWO: Self = 2.0;
    #[inline]
    fn root(self) -> Self {
        self.sqrt()
    }
    #[inline]
    fn is_zero(self) -> bool {
        self == 0.0
    }
    #[inline]
    fn size(self) -> Self {
        self.abs()
    }
    #[inline]
    fn above(self, o: Self) -> bool {
        self > o
    }
}

/// The number `m 2^e`, `|m|` in `[1, 2)` or `m` 0 or not finite (then `e` is 0). Each operation
/// rounds as that of doubles does, but for an exponent without limit. (One past `2^29` either
/// way is a NaN. No product of a few doubles is near it.)
#[derive(Clone, Copy)]
pub(crate) struct Wide {
    m: f64,
    e: i32,
}

impl Wide {
    /// `x 2^e`.
    pub(crate) fn new(x: f64, e: i32) -> Self {
        const MOST: i32 = 1 << 29;
        if x == 0.0 || !x.is_finite() {
            return Self { m: x, e: 0 };
        }
        let k = exponent(x);
        let e = e + k;
        if e.abs() > MOST {
            return Self { m: f64::NAN, e: 0 };
        }
        Self { m: scale(x, -k), e }
    }

    /// The double nearest `self * o`, infinite past their range. One rounding, as a product of
    /// doubles has, also where the result is subnormal.
    pub(crate) fn double_of_product(self, o: Self) -> f64 {
        // both factors are exact, and one of them holds what the other's exponent cannot
        let e = self.e + o.e;
        let near = e.clamp(-1022, 1023);
        let far = (e - near).clamp(-1022, 1023);
        scale(self.m, near) * scale(o.m, far)
    }

    /// The double nearest this, infinite past their range.
    pub(crate) fn double(self) -> f64 {
        self.double_of_product(Self::new(1.0, 0))
    }
}

impl From<f64> for Wide {
    fn from(x: f64) -> Self {
        Self::new(x, 0)
    }
}

impl Number for Wide {
    const ZERO: Self = Self { m: 0.0, e: 0 };
    const ONE: Self = Self { m: 1.0, e: 0 };
    const TWO: Self = Self { m: 1.0, e: 1 };
    fn root(self) -> Self {
        // the root of `[1, 4)`, half the even exponent left
        let odd = self.e.rem_euclid(2);
        Self::new(scale(self.m, odd).sqrt(), (self.e - odd) / 2)
    }
    fn is_zero(self) -> bool {
        self.m == 0.0
    }
    fn size(self) -> Self {
        Self {
            m: self.m.abs(),
            e: self.e,
        }
    }
    fn above(self, o: Self) -> bool {
        // a rounded difference keeps its sign
        (self - o).m > 0.0
    }
}

impl Add for Wide {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        if self.m == 0.0 && o.m != 0.0 {
            return o;
        }
        if o.m == 0.0 && self.m != 0.0 {
            return self;
        }
        // a term 2^200 times smaller moves no rounding, whatever its size
        let e = self.e.max(o.e);
        let at = |x: Self| scale(x.m, (x.e - e).max(-200));
        Self::new(at(self) + at(o), e)
    }
}

impl Neg for Wide {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            m: -self.m,
            e: self.e,
        }
    }
}

impl Sub for Wide {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + -o
    }
}

impl Mul for Wide {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self::new(self.m * o.m, self.e + o.e)
    }
}

impl Div for Wide {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        Self::new(self.m / o.m, self.e - o.e)
    }
}

impl Sum for Wide {
    fn sum<I: Iterator<Item = Self>>(terms: I) -> Self {
        terms.fold(Self::ZERO, Add::add)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A root has the bits of the root of the double, for odd and even exponents and a
    /// subnormal number, and one past the range is that of the scaled double.
    #[test]
    fn a_root_is_that_of_doubles() {
        for x in [1.0, 2.0, 3.0, 0.3, 1e-300, 7e300, 5e-324, 3e-310] {
            assert_eq!(Wide::from(x).root().double(), x.sqrt(), "{x:e}");
            for e in [-4000, 4000] {
                let far = Wide::new(x, e).root() * Wide::new(1.0, -e / 2);
                assert_eq!(far.double(), x.sqrt(), "{x:e} 2^{e}");
            }
        }
    }

    /// The order of numbers far apart, and none with a NaN; an exponent past the limit is one.
    #[test]
    fn numbers_far_apart_keep_their_order() {
        let (small, large) = (Wide::new(1.0, -5000), Wide::new(1.5, 5000));
        assert!(large.above(small) && !small.above(large) && small.above(-large));
        assert!(small.above(Wide::ZERO) && !Wide::ZERO.above(Wide::ZERO));
        assert_eq!((small.double(), large.double()), (0.0, f64::INFINITY));
        let past = Wide::new(1.0, 1 << 29) * Wide::TWO;
        assert!(past.double().is_nan() && !past.above(small) && !small.above(past));
    }
}
