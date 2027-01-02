// Written for solidcorex. Apache-2.0.
//! [`Ivl`]'s arithmetic, bit for bit, for series most of whose coefficients are zero.
//!
//! The equal-area integrand's series in `w` ([`super::area::derivatives`]) starts from constants
//! and from `w` itself, so most coefficients of most factors are 0. Interval arithmetic rounds
//! those outward like any other: a zero becomes some 1e-300 wide, and each of its products and
//! sums is taken in full, in the slow range of the rounding (issue #1855: nine tenths of the
//! products of that integrand). But such a term reaches the answer only by being added to a
//! coefficient of ordinary size, which it is far too small to change: the sum is the ordinary
//! coefficient, rounded outward once more.
//!
//! An [`Absorbed`] is either an interval, the very one [`Ivl`]'s operations give, or *dust*: an
//! interval known only to lie within a bound of 0. Dust added to an interval leaves its ends where
//! they are if the bound is under a quarter of the last place of both, and that is tested at every
//! such sum. Where it fails the value is NaN from there on, and the caller takes the sums in
//! [`Ivl`]. So what comes out is either the same bits or nothing.

use core::ops::{Add, Div, Mul, Sub};

use scx_num::interval::Ivl;
use scx_num::ring::Ring;

/// The dust a double absorbs without moving, as a share of it: a quarter of a last place is at
/// least `2^-55` of the number (the places under a power of two are half as far apart), and this
/// is half of that.
const SHARE: f64 = 1.387_778_780_781_445_7e-17; // 2^-56

/// The dust a rounding adds at most, with room: [`Ivl`]'s is 1e-300 and a relative 2.3e-16.
const GRAIN: f64 = 1.0e-299;

/// More than one and the relative roundings of an operation on dust.
const ROOM: f64 = 1.1;

/// An interval, or dust (module doc).
#[derive(Clone, Copy, Debug)]
pub(super) enum Absorbed {
    /// The interval [`Ivl`]'s operations give.
    Value(Ivl),
    /// An interval within this of 0.
    Dust(f64),
}

use Absorbed::{Dust, Value};

impl Absorbed {
    /// The value the operations refuse with.
    const LOST: Self = Value(Ivl::new(f64::NAN, f64::NAN));

    /// The interval, where it is one and finite.
    pub(super) fn known(self) -> Option<Ivl> {
        match self {
            Value(x) => x.is_finite().then_some(x),
            Dust(_) => None,
        }
    }

    /// `x` with dust within `m` of 0 added to it or taken from it.
    fn absorbs(x: Ivl, m: f64) -> Self {
        if m <= x.lo.abs() * SHARE && m <= x.hi.abs() * SHARE {
            Value(Ivl::checked(x.lo, x.hi))
        } else {
            Self::LOST
        }
    }
}

impl Add for Absorbed {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        match (self, b) {
            (Value(x), Value(y)) => Value(x + y),
            (Value(x), Dust(m)) | (Dust(m), Value(x)) => Self::absorbs(x, m),
            (Dust(m), Dust(k)) => Dust((m + k) * ROOM + GRAIN),
        }
    }
}

impl Sub for Absorbed {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        match (self, b) {
            (Value(x), Value(y)) => Value(x - y),
            (x, Dust(m)) => x + Dust(m),
            (Dust(m), Value(y)) => Self::absorbs(Ivl::new(-y.hi, -y.lo), m),
        }
    }
}

impl Mul for Absorbed {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        match (self, b) {
            (Value(x), Value(y)) => Value(x * y),
            (Value(x), Dust(m)) | (Dust(m), Value(x)) => {
                Dust(m * x.lo.abs().max(x.hi.abs()) * ROOM + GRAIN)
            }
            (Dust(m), Dust(k)) => Dust(m * k * ROOM + GRAIN),
        }
    }
}

impl Div for Absorbed {
    type Output = Self;
    #[inline]
    fn div(self, b: Self) -> Self {
        match (self, b) {
            (Value(x), Value(y)) => Value(x / y),
            _ => Self::LOST,
        }
    }
}

impl Ring for Absorbed {
    fn lift(d: f64) -> Self {
        if d == 0.0 {
            Dust(0.0)
        } else {
            Value(Ivl::from(d))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blend::section::tay::{Tay, area_parts};

    const K: usize = 6;

    /// The integrand of [`super::super::area::derivatives`] in the ring `S`.
    fn integrand<S: Ring>(n: usize, [t, u, w]: [Ivl; 3], of: impl Fn(Ivl) -> S) -> Tay<S, K> {
        let (num, den) = area_parts(
            n,
            Tay::<S, K>::constant(of(t)),
            Tay::constant(of(u)),
            Tay::of_terms(of(w), S::lift(1.0)),
            <Tay<S, K> as Ring>::lift,
        );
        num / (den * den)
    }

    /// Over the panels' nodes, orders and weights of every size the integrand comes out with the
    /// bits of plain interval arithmetic, or not at all; and it does come out wherever `w` is not
    /// around 0.
    #[test]
    fn the_integrand_s_series_keeps_its_bits() {
        let bits = |x: Ivl| [x.lo.to_bits(), x.hi.to_bits()];
        let (mut came, mut asked) = (0, 0);
        for n in 1..=4 {
            for w in [
                -40.0, -3.0, -0.7, -1.0e-3, 0.0, 1.0e-9, 0.2, 0.55, 0.9, 0.999,
            ] {
                for wide in [0.0, 1.0e-11, 1.0e-4, 0.3] {
                    for k in 0..=64 {
                        let t = (f64::from(k) / 64.0).clamp(1.0e-6, 1.0 - 1.0e-6);
                        let t = Ivl::new(t, t * (1.0 + 1.0e-15));
                        let at = [t, Ivl::from(1.0) - t, Ivl::new(w, w + wide)];
                        let plain = integrand(n, at, |x| x);
                        let quick = integrand(n, at, Value).c.map(Absorbed::known);
                        asked += 1;
                        let Some(quick) = quick.into_iter().collect::<Option<Vec<_>>>() else {
                            assert!(
                                w.abs() < 0.01 || !plain.c.iter().all(|c| c.is_finite()),
                                "{n} {at:?}"
                            );
                            continue;
                        };
                        came += 1;
                        for (q, p) in quick.into_iter().zip(plain.c) {
                            assert_eq!(bits(q), bits(p), "{n} {at:?}");
                        }
                    }
                }
            }
        }
        assert!(came * 2 > asked, "{came} of {asked}");
    }

    /// Dust at the edge of what a number absorbs: just within, the sum has the bits of the plain
    /// one at either end of the dust; past it, or beside an end at 0, nothing is claimed.
    #[test]
    fn only_dust_too_small_to_move_an_end_is_absorbed() {
        for x in [1.0_f64, 1.5, 2.0, -1.0, 1.0e-200, -3.0e150] {
            let at = Ivl::from(x);
            let m = x.abs() * SHARE;
            let Value(sum) = Value(at) + Dust(m) else {
                unreachable!()
            };
            for d in [m, -m, 0.0] {
                assert_eq!(sum, at + Ivl::from(d));
                assert_eq!(sum, at - Ivl::from(d));
            }
            assert!((Value(at) + Dust(2.0 * m)).known().is_none());
        }
        assert!((Value(Ivl::new(0.0, 1.0)) + Dust(GRAIN)).known().is_none());
        assert!(
            (Value(Ivl::whole()) * Dust(GRAIN) + Value(Ivl::from(1.0)))
                .known()
                .is_none()
        );
        assert!((Dust(0.0) / Value(Ivl::from(1.0))).known().is_none());
    }
}
