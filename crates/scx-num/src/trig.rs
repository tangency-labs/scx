// Written for solidcorex. Apache-2.0.
//! Sine and cosine, their hyperbolic twins, the square and the square root over a ring: the one evaluator of
//! an analytic curve or surface runs in `f64` for values and in [`Ivl`] for enclosures
//! (research 63 §3.2, "the scalar-generic form").
//!
//! - `f64`: [`crate::fmath::sin_cos`] and [`crate::fmath::sinh_cosh`], correctly rounded;
//!   the square `x * x`; the root `f64::sqrt` (IEEE, correctly rounded).
//! - [`Ivl`]: an enclosure of `{sin x, cos x : x in the interval}` for any interval. The
//!   ring's `sin_cos_s` ([`crate::ring::TayScalar`]) is the fork's, valid on `[0, pi/2]`
//!   only; this one holds everywhere. `sinh` is increasing, so its enclosure is its two
//!   ends' values widened; `cosh` falls to 1 at zero and rises either side, so its
//!   enclosure is the ends' values widened, its low end 1 when the interval holds zero and
//!   never below 1. The square of an interval holding zero starts at zero, where the
//!   ring's product `x * x` would start at `lo * hi < 0` (a parabola's `s^2`).
//!
//! The interval enclosure takes each function's values at the two ends, widened by
//! [`crate::ring::wide`] (`1e-15` relative, past [`crate::fmath`]'s half ulp), and adds the
//! extreme `±1` of every critical point `n pi/2` the interval may hold. Which `n` it may hold
//! is decided with a margin of `4 eps |x / (pi/2)|` on each side, past the two roundings of
//! that quotient, so a critical point is never missed (one taken in error only widens the
//! result to its true bound). An interval reaching four critical points, holding a NaN or
//! with an infinite end gives `[-1, 1]` (the whole line for a NaN).
//!
//! Soundness is proved from [`crate::fmath`]'s error bounds (research 79 TE0; this said
//! "measured, not proved" before). Each `fmath` value used here (`sin_cos`, `sinh_cosh`,
//! `atan2`) is within one ulp of the true value at its double argument: every phase of
//! `fmath` returns only through a rounding test whose radius is at least twice an error
//! bound proved in research 70 §2 and §4, so a value it keeps is the correctly rounded one,
//! and the last phase is a 512-bit value within `2^-465` of the truth, relative, rounded
//! once. An ulp is at most `2^-52` of the value for a normal result and `2^-1074` below.
//! [`crate::ring::wide`] moves each end out by `1e-15 |v| + 1e-300`, over `9 * 2^-53 |v|`,
//! and its own two roundings take back under `1.01 * 2^-53 |v|`, so the widened end lies past
//! the true value with over `5 * 2^-53 |v|` to spare. The functions are taken at the ends,
//! which are doubles, and are monotone between them: sine and cosine between the critical
//! points found with the margin below, `sinh` everywhere, `cosh` either side of zero, the
//! angle over a box off the cut between its corners; the square root is IEEE's, moved out
//! by [`Ivl::checked`]. A value that overflows to infinity is an end at `f64::MAX`. Research
//! 70's bounds are written proofs, not machine-checked ones; `scx-fmath`'s `tests/fmath_worst.rs` checks
//! `fmath` at CORE-MATH's worst cases (0 misrounded) and `tests/trig_enclosure.rs` these
//! enclosures against multi-precision references at the same inputs.
//!
//! [`Ranged`], which [`Trig`] requires, is what a piecewise evaluator (a NURBS curve's) needs
//! besides: the range a value spans, to pick the pieces it meets, and the knot difference a
//! basis divides by, which an interval takes exactly rather than as a sum of two intervals
//! that grows with the parameter's width.
//!
//! [`Elem`] is the transcendental half of [`Trig`] without [`Ranged`]: the same four functions
//! over any ring with a negation. A ring of points with derivatives (a forward dual over many
//! variables, research 79 SK1) has no range to span, so it cannot be [`Ranged`], yet a residual
//! written over `T: Elem` runs on it as well as on `f64` and [`Ivl`]. Every [`Trig`] ring is an
//! [`Elem`] through one blanket impl that calls the [`Trig`] function, so a ring implements
//! exactly one of the two: [`Trig`] when it spans ranges, [`Elem`] alone when it does not.
//! [`Trig`] keeps its own methods, so `Trig::sin_cos(x)`, `<Ivl as Trig>::atan2(y, x)` and
//! `x.sqrt()` with only [`Trig`] imported read as before. A module that imports both traits and
//! calls one of the four on a concrete ring must name the trait (`Trig::sqrt(x)`), as two
//! traits then offer the method.

use core::ops::Neg;

use crate::interval::{Ivl, cmax, cmin};
use crate::math::HALF_PI;
use crate::ring::{Ring, wide};

/// A ring whose values span a range of the line: `f64` (one point) and [`Ivl`].
pub trait Ranged: Ring + Neg<Output = Self> {
    /// The lowest and highest values: `(x, x)` for an `f64`.
    fn ends(self) -> (f64, f64);

    /// The part of `self` inside `[lo, hi]`, for a `self` that meets it: `self` for an `f64`.
    #[must_use]
    fn clip(self, lo: f64, hi: f64) -> Self;

    /// The smallest value holding both: for an `f64`, `self` if the two are the same value
    /// and NaN otherwise (an `f64` holds one point).
    #[must_use]
    fn join(self, other: Self) -> Self;

    /// The value standing for an undefined result: NaN, or the whole line.
    fn undefined() -> Self;

    /// The knot difference `high - low` a basis divides by, given `right = high - u` and
    /// `left = u - low`: `right + left` for an `f64` (the pin's arithmetic, with its
    /// rounding), and for an interval an enclosure of `high - low` itself, which holds the
    /// true difference however wide `u` is.
    #[must_use]
    fn gap(right: Self, left: Self, high: f64, low: f64) -> Self;

    /// `self * self`: for an `f64` the product, for an interval the tight enclosure of the
    /// squares of its points (from zero when it holds zero).
    #[must_use]
    fn sqr(self) -> Self;

    /// `x` itself where the ring holds an interval as one value ([`Ivl`]); `None` for every
    /// other ring (the default). A routine that encloses in [`Ivl`] from a cache hands its
    /// result back through it, and takes its own arithmetic over the ring otherwise.
    #[must_use]
    fn from_ivl(x: Ivl) -> Option<Self> {
        let _ = x;
        None
    }

    /// The constant enclosed by `x`, its derivatives zero, where the ring's values are
    /// enclosures ([`Ivl`] and every ring over it); `None` where they are single numbers (`f64`
    /// and every ring over it, the default). A routine takes a coefficient it only has enclosed
    /// through it, and the nearest double otherwise.
    #[must_use]
    fn constant_in(x: Ivl) -> Option<Self> {
        let _ = x;
        None
    }
}

impl Ranged for f64 {
    #[inline]
    fn ends(self) -> (f64, f64) {
        (self, self)
    }
    #[inline]
    fn clip(self, _lo: f64, _hi: f64) -> Self {
        self
    }
    #[inline]
    fn join(self, other: Self) -> Self {
        if self.to_bits() == other.to_bits() {
            self
        } else {
            f64::NAN
        }
    }
    #[inline]
    fn undefined() -> Self {
        f64::NAN
    }
    #[inline]
    fn gap(right: Self, left: Self, _high: f64, _low: f64) -> Self {
        right + left
    }
    #[inline]
    fn sqr(self) -> Self {
        self * self
    }
}

impl Ranged for Ivl {
    #[inline]
    fn ends(self) -> (f64, f64) {
        (self.lo, self.hi)
    }
    #[inline]
    fn clip(self, lo: f64, hi: f64) -> Self {
        Ivl::new(self.lo.max(lo), self.hi.min(hi))
    }
    #[inline]
    fn join(self, other: Self) -> Self {
        self.hull(other)
    }
    #[inline]
    fn undefined() -> Self {
        Ivl::whole()
    }
    #[inline]
    fn from_ivl(x: Ivl) -> Option<Self> {
        Some(x)
    }
    #[inline]
    fn constant_in(x: Ivl) -> Option<Self> {
        Some(x)
    }
    #[inline]
    fn gap(_right: Self, _left: Self, high: f64, low: f64) -> Self {
        Ivl::from(high) - Ivl::from(low)
    }
    fn sqr(self) -> Self {
        if self.lo >= 0.0 {
            self * self
        } else if self.hi <= 0.0 {
            (-self) * (-self)
        } else {
            let m = Ivl::from(cmax(-self.lo, self.hi));
            Ivl::new(0.0, (m * m).hi)
        }
    }
}

/// A ring with sine and cosine and their hyperbolic twins: `f64` and [`Ivl`].
pub trait Trig: Ranged {
    /// `(sin x, cos x)`; for an interval, an enclosure of both over the interval.
    fn sin_cos(self) -> (Self, Self);

    /// `(sinh x, cosh x)`; for an interval, an enclosure of both over the interval.
    fn sinh_cosh(self) -> (Self, Self);

    /// The square root: correctly rounded for an `f64` (NaN below zero); for an interval,
    /// an enclosure of the roots of its non-negative part, the whole line if it has none
    /// ([`Ivl::sqrt`]).
    #[must_use]
    fn sqrt(self) -> Self;

    /// `1 / sqrt(x)`: by default the quotient of 1 by [`Trig::sqrt`], bit for bit. A ring
    /// carrying derivatives may run its own series (one composition where the quotient of
    /// the root takes two); it must hold every value the quotient's does.
    #[must_use]
    fn recip_sqrt(self) -> Self {
        Self::lift(1.0) / self.sqrt()
    }

    /// The angle of `(x, y)` in `[-pi, pi]` ([`fmath::atan2`](crate::fmath::atan2)); for an
    /// interval box an enclosure of the angles of its points, `[-pi, pi]` when the box meets
    /// the cut (the negative x axis), holds the origin or holds a NaN; for a jet the chain
    /// rule on those, whole where the box holds the origin.
    #[must_use]
    fn atan2(y: Self, x: Self) -> Self;

    /// The arctangent, in `[-pi/2, pi/2]`: [`fmath::atan`](crate::fmath::atan) for an `f64`;
    /// for an interval an enclosure over it (`atan` rises: its ends' values padded by their
    /// rounding); for a ring carrying derivatives the chain rule, `atan(x)' = x' / (1 + x^2)`,
    /// which the default `atan2(x, 1)` gives. A ring carrying derivatives must not read
    /// `atan` off its value's ends: that drops them.
    #[must_use]
    fn atan(self) -> Self {
        Self::atan2(self, Self::lift(1.0))
    }
}

/// The transcendental half of [`Trig`] without [`Ranged`]: a ring with sine and cosine, their
/// hyperbolic twins, the square root and the angle of a point. Every [`Trig`] ring is one
/// (the blanket impl below); a ring of points with derivatives, which spans no range,
/// implements this alone.
pub trait Elem: Ring + Neg<Output = Self> {
    /// `(sin x, cos x)`, as [`Trig::sin_cos`].
    fn sin_cos(self) -> (Self, Self);

    /// `(sinh x, cosh x)`, as [`Trig::sinh_cosh`].
    fn sinh_cosh(self) -> (Self, Self);

    /// The square root, as [`Trig::sqrt`].
    #[must_use]
    fn sqrt(self) -> Self;

    /// The angle of `(x, y)` in `[-pi, pi]`, as [`Trig::atan2`].
    #[must_use]
    fn atan2(y: Self, x: Self) -> Self;
}

/// Each function is the ring's [`Trig`] one, called directly.
impl<T: Trig> Elem for T {
    #[inline]
    fn sin_cos(self) -> (Self, Self) {
        Trig::sin_cos(self)
    }
    #[inline]
    fn sinh_cosh(self) -> (Self, Self) {
        Trig::sinh_cosh(self)
    }
    #[inline]
    fn sqrt(self) -> Self {
        Trig::sqrt(self)
    }
    #[inline]
    fn atan2(y: Self, x: Self) -> Self {
        Trig::atan2(y, x)
    }
}

impl Trig for f64 {
    #[inline]
    fn sin_cos(self) -> (Self, Self) {
        crate::fmath::sin_cos(self)
    }
    #[inline]
    fn sinh_cosh(self) -> (Self, Self) {
        crate::fmath::sinh_cosh(self)
    }
    #[inline]
    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }
    #[inline]
    fn atan2(y: Self, x: Self) -> Self {
        crate::fmath::atan2(y, x)
    }
    #[inline]
    fn atan(self) -> Self {
        crate::fmath::atan(self)
    }
}

/// `-[lo, hi] = [-hi, -lo]`, exact.
impl Neg for Ivl {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.hi, -self.lo)
    }
}

impl Trig for Ivl {
    fn sin_cos(self) -> (Self, Self) {
        let unit = Ivl::new(-1.0, 1.0);
        if self.lo.is_nan() || self.hi.is_nan() || self.lo > self.hi {
            return (Ivl::whole(), Ivl::whole());
        }
        if !(self.lo.is_finite() && self.hi.is_finite()) {
            return (unit, unit);
        }
        // The critical points n pi/2 that may lie in [lo, hi].
        let q = |x: f64, up: bool| {
            let q = x / HALF_PI;
            let m = q.abs() * (4.0 * f64::EPSILON) + f64::MIN_POSITIVE;
            if up { (q + m).floor() } else { (q - m).ceil() }
        };
        let (n0, n1) = (q(self.lo, false), q(self.hi, true));
        if n1 - n0 >= 4.0 || n0.abs() > 4_503_599_627_370_496.0 {
            return (unit, unit);
        }
        let (sl, cl) = crate::fmath::sin_cos(self.lo);
        // a point's ends are one value: evaluated once (PF2982)
        let (sh, ch) = if self.hi == self.lo {
            (sl, cl)
        } else {
            crate::fmath::sin_cos(self.hi)
        };
        let mut s = wide(cmin(sl, sh), cmax(sl, sh));
        let mut c = wide(cmin(cl, ch), cmax(cl, ch));
        // At most four values of n: each as an integer, its residue mod 4 the extremum.
        let mut n = n0;
        while n <= n1 {
            #[allow(clippy::cast_possible_truncation)] // an integer, |n| <= 2^52 + 4
            match (n as i64).rem_euclid(4) {
                0 => c.hi = 1.0,
                1 => s.hi = 1.0,
                2 => c.lo = -1.0,
                _ => s.lo = -1.0,
            }
            n += 1.0;
        }
        let clamp = |i: Ivl| Ivl::new(i.lo.max(-1.0), i.hi.min(1.0));
        (clamp(s), clamp(c))
    }

    fn sinh_cosh(self) -> (Self, Self) {
        if self.lo.is_nan() || self.hi.is_nan() || self.lo > self.hi {
            return (Ivl::whole(), Ivl::whole());
        }
        let (sl, cl) = crate::fmath::sinh_cosh(self.lo);
        let (sh, ch) = if self.hi == self.lo {
            (sl, cl)
        } else {
            crate::fmath::sinh_cosh(self.hi)
        };
        let s = wide(sl, sh);
        let c = if self.lo >= 0.0 {
            wide(cl, ch)
        } else if self.hi <= 0.0 {
            wide(ch, cl)
        } else {
            wide(1.0, cmax(cl, ch))
        };
        (s, Ivl::new(c.lo.max(1.0), c.hi))
    }

    fn sqrt(self) -> Self {
        Ivl::sqrt(self)
    }

    fn atan2(y: Self, x: Self) -> Self {
        let whole = wide(-core::f64::consts::PI, core::f64::consts::PI);
        let ends = [y.lo, y.hi, x.lo, x.hi];
        if ends.iter().any(|e| e.is_nan()) {
            return whole;
        }
        // The cut (or the origin, when `x` holds zero too) is in the box.
        if y.lo <= 0.0 && 0.0 <= y.hi && x.lo <= 0.0 {
            return whole;
        }
        // A box off the origin and the cut: its angles run between those of two corners.
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for (cy, cx) in [(y.lo, x.lo), (y.lo, x.hi), (y.hi, x.lo), (y.hi, x.hi)] {
            let a = crate::fmath::atan2(cy, cx);
            lo = lo.min(a);
            hi = hi.max(a);
        }
        wide(lo, hi)
    }

    /// The ends' [`fmath::atan`](crate::fmath::atan) (it rises), padded by its rounding.
    fn atan(self) -> Self {
        if self.lo.is_nan() || self.hi.is_nan() || self.lo > self.hi {
            return Ivl::whole();
        }
        let (a, b) = (crate::fmath::atan(self.lo), crate::fmath::atan(self.hi));
        let pad = 2.0 * f64::EPSILON * a.abs().max(b.abs()) + f64::MIN_POSITIVE;
        Ivl::from(a).join_padded(Ivl::from(b), pad)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;

    fn holds(i: Ivl, x: f64) -> bool {
        i.lo <= x && x <= i.hi
    }

    #[test]
    fn f64_is_fmath() {
        for x in [0.0, -0.0, 1.0, -2.5, 1e6, 1e300] {
            assert_eq!(Trig::sin_cos(x), crate::fmath::sin_cos(x));
        }
        assert!(Trig::sin_cos(f64::NAN).0.is_nan());
    }

    /// `atan` is `fmath::atan` in `f64`; an interval's encloses its points' (PF1728).
    #[test]
    fn atan_is_fmath_and_encloses() {
        for x in [0.0, -0.0, 1.0, -2.5, 1e6, 1e300] {
            assert_eq!(Trig::atan(x).to_bits(), crate::fmath::atan(x).to_bits());
        }
        let mut r = Rng::new(11);
        for _ in 0..2000 {
            let a = r.next_signed_unit() * 20.0;
            let w = r.next_signed_unit().abs() * 8.0;
            let i = Trig::atan(Ivl::new(a, a + w));
            for k in 0..=16 {
                let x = (a + w * f64::from(k) / 16.0).min(a + w);
                assert!(holds(i, crate::fmath::atan(x)), "{a} {w} at {x}: {i:?}");
            }
        }
        let n = Trig::atan(Ivl::new(f64::NAN, 1.0));
        assert!(n.lo.is_infinite() || n.lo.is_nan());
    }

    #[test]
    fn enclosure_holds_samples_inside() {
        let mut r = Rng::new(7);
        for _ in 0..4000 {
            let a = r.next_signed_unit() * 20.0;
            let w = (r.next_signed_unit().abs() * 8.0)
                * if r.next_signed_unit() > 0.0 {
                    1.0
                } else {
                    1e-6
                };
            let i = Ivl::new(a, a + w);
            let (s, c) = Trig::sin_cos(i);
            assert!(s.lo >= -1.0 && s.hi <= 1.0 && c.lo >= -1.0 && c.hi <= 1.0);
            for k in 0..=16 {
                let x = a + w * f64::from(k) / 16.0;
                if x > i.hi {
                    continue;
                }
                let (sx, cx) = crate::fmath::sin_cos(x);
                assert!(holds(s, sx) && holds(c, cx), "{i:?} at {x}: {s:?} {c:?}");
            }
        }
    }

    #[test]
    fn extremes_are_caught_at_the_critical_points() {
        for n in -8_i32..=8 {
            let x = f64::from(n) * HALF_PI;
            for i in [Ivl::new(x.next_down(), x.next_up()), Ivl::from(x)] {
                let (s, c) = Trig::sin_cos(i);
                match n.rem_euclid(4) {
                    0 => assert_eq!(c.hi, 1.0),
                    1 => assert_eq!(s.hi, 1.0),
                    2 => assert_eq!(c.lo, -1.0),
                    _ => assert_eq!(s.lo, -1.0),
                }
            }
        }
        // A tight interval away from the critical points stays tight.
        let (s, c) = Trig::sin_cos(Ivl::new(0.5, 0.5 + 1e-9));
        assert!(s.hi - s.lo < 2e-9 && c.hi - c.lo < 2e-9);
    }

    #[test]
    fn ranged_ends_clip_join_gap() {
        assert_eq!(Ranged::ends(2.5), (2.5, 2.5));
        assert_eq!(Ranged::clip(2.5, 3.0, 4.0), 2.5);
        assert_eq!(Ranged::join(2.5, 2.5), 2.5);
        assert!(Ranged::join(2.5, 3.0).is_nan());
        assert!(<f64 as Ranged>::undefined().is_nan());
        // The pin's sum, rounding and all.
        assert_eq!(
            <f64 as Ranged>::gap(0.7 - 0.1, 0.1 - 0.3, 0.7, 0.3),
            (0.7 - 0.1) + (0.1 - 0.3)
        );
        let i = Ivl::new(-1.0, 5.0);
        assert_eq!(i.ends(), (-1.0, 5.0));
        assert_eq!(i.clip(0.0, 2.0), Ivl::new(0.0, 2.0));
        assert_eq!(i.join(Ivl::new(6.0, 7.0)), Ivl::new(-1.0, 7.0));
        assert_eq!(<Ivl as Ranged>::undefined(), Ivl::whole());
        // Exact however wide u is: here the two sums would hold zero.
        let u = Ivl::new(0.0, 1.0);
        let g = Ivl::gap(Ivl::from(1.0) - u, u - Ivl::from(0.0), 1.0, 0.0);
        assert!(g.lo <= 1.0 && 1.0 <= g.hi && g.hi - g.lo < 1e-15);
        let g = Ivl::gap(u, u, 0.7, 0.1);
        assert!(g.lo <= 0.6 && 0.6 <= g.hi && g.lo > 0.59);
    }

    #[test]
    fn hyperbolic_enclosures_hold_samples_inside() {
        assert_eq!(Trig::sinh_cosh(0.7), crate::fmath::sinh_cosh(0.7));
        let mut r = Rng::new(8);
        for _ in 0..4000 {
            let a = r.next_signed_unit() * 20.0;
            let w = r.next_signed_unit().abs() * if r.next_f64() > 0.5 { 8.0 } else { 1e-6 };
            let i = Ivl::new(a, a + w);
            let (s, c) = Trig::sinh_cosh(i);
            assert!(c.lo >= 1.0);
            for k in 0..=16 {
                let x = a + w * f64::from(k) / 16.0;
                if x > i.hi {
                    continue;
                }
                let (sx, cx) = crate::fmath::sinh_cosh(x);
                assert!(holds(s, sx) && holds(c, cx), "{i:?} at {x}: {s:?} {c:?}");
            }
        }
        // Across zero cosh reaches 1; a tight interval stays tight.
        let (_, c) = Trig::sinh_cosh(Ivl::new(-1.0, 2.0));
        assert_eq!(c.lo, 1.0);
        let (s, c) = Trig::sinh_cosh(Ivl::new(0.5, 0.5 + 1e-9));
        assert!(s.hi - s.lo < 3e-9 && c.hi - c.lo < 3e-9);
        let (s, c) = Trig::sinh_cosh(Ivl::new(f64::NAN, 1.0));
        assert_eq!((s, c), (Ivl::whole(), Ivl::whole()));
        let (s, _) = Trig::sinh_cosh(Ivl::new(1.0, f64::INFINITY));
        assert_eq!(s.hi, f64::INFINITY);
    }

    #[test]
    fn the_square_is_tight() {
        assert_eq!(Ranged::sqr(-3.0), 9.0);
        assert_eq!(
            Ivl::new(2.0, 3.0).sqr(),
            Ivl::new(2.0, 3.0) * Ivl::new(2.0, 3.0)
        );
        assert_eq!(Ivl::new(-3.0, -2.0).sqr(), Ivl::new(2.0, 3.0).sqr());
        let s = Ivl::new(-2.0, 3.0).sqr();
        assert!(s.lo == 0.0 && s.hi >= 9.0 && s.hi < 9.0 + 1e-14);
        let mut r = Rng::new(9);
        for _ in 0..2000 {
            let a = r.next_signed_unit() * 5.0;
            let i = Ivl::new(a, a + r.next_f64() * 4.0);
            let q = i.sqr();
            for k in 0..=8 {
                let x = i.lo + (i.hi - i.lo) * f64::from(k) / 8.0;
                if x <= i.hi {
                    assert!(holds(q, x * x), "{i:?} {x}");
                }
            }
        }
    }

    #[test]
    fn the_root_is_the_kind_s_own() {
        assert_eq!(Trig::sqrt(2.0f64).to_bits(), 2.0f64.sqrt().to_bits());
        assert!(Trig::sqrt(-1.0f64).is_nan());
        let i = Ivl::new(2.0, 9.0);
        assert_eq!(Trig::sqrt(i), i.sqrt());
        assert!(holds(Trig::sqrt(i), 2.0f64.sqrt()) && holds(Trig::sqrt(i), 3.0));
        assert_eq!(Trig::sqrt(Ivl::new(-2.0, -1.0)), Ivl::whole());
    }

    #[test]
    fn wide_and_odd_intervals() {
        let unit = Ivl::new(-1.0, 1.0);
        assert_eq!(Trig::sin_cos(Ivl::new(0.0, 7.0)), (unit, unit));
        assert_eq!(Trig::sin_cos(Ivl::new(1e300, 1e300)), (unit, unit));
        assert_eq!(Trig::sin_cos(Ivl::new(0.0, f64::INFINITY)), (unit, unit));
        assert_eq!(Trig::sin_cos(Ivl::new(f64::NAN, 1.0)).0, Ivl::whole());
        assert_eq!(-Ivl::new(1.0, 2.0), Ivl::new(-2.0, -1.0));
    }

    /// A one-variable forward dual `v + d·ε`: a ring of points with a derivative, which spans
    /// no range, so it implements [`Elem`] and not [`Ranged`] (research 79 SK0).
    #[derive(Clone, Copy, Debug, PartialEq)]
    struct Dual(f64, f64);

    impl core::ops::Add for Dual {
        type Output = Self;
        fn add(self, o: Self) -> Self {
            Dual(self.0 + o.0, self.1 + o.1)
        }
    }
    impl core::ops::Sub for Dual {
        type Output = Self;
        fn sub(self, o: Self) -> Self {
            Dual(self.0 - o.0, self.1 - o.1)
        }
    }
    impl core::ops::Mul for Dual {
        type Output = Self;
        fn mul(self, o: Self) -> Self {
            Dual(self.0 * o.0, self.0 * o.1 + self.1 * o.0)
        }
    }
    impl core::ops::Div for Dual {
        type Output = Self;
        fn div(self, o: Self) -> Self {
            Dual(self.0 / o.0, (self.1 * o.0 - self.0 * o.1) / (o.0 * o.0))
        }
    }
    impl Neg for Dual {
        type Output = Self;
        fn neg(self) -> Self {
            Dual(-self.0, -self.1)
        }
    }
    impl Ring for Dual {
        fn lift(d: f64) -> Self {
            Dual(d, 0.0)
        }
    }
    impl Elem for Dual {
        fn sin_cos(self) -> (Self, Self) {
            let (s, c) = Trig::sin_cos(self.0);
            (Dual(s, c * self.1), Dual(c, -s * self.1))
        }
        fn sinh_cosh(self) -> (Self, Self) {
            let (s, c) = Trig::sinh_cosh(self.0);
            (Dual(s, c * self.1), Dual(c, s * self.1))
        }
        fn sqrt(self) -> Self {
            let r = Trig::sqrt(self.0);
            Dual(r, self.1 / (2.0 * r))
        }
        fn atan2(y: Self, x: Self) -> Self {
            let r2 = x.0 * x.0 + y.0 * y.0;
            Dual(<f64 as Trig>::atan2(y.0, x.0), (x.0 * y.1 - y.0 * x.1) / r2)
        }
    }

    /// A residual written over the residual bound alone: the distance from the origin to the
    /// point at angle `t` on the ellipse `(a cos t, b sin t)`, plus that point's polar angle and
    /// a hyperbolic term, so all four functions are used.
    fn residual<T: Elem>(t: T, a: f64, b: f64) -> T {
        let (s, c) = t.sin_cos();
        let (x, y) = (T::lift(a) * c, T::lift(b) * s);
        let (sh, _) = (t * T::lift(0.1)).sinh_cosh();
        (x * x + y * y).sqrt() + T::atan2(y, x) - sh
    }

    #[test]
    fn a_dual_runs_a_residual_through_elem() {
        let (a, b) = (3.0, 2.0);
        for t in [0.1, 0.7, 1.3, -0.4] {
            let r = residual(Dual(t, 1.0), a, b);
            let (s, c) = crate::fmath::sin_cos(t);
            let rho = (a * a * c * c + b * b * s * s).sqrt();
            let value = rho + crate::fmath::atan2(b * s, a * c) - crate::fmath::sinh(0.1 * t);
            // d/dt: rho' = (b² − a²) s c / rho; atan2' = a b / (a² c² + b² s²); sinh' = 0.1 cosh.
            let slope = (b * b - a * a) * s * c / rho + a * b / (rho * rho)
                - 0.1 * crate::fmath::cosh(0.1 * t);
            assert!((r.0 - value).abs() < 1e-14, "{t}: {} vs {value}", r.0);
            assert!((r.1 - slope).abs() < 1e-13, "{t}: {} vs {slope}", r.1);
        }
    }

    #[test]
    fn trig_rings_run_the_residual_as_trig() {
        // f64 through `Elem` is the `Trig` evaluation, bit for bit.
        fn by_trig<T: Trig>(t: T, a: f64, b: f64) -> T {
            let (s, c) = Trig::sin_cos(t);
            let (x, y) = (T::lift(a) * c, T::lift(b) * s);
            let (sh, _) = Trig::sinh_cosh(t * T::lift(0.1));
            Trig::sqrt(x * x + y * y) + <T as Trig>::atan2(y, x) - sh
        }
        for t in [0.1, 0.7, 1.3, -0.4] {
            assert_eq!(
                residual(t, 3.0, 2.0).to_bits(),
                by_trig(t, 3.0, 2.0).to_bits()
            );
            let i = Ivl::new(t, t + 1e-3);
            assert_eq!(residual(i, 3.0, 2.0), by_trig(i, 3.0, 2.0));
            assert!(holds(residual(i, 3.0, 2.0), residual(t, 3.0, 2.0)));
        }
    }
}
