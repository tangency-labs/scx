// Written for solidcorex. Apache-2.0.
//! [`Ser`]: a truncated Taylor series in one variable `sigma` whose coefficients are
//! intervals, each enclosing the coefficient at every point of a run of spine parameters;
//! and [`D1`], a value with its first partials in `u` and `v`, over any such ring.
//!
//! The coefficient `k` of a [`Ser`] encloses `f^(k)(t) / k!` for every `t` of the run (the
//! series about `t`, `sigma = t' - t`). Seeded so, every operation is the point formula
//! (the truncated Cauchy product; a function of one value its Taylor series about the
//! constant term composed with the rest) run on intervals, so by inclusion the result's
//! coefficients hold each point's. The reciprocal and the square root take their
//! derivatives over the constant term's interval, which holds the value at every point.
//!
//! [`Ranged`] is a jet's: the range is the constant term's, `clip` clips it, `join` is the
//! hull, `gap` a constant, `undefined` the whole line. The certificate never joins two
//! pieces (a NURBS support's box lies in one knot span, `super::super::station::in_piece`),
//! so a join only ever meets equal series.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::interval::{Ivl, cmax, cmin};
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};

use crate::blend::section::{RESTS, SHARE, WHOLE_AT};

/// The coefficients held: `sigma^0` to `sigma^5`. The cubic Hermite remainder reads the
/// fourth over a span, bounded from the ends' series and the last over the span (row
/// `BL7n-tm`).
pub(crate) const K: usize = 6;

/// A truncated series in `sigma` with interval coefficients (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ser {
    pub(super) c: [Ivl; K],
    /// The coefficients held: `c[n..]` are not taken (zero), and every operation keeps the
    /// fewer of its operands' (a series only needed to a lower order is run to it).
    n: usize,
}

fn zero() -> Ivl {
    Ivl::from(0.0)
}

impl Ser {
    /// The constant enclosed by `x`.
    pub(crate) fn constant(x: Ivl) -> Self {
        let mut c = [zero(); K];
        c[0] = x;
        Self { c, n: K }
    }

    /// The series of the given coefficients.
    pub(crate) const fn of(c: [Ivl; K]) -> Self {
        Self { c, n: K }
    }

    /// The number of coefficients held.
    pub(in crate::blend) fn order(&self) -> usize {
        self.n
    }

    /// The series held to `sigma^(n-1)` only (at most what it holds).
    pub(in crate::blend) fn to_order(mut self, n: usize) -> Self {
        self.n = self.n.min(n).max(1);
        for x in self.c.iter_mut().skip(self.n) {
            *x = zero();
        }
        self
    }

    /// The series of the derivative along `sigma`: coefficient `k` is `(k + 1)` times the
    /// series' coefficient `k + 1`, so it holds one coefficient fewer (the touch circle's
    /// `m'`, row `PF1092`: the pin takes the centre one order more for it).
    pub(super) fn derivative(self) -> Self {
        let mut c = [zero(); K];
        let n = self.n.saturating_sub(1).max(1);
        for (k, x) in c.iter_mut().enumerate().take(n) {
            *x = if k + 1 < self.n {
                Ivl::from((k + 1) as f64) * self.c.get(k + 1).copied().unwrap_or_else(zero)
            } else {
                Ivl::whole()
            };
        }
        Self { c, n }
    }

    /// The coefficient `k`: the whole line past those held.
    pub(crate) fn at(&self, k: usize) -> Ivl {
        if k < self.n {
            self.c.get(k).copied().unwrap_or_else(zero)
        } else {
            Ivl::whole()
        }
    }

    /// The constant term.
    pub(super) const fn value(&self) -> Ivl {
        self.c[0]
    }

    /// `Σ_k f[k] (self - self(0))^k`, `f[k]` an enclosure of the function's `k`-th Taylor
    /// coefficient over the constant term.
    fn compose(self, f: [Ivl; K]) -> Self {
        let mut h = self;
        h.c[0] = zero();
        // `h^k` starts at `sigma^k`: the terms from the order held on add nothing
        let m = self.n.clamp(1, K);
        let mut out = Self::constant(f.get(m - 1).copied().unwrap_or_else(Ivl::whole));
        for &fk in f.iter().take(m - 1).rev() {
            out = out * h;
            out.c[0] = out.c[0] + fk;
        }
        out
    }

    /// [`section::share`](crate::blend::section) of the series; `None` where it is none for certain, or
    /// under the rounding of 1 with all its coefficients. Its pieces join with four continuous
    /// derivatives, so where the run holds a joint the fifth is bounded by the hull of both pieces'.
    pub(super) fn share(self) -> Option<Self> {
        let x = self.scaled(Ivl::from(1.0 / WHOLE_AT));
        let v = x.value();
        if v.hi <= 0.0
            || x.c
                .iter()
                .take(x.n)
                .all(|c| -RESTS <= c.lo && c.hi <= RESTS)
        {
            return None;
        }
        // the Taylor coefficients of each piece the value may lie on
        let mut f: Option<[Ivl; K]> = None;
        let mut join = |g: [Ivl; K]| {
            f = Some(match f {
                None => g,
                Some(mut f) => {
                    for (a, b) in f.iter_mut().zip(g) {
                        *a = a.hull(b);
                    }
                    f
                }
            });
        };
        if v.lo <= RESTS {
            join([zero(); K]);
        }
        if v.hi > 1.0 {
            join(core::array::from_fn(|k| {
                Ivl::from(f64::from(u8::from(k == 0)))
            }));
        }
        let (lo, hi) = (cmax(v.lo, 0.0), cmin(v.hi, 1.0));
        if lo <= hi {
            let at = Ivl::new(lo, hi);
            // coefficient k: the sum over the powers p of a_p C(p, k) at^(p - k)
            join(core::array::from_fn(|k| {
                let mut sum = zero();
                for (&a, p) in SHARE.iter().zip(5_usize..10).rev() {
                    sum = sum * at + Ivl::from(a * scx_algo::bernstein::binomial(p, k));
                }
                (k..5).fold(sum, |x, _| x * at)
            }));
        }
        Some(x.compose(f?))
    }

    /// `1 / self`: whole where the value may hold zero.
    fn recip(self) -> Self {
        let r = Ivl::from(1.0) / self.value();
        let mut f = [r; K];
        let mut g = r;
        for fk in f.iter_mut().take(self.n).skip(1) {
            g = -(g * r);
            *fk = g;
        }
        self.compose(f)
    }

    /// The square root: the binomial series about the constant term, whole where it may be
    /// zero or below.
    pub(super) fn sqrt(self) -> Self {
        let a = self.value();
        if !(a.lo > 0.0) {
            return Self::undefined();
        }
        let r = a.sqrt();
        let mut f = [r; K];
        let mut g = r;
        for (k, fk) in f.iter_mut().take(self.n).skip(1).enumerate() {
            // binom(1/2, k + 1) / binom(1/2, k) = (1/2 - k) / (k + 1)
            g = g * (Ivl::from(0.5 - k as f64) / Ivl::from((k + 1) as f64)) / a;
            *fk = g;
        }
        let mut out = self.compose(f);
        out.c[0] = r;
        out
    }

    /// Multiply by a constant interval, skipping exact zeros as in the Cauchy product.
    /// A known constant (e.g. a Taylor coefficient) needs no series of its own.
    pub(super) fn scaled(mut self, d: Ivl) -> Self {
        if is_zero(d) {
            return Self {
                c: [zero(); K],
                n: self.n,
            };
        }
        for x in self.c.iter_mut().take(self.n) {
            *x = if is_zero(*x) { zero() } else { *x * d };
        }
        self
    }

    /// Every coefficient held is an exact zero: the series of a quantity that is zero at
    /// every point of the run (a partial in a variable it does not depend on).
    fn is_exact_zero(&self) -> bool {
        self.c.iter().take(self.n).all(|&x| is_zero(x))
    }

    /// `self + o`, exact where either is an exact zero series (the other as it is, to the
    /// fewer coefficients held): `x + 0 = x`, so no rounding is owed (row SD4).
    pub(super) fn plus(self, o: Self) -> Self {
        let n = self.n.min(o.n);
        if o.is_exact_zero() {
            self.to_order(n)
        } else if self.is_exact_zero() {
            o.to_order(n)
        } else {
            self + o
        }
    }

    /// The part common to `self` and `o`, two enclosures of one series, coefficient by
    /// coefficient; `None` where some two stand apart. An end that is not a number bounds nothing.
    pub(super) fn common(mut self, o: Self) -> Option<Self> {
        for (x, y) in self.c.iter_mut().zip(o.c).take(self.n.min(o.n)) {
            if x.hi < y.lo || y.hi < x.lo {
                return None;
            }
            *x = x.narrowed(y);
        }
        Some(self)
    }

    /// Every coefficient finite.
    pub(super) fn is_finite(&self) -> bool {
        self.c.iter().take(self.n).all(|x| x.is_finite())
    }

    /// The series whose derivative along `sigma` is `self` and whose constant term is `c0`:
    /// coefficient `k + 1` is `self[k] / (k + 1)`, so it holds one coefficient more.
    fn integral(self, c0: Ivl) -> Self {
        let n = (self.n + 1).min(K);
        let mut c = [zero(); K];
        c[0] = c0;
        for (k, x) in c.iter_mut().enumerate().take(n).skip(1) {
            *x = self.at(k - 1) / Ivl::from(k as f64);
        }
        Self { c, n }
    }
}

impl Add for Ser {
    type Output = Self;
    fn add(mut self, o: Self) -> Self {
        let n = self.n.min(o.n);
        for (x, y) in self.c.iter_mut().zip(o.c).take(n) {
            *x = *x + y;
        }
        self.to_order(n)
    }
}

impl Sub for Ser {
    type Output = Self;
    fn sub(mut self, o: Self) -> Self {
        let n = self.n.min(o.n);
        for (x, y) in self.c.iter_mut().zip(o.c).take(n) {
            *x = *x - y;
        }
        self.to_order(n)
    }
}

/// Exact: every coefficient negated.
impl Neg for Ser {
    type Output = Self;
    fn neg(mut self) -> Self {
        for x in &mut self.c {
            *x = -*x;
        }
        self
    }
}

impl Mul for Ser {
    type Output = Self;
    /// Each coefficient `k` sums `self[i] o[k - i]` for `i` up to `k`, skipping zero terms,
    /// as one rounded sum ([`fused`]), or term by term where an end is not finite.
    fn mul(self, o: Self) -> Self {
        let n = self.n.min(o.n);
        // by a constant (the de Boor steps' ratios, a lifted number): the one term per
        // coefficient, each product rounded outward
        for (a, b) in [(&self, &o), (&o, &self)] {
            if b.c.iter().take(n).skip(1).all(|&x| is_zero(x)) {
                return a.to_order(n).scaled(b.value());
            }
        }
        let mut c = [zero(); K];
        let (Some(fa), Some(fb)) = (Factor::of(&self.c, n), Factor::of(&o.c, n)) else {
            for (k, x) in c.iter_mut().enumerate().take(n) {
                *x = termwise(&self.c, &o.c, k);
            }
            return Self { c, n };
        };
        for (k, x) in c.iter_mut().enumerate().take(n) {
            *x = fused(&self.c, &o.c, &fa, &fb, k);
        }
        Self { c, n }
    }
}

/// The coefficient `k` of the product term by term: each product and each partial sum
/// rounded outward.
fn termwise(a: &[Ivl; K], b: &[Ivl; K], k: usize) -> Ivl {
    let mut s: Option<Ivl> = None;
    for (&x, &y) in a.iter().take(k + 1).zip(b.iter().take(k + 1).rev()) {
        if is_zero(x) || is_zero(y) {
            continue;
        }
        let t = x * y;
        s = Some(s.map_or(t, |s| s + t));
    }
    s.unwrap_or_else(zero)
}

fn is_zero(x: Ivl) -> bool {
    x.lo == 0.0 && x.hi == 0.0
}

/// Below this a factor's magnitude makes its term [`fused`]'s error term instead of a
/// product (an end next to zero is about 1e-300 from it, and its products are subnormal).
const TINY: f64 = 1.0e-150;

/// Each coefficient's magnitude, 0 for an exact zero (a term [`fused`] skips) and under
/// [`TINY`] for one next to zero.
struct Factor {
    mag: [f64; K],
}

impl Factor {
    /// `None` unless every coefficient of the first `n` is finite and in order.
    fn of(c: &[Ivl; K], n: usize) -> Option<Self> {
        let mut mag = [0.0; K];
        for (m, x) in mag.iter_mut().zip(c).take(n) {
            // each comparison fails for a NaN; with the order, both ends are finite
            if !(x.lo > f64::NEG_INFINITY && x.hi < f64::INFINITY && x.lo <= x.hi) {
                return None;
            }
            *m = x.lo.abs().max(x.hi.abs());
        }
        Some(Self { mag })
    }
}

/// The coefficient `k` of the product of finite ordered series as one sum rounded once:
/// the end products summed in round to nearest, then moved out by a bound on every
/// rounding made.
///
/// The bound: each of the `m` end products is within `u |p|` of its own value, `u = 2^-53`,
/// or `2^-1074` where it is subnormal, and the running sums of `m` such numbers are within
/// `(m - 1) u / (1 - (m - 1) u)` of their sum of magnitudes (Higham, Accuracy and Stability
/// of Numerical Algorithms, 4.2); `(m + 2) 2.3e-16` times the computed sum of magnitudes
/// (more than `2 (m + 2) u`) and `m 1e-300` hold both with the rounding of the bound itself to
/// spare, and [`Ivl::checked`] rounds the two ends' last subtraction and addition outward. A
/// term with a factor under [`TINY`] is not multiplied: its product is under `TINY` times the
/// larger factor's magnitude (1e-300 where both are under `TINY`), and that goes to the bound.
/// The end products' least and greatest are taken over all four (finite, so no NaN).
fn fused(a: &[Ivl; K], b: &[Ivl; K], fa: &Factor, fb: &Factor, k: usize) -> Ivl {
    let (mut lo, mut hi, mut size, mut small) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut m = 0_u32;
    let mut any = false;
    for i in 0..=k {
        let (Some(&x), Some(&y), Some(&mx), Some(&my)) =
            (a.get(i), b.get(k - i), fa.mag.get(i), fb.mag.get(k - i))
        else {
            continue;
        };
        if mx == 0.0 || my == 0.0 {
            continue;
        }
        any = true;
        if mx < TINY || my < TINY {
            let big = mx.max(my);
            small += if big < TINY { 1.0e-300 } else { big * TINY };
            continue;
        }
        let (p0, p1, p2, p3) = (x.lo * y.lo, x.lo * y.hi, x.hi * y.lo, x.hi * y.hi);
        // Factor::of proved the ends finite. No product is NaN, even on
        // overflow. Equal zeros of either sign add alike to the sums.
        let pl = cmin(cmin(p0, p1), cmin(p2, p3));
        let ph = cmax(cmax(p0, p1), cmax(p2, p3));
        lo += pl;
        hi += ph;
        size += pl.abs() + ph.abs();
        m += 1;
    }
    if !any {
        return zero();
    }
    let n = f64::from(m);
    let e = (n + 2.0) * 2.3e-16 * size + n * 1.0e-300 + small;
    let out = Ivl::checked(lo - e, hi + e);
    if out.lo > f64::NEG_INFINITY && out.hi < f64::INFINITY {
        out
    } else {
        termwise(a, b, k)
    }
}

impl Div for Ser {
    type Output = Self;
    #[allow(
        clippy::suspicious_arithmetic_impl,
        reason = "a quotient is the product by the reciprocal series"
    )]
    fn div(self, o: Self) -> Self {
        if o.c.iter().skip(1).all(|x| x.lo == 0.0 && x.hi == 0.0) {
            let d = o.value();
            return Self {
                c: self.c.map(|x| x / d),
                n: self.n.min(o.n),
            }
            .to_order(K);
        }
        self * o.recip()
    }
}

impl Ring for Ser {
    fn lift(d: f64) -> Self {
        Self::constant(Ivl::from(d))
    }

    /// The constant terms joined and padded as [`Ivl`] pads them, the others hulled: a
    /// constant padded in a series is as wide as in [`Ivl`] (the screw's `2 pi`).
    fn join_padded(self, other: Self, pad: f64) -> Self {
        let mut out = self.join(other);
        out.c[0] = self.value().join_padded(other.value(), pad);
        out
    }
}

/// The functions of one value (row PF1757), so a procedural support's definition
/// ([`crate::Procedural::eval`]) runs on the feet's series directly: each is its Taylor
/// series about the constant term composed with the rest ([`Ser::compose`]), its
/// coefficients taken over the constant term's interval, so by inclusion they hold each
/// point's. `sin`/`cos` and `sinh`/`cosh` cycle, the root is [`Ser::sqrt`], and the angle
/// `atan2(y, x)` is `atan2(y0, x0)` plus the integral of `(x y' - y x') / (x^2 + y^2)`.
impl Trig for Ser {
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.value().sin_cos();
        let (mut fs, mut fc) = ([zero(); K], [zero(); K]);
        let mut k_fact = 1.0;
        for (k, (fs, fc)) in fs.iter_mut().zip(&mut fc).enumerate() {
            if k > 0 {
                k_fact *= k as f64;
            }
            let (ds, dc) = match k % 4 {
                0 => (s, c),
                1 => (c, -s),
                2 => (-s, -c),
                _ => (-c, s),
            };
            // `k!` is exact for these orders
            *fs = ds / Ivl::from(k_fact);
            *fc = dc / Ivl::from(k_fact);
        }
        (self.compose(fs), self.compose(fc))
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = self.value().sinh_cosh();
        let (mut fs, mut fc) = ([zero(); K], [zero(); K]);
        let mut k_fact = 1.0;
        for (k, (fs, fc)) in fs.iter_mut().zip(&mut fc).enumerate() {
            if k > 0 {
                k_fact *= k as f64;
            }
            let (ds, dc) = if k % 2 == 0 { (s, c) } else { (c, s) };
            *fs = ds / Ivl::from(k_fact);
            *fc = dc / Ivl::from(k_fact);
        }
        (self.compose(fs), self.compose(fc))
    }

    fn sqrt(self) -> Self {
        Ser::sqrt(self)
    }

    fn atan2(y: Self, x: Self) -> Self {
        let r2 = x.sqr() + y.sqr();
        let slope = (x * y.derivative() - y * x.derivative()) / r2;
        let n = x.n.min(y.n);
        slope
            .integral(<Ivl as Trig>::atan2(y.value(), x.value()))
            .to_order(n)
    }
}

impl Ranged for Ser {
    fn constant_in(x: Ivl) -> Option<Self> {
        Some(Self::constant(x))
    }

    fn ends(self) -> (f64, f64) {
        self.value().ends()
    }

    fn clip(mut self, lo: f64, hi: f64) -> Self {
        self.c[0] = self.c[0].clip(lo, hi);
        self
    }

    fn join(mut self, other: Self) -> Self {
        let n = self.n.min(other.n);
        for (x, y) in self.c.iter_mut().zip(other.c).take(n) {
            *x = x.hull(y);
        }
        self.to_order(n)
    }

    fn undefined() -> Self {
        Self {
            c: [Ivl::whole(); K],
            n: K,
        }
    }

    fn gap(_right: Self, _left: Self, high: f64, low: f64) -> Self {
        Self::constant(Ivl::from(high) - Ivl::from(low))
    }

    fn sqr(self) -> Self {
        let mut out = self * self;
        out.c[0] = self.value().sqr();
        out
    }
}

/// A value with its first partials in `u` and `v`: forward differentiation over `T`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct D1<T> {
    pub(super) f: T,
    pub(super) u: T,
    pub(super) v: T,
}

impl<T: Ring> D1<T> {
    /// The variable `u` (`axis` 0) or `v` (1) at `x`: slope one.
    pub(super) fn variable(x: T, axis: usize) -> Self {
        let (zero, one) = (T::lift(0.0), T::lift(1.0));
        if axis == 0 {
            Self {
                f: x,
                u: one,
                v: zero,
            }
        } else {
            Self {
                f: x,
                u: zero,
                v: one,
            }
        }
    }
}

impl<T: Ring> Add for D1<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            f: self.f + o.f,
            u: self.u + o.u,
            v: self.v + o.v,
        }
    }
}

impl<T: Ring> Sub for D1<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            f: self.f - o.f,
            u: self.u - o.u,
            v: self.v - o.v,
        }
    }
}

impl<T: Ring + Neg<Output = T>> Neg for D1<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            f: -self.f,
            u: -self.u,
            v: -self.v,
        }
    }
}

impl<T: Ring> Mul for D1<T> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            f: self.f * o.f,
            u: self.f * o.u + self.u * o.f,
            v: self.f * o.v + self.v * o.f,
        }
    }
}

impl<T: Ring> Div for D1<T> {
    type Output = Self;
    /// By the one reciprocal of `o`'s value, which the three quotients share.
    #[allow(
        clippy::suspicious_arithmetic_impl,
        reason = "a quotient is the product by the reciprocal"
    )]
    fn div(self, o: Self) -> Self {
        let r = T::lift(1.0) / o.f;
        let q = self.f * r;
        Self {
            f: q,
            u: (self.u - q * o.u) * r,
            v: (self.v - q * o.v) * r,
        }
    }
}

impl<T: Ring> Ring for D1<T> {
    fn lift(d: f64) -> Self {
        Self {
            f: T::lift(d),
            u: T::lift(0.0),
            v: T::lift(0.0),
        }
    }
}

impl<T: Ranged> Ranged for D1<T> {
    fn constant_in(x: Ivl) -> Option<Self> {
        Some(Self {
            f: T::constant_in(x)?,
            u: T::lift(0.0),
            v: T::lift(0.0),
        })
    }

    fn ends(self) -> (f64, f64) {
        self.f.ends()
    }

    fn clip(mut self, lo: f64, hi: f64) -> Self {
        self.f = self.f.clip(lo, hi);
        self
    }

    fn join(self, other: Self) -> Self {
        Self {
            f: self.f.join(other.f),
            u: self.u.join(other.u),
            v: self.v.join(other.v),
        }
    }

    fn undefined() -> Self {
        Self {
            f: T::undefined(),
            u: T::undefined(),
            v: T::undefined(),
        }
    }

    fn gap(right: Self, left: Self, high: f64, low: f64) -> Self {
        Self {
            f: T::gap(right.f, left.f, high, low),
            u: T::lift(0.0),
            v: T::lift(0.0),
        }
    }

    fn sqr(self) -> Self {
        let two = T::lift(2.0);
        Self {
            f: self.f.sqr(),
            u: two * self.f * self.u,
            v: two * self.f * self.v,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::expansion::Expansion;

    /// Every retained order must use the same Taylor factors, including
    /// where the last input coefficient is still unknown in the feet solve.
    #[test]
    fn short_series_use_the_same_factors() {
        let a = Ivl::new(1.75, 2.25);
        let r = Ivl::from(1.0) / a;
        let mut inv = [r; K];
        let mut root = [a.sqrt(); K];
        for k in 1..K {
            inv[k] = -(inv[k - 1] * r);
            root[k] = root[k - 1] * (Ivl::from(1.5 - k as f64) / Ivl::from(k as f64)) / a;
        }
        for n in 1..=K {
            let x =
                Ser::of([a, Ivl::from(-0.5), zero(), Ivl::from(0.25), zero(), zero()]).to_order(n);
            assert_eq!(x.recip(), x.compose(inv));
            let mut expected = x.compose(root);
            expected.c[0] = a.sqrt();
            assert_eq!(x.sqrt(), expected);
            assert_eq!(x.scaled(zero()), Ser::constant(zero()).to_order(n));
        }
    }

    /// Two enclosures of one series meet term by term over the orders both hold, the rest the
    /// first's; where one term of theirs has no value in common, the series have none.
    #[test]
    fn the_common_part_of_two_series_is_term_by_term() {
        let x = |lo: f64, hi: f64| Ivl::new(lo, hi);
        let a = Ser::of([
            x(0.0, 2.0),
            x(1.0, 3.0),
            x(-1.0, 1.0),
            zero(),
            zero(),
            zero(),
        ]);
        let b = Ser::of([
            x(1.0, 4.0),
            x(0.0, 1.0),
            x(2.0, 3.0),
            zero(),
            zero(),
            zero(),
        ]);
        let c = a.common(b.to_order(2)).unwrap();
        assert_eq!(
            [c.c[0], c.c[1], c.c[2]],
            [x(1.0, 2.0), x(1.0, 1.0), x(-1.0, 1.0)]
        );
        assert!(a.common(b).is_none(), "the third terms stand apart");
        assert!(b.common(a).is_none());
    }

    /// `sqrt(1 + s)` and `1 / (2 + s)` against their closed series at a point.
    #[test]
    fn series_match_closed_forms() {
        let s = Ser::of(core::array::from_fn(|k| {
            if k < 2 { Ivl::from(1.0) } else { zero() }
        }));
        let r = s.sqrt();
        let want = [1.0, 0.5, -0.125, 0.0625, -0.039_062_5, 0.027_343_75];
        for (k, &w) in want.iter().enumerate() {
            let c = r.at(k);
            assert!(c.lo <= w && w <= c.hi && c.hi - c.lo < 1e-14, "{k}: {c:?}");
        }
        let q = Ser::lift(1.0) / (Ser::lift(1.0) + s);
        let want = [0.5, -0.25, 0.125, -0.0625, 0.031_25, -0.015_625];
        for (k, &w) in want.iter().enumerate() {
            let c = q.at(k);
            assert!(c.lo <= w && w <= c.hi, "{k}: {c:?}");
        }
    }

    /// The series `x0 + sigma` (to every order held).
    fn line(x0: Ivl) -> Ser {
        Ser::of(core::array::from_fn(|k| match k {
            0 => x0,
            1 => Ivl::from(1.0),
            _ => zero(),
        }))
    }

    /// `f`'s coefficient `k` holds `want`, within `tol` wide.
    fn holds(f: Ser, k: usize, want: f64, tol: f64) {
        let c = f.at(k);
        assert!(
            c.lo <= want + 1e-15 && want - 1e-15 <= c.hi && c.hi - c.lo <= tol,
            "{k}: {c:?} against {want}"
        );
    }

    /// The functions of one value (row PF1757) against their closed Taylor coefficients at
    /// a point, and over an interval each coefficient holds the points'.
    #[test]
    fn functions_match_closed_forms_and_enclose() {
        let x0 = 0.3_f64;
        let (s, c) = Trig::sin_cos(line(Ivl::from(x0)));
        let (sh, ch) = Trig::sinh_cosh(line(Ivl::from(x0)));
        let (sn, cs) = scx_num::fmath::sin_cos(x0);
        let (shn, chn) = scx_num::fmath::sinh_cosh(x0);
        let mut fact = 1.0;
        for k in 0..K {
            if k > 0 {
                fact *= k as f64;
            }
            let (ds, dc) = match k % 4 {
                0 => (sn, cs),
                1 => (cs, -sn),
                2 => (-sn, -cs),
                _ => (-cs, sn),
            };
            holds(s, k, ds / fact, 1e-14);
            holds(c, k, dc / fact, 1e-14);
            let (dh, dch) = if k % 2 == 0 { (shn, chn) } else { (chn, shn) };
            holds(sh, k, dh / fact, 1e-14);
            holds(ch, k, dch / fact, 1e-14);
        }
        // atan2(0.5 + sigma, 1) = atan(0.5 + sigma): 1 / (1 + x^2), then -x / (1 + x^2)^2,
        // then (3 x^2 - 1) / (3 (1 + x^2)^3)
        let a = Ser::atan2(line(Ivl::from(0.5)), Ser::lift(1.0));
        holds(a, 0, scx_num::fmath::atan(0.5), 1e-15);
        holds(a, 1, 0.8, 1e-14);
        holds(a, 2, -0.32, 1e-14);
        holds(a, 3, -0.25 / (3.0 * 1.953_125), 1e-14);
        assert_eq!(a.order(), K);
        // over x0 in [0.2, 0.4]: each coefficient holds the series' at points of it
        let wide = Ivl::new(0.2, 0.4);
        let over = |x: Ivl| {
            let (s, c) = Trig::sin_cos(line(x));
            let r = Trig::sqrt(line(x) * line(x) + Ser::lift(1.0));
            s * r + Ser::atan2(line(x), c + Ser::lift(2.0))
        };
        let w = over(wide);
        for i in 0..=8 {
            let p = over(Ivl::from(0.2 + 0.025 * f64::from(i)));
            for k in 0..K {
                // the point's coefficient (in its narrow enclosure, within rounding of the
                // truth) lies in the box's
                let (pk, wk) = (p.at(k), w.at(k));
                let mid = 0.5 * (pk.lo + pk.hi);
                let slack = 1e-12 * (1.0 + mid.abs());
                assert!(
                    pk.hi - pk.lo <= slack && wk.lo - slack <= mid && mid <= wk.hi + slack,
                    "{i} {k}: {pk:?} {wk:?}"
                );
            }
        }
    }

    /// The exact least (`hi` false) or greatest of `x y` over the two intervals: at one of
    /// the four end products.
    fn corner(x: Ivl, y: Ivl, hi: bool) -> Expansion {
        let ps = [x.lo, x.hi]
            .into_iter()
            .flat_map(|a| [y.lo, y.hi].map(move |b| Expansion::of(a).mul(&Expansion::of(b))));
        ps.reduce(|best, p| {
            let d = p.sub(&best).sign();
            if (hi && d > 0) || (!hi && d < 0) {
                p
            } else {
                best
            }
        })
        .unwrap_or_default()
    }

    /// Every product coefficient holds the exact range of its sum of products (the exact
    /// least and greatest, summed without rounding), over random pairs with exact zeros,
    /// points, narrow, wide, large and tiny coefficients (next to zero), of either sign.
    #[test]
    fn the_product_holds_the_exact_range() {
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        let mut coeff = || {
            let r = next();
            let u = (next() >> 11) as f64 / (1u64 << 53) as f64;
            let x = if r & 1 == 0 {
                4.0 * u - 1.0
            } else {
                1.0 - 4.0 * u
            };
            match (r >> 1) % 7 {
                0 => zero(),
                1 => Ivl::from(x),
                2 => Ivl::new(x, x + 1e-12 * u),
                3 => Ivl::new(x - u, x + 2.0 * u),
                4 => Ivl::new(-1e-300 * u, 1e-299 * u),
                5 => Ivl::new(1e150 * x, 1e150 * x + 1e140 * u),
                _ => Ivl::new(1e-290 * u, 2e-290),
            }
        };
        for t in 0..20_000 {
            let a = Ser::of(core::array::from_fn(|_| coeff()));
            // every fourth a constant, the product's scaling path
            let b = Ser::of(core::array::from_fn(|k| {
                if t % 4 == 0 && k > 0 { zero() } else { coeff() }
            }));
            let c = a * b;
            for k in 0..K {
                let (mut lo, mut hi) = (Expansion::default(), Expansion::default());
                for i in 0..=k {
                    lo = lo.add(&corner(a.at(i), b.at(k - i), false));
                    hi = hi.add(&corner(a.at(i), b.at(k - i), true));
                }
                let got = c.at(k);
                assert!(
                    lo.sub(&Expansion::of(got.lo)).sign() >= 0
                        && Expansion::of(got.hi).sub(&hi).sign() >= 0,
                    "{k}: {got:?} for {a:?} {b:?}"
                );
            }
        }
    }
}
