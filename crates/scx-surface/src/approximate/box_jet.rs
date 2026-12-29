// Written for solidcorex. Apache-2.0.
//! [`BoxJet`]: the partials to total order 3 of a function of `(u, v)`, each enclosed over a
//! box of them, so an evaluator written over a scalar ([`SurfaceFn::eval`]) gives in one run
//! the enclosures [`SurfaceFn::partials_over`] returns (77 "`FT7c` as built").
//!
//! The coefficient `(i, j)` encloses `F^(i,j) / (i! j!)` at every point of the box. Seeded
//! with the box itself as the constant term and slope one ([`BoxJet::variable`]), each
//! operation is the point formula (the truncated Cauchy product, a function's Taylor series
//! about the constant term composed with the rest) run on intervals: at any point of the box
//! the point's own coefficients lie in the operands', so by inclusion the result's hold the
//! point's. A function of one value takes its derivatives over the constant term's interval
//! ([`Trig`] on [`Ivl`]), which holds the value at every point. `atan2` is its value over the
//! box and, past it, the integral of `(x dy - y dx) / (x^2 + y^2)`, whole where the box may
//! hold the origin.
//!
//! [`Ranged`] is [`Jet2`]'s: the range is the constant term's, `clip` clips it and keeps the
//! rest, `join` is the hull, `gap` a constant, `undefined` the whole line. The pure partials
//! `(i, 0)` use only `(k, 0)` coefficients, so they are a [`Jet2`] in `u` run to order 3 with
//! `v` an interval, the enclosures the default jets gave before.
//!
//! [`SurfaceFn::eval`]: super::SurfaceFn::eval
//! [`SurfaceFn::partials_over`]: super::SurfaceFn::partials_over
//! [`Jet2`]: scx_num::jet::Jet2

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};

/// `F^(i,j) / (i! j!)` for `i + j < W`, each enclosed over a box (module docs): total order
/// `W - 1`, by default 3 (`partials_over`'s); order 4 for an offset's base (its normal's
/// partials to order 3 need the base's to order 4) and 2 at a box's centre.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BoxJet<const W: usize = 4> {
    /// `c[i][j]`, zero past `i + j >= W`.
    c: [[Ivl; W]; W],
}

/// The zero interval.
fn zero() -> Ivl {
    Ivl::from(0.0)
}

/// Exactly zero.
fn is_zero(x: Ivl) -> bool {
    x.lo == 0.0 && x.hi == 0.0
}

impl<const W: usize> BoxJet<W> {
    /// The total order held.
    const ORDER: usize = W - 1;

    /// The constant enclosed by `x`.
    fn constant(x: Ivl) -> Self {
        let mut c = [[zero(); W]; W];
        c[0][0] = x;
        Self { c }
    }

    /// The variable `u` (`axis` 0) or `v` (1) over `t`: slope one.
    pub(crate) fn variable(t: Ivl, axis: usize) -> Self {
        let mut out = Self::constant(t);
        if axis == 0 {
            out.c[1][0] = Ivl::from(1.0);
        } else {
            out.c[0][1] = Ivl::from(1.0);
        }
        out
    }

    /// The jet whose partial `(i, j)` is enclosed by `partial(i, j)` over the box, for every
    /// `i + j <= W - 1`: each coefficient that enclosure over `i! j!`. A source with a tighter
    /// enclosure of its partials than its formulas run on intervals give (a NURBS piece's
    /// centred Taylor form) seeds the jet with it; the operations after it hold by inclusion
    /// as from [`BoxJet::variable`].
    pub(crate) fn from_partials(mut partial: impl FnMut(usize, usize) -> Ivl) -> Self {
        let mut c = [[zero(); W]; W];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, o) in row.iter_mut().enumerate().take(W - i) {
                *o = partial(i, j) / Ivl::from(factorial(i) * factorial(j));
            }
        }
        Self { c }
    }

    /// The jet of a function of `u` alone whose `i`-th Taylor coefficient over the box is
    /// `c[i]`.
    pub(crate) fn along_u(c: [Ivl; W]) -> Self {
        let mut out = Self::constant(zero());
        for (row, x) in out.c.iter_mut().zip(c) {
            row[0] = x;
        }
        out
    }

    /// The jet of the same function with `u` and `v` changed over.
    pub(crate) fn swapped(self) -> Self {
        let mut out = self;
        for (i, row) in out.c.iter_mut().enumerate() {
            for (j, o) in row.iter_mut().enumerate() {
                *o = self.at(j, i);
            }
        }
        out
    }

    /// The coefficient `(i, j)`: zero past the array, where `i + j > ORDER` holds too.
    pub(crate) fn at(&self, i: usize, j: usize) -> Ivl {
        self.c
            .get(i)
            .and_then(|row| row.get(j))
            .copied()
            .unwrap_or_else(zero)
    }

    /// The largest `i` and the largest `j` of a coefficient `(i, j)` that is not an exact
    /// zero (`(0, 0)` for a jet of zeros): every coefficient past either is zero.
    fn reach(&self) -> (usize, usize) {
        // perf: a jet in both variables (an offset's, an in-volume image's) has both top pure
        // terms, so its reach is the whole jet after two tests, not every coefficient's
        // (sweep-fit-cost-4: the full scan cost an offset's fit 0.7% and an in-volume
        // image's 0.5%, release).
        let top = W - 1;
        if !is_zero(self.at(top, 0)) && !is_zero(self.at(0, top)) {
            return (top, top);
        }
        let mut out = (0, 0);
        for (i, row) in self.c.iter().enumerate() {
            for (j, x) in row.iter().enumerate().take(W - i) {
                if !is_zero(*x) {
                    out = (out.0.max(i), out.1.max(j));
                }
            }
        }
        out
    }

    /// The constant term.
    fn value(&self) -> Ivl {
        self.c[0][0]
    }

    /// The partials `F^(i,j)` of the coordinates of `x`, `i + j <= N`: whole past the order
    /// held.
    pub(crate) fn partials<const D: usize, const N: usize>(
        x: &[Self; D],
    ) -> SurfaceJet<[Ivl; D], N> {
        SurfaceJet::from_fn(|i, j| {
            if i + j > Self::ORDER {
                return [Ivl::whole(); D];
            }
            let scale = Ivl::from(factorial(i) * factorial(j));
            x.map(|x| x.at(i, j) * scale)
        })
    }

    /// The same function's jet to total order `V - 1`, its coefficients past `W - 1` whole.
    pub(crate) fn to_order<const V: usize>(self) -> BoxJet<V> {
        let mut c = [[zero(); V]; V];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, o) in row.iter_mut().enumerate().take(V - i) {
                *o = if i + j < W {
                    self.at(i, j)
                } else {
                    Ivl::whole()
                };
            }
        }
        BoxJet { c }
    }

    /// `∂/∂u` (`axis` 0) or `∂/∂v` (1) to total order `V - 1`, exact to order `W - 2`, its
    /// coefficients past that whole: `V = W - 1` keeps all it can.
    pub(crate) fn partial<const V: usize>(&self, axis: usize) -> BoxJet<V> {
        let mut c = [[zero(); V]; V];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, o) in row.iter_mut().enumerate().take(V - i) {
                let (from, k) = if axis == 0 {
                    ((i + 1, j), i + 1)
                } else {
                    ((i, j + 1), j + 1)
                };
                *o = if from.0 + from.1 < W {
                    self.at(from.0, from.1) * Ivl::from(k as f64)
                } else {
                    Ivl::whole()
                };
            }
        }
        BoxJet { c }
    }

    /// `Σ_k f[k] (self - self(0))^k`, `f[k]` an enclosure of the `k`-th Taylor coefficient
    /// of the function over the constant term.
    fn compose(self, f: [Ivl; W]) -> Self {
        let mut h = self;
        h.c[0][0] = zero();
        let mut out = Self::constant(f.last().copied().unwrap_or_else(zero));
        for &fk in f.iter().take(Self::ORDER).rev() {
            out = out * h;
            out.c[0][0] = out.c[0][0] + fk;
        }
        out
    }

    /// `1 / self`: whole past the value where it may hold zero.
    fn recip(self) -> Self {
        let a = self.value();
        let one = Ivl::from(1.0);
        let r = one / a;
        let mut f = [zero(); W];
        let mut g = r;
        for fk in &mut f {
            *fk = g;
            g = -(g * r);
        }
        self.compose(f)
    }

    /// `∂/∂u` (`axis` 0) or `∂/∂v` (1): exact to order `W - 2`, the top terms zero (unknown).
    fn derivative(&self, axis: usize) -> Self {
        let mut out = Self::constant(zero());
        for (i, row) in out.c.iter_mut().enumerate() {
            for (j, o) in row.iter_mut().enumerate().take(W - i) {
                let (from, k) = if axis == 0 {
                    ((i + 1, j), i + 1)
                } else {
                    ((i, j + 1), j + 1)
                };
                if from.0 + from.1 <= Self::ORDER {
                    *o = self.at(from.0, from.1) * Ivl::from(k as f64);
                }
            }
        }
        out
    }
}

/// `k!` for `k` up to 18, exact.
pub(crate) fn factorial(k: usize) -> f64 {
    (1..=k).fold(1.0, |acc, i| acc * i as f64)
}

/// The Taylor coefficients `f^(k) / k!`, `k < W`, of a function whose derivatives cycle
/// through `cycle` (`f^(k) = cycle[k % 4]`), its value `value`: `k = 0, 1` as they are, past
/// that times `1 / k!` (`1 / 2` exact, the rest enclosed).
fn taylor<const W: usize>(value: Ivl, cycle: [Ivl; 4]) -> [Ivl; W] {
    let mut f = [zero(); W];
    for (k, fk) in f.iter_mut().enumerate() {
        let d = cycle.get(k % 4).copied().unwrap_or(value);
        *fk = match k {
            0 | 1 => d,
            2 => d * Ivl::from(0.5),
            _ => d * (Ivl::from(1.0) / Ivl::from(factorial(k))),
        };
    }
    f
}

impl<const W: usize> Add for BoxJet<W> {
    type Output = Self;
    fn add(mut self, o: Self) -> Self {
        for (i, (row, orow)) in self.c.iter_mut().zip(&o.c).enumerate() {
            for (x, &y) in row.iter_mut().zip(orow).take(W - i) {
                *x = *x + y;
            }
        }
        self
    }
}

impl<const W: usize> Sub for BoxJet<W> {
    type Output = Self;
    fn sub(mut self, o: Self) -> Self {
        for (i, (row, orow)) in self.c.iter_mut().zip(&o.c).enumerate() {
            for (x, &y) in row.iter_mut().zip(orow).take(W - i) {
                *x = *x - y;
            }
        }
        self
    }
}

/// Exact: every coefficient negated.
impl<const W: usize> Neg for BoxJet<W> {
    type Output = Self;
    fn neg(mut self) -> Self {
        for row in &mut self.c {
            for x in row {
                *x = -*x;
            }
        }
        self
    }
}

impl<const W: usize> Mul for BoxJet<W> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        // Exact zeros (the variables' and constants' terms, `compose`'s constant term) are
        // skipped: their products are exact zeros, and the sums are the same. Each factor's
        // reach bounds the terms visited, in the same order: a jet in `u` alone (a path
        // motion's frame) or a constant meets the other in a few products, not every pair.
        let ((su, sv), (ou, ov)) = (self.reach(), o.reach());
        let mut c = [[zero(); W]; W];
        for (i, row) in c.iter_mut().enumerate() {
            for (j, out) in row.iter_mut().enumerate().take(W - i) {
                let mut s: Option<Ivl> = None;
                for a in i.saturating_sub(ou)..=i.min(su) {
                    for b in j.saturating_sub(ov)..=j.min(sv) {
                        let (x, y) = (self.at(a, b), o.at(i - a, j - b));
                        if is_zero(x) || is_zero(y) {
                            continue;
                        }
                        let t = x * y;
                        s = Some(s.map_or(t, |s| s + t));
                    }
                }
                *out = s.unwrap_or_else(zero);
            }
        }
        Self { c }
    }
}

impl<const W: usize> Div for BoxJet<W> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        // A constant divisor divides each coefficient.
        let constant = o.c.iter().enumerate().all(|(i, row)| {
            row.iter()
                .enumerate()
                .all(|(j, x)| i + j == 0 || *x == zero())
        });
        if constant {
            let d = o.value();
            let mut out = self;
            for (i, row) in out.c.iter_mut().enumerate() {
                for x in row.iter_mut().take(W - i) {
                    *x = *x / d;
                }
            }
            return out;
        }
        self * o.recip()
    }
}

impl<const W: usize> Ring for BoxJet<W> {
    fn lift(d: f64) -> Self {
        Self::constant(Ivl::from(d))
    }
}

/// [`Jet2`](scx_num::jet::Jet2)'s (module docs).
impl<const W: usize> Ranged for BoxJet<W> {
    fn constant_in(x: Ivl) -> Option<Self> {
        Some(Self::constant(x))
    }

    fn ends(self) -> (f64, f64) {
        self.value().ends()
    }

    fn clip(mut self, lo: f64, hi: f64) -> Self {
        self.c[0][0] = self.c[0][0].clip(lo, hi);
        self
    }

    fn join(mut self, other: Self) -> Self {
        for (row, orow) in self.c.iter_mut().zip(&other.c) {
            for (x, &y) in row.iter_mut().zip(orow) {
                *x = x.hull(y);
            }
        }
        self
    }

    fn undefined() -> Self {
        Self {
            c: [[Ivl::whole(); W]; W],
        }
    }

    fn gap(_right: Self, _left: Self, high: f64, low: f64) -> Self {
        Self::constant(Ivl::from(high) - Ivl::from(low))
    }

    /// The product, its value the tight square ([`Ranged::sqr`]).
    fn sqr(self) -> Self {
        let mut out = self * self;
        out.c[0][0] = self.value().sqr();
        out
    }
}

impl<const W: usize> Trig for BoxJet<W> {
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.value().sin_cos();
        // The derivatives of sine cycle s, c, -s, -c; of cosine c, -s, -c, s.
        let fs = taylor(s, [s, c, -s, -c]);
        let fc = taylor(c, [c, -s, -c, s]);
        (self.compose(fs), self.compose(fc))
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = self.value().sinh_cosh();
        let fs = taylor(s, [s, c, s, c]);
        let fc = taylor(c, [c, s, c, s]);
        (self.compose(fs), self.compose(fc))
    }

    /// The binomial series about the constant term: whole past the value where it may be
    /// zero.
    fn sqrt(self) -> Self {
        let a = self.value();
        let r = a.sqrt();
        let mut f = [zero(); W];
        let mut g = r;
        for (k, fk) in f.iter_mut().enumerate() {
            *fk = g;
            // binom(1/2, k + 1) / binom(1/2, k) = (1/2 - k) / (k + 1).
            g = g * (Ivl::from(0.5 - k as f64) / Ivl::from((k + 1) as f64)) / a;
        }
        let mut out = self.compose(f);
        out.c[0][0] = r;
        out
    }

    /// The binomial series of `x^(-1/2)` about the constant term: one composition, where
    /// the reciprocal of the root composes twice. Whole past the value where it may be zero.
    fn recip_sqrt(self) -> Self {
        let a = self.value();
        let r = Ivl::from(1.0) / a.sqrt();
        let mut f = [zero(); W];
        let mut g = r;
        for (k, fk) in f.iter_mut().enumerate() {
            *fk = g;
            // binom(-1/2, k + 1) / binom(-1/2, k) = (-1/2 - k) / (k + 1).
            g = g * (Ivl::from(-0.5 - k as f64) / Ivl::from((k + 1) as f64)) / a;
        }
        let mut out = self.compose(f);
        out.c[0][0] = r;
        out
    }

    fn atan2(y: Self, x: Self) -> Self {
        let value = <Ivl as Trig>::atan2(y.value(), x.value());
        let r2 = x.sqr() + y.sqr();
        let du = (x * y.derivative(0) - y * x.derivative(0)) / r2;
        let dv = (x * y.derivative(1) - y * x.derivative(1)) / r2;
        // c[i][j] from du's (i - 1, j) / i, or for i = 0 from dv's (0, j - 1) / j.
        let mut out = Self::constant(value);
        for (i, row) in out.c.iter_mut().enumerate() {
            for (j, o) in row.iter_mut().enumerate().take(W - i) {
                if i >= 1 {
                    *o = du.at(i - 1, j) / Ivl::from(i as f64);
                } else if j >= 1 {
                    *o = dv.at(0, j - 1) / Ivl::from(j as f64);
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests;
