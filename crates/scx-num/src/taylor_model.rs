// Moved from solidcore `solidcore/crates/solidcore/src/blend/fillet_section/taylor_model.rs` at
// commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Not upstream (#14405). A [`Tm`] encloses a
// function `f` on `T = [-1, 1]`: for every t in T there are numbers `c_j` in [`Tm::c`] and `e`
// in [`Tm::rem`] with `f(t) = sum_j c_j t^j + e`. Every operation's result encloses the
// operation on any functions its operands enclose, by construction: - **Sum, difference.**
// Coefficient by coefficient, the remainders added. - **Product.** The coefficients' products
// to degree [`TM_DEG`]; each product term of a higher degree n is bounded over T (`t^n` lies
// in `[-1, 1]`, or in `[0, 1]` for even n) into the remainder, as are the remainders times the
// other factor's polynomial bounded over T, and the remainders' product. - **Reciprocal.**
// `q`, the Taylor polynomial of `1 / f` at `t = 0` from the coefficients' middles (any
// polynomial would do), and the exact identity `1 / f = q + (1 - f q) / f`: the remainder is
// `1 - f q`, a Taylor model whose polynomial part cancels to rounding, bounded over T and
// divided by f's range there, which must exclude 0. - **Square root.** `S`, the Taylor
// polynomial of `sqrt(f)` at `t = 0` from the middles, and `sqrt(f) = S + (f - S^2) /
// (sqrt(f) + S)`, both bounded over T; f's range must be positive (otherwise the result is
// the square roots of its range's non-negative part, as [`Ivl::sqrt`], a constant).
// Changes: `Ivl` from `crate::interval`, `GnScalar` from `crate::series`, `Ring` and
// `TayScalar` from `crate::ring` (moved down from `tay.rs`), `sqrt` from `crate::vector3d`.
// Results unchanged bit for bit.
//! Taylor models in one variable for the G^n certificate: a function of `t` on `[-1, 1]`
//! enclosed as a polynomial with interval coefficients plus an interval remainder. A
//! quantity built from several functions of one parameter (the ball's radii from its rails
//! and its centre, all moving along s) keeps their correlation, where intervals over the
//! whole range lose it at every operation.
//!
//! Not upstream (#14405). A [`Tm`] encloses a function `f` on `T = [-1, 1]`: for every t in
//! T there are numbers `c_j` in [`Tm::c`] and `e` in [`Tm::rem`] with
//! `f(t) = sum_j c_j t^j + e`. Every operation's result encloses the operation on any
//! functions its operands enclose, by construction:
//! - **Sum, difference.** Coefficient by coefficient, the remainders added.
//! - **Product.** The coefficients' products to degree [`TM_DEG`]; each product term of a
//!   higher degree n is bounded over T (`t^n` lies in `[-1, 1]`, or in `[0, 1]` for even
//!   n) into the remainder, as are the remainders times the other factor's polynomial
//!   bounded over T, and the remainders' product.
//! - **Reciprocal.** `q`, the Taylor polynomial of `1 / f` at `t = 0` from the
//!   coefficients' middles (any polynomial would do), and the exact identity
//!   `1 / f = q + (1 - f q) / f`: the remainder is `1 - f q`, a Taylor model whose
//!   polynomial part cancels to rounding, bounded over T and divided by f's range there,
//!   which must exclude 0.
//! - **Square root.** `S`, the Taylor polynomial of `sqrt(f)` at `t = 0` from the middles,
//!   and `sqrt(f) = S + (f - S^2) / (sqrt(f) + S)`, both bounded over T; f's range must be
//!   positive (otherwise the result is the square roots of its range's non-negative part,
//!   as [`Ivl::sqrt`], a constant).
//!
//! Every coefficient and remainder is an [`Ivl`], rounded outward, so the arithmetic of
//! the coefficients needs no rounding analysis of its own. A coefficient that is exactly 0
//! is skipped in products and sums (its exact contribution is 0), which keeps a model of a
//! polynomial free of the `1e-300` an interval product of zeros would add.
//!
//! The certificate's series are `Tay`s (solidcore's `blend::fillet_section::tay`) over this ring: for s in a piece
//! `[m - delta, m + delta]`, `t = (s - m) / delta`, each Taylor coefficient of a function of
//! s is a [`Tm`] in t.
//!
//! [`TmN`] holds `N` coefficients (degree `N - 1`, at most [`TM_MAX`]): the arc's rows take
//! [`Tm`] (degree [`TM_DEG`]); the feet's enclosure over a piece
//! (solidcore's `blend::fillet_section::feet_tm`) takes a lower degree, its series being many more operations.

use core::ops::{Add, Div, Mul, Sub};

use crate::interval::Ivl;
use crate::ring::{Ring, TayScalar};
use crate::series::GnScalar;

/// The degree of a [`Tm`]'s polynomial.
pub const TM_DEG: usize = 10;
/// The most coefficients a [`TmN`] holds.
pub const TM_MAX: usize = 16;
/// The most coefficients of a product before truncation.
const FULL: usize = 2 * TM_MAX - 1;

const ZERO: Ivl = Ivl::new(0.0, 0.0);

/// Whether an interval is exactly 0.
#[inline]
fn is_zero(x: Ivl) -> bool {
    x.lo == 0.0 && x.hi == 0.0
}

/// The range of `t^j` over `[-1, 1]`.
#[inline]
fn power_range(j: usize) -> Ivl {
    if j == 0 {
        Ivl::from(1.0)
    } else if j % 2 == 1 {
        Ivl::new(-1.0, 1.0)
    } else {
        Ivl::new(0.0, 1.0)
    }
}

/// `a + b`, exact where either is exactly 0.
#[inline]
fn add0(a: Ivl, b: Ivl) -> Ivl {
    if is_zero(a) {
        b
    } else if is_zero(b) {
        a
    } else {
        a + b
    }
}

/// `-b`, exact.
#[inline]
fn neg(b: Ivl) -> Ivl {
    Ivl::new(-b.hi, -b.lo)
}

/// `a - b`, exact where either is exactly 0.
#[inline]
fn sub0(a: Ivl, b: Ivl) -> Ivl {
    if is_zero(b) {
        a
    } else if is_zero(a) {
        neg(b)
    } else {
        a - b
    }
}

/// `a * b`, exactly 0 where either is exactly 0 (any real number times 0, also one of an
/// unbounded interval).
#[inline]
fn mul0(a: Ivl, b: Ivl) -> Ivl {
    if is_zero(a) || is_zero(b) {
        ZERO
    } else {
        a * b
    }
}

/// `x`, or the whole line where its ends are out of order: no interval, as a remainder given so
/// makes it, but its ends can pass a test of a range one by one.
fn in_order(x: Ivl) -> Ivl {
    if x.lo <= x.hi { x } else { Ivl::whole() }
}

/// A Taylor model in t on `[-1, 1]` with `N` coefficients, `N <= TM_MAX` (see the
/// [module](self) for what it encloses). Past [`TM_MAX`] a product is the whole line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TmN<const N: usize> {
    /// The coefficients of `t^0 ..= t^(N - 1)`.
    pub c: [Ivl; N],
    /// The remainder.
    pub rem: Ivl,
}

/// The arc's rows' Taylor model, of degree [`TM_DEG`].
pub type Tm = TmN<{ TM_DEG + 1 }>;

impl<const N: usize> TmN<N> {
    /// The constant `x` (the remainder where there is no coefficient, `N = 0`).
    #[must_use]
    pub fn constant(x: Ivl) -> Self {
        let none = Self {
            c: [ZERO; N],
            rem: ZERO,
        };
        none.add_ivl(x)
    }

    /// Any function at all (the remainder is the whole line).
    #[must_use]
    pub fn whole() -> Self {
        Self {
            c: [ZERO; N],
            rem: Ivl::whole(),
        }
    }

    /// The cubic Bernstein polynomial with control intervals `[a, b, c, d]` on `[0, 1]`,
    /// reparameterized at `u = (1 + t) / 2` for `t ∈ [-1, 1]`.
    ///
    /// For `N >= 4` there is no truncation (`rem` is zero) and only the interval rounding of
    /// the four power-basis coefficients enters; for `N < 4` higher powers are enclosed in
    /// `rem` via [`Self::from_poly`].
    #[must_use]
    pub fn from_cubic_bernstein([a, b, c, d]: [Ivl; 4]) -> Self {
        let three = Ivl::from(3.0);
        let eighth = Ivl::from(0.125);
        Self::from_poly(
            &[
                (a + d + (b + c) * three) * eighth,
                (d - a + c - b) * three * eighth,
                (a - b + d - c) * three * eighth,
                (d - a + (b - c) * three) * eighth,
            ],
            ZERO,
        )
    }

    /// The polynomial `sum_j coeffs[j] t^j` plus `rem`: the terms past [`TM_DEG`] bounded
    /// over `[-1, 1]` into the remainder.
    #[must_use]
    pub fn from_poly(coeffs: &[Ivl], rem: Ivl) -> Self {
        let mut c = [ZERO; N];
        let mut rem = rem;
        for (j, &x) in coeffs.iter().enumerate() {
            match c.get_mut(j) {
                Some(cj) => *cj = x,
                None => rem = add0(rem, mul0(x, power_range(j))),
            }
        }
        Self { c, rem }
    }

    /// The polynomial whose coefficients are the numbers `p` (exact points).
    fn points(p: &[f64; N]) -> Self {
        Self {
            c: p.map(Ivl::from),
            rem: ZERO,
        }
    }

    /// The polynomial whose coefficients are the numbers `p` (exact points; those past
    /// `N` bounded over `[-1, 1]` into the remainder).
    #[must_use]
    pub fn from_points(p: &[f64]) -> Self {
        let mut c = [ZERO; N];
        let mut rem = ZERO;
        for (j, &x) in p.iter().enumerate() {
            match c.get_mut(j) {
                Some(cj) => *cj = Ivl::from(x),
                None => rem = add0(rem, mul0(Ivl::from(x), power_range(j))),
            }
        }
        Self { c, rem }
    }

    /// The polynomial of the coefficients' middles (exact points), no remainder: one
    /// function close to every one this encloses.
    #[must_use]
    pub fn mid_poly(&self) -> Self {
        Self {
            c: self
                .c
                .map(|x| if is_zero(x) { ZERO } else { Ivl::from(x.mid()) }),
            rem: ZERO,
        }
    }

    /// This with `r` added to its remainder.
    #[must_use]
    pub fn with_rem(self, r: Ivl) -> Self {
        Self {
            c: self.c,
            rem: add0(self.rem, r),
        }
    }

    /// Each coefficient and the remainder times the number range `x`.
    #[must_use]
    pub fn scale(self, x: Ivl) -> Self {
        Self {
            c: self.c.map(|ci| mul0(ci, x)),
            rem: mul0(self.rem, x),
        }
    }

    /// This plus the number range `x`: on the constant coefficient, or on the remainder where
    /// there is none (`N = 0`).
    #[must_use]
    pub fn add_ivl(mut self, x: Ivl) -> Self {
        let at = self.c.first_mut().unwrap_or(&mut self.rem);
        *at = add0(*at, x);
        self
    }

    /// The polynomial's range over `[-1, 1]`, bounded term by term.
    #[must_use]
    pub fn poly_range(&self) -> Ivl {
        let mut r = ZERO;
        for (j, &cj) in self.c.iter().enumerate() {
            r = add0(r, mul0(cj, power_range(j)));
        }
        r
    }

    /// The range over `[-1, 1]`: the polynomial's, bounded term by term, plus the
    /// remainder.
    #[must_use]
    pub fn range(&self) -> Ivl {
        add0(self.poly_range(), self.rem)
    }

    /// The enclosure at one `t` in `[-1, 1]`: `sum_j c_j t^j + rem`.
    #[must_use]
    pub fn at(&self, t: f64) -> Ivl {
        let mut r = ZERO;
        let mut pow = Ivl::from(1.0);
        for (j, &cj) in self.c.iter().enumerate() {
            if j > 0 {
                pow = pow * Ivl::from(t);
            }
            r = add0(r, mul0(cj, pow));
        }
        add0(r, self.rem)
    }

    /// The coefficients' middles, with the constant's replaced by `fallback` where it is
    /// not a usable expansion value (`ok` false on it).
    fn middles(&self, fallback: f64, ok: impl Fn(f64) -> bool) -> [f64; N] {
        let mut m = self.c.map(Ivl::mid);
        if let Some(m0) = m.first_mut()
            && !ok(*m0)
        {
            *m0 = fallback;
        }
        m
    }

    /// `1 / f`: the whole line where f's range over `[-1, 1]` holds 0, and the constant `1 / range`
    /// where that has no end on one side or a coefficient of the expansion is past the largest
    /// double: no polynomial's remainder is bounded there, and its coefficients need be no numbers.
    #[must_use]
    pub fn recip(self) -> Self {
        let r = self.range();
        let excludes_zero = r.lo > 0.0 || r.hi < 0.0;
        if !excludes_zero {
            return Self::whole();
        }
        if !(r.lo.is_finite() && r.hi.is_finite()) {
            return Self::constant(Ivl::from(1.0) / r);
        }
        // q: the Taylor polynomial of 1 / p at t = 0, p the coefficients' middles
        let m = self.middles(r.mid(), |x| x != 0.0 && x.is_finite());
        let mut q = [0.0_f64; N];
        let m0 = m.first().copied().unwrap_or(f64::NAN);
        for n in 0..N {
            let mut s = if n == 0 { 1.0 } else { 0.0 };
            for j in 1..=n {
                let (Some(&mj), Some(&qk)) = (m.get(j), q.get(n - j)) else {
                    continue;
                };
                s -= mj * qk;
            }
            if let Some(qn) = q.get_mut(n) {
                *qn = s / m0;
            }
        }
        if !q.iter().all(|x| x.is_finite()) {
            return Self::constant(Ivl::from(1.0) / r);
        }
        let qt = Self::points(&q);
        // 1 / f - q = (1 - f q) / f for every t
        let e = (Self::constant(Ivl::from(1.0)) - self * qt).range();
        Self {
            c: qt.c,
            rem: e / r,
        }
    }

    /// `sqrt(f)` where f's range over `[-1, 1]` is positive; otherwise the square roots of
    /// that range's non-negative part (as [`Ivl::sqrt`], the whole line if it has none), a
    /// constant. The constant stands for a positive range too where the root's Taylor
    /// polynomial, bounded term by term, goes too far below 0 to bound the remainder: for
    /// example for a [`Tm`] of `0.01 + t^2`. And where [`Self::recip`] takes one.
    #[must_use]
    pub fn sqrt_tm(self) -> Self {
        let r = self.range();
        let plain = Self::constant(r.sqrt());
        if !(r.is_positive() && r.lo.is_finite() && r.hi.is_finite()) {
            return plain;
        }
        // S: the Taylor polynomial of sqrt(p) at t = 0
        let m = self.middles(r.mid(), |x| x > 0.0 && x.is_finite());
        let mut sq = [0.0_f64; N];
        let s0 = crate::vector3d::sqrt(m.first().copied().unwrap_or(f64::NAN));
        for n in 0..N {
            let v = if n == 0 {
                s0
            } else {
                let mut a = m.get(n).copied().unwrap_or(0.0);
                for k in 1..n {
                    let (Some(&sk), Some(&sl)) = (sq.get(k), sq.get(n - k)) else {
                        continue;
                    };
                    a -= sk * sl;
                }
                a / (2.0 * s0)
            };
            if let Some(x) = sq.get_mut(n) {
                *x = v;
            }
        }
        if !sq.iter().all(|x| x.is_finite()) {
            return plain;
        }
        let st = Self::points(&sq);
        // sqrt(f) - S = (f - S^2) / (sqrt(f) + S) for every t
        let num = (self - st * st).range();
        let den = r.sqrt() + st.poly_range();
        if !den.is_positive() {
            return plain;
        }
        Self {
            c: st.c,
            rem: num / den,
        }
    }
}

impl<const N: usize> Add for TmN<N> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let mut c = [ZERO; N];
        for (ci, (&ai, &bi)) in c.iter_mut().zip(self.c.iter().zip(&b.c)) {
            *ci = add0(ai, bi);
        }
        Self {
            c,
            rem: add0(self.rem, b.rem),
        }
    }
}

impl<const N: usize> Sub for TmN<N> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        let mut c = [ZERO; N];
        for (ci, (&ai, &bi)) in c.iter_mut().zip(self.c.iter().zip(&b.c)) {
            *ci = sub0(ai, bi);
        }
        Self {
            c,
            rem: sub0(self.rem, b.rem),
        }
    }
}

impl<const N: usize> Mul for TmN<N> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        if N > TM_MAX {
            // the truncation's scratch holds TM_MAX coefficients' products
            return Self::whole();
        }
        let mut full = [ZERO; FULL];
        for (i, &ai) in self.c.iter().enumerate() {
            if is_zero(ai) {
                continue;
            }
            for (j, &bj) in b.c.iter().enumerate() {
                if let Some(f) = full.get_mut(i + j) {
                    *f = add0(*f, mul0(ai, bj));
                }
            }
        }
        let mut c = [ZERO; N];
        let mut rem = ZERO;
        for (n, &fnn) in full.iter().enumerate().take((2 * N).saturating_sub(1)) {
            match c.get_mut(n) {
                Some(cn) => *cn = fnn,
                None => rem = add0(rem, mul0(fnn, power_range(n))),
            }
        }
        if !is_zero(self.rem) {
            rem = add0(rem, mul0(self.rem, b.poly_range()));
        }
        if !is_zero(b.rem) {
            rem = add0(rem, mul0(b.rem, self.poly_range()));
        }
        rem = add0(rem, mul0(self.rem, b.rem));
        Self { c, rem }
    }
}

impl<const N: usize> Div for TmN<N> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        // a / b = a * (1 / b)
        Mul::mul(self, b.recip())
    }
}

impl<const N: usize> Ring for TmN<N> {
    fn lift(d: f64) -> Self {
        Self::constant(Ivl::from(d))
    }
}

impl<const N: usize> TayScalar for TmN<N> {
    fn sqrt_s(self) -> Self {
        self.sqrt_tm()
    }
    /// The range's arc cosine, a constant (the certificate's rows take none); the whole line for
    /// a range out of order.
    fn acos_s(self) -> Self {
        Self::constant(in_order(self.range()).acos_s())
    }
    /// The range's sine and cosine, constants (the certificate's rows take none); the whole line
    /// for a range out of order.
    fn sin_cos_s(self) -> (Self, Self) {
        let (s, c) = in_order(self.range()).sin_cos_s();
        (Self::constant(s), Self::constant(c))
    }
}

impl<const N: usize> GnScalar for TmN<N> {
    type Storage = Box<[[Self; crate::series::STORE_E + 1]]>;
    const JOINT_OFFSET: bool = true;
    fn of(d: f64) -> Self {
        Self::lift(d)
    }
    /// Its range over `[-1, 1]` is positive.
    fn is_positive(self) -> bool {
        self.range().is_positive()
    }
    fn sqrt(self) -> Self {
        self.sqrt_tm()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::expansion::Expansion;

    /// A fixed-seed generator in `[0, 1)`.
    fn rng(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    fn contains(i: Ivl, x: f64) -> bool {
        i.lo <= x && x <= i.hi
    }

    /// The reciprocal and the root of a model whose range has no end on one side, or starts past the
    /// largest double: each holds the exact values, on the range's own bound, and has no NaN in it.
    #[test]
    fn a_model_past_the_largest_double_keeps_its_bounds_through_recip_and_sqrt() {
        let past = Ivl::new(f64::MAX, f64::INFINITY);
        let open = Ivl::new(4.0, f64::INFINITY);
        let numbers = |m: Tm| {
            m.c.iter()
                .chain([&m.rem])
                .all(|x| !(x.lo.is_nan() || x.hi.is_nan()))
        };
        for (x, least) in [(past, f64::MAX), (open, 4.0)] {
            let whole_slope = Tm::constant(x) + Tm::from_poly(&[ZERO, Ivl::from(0.5)], ZERO);
            for m in [Tm::constant(x), Tm::constant(ZERO).with_rem(x), whole_slope] {
                let low = if m == whole_slope { least - 0.5 } else { least };
                let (r, s) = (m.recip(), m.sqrt_tm());
                assert!(numbers(r) && numbers(s), "{r:?} {s:?}");
                let (r, s) = (r.range(), s.range());
                assert!(contains(r, 0.0) && contains(r, 1.0 / low), "{r:?}");
                assert!(r.hi <= 1.0 / low * (1.0 + 1e-14) + 1e-299, "{r:?}");
                let root = low.sqrt();
                assert!(s.lo <= root && s.lo >= root * (1.0 - 1e-14), "{s:?}");
                assert_eq!(s.hi, f64::INFINITY);
                let below = m.scale(Ivl::from(-1.0)).recip();
                assert!(numbers(below) && below.range().lo >= -r.hi * (1.0 + 1e-14) - 1e-299);
            }
        }
    }

    /// A model with no coefficient has all it holds in its remainder: a constant, a sum with a
    /// range, the reciprocal and the root enclose there too, past the largest double as well.
    #[test]
    fn a_model_with_no_coefficient_encloses() {
        let point = TmN::<0>::from_points(&[f64::MAX]);
        let given = |lo, hi| TmN::<0>::constant(ZERO).with_rem(Ivl::new(lo, hi));
        let inf = f64::INFINITY;
        for (m, lo, hi) in [
            (point, f64::MAX, f64::MAX),
            (given(1.0, inf), 1.0, inf),
            (given(1.0, 4.0), 1.0, 4.0),
            (TmN::constant(Ivl::new(1.0, 4.0)), 1.0, 4.0),
            (given(0.5, 1.0).add_ivl(Ivl::new(0.5, 3.0)), 1.0, 4.0),
        ] {
            let (f, r, s) = (m.range(), m.recip().range(), m.sqrt_tm().range());
            assert!(f.lo <= lo && f.hi >= hi, "{f:?}");
            assert!(r.lo <= 1.0 / hi && r.hi >= 1.0 / lo, "{f:?}: {r:?}");
            assert!(s.lo <= lo.sqrt() && s.hi >= hi.sqrt(), "{f:?}: {s:?}");
            assert!(r.lo > -1e-299 && s.lo > 0.0, "{f:?}: {r:?} {s:?}");
        }
        assert!(contains(TmN::<0>::lift(3.0).range(), 3.0));
    }

    /// A remainder out of order is no interval: the sine, the cosine and the arc cosine are the
    /// whole line, though each end alone lies in their domain.
    #[test]
    fn trig_of_a_range_out_of_order_is_the_whole_line() {
        for (lo, hi) in [(1.0, 0.5), (f64::INFINITY, 1e-5)] {
            let m = Tm::constant(ZERO).with_rem(Ivl::new(lo, hi));
            let (s, c) = m.sin_cos_s();
            for x in [s, c, m.acos_s()] {
                assert_eq!(x.range(), Ivl::whole(), "[{lo}, {hi}]");
            }
        }
        let (s, _) = Tm::constant(Ivl::new(0.5, 1.0)).sin_cos_s();
        assert!(s.range().lo > 0.4 && s.range().hi < 0.9);
    }

    /// Models with coefficients of any size, many with an expansion or a range past the largest
    /// double: the reciprocal and the root are numbers and hold the exact values at each `t`.
    #[test]
    fn recip_and_sqrt_enclose_at_any_size_of_the_coefficients() {
        let mut next = rng(0x4802);
        let (mut constants, mut expansions) = (0, 0);
        for _ in 0..20_000 {
            let terms = 1 + (next() * 5.0) as usize;
            let spread = [1.0, 30.0, 300.0][(next() * 3.0) as usize];
            let mut p: Vec<f64> = (0..terms)
                .map(|_| (next() - 0.5) * crate::fmath::powf(10.0, (next() * 2.0 - 1.0) * spread))
                .collect();
            // the constant outweighs the odd terms, and the even ones are positive
            let odd: f64 = p.iter().skip(1).step_by(2).map(|x| x.abs()).sum();
            for x in p.iter_mut().step_by(2) {
                *x = x.abs();
            }
            p[0] += odd * 1.5;
            let m = Tm::from_points(&p);
            if !m.range().is_positive() {
                continue;
            }
            let (r, s) = (m.recip(), m.sqrt_tm());
            for x in r.c.iter().chain(&s.c).chain([&r.rem, &s.rem]) {
                assert!(!x.lo.is_nan() && !x.hi.is_nan(), "{p:?}: {r:?} {s:?}");
            }
            if r.rem == ZERO {
                constants += 1;
            } else {
                expansions += 1;
            }
            for t in [-1.0, -0.3, 0.0, 0.7, 1.0] {
                // f(t) lies in `f`, so an enclosure of its image reaches both ends' images
                let (f, r, s) = (m.at(t), r.at(t), s.at(t));
                if f.lo <= 0.0 {
                    continue;
                }
                assert!(
                    r.lo <= 1.0 / f.lo && r.hi >= 1.0 / f.hi,
                    "{p:?} at {t}: {r:?}"
                );
                assert!(
                    s.lo <= f.hi.sqrt() && s.hi >= f.lo.sqrt(),
                    "{p:?} at {t}: {s:?}"
                );
            }
        }
        assert!(
            constants > 100 && expansions > 1000,
            "{constants} {expansions}"
        );
    }

    /// A model of the polynomial `p` (point coefficients) and its value at t.
    fn poly(p: &[f64]) -> (Tm, impl Fn(f64) -> f64 + '_) {
        let tm = Tm::from_poly(&p.iter().map(|&x| Ivl::from(x)).collect::<Vec<_>>(), ZERO);
        let f = move |t: f64| p.iter().rev().fold(0.0, |acc, &c| acc * t + c);
        (tm, f)
    }

    /// Products, quotients and square roots of random polynomials of degree up to 9 (past
    /// the model's degree) hold their values at 401 points of `[-1, 1]`, and so does a
    /// composition of them (`sqrt(a b) / (1 + c^2)`), over 200 fixed-seed draws. The
    /// polynomials under a square root or a quotient stay at least 1 on `[-1, 1]` (their
    /// constant term is at least the sum of the others' bounds plus 1), where the functions
    /// are defined.
    #[test]
    fn operations_hold_their_sampled_values() {
        let mut next = rng(0x2545_f491_4f6c_dd1d);
        let mut judged = 0;
        for _ in 0..200 {
            let mut draw = |deg: usize, base: f64| -> Vec<f64> {
                let mut p: Vec<f64> = (0..=deg).map(|_| 2.0 * next() - 1.0).collect();
                if let Some(p0) = p.first_mut() {
                    *p0 += base;
                }
                p
            };
            let (pa, pb, pc) = (draw(9, 11.0), draw(4, 6.0), draw(3, 0.0));
            let (a, fa) = poly(&pa);
            let (b, fb) = poly(&pb);
            let (c, fc) = poly(&pc);
            let prod = a * b;
            let quot = a / b;
            let root = a.sqrt_tm();
            let comp = (a * b).sqrt_tm() / (Tm::lift(1.0) + c * c);
            for i in 0..=400 {
                let t = -1.0 + 2.0 * f64::from(i) / 400.0;
                let (x, y, z) = (fa(t), fb(t), fc(t));
                // the point evaluation's own rounding: a few ulps of the terms' size
                let slack = |v: f64| 1e-13 * (1.0 + v.abs());
                for (m, v) in [
                    (prod, x * y),
                    (quot, x / y),
                    (root, x.sqrt()),
                    (comp, (x * y).sqrt() / (1.0 + z * z)),
                ] {
                    let e = m.at(t);
                    assert!(
                        e.lo - slack(v) <= v && v <= e.hi + slack(v),
                        "t {t}: {v:e} outside [{:e}, {:e}]",
                        e.lo,
                        e.hi
                    );
                    assert!(contains(m.range(), v) || (m.range().lo - slack(v) <= v));
                    judged += 1;
                }
            }
        }
        assert_eq!(judged, 200 * 401 * 4);
    }

    /// A model keeps a cancellation intervals lose: `(1 + t)^2 - (1 + 2t + t^2)` is
    /// within rounding of 0, where its terms' ranges are `[0, 4]` each.
    #[test]
    fn a_difference_of_equal_functions_cancels() {
        let (a, _) = poly(&[1.0, 1.0]);
        let (b, _) = poly(&[1.0, 2.0, 1.0]);
        let d = (a * a - b).range();
        assert!(d.mag() < 1e-14, "{d:?}");
        let r = a.range();
        assert!(r.lo <= 0.0 && r.hi >= 2.0);
    }

    /// A reciprocal or square root of a range holding 0 is unbounded or the plain interval
    /// one, never a model that claims more.
    #[test]
    fn a_range_holding_zero_proves_nothing() {
        let (a, _) = poly(&[0.5, 1.0]);
        assert_eq!(a.recip().rem, Ivl::whole());
        let s = a.sqrt_tm();
        assert_eq!(s.c.iter().skip(1).filter(|c| !is_zero(**c)).count(), 0);
        assert!(contains(s.range(), 0.0) && contains(s.range(), 1.5_f64.sqrt()));
    }

    #[test]
    fn from_cubic_bernstein_encloses_cubic_bezier_on_unit_interval() {
        // exact: `u` and `1 - u` are doubles
        let bernstein = |ctrl: [f64; 4], u: f64| {
            let v = 1.0 - u;
            [v * v * v, 3.0 * v * v * u, 3.0 * v * u * u, u * u * u]
                .iter()
                .zip(ctrl)
                .fold(Expansion::default(), |sum, (w, c)| {
                    sum.add(&Expansion::of(*w).mul(&Expansion::of(c)))
                })
        };

        // Constant polynomial encloses the constant tightly, with near-zero higher terms and zero
        // remainder (each interval operation rounds outward by an ulp).
        let constant = TmN::<5>::from_cubic_bernstein([Ivl::from(2.5); 4]);
        assert!(contains(constant.c[0], 2.5) && (constant.c[0].hi - constant.c[0].lo) < 1e-14);
        assert!(
            constant.c[1..]
                .iter()
                .all(|&x| contains(x, 0.0) && x.mag() < 1e-14)
        );
        assert!(is_zero(constant.rem));

        // Basis polynomials and general cubics, whole (N = 5) and cut short (N = 2), against
        // the exact value: every `u` is a multiple of 1/64.
        let cases = [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [-1.25, 3.5, -0.75, 2.0],
            [0.1, -0.3, 0.7, -1.1],
            [1.0e6, 1.0e6 + 0.1, 1.0e6 - 0.3, 1.0e6],
        ];
        for ctrl in cases {
            let ivls = ctrl.map(Ivl::from);
            let whole = TmN::<5>::from_cubic_bernstein(ivls);
            let cut = TmN::<2>::from_cubic_bernstein(ivls);
            assert!(is_zero(whole.rem));
            for i in 0..=64 {
                let u = f64::from(i) / 64.0;
                let t = 2.0 * u - 1.0;
                let value = bernstein(ctrl, u);
                for e in [whole.at(t), cut.at(t), whole.range(), cut.range()] {
                    assert!(
                        value.sub(&Expansion::of(e.lo)).sign() >= 0
                            && value.sub(&Expansion::of(e.hi)).sign() <= 0,
                        "ctrl {ctrl:?} t={t}: outside [{:e}, {:e}]",
                        e.lo,
                        e.hi
                    );
                }
            }
        }
    }
}
