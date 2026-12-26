// Written for solidcorex. Apache-2.0.
//! [`Ser`]: a truncated Taylor series in two variables, a [`Trig`] scalar over a [`Trig`]
//! coefficient (`f64` or [`Ivl`](scx_num::interval::Ivl)), so an evaluator written over a
//! scalar (an analytic kind's `eval`, a NURBS net's `point_over`, a volume map's `map`)
//! gives the partials of what it computes: forward differentiation to any order its storage
//! holds ([`MAX`] by default), the chain rule in every operation.
//!
//! The coefficient `(i, j)` is `F^(i,j) / (i! j!)`, for `i + j <= order`. Arithmetic is the
//! Cauchy product truncated at the lower order of its operands; a function of one value is
//! its Taylor series about the constant term composed with the rest (whose powers a pair such
//! as `sin` and `cos` shares), its coefficients from the function's own recurrence:
//! `sin`/`cos` and `sinh`/`cosh` cycle, `sqrt` and the reciprocal are binomial series, and
//! `atan2(y, x)` is `atan2(y0, x0)` plus the series whose Euler derivative (`u d/du + v d/dv`,
//! which multiplies the part of total degree `k` by `k`) is `(x E(y) - y E(x)) / (x^2 + y^2)`,
//! the chain rule for the angle.
//!
//! Over `f64` it is a point ring, as `f64` is ([`Ranged`]): its range is its value, `clip`
//! keeps it, and two values join only where they agree, so a piecewise evaluator reads the
//! one piece its parameter picks. Over intervals every coefficient is an enclosure: with
//! the variables' constant terms the sides of a box, the coefficient `(i, j)` holds
//! `F^(i,j)(p) / (i! j!)` for every point `p` of the box (each operation is the same
//! identity of the partials at `p`, in outward arithmetic), which is the remainder of a
//! Taylor form over the box ([`InVolume`](super::InVolume)'s enclosures, 75 §13.79). A
//! piecewise evaluator clips the constant term to each piece and joins the pieces' series
//! by the hull of each coefficient.

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::jet::SurfaceJet;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

/// The highest total order a [`Ser`] of the default storage holds.
pub(crate) const MAX: usize = 6;

/// A truncated Taylor series in two variables (module docs), stored to total order `W - 1`
/// (the work of each operation grows with the storage, so a series sized to the order it
/// needs is cheaper).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ser<S, const W: usize = { MAX + 1 }> {
    /// `c[i][j] = F^(i,j) / (i! j!)`, zero past `i + j > order`.
    c: [[S; W]; W],
    /// The highest total order held, `0..W`.
    order: usize,
}

impl<S: Trig, const W: usize> Ser<S, W> {
    /// The constant `x` to the storage's order (a constant is exact to every order).
    fn constant(x: S) -> Self {
        let mut c = [[S::lift(0.0); W]; W];
        put(&mut c, 0, 0, x);
        Self {
            c,
            order: W.saturating_sub(1),
        }
    }

    /// The coefficient `(i, j)`, `F^(i,j) / (i! j!)`; zero outside the triangle's storage.
    pub(crate) fn at(&self, i: usize, j: usize) -> S {
        self.c
            .get(i)
            .and_then(|r| r.get(j))
            .copied()
            .unwrap_or_else(|| S::lift(0.0))
    }

    /// The highest total order held.
    pub(crate) const fn order(&self) -> usize {
        self.order
    }

    /// The variable `axis` (0 for `u`, 1 for `v`) at `x`, to `order` (at most `W - 1`), its
    /// first partial `slope`: a parameter run the other way has slope `-1`. Over intervals,
    /// `x` is the side of the box.
    pub(crate) fn variable(x: S, slope: S, axis: usize, order: usize) -> Self {
        let mut c = [[S::lift(0.0); W]; W];
        put(&mut c, 0, 0, x);
        let order = order.min(W.saturating_sub(1));
        if order >= 1 {
            if axis == 0 {
                put(&mut c, 1, 0, slope);
            } else {
                put(&mut c, 0, 1, slope);
            }
        }
        Self { c, order }
    }

    /// The partial `F^(i,j)`; undefined (NaN, or the whole line) past the order held.
    pub(crate) fn partial(&self, i: usize, j: usize) -> S {
        if i + j > self.order {
            return S::undefined();
        }
        self.at(i, j) * S::lift(factorial(i) * factorial(j))
    }

    /// The value.
    pub(crate) fn value(&self) -> S {
        self.at(0, 0)
    }

    /// Every coefficient undefined: the series of a value that cannot be taken.
    fn undefined_to(order: usize) -> Self {
        Self {
            c: [[S::undefined(); W]; W],
            order,
        }
    }

    /// Whether every coefficient past the constant term is exactly zero.
    fn is_constant(&self) -> bool {
        self.c.iter().flatten().skip(1).all(|&x| is_zero(x))
    }

    /// Each coefficient `(i, j)` times `i + j`: the Euler derivative `u d/du + v d/dv`.
    fn euler(mut self) -> Self {
        for (i, row) in self.c.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                let k = (i + j) as f64;
                *x = *x * S::lift(k);
            }
        }
        self
    }

    /// `Σ_k f[k] (self - self(0))^k` for each `f` of `fs`, `f[k]` the `k`-th Taylor
    /// coefficient of a function at the value; each `f` holds at least `order + 1` entries.
    /// The powers of `self - self(0)` are shared by the functions.
    fn compose_all<const K: usize>(self, fs: [&[S; W]; K]) -> [Self; K] {
        let n = self.order;
        let zero = S::lift(0.0);
        let mut h = self;
        put(&mut h.c, 0, 0, zero);
        let mut outs = fs.map(|f| {
            let mut o = Self::constant(f.first().copied().unwrap_or(zero));
            o.order = n;
            o
        });
        let mut p = h;
        for k in 1..=n {
            for (o, f) in outs.iter_mut().zip(fs) {
                *o = *o + p.scaled(f.get(k).copied().unwrap_or(zero));
            }
            if k < n {
                p = p * h;
            }
        }
        outs
    }

    /// `Σ_k f[k] (self - self(0))^k` ([`Ser::compose_all`] for one function).
    fn compose(self, f: &[S; W]) -> Self {
        let [out] = self.compose_all([f]);
        out
    }

    /// Each coefficient times `k` (an exact zero kept).
    fn scaled(mut self, k: S) -> Self {
        for row in &mut self.c {
            for y in row {
                if !is_zero(*y) {
                    *y = *y * k;
                }
            }
        }
        self
    }

    /// `1 / self`.
    fn recip(self) -> Self {
        let a = self.value();
        let mut f = [S::lift(0.0); W];
        let mut g = S::lift(1.0) / a;
        for fk in &mut f {
            *fk = g;
            g = -(g / a);
        }
        self.compose(&f)
    }
}

/// A surface's point read in series of any storage `W`, for [`jet`]: an evaluator written
/// over a [`Trig`] scalar (a procedural definition's `eval`) at the series `u`, `v`.
pub(crate) trait SeriesPoint {
    /// The point at the series `u`, `v`.
    fn point<const W: usize>(&self, u: Ser<f64, W>, v: Ser<f64, W>) -> Point3<Ser<f64, W>>;
}

/// The partials `S^(i,j)`, `i + j <= D`, of `f`'s point at `uv`; NaN past order [`MAX`].
///
/// The series are stored to the order the jet asks (orders 0 and 1 in storage 2, order 2 in
/// storage 3, higher in the default [`MAX`]` + 1`), as a drafted wall's line is (PF1689): the
/// work of every series operation grows with the storage, and an order-1 jet (a face's mass)
/// in the default storage spent most of its time on the 48 coefficients past the constant
/// that it never reads (PF2347). Bit for bit the same partials as the default storage: every
/// operation computes a coefficient of total order `k` from its operands' coefficients of
/// order at most `k` alone, in the same sums (a product's constant-factor shortcut, which a
/// smaller storage may take where the default's spare coefficients are not zero, gives the
/// full product's one-term sums, up to the sign of a product that underflows to zero), so
/// the coefficients up to the order held do not depend on the storage past it.
pub(crate) fn jet<const D: usize>(f: &impl SeriesPoint, uv: Point2) -> SurfaceJet<Vec3, D> {
    match D.min(MAX) {
        0 | 1 => jet_in::<D, 2>(f, uv),
        2 => jet_in::<D, 3>(f, uv),
        _ => jet_in::<D, { MAX + 1 }>(f, uv),
    }
}

/// [`jet`] in series of storage `W` (`W - 1 >= D.min(MAX)`).
fn jet_in<const D: usize, const W: usize>(f: &impl SeriesPoint, uv: Point2) -> SurfaceJet<Vec3, D> {
    let order = D.min(MAX);
    let u = Ser::<f64, W>::variable(uv.x, 1.0, 0, order);
    let v = Ser::<f64, W>::variable(uv.y, 1.0, 1, order);
    let p = f.point(u, v);
    SurfaceJet::from_fn(|i, j| {
        if i + j > MAX {
            return Vec3::splat(f64::NAN);
        }
        Vec3::new(p.x.partial(i, j), p.y.partial(i, j), p.z.partial(i, j))
    })
}

/// Asserts that [`jet`] of orders 0, 1 and 2 at `uv` is the default storage's, bit for bit
/// (NaN included): the storage choice's check on each kind that reads its jet here.
#[cfg(test)]
#[track_caller]
pub(crate) fn assert_sized_like_default(f: &impl SeriesPoint, uv: Point2) {
    fn bits<const D: usize>(j: &SurfaceJet<Vec3, D>) -> Vec<u64> {
        let mut out = Vec::new();
        for i in 0..=D {
            for k in 0..=D - i {
                let x = j.get(i, k).unwrap_or_else(|| Vec3::splat(f64::NAN));
                out.extend([x.x.to_bits(), x.y.to_bits(), x.z.to_bits()]);
            }
        }
        out
    }
    assert_eq!(
        bits(&jet::<0>(f, uv)),
        bits(&jet_in::<0, { MAX + 1 }>(f, uv)),
        "{uv:?}"
    );
    assert_eq!(
        bits(&jet::<1>(f, uv)),
        bits(&jet_in::<1, { MAX + 1 }>(f, uv)),
        "{uv:?}"
    );
    assert_eq!(
        bits(&jet::<2>(f, uv)),
        bits(&jet_in::<2, { MAX + 1 }>(f, uv)),
        "{uv:?}"
    );
}

/// Sets the coefficient `(i, j)` (inside the storage).
fn put<S, const W: usize>(c: &mut [[S; W]; W], i: usize, j: usize, x: S) {
    if let Some(slot) = c.get_mut(i).and_then(|r| r.get_mut(j)) {
        *slot = x;
    }
}

/// `k!` for the small orders here, exact.
fn factorial(k: usize) -> f64 {
    (1..=k).fold(1.0, |acc, i| acc * i as f64)
}

/// Whether `x` is exactly zero (both ends, over intervals).
fn is_zero<S: Ranged>(x: S) -> bool {
    x.ends() == (0.0, 0.0)
}

impl<S: Trig, const W: usize> Add for Ser<S, W> {
    type Output = Self;
    fn add(mut self, o: Self) -> Self {
        for (row, orow) in self.c.iter_mut().zip(&o.c) {
            for (x, y) in row.iter_mut().zip(orow) {
                *x = *x + *y;
            }
        }
        self.order = self.order.min(o.order);
        self
    }
}

impl<S: Trig, const W: usize> Sub for Ser<S, W> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + (-o)
    }
}

impl<S: Trig, const W: usize> Neg for Ser<S, W> {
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

impl<S: Trig, const W: usize> Mul for Ser<S, W> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let n = self.order.min(o.order);
        // A constant factor scales each coefficient: the same sums, without the loops. Each
        // side is tested in place: an array of the pairs copies four series per product.
        let by_constant = |x: Self, k: &Self| {
            let mut out = x.scaled(k.value());
            out.order = n;
            out
        };
        if o.is_constant() {
            return by_constant(self, &o);
        }
        if self.is_constant() {
            return by_constant(o, &self);
        }
        let mut c = [[S::lift(0.0); W]; W];
        for (i, row) in c.iter_mut().enumerate().take(n + 1) {
            for (j, out) in row.iter_mut().enumerate().take(n + 1 - i) {
                let mut s = S::lift(0.0);
                for a in 0..=i {
                    for b in 0..=j {
                        let (x, y) = (self.at(a, b), o.at(i - a, j - b));
                        if !(is_zero(x) || is_zero(y)) {
                            s = s + x * y;
                        }
                    }
                }
                *out = s;
            }
        }
        Self { c, order: n }
    }
}

impl<S: Trig, const W: usize> Div for Ser<S, W> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        // A constant divisor divides each coefficient, as the coefficient ring does.
        let n = o.order;
        if o.is_constant() {
            let d = o.value();
            let mut out = self;
            for row in &mut out.c {
                for x in row {
                    *x = *x / d;
                }
            }
            out.order = self.order.min(n);
            return out;
        }
        self * o.recip()
    }
}

impl<S: Trig, const W: usize> Ring for Ser<S, W> {
    fn lift(d: f64) -> Self {
        Self::constant(S::lift(d))
    }
}

/// The value's range is the constant term's (module docs).
impl<S: Trig, const W: usize> Ranged for Ser<S, W> {
    fn constant_in(x: scx_num::interval::Ivl) -> Option<Self> {
        S::constant_in(x).map(Self::constant)
    }

    fn ends(self) -> (f64, f64) {
        self.value().ends()
    }

    fn clip(mut self, lo: f64, hi: f64) -> Self {
        let c0 = self.value().clip(lo, hi);
        put(&mut self.c, 0, 0, c0);
        self
    }

    fn join(mut self, other: Self) -> Self {
        for (row, orow) in self.c.iter_mut().zip(&other.c) {
            for (x, y) in row.iter_mut().zip(orow) {
                *x = x.join(*y);
            }
        }
        self.order = self.order.min(other.order);
        self
    }

    fn undefined() -> Self {
        Self::undefined_to(W.saturating_sub(1))
    }

    /// `high - low` as the coefficient ring takes it, its other coefficients the sum's.
    fn gap(right: Self, left: Self, high: f64, low: f64) -> Self {
        let mut out = right + left;
        put(
            &mut out.c,
            0,
            0,
            S::gap(right.value(), left.value(), high, low),
        );
        out
    }

    /// The product, its constant term the coefficient ring's square (not below zero).
    fn sqr(self) -> Self {
        let mut out = self * self;
        put(&mut out.c, 0, 0, self.value().sqr());
        out
    }
}

impl<S: Trig, const W: usize> Trig for Ser<S, W> {
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.value().sin_cos();
        let (mut fs, mut fc) = ([S::lift(0.0); W], [S::lift(0.0); W]);
        for (k, (fs, fc)) in fs.iter_mut().zip(&mut fc).enumerate() {
            let k_fact = S::lift(factorial(k));
            let (ds, dc) = match k % 4 {
                0 => (s, c),
                1 => (c, -s),
                2 => (-s, -c),
                _ => (-c, s),
            };
            *fs = ds / k_fact;
            *fc = dc / k_fact;
        }
        {
            let [s, c] = self.compose_all([&fs, &fc]);
            (s, c)
        }
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = self.value().sinh_cosh();
        let (mut fs, mut fc) = ([S::lift(0.0); W], [S::lift(0.0); W]);
        for (k, (fs, fc)) in fs.iter_mut().zip(&mut fc).enumerate() {
            let k_fact = S::lift(factorial(k));
            let (ds, dc) = if k % 2 == 0 { (s, c) } else { (c, s) };
            *fs = ds / k_fact;
            *fc = dc / k_fact;
        }
        {
            let [s, c] = self.compose_all([&fs, &fc]);
            (s, c)
        }
    }

    fn sqrt(self) -> Self {
        let a = self.value();
        let mut f = [S::lift(0.0); W];
        let mut g = a.sqrt();
        for (k, fk) in f.iter_mut().enumerate() {
            *fk = g;
            // binom(1/2, k + 1) / binom(1/2, k) = (1/2 - k) / (k + 1).
            let (num, den) = (0.5 - k as f64, (k + 1) as f64);
            g = g * S::lift(num) / (S::lift(den) * a);
        }
        self.compose(&f)
    }

    fn atan2(y: Self, x: Self) -> Self {
        let theta = S::atan2(y.value(), x.value());
        let r2 = x.sqr() + y.sqr();
        let e = (x * y.euler() - y * x.euler()) / r2;
        let mut out = e;
        for (i, row) in out.c.iter_mut().enumerate() {
            for (j, c) in row.iter_mut().enumerate() {
                if i + j > 0 {
                    let k = (i + j) as f64;
                    *c = *c / S::lift(k);
                }
            }
        }
        put(&mut out.c, 0, 0, theta);
        out.order = x.order.min(y.order);
        out
    }
}

#[cfg(test)]
mod tests {
    use scx_num::fmath;
    use scx_num::interval::Ivl;

    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * (1.0 + b.abs())
    }

    /// The partials of `f(u, v)` by central differences of `g`, a closed form of each
    /// partial, at a few points: each operation's series against its derivative.
    #[test]
    fn series_partials_match_closed_forms() {
        let (u0, v0) = (0.7, -0.4);
        let u: Ser<f64> = Ser::variable(u0, 1.0, 0, 4);
        let v: Ser<f64> = Ser::variable(v0, 1.0, 1, 4);
        // sin(u v): d/du = v cos(uv), d2/du dv = cos(uv) - uv sin(uv).
        let (s, _) = (u * v).sin_cos();
        let (sn, cs) = fmath::sin_cos(u0 * v0);
        assert!(close(s.partial(0, 0), sn, 1e-15));
        assert!(close(s.partial(1, 0), v0 * cs, 1e-14));
        assert!(close(s.partial(1, 1), cs - u0 * v0 * sn, 1e-14));
        assert!(close(s.partial(0, 2), -u0 * u0 * sn, 1e-14));
        // sqrt(u^2 + v^2 + 1): d2/du2 = (v^2 + 1) / r^3.
        let r = (u * u + v * v + Ser::lift(1.0)).sqrt();
        let r0 = (u0 * u0 + v0 * v0 + 1.0).sqrt();
        assert!(close(
            r.partial(2, 0),
            (v0 * v0 + 1.0) / (r0 * r0 * r0),
            1e-14
        ));
        // atan2(v, u): d/du = -v / (u^2 + v^2), d/dv = u / (u^2 + v^2).
        let t = Ser::atan2(v, u);
        let q = u0 * u0 + v0 * v0;
        assert!(close(t.partial(0, 0), fmath::atan2(v0, u0), 1e-15));
        assert!(close(t.partial(1, 0), -v0 / q, 1e-14));
        assert!(close(t.partial(0, 1), u0 / q, 1e-14));
        // d2/du dv atan2(v, u) = (v^2 - u^2) / q^2.
        assert!(close(t.partial(1, 1), (v0 * v0 - u0 * u0) / (q * q), 1e-13));
        // 1 / u: fourth derivative 24 / u^5.
        let w = Ser::lift(1.0) / u;
        assert!(close(
            w.partial(4, 0),
            24.0 / (u0 * u0 * u0 * u0 * u0),
            1e-12
        ));
        // cosh(v): d3/dv3 = sinh(v).
        let (_, ch) = v.sinh_cosh();
        assert!(close(ch.partial(0, 3), fmath::sinh_cosh(v0).0, 1e-14));
        // Past the order: NaN.
        assert!(s.partial(3, 2).is_nan());
    }

    /// Every operation at once, over any coefficient ring.
    fn mixed<S: Trig, const W: usize>(u: Ser<S, W>, v: Ser<S, W>) -> Ser<S, W> {
        let (s, c) = (u * v).sin_cos();
        let (_, ch) = v.sinh_cosh();
        let r = (u.sqr() + v * v + Ser::lift(1.0)).sqrt();
        s * r + Ser::atan2(v, u) / ch - c / (u + Ser::lift(2.0))
    }

    /// A series sized to its order gives the default storage's coefficients bit for bit, for
    /// every operation ([`jet`]'s storage choice).
    #[test]
    fn sized_storage_matches_the_default_bit_for_bit() {
        fn coeffs<const W: usize>(order: usize, u0: f64, v0: f64) -> Vec<u64> {
            let s = mixed(
                Ser::<f64, W>::variable(u0, 1.0, 0, order),
                Ser::<f64, W>::variable(v0, 1.0, 1, order),
            );
            let mut out = vec![s.order() as u64];
            for i in 0..=order {
                for j in 0..=order - i {
                    out.push(s.at(i, j).to_bits());
                }
            }
            out
        }
        for &(u0, v0) in &[(0.7, -0.4), (1.3, 0.25), (-0.2, 2.0)] {
            for order in 0..=1 {
                assert_eq!(coeffs::<2>(order, u0, v0), coeffs::<7>(order, u0, v0));
            }
            for order in 0..=2 {
                assert_eq!(coeffs::<3>(order, u0, v0), coeffs::<7>(order, u0, v0));
            }
        }
    }

    /// Over intervals: at a point every coefficient holds the `f64` series' there; over a
    /// box every coefficient holds the `f64` series' at points of the box, so it is a
    /// Taylor remainder's enclosure.
    #[test]
    fn interval_series_hold_the_point_series() {
        let one = Ivl::from(1.0);
        let (u, v) = (Ivl::new(0.6, 0.8), Ivl::new(-0.5, -0.3));
        let over = mixed(
            Ser::<Ivl>::variable(u, one, 0, 5),
            Ser::variable(v, one, 1, 5),
        );
        for a in 0..=6_u32 {
            for b in 0..=6_u32 {
                let (u0, v0) = (
                    0.6 + 0.2 * f64::from(a) / 6.0,
                    -0.5 + 0.2 * f64::from(b) / 6.0,
                );
                let p = mixed(
                    Ser::<f64>::variable(u0, 1.0, 0, 5),
                    Ser::variable(v0, 1.0, 1, 5),
                );
                let at = mixed(
                    Ser::<Ivl>::variable(Ivl::from(u0), one, 0, 5),
                    Ser::variable(Ivl::from(v0), one, 1, 5),
                );
                for i in 0..=5 {
                    for j in 0..=5 - i {
                        let x = p.at(i, j);
                        let slack = 1e-12 * (1.0 + x.abs());
                        let holds = |e: Ivl| e.lo - slack <= x && x <= e.hi + slack;
                        assert!(holds(at.at(i, j)), "{i} {j}: {x} {:?}", at.at(i, j));
                        assert!(holds(over.at(i, j)), "{i} {j}: {x} {:?}", over.at(i, j));
                        assert!(at.at(i, j).hi - at.at(i, j).lo <= slack);
                    }
                }
            }
        }
    }
}
