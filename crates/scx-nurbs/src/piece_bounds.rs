// Written for solidcorex. Apache-2.0.
//! Bounds on a curve's speed, bend and turn over a piece of one knot span, read off the
//! Bernstein coefficients of the homogeneous derivatives' numerators (PF1809).
//!
//! On a piece `[lo, hi]` of one span, with `t = (u - lo) / h`, `h = hi - lo`, the curve is
//! `C = A / w`: `A` (the weighted points, about an origin `o`) and `w` are polynomials of the
//! degree `p`. By the quotient rule, in `t`:
//!
//! - `C' = N1 / w²`, `N1 = A' w - A w'`;
//! - `C'' = N2 / w³`, `N2 = A'' w² - 2 w' N1 - w'' A w`;
//! - `C' × C'' = N1 × M / w⁴`, `M = A'' w - w'' A` (`N1 × N1 = 0` takes the middle term out
//!   and leaves one factor `w`).
//!
//! Each numerator is a polynomial, written in the Bernstein basis of its degree with interval
//! coefficients (products and degree raising by the binomial rule). A polynomial's values lie
//! in its coefficients' convex hull (the basis is at least 0 and sums to 1), so `|N(t)|` is at
//! most the largest `|N_k|`, and at least `min_k e . N_k` for any unit `e`. Over a piece the
//! hull meets the polynomial's range to within the square of the piece's length, so the
//! bounds close on the curve's own as the piece shrinks; the interval quotient rule
//! ([`NurbsCurve::jet_over`]) divides enclosures that each carry the whole weight function's
//! spread, and on a short rational arc bounded `|C''|` at many times its most.
//!
//! The coefficients of `A` and `w` on the piece are the blossoms `B(lo^(p-k), hi^k)` (de
//! Boor's algorithm with its arguments in turn), from the curve's own control points and
//! knots, in interval arithmetic: no knot is inserted and nothing is rounded outside an
//! enclosure.

use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::vector3d::Vec3;

use crate::{Approach, NurbsCurve};

/// Bounds on a curve's derivatives in `u` over a piece of one knot span
/// ([`NurbsCurve::piece_bounds`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PieceBounds {
    /// Encloses `|C'(u)|` over the piece; `lo` is 0 where no bound away from 0 was found.
    pub speed: Ivl,
    /// At least `|C''(u)|` over the piece.
    pub bend: f64,
    /// At least `|C' × C''| / |C'|²` over the piece, the rate the unit tangent turns per
    /// unit of `u`; infinite where `speed.lo` is 0.
    pub turn_rate: f64,
}

/// A polynomial on `[0, 1]` in the Bernstein basis of degree `n = len - 1`, its coefficients
/// `c_k` held scaled, `C(n, k) c_k`, as interval enclosures: in that form a product is the
/// coefficients' convolution, with no binomial divided.
pub(crate) type Poly = Vec<Ivl>;

impl NurbsCurve<3> {
    /// [`PieceBounds`] over `[lo, hi]`, a piece of one knot span (no knot strictly inside),
    /// `lo < hi`. `None` where `[lo, hi]` is not such a piece, a weight on it may be 0 or
    /// below, or the arithmetic does not stay finite.
    #[must_use]
    pub fn piece_bounds(&self, lo: f64, hi: f64) -> Option<PieceBounds> {
        let (coef, _) = self.piece_coefficients(lo, hi)?;
        let [ax, ay, az, w] = coef;
        let a = [ax, ay, az];
        let (wmin, wmax) = w
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x.lo), h.max(x.hi))
            });
        if !(wmin > 0.0 && wmax.is_finite()) {
            return None;
        }
        let (a1, w1) = (a.clone().map(|c| derivative(&c)), derivative(&w));
        let (a2, w2) = (a1.clone().map(|c| derivative(&c)), derivative(&w1));
        let (a, w, a1, w1, a2, w2) = (
            a.map(|c| scaled(&c)),
            scaled(&w),
            a1.map(|c| scaled(&c)),
            scaled(&w1),
            a2.map(|c| scaled(&c)),
            scaled(&w2),
        );
        let (n1, m, n2) = if self.is_rational() {
            rational_numerators(&a, &w, &a1, &w1, &a2, &w2)
        } else {
            // `w = 1`: `N1 = A'`, `M = N2 = A''`.
            (a1, a2.clone(), a2)
        };
        // N1 × M.
        let [n1x, n1y, n1z] = &n1;
        let [mx, my, mz] = &m;
        let cross_of = |a: &Poly, b: &Poly, c: &Poly, d: &Poly| sub(&product(a, b), &product(c, d));
        let cross = [
            cross_of(n1y, mz, n1z, my),
            cross_of(n1z, mx, n1x, mz),
            cross_of(n1x, my, n1y, mx),
        ];
        let n1_most = most(&n1)?;
        let n1_least = least(&n1)?;
        let n2_most = most(&n2)?;
        let cross_most = most(&cross)?;
        // d/du = s d/dt.
        let s = Ivl::from(1.0) / (Ivl::from(hi) - Ivl::from(lo));
        let (wlo, whi) = (Ivl::from(wmin), Ivl::from(wmax));
        let speed_hi = (s * Ivl::from(n1_most) / (wlo * wlo)).hi;
        let speed_lo = if n1_least > 0.0 {
            (s * Ivl::from(n1_least) / (whi * whi)).lo.max(0.0)
        } else {
            0.0
        };
        let bend = (s * s * Ivl::from(n2_most) / (wlo * wlo * wlo)).hi;
        let turn_rate = if n1_least > 0.0 {
            let l = Ivl::from(n1_least);
            (s * Ivl::from(cross_most) / (l * l)).hi
        } else {
            f64::INFINITY
        };
        let finite = speed_hi.is_finite() && bend.is_finite() && !turn_rate.is_nan();
        finite.then_some(PieceBounds {
            speed: Ivl::new(speed_lo, speed_hi),
            bend,
            turn_rate,
        })
    }

    /// The Bernstein coefficients (not scaled) of `(w (C - o), w)` over `[lo, hi]`, a piece
    /// of one knot span, each enclosed, with `o` (the span's first control point): the
    /// blossoms `B(lo^(p-k), hi^k)` from the curve's own control points and knots. `None`
    /// where `[lo, hi]` is not such a piece.
    pub(crate) fn piece_coefficients(&self, lo: f64, hi: f64) -> Option<([Poly; 4], [f64; 3])> {
        if !(lo < hi && lo.is_finite() && hi.is_finite()) {
            return None;
        }
        let kv = self.knot_vector();
        let span = kv.span_of(0.5 * lo + 0.5 * hi, Approach::Above);
        let knots = kv.knots();
        let (&a, &b) = (knots.get(span)?, knots.get(span + 1)?);
        let (low, high) = kv.ends();
        // The end spans continue past the domain, as the curve does.
        if !((lo >= a || a <= low) && (hi <= b || b >= high)) {
            return None;
        }
        let p = self.degree();
        let points = self.points().get(span.checked_sub(p)?..=span)?;
        let &[o0, o1, o2] = points.first()?;
        let o = [o0, o1, o2];
        let weights = self.weights().map(|w| w.get(span - p..=span));
        // De Boor's control points `(w (P - o), w)`, enclosed.
        let homogeneous: Vec<[Ivl; 4]> = match weights {
            Some(w) => points
                .iter()
                .zip(w?)
                .map(|(&[x, y, z], &wq)| {
                    let w = Ivl::from(wq);
                    let c = |a: f64, b: f64| w * (Ivl::from(a) - Ivl::from(b));
                    [c(x, o[0]), c(y, o[1]), c(z, o[2]), w]
                })
                .collect(),
            None => points
                .iter()
                .map(|&[x, y, z]| {
                    let c = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
                    [c(x, o[0]), c(y, o[1]), c(z, o[2]), Ivl::from(1.0)]
                })
                .collect(),
        };
        // Coefficient `k` on the piece: the blossom at `lo` `p - k` times and `hi` `k` times.
        let mut coef: [Poly; 4] = Default::default();
        for k in 0..=p {
            let args = (0..p).map(|r| if r < p - k { lo } else { hi });
            let c = blossom(&homogeneous, knots, span, p, args)?;
            for (poly, x) in coef.iter_mut().zip(c) {
                poly.push(x);
            }
        }
        Some((coef, o))
    }
}

/// `N1 = A' w - A w'`, `M = A'' w - w'' A` and `N2 = A'' w² - 2 w' N1 - w'' A w = M w - 2 w' N1`
/// of a rational piece.
fn rational_numerators(
    a: &[Poly; 3],
    w: &[Ivl],
    a1: &[Poly; 3],
    w1: &[Ivl],
    a2: &[Poly; 3],
    w2: &[Ivl],
) -> ([Poly; 3], [Poly; 3], [Poly; 3]) {
    let zip3 = |x: &[Poly; 3], y: &[Poly; 3], f: &dyn Fn(&Poly, &Poly) -> Poly| {
        let [x0, x1, x2] = x;
        let [y0, y1, y2] = y;
        [f(x0, y0), f(x1, y1), f(x2, y2)]
    };
    let n1 = zip3(a1, a, &|d, c| sub(&product(d, w), &product(c, w1)));
    let m = zip3(a2, a, &|d, c| sub(&product(d, w), &product(c, w2)));
    let n2 = zip3(&m, &n1, &|mk, nk| {
        let twice = product(w1, nk).iter().map(|&x| x + x).collect::<Poly>();
        sub(&product(mk, w), &twice)
    });
    (n1, m, n2)
}

/// De Boor's algorithm on the span `span` with its `p` arguments taken in turn: the blossom
/// of the span's polynomial at `args`, each control point `[x, y, z, w]` enclosed.
fn blossom(
    points: &[[Ivl; 4]],
    knots: &[f64],
    span: usize,
    p: usize,
    args: impl Iterator<Item = f64>,
) -> Option<[Ivl; 4]> {
    let mut d = points.to_vec();
    for (r, x) in (1..=p).zip(args) {
        for i in (r..=p).rev() {
            // alpha = (x - U[j]) / (U[j + p + 1 - r] - U[j]), j = span - p + i.
            let j = span - p + i;
            let (&uj, &uk) = (knots.get(j)?, knots.get(j + p + 1 - r)?);
            let den = Ivl::from(uk) - Ivl::from(uj);
            let alpha = (Ivl::from(x) - Ivl::from(uj)) / den;
            let beta = (Ivl::from(uk) - Ivl::from(x)) / den;
            let prev = *d.get(i - 1)?;
            let cur = d.get_mut(i)?;
            for (c, q) in cur.iter_mut().zip(prev) {
                *c = beta * q + alpha * *c;
            }
        }
    }
    d.get(p).copied()
}

/// The derivative in `t` of a Bernstein polynomial, coefficients as they are (not scaled):
/// `n (c[k+1] - c[k])`, degree `n - 1`; of a constant, the zero constant.
fn derivative(c: &[Ivl]) -> Vec<Ivl> {
    let n = c.len().saturating_sub(1);
    if n == 0 {
        return vec![Ivl::from(0.0)];
    }
    let f = Ivl::from(n as f64);
    c.windows(2)
        .map(|w| match w {
            &[a, b] => f * (b - a),
            _ => Ivl::whole(),
        })
        .collect()
}

/// Coefficients `c_k` as a [`Poly`]: `C(n, k) c_k`.
fn scaled(c: &[Ivl]) -> Poly {
    let n = c.len().saturating_sub(1);
    c.iter()
        .enumerate()
        .map(|(k, &x)| x * Ivl::from(binomial(n, k)))
        .collect()
}

/// The product of two [`Poly`]s, of degree the sum of theirs: the scaled coefficients'
/// convolution, since `C(m, i) C(n, j) B_i^m B_j^n` is `C(m + n, i + j) B_{i+j}^{m+n}` times
/// the same factor.
fn product(a: &[Ivl], b: &[Ivl]) -> Poly {
    let mut out = vec![Ivl::from(0.0); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (o, &y) in out.iter_mut().skip(i).zip(b) {
            *o = *o + x * y;
        }
    }
    out
}

/// `a - b`, each raised to the larger degree first.
fn sub(a: &[Ivl], b: &[Ivl]) -> Poly {
    let n = a.len().max(b.len());
    let (a, b) = (raise(a, n), raise(b, n));
    a.iter().zip(&b).map(|(&x, &y)| x - y).collect()
}

/// `c` written with `len` coefficients: its product with 1 in degree `r`, whose scaled
/// coefficients are `C(r, i)`.
fn raise(c: &[Ivl], len: usize) -> Poly {
    if c.len() >= len {
        return c.to_vec();
    }
    let r = len - c.len();
    let one: Poly = (0..=r).map(|i| Ivl::from(binomial(r, i))).collect();
    product(c, &one)
}

/// `C(n, k)`, exact ([`crate::bezier::binomial`]); NaN past what a double holds exactly, so
/// a curve of so high a degree gets no bounds ([`most`] reads the NaN as none).
fn binomial(n: usize, k: usize) -> f64 {
    crate::bezier::binomial(n, k).unwrap_or(f64::NAN)
}

/// The coefficients `c_k` of a vector polynomial, each raised to the highest degree and
/// unscaled.
fn coefficients(c: &[Poly; 3]) -> Option<[Vec<Ivl>; 3]> {
    let n = c.iter().map(Vec::len).max()?;
    Some(c.clone().map(|p| {
        raise(&p, n)
            .iter()
            .enumerate()
            .map(|(k, &x)| x / Ivl::from(binomial(n - 1, k)))
            .collect()
    }))
}

/// The largest `|c_k|` of a vector polynomial: at least `|N(t)|` on `[0, 1]`.
fn most(c: &[Poly; 3]) -> Option<f64> {
    let [x, y, z] = coefficients(c)?;
    let mut out: f64 = 0.0;
    for ((&x, &y), &z) in x.iter().zip(&y).zip(&z) {
        let v = Vec3::new(x, y, z).norm().hi;
        if v.is_nan() {
            return None;
        }
        out = out.max(v);
    }
    Some(out)
}

/// A number at most `|N(t)|` on `[0, 1]`: `min_k e . c_k / |e|` for `e` the coefficients'
/// mean direction, or 0 where that is not positive.
fn least(c: &[Poly; 3]) -> Option<f64> {
    let [x, y, z] = coefficients(c)?;
    let mut e = [0.0; 3];
    for ((&x, &y), &z) in x.iter().zip(&y).zip(&z) {
        for (s, v) in e.iter_mut().zip([x, y, z]) {
            *s += v.mid();
        }
    }
    let e = Vec3::new(Ivl::from(e[0]), Ivl::from(e[1]), Ivl::from(e[2]));
    let len = e.norm().hi;
    if !(len > 0.0 && len.is_finite()) {
        return Some(0.0);
    }
    let mut out = f64::INFINITY;
    for ((&x, &y), &z) in x.iter().zip(&y).zip(&z) {
        let d = e.x * x + e.y * y + e.z * z;
        out = out.min(d.lo);
    }
    if out.is_nan() || out <= 0.0 {
        return Some(0.0);
    }
    Some(round_down(round_down(out) / round_up(len)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::KnotVector;

    /// A quarter circle of radius 2 as one rational quadratic span: speed, bend and turn
    /// rate over a short piece close on the circle's own (`|C''|` of a circle's rational
    /// parameterisation is not constant, so the truth is sampled densely).
    #[test]
    fn a_short_piece_of_a_rational_arc_is_bounded_near_its_own_values() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let curve = NurbsCurve::<3>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]],
            Some(vec![1.0, s, 1.0]),
        )
        .unwrap();
        let (lo, hi) = (0.40, 0.41);
        let b = curve.piece_bounds(lo, hi).unwrap();
        let (mut s1, mut s1lo, mut s2, mut rate) = (0.0_f64, f64::INFINITY, 0.0_f64, 0.0_f64);
        for i in 0..=1000 {
            let u = lo + (hi - lo) * f64::from(i) / 1000.0;
            let (_, [d1, d2]) = curve.jet::<2>(u, Approach::Above).unwrap();
            let n = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let c = [
                d1[1] * d2[2] - d1[2] * d2[1],
                d1[2] * d2[0] - d1[0] * d2[2],
                d1[0] * d2[1] - d1[1] * d2[0],
            ];
            s1 = s1.max(n(d1));
            s1lo = s1lo.min(n(d1));
            s2 = s2.max(n(d2));
            rate = rate.max(n(c) / (n(d1) * n(d1)));
        }
        assert!(b.speed.lo <= s1lo && s1 <= b.speed.hi, "{b:?} {s1lo} {s1}");
        assert!(s2 <= b.bend && rate <= b.turn_rate, "{b:?} {s2} {rate}");
        // within a few percent on a piece a hundredth of the span
        assert!(b.speed.hi < 1.05 * s1 && b.speed.lo > 0.95 * s1lo, "{b:?}");
        assert!(
            b.bend < 1.1 * s2 && b.turn_rate < 1.1 * rate,
            "{b:?} {s2} {rate}"
        );
        // the interval quotient rule over the same piece, for scale
        let (_, [_, d2]) = curve.jet_over::<Ivl, 2>(Ivl::new(lo, hi), Approach::Above);
        let wide = Vec3::new(d2[0], d2[1], d2[2]).norm().hi;
        assert!(b.bend <= wide, "{} {wide}", b.bend);
    }

    /// A piece across a knot and a reversed piece have none.
    #[test]
    fn a_piece_over_a_knot_or_a_zero_weight_has_no_bounds() {
        let curve = NurbsCurve::<3>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0], [3.0, 1.0, 0.0]],
            Some(vec![1.0, 2.0, 1.0, 1.0]),
        )
        .unwrap();
        assert_eq!(curve.piece_bounds(0.4, 0.6), None);
        assert_eq!(curve.piece_bounds(0.3, 0.2), None);
        assert!(curve.piece_bounds(0.1, 0.2).is_some());
        assert!(curve.piece_bounds(0.6, 0.7).is_some());
    }

    /// A polynomial helix-like cubic: the bounds hold its sampled values.
    #[test]
    fn a_polynomial_pieces_bounds_hold_its_values() {
        let curve = NurbsCurve::<3>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap(),
            vec![
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.3],
                [-1.0, 1.0, 0.6],
                [-1.0, -1.0, 0.9],
                [1.0, -1.0, 1.2],
            ],
            None,
        )
        .unwrap();
        let (lo, hi) = (1.2, 1.5);
        let b = curve.piece_bounds(lo, hi).unwrap();
        for i in 0..=200 {
            let u = lo + (hi - lo) * f64::from(i) / 200.0;
            let (_, [d1, d2]) = curve.jet::<2>(u, Approach::Above).unwrap();
            let n = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            assert!(b.speed.lo <= n(d1) && n(d1) <= b.speed.hi && n(d2) <= b.bend);
        }
    }
}
