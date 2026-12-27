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

use crate::{Approach, KnotVector, NurbsCurve};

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

/// A polynomial curve's piece of one knot span as the Bernstein coefficients of `C - o`
/// (`o` the span's first control point), each enclosed ([`NurbsCurve::bezier_piece`]). Its
/// parts are read off them by de Casteljau's algorithm ([`BezierPiece::split_at`]), with no
/// blossom of the curve's own, and its speed and bend off their hulls
/// ([`BezierPiece::bounds`], PF3791).
#[derive(Debug, Clone, PartialEq)]
pub struct BezierPiece {
    lo: f64,
    hi: f64,
    c: [Vec<Ivl>; 3],
}

impl BezierPiece {
    /// The piece's parameters, `lo < hi`.
    #[must_use]
    pub const fn range(&self) -> (f64, f64) {
        (self.lo, self.hi)
    }

    /// The piece's parts `[lo, mid]` and `[mid, hi]`: de Casteljau's algorithm at
    /// `t = (mid - lo) / (hi - lo)`, `t` enclosed, so each part's coefficients enclose its own.
    /// `None` where `mid` is not strictly inside.
    #[must_use]
    pub fn split_at(&self, mid: f64) -> Option<(Self, Self)> {
        if !(self.lo < mid && mid < self.hi) {
            return None;
        }
        let t = (Ivl::from(mid) - Ivl::from(self.lo)) / (Ivl::from(self.hi) - Ivl::from(self.lo));
        let s = Ivl::from(1.0) - t;
        let mut left: [Vec<Ivl>; 3] = Default::default();
        let mut right: [Vec<Ivl>; 3] = Default::default();
        for ((c, l), r) in self.c.iter().zip(&mut left).zip(&mut right) {
            let mut d = c.clone();
            l.push(*d.first()?);
            r.push(*d.last()?);
            for level in 1..d.len() {
                let n = d.len() - level;
                for i in 0..n {
                    let next = *d.get(i + 1)?;
                    let cur = d.get_mut(i)?;
                    *cur = s * *cur + t * next;
                }
                l.push(*d.first()?);
                r.push(*d.get(n - 1)?);
            }
            r.reverse();
        }
        Some((
            Self {
                lo: self.lo,
                hi: mid,
                c: left,
            },
            Self {
                lo: mid,
                hi: self.hi,
                c: right,
            },
        ))
    }

    /// [`PieceBounds`] of the piece with no turn rate (`turn_rate` infinite): its speed and
    /// bend off the hulls of `C'` and `C''`, as [`NurbsCurve::piece_bounds`] reads them with
    /// no weight. The turn rate's cross products, which cost more than the rest, are left to
    /// a caller that bounds it otherwise. `None` where the arithmetic does not stay finite.
    #[must_use]
    pub fn bounds(&self) -> Option<PieceBounds> {
        let a1 = self.c.clone().map(|c| derivative(&c));
        let a2 = a1.clone().map(|c| derivative(&c));
        let (a1, a2) = (a1.map(|c| scaled(&c)), a2.map(|c| scaled(&c)));
        let (n1_most, n1_least, n2_most) = (most(&a1)?, least(&a1)?, most(&a2)?);
        // d/du = s d/dt.
        let s = Ivl::from(1.0) / (Ivl::from(self.hi) - Ivl::from(self.lo));
        let speed_hi = (s * Ivl::from(n1_most)).hi;
        let speed_lo = if n1_least > 0.0 {
            (s * Ivl::from(n1_least)).lo.max(0.0)
        } else {
            0.0
        };
        let bend = (s * s * Ivl::from(n2_most)).hi;
        (speed_hi.is_finite() && bend.is_finite()).then_some(PieceBounds {
            speed: Ivl::new(speed_lo, speed_hi),
            bend,
            turn_rate: f64::INFINITY,
        })
    }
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

    /// The Bernstein points of a polynomial curve over `[lo, hi]`, a piece of one knot span,
    /// each coordinate enclosed: the blossoms `B(lo^(p-k), hi^k)` of the curve's own points
    /// and knots, as [`NurbsCurve::bezier_piece`] reads them, with the span's first point added
    /// back. `None` for a rational curve and where `[lo, hi]` is not such a piece.
    #[must_use]
    pub fn bezier_points(&self, lo: f64, hi: f64) -> Option<Vec<[Ivl; 3]>> {
        if self.is_rational() {
            return None;
        }
        let ([x, y, z, _], o) = self.piece_coefficients(lo, hi)?;
        let at = |c: &Poly, k: usize, o: f64| c.get(k).map(|&v| v + Ivl::from(o));
        (0..x.len())
            .map(|k| Some([at(&x, k, o[0])?, at(&y, k, o[1])?, at(&z, k, o[2])?]))
            .collect()
    }

    /// [`BezierPiece`] of a polynomial curve over `[lo, hi]`, a piece of one knot span.
    /// `None` for a rational curve and where `[lo, hi]` is not such a piece.
    #[must_use]
    pub fn bezier_piece(&self, lo: f64, hi: f64) -> Option<BezierPiece> {
        if self.is_rational() {
            return None;
        }
        let ([x, y, z, _], _) = self.piece_coefficients(lo, hi)?;
        Some(BezierPiece {
            lo,
            hi,
            c: [x, y, z],
        })
    }

    /// The Bernstein coefficients (not scaled) of `(w (C - o), w)` over `[lo, hi]`, a piece
    /// of one knot span, each enclosed, with `o` (the span's first control point): the
    /// blossoms `B(lo^(p-k), hi^k)` from the curve's own control points and knots. A rational
    /// curve's points are held both as its control points `P` and as its stored numerators
    /// `Q` over the weights: the two differ by the rounding of `Q / w`, which no other step here
    /// encloses. `None` where `[lo, hi]` is not such a piece.
    pub(crate) fn piece_coefficients(&self, lo: f64, hi: f64) -> Option<([Poly; 4], [f64; 3])> {
        let kv = self.knot_vector();
        let span = piece_span(kv, lo, hi)?;
        let p = self.degree();
        let points = self.points().get(span.checked_sub(p)?..=span)?;
        let &[o0, o1, o2] = points.first()?;
        let o = [o0, o1, o2];
        // De Boor's control points `(w (P - o), w)`, enclosed, with `(Q - w o, w)`.
        let homogeneous: Vec<[Ivl; 4]> = match self.weights().zip(self.weighted_points()) {
            Some((w, q)) => points
                .iter()
                .zip(w.get(span - p..=span)?)
                .zip(q.get(span - p..=span)?)
                .map(|((&[x, y, z], &wq), &[qx, qy, qz])| {
                    let w = Ivl::from(wq);
                    let c = |a: f64, q: f64, b: f64| {
                        let b = Ivl::from(b);
                        (w * (Ivl::from(a) - b)).hull(Ivl::from(q) - w * b)
                    };
                    [c(x, qx, o[0]), c(y, qy, o[1]), c(z, qz, o[2]), w]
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
        let mut coef: [Poly; 4] = Default::default();
        for c in coefficients_on(&homogeneous, kv, span, lo, hi) {
            for (poly, x) in coef.iter_mut().zip(c?) {
                poly.push(x);
            }
        }
        Some((coef, o))
    }
}

/// The Bernstein coefficients over `[lo, hi]`, a piece of one knot span of `knots`, of the
/// homogeneous curve whose control points `(w P, w)` are enclosed by `points`: the blossoms
/// `B(lo^(p-k), hi^k)`, each enclosed, so they hold those of every curve whose control points
/// `points` hold. Past either end of the domain the end span's polynomial continues, as a
/// curve's does. `None` where `[lo, hi]` is not such a piece, or `points` are not one for each
/// basis function or one of the span's has an end that is not a number: at a knot a control
/// point is taken as it stands, so no arithmetic would widen it to the whole line.
#[must_use]
pub fn enclosed_piece(
    knots: &KnotVector,
    points: &[[Ivl; 4]],
    lo: f64,
    hi: f64,
) -> Option<Vec<[Ivl; 4]>> {
    let span = piece_span(knots, lo, hi)?;
    let points = points.get(span.checked_sub(knots.degree())?..=span)?;
    if points
        .iter()
        .flatten()
        .any(|x| x.lo.is_nan() || x.hi.is_nan())
    {
        return None;
    }
    coefficients_on(points, knots, span, lo, hi).collect()
}

/// The span `[lo, hi]` is a piece of, the end spans continued past the domain; `None` where a
/// knot lies strictly inside or `lo < hi` are not two numbers.
fn piece_span(knots: &KnotVector, lo: f64, hi: f64) -> Option<usize> {
    if !(lo < hi && lo.is_finite() && hi.is_finite()) {
        return None;
    }
    // Not at the middle: between two neighbouring numbers that rounds to one of them, and at
    // `hi` it is the next span.
    let span = knots.span_of(lo, Approach::Above);
    let u = knots.knots();
    let (&a, &b) = (u.get(span)?, u.get(span + 1)?);
    let (low, high) = knots.ends();
    // The end spans continue past the domain, as the curve does.
    ((lo >= a || a <= low) && (hi <= b || b >= high)).then_some(span)
}

/// The coefficients of the span's polynomial on `[lo, hi]` in order, `points` its control
/// points: coefficient `k` is the blossom at `lo` `p - k` times and `hi` `k` times.
fn coefficients_on(
    points: &[[Ivl; 4]],
    knots: &KnotVector,
    span: usize,
    lo: f64,
    hi: f64,
) -> impl Iterator<Item = Option<[Ivl; 4]>> {
    let p = knots.degree();
    (0..=p).map(move |k| {
        let args = (0..p).map(|r| if r < p - k { lo } else { hi });
        blossom(points, knots.knots(), span, p, args)
    })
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
            // With a positive knot interval an endpoint selects one
            // control exactly. Repeated knots make this common on full spans.
            if uj < uk {
                if x == uk {
                    continue;
                }
                if x == uj {
                    *d.get_mut(i)? = *d.get(i - 1)?;
                    continue;
                }
            }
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

    /// A polynomial piece's bounds hold its sampled values within the full bounds (a hair
    /// tighter: no weight is divided in), and its halves' by de Casteljau's algorithm are the
    /// blossoms' to rounding and hold theirs; a rational curve has no such piece (PF3791).
    #[test]
    fn a_bezier_pieces_halves_hold_their_values() {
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
        let n = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let holds = |b: &PieceBounds, lo: f64, hi: f64| {
            (0..=200).all(|i| {
                let u = lo + (hi - lo) * f64::from(i) / 200.0;
                let (_, [d1, d2]) = curve.jet::<2>(u, Approach::Above).unwrap();
                b.speed.lo <= n(d1) && n(d1) <= b.speed.hi && n(d2) <= b.bend
            })
        };
        let piece = curve.bezier_piece(1.2, 1.5).unwrap();
        let (full, b) = (
            curve.piece_bounds(1.2, 1.5).unwrap(),
            piece.bounds().unwrap(),
        );
        assert!(full.speed.lo <= b.speed.lo && b.speed.hi <= full.speed.hi && b.bend <= full.bend);
        assert!(b.bend >= 0.999_999 * full.bend && b.turn_rate == f64::INFINITY);
        assert!(holds(&b, 1.2, 1.5));
        let mid = 0.5 * (1.2 + 1.5);
        let (l, r) = piece.split_at(mid).unwrap();
        assert_eq!((l.range(), r.range()), ((1.2, mid), (mid, 1.5)));
        for (part, (lo, hi)) in [(&l, (1.2, mid)), (&r, (mid, 1.5))] {
            let (got, own) = (part.bounds().unwrap(), curve.piece_bounds(lo, hi).unwrap());
            assert!(holds(&got, lo, hi));
            assert!(
                (got.bend - own.bend).abs() <= 1e-9 * own.bend,
                "{got:?} {own:?}"
            );
        }
        assert_eq!(piece.split_at(1.2), None);
        assert_eq!(curve.bezier_piece(0.5, 1.5), None);
        let arc = NurbsCurve::<3>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]],
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap();
        assert_eq!(arc.bezier_piece(0.4, 0.41), None);
    }

    #[test]
    fn a_whole_bezier_span_keeps_the_enclosed_controls_exactly() {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.]).unwrap();
        let net: Vec<_> = (0..7)
            .map(|i| {
                let x = f64::from(i);
                [
                    Ivl::new(x, x + 0.125),
                    Ivl::from(-x),
                    Ivl::from(1e8 + x),
                    Ivl::from(1. + x),
                ]
            })
            .collect();
        assert_eq!(enclosed_piece(&knots, &net, 0., 1.).unwrap(), net[..4]);
        assert_eq!(enclosed_piece(&knots, &net, 1., 2.).unwrap(), net[3..]);
        let part = enclosed_piece(&knots, &net, 1., 1.5).unwrap();
        assert_eq!(part[0], net[3]);
        assert!(part[3][1].lo <= -4.5 && part[3][1].hi >= -4.5);
    }

    /// A control point that is not a number gives no piece, whether its place in the span is
    /// read at a knot or inside; one known only to lie on the whole line stays that, and does not
    /// reach the coefficients that do not depend on it.
    #[test]
    fn a_control_point_that_is_no_number_gives_no_piece() {
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let one = [Ivl::from(1.0); 4];
        for bad in 0..3 {
            for x in [Ivl::from(f64::NAN), Ivl::new(0.0, f64::NAN)] {
                let mut net = [one; 3];
                net[bad][1] = x;
                assert_eq!(enclosed_piece(&knots, &net, 0.0, 1.0), None);
                assert_eq!(enclosed_piece(&knots, &net, 0.25, 0.5), None);
            }
        }
        let mut net = [one; 3];
        net[2][0] = Ivl::whole();
        assert_eq!(enclosed_piece(&knots, &net, 0.0, 1.0).unwrap(), net);
        let inside = enclosed_piece(&knots, &net, 0.0, 0.5).unwrap();
        assert_eq!(inside[0], one);
        assert_eq!(inside[2][0], Ivl::whole());
    }

    /// Repeated knots inside, minus zero for zero, and an argument one step off a knot: at the knot
    /// the control is taken, beside it the blossom is still held.
    #[test]
    fn only_the_knot_itself_takes_a_control_as_it_stands() {
        let knots = KnotVector::new(2, vec![-1., -1., -1., 0., 0., 1., 1., 1.]).unwrap();
        let net: Vec<[Ivl; 4]> = [3.0, 5.0, 11.0, 6.0, 2.0]
            .map(|x| [Ivl::from(x), Ivl::from(-x), Ivl::from(0.1), Ivl::from(1.0)])
            .to_vec();
        for zero in [0.0, -0.0] {
            assert_eq!(enclosed_piece(&knots, &net, -1.0, zero).unwrap(), net[..3]);
            assert_eq!(enclosed_piece(&knots, &net, zero, 1.0).unwrap(), net[2..]);
        }
        // `B(a, a) = 11 (1 - a)^2 + 12 a (1 - a) + 2 a^2 = 11 - 10 a + a^2`, `a` just past the
        // double knot: 1.25 steps of a double under 11, so between two of them
        let a = f64::EPSILON;
        let c = enclosed_piece(&knots, &net, a, 1.0).unwrap();
        let step = 8.0 * f64::EPSILON;
        assert!(c[0][0].lo <= 11.0 - 2.0 * step && c[0][0].hi >= 11.0 - step);
        assert_eq!(c[2], net[4]);
    }

    /// `(x, y, z, w) = (u^2, 1 / 1024 + u, 0, 1)` as a quadratic on knots 0, 1, 2: over `[1.5, 3]`,
    /// past its end, the coefficients are the blossoms `(a b, 1 / 1024 + (a + b) / 2)`, held
    /// closely, and still held where each control point is known only to 1e-6.
    #[test]
    fn an_enclosed_net_holds_the_continued_curves_coefficients() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let y = |a: f64, b: f64| 1.0 / 1024.0 + 0.5 * (a + b);
        // the control points: the blossoms at the knots (0, 0), (0, 1), (1, 2), (2, 2)
        let net = [(0.0, 0.0), (0.0, 1.0), (1.0, 2.0), (2.0, 2.0)].map(|(a, b)| [a * b, y(a, b)]);
        for spread in [0.0, 1e-6] {
            let about = |v: f64| Ivl::new(v - spread, v + spread);
            let net = net.map(|[x, y]| [about(x), about(y), Ivl::from(0.0), Ivl::from(1.0)]);
            let c = enclosed_piece(&knots, &net, 1.5, 3.0).unwrap();
            assert_eq!(c.len(), 3);
            for ([cx, cy, cz, cw], (a, b)) in c.iter().zip([(1.5, 1.5), (1.5, 3.0), (3.0, 3.0)]) {
                for (got, v) in [(cx, a * b), (cy, y(a, b)), (cz, 0.0), (cw, 1.0)] {
                    assert!(got.lo <= v && v <= got.hi, "{got:?} {v}");
                    assert!(got.hi - got.lo <= 40.0 * spread + 1e-13, "{got:?} {v}");
                }
            }
            assert_eq!(
                enclosed_piece(&knots, &net, 0.5, 1.5),
                None,
                "a knot inside"
            );
            assert_eq!(
                enclosed_piece(&knots, &net[..2], 1.5, 3.0),
                None,
                "a net too short"
            );
        }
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
