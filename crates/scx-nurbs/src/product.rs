// Written for solidcorex. Apache-2.0.
//! Products of a B-spline function and a curve, sums of curves, and derivative curves (nurbs
//! slices 7 and 8).
//!
//! A scalar B-spline function is a [`NurbsCurve<1>`]: the pin's `CurveFunction` (SMLib's
//! `NL_CFUN`) is a polynomial curve of one coordinate with its own storage, here the curve.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `CurveFunction::multiply_func` (`N_CrvFuncMultiplyCrvFunc`) | [`NurbsCurve::times`] on a [`NurbsCurve<1>`] |
//! | `CurveFunction::multiply_crv` (`N_CrvFuncMultiplyCrv`) | [`NurbsCurve::times`]: `f C`, the weights' function raised to the product's degree |
//! | `CurveFunction::multiply_crv_4d` (`N_CrvFuncMultiplyCrv4d`) | [`NurbsCurve::reweighted`]: every homogeneous coordinate times `f` |
//! | `multiply` (the shared body), `bezier::func_multiply_*`, `product_matrix` | `multiply`, per piece on [`elevation_matrix`] (the same band matrix) |
//! | `CurveFunction::deriv` (`N_CrvFuncDeriv`) | [`NurbsCurve::derivative_curve`] |
//! | `CurveFunction::refine` | [`NurbsCurve::insert_knot`], once per missing breakpoint |
//! | `make_knots_compatible` (the products' knot merge) | `map_domain` and the exact breakpoint union below |
//! | `Curve::sum_diff` (`N_CrvSumDiffCrv`) | [`NurbsCurve::sum`], [`NurbsCurve::difference`] |
//!
//! The product runs the pin's loop: each pair of Bezier pieces is extracted by insertion,
//! multiplied, and the knots between neighbouring products are removed down to the
//! multiplicity the product keeps, `max(q + m_f, p + m_g)` (`m_f`, `m_g` the factors'
//! multiplicities there, zero where a factor has no knot), with the pin's operation order on
//! every coefficient.
//!
//! Deviations from the pin:
//! - Nothing is changed in place. The pin rescales the knots of the operand with the shorter
//!   domain onto the other's (so its callers see their input change); here the product is
//!   over the longer domain (the curve's on a tie) and both inputs are left as they are.
//! - Ends and knots are compared exactly. The pin treats domains whose ends are within
//!   `1e-12` as the same and merges knots within it; here two knots a hair apart stay two
//!   (as [`CompatibleCurves::from_curves`](crate::CompatibleCurves::from_curves)).
//! - Every function has degree at least 1 ([`KnotVector`]), so the pin's degree-0 special
//!   case and the constant `p`-th derivative function have no counterpart: a derivative
//!   curve is of degree at least 1 and no more discontinuous than a curve can be, so its
//!   order is at most `p - max(1, m)` for the largest interior multiplicity `m`
//!   ([`NurbsError::DerivativeOrder`]); the pin divides by the zero knot difference of a
//!   higher order (`ZeroDerivative`).
//! - A rational factor or a rational curve's derivative curve is [`NurbsError::Rational`]
//!   (the pin's functions are polynomial by type), and an unclamped input
//!   [`NurbsError::Unclamped`] (the pin indexes past such a knot vector).
//! - Sums take the pin's two routes: polynomial curves are raised to one degree and knot
//!   vector ([`CompatibleCurves::from_curves`](crate::CompatibleCurves::from_curves)) and
//!   their points added; when either is rational the sum is `(N_a D_b + N_b D_a) / (D_a D_b)`
//!   by the products above. The pin merges knots within `1e-12`; here they stay two.
//! - The function product rounds as the curve product, `m (f g)` per term; the pin's
//!   scalar Bezier product rounds `(m f) g`.

use std::borrow::Cow;

use crate::bezier::elevation_matrix;
use crate::compatible::map_domain;
use crate::curve::{MISSING_POINT, split_weights};
use crate::point::{Control, Weighted};
use crate::{CompatibleCurves, KnotVector, MAX_DEGREE, NurbsCurve, NurbsError, Result};

impl<const D: usize> NurbsCurve<D> {
    /// The product `f C` of the function `f` and the curve, of degree `p + q`: for a
    /// rational curve the homogeneous points are scaled by `f` and the weights are the
    /// curve's own, raised to the product's degree (the pin's `multiply_crv`), so the
    /// point at each parameter is `f(u) C(u)`. On a [`NurbsCurve<1>`] it is the product of
    /// two functions (`multiply_func`).
    ///
    /// The product is over the longer of the two domains, the other's parameter mapped
    /// affinely onto it (the curve's domain when they are as long).
    ///
    /// # Errors
    ///
    /// [`NurbsError::Rational`] for a rational `f`; [`NurbsError::Unclamped`] unless both
    /// knot vectors are clamped; [`NurbsError::Degree`] when `p + q` passes
    /// [`MAX_DEGREE`]; [`NurbsError::PointNotFinite`] when a coefficient overflows; the
    /// knot vector's errors when the domain mapping rounds two knots together.
    pub fn times(&self, f: &NurbsCurve<1>) -> Result<Self> {
        let (f, c) = prepared(f, self)?;
        if c.is_rational() {
            let (knots, h) = multiply(&f, &c, homogeneous, |g: Weighted<D>, s| Weighted {
                point: g.point.map(|x| s * x),
                weight: g.weight,
            })?;
            let (weighted, weights) = split_weights(h);
            Self::from_homogeneous(knots, weighted, weights)
        } else {
            let (knots, h) = multiply(
                &f,
                &c,
                |c| c.points().to_vec(),
                |g: [f64; D], s| g.map(|x| s * x),
            )?;
            Self::new(knots, h, None)
        }
    }

    /// The curve with every homogeneous coordinate times `f`, weights included (the pin's
    /// `multiply_crv_4d`): the same points, weights `f w` at degree `p + q`, so a positive
    /// `f` changes only the parametrisation's speed. A polynomial curve is taken with unit
    /// weights. Domains as [`NurbsCurve::times`].
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::times`]; [`NurbsError::Weight`] where `f` makes a weight zero or
    /// negative.
    pub fn reweighted(&self, f: &NurbsCurve<1>) -> Result<Self> {
        let (f, c) = prepared(f, self)?;
        let (knots, h) = multiply(&f, &c, homogeneous, |g: Weighted<D>, s| Weighted {
            point: g.point.map(|x| s * x),
            weight: s * g.weight,
        })?;
        let (weighted, weights) = split_weights(h);
        Self::from_homogeneous(knots, weighted, weights)
    }

    /// The `d`-th derivative of a polynomial curve as a curve of degree `p - d` (the pin's
    /// `CurveFunction::deriv`, A3.3 applied `d` times); `d = 0` is the curve itself.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Rational`] for a rational curve; [`NurbsError::Unclamped`] unless the
    /// knots are clamped; [`NurbsError::DerivativeOrder`] when `d` passes `p - max(1, m)`,
    /// `m` the largest interior knot multiplicity (degree 0, or a derivative that jumps);
    /// [`NurbsError::PointNotFinite`] when a coefficient overflows.
    pub fn derivative_curve(&self, d: usize) -> Result<Self> {
        if self.is_rational() {
            return Err(NurbsError::Rational);
        }
        if !self.knot_vector().is_clamped() {
            return Err(NurbsError::Unclamped);
        }
        if d == 0 {
            return Ok(self.clone());
        }
        let p = self.degree();
        let (lo, hi) = (self.domain().min(), self.domain().max());
        let m = self
            .knot_vector()
            .breakpoints()
            .filter(|&(k, _)| lo < k && k < hi)
            .map(|(_, m)| m)
            .max()
            .unwrap_or(0);
        let max = p.saturating_sub(m.max(1));
        if d > max {
            return Err(NurbsError::DerivativeOrder { order: d, max });
        }
        let u = self.knots();
        let mut ft = self.points().to_vec();
        let n = ft.len() - 1;
        for k in 1..=d {
            let c = (p - k + 1) as f64;
            for i in 0..=n - k {
                let (Some(&high), Some(&low)) = (u.get(i + p + 1), u.get(i + k)) else {
                    return Err(MISSING_POINT);
                };
                let alf = c / (high - low);
                let next = *ft.get(i + 1).ok_or(MISSING_POINT)?;
                let Some(this) = ft.get_mut(i) else {
                    return Err(MISSING_POINT);
                };
                for (x, y) in this.iter_mut().zip(next) {
                    *x = alf * (y - *x);
                }
            }
        }
        ft.truncate(n - d + 1);
        let (first, last) = (u.first().copied(), u.last().copied());
        let (Some(first), Some(last), Some(inner)) = (first, last, u.get(p + 1..=n)) else {
            return Err(MISSING_POINT);
        };
        let ends = p - d + 1;
        let mut v = vec![first; ends];
        v.extend_from_slice(inner);
        v.extend(std::iter::repeat_n(last, ends));
        Self::new(KnotVector::new(p - d, v)?, ft, None)
    }
}

/// The curve's homogeneous control points, unit weights for a polynomial curve.
impl<const D: usize> NurbsCurve<D> {
    /// The curve `C + other` (the pin's `sum_diff` with `Plus`), over the longer of the two
    /// domains, the other's parameter mapped affinely onto it (this curve's domain when they
    /// are as long). Polynomial curves give a polynomial curve at the higher degree on the
    /// union of their knots; when either is rational the sum is the rational curve
    /// `(N_a D_b + N_b D_a) / (D_a D_b)` of the numerators `N` and denominators `D`.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Unclamped`] unless both knot vectors are clamped; the errors of
    /// [`NurbsCurve::elevate`] (polynomial curves) or of [`NurbsCurve::times`] (rational);
    /// [`NurbsError::PointNotFinite`] when a point overflows.
    pub fn sum(&self, other: &Self) -> Result<Self> {
        self.combined(other, |a, b| a + b)
    }

    /// The curve `C - other` (the pin's `sum_diff` with `Minus`), as [`NurbsCurve::sum`].
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::sum`].
    pub fn difference(&self, other: &Self) -> Result<Self> {
        self.combined(other, |a, b| a - b)
    }

    fn combined(&self, other: &Self, op: impl Fn(f64, f64) -> f64) -> Result<Self> {
        if !self.knot_vector().is_clamped() || !other.knot_vector().is_clamped() {
            return Err(NurbsError::Unclamped);
        }
        let (a, b) = on_one_domain(self, other)?;
        let add = |p: &[[f64; D]], q: &[[f64; D]]| -> Vec<[f64; D]> {
            p.iter()
                .zip(q)
                .map(|(x, y)| {
                    let mut r = *x;
                    for (r, &y) in r.iter_mut().zip(y) {
                        *r = op(*r, y);
                    }
                    r
                })
                .collect()
        };
        if !a.is_rational() && !b.is_rational() {
            let both = CompatibleCurves::from_curves(&[a.into_owned(), b.into_owned()])?;
            let n = both.knot_vector().point_count();
            let (p, q) = both.points().split_at(n);
            return Self::new(both.knot_vector().clone(), add(p, q), None);
        }
        let (num_a, den_a) = parts(&a)?;
        let (num_b, den_b) = parts(&b)?;
        let den = den_b.times(&den_a)?;
        let left = num_a.times(&den_b)?;
        let right = num_b.times(&den_a)?;
        if left.knots() != right.knots() || left.knots() != den.knots() {
            return Err(NurbsError::Defect {
                why: "a rational sum's products differ in knots",
            });
        }
        let weights = den.points().iter().map(|&[w]| w).collect();
        Self::from_homogeneous(
            den.knot_vector().clone(),
            add(left.points(), right.points()),
            weights,
        )
    }
}

/// `a` and `b` on one domain: the shorter mapped onto the longer, `b` onto `a` on a tie.
fn on_one_domain<'a, const D: usize>(
    a: &'a NurbsCurve<D>,
    b: &'a NurbsCurve<D>,
) -> Result<(Cow<'a, NurbsCurve<D>>, Cow<'a, NurbsCurve<D>>)> {
    let (a0, a1) = (a.domain().min(), a.domain().max());
    let (b0, b1) = (b.domain().min(), b.domain().max());
    if (a0, a1) == (b0, b1) {
        Ok((Cow::Borrowed(a), Cow::Borrowed(b)))
    } else if b1 - b0 > a1 - a0 {
        Ok((map_domain(a, b0, b1)?, Cow::Borrowed(b)))
    } else {
        Ok((Cow::Borrowed(a), map_domain(b, a0, a1)?))
    }
}

/// The numerator (homogeneous points as a polynomial curve) and the denominator (the
/// weights as a function) of a curve; unit weights for a polynomial one.
fn parts<const D: usize>(c: &NurbsCurve<D>) -> Result<(NurbsCurve<D>, NurbsCurve<1>)> {
    let kv = c.knot_vector().clone();
    match (c.weighted_points(), c.weights()) {
        (Some(weighted), Some(weights)) => Ok((
            NurbsCurve::new(kv.clone(), weighted.to_vec(), None)?,
            NurbsCurve::new(kv, weights.iter().map(|&w| [w]).collect(), None)?,
        )),
        _ => Ok((
            c.clone(),
            NurbsCurve::new(kv, vec![[1.0]; c.points().len()], None)?,
        )),
    }
}

fn homogeneous<const D: usize>(c: &NurbsCurve<D>) -> Vec<Weighted<D>> {
    match (c.weighted_points(), c.weights()) {
        (Some(weighted), Some(weights)) => weighted
            .iter()
            .zip(weights)
            .map(|(&point, &weight)| Weighted { point, weight })
            .collect(),
        _ => c
            .points()
            .iter()
            .map(|&point| Weighted { point, weight: 1.0 })
            .collect(),
    }
}

type Pair<'a, const D: usize> = (Cow<'a, NurbsCurve<1>>, Cow<'a, NurbsCurve<D>>);

/// `f` and `c` checked and on one domain: the longer one, the curve's on a tie (the pin's
/// `make_knots_compatible` rescaling).
fn prepared<'a, const D: usize>(f: &'a NurbsCurve<1>, c: &'a NurbsCurve<D>) -> Result<Pair<'a, D>> {
    if f.is_rational() {
        return Err(NurbsError::Rational);
    }
    if !f.knot_vector().is_clamped() || !c.knot_vector().is_clamped() {
        return Err(NurbsError::Unclamped);
    }
    let degree = f.degree() + c.degree();
    if degree > MAX_DEGREE {
        return Err(NurbsError::Degree {
            degree,
            max: MAX_DEGREE,
        });
    }
    let (f0, f1) = (f.domain().min(), f.domain().max());
    let (c0, c1) = (c.domain().min(), c.domain().max());
    if (f0, f1) == (c0, c1) {
        Ok((Cow::Borrowed(f), Cow::Borrowed(c)))
    } else if f1 - f0 > c1 - c0 {
        Ok((Cow::Borrowed(f), map_domain(c, f0, f1)?))
    } else {
        Ok((map_domain(f, c0, c1)?, Cow::Borrowed(c)))
    }
}

/// `curve` with every interior breakpoint of `other` it lacks inserted once (the pin's
/// refinement before the product).
fn refined<'a, const D: usize>(
    curve: &'a NurbsCurve<D>,
    other: &KnotVector,
) -> Result<Cow<'a, NurbsCurve<D>>> {
    let (lo, hi) = (curve.domain().min(), curve.domain().max());
    let mut out = Cow::Borrowed(curve);
    for (k, _) in other.breakpoints().filter(|&(k, _)| lo < k && k < hi) {
        if curve.knot_vector().multiplicity(k) == 0 {
            out = Cow::Owned(out.insert_knot(k, 1)?);
        }
    }
    Ok(out)
}

/// `v[i]`.
fn at<T: Copy>(v: &[T], i: isize) -> Result<T> {
    usize::try_from(i)
        .ok()
        .and_then(|i| v.get(i).copied())
        .ok_or(MISSING_POINT)
}

/// `v[i] = x`.
fn put<T>(v: &mut [T], i: isize, x: T) -> Result<()> {
    let slot = usize::try_from(i)
        .ok()
        .and_then(|i| v.get_mut(i))
        .ok_or(MISSING_POINT)?;
    *slot = x;
    Ok(())
}

/// The product of the function `f0` and the curve `c0`, on one domain: its knot vector and
/// control. `form` reads a curve's control in the form the product works on, and `scale(g, s)`
/// is `s` times one such coefficient. The pin's `multiply` loop.
fn multiply<P: Control, const D: usize>(
    f0: &NurbsCurve<1>,
    c0: &NurbsCurve<D>,
    form: impl Fn(&NurbsCurve<D>) -> Vec<P>,
    scale: impl Fn(P, f64) -> P,
) -> Result<(KnotVector, Vec<P>)> {
    let (fv, cv) = (f0.knot_vector(), c0.knot_vector());
    let f1 = refined(f0, cv)?;
    let c1 = refined(c0, fv)?;
    let g = form(&c1);
    let f: Vec<f64> = f1.points().iter().map(|&[x]| x).collect();
    let (rk, sk) = (f1.knots(), c1.knots());
    let to = |x: usize| isize::try_from(x).map_err(|_| MISSING_POINT);
    let (pu, qu) = (f1.degree(), c1.degree());
    let (p, q) = (to(pu)?, to(qu)?);
    let pq = p + q;
    let (mr, ms) = (to(rk.len())? - 1, to(sk.len())? - 1);
    let nsr = f1.knot_vector().span_count();
    if nsr != c1.knot_vector().span_count() {
        return Err(NurbsError::Defect {
            why: "a product's factors differ in spans after the breakpoint union",
        });
    }
    let nh = to(nsr)? * pq;
    let mt = nh + pq + 1;
    let len = |x: isize| usize::try_from(x + 1).map_err(|_| MISSING_POINT);
    let mut h = vec![P::ZERO; len(nh)?];
    let mut t = vec![0.0; len(mt)?];
    let (mut fb, mut fnx) = (vec![0.0; pu + 1], vec![0.0; pu + 1]);
    let (mut gb, mut gn) = (vec![P::ZERO; qu + 1], vec![P::ZERO; qu + 1]);
    let mut fg = vec![P::ZERO; pu + qu + 1];
    let (mut alfr, mut omar) = (vec![0.0; pu + 1], vec![0.0; pu + 1]);
    let (mut alfs, mut omas) = (vec![0.0; qu + 1], vec![0.0; qu + 1]);
    let pm = elevation_matrix(pu, qu)?;

    let (mut ar, mut br, mut as_, mut bs) = (p, p + 1, q, q + 1);
    let (mut find, mut kind, mut rem): (isize, isize, isize) = (1, pq + 1, -1);
    for i in 0..=pq {
        put(&mut t, i, at(sk, as_)?)?;
    }
    for i in 0..=p {
        put(&mut fb, i, at(&f, i)?)?;
    }
    for j in 0..=q {
        put(&mut gb, j, at(&g, j)?)?;
    }
    put(&mut h, 0, scale(at(&g, 0)?, at(&f, 0)?))?;

    // Extract the next pair of Bezier pieces, multiply them, and remove the knot between
    // this product and the last.
    while br < mr && bs < ms {
        let i0 = br;
        while br < mr && at(rk, br)? == at(rk, br + 1)? {
            br += 1;
        }
        let mlr = br - i0 + 1;
        let j0 = bs;
        while bs < ms && at(sk, bs)? == at(sk, bs + 1)? {
            bs += 1;
        }
        let mls = bs - j0 + 1;
        // A knot only the refinement put there: the factor is smooth across it.
        let knot = at(rk, br)?;
        let mir = if mlr == 1 && fv.multiplicity(knot) == 0 {
            0
        } else {
            mlr
        };
        let mis = if mls == 1 && cv.multiplicity(at(sk, bs)?) == 0 {
            0
        } else {
            mls
        };
        let mi = if mis == 0 {
            q + mir
        } else if mir == 0 {
            p + mis
        } else {
            (q + mir).max(p + mis)
        };
        let (rr, rs, tt) = (p - mlr, q - mls, pq - mi);
        let lbz = if rem > 0 { (rem + 2) / 2 } else { 1 };
        let rbz = if tt > 0 { pq - (tt + 1) / 2 } else { pq };

        if rr > 0 {
            let num = at(rk, br)? - at(rk, ar)?;
            let mut k = p;
            while k > mlr {
                let a = num / (at(rk, ar + k)? - at(rk, ar)?);
                put(&mut alfr, k - mlr - 1, a)?;
                put(&mut omar, k - mlr - 1, 1.0 - a)?;
                k -= 1;
            }
            for j in 1..=rr {
                let (save, s) = (rr - j, mlr + j);
                let mut k = p;
                while k >= s {
                    let v = at(&alfr, k - s)? * at(&fb, k)? + at(&omar, k - s)? * at(&fb, k - 1)?;
                    put(&mut fb, k, v)?;
                    k -= 1;
                }
                put(&mut fnx, save, at(&fb, p)?)?;
            }
        }
        if rs > 0 {
            let num = at(sk, bs)? - at(sk, as_)?;
            let mut k = q;
            while k > mls {
                let a = num / (at(sk, as_ + k)? - at(sk, as_)?);
                put(&mut alfs, k - mls - 1, a)?;
                put(&mut omas, k - mls - 1, 1.0 - a)?;
                k -= 1;
            }
            for j in 1..=rs {
                let (save, s) = (rs - j, mls + j);
                let mut k = q;
                while k >= s {
                    let v = P::combine(
                        at(&alfs, k - s)?,
                        at(&gb, k)?,
                        at(&omas, k - s)?,
                        at(&gb, k - 1)?,
                    );
                    put(&mut gb, k, v)?;
                    k -= 1;
                }
                put(&mut gn, save, at(&gb, q)?)?;
            }
        }

        // The product of the two Bezier pieces, from `lbz` on.
        for i in lbz..=pq {
            let row = usize::try_from(i)
                .ok()
                .and_then(|i| pm.get(i))
                .ok_or(MISSING_POINT)?;
            let mut c = P::ZERO;
            for j in (i - q).max(0)..=p.min(i) {
                c = c.blend(at(row, j)?, scale(at(&gb, i - j)?, at(&fb, j)?));
            }
            put(&mut fg, i, c)?;
        }

        // Remove the knot between the last product and this one.
        if rem > 1 {
            let mut first = kind - 2;
            let (sb, sa) = (at(sk, bs)?, at(sk, as_)?);
            let den = sb - sa;
            let bet = (sb - at(&t, kind - 1)?) / den;
            let omb = 1.0 - bet;
            for (k, last) in (1..rem).zip(kind..) {
                let (mut i, mut j) = (first, last);
                let mut l = j - kind + 1;
                while j - i > k {
                    if i < find {
                        let ti = at(&t, i)?;
                        let alf = (sb - ti) / (sa - ti);
                        let v = P::combine(alf, at(&h, i)?, 1.0 - alf, at(&h, i - 1)?);
                        put(&mut h, i, v)?;
                    }
                    if j >= lbz {
                        let v = if j - k <= kind - pq + rem {
                            let gam = (sb - at(&t, j - k)?) / den;
                            P::combine(gam, at(&fg, l)?, 1.0 - gam, at(&fg, l + 1)?)
                        } else {
                            P::combine(bet, at(&fg, l)?, omb, at(&fg, l + 1)?)
                        };
                        put(&mut fg, l, v)?;
                    }
                    i += 1;
                    j -= 1;
                    l -= 1;
                }
                first -= 1;
            }
        }

        // The knots and coefficients this pass settles.
        if ar != p && as_ != q {
            let sa = at(sk, as_)?;
            for _ in 0..pq - rem {
                put(&mut t, kind, sa)?;
                kind += 1;
            }
        }
        for i in lbz..=rbz {
            put(&mut h, find, at(&fg, i)?)?;
            find += 1;
        }

        if br < mr && bs < ms {
            for i in 0..rr {
                put(&mut fb, i, at(&fnx, i)?)?;
            }
            for i in rr..=p {
                put(&mut fb, i, at(&f, br - p + i)?)?;
            }
            for j in 0..rs {
                put(&mut gb, j, at(&gn, j)?)?;
            }
            for j in rs..=q {
                put(&mut gb, j, at(&g, bs - q + j)?)?;
            }
            ar = br;
            br += 1;
            rem = pq - mi;
            as_ = bs;
            bs += 1;
        } else {
            let sb = at(sk, bs)?;
            for _ in 0..=pq {
                put(&mut t, kind, sb)?;
                kind += 1;
            }
        }
    }

    let (n, m) = if find < nh + 1 {
        (find - 1, kind - 1)
    } else {
        (nh, mt)
    };
    h.truncate(len(n)?);
    t.truncate(len(m)?);
    Ok((KnotVector::new(pu + qu, t)?, h))
}
