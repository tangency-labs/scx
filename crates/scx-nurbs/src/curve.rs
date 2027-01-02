// Written for solidcorex. Apache-2.0.
//! NURBS curves as plain data: validated construction, evaluation with derivatives, knot
//! insertion, splitting and degree elevation.
//!
//! The algorithms and their arithmetic order follow solidcore at the pin:
//! - `nurbs_crv::crv_eval` (the point, A4.1);
//! - `nurbs_crv::crv_derivs` with `rational_basis_derivs_into` (derivatives, A3.2 and the
//!   rational basis functions' quotient rule);
//! - `crv_tool::p1::Curve::insert_knot` (A5.1) and `nurbs_crv::crv_split`;
//! - `crv_tool::p1::Curve::elevate_degree` (A5.9) with `bezier::elevate_degree`, up to its
//!   knot removal, which differs (below).
//!
//! Where the pin's knot insertion combines two control points with `CPoint::combine2`, this
//! uses the affine form (`CPoint::affine2`, [`Control::affine`]), which keeps a coordinate
//! equal in both points exactly, so insertion and splitting keep a plane exactly. Its factors
//! are the pin's `alpha` and `1 - alpha`, except in [`NurbsCurve::embed`], which takes the
//! second from its own knot difference as the pin's `spline_space::embed` does
//! ([`Factors::Direct`], PF1828). Degree elevation keeps the pin's `combine2`: its Bezier sums
//! lose that exactness anyway.
//!
//! Degree elevation does not keep the pin's knot removal. A5.9 solves each removal's
//! equations from both ends to a fixed middle one; across a span many times shorter than
//! its neighbours that divides by a ratio near zero at every step, and the result can be
//! anything (`1e99` off at degree 15). Here the equation dropped is the one that minimises
//! a tracked bound on the rounding, and an elevation whose bound passes
//! [`ELEVATION_ERROR`] is [`NurbsError::Unstable`]. The answers differ from the pin's where
//! the pin's are wrong (`pin_defects` in `scx-difftest`).

use core::fmt;
use std::borrow::Cow;
use std::sync::{Arc, OnceLock};

use scx_num::consts::ELEVATION_ERROR;
use scx_num::eft::{less_product, two_sum};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{norm3_upper, round_up};

use crate::basis::{FULL, SMALL, check_order, derivs_into, values_into};
use crate::bezier::{HomogeneousSpan, elevate_into, elevation_matrix};
use crate::homogeneous::one_weight_gap;
use crate::point::{Control, Weighted};
use crate::run_tree::RunTree;
use crate::span_tree::SpanTree;
use crate::{Approach, KnotVector, MAX_DEGREE, NurbsError, Result};

/// A control point, knot or scratch index the built curve's invariants rule out: a bug.
pub(crate) const MISSING_POINT: NurbsError = NurbsError::Defect {
    why: "a curve routine read an index its counts rule out",
};

/// A NURBS curve in `D` dimensions: a [`KnotVector`] of degree `p`, `m - p` control points,
/// and for a rational curve one positive weight per point.
///
/// Built only by [`NurbsCurve::new`] or [`NurbsCurve::from_homogeneous`], which check that
/// no interior knot repeats more than `p` times (the curve is C0,
/// [`KnotVector::check_continuous`]), the counts, that every coordinate is finite and that
/// every weight is positive and finite.
/// Outside the domain the curve continues each end piece.
///
/// Equality and `Debug` read the curve's data only, never its [`SpanTree`] or
/// [`RunTree`] cache.
#[derive(Clone)]
pub struct NurbsCurve<const D: usize> {
    knots: KnotVector,
    /// The control points `P[i]`.
    points: Vec<[f64; D]>,
    rational: Option<Rational<D>>,
    /// The span tree, built on first use ([`NurbsCurve::span_tree`]); a clone shares it.
    span_tree: OnceLock<Arc<SpanTree<D>>>,
    /// The run tree, made on first use ([`NurbsCurve::run_tree`]); a clone shares it.
    run_tree: OnceLock<Arc<RunTree<D>>>,
}

/// The stored control point `h` (`P`, or `w P` of a rational curve or surface with weight `w`)
/// less `c` (`c w`), and how far the point it stands for lies from its exact place, rounded up.
///
/// The numerator is moved, not `P`: `(P - c) w` is another point than `w P - c w` by the rounding
/// of the stored `w P`, which far from the origin is all of a small distance.
#[must_use]
pub fn less_point(h: [f64; 3], w: Option<f64>, c: [f64; 3]) -> ([f64; 3], f64) {
    let (mut to, mut off) = ([0.0; 3], [0.0; 3]);
    for (((to, off), h), c) in to.iter_mut().zip(&mut off).zip(h).zip(c) {
        (*to, *off) = match w {
            // no move along this axis: nothing is rounded
            _ if c == 0.0 => (h, 0.0),
            None => two_sum(h, -c),
            Some(w) => less_product(h, c, w),
        };
    }
    let off = norm3_upper(off);
    (
        to,
        w.map_or(off, |w| if off == 0.0 { 0.0 } else { round_up(off / w) }),
    )
}

impl NurbsCurve<3> {
    /// The curve moved by `-c`, its stored numerators kept ([`less_point`]), and how far at most
    /// a point of it on its domain lies from its exact place: a point there is a mean of the
    /// control points, so the most any of them is off. Past the domain it says nothing.
    ///
    /// # Errors
    ///
    /// The curve's own cause where a moved point is not finite.
    pub fn less(&self, c: [f64; 3]) -> Result<(Self, f64)> {
        let mut off = 0.0_f64;
        let mut less = |h: [f64; 3], w: Option<f64>| {
            let (to, by) = less_point(h, w, c);
            off = off.max(by);
            to
        };
        let knots = self.knots.clone();
        let moved = match &self.rational {
            None => Self::new(
                knots,
                self.points.iter().map(|&p| less(p, None)).collect(),
                None,
            )?,
            Some(r) => {
                let to = r.weighted.iter().zip(&r.weights);
                let weighted = to.map(|(&h, &w)| less(h, Some(w))).collect();
                Self::from_homogeneous(knots, weighted, r.weights.clone())?
            }
        };
        Ok((moved, off))
    }

    /// The first and last knot span that `[lo, hi]` lies in, the end ones standing for what is
    /// past the domain, and how many control points they read.
    ///
    /// An end that is NaN could lie anywhere: the spans go on to the domain's end on that side.
    #[must_use]
    pub fn spans_over(&self, lo: f64, hi: f64) -> (usize, usize, usize) {
        let lo = if lo.is_nan() { f64::NEG_INFINITY } else { lo };
        let hi = if hi.is_nan() { f64::INFINITY } else { hi };
        let first = self.knots.span_of(lo, Approach::Above);
        let last = self.knots.span_of(hi, Approach::Below).max(first);
        (first, last, last - first + self.degree() + 1)
    }

    /// [`NurbsCurve::less`] of the spans over `[lo, hi]` alone ([`NurbsCurve::spans_over`]):
    /// their knots and control points as they are stored, so the same curve there, and past
    /// the domain's end where they hold the end span. How far a point is off is bounded on the
    /// domain only: infinite where `[lo, hi]` runs past it.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::less`]; the knots' own cause where these spans are no knot vector;
    /// [`NurbsError::ParameterNotFinite`] for an end that is NaN.
    // perf: a copy of the control points of those spans, however long the curve.
    pub fn less_over(&self, c: [f64; 3], lo: f64, hi: f64) -> Result<(Self, f64)> {
        for parameter in [lo, hi] {
            if parameter.is_nan() {
                return Err(NurbsError::ParameterNotFinite { parameter });
            }
        }
        let (p, (first, last, _)) = (self.degree(), self.spans_over(lo, hi));
        let from = first.checked_sub(p).ok_or(MISSING_POINT)?;
        let own = self.knots.knots().get(from..=last + p + 1);
        let knots = KnotVector::new(p, own.ok_or(MISSING_POINT)?.to_vec())?;
        let held = self.points.get(from..=last).ok_or(MISSING_POINT)?;
        let part = match &self.rational {
            None => Self::from_valid_parts(knots, held.to_vec(), None),
            Some(r) => {
                let w = r.weights.get(from..=last).ok_or(MISSING_POINT)?;
                let h = r.weighted.get(from..=last).ok_or(MISSING_POINT)?;
                let rational = Some((w.to_vec(), h.to_vec()));
                Self::from_valid_parts(knots, held.to_vec(), rational)
            }
        };
        let (moved, off) = part.less(c)?;
        let d = self.domain();
        let inside = d.min() <= lo && hi <= d.max();
        Ok((moved, if inside { off } else { f64::INFINITY }))
    }
}

impl<const D: usize> PartialEq for NurbsCurve<D> {
    fn eq(&self, other: &Self) -> bool {
        self.knots == other.knots && self.points == other.points && self.rational == other.rational
    }
}

// The span and run trees are caches: the curve prints as it did before it had them.
#[expect(
    clippy::missing_fields_in_debug,
    reason = "the span and run trees are caches, not the curve"
)]
impl<const D: usize> fmt::Debug for NurbsCurve<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("NurbsCurve")
            .field("knots", &self.knots)
            .field("points", &self.points)
            .field("rational", &self.rational)
            .finish()
    }
}

/// The weights of a rational curve, and its homogeneous points `w P`.
#[derive(Debug, Clone, PartialEq)]
struct Rational<const D: usize> {
    weights: Vec<f64>,
    weighted: Vec<[f64; D]>,
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve with control points `points` on `knots`; rational with `weights`.
    pub fn new(
        knots: KnotVector,
        points: Vec<[f64; D]>,
        weights: Option<Vec<f64>>,
    ) -> Result<Self> {
        knots.check_continuous()?;
        check_points(&knots, &points)?;
        let rational = match weights {
            None => None,
            Some(weights) => {
                check_weights(&weights, points.len())?;
                let weighted: Vec<[f64; D]> = points
                    .iter()
                    .zip(&weights)
                    .map(|(p, &w)| p.map(|x| x * w))
                    .collect();
                check_finite(&weighted)?;
                Some(Rational { weights, weighted })
            }
        };
        Ok(Self {
            knots,
            points,
            rational,
            span_tree: OnceLock::new(),
            run_tree: OnceLock::new(),
        })
    }

    /// The rational curve with homogeneous control points `(weighted[i], weights[i])`, that
    /// is `P[i] = weighted[i] / weights[i]`.
    pub fn from_homogeneous(
        knots: KnotVector,
        weighted: Vec<[f64; D]>,
        weights: Vec<f64>,
    ) -> Result<Self> {
        knots.check_continuous()?;
        check_points(&knots, &weighted)?;
        check_weights(&weights, weighted.len())?;
        let points: Vec<[f64; D]> = weighted
            .iter()
            .zip(&weights)
            .map(|(p, &w)| p.map(|x| x / w))
            .collect();
        check_finite(&points)?;
        Ok(Self {
            knots,
            points,
            rational: Some(Rational { weights, weighted }),
            span_tree: OnceLock::new(),
            run_tree: OnceLock::new(),
        })
    }

    /// The curve of parts that already satisfy every invariant [`NurbsCurve::new`] checks,
    /// `weighted[i] = points[i] * weights[i]` for a rational curve.
    pub(crate) fn from_valid_parts(
        knots: KnotVector,
        points: Vec<[f64; D]>,
        rational: Option<(Vec<f64>, Vec<[f64; D]>)>,
    ) -> Self {
        let rational = rational.map(|(weights, weighted)| Rational { weights, weighted });
        Self {
            knots,
            points,
            rational,
            span_tree: OnceLock::new(),
            run_tree: OnceLock::new(),
        }
    }

    /// The cell of the curve's span tree ([`NurbsCurve::span_tree`]).
    pub(crate) const fn span_tree_cell(&self) -> &OnceLock<Arc<SpanTree<D>>> {
        &self.span_tree
    }

    /// The cell of the curve's run tree ([`NurbsCurve::run_tree`]).
    pub(crate) const fn run_tree_cell(&self) -> &OnceLock<Arc<RunTree<D>>> {
        &self.run_tree
    }

    /// The curve moved by `by`. Along an axis with no move the points and the numerators `w P` stay
    /// as they are stored, to the bit: a numerator made again from its point can differ by a
    /// rounding, and where large numerators cancel that is any distance of the curve. Along the
    /// others each is moved as it is stored, `P` by `by` and `w P` by `w by`, and rounded by itself.
    ///
    /// # Errors
    ///
    /// The curve's own cause where a moved point or its numerator is not finite.
    pub fn moved(&self, by: [f64; D]) -> Result<Self> {
        let mut points = self.points.clone();
        for p in &mut points {
            for (x, d) in p.iter_mut().zip(by) {
                if d != 0.0 {
                    *x += d;
                }
            }
        }
        check_finite(&points)?;
        let rational = match &self.rational {
            None => None,
            Some(r) => {
                let mut weighted = r.weighted.clone();
                for (h, &w) in weighted.iter_mut().zip(&r.weights) {
                    for (h, d) in h.iter_mut().zip(by) {
                        if d != 0.0 {
                            *h += d * w;
                        }
                    }
                }
                check_finite(&weighted)?;
                Some((r.weights.clone(), weighted))
            }
        };
        Ok(Self::from_valid_parts(self.knots.clone(), points, rational))
    }

    /// The knot vector.
    #[must_use]
    pub const fn knot_vector(&self) -> &KnotVector {
        &self.knots
    }

    /// The knots.
    #[must_use]
    pub fn knots(&self) -> &[f64] {
        self.knots.knots()
    }

    /// The degree `p`.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.knots.degree()
    }

    /// The domain `[U[p], U[m-p]]`.
    #[must_use]
    pub fn domain(&self) -> Extent1d {
        self.knots.domain()
    }

    /// The control points `P[i]`.
    #[must_use]
    pub fn points(&self) -> &[[f64; D]] {
        &self.points
    }

    /// The weights of a rational curve.
    #[must_use]
    pub fn weights(&self) -> Option<&[f64]> {
        self.rational.as_ref().map(|r| r.weights.as_slice())
    }

    /// The homogeneous points `w P` of a rational curve.
    #[must_use]
    pub fn weighted_points(&self) -> Option<&[[f64; D]]> {
        self.rational.as_ref().map(|r| r.weighted.as_slice())
    }

    /// Whether the curve has weights.
    #[must_use]
    pub const fn is_rational(&self) -> bool {
        self.rational.is_some()
    }

    /// The same curve with its weights multiplied by the power of two that brings the largest
    /// into `[1, 2)` ([`weights_near_one`]): the curve itself where they are already so (or it
    /// is not rational); `None` where the scaling is not exact.
    #[must_use]
    pub fn weights_near_one(&self) -> Option<Cow<'_, Self>> {
        let Some(weights) = self.weights() else {
            return Some(Cow::Borrowed(self));
        };
        match weights_near_one(weights)? {
            Cow::Borrowed(_) => Some(Cow::Borrowed(self)),
            Cow::Owned(scaled) => Self::new(self.knots.clone(), self.points.clone(), Some(scaled))
                .ok()
                .map(Cow::Owned),
        }
    }

    /// The control points as a polynomial curve where every weight is one number, on the same
    /// knots, with a certified bound of its distance from this curve at the same parameters over
    /// the domain (as `NurbsSurface::as_polynomial`). `None` where the weights differ; a
    /// polynomial curve is itself, at 0.
    ///
    /// The common weight cancels algebraically, but the curve is made of the stored products
    /// `w P`, which are rounded ([`NurbsCurve::weighted_points`], [`one_weight_gap`]). The bound
    /// is of the points and says nothing of the derivatives, unless it is 0: then the two are one
    /// curve.
    #[must_use]
    pub fn as_polynomial(&self) -> Option<(Cow<'_, Self>, f64)> {
        let Some(Rational { weights, weighted }) = &self.rational else {
            return Some((Cow::Borrowed(self), 0.0));
        };
        let gap = one_weight_gap(&self.points, weighted, weights)?;
        let twin = Self::from_valid_parts(self.knots.clone(), self.points.clone(), None);
        Some((Cow::Owned(twin), gap))
    }

    /// The two control points of a curve that is the straight segment between them at an even
    /// pace, as it stands: degree 1, two points, polynomial. The curve is at the first where its
    /// domain starts and at the second where it ends. `None` for any other curve, a straight one
    /// of more points too, and every rational one: it is evaluated from its weighted points
    /// divided by the weights, which even under one weight can round off the control points.
    #[must_use]
    pub fn segment(&self) -> Option<[[f64; D]; 2]> {
        let &[a, b] = self.points() else {
            return None;
        };
        (self.degree() == 1 && self.weights().is_none()).then_some([a, b])
    }

    /// The point `C(u)`, on the piece `side` picks at a knot ([`Approach`]).
    ///
    /// Errors when `u` is not finite, or when the evaluation is not finite
    /// ([`NurbsError::Degenerate`]: a knot difference rounds to zero, which needs a span far
    /// shorter than `u`'s magnitude, or a value overflows).
    pub fn point(&self, u: f64, side: Approach) -> Result<[f64; D]> {
        let span = self.knots.span(u, side)?;
        let point = if self.degree() < SMALL {
            self.point_n::<SMALL>(u, span)
        } else {
            self.point_n::<FULL>(u, span)
        };
        Some(point.ok_or(MISSING_POINT)?)
            .filter(|c| c.iter().all(|x| x.is_finite()))
            .ok_or(NurbsError::Degenerate { parameter: u })
    }

    /// [`NurbsCurve::point`] with scratch width `N > p`; `None` only past an index the span
    /// invariants rule out.
    fn point_n<const N: usize>(&self, u: f64, span: usize) -> Option<[f64; D]> {
        let p = self.degree();
        let mut n = [0.0; N];
        values_into(self.knots.window(span)?, u, &mut n);
        let local = span - p..=span;
        match &self.rational {
            None => {
                let mut c = [0.0; D];
                for (&alpha, q) in n.iter().zip(self.points.get(local)?) {
                    c = c.blend(alpha, *q);
                }
                Some(c)
            }
            Some(r) => {
                let mut c = [0.0; D];
                let mut w = 0.0;
                let pairs = r
                    .weighted
                    .get(local.clone())?
                    .iter()
                    .zip(r.weights.get(local)?);
                for (&alpha, (q, &wq)) in n.iter().zip(pairs) {
                    c = c.blend(alpha, *q);
                    w += alpha * wq;
                }
                Some(c.map(|x| x / w))
            }
        }
    }

    /// `C(u)` and its derivatives `C^(k)(u)` for `k < K`, on the piece `side` picks.
    ///
    /// Errors as [`NurbsCurve::point`], and when `K - 1` is above
    /// [`MAX_ORDER`](crate::MAX_ORDER).
    pub fn derivs<const K: usize>(&self, u: f64, side: Approach) -> Result<[[f64; D]; K]> {
        check_order(K)?;
        let span = self.knots.span(u, side)?;
        let derivs = if self.degree() < SMALL {
            self.derivs_n::<SMALL, K>(u, span)
        } else {
            self.derivs_n::<FULL, K>(u, span)
        };
        Some(derivs.ok_or(MISSING_POINT)?)
            .filter(|c| c.iter().flatten().all(|x| x.is_finite()))
            .ok_or(NurbsError::Degenerate { parameter: u })
    }

    /// [`NurbsCurve::derivs`] with scratch width `N > p`.
    fn derivs_n<const N: usize, const K: usize>(
        &self,
        u: f64,
        span: usize,
    ) -> Option<[[f64; D]; K]> {
        let p = self.degree();
        let mut nd = [[0.0; N]; K];
        let window = self.knots.window(span)?;
        if let Some((values, derivs)) = nd.split_first_mut() {
            derivs_into(window, u, values, derivs)?;
        }
        let local = span - p..=span;
        let points = self.points.get(local.clone())?;
        let mut out = [[0.0; D]; K];
        match &self.rational {
            None => {
                // C^(k) = sum_i N^(k)[i] P[i]; for `k >= 1` the basis functions sum to zero,
                // so the points are taken about `derivative_origin` (as
                // [`NurbsCurve::jet`] does): where the points lie far from the origin, the
                // terms are then of their spread over the knot gaps.
                let first = crate::eval_over::derivative_origin(points)?;
                for (k, (c, row)) in out.iter_mut().zip(&nd).enumerate() {
                    for (&b, q) in row.iter().zip(points) {
                        let mut q = *q;
                        if k > 0 {
                            for (x, &o) in q.iter_mut().zip(&first) {
                                *x -= o;
                            }
                        }
                        *c = c.blend(b, q);
                    }
                }
            }
            Some(r) => {
                let weights = r.weights.get(local)?;
                // d[k] = sum_j w[j] N^(k)[j], the derivatives of the weight function.
                let mut d = [0.0; K];
                for (dk, row) in d.iter_mut().zip(&nd) {
                    for (&b, &w) in row.iter().zip(weights) {
                        *dk += w * b;
                    }
                }
                let d0 = *d.first()?;
                let binomials = pascal::<K>();
                // R^(k)[i] = (w[i] N^(k)[i] - sum_{j=1..=k} C(k, j) d[j] R^(k-j)[i]) / d[0],
                // then C^(k) = sum_i R^(k)[i] P[i].
                for (i, (&w, q)) in weights.iter().zip(points).enumerate() {
                    let mut col = [0.0; K];
                    for (k, (row, brow)) in nd.iter().zip(&binomials).enumerate() {
                        let (done, rest) = col.split_at_mut(k);
                        let mut v = w * *row.get(i)?;
                        for ((&b, &dj), &rk) in brow
                            .iter()
                            .skip(1)
                            .zip(d.iter().skip(1))
                            .zip(done.iter().rev())
                        {
                            v -= b * dj * rk;
                        }
                        *rest.first_mut()? = v / d0;
                    }
                    for (c, &rk) in out.iter_mut().zip(&col) {
                        *c = c.blend(rk, *q);
                    }
                }
            }
        }
        Some(out)
    }

    /// The same curve with the knot `u` inserted `times` times (A5.1).
    ///
    /// `u` must lie strictly inside the domain, and its multiplicity after the insertion
    /// must not exceed the degree.
    pub fn insert_knot(&self, u: f64, times: usize) -> Result<Self> {
        self.insert_knot_with(u, times, Factors::Complement)
    }

    /// [`NurbsCurve::insert_knot`] with each combination's second factor from its own knot
    /// difference, `(hi - u) / (hi - lo)`, not `1 - alpha` (the pin's
    /// `eval::pcurve::insert_guide_knot`, which its guide-curve restriction and its
    /// `spline_space::embed` insert with): beside a heavy weight a factor of a few ulps keeps
    /// its share of the point (PF1828).
    ///
    /// # Errors
    ///
    /// Those of [`NurbsCurve::insert_knot`].
    pub fn insert_knot_direct(&self, u: f64, times: usize) -> Result<Self> {
        self.insert_knot_with(u, times, Factors::Direct)
    }

    /// [`NurbsCurve::insert_knot`] with the factors `factors`.
    pub(crate) fn insert_knot_with(&self, u: f64, times: usize, factors: Factors) -> Result<Self> {
        let multiplicity = self.knots.check_insertion(u, times)?;
        if times == 0 {
            return Ok(self.clone());
        }
        let knots = self.knots.inserted(u, times)?;
        let span = self.knots.span_of(u, Approach::Above);
        let plan = Insertion {
            factors,
            knots: self.knots.knots(),
            degree: self.degree(),
            span,
            multiplicity,
            times,
            u,
        };
        match &self.rational {
            None => {
                let points = plan.points(&self.points).ok_or(MISSING_POINT)?;
                Self::new(knots, points, None)
            }
            Some(r) => {
                let (weighted, weights) = plan
                    .points(&r.homogeneous())
                    .map(split_weights)
                    .ok_or(MISSING_POINT)?;
                Self::from_homogeneous(knots, weighted, weights)
            }
        }
    }

    /// The curve with each knot of `knots` (distinct, in increasing order) raised to the
    /// multiplicity given with it where it has less: the curve that
    /// [`NurbsCurve::insert_knot`] gives with the knots inserted one after another, bit for
    /// bit, errors included, without building a curve per knot (PF2922:
    /// [`CompatibleCurves::from_curves`](crate::CompatibleCurves::from_curves) built and
    /// checked the whole curve for each knot of a union of thousands, quadratic in them).
    ///
    /// Each insertion is A5.1 on the points so far, made in one pass over them ([`raise`]): its
    /// new points are written from the same old points and knots with the same arithmetic
    /// ([`Insertion`]). A curve built per insertion is checked whole; the points
    /// an insertion does not write were checked before, so only its new ones are checked
    /// here. Where a check fails, the curve so far is built and that insertion made on it as
    /// [`NurbsCurve::insert_knot`] makes it, which gives its error.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsCurve::insert_knot`] for the first insertion that errs.
    pub(crate) fn with_knots_raised(&self, knots: &[(f64, usize)]) -> Result<Self> {
        let free = &mut |_| Ok::<_, core::convert::Infallible>(());
        let Ok(made) = self.with_knots_raised_paid(knots, Factors::Complement, free);
        made
    }

    /// [`with_knots_raised`](Self::with_knots_raised) with the factors `factors`, bit for bit what
    /// [`NurbsCurve::insert_knot_with`] gives knot by knot. `pay` is asked for `degree + 1` before
    /// each knot; what it answers ends the raising. The copy of the curve is the caller's to pay.
    pub(crate) fn with_knots_raised_paid<E>(
        &self,
        knots: &[(f64, usize)],
        factors: Factors,
        pay: &mut dyn FnMut(usize) -> core::result::Result<(), E>,
    ) -> core::result::Result<Result<Self>, E> {
        let degree = self.degree();
        let old = self.knots.knots();
        let made = match &self.rational {
            None => {
                let ok = |q: &[[f64; D]]| check_finite(q).is_ok();
                let new = raise(old, &self.points, degree, knots, factors, ok, pay)?;
                KnotVector::new(degree, new.knots)
                    .and_then(|kv| Ok((Self::new(kv, new.points, None)?, new.done)))
            }
            Some(r) => {
                let points = r.homogeneous();
                let new = raise(old, &points, degree, knots, factors, allowed, pay)?;
                let (weighted, weights) = split_weights(new.points);
                KnotVector::new(degree, new.knots)
                    .and_then(|kv| Ok((Self::from_homogeneous(kv, weighted, weights)?, new.done)))
            }
        };
        let (curve, done) = match made {
            Ok(made) => made,
            Err(e) => return Ok(Err(e)),
        };
        match knots.get(done..) {
            Some(&[(u, m), ref rest @ ..]) => {
                // Stopped at `u`: its insertion as `insert_knot` makes it gives the error.
                let have = curve.knots.multiplicity(u);
                match curve.insert_knot_with(u, m.saturating_sub(have), factors) {
                    Ok(curve) => curve.with_knots_raised_paid(rest, factors, pay),
                    Err(e) => Ok(Err(e)),
                }
            }
            _ => Ok(Ok(curve)),
        }
    }

    /// The runs of `degree + 1` homogeneous control points (weight 1 for a polynomial curve),
    /// one every `degree`, of [`with_knots_raised`](Self::with_knots_raised)'s curve, bit for
    /// bit, without making the curve; `None` where it errs or the runs do not end at its end.
    ///
    /// `pay` is asked before each knot, for the points its insertion makes: what it answers ends the
    /// raising.
    pub(crate) fn runs_raised<E>(
        &self,
        knots: &[(f64, usize)],
        pay: &mut dyn FnMut(usize) -> core::result::Result<(), E>,
    ) -> core::result::Result<Option<Vec<HomogeneousSpan<D>>>, E> {
        let (old, degree) = (self.knots.knots(), self.degree());
        match &self.rational {
            None => {
                let of = |&p: &[f64; D]| (p, 1.0);
                if knots.is_empty() {
                    return Ok(runs(&self.points, degree, of));
                }
                let ok = |q: &[[f64; D]]| check_finite(q).is_ok();
                let plain = Factors::Complement;
                let new = raise(old, &self.points, degree, knots, plain, ok, pay)?;
                Ok((new.done == knots.len())
                    .then(|| runs(&new.points, degree, of))
                    .flatten())
            }
            Some(r) => {
                let of = |q: &Weighted<D>| (q.point, q.weight);
                let points = r.homogeneous();
                if knots.is_empty() {
                    return Ok(runs(&points, degree, of));
                }
                let plain = Factors::Complement;
                let new = raise(old, &points, degree, knots, plain, allowed, pay)?;
                Ok((new.done == knots.len())
                    .then(|| runs(&new.points, degree, of))
                    .flatten())
            }
        }
    }

    /// The two pieces of the curve over `[U[p], u]` and `[u, U[m-p]]`, for `u` strictly
    /// inside the domain, as `crv_split` at the pin: `u` is inserted until its multiplicity
    /// is the degree, and each piece gets end knots of multiplicity `p + 1`.
    ///
    /// The pin's `Curve::split` first moves a `u` within `1e-6` of the domain length onto a
    /// knot; this splits at `u` as given.
    pub fn split(&self, u: f64) -> Result<(Self, Self)> {
        self.split_with(u, Factors::Complement)
    }

    /// [`NurbsCurve::split`] inserting with the factors `factors`.
    pub(crate) fn split_with(&self, u: f64, factors: Factors) -> Result<(Self, Self)> {
        self.knots.check_inside(u)?;
        let p = self.degree();
        let missing = p.saturating_sub(self.knots.multiplicity(u));
        let full = self.insert_knot_with(u, missing, factors)?;
        let knots = full.knots();
        let first = knots.partition_point(|&k| k < u);
        let after = knots.partition_point(|&k| k <= u);
        let ends = core::iter::repeat_n(u, p + 1);
        let (below, _) = knots.split_at(first);
        let (_, above) = knots.split_at(after);
        let left_knots = KnotVector::new(p, below.iter().copied().chain(ends.clone()).collect())?;
        let right_knots = KnotVector::new(p, ends.chain(above.iter().copied()).collect())?;
        let left_count = left_knots.point_count();
        let right_from = full.points.len() - right_knots.point_count();
        let piece = |knots: KnotVector, range: core::ops::Range<usize>| match &full.rational {
            None => {
                let points = full.points.get(range).ok_or(MISSING_POINT)?;
                Self::new(knots, points.to_vec(), None)
            }
            Some(r) => {
                let weighted = r.weighted.get(range.clone()).ok_or(MISSING_POINT)?;
                let weights = r.weights.get(range).ok_or(MISSING_POINT)?;
                Self::from_homogeneous(knots, weighted.to_vec(), weights.to_vec())
            }
        };
        Ok((
            piece(left_knots, 0..left_count)?,
            piece(right_knots, right_from..full.points.len())?,
        ))
    }

    /// The curve on the fewest of its spans that hold `lo..hi` with a knot past each end that is
    /// not the domain's, where that is at most half the curve; else `None`. Cutting a knot in
    /// reads and writes the `degree` spans beside it alone, so a cut at `lo` or `hi` gives the
    /// same bits on it as on the curve. `lo < hi`, both in the domain.
    // perf: two searches and a copy of the spans in between. A curve cut into its pieces one by one
    // costs its length, not the length times the pieces.
    pub(crate) fn around(&self, lo: f64, hi: f64) -> Result<Option<Self>> {
        let (p, knots, domain) = (self.degree(), self.knots(), self.domain());
        let from = if lo > domain.min() {
            knots.partition_point(|&k| k < lo).saturating_sub(p + 1)
        } else {
            0
        };
        // One past the last control point.
        let to = if hi < domain.max() {
            knots.partition_point(|&k| k <= hi)
        } else {
            self.points.len()
        };
        if 2 * to.saturating_sub(from) > self.points.len() {
            return Ok(None);
        }
        let near = knots.get(from..=to + p).ok_or(MISSING_POINT)?;
        let near = KnotVector::new(p, near.to_vec())?;
        let cut = match &self.rational {
            None => {
                let points = self.points.get(from..to).ok_or(MISSING_POINT)?;
                Self::new(near, points.to_vec(), None)?
            }
            Some(r) => {
                let weighted = r.weighted.get(from..to).ok_or(MISSING_POINT)?;
                let weights = r.weights.get(from..to).ok_or(MISSING_POINT)?;
                Self::from_homogeneous(near, weighted.to_vec(), weights.to_vec())?
            }
        };
        Ok(Some(cut))
    }

    /// The one polynomial (or rational) piece the curve is on `[a, b]`, its parameter counted
    /// from `a`: the piece at `s` is the curve at `a + s`, for `s` in `[0, b - a]`.
    ///
    /// On a span a few floats long there are too few parameters to read the curve at, however
    /// far it runs there. Counted from `a` there are as many as anywhere: the span's own knots
    /// are taken off exactly, the others within a rounding of their distance from it, which the
    /// evaluation makes anyway. The control points are the curve's.
    ///
    /// `None` where a knot lies strictly between `a` and `b`, or they are not in order inside
    /// the domain.
    // perf: one search and a copy of `p + 1` points, however long the curve.
    #[must_use]
    pub fn piece_from(&self, a: f64, b: f64) -> Option<Self> {
        let (p, knots) = (self.degree(), self.knots());
        let s = knots.partition_point(|&k| k <= a).checked_sub(1)?;
        let inside = s >= p && *knots.get(s)? <= a && a < b && b <= *knots.get(s + 1)?;
        if !inside {
            return None;
        }
        let near = knots.get(s - p..=s + p + 1)?.iter().map(|k| k - a);
        let knots = KnotVector::new(p, near.collect()).ok()?;
        let points = self.points.get(s - p..=s)?.to_vec();
        let weights = match self.weights() {
            Some(w) => Some(w.get(s - p..=s)?.to_vec()),
            None => None,
        };
        Self::new(knots, points, weights).ok()
    }

    /// The same curve with its degree raised by `times` (A5.9): every distinct knot gains
    /// `times` in multiplicity, so the continuity at each is kept.
    ///
    /// The end knots must have multiplicity `p + 1` ([`NurbsError::Unclamped`]), and
    /// `p + times` must not exceed
    /// [`MAX_DEGREE`](crate::MAX_DEGREE).
    ///
    /// Accuracy: the knots A5.9 inserts are removed again by extrapolation, each removal
    /// solved the way that bounds its rounding least (not A5.9's fixed middle), so
    /// near-coincident knots cost nothing. The bound still grows with the degree, fastest
    /// on uniform knots; when it passes [`ELEVATION_ERROR`] of the largest homogeneous
    /// coordinate, or a weight stops being positive or a point finite, this errs with
    /// [`NurbsError::Unstable`] (the pin returns the curve). Seeded curves up to degree 23
    /// come within `4e-11` of the exact curve; uniform knots raised to degree 28 or more are
    /// refused.
    pub fn elevate(&self, times: usize) -> Result<Self> {
        let p = self.degree();
        if p.saturating_add(times) > MAX_DEGREE {
            return Err(NurbsError::Degree {
                degree: p.saturating_add(times),
                max: MAX_DEGREE,
            });
        }
        if !self.knots.is_clamped() {
            return Err(NurbsError::Unclamped);
        }
        if times == 0 {
            return Ok(self.clone());
        }
        let dm = elevation_matrix(p, times)?;
        let plan = Elevation {
            knots: self.knots.knots(),
            degree: p,
            times,
            spans: self.knots.span_count(),
            matrix: &dm,
        };
        let lost = |e| match e {
            NurbsError::PointNotFinite { .. } | NurbsError::Weight { .. } => NurbsError::Unstable,
            e => e,
        };
        match &self.rational {
            None => {
                let (points, knots) = plan.points(&self.points)?;
                Self::new(KnotVector::new(p + times, knots)?, points, None).map_err(lost)
            }
            Some(r) => {
                let (points, knots) = plan.points(&r.homogeneous())?;
                let (weighted, weights) = split_weights(points);
                Self::from_homogeneous(KnotVector::new(p + times, knots)?, weighted, weights)
                    .map_err(lost)
            }
        }
    }
}

impl<const D: usize> Rational<D> {
    fn homogeneous(&self) -> Vec<Weighted<D>> {
        self.weighted
            .iter()
            .zip(&self.weights)
            .map(|(&point, &weight)| Weighted { point, weight })
            .collect()
    }
}

/// The runs of `degree + 1` of `points`, one every `degree`, each point by `of`; `None` where
/// the last does not end at the last point.
fn runs<P, const D: usize>(
    points: &[P],
    degree: usize,
    of: impl Fn(&P) -> ([f64; D], f64) + Copy,
) -> Option<Vec<HomogeneousSpan<D>>> {
    let mut out = Vec::with_capacity(points.len() / degree.max(1));
    let mut start = 0;
    while let Some(run) = points.get(start..=start + degree) {
        out.push(run.iter().map(of).collect());
        start += degree.max(1);
    }
    (start + 1 == points.len()).then_some(out)
}

/// Whether the homogeneous points `q` are ones a curve may have, as
/// [`NurbsCurve::from_homogeneous`] checks them.
fn allowed<const D: usize>(q: &[Weighted<D>]) -> bool {
    q.iter().all(|w| {
        w.weight > 0.0
            && w.weight.is_finite()
            && w.point
                .iter()
                .all(|x| x.is_finite() && (x / w.weight).is_finite())
    })
}

pub(crate) fn split_weights<const D: usize>(points: Vec<Weighted<D>>) -> (Vec<[f64; D]>, Vec<f64>) {
    points.into_iter().map(|q| (q.point, q.weight)).unzip()
}

fn check_points<const D: usize>(knots: &KnotVector, points: &[[f64; D]]) -> Result<()> {
    let expected = knots.point_count();
    if points.len() != expected {
        return Err(NurbsError::PointCount {
            count: points.len(),
            expected,
        });
    }
    check_finite(points)
}

pub(crate) fn check_finite<const D: usize>(points: &[[f64; D]]) -> Result<()> {
    match points.iter().position(|p| p.iter().any(|x| !x.is_finite())) {
        Some(index) => Err(NurbsError::PointNotFinite { index }),
        None => Ok(()),
    }
}

pub(crate) fn check_weights(weights: &[f64], count: usize) -> Result<()> {
    if weights.len() != count {
        return Err(NurbsError::WeightCount {
            count: weights.len(),
            expected: count,
        });
    }
    match weights.iter().position(|&w| !(w > 0.0 && w.is_finite())) {
        Some(index) => Err(NurbsError::Weight {
            index,
            weight: weights.get(index).copied().unwrap_or(f64::NAN),
        }),
        None => Ok(()),
    }
}

/// The rows `C(k, 0..K)` of Pascal's triangle for `k < K`, exact (`K <= MAX_ORDER + 1`).
fn pascal<const K: usize>() -> [[f64; K]; K] {
    let mut rows = [[0.0; K]; K];
    let mut prev = [0.0; K];
    for (k, row) in rows.iter_mut().enumerate() {
        if k == 0 {
            if let Some(v) = row.first_mut() {
                *v = 1.0;
            }
        } else {
            let mut left = 0.0;
            for (v, &pv) in row.iter_mut().zip(&prev).take(k + 1) {
                *v = left + pv;
                left = pv;
            }
        }
        prev = *row;
    }
    rows
}

/// `v[i]`.
fn get<T: Copy>(v: &[T], i: isize) -> Option<T> {
    v.get(usize::try_from(i).ok()?).copied()
}

/// `v[i] = x`.
fn set<T>(v: &mut [T], i: isize, x: T) -> Option<()> {
    *v.get_mut(usize::try_from(i).ok()?)? = x;
    Some(())
}

/// The control points of a knot insertion (A5.1).
pub(crate) struct Insertion<'a> {
    /// How the second factor of each combination is formed.
    pub(crate) factors: Factors,
    pub(crate) knots: &'a [f64],
    pub(crate) degree: usize,
    /// The span of `u` from above.
    pub(crate) span: usize,
    pub(crate) multiplicity: usize,
    pub(crate) times: usize,
    pub(crate) u: f64,
}

/// The two factors of an insertion's combination `alpha a + beta b`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Factors {
    /// `beta = 1 - alpha`: the pin's `crv_tool::p1::Curve::insert_knot` (A5.1), which the
    /// recorded insertion and split answers follow to the bit.
    Complement,
    /// `beta = (hi - u) / (hi - lo)`, from its own knot difference: the pin's
    /// `eval::pcurve::guide_factors`, which its `spline_space::embed` inserts with. Beside a
    /// heavy weight a factor of a few ulps keeps its share of the point (PF1828).
    Direct,
}

impl Insertion<'_> {
    pub(crate) fn points<P: Control>(&self, pw: &[P]) -> Option<Vec<P>> {
        let mut qw = vec![P::ZERO; pw.len() + self.times];
        self.points_into(pw, &mut qw, &mut Vec::with_capacity(self.degree + 1))?;
        Some(qw)
    }

    /// [`Insertion::points`] into `qw` (`pw.len() + times` long), with the scratch `rw`.
    pub(crate) fn points_into<P: Control>(
        &self,
        pw: &[P],
        qw: &mut [P],
        rw: &mut Vec<P>,
    ) -> Option<()> {
        let to = |x: usize| isize::try_from(x).ok();
        let (p, k, s, r) = (
            to(self.degree)?,
            to(self.span)?,
            to(self.multiplicity)?,
            to(self.times)?,
        );
        let n = to(pw.len())? - 1;
        if qw.len() != pw.len() + self.times {
            return None;
        }
        rw.clear();
        for i in 0..=p - s {
            rw.push(get(pw, k - p + i)?);
        }
        // The unaltered control points.
        for i in 0..=k - p {
            set(qw, i, get(pw, i)?)?;
        }
        for i in k - s..=n {
            set(qw, i + r, get(pw, i)?)?;
        }
        self.new_points(rw, qw, 0)
    }

    /// The new points of the insertion, `qw[k - p + 1..k - s + r]` (`k` the span, `s` the
    /// multiplicity, `r` the times), from the old ones `rw` (`pw[k - p..=k - s]`, used up as
    /// scratch), each written to `out[i - base]` for its index `i` in `qw`. Nothing else is
    /// read or written.
    fn new_points<P: Control>(&self, rw: &mut [P], out: &mut [P], base: usize) -> Option<()> {
        let base = isize::try_from(base).ok()?;
        let mut put = |i: isize, x: P| set(out, i - base, x);
        let (up, u) = (self.knots, self.u);
        let to = |x: usize| isize::try_from(x).ok();
        let (p, k, s, r) = (
            to(self.degree)?,
            to(self.span)?,
            to(self.multiplicity)?,
            to(self.times)?,
        );
        let mut l = k - p;
        for i in 1..=r {
            l = k - p + i;
            for j in 0..=p - i - s {
                let (lo, hi) = (get(up, l + j)?, get(up, k + j + 1)?);
                let alf = (u - lo) / (hi - lo);
                let beta = match self.factors {
                    Factors::Complement => 1.0 - alf,
                    Factors::Direct => (hi - u) / (hi - lo),
                };
                let c = P::affine(alf, beta, get(rw, j + 1)?, get(rw, j)?);
                set(rw, j, c)?;
            }
            put(l, get(rw, 0)?)?;
            put(k + r - i - s, get(rw, p - i - s)?)?;
        }
        for i in l + 1..k - s {
            put(i, get(rw, i - l)?)?;
        }
        Some(())
    }
}

/// What [`raise`] gives.
struct Raised<P> {
    knots: Vec<f64>,
    points: Vec<P>,
    /// How many entries of the list are done.
    done: usize,
    /// How many knots and points stood after the place of an insertion, and moved for it.
    #[cfg(test)]
    moved: usize,
}

/// [`NurbsCurve::with_knots_raised`] on a curve's `knots` and (homogeneous) `points` of degree
/// `degree`: each knot of `list` (distinct, increasing) is inserted where it has less than its
/// multiplicity there, by [`Insertion`] with `factors` as
/// [`NurbsCurve::insert_knot_with`] does. It stops at the first whose insertion is not allowed (not
/// strictly inside the domain, or past the degree) or whose new points fail `ok`, with the knots
/// and points as they were before it.
///
/// One pass: an insertion reads and writes only the points and knots within a degree of its
/// place, so both are written out in order no farther than the next one reads, and nothing
/// after it moves (PF7602).
///
/// `pay` is asked for `degree + 1` before each knot of the list; what it answers is returned.
fn raise<P: Control, E>(
    knots: &[f64],
    points: &[P],
    degree: usize,
    list: &[(f64, usize)],
    factors: Factors,
    ok: impl Fn(&[P]) -> bool,
    pay: &mut dyn FnMut(usize) -> core::result::Result<(), E>,
) -> core::result::Result<Raised<P>, E> {
    let room = list.len().saturating_mul(degree);
    let mut all = Vec::with_capacity(knots.len() + room);
    let mut out = Vec::with_capacity(points.len() + room);
    let ends = (
        knots.get(degree),
        knots
            .len()
            .checked_sub(degree + 1)
            .and_then(|i| knots.get(i)),
    );
    let (mut knots, mut points) = (Unread(knots), Unread(points));
    let mut rw: Vec<P> = Vec::with_capacity(degree + 1);
    let mut new: Vec<P> = Vec::with_capacity(2 * degree);
    #[cfg(test)]
    let mut moved = 0;
    let mut insert = |u: f64, want: usize| {
        let (&low, &high) = (ends.0?, ends.1?);
        // The knots up to `u`, and the degree's worth after them that its factors read: counted
        // from `u`, so no more than those are held after it, however many an insertion before
        // this one read.
        let upto = all.len() + knots.0.partition_point(|&k| k <= u);
        knots.fill(&mut all, upto);
        let above = all.partition_point(|&k| k <= u);
        knots.fill(&mut all, above + degree);
        let s = above - all.partition_point(|&k| k < u);
        if s >= want {
            return Some(());
        }
        let times = want - s;
        if !(u.is_finite() && low < u && u < high) || want > degree {
            return None;
        }
        // The span of `u` from above, and the old points the new ones are made of,
        // `points[span - p..=span - s]`.
        let span = above - 1;
        let (first, last) = (span.checked_sub(degree)?, span.checked_sub(s)?);
        points.fill(&mut out, last + 1);
        rw.clear();
        rw.extend_from_slice(out.get(first..=last)?);
        // The new points `qw[span - p + 1..span - s + times]`.
        new.clear();
        new.resize(times + degree - s - 1, P::ZERO);
        let plan = Insertion {
            factors,
            knots: &all,
            degree,
            span,
            multiplicity: s,
            times,
            u,
        };
        plan.new_points(&mut rw, &mut new, first + 1)?;
        if !ok(&new) {
            return None;
        }
        #[cfg(test)]
        {
            moved += (all.len() - above) + (out.len() - last);
        }
        out.splice(first + 1..last, new.iter().copied());
        all.splice(above..above, core::iter::repeat_n(u, times));
        Some(())
    };
    let mut done = 0;
    for &(u, want) in list {
        pay(degree + 1)?;
        if insert(u, want).is_none() {
            break;
        }
        done += 1;
    }
    all.extend_from_slice(knots.0);
    out.extend_from_slice(points.0);
    Ok(Raised {
        knots: all,
        points: out,
        done,
        #[cfg(test)]
        moved,
    })
}

/// [`raise`] with [`Factors::Complement`], paid by nobody.
#[cfg(test)]
fn raise_unpaid<P: Control>(
    knots: &[f64],
    points: &[P],
    degree: usize,
    list: &[(f64, usize)],
    ok: impl Fn(&[P]) -> bool,
) -> Raised<P> {
    let free = &mut |_| Ok::<_, core::convert::Infallible>(());
    let Ok(made) = raise(knots, points, degree, list, Factors::Complement, ok, free);
    made
}

/// What [`raise`] has yet to write out of a list.
struct Unread<'a, T>(&'a [T]);

impl<T: Copy> Unread<'_, T> {
    /// Moves entries to `out` until it holds `len`, or none are left.
    fn fill(&mut self, out: &mut Vec<T>, len: usize) {
        let more = len.saturating_sub(out.len()).min(self.0.len());
        let (next, rest) = self.0.split_at(more);
        out.extend_from_slice(next);
        self.0 = rest;
    }
}

/// The control points and knots of a degree elevation (A5.9's plan, with a stable knot
/// removal).
pub(crate) struct Elevation<'a> {
    pub(crate) knots: &'a [f64],
    pub(crate) degree: usize,
    pub(crate) times: usize,
    /// The number of non-empty spans.
    pub(crate) spans: usize,
    pub(crate) matrix: &'a [Vec<f64>],
}

impl Elevation<'_> {
    /// The elevated control points and knots.
    ///
    /// The curve is cut into Bezier pieces (A5.9's knot insertion: every ratio in
    /// `[0, 1]`), each piece is elevated by the matrix (positive weights that sum to one),
    /// and then each joint's surplus knots are removed one at a time by
    /// [`Joined::remove_last_knot`]. The removal tracks a first-order bound on each point's
    /// rounding error; the elevation is [`NurbsError::Unstable`] when the bound passes
    /// [`ELEVATION_ERROR`] of the largest coordinate. Errs with [`MISSING_POINT`] for an
    /// index the plan's counts rule out.
    pub(crate) fn points<P: Control>(&self, pw: &[P]) -> Result<(Vec<P>, Vec<f64>)> {
        let (points, knots, bound) = self.join(pw).ok_or(MISSING_POINT)?;
        // NaN refuses.
        if bound * (f64::EPSILON / 2.0) <= ELEVATION_ERROR {
            Ok((points, knots))
        } else {
            Err(NurbsError::Unstable)
        }
    }

    /// The points, the knots and the largest error bound, in units of the rounding of the
    /// largest coordinate.
    fn join<P: Control>(&self, pw: &[P]) -> Option<(Vec<P>, Vec<f64>, f64)> {
        let up = self.knots;
        let (p, t) = (self.degree, self.times);
        let q = p + t;
        let m = up.len().checked_sub(1)?;
        let count = pw.len() + t * self.spans;
        let mut out = Joined {
            points: Vec::with_capacity(count + q),
            knots: Vec::with_capacity(up.len() + t * (self.spans + 1)),
            err: Vec::with_capacity(count + q),
            steps: Vec::with_capacity(q),
        };
        // Each Bezier point starts at one rounding: the extraction and the matrix are convex
        // sums, whose few roundings the removal's growth swamps (the bound is first order).
        let start = 1.0;
        let mut bw: Vec<P> = pw.get(..=p)?.to_vec();
        let mut nw = vec![P::ZERO; p + 1];
        let mut dw = vec![P::ZERO; q + 1];
        let mut alfs = vec![0.0; p + 1];

        let mut a = p;
        let mut b = p + 1;
        // The multiplicity of the joint at `up[a]` (none before the first piece).
        let mut joint: Option<usize> = None;
        while b < m {
            // The multiplicity of the knot `up[b]` that ends this piece.
            let i0 = b;
            while b < m && up.get(b)? == up.get(b + 1)? {
                b += 1;
            }
            let mlt = b - i0 + 1;
            let (ua, ub) = (*up.get(a)?, *up.get(b)?);

            // Insert `up[b]` until its multiplicity is `p`, for the Bezier piece on
            // `[ua, ub]`.
            let r = p.saturating_sub(mlt);
            if r > 0 {
                let num = ub - ua;
                for k in mlt + 1..=p {
                    *alfs.get_mut(k - mlt - 1)? = num / (up.get(a + k)? - ua);
                }
                for j in 1..=r {
                    let s = mlt + j;
                    for k in (s..=p).rev() {
                        let al = *alfs.get(k - s)?;
                        let c = P::combine(al, *bw.get(k)?, 1.0 - al, *bw.get(k - 1)?);
                        *bw.get_mut(k)? = c;
                    }
                    *nw.get_mut(r - j)? = *bw.get(p)?;
                }
            }

            // Elevate it, and join it to the curve so far.
            elevate_into(&bw, t, self.matrix, 0, &mut dw);
            match joint {
                None => {
                    out.points.extend_from_slice(&dw);
                    out.err.extend(core::iter::repeat_n(start, q + 1));
                    out.knots.extend(core::iter::repeat_n(ua, q + 1));
                }
                Some(joined) => {
                    // The pieces share the point at the joint.
                    out.points.extend_from_slice(dw.get(1..)?);
                    out.err.extend(core::iter::repeat_n(start, q));
                    out.knots.extend(core::iter::repeat_n(ua, q));
                    // The joint holds `q` copies of `ua`, one fewer after each removal.
                    for removed in 0..p.saturating_sub(joined) {
                        out.remove_last_knot(q, q - 1 - removed, ub)?;
                    }
                }
            }

            // Set up the next piece.
            if b < m {
                for i in 0..r {
                    *bw.get_mut(i)? = *nw.get(i)?;
                }
                for i in r..=p {
                    *bw.get_mut(i)? = *pw.get(b - p + i)?;
                }
                joint = Some(mlt);
                a = b;
                b += 1;
            } else {
                out.knots.extend(core::iter::repeat_n(ub, q + 1));
            }
        }
        let bound = out.err.iter().fold(0.0_f64, |m, &x| m.max(x));
        Some((out.points, out.knots, bound))
    }
}

/// One equation of a knot removal, solved either way: forward
/// `P[e] = f_q Q[e] - f_p P[e - 1]`, backward `P[e - 1] = b_q Q[e] - b_p P[e]`, with the
/// error bounds of the point each gives.
#[derive(Clone, Copy)]
struct Step {
    forward: (f64, f64),
    backward: (f64, f64),
    forward_err: f64,
    /// The largest `forward_err` of the equations before this one.
    forward_before: f64,
    backward_err: f64,
}

/// The elevated curve as it is built: its points, its knots so far, and for each point a
/// first-order bound on its rounding error, in units of the rounding of the largest
/// coordinate (every point of every stage is a convex combination of the control points,
/// so none is larger).
struct Joined<P> {
    points: Vec<P>,
    knots: Vec<f64>,
    err: Vec<f64>,
    steps: Vec<Step>,
}

impl<P: Control> Joined<P> {
    /// Removes one copy of `u`, the last knot so far and one of its `s + 1` copies, from
    /// the degree-`q` spline, whose knots past those so far are all `right` (at least `q`
    /// of them).
    ///
    /// Inserting `u` back would give the old points `Q` from the new ones `P` (Boehm):
    /// `Q[e] = alpha[e] P[e] + (1 - alpha[e]) P[e - 1]` with
    /// `alpha[e] = (u - T[e]) / (T[e + q] - T[e])` for `e` from `k - q + 1` to `k - s`,
    /// where `T` is the new knot vector, `k` its last copy of `u` and `s` its count of
    /// them; outside that range `P` is `Q` shifted. That is one equation more than there
    /// are new points, so one equation `d` is dropped: those before it are solved forward
    /// (dividing by `alpha`), those after it backward (dividing by `1 - alpha`). A5.9 drops
    /// the middle one by position; across a span many times shorter than its neighbours
    /// that divides by a ratio near zero at every step, and the rounding grows by its
    /// reciprocal (`1e81` at degree 15). Here `d` is the one that gives the smallest bound
    /// on the new points' error, the bound carried through every removal before.
    fn remove_last_knot(&mut self, q: usize, s: usize, right: f64) -> Option<()> {
        let u = *self.knots.last()?;
        let k = self.knots.len().checked_sub(2)?;
        let (lo, hi) = (k.checked_sub(q - 1)?, k.checked_sub(s)?);

        // The equations' coefficients and the bounds either way: forward_err of e is the
        // bound on P[e] solved forward from lo, backward_err of e that on P[e - 1] solved
        // backward from hi. Every `T[e + q]` here is past `k`, so `right`.
        let lows = self.knots.get(lo..=hi)?;
        let errs = self.err.get(lo..=hi)?;
        let above = right - u;
        self.steps.clear();
        let mut prev = *self.err.get(lo - 1)?;
        let mut forward_worst = 0.0_f64;
        for (&low, &here) in lows.iter().zip(errs) {
            let (below, width) = (u - low, right - low);
            let forward = (width / below, above / below);
            let backward = (width / above, below / above);
            let forward_before = forward_worst;
            prev = forward.0 * (here + 1.0) + forward.1 * (prev + 1.0);
            forward_worst = forward_worst.max(prev);
            self.steps.push(Step {
                forward,
                backward,
                forward_err: prev,
                forward_before,
                backward_err: 0.0,
            });
        }

        // The drop d: forward for e < d gives P[lo..d], backward for e > d gives
        // P[d..=hi - 1]. Scanned from the top with the backward bounds, keeping the worst
        // either way (the bounds need not grow monotonically: a step may divide by more
        // than one or less). Ties go to the lower d.
        let mut best = (f64::INFINITY, hi);
        let mut worst_backward = 0.0_f64;
        let mut next = *self.err.get(hi + 1)?;
        for (i, (step, &here)) in self.steps.iter_mut().zip(errs).enumerate().rev() {
            let worst = step.forward_before.max(worst_backward);
            if worst <= best.0 {
                best = (worst, lo + i);
            }
            next = step.backward.0 * (here + 1.0) + step.backward.1 * (next + 1.0);
            step.backward_err = next;
            worst_backward = worst_backward.max(next);
        }
        let drop = best.1;

        // Forward: P[e] = (Q[e] - (1 - alpha) P[e - 1]) / alpha, in place.
        let split = drop - lo;
        let (forward, rest) = self.steps.split_at(split);
        let mut prev = *self.points.get(lo - 1)?;
        let points = self.points.get_mut(lo..drop)?;
        let errs = self.err.get_mut(lo..drop)?;
        for ((point, err), step) in points.iter_mut().zip(errs).zip(forward) {
            let (fq, fp) = step.forward;
            prev = P::combine(fq, *point, -fp, prev);
            *point = prev;
            *err = step.forward_err;
        }
        // Backward: P[e - 1] = (Q[e] - alpha P[e]) / (1 - alpha), with P[e] held at e + 1.
        let mut next = *self.points.get(hi + 1)?;
        let points = self.points.get_mut(drop + 1..=hi)?;
        let errs = self.err.get_mut(drop + 1..=hi)?;
        let backward = rest.get(1..)?;
        for ((point, err), step) in points.iter_mut().zip(errs).zip(backward).rev() {
            let (bq, bp) = step.backward;
            next = P::combine(bq, *point, -bp, next);
            *point = next;
            *err = step.backward_err;
        }
        if drop >= self.points.len() {
            return None;
        }
        self.points.remove(drop);
        self.err.remove(drop);
        self.knots.pop();
        Some(())
    }
}

impl<const D: usize> fmt::Display for NurbsCurve<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (low, high) = self.knots.ends();
        write!(
            f,
            "{} curve of degree {} in {D} dimensions, {} control points on [{low}, {high}]",
            if self.is_rational() {
                "rational"
            } else {
                "polynomial"
            },
            self.degree(),
            self.points.len()
        )
    }
}

/// `weights` multiplied by the power of two that brings the largest into `[1, 2)`. A rational
/// curve's or surface's points do not change when every weight is scaled alike, and a power
/// of two scales exactly, so every product and quotient of the homogeneous arithmetic is the
/// same to the bit but for overflow and underflow, which weights near one keep away from
/// (weights near `1e306` put the homogeneous points near `f64::MAX`, and the derivatives'
/// sums overflow). The weights themselves where the largest is already in `[1, 2)`; `None`
/// where they are not all positive and finite or the scaling is not exact (a weight would
/// underflow).
#[must_use]
pub fn weights_near_one(weights: &[f64]) -> Option<Cow<'_, [f64]>> {
    let w_max = weights.iter().fold(0.0_f64, |m, &w| m.max(w));
    if !(w_max.is_finite() && w_max > 0.0) {
        return None;
    }
    let mut s = 1.0_f64;
    while w_max * s >= 2.0 {
        s *= 0.5;
    }
    while w_max * s < 1.0 {
        s *= 2.0;
    }
    if s == 1.0 {
        return Some(Cow::Borrowed(weights));
    }
    let mut scaled = Vec::with_capacity(weights.len());
    for &w in weights {
        let t = w * s;
        if !(t.is_finite() && t >= f64::MIN_POSITIVE && t / s == w) {
            return None;
        }
        scaled.push(t);
    }
    Some(Cow::Owned(scaled))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;
    use scx_testkit::nurbs as tk;
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    const SIDES: [(Approach, tk::Side); 2] = [
        (Approach::Below, tk::Side::Below),
        (Approach::Above, tk::Side::Above),
    ];

    fn ours(d: &scx_testkit::data::CurveData<3>) -> NurbsCurve<3> {
        let knots = KnotVector::new(d.degree, d.knots.clone()).unwrap();
        NurbsCurve::new(knots, d.points.clone(), d.weights.clone()).unwrap()
    }

    /// The spans over a range moved alone are the whole curve moved, to the bit, on that range
    /// and past an end of the domain where the range runs past it; only their points are held.
    #[test]
    fn the_spans_over_a_range_move_as_the_curve_does() {
        let c = [1.0e4, -7.0e3, 0.1];
        for d in curves(0x4074).into_iter().filter(|d| !has_break(d)) {
            let n = ours(&d);
            let (whole, _) = n.less(c).unwrap();
            let e = n.domain();
            let at = |k: f64| e.min() + (e.max() - e.min()) * k;
            for (lo, hi) in [(-0.1, 0.2), (0.3, 0.3), (0.4, 0.7), (0.8, 1.1), (0.0, 1.0)] {
                let (lo, hi) = (at(lo), at(hi));
                let (part, off) = n.less_over(c, lo, hi).unwrap();
                assert_eq!(off.is_finite(), e.min() <= lo && hi <= e.max());
                assert_eq!(part.points().len(), n.spans_over(lo, hi).2);
                for k in 0..=8 {
                    let t = lo + (hi - lo) * f64::from(k) / 8.0;
                    // at the range's ends the held spans lie on one side only
                    let sides: &[Approach] = match k {
                        0 => &[Approach::Above],
                        8 => &[Approach::Below],
                        _ => &[Approach::Above, Approach::Below],
                    };
                    for &side in sides.iter().filter(|_| lo < hi) {
                        assert_eq!(part.point(t, side), whole.point(t, side), "{d:?} at {t}");
                    }
                }
            }
        }
    }

    /// An end that is NaN could lie anywhere: the spans go on to the domain's end on that side,
    /// and no curve is cut there. An infinite end is past the domain as any other.
    #[test]
    fn the_spans_over_a_range_with_an_end_that_is_not_finite() {
        let (nan, inf) = (f64::NAN, f64::INFINITY);
        let c = [1.0e4, -7.0e3, 0.1];
        for d in curves(0x4074).into_iter().filter(|d| !has_break(d)) {
            let n = ours(&d);
            let e = n.domain();
            let mid = f64::midpoint(e.min(), e.max());
            let (below, above) = (e.min() - 1.0, e.max() + 1.0);
            for (lo, hi, as_from) in [
                (nan, mid, (below, mid)),
                (mid, nan, (mid, above)),
                (nan, nan, (below, above)),
            ] {
                let want = n.spans_over(as_from.0, as_from.1);
                assert_eq!(n.spans_over(lo, hi), want, "{d:?} over {lo}, {hi}");
                assert!(matches!(
                    n.less_over(c, lo, hi),
                    Err(NurbsError::ParameterNotFinite { parameter }) if parameter.is_nan()
                ));
            }
            for (lo, hi, as_from) in [
                (-inf, mid, (below, mid)),
                (mid, inf, (mid, above)),
                (-inf, inf, (below, above)),
                (-inf, -inf, (below, below)),
                (inf, inf, (above, above)),
            ] {
                let want = n.spans_over(as_from.0, as_from.1);
                assert_eq!(n.spans_over(lo, hi), want, "{d:?} over {lo}, {hi}");
                let (part, off) = n.less_over(c, lo, hi).unwrap();
                assert_eq!(part, n.less_over(c, as_from.0, as_from.1).unwrap().0);
                assert_eq!(off, inf);
            }
        }
    }

    /// The piece on each span, counted from its start or from a place in it, is the curve: at
    /// an ordinary span place for place.
    #[test]
    fn a_piece_from_its_start_is_the_curve() {
        for d in curves(0x10552).iter().filter(|d| !has_break(d)) {
            let c = ours(d);
            let size = c
                .points()
                .iter()
                .flatten()
                .fold(1.0_f64, |m, x| m.max(x.abs()));
            for i in c.knot_vector().span_indices() {
                let (lo, hi) = (c.knots()[i], c.knots()[i + 1]);
                for a in [lo, 0.75 * lo + 0.25 * hi] {
                    let p = c.piece_from(a, hi).unwrap();
                    // (on a short span the curve itself is not at `a + s`, which rounds)
                    let parts = if hi - lo > 1e-3 {
                        &[0.0, 0.3, 0.9][..]
                    } else {
                        &[0.0]
                    };
                    for &part in parts {
                        let s = part * (hi - a);
                        let (q, w) = (
                            p.point(s, Approach::Above).unwrap(),
                            c.point(a + s, Approach::Above).unwrap(),
                        );
                        for (x, y) in q.iter().zip(&w) {
                            assert!((x - y).abs() <= 1e-9 * size, "{x} for {y}");
                        }
                    }
                }
                let next = c.knots()[i + 1..].iter().copied().find(|&k| k > hi);
                assert!(next.is_none_or(|k| c.piece_from(lo, k).is_none()));
            }
        }
    }

    /// On a span of `n` floats, far from the parameter 0, the piece runs from the curve's point
    /// at the one end to its point at the other, and its derivative sums to that run.
    #[test]
    fn a_piece_a_few_floats_long_runs_from_end_to_end() {
        for n in [1_u32, 2, 3, 10, 1000] {
            for t in [0.4, 1000.3, -0.4] {
                let up = |t: f64| (0..n).fold(t, |x, _| x.next_up());
                let (a, b, c) = (t, up(t), up(up(t)));
                let knots = [t - 1.0, a, b, c, t + 1.0];
                let knots = [vec![knots[0]; 3], knots[1..4].to_vec(), vec![knots[4]; 3]].concat();
                let y = [0.0, 0.0, 3.0, 3.0, 0.0, 0.0];
                let x = [0.0, 4.0, 9.0, 11.0, 16.0, 20.0];
                let points = x.iter().zip(y).map(|(&x, y)| [x, y]).collect();
                let whole =
                    NurbsCurve::<2>::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
                for (from, to) in [(a, b), (b, c)] {
                    let p = whole.piece_from(from, to).unwrap();
                    let w = to - from;
                    let (first, last) = (
                        whole.point(from, Approach::Above).unwrap(),
                        whole.point(to, Approach::Above).unwrap(),
                    );
                    let slope = |s: f64| {
                        let (_, [d]) = p.jet::<1>(s, Approach::Above).unwrap();
                        d
                    };
                    let (d0, d1, d2) = (slope(0.0), slope(0.5 * w), slope(w));
                    for k in 0..2 {
                        assert!(
                            (p.point(0.0, Approach::Above).unwrap()[k] - first[k]).abs() < 1e-13
                        );
                        assert!((p.point(w, Approach::Above).unwrap()[k] - last[k]).abs() < 1e-13);
                        let run = w * (d0[k] + 4.0 * d1[k] + d2[k]) / 6.0;
                        assert!((run - (last[k] - first[k])).abs() < 1e-13, "{n} {t}: {run}");
                    }
                }
            }
        }
    }

    /// Whether an interior knot repeats `p + 1` times (`Knots::Multiple` makes some).
    fn has_break(d: &scx_testkit::data::CurveData<3>) -> bool {
        d.knots
            .iter()
            .filter(|&&k| k > 0.0 && k < 1.0)
            .any(|&k| d.knots.iter().filter(|&&x| x == k).count() > d.degree)
    }

    /// Random curves of every knot and weight kind, degrees 1..=5 and 9 (the wide kernel);
    /// the tests skip those [`has_break`] picks, which are not curves.
    fn curves(seed: u64) -> Vec<scx_testkit::data::CurveData<3>> {
        let mut rng = Rng::new(seed);
        let mut out = Vec::new();
        for degree in [1, 2, 3, 4, 5, 9] {
            for knots in [
                Knots::Uniform,
                Knots::Random,
                Knots::Clustered,
                Knots::Multiple,
            ] {
                for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                    let spec = Spec {
                        degree,
                        count: degree + 4,
                        knots,
                    };
                    out.push(sample::curve(&mut rng, spec, weights));
                }
            }
        }
        out
    }

    /// `|got - want| <= tol (1 + |want|)` for every coordinate.
    #[test]
    fn equal_weights_drop_to_the_same_points() {
        // Every weight 2: the polynomial twin has the curve's points exactly, on the same
        // knots; weights that differ have no twin, and a polynomial curve is its own.
        let knots =
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, -1.0, 1.0],
            [4.0, 0.5, 0.0],
            [5.0, 1.0, 2.0],
            [7.0, 0.0, 0.0],
        ];
        let rational = NurbsCurve::new(knots.clone(), points.clone(), Some(vec![2.0; 6])).unwrap();
        let (twin, gap) = rational.as_polynomial().unwrap();
        assert_eq!(gap, 0.0);
        assert!(twin.weights().is_none());
        assert_eq!(twin.knots(), rational.knots());
        for k in 0..=64 {
            let u = f64::from(k) / 64.0;
            let (a, b) = (
                rational.point(u, Approach::Above).unwrap(),
                twin.point(u, Approach::Above).unwrap(),
            );
            assert!(close(&a, &b, 1e-14), "{u}: {a:?} {b:?}");
        }
        let mut weights = vec![2.0; 6];
        weights[2] = 2.5;
        assert!(
            NurbsCurve::new(knots.clone(), points.clone(), Some(weights))
                .unwrap()
                .as_polynomial()
                .is_none()
        );
        let plain = NurbsCurve::new(knots, points, None).unwrap();
        assert!(matches!(
            plain.as_polynomial(),
            Some((Cow::Borrowed(_), 0.0))
        ));
    }

    /// The polynomial curve of the points under one weight lies within the gap stated from the
    /// curve, and at a weight of `2^-1060`, where a product keeps a few bits, far from it. The
    /// curve is read with its products and weight near one: an evaluation at `2^-1060` rounds too.
    #[test]
    fn a_weight_is_dropped_with_the_distance_it_costs() {
        let knots = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.1, 0.7, -3.3],
            [1.3, 2.1, 0.4],
            [3.7, -1.9, 1.1],
            [4.1, 0.5, 9.9],
        ];
        let tiny = |k: i64| scx_num::rational::scale_by_pow2(1.0, -k);
        for (w, least, most) in [
            (0.7, 0.0, 1e-14),
            (3.0, 0.0, 1e-14),
            (tiny(1040), 1e-11, 1e-10),
            (tiny(1060), 1e-5, 2e-4),
            (tiny(1070), 1e-2, 1.0),
            (0.7 * tiny(-1020), 0.0, 1e-14),
            (1.1 * tiny(-1020), 0.0, 1e-14),
        ] {
            let curve = NurbsCurve::new(knots(), points.clone(), Some(vec![w; 4])).unwrap();
            let (twin, gap) = curve.as_polynomial().unwrap();
            let (h, by) = crate::homogeneous_near_one(
                curve.weighted_points().unwrap(),
                curve.weights().unwrap(),
            )
            .unwrap();
            let near = NurbsCurve::from_homogeneous(knots(), h, by).unwrap();
            let off = (0..=64)
                .map(|k| {
                    let u = f64::from(k) / 64.0;
                    let [a, b] = [&near, &*twin].map(|c| c.point(u, Approach::Above).unwrap());
                    norm3_upper([a[0] - b[0], a[1] - b[1], a[2] - b[2]])
                })
                .fold(0.0, f64::max);
            assert!(least <= off && off <= gap + 1e-14, "{w:e}: {off:e} {gap:e}");
            assert!(0.0 < gap && gap <= most, "{w:e}: {gap:e}");
            // at the domain's ends the curve is the product over the weight, and the twin the point:
            // the exact distance there, times the weight and squared, is under the gap's
            let exact = scx_num::expansion::Expansion::of;
            let stored = curve.weighted_points().unwrap();
            for (q, p) in [(stored[0], points[0]), (stored[3], points[3])] {
                let square = q.iter().zip(&p).fold(exact(0.0), |s, (&q, &p)| {
                    let d = exact(q).sub(&exact(w).mul(&exact(p)));
                    s.add(&d.mul(&d))
                });
                let g = exact(gap).mul(&exact(w));
                assert!(g.mul(&g).sub(&square).sign() >= 0, "{w:e}: {gap:e}");
            }
        }
        // near the greatest weight the points have to be small enough: a product that is not finite
        // makes no curve
        let huge = NurbsCurve::new(
            knots(),
            points.iter().map(|p| p.map(|x| 2.0 * x)).collect(),
            Some(vec![tiny(-1020); 4]),
        );
        assert!(
            matches!(huge, Err(NurbsError::PointNotFinite { .. })),
            "{huge:?}"
        );
    }

    fn close(got: &[f64; 3], want: &[f64; 3], tol: f64) -> bool {
        got.iter()
            .zip(want)
            .all(|(g, w)| (g - w).abs() <= tol * (1.0 + w.abs()))
    }

    #[test]
    fn points_and_derivatives_match_the_exact_curve() {
        let mut rng = Rng::new(7);
        for data in curves(1).into_iter().filter(|d| !has_break(d)) {
            let c = ours(&data);
            let exact = data.exact().unwrap();
            for _ in 0..3 {
                let u = sample::parameter(&mut rng, &data.knots, (-0.1, 1.1));
                for (side, tside) in SIDES {
                    let want = exact.derivs(u, tside, 3).unwrap();
                    let d = c.derivs::<4>(u, side).unwrap();
                    let p = c.point(u, side).unwrap();
                    assert!(close(&p, &want[0].rounded, 1e-14), "{c} at {u} {side}");
                    // Derivatives lose accuracy with the span lengths (clustered knots).
                    let scale = want
                        .iter()
                        .flat_map(|e| e.rounded)
                        .fold(1.0_f64, |m, x| m.max(x.abs()));
                    for (k, (got, w)) in d.iter().zip(&want).enumerate() {
                        let tol = 1e-12 * [1.0, 10.0, 100.0, 1000.0][k];
                        let ok = got
                            .iter()
                            .zip(&w.rounded)
                            .all(|(g, x)| (g - x).abs() <= tol * scale);
                        assert!(
                            ok,
                            "{c} derivative {k} at {u} {side}: {got:?} vs {:?}",
                            w.rounded
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn domain_ends_are_the_end_points() {
        for data in curves(2).into_iter().filter(|d| !has_break(d)) {
            let c = ours(&data);
            let (first, last) = (c.points()[0], *c.points().last().unwrap());
            for side in [Approach::Below, Approach::Above] {
                assert!(close(&c.point(0.0, side).unwrap(), &first, 1e-15));
                assert!(close(&c.point(1.0, side).unwrap(), &last, 1e-15));
            }
        }
    }

    #[test]
    fn insertion_split_and_elevation_keep_the_curve() {
        let mut rng = Rng::new(9);
        for data in curves(3).into_iter().step_by(2) {
            // Drawn before the skip, so every curve meets the same parameter as before.
            let u = sample::parameter(&mut rng, &data.knots, (0.05, 0.95));
            if has_break(&data) {
                continue;
            }
            let c = ours(&data);
            let exact = data.exact().unwrap();
            let free = c.degree() - c.knot_vector().multiplicity(u).min(c.degree());
            let check = |d: &NurbsCurve<3>, what: &str, tol: f64| {
                for v in [0.03, 0.31, 0.5, 0.77, 0.97] {
                    let want = exact.point(v, tk::Side::Above).unwrap().rounded;
                    let got = d.point(v, Approach::Above).unwrap();
                    assert!(
                        close(&got, &want, tol),
                        "{what} of {c} at {u}: {v} {got:?} {want:?} {:?} tol {tol}",
                        d.knots()
                    );
                }
            };
            if free > 0 {
                let i = c.insert_knot(u, free).unwrap();
                let want = exact.insert_knot(u, free).unwrap().rounded();
                assert_eq!(i.knots(), want.knots.as_slice());
                for (g, w) in i.points().iter().zip(&want.points) {
                    assert!(close(g, w, 1e-13), "insertion of {c} at {u}");
                }
                check(&i, "insertion", 1e-12);
            }
            let (l, r) = c.split(u).unwrap();
            for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let (piece, at) = if v < 0.5 {
                    (&l, u * v * 2.0)
                } else {
                    (&r, u + (1.0 - u) * (v - 0.5) * 2.0)
                };
                let want = exact.point(at, tk::Side::Above).unwrap().rounded;
                assert!(
                    close(&piece.point(at, Approach::Below).unwrap(), &want, 1e-12),
                    "split of {c} at {u}"
                );
            }
            let e = c.elevate(2).unwrap();
            let want = exact.elevate(2).unwrap().rounded();
            assert_eq!(e.knots(), want.knots.as_slice());
            let tol = 1e-12;
            check(&e, "elevation", tol);
            for (g, w) in e.points().iter().zip(&want.points) {
                assert!(close(g, w, tol), "elevation of {c}: {g:?} vs {w:?}");
            }
        }
    }

    /// Random curves of degree `degree` with the given knot kinds, unit and moderate
    /// weights, `each` of every pair, those [`has_break`] picks left out.
    fn high_degree(
        rng: &mut Rng,
        degree: usize,
        kinds: &[Knots],
        each: usize,
    ) -> Vec<scx_testkit::data::CurveData<3>> {
        let mut out = Vec::new();
        for &knots in kinds {
            for weights in [Weights::Unit, Weights::Moderate] {
                for _ in 0..each {
                    let spec = Spec {
                        degree,
                        count: degree + 4,
                        knots,
                    };
                    out.push(sample::curve(rng, spec, weights));
                }
            }
        }
        out.retain(|d| !has_break(d));
        out
    }

    /// The largest coordinate of the curve's homogeneous control points: the scale
    /// [`ELEVATION_ERROR`] is relative to.
    fn scale(c: &NurbsCurve<3>) -> f64 {
        let weights = c.weights().map(<[f64]>::to_vec);
        c.points()
            .iter()
            .enumerate()
            .map(|(i, x)| {
                let w = weights.as_ref().map_or(1.0, |w| w[i]);
                x.iter().fold(w.abs(), |m, v| m.max((v * w).abs()))
            })
            .fold(0.0, f64::max)
    }

    /// Degree 15 raised by 3, clustered knots among them: A5.9 dropped the middle equation of
    /// each knot removal and across a span many times shorter than its neighbours divided by
    /// a ratio near zero at every step (`1e99` off on clustered knots, `0.46` on random ones,
    /// the rational ones mostly refused as `Unstable` by a negative weight). The truth is the
    /// exact curve (the exact elevation is the same curve; computing it takes seconds a
    /// curve): every distinct knot gains 3 in multiplicity, and the elevated curve is within
    /// `1e-12` of the scale of the exact one, inside the shortest span too.
    #[test]
    fn elevation_at_degree_15_keeps_the_exact_curve() {
        let mut rng = Rng::new(15);
        let mut clustered = 0;
        let kinds = [
            Knots::Uniform,
            Knots::Random,
            Knots::Clustered,
            Knots::Multiple,
        ];
        for data in high_degree(&mut rng, 15, &kinds, 1) {
            let c = ours(&data);
            let exact = data.exact().unwrap();
            let e = c.elevate(3).unwrap();
            let mut want = Vec::new();
            for (k, m) in c.knot_vector().breakpoints() {
                want.extend(core::iter::repeat_n(k, m + 3));
            }
            assert_eq!(e.knots(), want.as_slice(), "{c}");
            let shortest = c
                .knots()
                .windows(2)
                .filter(|w| w[0] < w[1])
                .min_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))
                .map(|w| (w[0] + w[1]) / 2.0)
                .unwrap();
            let tol = 1e-12 * scale(&c);
            for v in [0.03, 0.31, 0.5, 0.77, 0.97, shortest] {
                let want = exact.point(v, tk::Side::Above).unwrap().rounded;
                let got = e.point(v, Approach::Above).unwrap();
                assert!(close(&got, &want, tol), "{c} at {v}: {got:?} vs {want:?}");
            }
            clustered += usize::from(
                c.knots()
                    .windows(2)
                    .any(|w| w[0] < w[1] && w[1] - w[0] < 1e-6),
            );
        }
        assert!(clustered >= 1, "no curve with near-coincident knots");
    }

    /// Above degree 20 the removal's error bound can pass [`ELEVATION_ERROR`] (uniform knots
    /// first, where every removal extrapolates as far as it can): such an elevation is
    /// `Unstable`, and every one it answers is within that of the exact curve.
    #[test]
    fn elevation_with_an_unbounded_error_is_unstable() {
        let mut rng = Rng::new(28);
        let mut refused = 0;
        for degree in [25, 28] {
            for data in high_degree(&mut rng, degree, &[Knots::Uniform, Knots::Clustered], 1) {
                let c = ours(&data);
                match c.elevate(3) {
                    Err(e) => {
                        assert_eq!(e, NurbsError::Unstable, "{c}");
                        refused += 1;
                    }
                    Ok(e) => {
                        let exact = data.exact().unwrap();
                        let tol = ELEVATION_ERROR * scale(&c);
                        for v in [0.31, 0.77] {
                            let want = exact.point(v, tk::Side::Above).unwrap().rounded;
                            let got = e.point(v, Approach::Above).unwrap();
                            assert!(close(&got, &want, tol), "{c} at {v}: {got:?} vs {want:?}");
                        }
                    }
                }
            }
        }
        assert!(refused >= 2, "only {refused} refused");
    }

    /// A knot of multiplicity `p + 1` inside the domain is a break, not a curve: both
    /// constructors refuse it, while the knot vector itself is valid (04, 11-27 scx-nurbs
    /// ruling 2). The truth: the exact curve's limits from either side of the knot are two
    /// different control points.
    #[test]
    fn curves_with_a_break_are_refused() {
        let mut broken = 0;
        for data in (1..=5).flat_map(curves).filter(has_break) {
            let knots = KnotVector::new(data.degree, data.knots.clone()).unwrap();
            let (knot, p) = (
                knots
                    .breakpoints()
                    .find(|&(k, m)| k > 0.0 && k < 1.0 && m > data.degree),
                data.degree,
            );
            let (knot, _) = knot.unwrap();
            let exact = data.exact().unwrap();
            let below = exact.point(knot, tk::Side::Below).unwrap().rounded;
            let above = exact.point(knot, tk::Side::Above).unwrap().rounded;
            assert_ne!(below, above, "{data:?} is continuous at {knot}");
            let want = NurbsError::Multiplicity {
                knot,
                multiplicity: p + 1,
                max: p,
            };
            assert_eq!(knots.check_continuous(), Err(want));
            let weighted = data.points.clone();
            let weights = vec![1.0; weighted.len()];
            assert_eq!(
                NurbsCurve::new(knots.clone(), data.points.clone(), data.weights.clone()),
                Err(want)
            );
            assert_eq!(
                NurbsCurve::from_homogeneous(knots, weighted, weights),
                Err(want)
            );
            broken += 1;
        }
        assert!(broken > 10, "only {broken} curves with a break");
        // Multiplicity p at an interior knot (C0) and p + 1 at the ends are curves.
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        assert_eq!(k.check_continuous(), Ok(()));
        assert!(NurbsCurve::new(k, vec![[0.0]; 5], None).is_ok());
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        assert!(NurbsCurve::new(k, vec![[0.0]; 6], None).is_err());
        // Unclamped knots with an interior knot of multiplicity p.
        let k = KnotVector::new(2, vec![-2.0, -1.0, 0.0, 0.5, 0.5, 1.0, 2.0, 3.0]).unwrap();
        assert_eq!(k.check_continuous(), Ok(()));
    }

    #[test]
    fn construction_checks() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0], [1.0, 1.0]];
        assert!(matches!(
            NurbsCurve::new(k.clone(), vec![[0.0, 0.0]], None),
            Err(NurbsError::PointCount {
                count: 1,
                expected: 2
            })
        ));
        assert!(matches!(
            NurbsCurve::new(k.clone(), vec![[0.0, f64::INFINITY], [1.0, 1.0]], None),
            Err(NurbsError::PointNotFinite { index: 0 })
        ));
        assert!(matches!(
            NurbsCurve::new(k.clone(), pts.clone(), Some(vec![1.0, 0.0])),
            Err(NurbsError::Weight { index: 1, .. })
        ));
        assert!(matches!(
            NurbsCurve::new(k.clone(), pts.clone(), Some(vec![1.0])),
            Err(NurbsError::WeightCount {
                count: 1,
                expected: 2
            })
        ));
        let c = NurbsCurve::new(k, pts, Some(vec![1.0, 3.0])).unwrap();
        assert_eq!(c.weighted_points().unwrap(), [[0.0, 0.0], [3.0, 3.0]]);
        // (3 u, 3 u) / (1 + 2 u) at u = 1/2: (3/4, 3/4).
        assert_eq!(c.point(0.5, Approach::Above).unwrap(), [0.75, 0.75]);
        assert!(matches!(
            c.split(1.0),
            Err(NurbsError::ParameterOutside { .. })
        ));
        assert!(matches!(
            c.derivs::<33>(0.5, Approach::Above),
            Err(NurbsError::DerivativeOrder { order: 32, .. })
        ));
        assert_eq!(
            c.to_string(),
            "rational curve of degree 1 in 2 dimensions, 2 control points on [0, 1]"
        );
    }

    #[test]
    fn equal_coordinates_stay_exact() {
        // A cubic in the plane y = 0.1: insertion and splitting keep y exactly.
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.1], [0.3, 0.1], [0.7, 0.1], [0.9, 0.1], [1.3, 0.1]];
        let c = NurbsCurve::new(k, pts, None).unwrap();
        let all = |d: &NurbsCurve<2>| d.points().iter().all(|p| p[1] == 0.1);
        assert!(all(&c.insert_knot(0.7, 2).unwrap()));
        let (l, r) = c.split(0.3).unwrap();
        assert!(all(&l) && all(&r));
    }

    /// `c` with each knot of `list` raised by an insertion of its own: what raising them in
    /// one pass is held to.
    fn one_by_one<const D: usize>(
        c: &NurbsCurve<D>,
        list: &[(f64, usize)],
    ) -> Result<NurbsCurve<D>> {
        let mut c = c.clone();
        for &(u, want) in list {
            let have = c.knot_vector().multiplicity(u);
            if have < want {
                c = c.insert_knot(u, want - have)?;
            }
        }
        Ok(c)
    }

    /// PF2922: raising many knots in place is the curve `insert_knot` gives knot by knot, bit
    /// for bit (points, weights, knots), and the same first error: on random curves of every
    /// knot and weight kind, with new knots, existing ones raised, a knot raised past the
    /// degree and one outside the domain.
    #[test]
    fn raising_knots_in_place_is_inserting_them_one_by_one() {
        let mut rng = Rng::new(2922);
        let (mut built, mut refused) = (0, 0);
        for d in curves(29) {
            if has_break(&d) {
                continue;
            }
            let c = ours(&d);
            let p = c.degree();
            for round in 0..4 {
                let mut list: Vec<(f64, usize)> = (0..12)
                    .map(|_| (rng.next_f64(), 1 + (rng.next_u64() % p as u64) as usize))
                    .collect();
                // The curve's own knots, raised.
                for (k, m) in c.knot_vector().breakpoints() {
                    if 0.0 < k && k < 1.0 {
                        list.push((k, (m + 1).min(p)));
                    }
                }
                if round == 1 {
                    list.push((0.5, p + 1));
                }
                if round == 2 {
                    list.push((1.5, 1));
                }
                list.sort_by(|a, b| a.0.total_cmp(&b.0));
                list.dedup_by(|a, b| a.0 == b.0);
                let want = one_by_one(&c, &list);
                assert_eq!(c.with_knots_raised(&list), want, "degree {p} round {round}");
                // the same with the other factors, paid a degree and one a knot
                let direct = list.iter().try_fold(c.clone(), |c, &(u, want)| {
                    let have = c.knot_vector().multiplicity(u);
                    c.insert_knot_with(u, want.saturating_sub(have), Factors::Direct)
                });
                let mut paid = 0;
                let raised = c.with_knots_raised_paid(&list, Factors::Direct, &mut |n| {
                    paid += n;
                    Ok::<_, ()>(())
                });
                assert!(paid <= list.len() * (p + 1));
                let bits = |c: NurbsCurve<3>| {
                    let of =
                        |x: &[[f64; 3]]| x.as_flattened().iter().map(|x| x.to_bits()).collect();
                    let (points, weighted): (Vec<u64>, Vec<u64>) =
                        (of(c.points()), of(c.weighted_points().unwrap_or_default()));
                    (points, weighted, c)
                };
                assert_eq!(raised.unwrap().map(bits), direct.map(bits));
                let held = |w: &NurbsCurve<3>| -> HomogeneousSpan<3> {
                    let points = w
                        .weighted_points()
                        .unwrap_or_else(|| w.points())
                        .iter()
                        .copied();
                    match w.weights() {
                        Some(weights) => points.zip(weights.iter().copied()).collect(),
                        None => points.map(|p| (p, 1.0)).collect(),
                    }
                };
                let want_runs = want.as_ref().ok().and_then(|w| {
                    let runs = held(w);
                    let count = (runs.len() - 1) / p;
                    let run = |i: usize| runs[i * p..=(i + 1) * p].to_vec();
                    (runs.len() == count * p + 1).then(|| (0..count).map(run).collect())
                });
                let free = &mut |_| Ok::<_, core::convert::Infallible>(());
                let Ok(runs) = c.runs_raised(&list, free);
                assert_eq!(runs, want_runs, "degree {p} round {round}");
                if want.is_ok() {
                    built += 1;
                } else {
                    refused += 1;
                }
            }
        }
        assert!(built > 50 && refused > 20, "{built} {refused}");
    }

    /// PF7602: raising the knots of a long curve moves a fixed number of entries a knot. A cubic
    /// of `n` simple knots, each raised to three, and the same with a new knot in every span:
    /// an insertion moves the degree's worth of knots after it and one point, whatever `n` is.
    /// Reading the degree's worth again at each knot moved 3,009,000 knots at `n = 3000`.
    #[test]
    fn raising_the_knots_of_a_long_curve_moves_a_few_a_knot() {
        for n in [300_u32, 3000] {
            let inside = || (1..=n).map(f64::from);
            let end = f64::from(n + 1);
            let knots: Vec<f64> = [0.0; 4]
                .into_iter()
                .chain(inside())
                .chain([end; 4])
                .collect();
            let points: Vec<[f64; 2]> = (0..n + 4)
                .map(|i| [f64::from(i), f64::from(i * i % 7)])
                .collect();
            let raised: Vec<(f64, usize)> = inside().map(|u| (u, 3)).collect();
            let between: Vec<(f64, usize)> =
                inside().flat_map(|u| [(u, 2), (u + 0.5, 1)]).collect();
            for list in [raised, between] {
                let new = raise_unpaid(&knots, &points, 3, &list, |_| true);
                assert_eq!(new.done, list.len());
                assert!(new.moved <= 4 * list.len(), "{n}: {} moved", new.moved);
                if n == 300 {
                    let kv = KnotVector::new(3, knots.clone()).unwrap();
                    let c = NurbsCurve::new(kv, points.clone(), None).unwrap();
                    let want = one_by_one(&c, &list);
                    assert_eq!(c.with_knots_raised(&list), want);
                }
            }
        }
    }
}
