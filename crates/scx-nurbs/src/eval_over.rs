// Written for solidcorex. Apache-2.0.
//! A curve's point and derivatives over a [`Ranged`] scalar: `f64` for values, [`Ivl`] for
//! enclosures (research 63 §3.2, "the scalar-generic form"), and the `f64` jet, a point with
//! its first `K` derivatives apart (any `K` up to [`MAX_ORDER`]).
//!
//! The kernels are [`crate::basis`]'s (A2.2 and A2.3) and [`NurbsCurve`]'s (the point, and
//! the derivatives with the rational quotient rule) written over the scalar, in the same
//! arithmetic order, so in `f64` they give [`NurbsCurve::point`]'s and
//! [`NurbsCurve::derivs`]'s bits. Two things differ in an interval:
//!
//! - The knot difference a basis divides by is [`Ranged::gap`], an enclosure of the
//!   difference itself. The pin's `(U[i+j] - u) + (u - U[i])` would be twice as wide as `u`
//!   and hold zero once `u` is as wide as a span.
//! - An interval wider than a point meets several pieces: each is evaluated on the part of the
//!   interval inside it (the end pieces continue past the domain, as the curve does), and the
//!   results joined. At an interior knot both one-sided values are inside, so the enclosure
//!   holds whichever `side` asks for.
//!
//! A parameter with an end that is not finite gives [`Ranged::undefined`] (NaN, the whole
//! line), as an order of derivative above [`MAX_ORDER`] does.
//!
//! [`Ivl`]: scx_num::interval::Ivl

use scx_num::eft::two_prod;
use scx_num::interval::{Ivl, round_up};
use scx_num::trig::Ranged;

use crate::basis::{FULL, SMALL};
use crate::{Approach, KnotVector, MAX_ORDER, NurbsCurve, NurbsError, Result};

impl<const D: usize> NurbsCurve<D> {
    /// `C(u)` and its first `K` derivatives `C^(k)(u)` on the piece `side` picks: the values
    /// of [`NurbsCurve::derivs`]`::<{K + 1}>`, bit for bit, with the point apart.
    ///
    /// Errors as [`NurbsCurve::derivs`].
    pub fn jet<const K: usize>(&self, u: f64, side: Approach) -> Result<([f64; D], [[f64; D]; K])> {
        if K > MAX_ORDER {
            return Err(NurbsError::DerivativeOrder {
                order: K,
                max: MAX_ORDER,
            });
        }
        if !u.is_finite() {
            return Err(NurbsError::ParameterNotFinite { parameter: u });
        }
        let (point, d) = self.jet_over::<f64, K>(u, side);
        if point
            .iter()
            .chain(d.iter().flatten())
            .all(|x| x.is_finite())
        {
            Ok((point, d))
        } else {
            Err(NurbsError::Degenerate { parameter: u })
        }
    }

    /// `C(u)` over a scalar: in `f64` the arithmetic of [`NurbsCurve::point`] (its bits where
    /// it succeeds, the non-finite values themselves where it fails); in an interval an
    /// enclosure of `C` over the interval.
    #[must_use]
    pub fn point_over<T: Ranged>(&self, u: T, side: Approach) -> [T; D] {
        if self.spread(u) {
            return self.jet_over::<T, 1>(u, side).0;
        }
        let undefined = [T::undefined(); D];
        self.pieces(
            u,
            side,
            undefined,
            join,
            |u, span| {
                if self.degree() < SMALL {
                    self.point_span::<T, SMALL>(u, span, false)
                } else {
                    self.point_span::<T, FULL>(u, span, false)
                }
            },
            |s0, s1| self.run_hull::<T, 0>(s0, s1).map(|j| j.0),
        )
    }

    /// `C(u) - o` over a scalar, for `u` one value: the basis sums to one, so it is the sum over
    /// the control points less `o`, each difference taken in `T`: of the stored `w P` less `w o`
    /// where there are weights, the numbers [`NurbsCurve::point`] reads.
    #[must_use]
    pub fn point_less<T: Ranged>(&self, u: T, side: Approach, o: [f64; D]) -> [T; D] {
        self.pieces(
            u,
            side,
            [T::undefined(); D],
            join,
            |u, span| {
                if self.degree() < SMALL {
                    self.span_less::<T, SMALL>(u, span, &o)
                } else {
                    self.span_less::<T, FULL>(u, span, &o)
                }
            },
            |_, _| None,
        )
    }

    /// `C(u)` and `C^(k)(u)` for `k` in `1..=K` over a scalar: in `f64` the arithmetic of
    /// [`NurbsCurve::derivs`]`::<{K + 1}>`; in an interval an enclosure of each over the
    /// interval.
    #[must_use]
    pub fn jet_over<T: Ranged, const K: usize>(
        &self,
        u: T,
        side: Approach,
    ) -> ([T; D], [[T; D]; K]) {
        self.jet_over_with(u, side, false)
    }

    /// [`NurbsCurve::jet_over`] with each derivative of an order below `K` also centred on
    /// the next ([`NurbsCurve::centred`]): never wider, and much narrower over a piece far
    /// shorter than its span. For a search that halves pieces down to the floats (the
    /// property search, PF2407); `jet_over`'s other callers keep its derivatives as they are.
    #[must_use]
    pub fn jet_centred_over<T: Ranged, const K: usize>(
        &self,
        u: T,
        side: Approach,
    ) -> ([T; D], [[T; D]; K]) {
        self.jet_over_with(u, side, true)
    }

    /// [`NurbsCurve::jet_over`], with `derivs` [`NurbsCurve::jet_centred_over`].
    fn jet_over_with<T: Ranged, const K: usize>(
        &self,
        u: T,
        side: Approach,
        derivs: bool,
    ) -> ([T; D], [[T; D]; K]) {
        let undefined = ([T::undefined(); D], [[T::undefined(); D]; K]);
        if K > MAX_ORDER {
            return undefined;
        }
        if K == 0 && self.spread(u) {
            return (self.jet_over::<T, 1>(u, side).0, undefined.1);
        }
        let both = |a: ([T; D], [[T; D]; K]), b: ([T; D], [[T; D]; K])| {
            let mut d = a.1;
            for (x, y) in d.iter_mut().zip(b.1) {
                *x = join(*x, y);
            }
            (join(a.0, b.0), d)
        };
        let jet = self.pieces(
            u,
            side,
            undefined,
            both,
            |u, span| {
                if self.degree() < SMALL {
                    self.jet_span::<T, SMALL, K>(u, span)
                } else {
                    self.jet_span::<T, FULL, K>(u, span)
                }
            },
            |s0, s1| self.run_hull::<T, K>(s0, s1),
        );
        self.centred(u, side, jet, derivs)
    }

    /// The point of `jet` (the enclosures over `u`) met with the centred form
    /// `C(m) + C'(u) (u - m)` about `u`'s middle `m`, where `u` is wider than a point and the
    /// curve is continuous over it ([`NurbsCurve::spread`]): by
    /// the mean value theorem, coordinate by coordinate, `C(t) - C(m)` lies in
    /// `C'(u) (t - m)` for a curve continuous and smooth on each piece. The basis form's
    /// enclosure grows with the control points' size (each term's width is the basis
    /// function's times `|P|`), the centred one only with the derivative's, which is what a
    /// box much shorter than its span needs. An `f64` and a point interval are as they were.
    ///
    /// With `derivs`, each derivative `C^(k)`, `k < K`, the same way from `C^(k+1)`, highest first (so each
    /// reads the next one already met), where `C^(k)` is continuous over `u`: every knot of
    /// the domain's inside in `[lo, hi]` held at most `p - k` times (PF2407). The basis form's
    /// `k`-th derivative grows as `|P|` over the knot spacing to the `k`-th power times `u`'s
    /// width: on a curve with spans of `1e-6` at `|P| = 5` the second derivative's enclosure
    /// over a piece one float wide was 900 wide where its value is 120, so a radius search
    /// halved to the floats' resolution along a stretch of `3e-8` without deciding it. The
    /// point is met with the first derivative as the basis form reads it, so it is the same
    /// whatever `K`; a derivative may be narrower for a higher `K` (it has a next order).
    fn centred<T: Ranged, const K: usize>(
        &self,
        u: T,
        side: Approach,
        jet: ([T; D], [[T; D]; K]),
        derivs: bool,
    ) -> ([T; D], [[T; D]; K]) {
        let (point, mut d) = jet;
        let Some(&first) = d.first() else {
            return (point, d);
        };
        if !self.spread(u) {
            return (point, d);
        }
        let (lo, hi) = u.ends();
        let m = 0.5 * lo + 0.5 * hi;
        let dt = u - T::lift(m);
        // The centred form of order `k` is as wide as `C^(k+1)`'s size times `u`'s width at
        // least: where no order's basis enclosure is wider than that, it cannot narrow one, and
        // the middle's jet is not taken.
        let held = self.held_inside(lo, hi);
        let p = self.degree();
        let narrows = |k: usize| {
            let (Some(this), Some(next)) = (d.get(k), d.get(k + 1)) else {
                return false;
            };
            this.iter().zip(next).any(|(&x, &dx)| {
                let (xl, xh) = x.ends();
                let (nl, nh) = dx.ends();
                xh - xl > nl.abs().max(nh.abs()) * (hi - lo)
            })
        };
        // perf: one more jet, at the middle, where it narrows a derivative (PF2407): +14% to
        // +17% on the shape-check suites, property search only (docs/research/88,
        // repair-cusps-4 slice 1)
        if derivs && K > 1 && held < p && (0..K - 1).any(|k| k + 1 + held <= p && narrows(k)) {
            let (_, mid) = self.jet_over::<T, K>(T::lift(m), side);
            for k in (0..K - 1).rev() {
                // `d[k]` is the derivative of order `k + 1`
                if k + 1 + held > p {
                    continue;
                }
                let (Some(&next), Some(&at)) = (d.get(k + 1), mid.get(k)) else {
                    continue;
                };
                if let Some(slot) = d.get_mut(k) {
                    for ((x, c), dx) in slot.iter_mut().zip(at).zip(next) {
                        meet(x, c + dx * dt);
                    }
                }
            }
        }
        // the point from the first derivative as read (not met above), so it is the same
        // whatever `K`
        let mid = self.point_over(T::lift(m), side);
        (centred_on(u, T::lift(m), point, mid, first), d)
    }

    /// The most times a knot of the domain's inside in `[lo, hi]` is held (0 for none).
    fn held_inside(&self, lo: f64, hi: f64) -> usize {
        let ks = self.knots();
        let (low, high) = self.knot_vector().ends();
        let (a, b) = (
            ks.partition_point(|&k| k < lo.max(low) || k <= low),
            ks.partition_point(|&k| k <= hi.min(high) && k < high),
        );
        let mut most = 0;
        let mut run = 0;
        let mut prev = f64::NAN;
        for &k in ks.get(a..b).unwrap_or(&[]) {
            if k == prev {
                run += 1;
            } else {
                (run, prev) = (1, k);
            }
            most = most.max(run);
        }
        most
    }

    /// Whether `u` is wider than a point, with finite ends, and the curve is continuous
    /// over it: every knot strictly inside has multiplicity at most the degree. The point
    /// over such a `u` is [`NurbsCurve::centred`]'s (an `f64` never is).
    fn spread<T: Ranged>(&self, u: T) -> bool {
        let (lo, hi) = u.ends();
        if !(lo < hi && lo.is_finite() && hi.is_finite()) {
            return false;
        }
        let ks = self.knots();
        let (a, b) = (
            ks.partition_point(|&k| k <= lo),
            ks.partition_point(|&k| k < hi),
        );
        // A knot inside the domain repeats at most `p` times (the curve is C0, checked where
        // it is built), so only those at or past the domain's ends are read.
        let (low, high) = self.knot_vector().ends();
        let (inner_lo, inner_hi) = (
            ks.partition_point(|&k| k <= low),
            ks.partition_point(|&k| k < high),
        );
        let p = self.degree();
        let repeats = |range: core::ops::Range<usize>| {
            let mut run = 0_usize;
            let mut prev = f64::NAN;
            for &k in ks.get(range).unwrap_or(&[]) {
                if k == prev {
                    run += 1;
                } else {
                    (run, prev) = (1, k);
                }
                if run > p {
                    return true;
                }
            }
            false
        };
        !repeats(a..b.min(inner_lo)) && !repeats(a.max(inner_hi)..b)
    }

    /// `C(u)` and `C^(k)(u)`, `k` in `1..=K`, on the one piece `span` alone: its polynomial
    /// (continued past the piece where `u` reaches out of it), never a neighbour's, so a
    /// curve with a corner at a knot keeps each side's derivative apart. In an interval an
    /// enclosure over `u` (the basis form, not [`NurbsCurve::jet_over`]'s centred one).
    ///
    /// `None` where `span` is not the index of a knot span (below `p`, or with fewer than
    /// `p` knots above it) or `K` is above [`MAX_ORDER`].
    #[must_use]
    pub fn jet_on_piece<T: Ranged, const K: usize>(
        &self,
        span: usize,
        u: T,
    ) -> Option<([T; D], [[T; D]; K])> {
        if K > MAX_ORDER || span < self.degree() {
            return None;
        }
        if self.degree() < SMALL {
            self.jet_span::<T, SMALL, K>(u, span)
        } else {
            self.jet_span::<T, FULL, K>(u, span)
        }
    }

    /// `C(u)` for `u` inside `[lo, hi]`, a stretch within one span of the knots:
    /// [`NurbsCurve::point_over`]'s enclosure read on that span alone, its centre too, where an
    /// end of `u` at a knot does not bring in the next span. A scalar carrying derivatives keeps
    /// this span's, where `point_over` joins both sides' (row PF6875: a parametric speed that
    /// jumps at a knot).
    ///
    /// The span is the one above `lo`, and must be the one below `hi`: a point between them,
    /// rounded, may be either end and name a neighbour. [`Ranged::undefined`] for a stretch
    /// across a knot, one of no length, or a `u` reaching out of it.
    #[must_use]
    pub fn point_within<T: Ranged>(&self, u: T, (lo, hi): (f64, f64)) -> [T; D] {
        let undefined = [T::undefined(); D];
        let (a, b) = u.ends();
        if !(lo < hi && lo <= a && b <= hi) {
            return undefined;
        }
        let ks = self.knot_vector();
        let span = ks.span_of(lo, Approach::Above);
        if span != ks.span_of(hi, Approach::Below) {
            return undefined;
        }
        let Some((point, [d1])) = self.jet_on_piece::<T, 1>(span, u) else {
            return undefined;
        };
        if a == b {
            return point;
        }
        let m = T::lift(0.5 * a + 0.5 * b);
        let Some((mid, _)) = self.jet_on_piece::<T, 1>(span, m) else {
            return undefined;
        };
        centred_on(u, m, point, mid, d1)
    }

    /// `eval` on every piece `u` meets, each with `u` clipped to it, joined; on the one piece
    /// `side` picks for a point. A run of two or more pieces wholly inside `u` is `run`'s
    /// (the first and last piece's spans), where it gives one; else piece by piece.
    fn pieces<T: Ranged, R: Copy>(
        &self,
        u: T,
        side: Approach,
        undefined: R,
        join: impl Fn(R, R) -> R,
        eval: impl Fn(T, usize) -> Option<R>,
        run: impl Fn(usize, usize) -> Option<R>,
    ) -> R {
        let (lo, hi) = u.ends();
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return undefined;
        }
        let kv = self.knot_vector();
        if lo == hi {
            return eval(u, kv.span_of(lo, side)).unwrap_or(undefined);
        }
        let (low, high) = kv.ends();
        let knots = kv.knots();
        let mut all: Option<R> = None;
        let mut add = |r: R| all = Some(all.map_or(r, |acc| join(acc, r)));
        // The piece `span` alone, `u` clipped to it (the end pieces continued past the domain).
        let one = |span: usize| -> Option<Option<R>> {
            let (&a, &b) = (knots.get(span)?, knots.get(span + 1)?);
            if a >= b {
                return Some(None);
            }
            let a = if a <= low { f64::NEG_INFINITY } else { a };
            let b = if b >= high { f64::INFINITY } else { b };
            eval(u.clip(a, b), span).map(Some)
        };
        // The pending run of whole pieces: its first and last span, and how many (two
        // standing for two or more).
        let mut pending: Option<(usize, usize, usize)> = None;
        let flush = |pending: &mut Option<(usize, usize, usize)>, add: &mut dyn FnMut(R)| {
            let Some((s0, s1, count)) = pending.take() else {
                return Some(());
            };
            if count >= 2
                && let Some(r) = run(s0, s1)
            {
                add(r);
                return Some(());
            }
            for span in s0..=s1 {
                if let Some(r) = one(span)? {
                    add(r);
                }
            }
            Some(())
        };
        let last = kv.span_of(hi, side);
        let mut span = kv.span_of(lo, side);
        while span <= last {
            let (Some(&a), Some(&b)) = (knots.get(span), knots.get(span + 1)) else {
                return undefined;
            };
            if a >= b {
                span += 1;
                continue;
            }
            // Wholly inside `u`: the piece's own interval, not continued past the domain.
            let whole = lo <= a && b <= hi && (a > low || lo == a) && (b < high || hi == b);
            if whole {
                // Every later piece up to `last` starts past this one, inside the domain,
                // so it is whole exactly where its end `e` is: `e <= hi`, and the domain's
                // high end only where that is `hi`. The ends rise, so those pieces are the
                // ones up to the last such end, found by bisection: `e_span` is that span.
                let Some(ends) = knots.get(span + 1..=last + 1) else {
                    return undefined;
                };
                let n = ends.partition_point(|&k| k <= hi && (k < high || k == hi));
                let e_span = span + n.max(1) - 1;
                let (Some(&end), Some(run)) = (knots.get(e_span + 1), knots.get(span..=e_span + 1))
                else {
                    return undefined;
                };
                // The last non-empty piece of the run: the last knot below its end.
                let s1 = span + run.partition_point(|&k| k < end).max(1) - 1;
                let count = if s1 > span { 2 } else { 1 };
                pending = Some(match pending {
                    Some((s0, _, c)) => (s0, s1, c + count),
                    None => (span, s1, count),
                });
                span = e_span + 1;
                continue;
            }
            if flush(&mut pending, &mut add).is_none() {
                return undefined;
            }
            match one(span) {
                Some(Some(r)) => add(r),
                Some(None) => {}
                None => return undefined,
            }
            span += 1;
        }
        if flush(&mut pending, &mut add).is_none() {
            return undefined;
        }
        all.unwrap_or(undefined)
    }

    /// The point and first derivative (for `K` at most one) of a polynomial curve over the
    /// whole spans `s0..=s1`: the hull of the B-spline control points and of the hodograph's,
    /// `p (P[i+1] - P[i]) / (U[i+p+1] - U[i+1])` (Piegl and Tiller, *The NURBS Book*, §3.3;
    /// each span lies in its own `p + 1` points, by the convex hull property). `None` for a
    /// rational curve, `K` above one, or a step of no length (a break in the curve).
    ///
    /// Only for a ring that holds an interval as one value ([`Ranged::from_ivl`]): a hull of
    /// control points is a constant, so a ring carrying derivatives of the parameter (a dual
    /// number, a jet) would lose them; such a ring reads the run piece by piece, its own
    /// arithmetic carrying them.
    ///
    /// In [`Ivl`](scx_num::interval::Ivl) a long run is read from the curve's
    /// [`RunTree`](crate::run_tree::RunTree), the same boxes bit for bit.
    fn run_hull<T: Ranged, const K: usize>(
        &self,
        s0: usize,
        s1: usize,
    ) -> Option<([T; D], [[T; D]; K])> {
        if K > 1 || self.weights().is_some() {
            return None;
        }
        T::from_ivl(Ivl::from(0.0))?;
        let first = s0.checked_sub(self.degree())?;
        if let Some((p, d1)) = match self.run_boxes(s0, s1) {
            crate::run_tree::Run::Boxes(b) => Some(b),
            crate::run_tree::Run::Gap => return None,
            crate::run_tree::Run::Unread => None,
        } {
            let mut point = [T::undefined(); D];
            for (x, b) in point.iter_mut().zip(p) {
                *x = T::from_ivl(b)?;
            }
            let mut d = [[T::undefined(); D]; K];
            if let Some(slot) = d.first_mut() {
                for (x, b) in slot.iter_mut().zip(d1) {
                    *x = T::from_ivl(b)?;
                }
            }
            return Some((point, d));
        }
        let points = self.points().get(first..=s1)?;
        let mut point = [T::undefined(); D];
        let (head, rest) = points.split_first()?;
        for (x, &a) in point.iter_mut().zip(head) {
            *x = T::lift(a);
        }
        for q in rest {
            for (x, &a) in point.iter_mut().zip(q) {
                *x = x.join(T::lift(a));
            }
        }
        let mut d = [[T::undefined(); D]; K];
        if let Some(d1) = d.first_mut() {
            let mut acc: Option<[T; D]> = None;
            for i in first..s1 {
                let v = self.run_step::<T>(i)?.1?;
                acc = Some(acc.map_or(v, |a| join(a, v)));
            }
            *d1 = acc?;
        }
        Some((point, d))
    }

    /// Enclose a single point, accumulating the basis sum about a nearby
    /// control point even at a singleton parameter. This keeps the
    /// roundoff in a distance search local on a translated curve.
    /// At a knot only the piece selected by `side` contributes.
    ///
    /// A rational curve is read from its stored homogeneous points, as [`NurbsCurve::point`] and
    /// its interval jet are.
    #[must_use]
    pub fn point_enclosed_at(&self, u: f64, side: Approach) -> [Ivl; D] {
        if !u.is_finite() {
            return [Ivl::undefined(); D];
        }
        let span = self.knot_vector().span_of(u, side);
        let t = Ivl::from(u);
        let value = if self.degree() < SMALL {
            self.point_span::<Ivl, SMALL>(t, span, true)
        } else {
            self.point_span::<Ivl, FULL>(t, span, true)
        };
        value.unwrap_or_else(|| [Ivl::undefined(); D])
    }

    /// The farthest, bounded above, the stored curve `sum N_i H_i / sum N_i w_i` lies over
    /// `[lo, hi]` from the curve of its control points, `sum N_i w_i P_i / sum N_i w_i`: the
    /// stored homogeneous points `H_i` are `w_i P_i` rounded (or `P_i` is `H_i / w_i` rounded,
    /// [`NurbsCurve::from_homogeneous`]). [`NurbsCurve::point`] and every
    /// enclosure read the first, the derivatives in `f64` ([`NurbsCurve::derivs`]) the second. Zero for a polynomial curve and
    /// wherever every product is exact.
    ///
    /// The difference is `sum N_i (H_i - w_i P_i) / sum N_i w_i`. On a piece itself the basis is
    /// not negative, so that is at most the largest `|H_i - w_i P_i| / w_i`, about a rounding of
    /// the point. Past the domain's ends the basis takes both signs and can magnify it without
    /// limit: there it is enclosed over the range. `INFINITY` where it cannot be bounded.
    #[must_use]
    pub fn numerators_off(&self, lo: f64, hi: f64) -> f64 {
        let (Some(weighted), Some(weights)) = (self.weighted_points(), self.weights()) else {
            return 0.0;
        };
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return f64::INFINITY;
        }
        let (kv, p) = (self.knot_vector(), self.degree());
        let first = kv.span_of(lo, Approach::Above);
        let last = kv.span_of(hi, Approach::Below).max(first);
        let mut worst = 0.0_f64;
        for span in first..=last {
            let (Some(&a), Some(&b)) = (kv.knots().get(span), kv.knots().get(span + 1)) else {
                return f64::INFINITY;
            };
            if a >= b {
                continue;
            }
            let local = span - p..=span;
            let (Some(hs), Some(ws), Some(ps)) = (
                weighted.get(local.clone()),
                weights.get(local.clone()),
                self.points().get(local),
            ) else {
                return f64::INFINITY;
            };
            let mut off = [[Ivl::new(0.0, 0.0); D]; FULL];
            let mut inside = [0.0_f64; D];
            for (row, ((h, &w), q)) in off.iter_mut().zip(hs.iter().zip(ws).zip(ps)) {
                for (((x, most), &h), &q) in row.iter_mut().zip(&mut inside).zip(h).zip(q) {
                    if let Some(d) = numerator_off(h, w, q) {
                        *x = d;
                        *most = most.max(round_up(d.mag() / w));
                    }
                }
            }
            if inside.iter().all(|&x| x == 0.0) {
                continue;
            }
            worst = worst.max(length_above(inside.map(Ivl::from)));
            let mut past =
                |u| worst = worst.max(self.numerators_past(span, u, (&off, ws), HALVINGS));
            if span == first && lo < a {
                past((lo, hi.min(a)));
            }
            if span == last && hi > b {
                past((lo.max(b), hi));
            }
        }
        worst
    }

    /// [`NurbsCurve::numerators_off`] over `[lo, hi]` past the ends of the piece `span`, from its
    /// points' differences and weights. The basis over a wide range may not show the weights'
    /// sum to keep its sign: the range is then halved, `halvings` times at most.
    fn numerators_past(
        &self,
        span: usize,
        (lo, hi): (f64, f64),
        (off, weights): (&[[Ivl; D]; FULL], &[f64]),
        halvings: usize,
    ) -> f64 {
        let Some(basis) = self
            .knot_vector()
            .values_over::<Ivl, FULL>(span, Ivl::new(lo, hi))
        else {
            return f64::INFINITY;
        };
        let mut sum = [Ivl::new(0.0, 0.0); D];
        let mut w = Ivl::new(0.0, 0.0);
        for ((&n, row), &wi) in basis.iter().zip(off).zip(weights) {
            for (x, &d) in sum.iter_mut().zip(row) {
                *x = *x + n * d;
            }
            w = w + n * Ivl::from(wi);
        }
        let got = length_above(sum.map(|x| x / w));
        let mid = f64::midpoint(lo, hi);
        if got.is_finite() || halvings == 0 || !(lo < mid && mid < hi) {
            return got;
        }
        let half = |u| self.numerators_past(span, u, (off, weights), halvings - 1);
        let below = half((lo, mid));
        // One half without a bound leaves none for the whole.
        if below.is_finite() {
            below.max(half((mid, hi)))
        } else {
            below
        }
    }

    /// `C(u)` on the piece `span`, with scratch width `N > p`: [`NurbsCurve::point`]'s
    /// `point_n` over `T`.
    fn point_span<T: Ranged, const N: usize>(
        &self,
        u: T,
        span: usize,
        local_sum: bool,
    ) -> Option<[T; D]> {
        let p = self.degree();
        let zero = T::lift(0.0);
        let mut n = [zero; N];
        values_over(self.knot_vector().window(span)?, u, &mut n);
        let local = span - p..=span;
        let points = self.points().get(local.clone())?;
        let o = if local_sum {
            derivative_origin(points)
        } else {
            origin(u, points)
        };
        let mut c = [zero; D];
        let (Some(weighted), Some(weights)) = (self.weighted_points(), self.weights()) else {
            for (&alpha, q) in n.iter().zip(self.points().get(local)?) {
                c = blend_about(c, alpha, q, 1.0, o);
            }
            return Some(moved(c, o));
        };
        let mut w = zero;
        // The distance chord uses the jet on the piece, so its endpoint must be of the same
        // curve, the stored numerators' (`jet_span`): N_i (H_i - w_i o), each difference enclosed
        // by its own size.
        if local_sum {
            let pairs = weighted.get(local.clone())?.iter().zip(points);
            for ((&alpha, (h, q)), &weight) in n.iter().zip(pairs).zip(weights.get(local)?) {
                let basis = alpha * T::lift(weight);
                c = match numerators_about(h, weight, o) {
                    Some((q, back)) => blend_by(c, times(alpha, back), q),
                    None => blend_by(c, basis, about(q, 1.0, o)),
                };
                w = w + basis;
            }
            return Some(moved(c.map(|x| x / w), o));
        }
        let pairs = weighted.get(local.clone())?.iter().zip(weights.get(local)?);
        for (&alpha, (q, &wq)) in n.iter().zip(pairs) {
            c = blend_about(c, alpha, q, wq, o);
            w = w + alpha * T::lift(wq);
        }
        Some(moved(c.map(|x| x / w), o))
    }

    /// `C(u) - o` on the piece `span`, with scratch width `N > p` ([`NurbsCurve::point_less`]).
    fn span_less<T: Ranged, const N: usize>(
        &self,
        u: T,
        span: usize,
        o: &[f64; D],
    ) -> Option<[T; D]> {
        let zero = T::lift(0.0);
        let mut n = [zero; N];
        values_over(self.knot_vector().window(span)?, u, &mut n);
        let local = span - self.degree()..=span;
        let mut c = [zero; D];
        let (Some(weighted), Some(weights)) = (self.weighted_points(), self.weights()) else {
            for (&alpha, q) in n.iter().zip(self.points().get(local)?) {
                c = blend_about(c, alpha, q, 1.0, Some(*o));
            }
            return Some(c);
        };
        // the stored `w P` less `w o`, as [`NurbsCurve::point`] sums it: a `P` divided out of it
        // is rounded already, by its distance from the world's origin
        let mut w = zero;
        for ((&alpha, q), &wq) in n
            .iter()
            .zip(weighted.get(local.clone())?)
            .zip(weights.get(local)?)
        {
            c = blend_about(c, alpha, q, wq, Some(*o));
            w = w + alpha * T::lift(wq);
        }
        Some(c.map(|x| x / w))
    }

    /// `C(u)` and `C^(k)(u)`, `k` in `1..=K`, on the piece `span`, with scratch width `N > p`:
    /// [`NurbsCurve::derivs`]'s `derivs_n` over `T`, the point's row kept apart.
    fn jet_span<T: Ranged, const N: usize, const K: usize>(
        &self,
        u: T,
        span: usize,
    ) -> Option<([T; D], [[T; D]; K])> {
        let p = self.degree();
        let zero = T::lift(0.0);
        let mut n0 = [zero; N];
        let mut nd = [[zero; N]; K];
        derivs_over(self.knot_vector().window(span)?, u, &mut n0, &mut nd)?;
        let local = span - p..=span;
        let points = self.points().get(local.clone())?;
        let o = origin(u, points);
        let mut c0 = [zero; D];
        let mut c = [[zero; D]; K];
        let Some(weights) = self.weights() else {
            // C^(k) = sum_i N^(k)[i] P[i].
            // The derivatives' basis functions sum to zero, so at a point they are taken
            // about [`derivative_origin`]: each term is then of the points' spread over the
            // knot gaps, not of their distance from the origin over the gaps, whose
            // rounding would swamp a short span's derivative far from the origin.
            let od = o.or_else(|| derivative_origin(points));
            // Each point moved once, for every order (SD242): each sum is over the points in
            // the same order as one order at a time, so the same bits.
            for (i, q) in points.iter().enumerate() {
                let qd = about(q, 1.0, od);
                let q0 = if o.is_some() { qd } else { about(q, 1.0, o) };
                c0 = blend_by(c0, *n0.get(i)?, q0);
                for (ck, row) in c.iter_mut().zip(&nd) {
                    *ck = blend_by(*ck, *row.get(i)?, qd);
                }
            }
            return Some((moved(c0, o), c));
        };
        let weights = weights.get(local.clone())?;
        let weighted = self.weighted_points()?.get(local)?;
        // d[k] = sum_j w[j] N^(k)[j], the derivatives of the weight function.
        let mut d0 = zero;
        for (&b, &w) in n0.iter().zip(weights) {
            d0 = d0 + T::lift(w) * b;
        }
        let mut d = [zero; K];
        for (dk, row) in d.iter_mut().zip(&nd) {
            for (&b, &w) in row.iter().zip(weights) {
                *dk = *dk + T::lift(w) * b;
            }
        }
        // binomial[k - 1][j - 1] = C(k, j), exact.
        let mut binomial = [[0.0; K]; K];
        let mut prev = [0.0; K];
        for row in &mut binomial {
            let mut left = 1.0;
            for (v, &pv) in row.iter_mut().zip(&prev) {
                *v = left + pv;
                left = pv;
            }
            prev = *row;
        }
        // R^(k)[i] = (w[i] N^(k)[i] - sum_{j=1..=k} C(k, j) d[j] R^(k-j)[i]) / d[0], then
        // C^(k) = sum_i R^(k)[i] P[i].
        // Where `T` encloses, the stored numerators `H[i]` that [`NurbsCurve::point`] reads stand
        // for `w[i] P[i]`, and `R` is taken without the weight (`numerators_about`).
        for (i, ((&w, q), h)) in weights.iter().zip(points).zip(weighted).enumerate() {
            let (q, by) = numerators_about(h, w, o).unwrap_or_else(|| (about(q, 1.0, o), w));
            let r0 = times(*n0.get(i)?, by) / d0;
            let mut col = [zero; K];
            for (k, (row, brow)) in nd.iter().zip(&binomial).enumerate() {
                let (done, rest) = col.split_at_mut(k);
                let mut v = times(*row.get(i)?, by);
                let earlier = done.iter().rev().chain(core::iter::once(&r0));
                for ((&b, &dj), &rk) in brow.iter().zip(&d).zip(earlier) {
                    v = v - T::lift(b) * dj * rk;
                }
                *rest.first_mut()? = v / d0;
            }
            c0 = blend_by(c0, r0, q);
            for (ck, &rk) in c.iter_mut().zip(&col) {
                *ck = blend_by(*ck, rk, q);
            }
        }
        Some((moved(c0, o), c))
    }
}

/// The most times [`NurbsCurve::numerators_past`] halves a range past a curve's end.
const HALVINGS: usize = 8;

/// `h - w q` enclosed, or `None` where it is exactly zero.
#[must_use]
pub fn numerator_off(h: f64, w: f64, q: f64) -> Option<Ivl> {
    if h == 0.0 && q == 0.0 {
        return None;
    }
    let (p, e) = two_prod(w, q);
    // [`two_prod`]'s error is exact only where it does not underflow.
    if !(p.is_finite() && p.abs() > 1e-280) {
        return Some(Ivl::from(h) - Ivl::from(w) * Ivl::from(q));
    }
    (h != p || e != 0.0).then(|| Ivl::from(h) - Ivl::from(p) - Ivl::from(e))
}

/// The length of a vector of intervals, bounded above: `INFINITY` where it has no bound.
fn length_above<const D: usize>(v: [Ivl; D]) -> f64 {
    let sum = v.iter().fold(Ivl::new(0.0, 0.0), |s, x| s + x.square());
    let long = sum.sqrt().hi;
    if long.is_nan() { f64::INFINITY } else { long }
}

/// `c + alpha q`, coordinate by coordinate ([`crate::point::Control::blend`]).
fn blend<T: Ranged, const D: usize>(mut c: [T; D], alpha: T, q: &[f64; D]) -> [T; D] {
    for (x, &a) in c.iter_mut().zip(q) {
        *x = *x + alpha * T::lift(a);
    }
    c
}

impl KnotVector {
    /// The basis functions on the piece `span` at `u`, over a scalar: entry `k` is
    /// `N[span - p + k](u)` for `k` in `0..=p`, the entries past `p` zero. In `f64` the
    /// arithmetic of [`KnotVector::basis`]; in an interval an enclosure over `u` of the piece's
    /// polynomials (continued past the piece where `u` reaches past it: the caller cuts `u`
    /// at the knots, as [`NurbsCurve::point_over`] does). For a tensor product over a scalar,
    /// a surface's `point_over`.
    ///
    /// `None` where `span` is not the index of a knot span of this vector (below `p`, or with
    /// fewer than `p` knots above it) or `N` is not above the degree.
    #[must_use]
    pub fn values_over<T: Ranged, const N: usize>(&self, span: usize, u: T) -> Option<[T; N]> {
        if self.degree() >= N || span < self.degree() {
            return None;
        }
        let window = self.window(span)?;
        let mut n = [T::lift(0.0); N];
        values_over(window, u, &mut n);
        Some(n)
    }
}

/// The local origin a wide `u` is evaluated about: the piece's first control point, or none
/// for a `u` of one value (an `f64` among them), which keeps [`NurbsCurve::point`]'s
/// arithmetic. The rational basis sums to one, so `C - o = sum R[i] (P[i] - o)` and every
/// derivative is unchanged; the terms are then the size of the piece and not of its
/// distance from the origin, and an enclosure far from the origin is as tight as one at it.
/// Without the shift each basis interval's width is multiplied by `|P|`, so a curve a few
/// metres out is enclosed hundreds of times wider than its own size warrants.
fn origin<T: Ranged, const D: usize>(u: T, points: &[[f64; D]]) -> Option<[f64; D]> {
    let (lo, hi) = u.ends();
    if lo < hi {
        points.first().copied()
    } else {
        None
    }
}

/// Per coordinate, the first of `points` where the points spread less from it than they
/// reach from zero, else zero: the origin a point's derivatives `Σ N^(k)_i P_i` are taken
/// about (their basis functions sum to zero, so any origin gives the same value in exact
/// arithmetic), the one whose terms, and so roundings, are the smaller.
pub(crate) fn derivative_origin<const D: usize>(points: &[[f64; D]]) -> Option<[f64; D]> {
    let first = *points.first()?;
    let mut o = [0.0; D];
    for (c, (oc, &f)) in o.iter_mut().zip(&first).enumerate() {
        let (mut spread, mut reach) = (0.0_f64, 0.0_f64);
        for q in points {
            let x = q.get(c).copied().unwrap_or(0.0);
            spread = spread.max((x - f).abs());
            reach = reach.max(x.abs());
        }
        if spread < reach {
            *oc = f;
        }
    }
    Some(o)
}

/// [`blend`] of the point `q` (weighted by `w` when it is a weighted point, else `w = 1`)
/// moved by `-o`: `c + alpha (q - w o)`, the difference taken in `T` (so enclosed).
fn blend_about<T: Ranged, const D: usize>(
    mut c: [T; D],
    alpha: T,
    q: &[f64; D],
    w: f64,
    o: Option<[f64; D]>,
) -> [T; D] {
    let Some(o) = o else {
        return blend(c, alpha, q);
    };
    for ((x, &a), &b) in c.iter_mut().zip(q).zip(&o) {
        *x = *x + alpha * (T::lift(a) - T::lift(w) * T::lift(b));
    }
    c
}

/// The point `q` (weighted by `w` when it is a weighted point, else `w = 1`) moved by `-o`,
/// `q - w o` taken in `T` (so enclosed), or `q` itself for no `o`: [`blend_about`]'s term
/// before it is scaled, for [`blend_by`] where one point is blended into several sums.
fn about<T: Ranged, const D: usize>(q: &[f64; D], w: f64, o: Option<[f64; D]>) -> [T; D] {
    let mut r = q.map(T::lift);
    if let Some(o) = o {
        for (x, &b) in r.iter_mut().zip(&o) {
            *x = *x - T::lift(w) * T::lift(b);
        }
    }
    r
}

/// The stored numerators `h` of a control point under the weight `w`, less `w o` (or themselves for
/// no `o`), enclosed by their own size, with what takes them back to `w`'s scale (one, but for a
/// weight below [`SMALL_WEIGHT`]); `None` for a ring of single numbers ([`Ranged::constant_in`]).
///
/// `C - o` is `sum N_i (H_i - w_i o) / sum N_i w_i`. The stored control points are not read: a
/// curve scaled or refined keeps points and numerators that were each rounded on their own, so
/// they can be any number of roundings from `H / w`.
fn numerators_about<T: Ranged, const D: usize>(
    h: &[f64; D],
    w: f64,
    o: Option<[f64; D]>,
) -> Option<([T; D], f64)> {
    let mut r = [T::constant_in(Ivl::new(0.0, 0.0))?; D];
    let (by, back) = if w < SMALL_WEIGHT { TO_ONE } else { (1.0, 1.0) };
    for (k, (x, &h)) in r.iter_mut().zip(h).enumerate() {
        let off = match o.as_ref().and_then(|o| o.get(k)) {
            Some(&o) => numerator_off(h * by, w * by, o).unwrap_or(Ivl::new(0.0, 0.0)),
            None => Ivl::from(h * by),
        };
        *x = T::constant_in(off)?;
    }
    Some((r, back))
}

/// `by x`, `x` itself for one.
fn times<T: Ranged>(x: T, by: f64) -> T {
    if by == 1.0 { x } else { T::lift(by) * x }
}

/// Below this weight a product with it may underflow: [`numerators_about`] takes the weight and its
/// numerators by [`TO_ONE`], a power of two: exactly wherever the scaled number is one a float holds, as the
/// weight is below one still and each numerator below its control point, so neither overflows.
const SMALL_WEIGHT: f64 = f64::from_bits((1023 - 600) << 52);
/// `2^600` and `2^-600`.
const TO_ONE: (f64, f64) = (
    f64::from_bits((1023 + 600) << 52),
    f64::from_bits((1023 - 600) << 52),
);

/// `c + alpha q` for `q` already moved ([`about`]): [`blend_about`]'s bits.
fn blend_by<T: Ranged, const D: usize>(mut c: [T; D], alpha: T, q: [T; D]) -> [T; D] {
    for (x, a) in c.iter_mut().zip(q) {
        *x = *x + alpha * a;
    }
    c
}

/// `c + o` when `c` was taken about `o`.
fn moved<T: Ranged, const D: usize>(mut c: [T; D], o: Option<[f64; D]>) -> [T; D] {
    if let Some(o) = o {
        for (x, &b) in c.iter_mut().zip(&o) {
            *x = *x + T::lift(b);
        }
    }
    c
}

/// `x` narrowed to its part inside `to`, an enclosure of the same value: as it was where the two
/// do not meet.
fn meet<T: Ranged>(x: &mut T, to: T) {
    let (a, b) = to.ends();
    let (pl, ph) = x.ends();
    if a <= ph && b >= pl {
        *x = x.clip(a, b);
    }
}

/// The enclosure `point` of `C(u)` met with the centred form `mid + d1 (u - m)`: `mid` is
/// `C(m)`, `m` a parameter in `u`, and `d1` encloses `C'(u)` ([`NurbsCurve::centred`]).
fn centred_on<T: Ranged, const D: usize>(
    u: T,
    m: T,
    mut point: [T; D],
    mid: [T; D],
    d1: [T; D],
) -> [T; D] {
    let dt = u - m;
    for ((x, c), dx) in point.iter_mut().zip(mid).zip(d1) {
        meet(x, c + dx * dt);
    }
    point
}

fn join<T: Ranged, const D: usize>(mut a: [T; D], b: [T; D]) -> [T; D] {
    for (x, y) in a.iter_mut().zip(b) {
        *x = x.join(y);
    }
    a
}

// perf: same values either way; the branch only changes code size and build time (PR #265).
// Keep large dual/series values behind a reference while repeating them. Otherwise
// LLVM can expand a whole basis table into individual field stores. Keep the direct
// repeat for small scalars, including f64 and intervals.
#[inline(never)]
fn repeat<T: Copy, const N: usize>(value: &T) -> [T; N] {
    [*value; N]
}

fn filled<T: Copy, const N: usize>(value: &T) -> [T; N] {
    if size_of::<T>() > 64 {
        repeat(value)
    } else {
        [*value; N]
    }
}

/// [`crate::basis::values_into`] over `T`, its knot differences [`Ranged::gap`].
fn values_over<T: Ranged, const N: usize>((below, above): (&[f64], &[f64]), u: T, n: &mut [T; N]) {
    let zero = T::lift(0.0);
    // left[j-1] = u - U[span+1-j], right[j-1] = U[span+j] - u, for j in 1..=p. The knots
    // themselves are read from the window where `gap` needs them, not copied beside these,
    // so an `f64` instance, whose `gap` does not read them, keeps no second pair of arrays.
    let mut left = filled::<_, N>(&zero);
    let mut right = filled::<_, N>(&zero);
    for (l, &k) in left.iter_mut().zip(below.iter().rev()) {
        *l = u - T::lift(k);
    }
    for (r, &k) in right.iter_mut().zip(above) {
        *r = T::lift(k) - u;
    }
    *n = filled::<_, N>(&zero);
    if let Some(first) = n.first_mut() {
        *first = T::lift(1.0);
    }
    let p = above.len();
    for j in 1..=p {
        let mut saved = zero;
        let mut pairs = right.iter().zip(left.iter().take(j).rev()).enumerate();
        for value in n.iter_mut().take(j + 1) {
            if let Some((i, (&rr, &ll))) = pairs.next() {
                // rr = U[span + 1 + i] - u, ll = u - U[span + 1 - j + i]. The knots are read
                // without a failure path, so where `gap` ignores them (`f64`) they go.
                let high = above.get(i).copied().unwrap_or(f64::NAN);
                let low = below.get(p + i - j).copied().unwrap_or(f64::NAN);
                let delta = T::gap(rr, ll, high, low);
                let temp = *value;
                *value = saved + temp * (rr / delta);
                saved = temp * (ll / delta);
            } else {
                *value = saved;
            }
        }
    }
}

/// [`crate::basis::derivs_into`] over `T` with `K + 1` rows, row 0 in `n0` and row `k` in
/// `nd[k - 1]`, its knot differences [`Ranged::gap`].
fn derivs_over<T: Ranged, const N: usize, const K: usize>(
    (below, above): (&[f64], &[f64]),
    u: T,
    n0: &mut [T; N],
    nd: &mut [[T; N]; K],
) -> Option<()> {
    let p = above.len();
    let zero = T::lift(0.0);
    // As in `values_over`, the knots `gap` takes are read from the window, not copied.
    let mut left = filled::<_, N>(&zero);
    let mut right = filled::<_, N>(&zero);
    for (l, &k) in left.iter_mut().skip(1).zip(below.iter().rev()) {
        *l = u - T::lift(k);
    }
    for (r, &k) in right.iter_mut().skip(1).zip(above) {
        *r = T::lift(k) - u;
    }

    // ndu[r][j] (r <= j): the basis functions of degree j. ndu[j][r] (j > r): the knot
    // differences they divide by.
    let mut ndu = if size_of::<T>() > 64 || (N == FULL && size_of::<T>() > 32) {
        repeat::<_, N>(&repeat::<_, N>(&zero))
    } else {
        [[zero; N]; N]
    };
    *ndu.first_mut()?.first_mut()? = T::lift(1.0);
    for j in 1..=p {
        let mut saved = zero;
        for r in 0..j {
            // left[j - r] = u - U[span + 1 - (j - r)], right[r + 1] = U[span + 1 + r] - u.
            let (rr, high) = (*right.get(r + 1)?, *above.get(r)?);
            let (ll, low) = (*left.get(j - r)?, *below.get(p - (j - r))?);
            let den = T::gap(rr, ll, high, low);
            *ndu.get_mut(j)?.get_mut(r)? = den;
            let prev = *ndu.get(r)?.get(j - 1)?;
            *ndu.get_mut(r)?.get_mut(j)? = saved + prev * (rr / den);
            saved = prev * (ll / den);
        }
        *ndu.get_mut(j)?.get_mut(j)? = saved;
    }
    let at = |r: usize, c: usize| ndu.get(r).and_then(|row| row.get(c)).copied();

    *n0 = filled::<_, N>(&zero);
    *nd = [filled::<_, N>(&zero); K];
    for (j, v) in n0.iter_mut().enumerate().take(p + 1) {
        *v = at(j, p)?;
    }

    let order = p.min(K);
    for r in 0..=p {
        let mut rows = [filled::<_, N>(&zero); 2];
        let [first, second] = &mut rows;
        let (mut s1, mut s2) = (first, second);
        *s1.first_mut()? = T::lift(1.0);
        for k in 1..=order {
            let mut d = zero;
            let pk = p - k;
            if r >= k {
                let rk = r - k;
                let v = *s1.first()? / at(pk + 1, rk)?;
                *s2.first_mut()? = v;
                d = v * at(rk, pk)?;
            }
            let j1 = if r + 1 >= k { 1 } else { k - r };
            let j2 = if r <= pk + 1 { k - 1 } else { p - r };
            for j in j1..=j2 {
                let rkj = r + j - k;
                let v = (*s1.get(j)? - *s1.get(j - 1)?) / at(pk + 1, rkj)?;
                *s2.get_mut(j)? = v;
                d = d + v * at(rkj, pk)?;
            }
            if r <= pk {
                let v = -*s1.get(k - 1)? / at(pk + 1, r)?;
                *s2.get_mut(k)? = v;
                d = d + v * at(r, pk)?;
            }
            *nd.get_mut(k - 1)?.get_mut(r)? = d;
            (s1, s2) = (s2, s1);
        }
    }

    // Multiply through by p! / (p - k)!, an exact integer in a `u128` to `MAX_DEGREE`.
    let mut factor = u128::try_from(p).ok()?;
    for (k, row) in nd.iter_mut().enumerate().take(order) {
        let f = integer::<T>(factor);
        for v in row.iter_mut().take(p + 1) {
            *v = *v * f;
        }
        factor = factor.checked_mul(u128::try_from(p - (k + 1)).ok()?)?;
    }
    Some(())
}

/// The integer `n` in `T`: its nearest double for an `f64`, as [`crate::basis`] lifts the
/// same factors, and for an interval the doubles either side of it when it is not one (past
/// `2^53`), so the factors of the basis derivatives are enclosed at every degree. The two
/// ends go in by [`Ranged::gap`], which is `right + left` (here the nearest double) for an
/// `f64` and an enclosure of `high - low` for an interval; an `f64`'s join of a value with
/// itself is the value.
fn integer<T: Ranged>(n: u128) -> T {
    let near = n as f64;
    let (lo, hi) = match (near as u128).cmp(&n) {
        core::cmp::Ordering::Equal => (near, near),
        core::cmp::Ordering::Greater => (near.next_down(), near),
        core::cmp::Ordering::Less => (near, near.next_up()),
    };
    let at = |x: f64| T::gap(T::lift(near), T::lift(0.0), x, 0.0);
    if lo == hi {
        T::lift(near)
    } else {
        at(lo).join(at(hi))
    }
}

#[cfg(test)]
mod tests {
    use scx_base::hash::Rng;
    use scx_num::interval::Ivl;
    use scx_testkit::Rat;
    use scx_testkit::data::CurveData;
    use scx_testkit::nurbs as tk;
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    use crate::{Approach, KnotVector, NurbsCurve, NurbsError};

    const SIDES: [(Approach, tk::Side); 2] = [
        (Approach::Below, tk::Side::Below),
        (Approach::Above, tk::Side::Above),
    ];

    /// `values_over` is `basis` bit for bit in `f64`, holds it in an interval, and refuses
    /// a span that is not one and a width not above the degree.
    #[test]
    fn values_over_is_the_basis() {
        let kv =
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]).unwrap();
        for k in 0..=40 {
            let u = f64::from(k) / 40.0;
            for (side, _) in SIDES {
                let b = kv.basis(u, side).unwrap();
                let n = kv.values_over::<f64, 8>(b.span(), u).unwrap();
                assert_eq!(&n[..4], b.values());
                assert!(n[4..].iter().all(|&x| x == 0.0));
                let x = kv.values_over::<Ivl, 8>(b.span(), Ivl::from(u)).unwrap();
                for (i, &w) in x.iter().zip(b.values()) {
                    assert!(i.lo <= w && w <= i.hi);
                }
            }
        }
        assert!(kv.values_over::<f64, 8>(2, 0.5).is_none());
        assert!(kv.values_over::<f64, 8>(7, 0.5).is_none());
        assert!(kv.values_over::<f64, 3>(4, 0.5).is_none());
    }

    /// `jet_on_piece` keeps to its own piece at a C0 knot: the corner of a polyline keeps each
    /// side's slope, an interval reaching past the piece continues that piece's polynomial,
    /// and a span that is not a piece is refused.
    #[test]
    fn jet_on_piece_keeps_to_its_piece_at_a_corner() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let c = NurbsCurve::new(knots, vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]], None).unwrap();
        assert_eq!(
            c.jet_on_piece::<f64, 1>(1, 1.0),
            Some(([1.0, 0.0], [[1.0, 0.0]]))
        );
        assert_eq!(
            c.jet_on_piece::<f64, 1>(2, 1.0),
            Some(([1.0, 0.0], [[0.0, 1.0]]))
        );
        let (x, [d]) = c.jet_on_piece::<Ivl, 1>(1, Ivl::new(0.5, 1.5)).unwrap();
        let [xu, xv] = x;
        let [du, dv] = d;
        assert!(
            xu.lo <= 0.5 && 1.5 <= xu.hi && xu.hi - xu.lo <= 1.0 + 1e-12,
            "{xu:?}"
        );
        assert!(
            xv.lo <= 0.0 && 0.0 <= xv.hi && xv.hi - xv.lo <= 1e-12,
            "{xv:?}"
        );
        assert!(du.lo <= 1.0 && 1.0 <= du.hi && dv.lo <= 0.0 && 0.0 <= dv.hi);
        assert!(dv.hi - dv.lo <= 1e-12, "{dv:?}");
        assert_eq!(c.jet_on_piece::<f64, 1>(0, 0.5), None);
        assert_eq!(c.jet_on_piece::<f64, 1>(3, 0.5), None);
    }

    fn ours(d: &CurveData<3>) -> NurbsCurve<3> {
        let knots = KnotVector::new(d.degree, d.knots.clone()).unwrap();
        NurbsCurve::new(knots, d.points.clone(), d.weights.clone()).unwrap()
    }

    /// Random curves of every knot and weight kind, degrees 1..=5 and 9 (the wide kernel),
    /// without the picks whose interior knot repeats `p + 1` times, which are not curves.
    fn curves(seed: u64) -> Vec<CurveData<3>> {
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
        out.retain(|d| {
            !d.knots
                .iter()
                .filter(|&&k| k > 0.0 && k < 1.0)
                .any(|&k| d.knots.iter().filter(|&&x| x == k).count() > d.degree)
        });
        out
    }

    /// Random parameters across and past the domain, and every knot.
    fn params(rng: &mut Rng, d: &CurveData<3>) -> Vec<f64> {
        let mut us: Vec<f64> = (0..6)
            .map(|_| sample::parameter(rng, &d.knots, (-0.1, 1.1)))
            .collect();
        us.extend(&d.knots);
        us
    }

    fn bits<const D: usize>(v: &[f64; D]) -> [u64; D] {
        v.map(f64::to_bits)
    }

    #[test]
    fn f64_point_is_the_curves_bit_for_bit() {
        let mut rng = Rng::new(11);
        for data in curves(1) {
            let c = ours(&data);
            for u in params(&mut rng, &data) {
                for (side, _) in SIDES {
                    let got = c.point_over(u, side);
                    match c.point(u, side) {
                        Ok(want) => assert_eq!(bits(&got), bits(&want), "{c} at {u} {side}"),
                        Err(_) => assert!(got.iter().any(|x| !x.is_finite())),
                    }
                }
            }
        }
    }

    /// `jet::<K>` against `derivs::<{K + 1}>`, values and errors.
    macro_rules! same_as_derivs {
        ($c:expr, $u:expr, $side:expr, $($k:literal),*) => {$({
            let got = $c.jet::<$k>($u, $side);
            match ($c.derivs::<{ $k + 1 }>($u, $side), got) {
                (Ok(want), Ok((p, d))) => {
                    assert_eq!(bits(&p), bits(&want[0]), "{} at {} order {}", $c, $u, $k);
                    for (g, w) in d.iter().zip(&want[1..]) {
                        assert_eq!(bits(g), bits(w), "{} at {} order {}", $c, $u, $k);
                    }
                }
                (Err(want), Err(got)) => assert_eq!(format!("{want:?}"), format!("{got:?}")),
                (want, got) => panic!("{} at {}: {want:?} vs {got:?}", $c, $u),
            }
        })*};
    }

    #[test]
    fn f64_jet_is_the_derivatives_bit_for_bit() {
        let mut rng = Rng::new(12);
        for data in curves(2) {
            let c = ours(&data);
            for u in params(&mut rng, &data) {
                for (side, _) in SIDES {
                    same_as_derivs!(c, u, side, 0, 1, 2, 3, 4, 5, 9, 31);
                }
            }
            // The over-order and non-finite failures are the derivatives' too.
            same_as_derivs!(c, f64::NAN, Approach::Above, 2, 32);
            same_as_derivs!(c, f64::INFINITY, Approach::Below, 3);
        }
    }

    fn holds(i: Ivl, x: &Rat) -> bool {
        let lo = Rat::from_f64(i.lo).is_none_or(|lo| lo <= *x);
        let hi = Rat::from_f64(i.hi).is_none_or(|hi| *x <= hi);
        lo && hi && !(i.lo.is_nan() || i.hi.is_nan())
    }

    /// Intervals narrow and wide, inside, across knots and past the ends, with the
    /// parameters inside each the exact curve is checked at.
    fn intervals(rng: &mut Rng, d: &CurveData<3>) -> Vec<(Ivl, Vec<f64>)> {
        let mut out = Vec::new();
        for width in [0.0, 1e-9, 1e-3, 0.2, 0.7, 1.6] {
            let a = sample::parameter(rng, &d.knots, (-0.3, 1.1));
            let i = Ivl::new(a, a + width);
            let mut ts = vec![i.lo, i.hi];
            ts.extend(
                (0..2)
                    .map(|_| i.lo + width * rng.next_f64())
                    .filter(|&t| t <= i.hi),
            );
            ts.extend(d.knots.iter().filter(|&&k| i.lo <= k && k <= i.hi));
            ts.sort_by(f64::total_cmp);
            ts.dedup();
            out.push((i, ts));
        }
        out
    }

    /// The curve as `c` stores it, in rationals.
    fn exact_of(c: &NurbsCurve<3>) -> tk::Curve<3> {
        let (p, ks) = (c.degree(), c.knots());
        match (c.weighted_points(), c.weights()) {
            (Some(h), Some(w)) => tk::Curve::from_homogeneous(p, ks, h, w),
            _ => tk::Curve::new(p, ks, c.points(), None),
        }
        .unwrap()
    }

    #[test]
    fn intervals_hold_the_exact_curve() {
        let mut rng = Rng::new(13);
        // The wide kernel only polynomial: its exact rational derivatives take seconds.
        for data in curves(3)
            .into_iter()
            .filter(|d| d.degree < 9 || d.weights.is_none())
        {
            let c = ours(&data);
            let exact = exact_of(&c);
            for (i, ts) in intervals(&mut rng, &data) {
                let point = i.lo == i.hi;
                let got = SIDES.map(|(side, _)| {
                    let (q, d) = c.jet_over::<Ivl, 2>(i, side);
                    [c.point_over(i, side), q, d[0], d[1]]
                });
                for &t in &ts {
                    for (_, tside) in SIDES {
                        // Inside a wide interval both one-sided values are held, at its
                        // ends the one from inside; a point interval holds its side's.
                        let outside = (t == i.lo && tside == tk::Side::Below
                            || t == i.hi && tside == tk::Side::Above)
                            && !point;
                        if outside {
                            continue;
                        }
                        let want = exact.derivs(t, tside, 2).unwrap();
                        for (rows, (side, s)) in got.iter().zip(SIDES) {
                            if point && s != tside {
                                continue;
                            }
                            for (k, row) in rows.iter().enumerate() {
                                let w = &want[k.saturating_sub(1)];
                                for (x, e) in row.iter().zip(&w.exact) {
                                    assert!(
                                        holds(*x, e),
                                        "{c} over {i:?} {side} at {t} row {k}: {x:?} vs {e:?}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// [`NurbsCurve::point_enclosed_at`] holds the exact curve of the stored numerators and
    /// weights (in rationals), clamped and unclamped, inside the domain, at every knot and
    /// past the ends, and inside the domain its width is the curve's size and a few roundings
    /// of its distance from the origin.
    #[test]
    fn a_point_enclosed_far_away_holds_the_exact_curve() {
        let mut rng = Rng::new(19);
        let width = |v: [Ivl; 3]| v.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max);
        let mut base: Vec<_> = curves(5)
            .into_iter()
            .filter(|d| d.degree < 9 || d.weights.is_none())
            .collect();
        for weights in [None, Some(vec![0.7, 1.3, 1e-3, 0.9, 41.0, 0.3])] {
            base.push(CurveData {
                degree: 3,
                knots: (0..10).map(|i| f64::from(i - 3) / 3.0).collect(),
                points: (0..6)
                    .map(|i| [0.3 * f64::from(i), 0.7 - 0.1 * f64::from(i * i), 0.1])
                    .collect(),
                weights,
            });
        }
        for near in base {
            let origin = ours(&near);
            for far in [0.0, 1e3, 1e5, 1e6] {
                let mut data = near.clone();
                for q in &mut data.points {
                    *q = [q[0] + far, q[1] - 0.7 * far, q[2] + 0.1 * far];
                }
                let c = ours(&data);
                let exact = exact_of(&c);
                let (low, high) = c.knot_vector().ends();
                for u in params(&mut rng, &data) {
                    for (side, s) in SIDES {
                        let got = c.point_enclosed_at(u, side);
                        let want = exact.derivs(u, s, 0).unwrap();
                        for (x, e) in got.iter().zip(&want[0].exact) {
                            assert!(holds(*x, e), "{c} at {u} {side}: {x:?} vs {e:?}");
                        }
                        if low <= u && u <= high {
                            let at_origin = width(origin.point_enclosed_at(u, side));
                            assert!(
                                width(got) <= 8.0 * at_origin + 2e-15 * far,
                                "{c} at {u} {side}: {} and {at_origin} at the origin",
                                width(got)
                            );
                        }
                    }
                }
            }
        }
        let c = ours(&curves(5)[0]);
        for u in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(!c.point_enclosed_at(u, Approach::Above)[0].is_finite());
        }
    }

    #[test]
    fn point_intervals_are_tight() {
        let mut rng = Rng::new(14);
        for data in curves(4).into_iter().filter(|d| d.weights.is_none()) {
            let c = ours(&data);
            for u in params(&mut rng, &data) {
                for (side, _) in SIDES {
                    let (Ok(want), got) = (c.point(u, side), c.point_over(Ivl::from(u), side))
                    else {
                        continue;
                    };
                    for (g, w) in got.iter().zip(want) {
                        assert!(g.lo <= w && w <= g.hi, "{c} at {u}");
                        assert!(g.hi - g.lo <= 1e-9 * (1.0 + w.abs()), "{c} at {u}: {g:?}");
                    }
                }
            }
        }
    }

    /// `sum N_i H_i / sum N_i w_i` of the stored homogeneous points, in rationals.
    fn stored(c: &NurbsCurve<3>, u: f64, side: tk::Side) -> Option<[Rat; 3]> {
        let sum = |points: Vec<[f64; 3]>| {
            let data = CurveData {
                degree: c.degree(),
                knots: c.knots().to_vec(),
                points,
                weights: None,
            };
            data.exact().unwrap().derivs(u, side, 0).unwrap()[0]
                .exact
                .clone()
        };
        let over = sum(c.weights()?.iter().map(|&w| [w, 0.0, 0.0]).collect());
        let hom = sum(c.weighted_points()?.to_vec());
        (!over[0].is_zero()).then(|| [0, 1, 2].map(|k| hom[k].checked_div(&over[0]).unwrap()))
    }

    /// The stored curve, read from its rounded homogeneous points, is no farther from the curve
    /// of the control points than [`NurbsCurve::numerators_off`] says, inside the domain and past
    /// its ends, at a point and over a range; inside, that is a rounding or two of the point.
    #[test]
    fn the_stored_numerators_are_as_near_the_control_points_as_said() {
        let mut rng = Rng::new(23);
        let (mut apart, mut past) = (0, 0);
        for near in curves(6).into_iter().filter(|d| d.degree < 9) {
            let Some(weights) = near.weights.clone() else {
                continue;
            };
            let mut data = near.clone();
            for q in &mut data.points {
                *q = [q[0] + 1e6, q[1] - 7e5, q[2] + 1e5];
            }
            let c = ours(&data);
            let exact = data.exact().unwrap();
            let (low, high) = c.knot_vector().ends();
            for u in params(&mut rng, &data) {
                let Some(have) = stored(&c, u, tk::Side::Above) else {
                    continue;
                };
                let want = exact.derivs(u, tk::Side::Above, 0).unwrap();
                let far2 = have
                    .iter()
                    .zip(&want[0].exact)
                    .map(|(a, b)| a - b)
                    .fold(Rat::zero(), |s, d| &s + &(&d * &d));
                for (lo, hi) in [(u, u), (u - 1e-3, u + 2e-3)] {
                    let said = c.numerators_off(lo, hi);
                    if said.is_finite() {
                        let said = Rat::from_f64(said).unwrap();
                        assert!(far2 <= &said * &said, "{c} at {u} in [{lo}, {hi}]");
                    }
                }
                if low <= u && u <= high {
                    assert!(
                        c.numerators_off(u, u) <= 1e6 * 4.0 * f64::EPSILON,
                        "{c} at {u}"
                    );
                } else {
                    past += 1;
                }
                apart += usize::from(!far2.is_zero());
            }
            // Weights of one power of two each: every product exact.
            data.weights = Some(
                weights
                    .iter()
                    .map(|w| scx_num::fmath::exp2(scx_num::fmath::log2(*w).round()))
                    .collect(),
            );
            assert_eq!(ours(&data).numerators_off(low - 1.0, high + 1.0), 0.0);
        }
        assert!(apart > 50 && past > 10, "{apart} apart, {past} past an end");
    }

    // A constant coordinate is exactly the same at every parameter, even
    // with weights whose products with that coordinate round. Enclose
    // the Cartesian controls used by the jet, including at the ends.
    #[test]
    fn a_local_sum_takes_the_weight_after_subtracting_the_origin() {
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let x = 630_000.125_f64;
        let c = NurbsCurve::new(
            knots,
            vec![[x, 0., 0.], [x, 1., 0.], [x, 2., 1.]],
            Some(vec![0.7, 1.17, 0.33]),
        )
        .unwrap();
        for u in [0., 0.25, 0.5, 0.75, 1.] {
            let [a, _, _] = c.point_enclosed_at(u, Approach::Above);
            assert!(a.lo <= x && x <= a.hi, "{u}: {a:?}");
            assert!(a.lo >= x.next_down() && a.hi <= x.next_up(), "{u}: {a:?}");
        }
    }

    /// An enclosure is the curve's size, not its distance from the origin: a quarter arc of
    /// radius 6 moved a few metres out is enclosed as tightly over a small box as at the
    /// origin (without the local origin it was about 400 times wider).
    #[test]
    fn enclosures_do_not_grow_with_the_distance_from_the_origin() {
        let arc = |o: [f64; 3]| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = [[6.0, 0.0, 0.0], [6.0, 6.0, 1.0], [0.0, 6.0, 2.0]]
                .map(|q| [q[0] + o[0], q[1] + o[1], q[2] + o[2]])
                .to_vec();
            NurbsCurve::new(
                knots,
                points,
                Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
            )
            .unwrap()
        };
        let width = |c: &NurbsCurve<3>, i: Ivl| {
            let (p, [d]) = c.jet_over::<Ivl, 1>(i, Approach::Above);
            let q = c.point_over(i, Approach::Above);
            let w = |v: [Ivl; 3]| v.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max);
            (w(p).max(w(q)), w(d))
        };
        let (near, far) = (arc([0.0; 3]), arc([1250.0, -2125.0, 600.0]));
        for (a, h) in [(0.5, 1e-4), (0.1, 1e-3), (0.0, 0.25), (0.7, 0.3)] {
            let i = Ivl::new(a, a + h);
            let (np, nd) = width(&near, i);
            let (fp, fd) = width(&far, i);
            assert!(
                fp <= 2.0 * np + 1e-9 && fd <= 2.0 * nd + 1e-9,
                "{i:?}: {np} {fp} {nd} {fd}"
            );
            // And still holds the curve.
            for k in 0..=8 {
                let u = a + h * f64::from(k) / 8.0;
                let want = far.point(u, Approach::Above).unwrap();
                let got = far.point_over(i, Approach::Above);
                assert!(
                    got.iter().zip(want).all(|(g, w)| g.lo <= w && w <= g.hi),
                    "{u}"
                );
            }
        }
    }

    #[test]
    fn undefined_parameters_and_orders() {
        let c = ours(&curves(5)[0]);
        for u in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(c.point_over(u, Approach::Above).iter().all(|x| x.is_nan()));
        }
        for i in [
            Ivl::new(0.0, f64::INFINITY),
            Ivl::new(f64::NAN, 0.5),
            Ivl::new(0.6, 0.4),
        ] {
            assert_eq!(c.point_over(i, Approach::Above), [Ivl::whole(); 3]);
            assert_eq!(
                c.jet_over::<Ivl, 1>(i, Approach::Above).1,
                [[Ivl::whole(); 3]]
            );
        }
        let (p, d) = c.jet_over::<f64, 32>(0.5, Approach::Above);
        assert!(p.iter().chain(d.iter().flatten()).all(|x| x.is_nan()));
        assert!(matches!(
            c.jet::<32>(0.5, Approach::Above),
            Err(NurbsError::DerivativeOrder { order: 32, .. })
        ));
    }

    /// The basis derivatives' factors `p! / (p - k)!` at every degree: they are the
    /// derivatives of `t^p` (a Bezier with its last control point at 1, the rest at 0) at
    /// `t = 1`, past `2^53` from degree 19 and past a `usize` from degree 21. An interval's are
    /// enclosed (as tight as the basis values' own rounding), an `f64`'s (the jet's and the
    /// derivatives') the nearest double.
    /// A ring carrying the parameter's derivative ([`Jet2`]) over an interval holding two or
    /// more whole spans is read piece by piece, not as the hull of the control points (a
    /// constant, its derivative zero): the value's slope encloses `C'` at every sampled
    /// point, and is not zero. PF1728.
    ///
    /// [`Jet2`]: scx_num::jet::Jet2
    #[test]
    fn a_jet_over_whole_spans_keeps_its_derivative() {
        use scx_num::jet::Jet2;
        let k = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
        )
        .unwrap();
        let pts = vec![
            [2.0, 0.0],
            [2.6, 0.4],
            [3.1, 1.1],
            [2.4, 1.9],
            [2.9, 2.6],
            [2.2, 3.4],
            [2.5, 4.0],
        ];
        let c = NurbsCurve::new(k, pts, None).unwrap();
        let (a, b) = (0.1, 0.9);
        let p = c.point_over(Jet2::variable(Ivl::new(a, b)), Approach::Above);
        let (q, [d]) = c.jet_over::<Jet2, 1>(Jet2::variable(Ivl::new(a, b)), Approach::Above);
        for i in 0..=64 {
            let t = (a + (b - a) * f64::from(i) / 64.0).min(b);
            let (x, [dx]) = c.jet::<1>(t, Approach::Above).unwrap();
            for k in 0..2 {
                assert!(p[k].f.lo <= x[k] && x[k] <= p[k].f.hi, "{t}: {:?}", p[k]);
                assert!(
                    p[k].d1.lo <= dx[k] && dx[k] <= p[k].d1.hi,
                    "{t}: {:?}",
                    p[k]
                );
                assert!(
                    q[k].d1.lo <= dx[k] && dx[k] <= q[k].d1.hi,
                    "{t}: {:?}",
                    q[k]
                );
                assert!(d[k].f.lo <= dx[k] && dx[k] <= d[k].f.hi, "{t}: {:?}", d[k]);
            }
        }
        for j in p.iter().chain(&q).chain(&d) {
            assert!(j.d1.hi - j.d1.lo > 1e-3, "{j:?}: a constant");
        }
    }

    /// PF2407: the derivatives over a piece much shorter than its span are centred on the
    /// piece's middle. A cubic with spans of `8e-7` about `1/2` and control points near `5`:
    /// over a piece one float wide just past the knot `1/2 - 1e-6`, the basis form's second
    /// derivative was 900 wide (its value 120); now within a unit, and every enclosure holds
    /// the `f64` jet at the piece's ends (from inside) and middle. A piece across a knot held
    /// twice (where `C''` jumps) keeps both sides' second derivatives.
    #[test]
    fn derivatives_over_a_short_piece_are_centred() {
        let (a, b) = (0.5 - 1e-6, 0.5 + 1e-6);
        let k = KnotVector::new(
            3,
            vec![
                0.,
                0.,
                0.,
                0.,
                0.25,
                a,
                0.5 - 2e-7,
                0.5,
                0.5 + 2e-7,
                b,
                0.75,
                1.,
                1.,
                1.,
                1.,
            ],
        )
        .unwrap();
        let pts = vec![
            [0., 0.],
            [0.1, 0.],
            [2.5, 0.],
            [10. * a, 0.],
            [10. * a, 3e-4],
            [5., 1e-3],
            [10. * b, 3e-4],
            [10. * b, 0.],
            [7.5, 0.],
            [9., 0.],
            [10., 0.],
        ];
        let c = NurbsCurve::new(k, pts, None).unwrap();
        let holds_jet = |c: &NurbsCurve<2>, lo: f64, hi: f64| {
            let (_, d) = c.jet_centred_over::<Ivl, 3>(Ivl::new(lo, hi), Approach::Above);
            // each end from inside the piece, the middle from both sides
            let at = [
                (lo, Approach::Above),
                (0.5 * lo + 0.5 * hi, Approach::Below),
                (0.5 * lo + 0.5 * hi, Approach::Above),
                (hi, Approach::Below),
            ];
            for (t, side) in at {
                {
                    let (_, e) = c.jet::<3>(t, side).unwrap();
                    for (x, y) in d.iter().zip(e).take(2) {
                        for (x, y) in x.iter().zip(y) {
                            assert!(x.lo <= y && y <= x.hi, "[{lo}, {hi}] at {t}: {x:?} {y}");
                        }
                    }
                }
            }
            d
        };
        for off in [1e-12, 1e-11, 1e-10, 1e-9] {
            let lo = a + off;
            let d = holds_jet(&c, lo, lo + 5.6e-17);
            assert!(d[1][0].hi - d[1][0].lo < 1.0, "{off}: {:?}", d[1][0]);
            // `jet_over` keeps the basis form's
            let (_, plain) = c.jet_over::<Ivl, 3>(Ivl::new(lo, lo + 5.6e-17), Approach::Above);
            assert!(
                plain[1][0].hi - plain[1][0].lo > 1.0,
                "{off}: {:?}",
                plain[1][0]
            );
        }
        for w in [1e-12, 1e-9, 1e-7] {
            let _ = holds_jet(&c, a + 2e-7, a + 2e-7 + w);
        }
        // a knot held twice: `C'` continuous, `C''` jumps
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 0.5, 1., 1., 1., 1.]).unwrap();
        let pts = vec![[0., 0.], [1., 2.], [2., 0.], [3., 1.], [5., 5.], [6., 0.]];
        let c = NurbsCurve::new(k, pts, None).unwrap();
        let (_, l) = c.jet::<3>(0.5, Approach::Below).unwrap();
        let (_, r) = c.jet::<3>(0.5, Approach::Above).unwrap();
        assert!((l[1][1] - r[1][1]).abs() > 1.0);
        let _ = holds_jet(&c, 0.5 - 1e-9, 0.5 + 1e-9);
        let _ = holds_jet(&c, 0.5 - 1e-12, 0.5 + 1e-12);
    }

    #[test]
    fn falling_factorials_are_enclosed_to_max_degree() {
        for p in [3, 18, 19, 20, 21, 25, crate::MAX_DEGREE] {
            let mut points = vec![[0.0]; p + 1];
            points[p] = [1.0];
            let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            let c = NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap();
            let (v, d) = c.jet_over::<Ivl, 31>(Ivl::from(1.0), Approach::Below);
            let (_, e) = c.jet::<31>(1.0, Approach::Below).unwrap();
            let f = c.derivs::<32>(1.0, Approach::Below).unwrap();
            assert!(holds(v[0], &Rat::one()));
            let mut want = Rat::one();
            for k in 1..=31 {
                want = if k <= p {
                    want * Rat::from(i64::try_from(p + 1 - k).unwrap())
                } else {
                    Rat::zero()
                };
                let i = d[k - 1][0];
                assert!(holds(i, &want), "degree {p} order {k}: {i:?}");
                let near = want.to_f64().abs().max(1.0);
                assert!(i.hi - i.lo <= 1e-12 * near, "degree {p} order {k}: {i:?}");
                assert_eq!(e[k - 1][0].to_bits(), want.to_f64().to_bits(), "{p} {k}");
                assert_eq!(f[k][0].to_bits(), want.to_f64().to_bits(), "{p} {k}");
            }
        }
    }

    /// SD242: a polynomial piece's jet over a scalar moves each control point once for every
    /// order (`jet_span`); its sums are the ones taken one order at a time, each point moved
    /// again per order, bit for bit: over intervals narrow and wide (moved about the piece's
    /// first point) and at points (the point unmoved, the derivatives about
    /// [`super::derivative_origin`]), up to the third derivative.
    #[test]
    fn a_pieces_jet_moves_each_point_once_with_the_same_bits() {
        use super::{FULL, blend_about, derivative_origin, derivs_over, moved, origin};
        fn per_order(c: &NurbsCurve<3>, u: Ivl, span: usize) -> Option<[[Ivl; 3]; 4]> {
            let p = c.degree();
            let zero = Ivl::from(0.0);
            let mut n0 = [zero; FULL];
            let mut nd = [[zero; FULL]; 3];
            derivs_over(c.knot_vector().window(span)?, u, &mut n0, &mut nd)?;
            let points = c.points().get(span - p..=span)?;
            let o = origin(u, points);
            let mut c0 = [zero; 3];
            for (&b, q) in n0.iter().zip(points) {
                c0 = blend_about(c0, b, q, 1.0, o);
            }
            let od = o.or_else(|| derivative_origin(points));
            let mut d = [[zero; 3]; 3];
            for (ck, row) in d.iter_mut().zip(&nd) {
                for (&b, q) in row.iter().zip(points) {
                    *ck = blend_about(*ck, b, q, 1.0, od);
                }
            }
            Some([moved(c0, o), d[0], d[1], d[2]])
        }
        let ib = |v: [Ivl; 3]| v.map(|x| (x.lo.to_bits(), x.hi.to_bits()));
        let mut rng = Rng::new(17);
        let mut seen = 0;
        for data in curves(7).into_iter().filter(|d| d.weights.is_none()) {
            let c = ours(&data);
            for (i, _) in intervals(&mut rng, &data) {
                let (lo, hi) = c.knot_vector().ends();
                if !(i.lo >= lo && i.hi <= hi) {
                    continue;
                }
                let span = c.knot_vector().span_of(i.lo, Approach::Above);
                let (Some(want), Some((point, d))) =
                    (per_order(&c, i, span), c.jet_span::<Ivl, FULL, 3>(i, span))
                else {
                    continue;
                };
                assert_eq!(ib(point), ib(want[0]), "{c} point over {i:?}");
                for (k, (got, w)) in d.iter().zip(&want[1..]).enumerate() {
                    assert_eq!(ib(*got), ib(*w), "{c} order {} over {i:?}", k + 1);
                }
                seen += 1;
            }
        }
        assert!(seen > 20, "{seen} pieces compared");
    }
}
