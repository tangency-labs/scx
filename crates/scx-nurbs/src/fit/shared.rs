// Written for solidcorex. Apache-2.0.
//! A family of curves on one knot vector refitted together on a coarser one (the pin's
//! `nurbs::crv_fit::shared`, `fit_shared_knots`, solidcore-native): the clamped splines of the
//! family's degree on one knot vector whose knots are among the family's, each through its
//! source's two end points (and, when asked, leaving and reaching them with the source's end
//! derivatives), with a certified bound of how far each is from its source.
//!
//! | solidcore at the pin (`nurbs::crv_fit::shared`) | here |
//! |---|---|
//! | `fit_shared_knots`, `SharedFit`, `HeldKnot` | [`fit_shared_knots`], [`SharedFit`], [`HeldKnot`] |
//! | `Kind` (plane, space, rational: a family may mix them) | one dimension `D` (2 or 3) per family, each curve rational or not; a family of plane and space curves is two calls |
//! | `free_normal_matrix` (the normal equations `NᵀN`, LU-decomposed once for every curve) | [`least_squares`](super::least_squares) per curve, on the banded rotation solver: no normal equations, the rows rotated again per curve |
//! | the end derivatives held by `toward` (the source's second control point moved by the ratio of the end spans) | [`End::Tangent`] with the source's end derivative: the same control point |
//! | `certified_distance_by_span`, `certified_rational_distance_by_span` | [`distance_by_span`] (any dimension, rational or not) |
//! | `InvalidInput` texts | [`FitError::NoCurves`], [`FitError::Budgets`], [`FitError::Degree`], [`FitError::Members`], [`FitError::Dimension`], [`FitError::Unclamped`], [`FitError::Multiplicity`], [`FitError::HeldKnot`] |
//! | refusals of a number not finite or a weight not positive | none: a built [`NurbsCurve`] has neither |
//! | a 2D rational curve refused | fitted as any rational curve |
//!
//! At the pin (ba1011fe0d) the planar offset's refit calls it (`nurbs::planar_offset`,
//! #27558); here `scx_curve`'s `offset::hermite` does.
//!
//! **What for.** A construction that writes several curves on one dense knot vector (the rows
//! of a surface's net, its edges and their curves on other surfaces, all cubic Hermite pieces
//! with knots held three times) keeps them on one parameter by giving them one knot vector.
//! Fitted here, they keep one knot vector, and curves given as the same curve are fitted to
//! the same curve, since the fit is linear in the points.
//!
//! **The fit.** The knots are a subset of the source's distinct inner knots, each held at most
//! as many times as the source holds it, starting from the knots the caller holds
//! ([`HeldKnot`]). Each round fits every curve by least squares on the same samples
//! (`2 (p + 1)` parameters at even steps strictly inside each of the source's spans), the end
//! points (and the end derivatives) held. A rational curve is fitted in its homogeneous
//! coordinates, which is linear, and its weights come from the fit.
//!
//! **The certificate.** Each curve is certified span by span against its source
//! ([`distance_by_span`]): every rounding is counted.
//!
//! **The search.** While a span of the fit has a curve past its budget there, the source knot
//! nearest that span's middle is added (one per span a round); a run of spans past their
//! budgets with no source knot left inside raises the multiplicity of its least smooth knots
//! by one instead, where the sources' highest derivative (of order at most 2) jumps most for
//! their budgets (the roughest, and those at least half as rough): up to `p - 1`, and up to the
//! source's own (at most `p`) only in a round where nothing else is left to add. Each round
//! adds at least one knot, so the search ends within the source's knot count: an adaptive
//! refinement by the certified bound, not a retry. It stops on a fit within every budget, or
//! when no span past its budget can take a knot. A fit with as many control points as the
//! source, or more, is not made: the sources come back as they are, bound 0, as they do when
//! the samples do not fix a fit ([`FitError::Singular`], the pin's pivot at rounding).
//!
//! Numerics: the samples and the solve are plain floating point (a least-squares solve is
//! not a certificate); the bounds are the certificate's.

use super::{End, FitError, least_squares};
use crate::deviation::{DeviationError, SpanDistance, distance_by_span};
use crate::{Approach, KnotVector, MAX_DEGREE, NurbsCurve};

/// An inner knot of the source that the fit keeps, at least `multiplicity` times
/// ([`fit_shared_knots`]): a place where the curves are only as smooth as that.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HeldKnot {
    /// The knot: one of the source's distinct inner knots, exactly.
    pub at: f64,
    /// How many times the fit holds it at least: 1 to the source's multiplicity there.
    pub multiplicity: usize,
}

/// A family refitted on one knot vector ([`fit_shared_knots`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct SharedFit<const D: usize> {
    /// The fits' knot vector, clamped on the source's domain, its inner knots among the
    /// source's.
    pub knots: KnotVector,
    /// One fit per source curve, in order, all on `knots` (the sources themselves when a fit
    /// is not made).
    pub curves: Vec<NurbsCurve<D>>,
    /// For each curve, a certified bound of how far it is from its source at every parameter
    /// (0 for a source returned as it is). The caller compares it with its budget: the search
    /// stops past a budget when no span can take another knot.
    pub bounds: Vec<f64>,
    /// How many fits were made.
    pub fits: usize,
}

impl<const D: usize> SharedFit<D> {
    /// Whether every curve is within its budget.
    #[must_use]
    pub fn within(&self, budgets: &[f64]) -> bool {
        self.bounds.len() == budgets.len() && self.bounds.iter().zip(budgets).all(|(b, e)| *b <= *e)
    }
}

/// Homogeneous coordinates: the first `D` the (weighted) point, the last the weight (0 for a
/// curve that is not rational, which is not fitted).
type Hom = [f64; 4];
const W: usize = 3;

/// `members` (one knot vector, one degree) refitted on one coarser knot vector, each within
/// its budget of `budgets` where the search reaches it (module docs). `held` names the
/// source's inner knots the fit keeps, and how many times at least; `end_derivatives` holds
/// each curve's derivatives at both ends as well as its end points.
///
/// The sources are clamped, of one degree (1 to [`MAX_DEGREE`]), on the same knot vector to
/// the bit, in the plane or in space, each rational or not.
///
/// # Errors
///
/// [`FitError::NoCurves`], [`FitError::Budgets`], [`FitError::Degree`],
/// [`FitError::Members`], [`FitError::Dimension`], [`FitError::Unclamped`] (or a domain of no
/// length), [`FitError::Multiplicity`] and [`FitError::HeldKnot`] for the input (module docs);
/// those of the curve steps, the solve ([`FitError::Overflow`]) and the certificates.
pub fn fit_shared_knots<const D: usize>(
    members: &[NurbsCurve<D>],
    budgets: &[f64],
    held: &[HeldKnot],
    end_derivatives: bool,
) -> Result<SharedFit<D>, FitError> {
    fit_shared_knots_spaced(members, budgets, held, end_derivatives, 0.0)
}

/// [`fit_shared_knots`] with no source knot added closer than `min_span` (in parameter) to a
/// knot the fit already has or to an end of the domain (the pin's `fit_shared_knots_spaced`,
/// #28389): a compact refit of a trace whose steps shrink next to its ends keeps no span
/// under the floor but where the held knots put one. `0` adds any.
///
/// # Errors
///
/// As [`fit_shared_knots`], and [`FitError::Budgets`] for a `min_span` not finite or
/// negative.
pub fn fit_shared_knots_spaced<const D: usize>(
    members: &[NurbsCurve<D>],
    budgets: &[f64],
    held: &[HeldKnot],
    end_derivatives: bool,
    min_span: f64,
) -> Result<SharedFit<D>, FitError> {
    if !(min_span.is_finite() && min_span >= 0.0) {
        return Err(FitError::Budgets);
    }
    let first = members.first().ok_or(FitError::NoCurves)?;
    if budgets.len() != members.len() || !budgets.iter().all(|e| e.is_finite() && *e > 0.0) {
        return Err(FitError::Budgets);
    }
    if !(2..=3).contains(&D) {
        return Err(FitError::Dimension { dimension: D });
    }
    let p = first.degree();
    if !(1..=MAX_DEGREE).contains(&p) {
        return Err(FitError::Degree { degree: p });
    }
    let source_kv = first.knot_vector();
    let knots = first.knots();
    if let Some(index) = members
        .iter()
        .position(|c| c.degree() != p || c.knots() != knots)
    {
        return Err(FitError::Members { index });
    }
    let (lo, hi) = source_kv.ends();
    if !source_kv.is_clamped() || lo >= hi {
        return Err(FitError::Unclamped);
    }
    // the source's distinct inner knots and how many times it holds each
    let mut inner: Vec<(f64, usize)> = Vec::new();
    for &u in knots.iter().filter(|u| **u > lo && **u < hi) {
        match inner.last_mut() {
            Some((v, m)) if *v == u => *m += 1,
            _ => inner.push((u, 1)),
        }
    }
    let ends = knots.iter().filter(|u| **u == lo || **u == hi).count();
    if ends != 2 * (p + 1) || inner.iter().any(|(_, m)| *m > p) {
        return Err(FitError::Multiplicity);
    }
    let mut mult = vec![0_usize; inner.len()];
    for h in held {
        let at = inner.iter().position(|(u, _)| *u == h.at);
        match at.and_then(|i| inner.get(i).map(|x| (i, x.1))) {
            Some((i, most)) if (1..=most).contains(&h.multiplicity) => {
                if let Some(m) = mult.get_mut(i) {
                    *m = (*m).max(h.multiplicity);
                }
            }
            _ => {
                return Err(FitError::HeldKnot {
                    at: h.at,
                    multiplicity: h.multiplicity,
                });
            }
        }
    }
    let source = Source::new(members, source_kv)?;
    let rough = roughness(members, &inner, budgets, p)?;
    let fixed = 1 + usize::from(end_derivatives);
    let mut fits = 0_usize;
    loop {
        // enough control points for the ends held: two of them at each end with the derivatives
        while p + 1 + mult.iter().sum::<usize>() < 2 * fixed {
            if !add_middle(&inner, &mut mult, (lo, hi), (lo, hi), min_span) {
                return Ok(as_is(members, source_kv, fits));
            }
        }
        let fit_kv = fit_knot_vector(&inner, &mult, lo, hi, p)?;
        if fit_kv.knots().len() >= knots.len() {
            return Ok(as_is(members, source_kv, fits));
        }
        // a fit the samples do not fix (a pivot at rounding: source spans too short for their
        // samples to stay apart) is not made
        let Some(solved) = source.fit(&fit_kv, end_derivatives)? else {
            return Ok(as_is(members, source_kv, fits));
        };
        fits += 1;
        // the fit's breaks, and for each the spans of a curve past its budget
        let breaks = breaks_of(fit_kv.knots());
        let mut over = vec![false; breaks.len().saturating_sub(1)];
        let mut bounds = Vec::new();
        let mut curves = Vec::new();
        for ((src, pts), &budget) in members.iter().zip(&solved).zip(budgets) {
            let Some((fit, spans)) = certify(src, &fit_kv, pts)? else {
                // a rational fit with a weight not positive (every span it reaches is past),
                // or one so near zero that the bound overflows (every span is)
                if !mark_bad_weights(pts, &fit_kv, &breaks, &mut over) {
                    over.fill(true);
                }
                bounds.push(f64::INFINITY);
                continue;
            };
            let mut worst = 0.0_f64;
            for s in &spans {
                worst = worst.max(s.bound);
                if s.bound.is_nan() || s.bound > budget {
                    let j = breaks.partition_point(|&b| b <= s.from).saturating_sub(1);
                    if let Some(o) = over.get_mut(j) {
                        *o = true;
                    }
                }
            }
            bounds.push(worst);
            curves.push(fit);
        }
        if !over.contains(&true) {
            return Ok(SharedFit {
                knots: fit_kv,
                curves,
                bounds,
                fits,
            });
        }
        let mut grew = false;
        // each run of spans past their budgets with no source knot left inside raises the
        // multiplicity of its least smooth knots by one (`rough`: the roughest, and those at
        // least half as rough), first only up to `p - 1` and to the source's (at most `p`)
        // only when nothing else is left to add
        let mut runs: Vec<(f64, f64)> = Vec::new();
        for (j, _) in over.iter().enumerate().filter(|(_, o)| **o) {
            let (Some(&a), Some(&b)) = (breaks.get(j), breaks.get(j + 1)) else {
                continue;
            };
            if add_middle(&inner, &mut mult, (a, b), (lo, hi), min_span) {
                grew = true;
                continue;
            }
            match runs.last_mut() {
                Some((_, end)) if *end == a => *end = b,
                _ => runs.push((a, b)),
            }
        }
        for top in [p.saturating_sub(1).max(1), p] {
            let mut raised = false;
            for &(a, b) in &runs {
                let room: Vec<(usize, f64)> = inner
                    .iter()
                    .zip(mult.iter().zip(&rough))
                    .enumerate()
                    .filter(|(_, ((u, most), (m, _)))| *u >= a && *u <= b && **m < (*most).min(top))
                    .map(|(i, (_, (_, r)))| (i, *r))
                    .collect();
                let worst = room.iter().fold(f64::NEG_INFINITY, |w, (_, r)| w.max(*r));
                for (i, r) in room {
                    if r >= 0.5 * worst
                        && let Some(m) = mult.get_mut(i)
                    {
                        *m += 1;
                        raised = true;
                    }
                }
            }
            if raised || grew {
                grew |= raised;
                break;
            }
        }
        if !grew {
            // a fit with a weight not positive is no curve to hand back
            if curves.len() != members.len() {
                return Ok(as_is(members, source_kv, fits));
            }
            return Ok(SharedFit {
                knots: fit_kv,
                curves,
                bounds,
                fits,
            });
        }
    }
}

/// For each distinct inner knot of the sources, how far from smooth they are there: the
/// largest, over the curves, of the jump in their highest derivative of order at most 2 across
/// the knot, over the curve's budget.
fn roughness<const D: usize>(
    members: &[NurbsCurve<D>],
    inner: &[(f64, usize)],
    budgets: &[f64],
    p: usize,
) -> Result<Vec<f64>, FitError> {
    let der = p.min(2);
    let mut rough = vec![0.0_f64; inner.len()];
    for (c, budget) in members.iter().zip(budgets) {
        for ((u, _), r) in inner.iter().zip(rough.iter_mut()) {
            let left = c.derivs::<3>(*u, Approach::Below)?;
            let right = c.derivs::<3>(*u, Approach::Above)?;
            if let (Some(l), Some(q)) = (left.get(der), right.get(der)) {
                let jump = l
                    .iter()
                    .zip(q)
                    .fold(0.0, |acc, (a, b)| acc + (b - a) * (b - a))
                    .sqrt()
                    / budget;
                if jump.is_finite() {
                    *r = r.max(jump);
                }
            }
        }
    }
    Ok(rough)
}

/// The sources as they are, bound 0: a fit would not have fewer control points, or the
/// samples do not fix one.
fn as_is<const D: usize>(members: &[NurbsCurve<D>], kv: &KnotVector, fits: usize) -> SharedFit<D> {
    SharedFit {
        knots: kv.clone(),
        curves: members.to_vec(),
        bounds: vec![0.0; members.len()],
        fits,
    }
}

/// Adds the source knot nearest the middle of `(a, b)` not yet in the fit (`mult` 0), once;
/// whether one was. A knot closer than `min_span` to a knot of the fit or to an end of the
/// domain `(lo, hi)` is not added.
fn add_middle(
    inner: &[(f64, usize)],
    mult: &mut [usize],
    (a, b): (f64, f64),
    (lo, hi): (f64, f64),
    min_span: f64,
) -> bool {
    let mid = 0.5 * a + 0.5 * b;
    // whether `u` keeps `min_span` from the fit's knots and the domain's ends
    let spaced = |u: f64| {
        u - lo >= min_span
            && hi - u >= min_span
            && inner
                .iter()
                .zip(mult.iter())
                .all(|((v, _), m)| *m == 0 || (u - *v).abs() >= min_span)
    };
    let mut best: Option<(usize, f64)> = None;
    for (i, ((u, _), m)) in inner.iter().zip(mult.iter()).enumerate() {
        if *u > a && *u < b && *m == 0 && (min_span == 0.0 || spaced(*u)) {
            let d = (*u - mid).abs();
            if best.is_none_or(|(_, e)| d < e) {
                best = Some((i, d));
            }
        }
    }
    match best.and_then(|(i, _)| mult.get_mut(i)) {
        Some(m) => {
            *m = 1;
            true
        }
        None => false,
    }
}

/// The clamped knot vector of degree `p` on `[lo, hi]` holding each inner knot `mult` times.
fn fit_knot_vector(
    inner: &[(f64, usize)],
    mult: &[usize],
    lo: f64,
    hi: f64,
    p: usize,
) -> Result<KnotVector, FitError> {
    let mut k = vec![lo; p + 1];
    for ((u, _), m) in inner.iter().zip(mult) {
        k.extend(std::iter::repeat_n(*u, *m));
    }
    k.extend(std::iter::repeat_n(hi, p + 1));
    Ok(KnotVector::new(p, k)?)
}

/// A knot vector's distinct values, in order.
fn breaks_of(knots: &[f64]) -> Vec<f64> {
    let mut b: Vec<f64> = Vec::new();
    for &u in knots {
        if b.last() != Some(&u) {
            b.push(u);
        }
    }
    b
}

/// The spans of the fit `pts` on `kv` over which a weight that is not positive (or not
/// finite) is not zero, marked past their budget; whether there was such a weight.
fn mark_bad_weights(pts: &[Hom], kv: &KnotVector, breaks: &[f64], over: &mut [bool]) -> bool {
    let mut any = false;
    let p = kv.degree();
    let knots = kv.knots();
    for (i, q) in pts.iter().enumerate() {
        if q[W].is_finite() && q[W] > 0.0 {
            continue;
        }
        any = true;
        // control point i is not zero over knots[i] to knots[i + p + 1]
        let (Some(&a), Some(&b)) = (knots.get(i), knots.get(i + p + 1)) else {
            continue;
        };
        for (j, o) in over.iter_mut().enumerate() {
            if let (Some(&s), Some(&e)) = (breaks.get(j), breaks.get(j + 1))
                && s < b
                && e > a
            {
                *o = true;
            }
        }
    }
    any
}

/// The fit of `src` with the solved homogeneous points `pts` on `kv`, and its spans certified
/// against `src`; `None` for a rational fit with a weight that is not positive, or so near
/// zero that its points or its bound overflow.
fn certify<const D: usize>(
    src: &NurbsCurve<D>,
    kv: &KnotVector,
    pts: &[Hom],
) -> Result<Option<(NurbsCurve<D>, Vec<SpanDistance>)>, FitError> {
    let fit = if src.is_rational() {
        if !pts.iter().all(|q| q[W].is_finite() && q[W] > 0.0) {
            return Ok(None);
        }
        let weighted = pts.iter().map(first::<D>).collect();
        let weights = pts.iter().map(|q| q[W]).collect();
        // a weight so near zero that a point leaves the floating range
        let Ok(fit) = NurbsCurve::from_homogeneous(kv.clone(), weighted, weights) else {
            return Ok(None);
        };
        fit
    } else {
        let points = pts.iter().map(first::<D>).collect();
        NurbsCurve::new(kv.clone(), points, None)?
    };
    match distance_by_span(src, &fit) {
        Ok(spans) => Ok(Some((fit, spans))),
        // a weight so near zero that the bound leaves the floating range
        Err(DeviationError::BoundOverflows) if src.is_rational() => Ok(None),
        Err(e) => Err(e.into()),
    }
}

/// The sources sampled once: the sample parameters with the domain's ends, and each curve's
/// homogeneous points there, with its end derivatives.
struct Source {
    /// The domain's start, the samples, the domain's end.
    params: Vec<f64>,
    /// `values[c][s]`: curve c's homogeneous coordinates at `params[s]`.
    values: Vec<Vec<Hom>>,
    /// Each curve's homogeneous first derivative at its start and its end.
    ends: Vec<[Hom; 2]>,
}

impl Source {
    fn new<const D: usize>(members: &[NurbsCurve<D>], kv: &KnotVector) -> Result<Self, FitError> {
        let p = kv.degree();
        let knots = kv.knots();
        let (lo, hi) = kv.ends();
        let mut params = vec![lo];
        let steps = 2 * (p + 1);
        for w in knots.windows(2) {
            let [a, b] = *w else { continue };
            if a >= b {
                continue;
            }
            for i in 1..=steps {
                let s = i as f64 / (steps + 1) as f64;
                let t = a * (1.0 - s) + b * s;
                if t > a && t < b {
                    params.push(t);
                }
            }
        }
        params.push(hi);
        let mut values = Vec::with_capacity(members.len());
        let mut ends = Vec::with_capacity(members.len());
        for c in members {
            let hom = homogeneous(c);
            let lifted = NurbsCurve::<4>::new(kv.clone(), hom.clone(), None)?;
            let at = params
                .iter()
                .map(|&t| lifted.point(t, Approach::Below))
                .collect::<Result<Vec<Hom>, _>>()?;
            values.push(at);
            let n = hom.len();
            let d = |i: usize, j: usize, span: f64| -> Result<Hom, FitError> {
                let (Some(a), Some(b)) = (hom.get(i), hom.get(j)) else {
                    return Err(FitError::Defect {
                        why: "a clamped curve has two control points at each end",
                    });
                };
                Ok(core::array::from_fn(|k| match (a.get(k), b.get(k)) {
                    (Some(x), Some(y)) => p as f64 * (y - x) / span,
                    _ => 0.0,
                }))
            };
            let span = |i: usize, j: usize| match (knots.get(i), knots.get(j)) {
                (Some(a), Some(b)) => Ok(b - a),
                _ => Err(FitError::Defect {
                    why: "a clamped knot vector has its end spans",
                }),
            };
            // C'(lo) = p (Q1 - Q0) / (u[p + 1] - u[1]); C'(hi) = p (Qn - Qn-1) / (u[n + p] - u[n])
            let last = n - 1;
            ends.push([
                d(0, 1, span(1, p + 1)?)?,
                d(last - 1, last, span(last, last + p)?)?,
            ]);
        }
        Ok(Self {
            params,
            values,
            ends,
        })
    }

    /// Every curve's homogeneous control points fitted by least squares on `kv`, the ends
    /// (and the end derivatives) held; `None` when the samples do not fix the fit.
    fn fit(
        &self,
        kv: &KnotVector,
        end_derivatives: bool,
    ) -> Result<Option<Vec<Vec<Hom>>>, FitError> {
        let mut out = Vec::with_capacity(self.values.len());
        for (data, [d0, d1]) in self.values.iter().zip(&self.ends) {
            let (start, end) = if end_derivatives {
                (End::Tangent { d1: *d0 }, End::Tangent { d1: *d1 })
            } else {
                (End::Point, End::Point)
            };
            match least_squares(kv, data, &self.params, &start, &end) {
                Ok(spline) => out.push(spline.points().to_vec()),
                Err(FitError::Singular { .. }) => return Ok(None),
                Err(e) => return Err(e),
            }
        }
        Ok(Some(out))
    }
}

/// The first `D` coordinates of `q` (`D` is at most 3).
fn first<const D: usize>(q: &Hom) -> [f64; D] {
    core::array::from_fn(|i| q.get(i).copied().unwrap_or(0.0))
}

/// `c`'s control points in homogeneous coordinates ([`Hom`]).
fn homogeneous<const D: usize>(c: &NurbsCurve<D>) -> Vec<Hom> {
    match (c.weighted_points(), c.weights()) {
        (Some(pw), Some(w)) => pw
            .iter()
            .zip(w)
            .map(|(q, &w)| {
                let mut h = [0.0; 4];
                for (x, y) in h.iter_mut().zip(q) {
                    *x = *y;
                }
                h[W] = w;
                h
            })
            .collect(),
        _ => c
            .points()
            .iter()
            .map(|q| {
                let mut h = [0.0; 4];
                for (x, y) in h.iter_mut().zip(q) {
                    *x = *y;
                }
                h
            })
            .collect(),
    }
}
