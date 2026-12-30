// Written for solidcorex. Apache-2.0.
//! A NURBS curve's enclosure over a parameter range by its control hull (BR12).
//!
//! On each knot span the curve is a rational Bezier piece. Its control points over `[a, b]`
//! inside the span are the blossom values `f(a, ..., a, b, ..., b)` of the homogeneous
//! points (`j` copies of `b` for the `j`-th), each by de Boor's recurrence with the span's
//! knots. With every weight positive the piece lies in the convex hull of those points
//! divided by their weights, so the box of the quotients holds the curve over `[a, b]`.
//! The recurrence runs in [`Ivl`], so the box holds the exact hull, not a rounded one.
//!
//! The derivative over `[a, b]` comes the same way. A polynomial piece's derivative is the
//! Bezier piece of `p (Q[j+1] - Q[j]) / (b - a)`, which is the blossom `p f(δ, a.., b..)`
//! with the unit direction `δ` as one argument: taken that way, by the recurrence's knot
//! intervals rather than over `b - a`, a range of a few ulps keeps a tight box (`OF4n`: a
//! difference over `b - a = 9e-16` gave a box of ±1447 for a derivative of size 5). A
//! rational piece's is `(A' - w' C) / w`, each factor enclosed by its own hull (`A` the
//! homogeneous point, `w` the weight).
//!
//! The pieces shrink to the curve quadratically as the range does, where the interval
//! evaluator ([`NurbsCurve::point_over`]) shrinks linearly from a width set by the basis
//! functions' dependency; and an interval evaluation of a rational piece whose weights
//! interpolate through small values can reach weight 0 and be infinite over the range,
//! where the hull of positive weights cannot. A weight at or below zero has no hull: then
//! `None`, and the caller keeps the interval evaluator's enclosure.

use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_nurbs::{Approach, MAX_DEGREE, NurbsCurve, numerator_off};

/// How much narrower than its span a range is before its derivative comes from the
/// direction's blossoms ([`hodograph`]) rather than the differences of its points.
const NARROW: f64 = 1024.0;

/// A homogeneous point: the weighted coordinates and the weight.
#[derive(Clone, Copy)]
pub(crate) struct Homog<const D: usize> {
    pub(crate) p: [Ivl; D],
    pub(crate) w: Ivl,
}

impl<const D: usize> Homog<D> {
    pub(crate) const ZERO: Self = Self {
        p: [Ivl::new(0.0, 0.0); D],
        w: Ivl::new(0.0, 0.0),
    };

    /// `(1 - alpha) self + alpha next`, with `beta = 1 - alpha` enclosed apart.
    pub(crate) fn lerp(self, next: Self, alpha: Ivl, beta: Ivl) -> Self {
        let mut p = self.p;
        for (x, y) in p.iter_mut().zip(next.p) {
            *x = *x * beta + y * alpha;
        }
        Self {
            p,
            w: self.w * beta + next.w * alpha,
        }
    }
}

/// The hull boxes of a range: the points and, apart, their derivatives.
#[derive(Clone, Copy)]
pub(crate) struct Hull<const D: usize> {
    /// The box of the points.
    pub(crate) point: [Ivl; D],
    /// The box of the first derivatives.
    pub(crate) d: [Ivl; D],
}

impl<const D: usize> Hull<D> {
    fn join(self, other: Self) -> Self {
        let mut out = self;
        for (x, y) in out.point.iter_mut().zip(other.point) {
            *x = x.hull(y);
        }
        for (x, y) in out.d.iter_mut().zip(other.d) {
            *x = x.hull(y);
        }
        out
    }
}

/// The hull boxes of `curve` over `[a, b]`: every span the range meets, each over its part
/// of the range (the end spans continuing past the domain, as the curve does). `None` when
/// the range is not finite or empty (`a < b` is needed for the derivative), a weight of a
/// piece is not positive, or a box is not finite.
pub(crate) fn hull<const D: usize>(curve: &NurbsCurve<D>, a: f64, b: f64) -> Option<Hull<D>> {
    hull_with(curve, a, b, true)
}

/// [`hull`]'s box of the points alone, the same bits: a span cut by the range takes its
/// Bezier points' quotients and no derivative's (about half of the work on a range narrower
/// than a 1024th of its span, where the derivative takes the direction's blossoms). `None`
/// as [`hull`], but for a range where the points' box is finite and the derivative's is
/// not, which needs a control point's difference from its neighbour over the knot spacing
/// to overflow (coordinates near `1e290` over unit knots).
pub(crate) fn hull_point<const D: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
) -> Option<[Ivl; D]> {
    hull_with(curve, a, b, false).map(|h| h.point)
}

/// [`hull`], with `derivative`, else [`hull_point`]'s (a cut span's derivative box then 0).
fn hull_with<const D: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
    derivative: bool,
) -> Option<Hull<D>> {
    if !(a.is_finite() && b.is_finite() && a < b) {
        return None;
    }
    let kv = curve.knot_vector();
    let knots = curve.knots();
    let first = kv.span(a, Approach::Above).ok()?;
    let last = kv.span(b, Approach::Below).ok()?;
    let mut all: Option<Hull<D>> = None;
    let mut add = |h: Hull<D>| all = Some(all.map_or(h, |acc: Hull<D>| acc.join(h)));
    // A polynomial curve's spans wholly inside the range, two or more in a row, take their
    // B-spline control points' hull (each span lies in its own `p + 1`) and their
    // hodograph's: one read of each point, where a span's Bezier points cost a blossom
    // each. A traced curve has tens of thousands of spans.
    let polynomial = !curve.is_rational();
    let mut run: Option<(usize, usize)> = None;
    let mut s = first;
    while s <= last.max(first) {
        let (lo, hi) = (*knots.get(s)?, *knots.get(s + 1)?);
        if lo >= hi {
            s += 1;
            continue;
        }
        let (x, y) = (
            if s == first { a } else { a.max(lo) },
            if s == last { b } else { b.min(hi) },
        );
        if x >= y {
            s += 1;
            continue;
        }
        if polynomial && x == lo && y == hi {
            // Every later span before `last` starts past `a` and ends at or below
            // `U[last] < b`, so it is whole too, and `last` is whole where it ends at `b`:
            // the run reaches the last non-empty span of those, found by bisection.
            let e = if *knots.get(last + 1)? == b {
                last
            } else {
                last.saturating_sub(1).max(s)
            };
            let end = *knots.get(e + 1)?;
            let s1 = s + knots.get(s..=e + 1)?.partition_point(|&k| k < end).max(1) - 1;
            run = Some(run.map_or((s, s1), |(s0, _)| (s0, s1)));
            s = e + 1;
            continue;
        }
        if let Some((s0, s1)) = run.take() {
            add(spans(curve, s0, s1)?);
        }
        add(piece(curve, s, x, y, derivative)?);
        s += 1;
    }
    if let Some((s0, s1)) = run {
        add(spans(curve, s0, s1)?);
    }
    let h = all?;
    h.point
        .iter()
        .chain(&h.d)
        .all(|x| x.is_finite())
        .then_some(h)
}

/// The homogeneous Bezier points of span `s`'s piece over `[a, b]`, `a < b` inside the
/// span, each enclosed (the blossoms `f(a^(p-j), b^j)` by de Boor's recurrence in [`Ivl`]);
/// less `w about` where that is given. They are of the curve as it is stored, its numerators
/// the ones [`NurbsCurve::point`] reads.
pub(crate) fn controls<const D: usize>(
    curve: &NurbsCurve<D>,
    s: usize,
    a: f64,
    b: f64,
    about: Option<[f64; D]>,
) -> Option<Vec<Homog<D>>> {
    // A nonempty span between two knots of multiplicity at least p
    // is already Bezier. All p left knots in the recurrence are a
    // and all p right knots are b. Its j-th blossom therefore just
    // selects pole s-p+j. Read the stored numerators with the usual
    // exact scaling and origin shift, without widening through p
    // levels of multiplication by enclosed zeros and ones.
    let p = curve.degree();
    let first = s.checked_sub(p)?;
    let knots = curve.knots();
    if p > 0
        && p <= MAX_DEGREE
        && a < b
        && *knots.get(first + 1)? == a
        && *knots.get(s)? == a
        && *knots.get(s + 1)? == b
        && *knots.get(s + p)? == b
    {
        let control = span_poles(curve, s, about)?;
        return (first..=s).map(control).collect();
    }
    blossoms(curve, s, a, b, about, false)
}

/// The point of `curve` at `t` less `about`, enclosed to the size of that difference and not of
/// the coordinates ([`less`]): the blossom `f(t, ..., t)` of the homogeneous points less
/// `w about`, over its weight. [`NurbsCurve::point_less`] takes `w about` in intervals, whose
/// rounding is of the coordinates' size. `None` as [`controls`], and for a `t` with no span.
pub(crate) fn point_from<const D: usize>(
    curve: &NurbsCurve<D>,
    t: f64,
    about: [f64; D],
) -> Option<[Ivl; D]> {
    let s = curve.knot_vector().span(t, Approach::Above).ok()?;
    let at = controls(curve, s, t, t, Some(about))?;
    let h = at.first()?;
    Some(h.p.map(|x| x / h.w))
}

/// How far two polynomial curves of one degree are apart at one parameter, at most, over all of
/// `over`: between two neighbouring knots of either, both are Bezier pieces on one parameter,
/// and the distance of their points bounds the curves'. The points are enclosed from the poles
/// as stored ([`controls`]), about one of them, so nothing cut or rounded beforehand is in
/// the answer, and a place near the origin has the error of the poles it comes from.
/// `None` for a rational curve, for two degrees and where `over` leaves a domain.
#[must_use]
pub fn apart_at_most(a: &NurbsCurve<3>, b: &NurbsCurve<3>, over: Extent1d) -> Option<f64> {
    let polynomial = a.weights().is_none() && b.weights().is_none();
    let inside = |c: &NurbsCurve<3>| {
        let d = c.domain();
        d.min() <= over.min() && over.max() <= d.max()
    };
    if !polynomial || a.degree() != b.degree() || !inside(a) || !inside(b) {
        return None;
    }
    let mut cuts: Vec<f64> = a.knots().iter().chain(b.knots()).copied().collect();
    cuts.retain(|&k| over.min() < k && k < over.max());
    cuts.push(over.max());
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut far = 0.0_f64;
    let mut from = over.min();
    for to in cuts {
        let span = |c: &NurbsCurve<3>| c.knot_vector().span(from, Approach::Above).ok();
        let (s, t) = (span(a)?, span(b)?);
        let about = Some(*b.points().get(t)?);
        let (p, q) = (
            controls(a, s, from, to, about)?,
            controls(b, t, from, to, about)?,
        );
        for (p, q) in p.iter().zip(&q) {
            let mut d = [0.0; 3];
            for ((d, &p), &q) in d.iter_mut().zip(&p.p).zip(&q.p) {
                *d = (p - q).mag();
            }
            far = far.max(norm3_upper(d));
        }
        from = to;
    }
    far.is_finite().then_some(far)
}

/// The homogeneous Bezier points `(H - w about, w)` of `curve` over its knot span `span`
/// (`knots[span] < knots[span + 1]`), each enclosed from what a point of the curve is read
/// from ([`NurbsCurve::point`]): its stored numerators `H` ([`NurbsCurve::weighted_points`])
/// and weights, not the products of its points and weights, which `H` is only near. `None`
/// past [`MAX_DEGREE`], for no such span, or where one is not finite.
#[must_use]
pub fn bezier_controls<const D: usize>(
    curve: &NurbsCurve<D>,
    span: usize,
    about: [f64; D],
) -> Option<Vec<([Ivl; D], Ivl)>> {
    let (&a, &b) = (curve.knots().get(span)?, curve.knots().get(span + 1)?);
    if a >= b || span >= curve.points().len() {
        return None;
    }
    let about = about.map(Ivl::from);
    let control = |k: usize| -> Option<Homog<D>> {
        let (from, w) = match (curve.weighted_points(), curve.weights()) {
            (Some(h), Some(w)) => (h.get(k)?, Ivl::from(*w.get(k)?)),
            _ => (curve.points().get(k)?, Ivl::from(1.0)),
        };
        let mut p = from.map(Ivl::from);
        for (x, o) in p.iter_mut().zip(about) {
            *x = *x - w * o;
        }
        Some(Homog { p, w })
    };
    blossoms_of(curve, span, a, b, false, control)?
        .into_iter()
        .map(|h| (h.p.iter().all(|x| x.is_finite()) && h.w.is_finite()).then_some((h.p, h.w)))
        .collect()
}

/// The homogeneous Bezier points of span `s`'s piece's derivative over `[a, b]`, `a < b`
/// inside the span: the `p` blossoms `p f(δ, a^(p-1-j), b^j)` with the unit direction `δ`
/// as the first argument, each enclosed. The direction's level divides by the knot
/// intervals, each at least the span's width, never by `b - a`: a range of a few ulps at
/// a span's end (where a cut lands next to a knot) keeps a derivative box as tight as the
/// span's, where the difference of its points over `b - a` would be rounding over ulps.
fn hodograph<const D: usize>(
    curve: &NurbsCurve<D>,
    s: usize,
    a: f64,
    b: f64,
    about: Option<[f64; D]>,
) -> Option<Vec<Homog<D>>> {
    blossoms(curve, s, a, b, about, true)
}

/// Read the homogeneous poles in the scale and frame of a single span.
fn span_poles<const D: usize>(
    curve: &NurbsCurve<D>,
    s: usize,
    about: Option<[f64; D]>,
) -> Option<impl Fn(usize) -> Option<Homog<D>> + '_> {
    let p = curve.degree();
    let first = s.checked_sub(p)?;
    // With `about`, each point is `H - w about`, `H` the stored numerator ([`less`]): the
    // blossom is affine in the points, so its result is the blossom's `w (C - about)`, accurate
    // to the size of that difference rather than of the coordinates.
    //
    // A weight scale is a free factor of a rational curve, so the weights are taken as a
    // power of two times themselves that brings the largest to `[1, 2)` where that is exact
    // ([`exact_norm`]): every product of the recurrence keeps its relative size, so a weight of
    // 1e-300 or 1e300 neither underflows nor overflows, and the quotients and derivative are
    // unchanged.
    let norm = exact_norm(curve, first..=first + p)?;
    let control = move |k: usize| -> Option<Homog<D>> {
        let w = match curve.weights() {
            Some(w) => *w.get(k)? * norm,
            None => 1.0,
        };
        let p = match (about, curve.weighted_points()) {
            (Some(o), Some(wp)) => less(wp.get(k)?, (w, norm), &o),
            (Some(o), None) => {
                let mut x = curve.points().get(k)?.map(Ivl::from);
                for (x, o) in x.iter_mut().zip(o) {
                    *x = (*x - Ivl::from(o)) * Ivl::from(w);
                }
                x
            }
            (None, Some(wp)) => wp.get(k)?.map(|x| Ivl::from(x * norm)),
            (None, None) => curve.points().get(k)?.map(Ivl::from),
        };
        Some(Homog { p, w: Ivl::from(w) })
    };
    Some(control)
}

/// [`controls`], or with `derivative` [`hodograph`].
fn blossoms<const D: usize>(
    curve: &NurbsCurve<D>,
    s: usize,
    a: f64,
    b: f64,
    about: Option<[f64; D]>,
    derivative: bool,
) -> Option<Vec<Homog<D>>> {
    let control = span_poles(curve, s, about)?;
    blossoms_of(curve, s, a, b, derivative, control)
}

/// The stored numerators `h` of a control point under a weight, less `w o`: `H - w o`, `w` that
/// weight and `H` the numerators times `norm`, a power of two that scales both exactly
/// ([`exact_norm`]), and the product taken with its error ([`numerator_off`]), so the difference
/// is as near as its own size and not the coordinates'. Not `w (P - o)`: `H` is only near `w P`,
/// by a rounding that a derivative takes over a knot gap (row PF9132), and by all of the
/// coordinate where the product underflowed (row PF8799). The point's box and every derivative's
/// take their coefficients here, so they are boxes of the one curve that
/// [`NurbsCurve::point`] reads.
#[inline]
fn less<const D: usize>(h: &[f64; D], (w, norm): (f64, f64), o: &[f64; D]) -> [Ivl; D] {
    let mut out = [Ivl::from(0.0); D];
    for ((x, &h), &o) in out.iter_mut().zip(h).zip(o) {
        *x = numerator_off(h * norm, w, o).unwrap_or(Ivl::new(0.0, 0.0));
    }
    out
}

/// [`blossoms`] of the homogeneous points `control` gives, by their index in the curve.
#[inline]
fn blossoms_of<const D: usize>(
    curve: &NurbsCurve<D>,
    s: usize,
    a: f64,
    b: f64,
    derivative: bool,
    control: impl Fn(usize) -> Option<Homog<D>>,
) -> Option<Vec<Homog<D>>> {
    let p = curve.degree();
    if p > MAX_DEGREE {
        return None;
    }
    let knots = curve.knots();
    let first = s.checked_sub(p)?;
    let mut d = [Homog::<D>::ZERO; MAX_DEGREE + 1];
    let (count, lead) = if derivative { (p, 1) } else { (p + 1, 0) };
    for i in 0..=p {
        *d.get_mut(i)? = control(first + i)?;
    }
    // Every blossom finishes on the central knot interval. Repeated
    // knots use it in the earlier rows too, including the entire
    // triangle on a Bezier piece. Reuse its factors at each endpoint.
    let weights = |lo: f64, hi: f64, u: f64, direction: bool| {
        let (lo, hi, u) = (Ivl::from(lo), Ivl::from(hi), Ivl::from(u));
        let span = hi - lo;
        if direction {
            let inv = Ivl::from(1.0) / span;
            (inv, -inv)
        } else {
            ((u - lo) / span, (hi - u) / span)
        }
    };
    let left = *knots.get(s)?;
    let right = *knots.get(s + 1)?;
    let at_a = weights(left, right, a, p <= lead);
    // perf: a line's points are one step each, with no row to share or factor to reuse.
    if p == 1 {
        let [d0, d1, ..] = d;
        let mut q = Vec::with_capacity(count);
        q.push(d0.lerp(d1, at_a.0, at_a.1));
        if !derivative {
            let (alpha, beta) = weights(left, right, b, false);
            q.push(d0.lerp(d1, alpha, beta));
        }
        return Some(q);
    }
    let at_b = if count == 1 {
        at_a
    } else {
        weights(left, right, b, false)
    };
    let level =
        |d: &mut [Homog<D>; MAX_DEGREE + 1], r: usize, u: f64, at: (Ivl, Ivl)| -> Option<()> {
            for i in (r..=p).rev() {
                let lo = *knots.get(first + i)?;
                let hi = *knots.get(s + 1 + i - r)?;
                let (alpha, beta) = if r == p
                    || (r > lead
                        && lo.to_bits() == left.to_bits()
                        && hi.to_bits() == right.to_bits())
                {
                    at
                } else {
                    weights(lo, hi, u, r <= lead)
                };
                *d.get_mut(i)? = d.get(i - 1)?.lerp(*d.get(i)?, alpha, beta);
            }
            Some(())
        };
    // Blossom f(a^(p-j), b^j), or f(δ, a^(p-1-j), b^j): level r takes b for its last j
    // arguments, and with `derivative` level 1 takes the direction, whose blossom is the
    // difference over the knot interval (`alpha = 1 / span`, `beta = -1 / span`). Every
    // blossom's levels up to `p - j` take `a` alike, so the triangle at `a` is run once and
    // each blossom goes on from its row there, the same operations on the same values.
    // Visit the answers in reverse order. After r levels at a, only d[r..=p] is
    // live. Finish point p - r at b from a copy of that slice before advancing d.
    // The hodograph always takes the direction first, so it skips the initial row.
    let mut q = vec![Homog::<D>::ZERO; count];
    let mut e = [Homog::<D>::ZERO; MAX_DEGREE + 1];
    for r in 0..=p {
        if r > 0 {
            level(&mut d, r, a, at_a)?;
        }
        if r < lead {
            continue;
        }
        e.get_mut(r..=p)?.copy_from_slice(d.get(r..=p)?);
        for k in r + 1..=p {
            level(&mut e, k, b, at_b)?;
        }
        *q.get_mut(p - r)? = *e.get(p)?;
    }
    Some(q)
}

/// [`weight_norm`] of the weights of the control points `at` where every one of them and every
/// stored numerator is scaled by it exactly, else 1: a weight far below the largest is rounded
/// when it is scaled down among the subnormals, and an enclosure made from it holds another
/// curve (row PF8613). `None` for points the curve does not have.
fn exact_norm<const D: usize>(
    curve: &NurbsCurve<D>,
    at: core::ops::RangeInclusive<usize>,
) -> Option<f64> {
    let (Some(weights), Some(weighted)) = (curve.weights(), curve.weighted_points()) else {
        return Some(1.0);
    };
    let (weights, weighted) = (weights.get(at.clone())?, weighted.get(at)?);
    let norm = weight_norm(weights);
    // A power of two times a double is exact where the product is a normal double, or zero: but
    // the least normal one may be a product rounded up to it.
    let exact = |&x: &f64| {
        let scaled = (x * norm).abs();
        x == 0.0 || (scaled > f64::MIN_POSITIVE && scaled.is_finite())
    };
    let all = norm == 1.0 || (weights.iter().all(exact) && weighted.iter().flatten().all(exact));
    Some(if all { norm } else { 1.0 })
}

/// The power of two that brings the largest of `ws` into `[1, 2)`, the greatest there is where
/// that is too small a weight for it (a subnormal one), or 1 where that is not a finite positive
/// weight (an unusable weight is left to the caller's checks).
fn weight_norm(ws: &[f64]) -> f64 {
    let m = ws.iter().copied().fold(0.0_f64, f64::max);
    let biased = (m.to_bits() >> 52) & 0x7ff;
    if m.is_finite() && (1..=2045).contains(&biased) {
        f64::from_bits((2046 - biased) << 52)
    } else if m > 0.0 && biased == 0 {
        f64::from_bits(2046 << 52)
    } else {
        1.0
    }
}

/// The hull boxes of a polynomial curve's whole spans `s0..=s1`: of their control points,
/// and of the hodograph's (`p (P[i+1] - P[i]) / (U[i+p+1] - U[i+1])`, Piegl-Tiller §3.3),
/// each step enclosed. One span alone takes its Bezier points ([`piece`]), the tighter.
fn spans<const D: usize>(curve: &NurbsCurve<D>, s0: usize, s1: usize) -> Option<Hull<D>> {
    let p = curve.degree();
    let (Some(&lo), Some(&hi)) = (curve.knots().get(s0), curve.knots().get(s1 + 1)) else {
        return None;
    };
    let knots = curve.knots();
    // Span by span where one span alone or a step of no length (a break in the curve).
    let each = || {
        let mut all: Option<Hull<D>> = None;
        for s in s0..=s1 {
            let (a, b) = (*knots.get(s)?, *knots.get(s + 1)?);
            if a < b {
                let h = piece(curve, s, a, b, true)?;
                all = Some(all.map_or(h, |acc| acc.join(h)));
            }
        }
        all
    };
    if s0 == s1 || p == 0 || lo >= hi {
        return each();
    }
    // A long run from the curve's cache, the same boxes.
    if let Some((point, d)) = curve.run_hull_boxes(s0, s1) {
        return Some(Hull { point, d });
    }
    let points = curve.points();
    let none = [Ivl::new(f64::INFINITY, f64::NEG_INFINITY); D];
    let (mut point, mut d) = (none, none);
    let k = Ivl::from(p as f64);
    for i in s0.checked_sub(p)?..=s1 {
        let pi = points.get(i)?;
        for (x, &c) in point.iter_mut().zip(pi) {
            *x = Ivl::new(x.lo.min(c), x.hi.max(c));
        }
        if i < s1 {
            let gap = Ivl::from(*knots.get(i + p + 1)?) - Ivl::from(*knots.get(i + 1)?);
            if gap.lo.is_nan() || gap.lo <= 0.0 {
                return each();
            }
            let pn = points.get(i + 1)?;
            for ((x, &c0), &c1) in d.iter_mut().zip(pi).zip(pn) {
                let v = (Ivl::from(c1) - Ivl::from(c0)) * k / gap;
                *x = Ivl::new(x.lo.min(v.lo), x.hi.max(v.hi));
            }
        }
    }
    Some(Hull { point, d })
}

/// The hull boxes of span `s`'s piece over `[a, b]`, `a < b`; without `derivative`, the
/// points' box alone (the derivative's left 0).
///
/// The piece is taken about its span's first control point `o` (exact), its homogeneous
/// points `w (P - o)`: a rational piece's derivative `(A' - w' C) / w` multiplies the box
/// of `w'` by the box of the point, so a point summed about the coordinate origin makes
/// the derivative's box grow with the curve's distance from it (research 74 §89: a
/// fillet rim 1e6 mm out had a tangent box of ±7e5 over half its edge for a speed of
/// 1.4, and the radial-order certificate ran out of pieces). About `o` the factors are the
/// size of the piece, at any placement; the point's box is moved back by `o` at the end.
fn piece<const D: usize>(
    curve: &NurbsCurve<D>,
    s: usize,
    a: f64,
    b: f64,
    derivative: bool,
) -> Option<Hull<D>> {
    let p = curve.degree();
    let o = *curve.points().get(s.checked_sub(p)?)?;
    let q = controls(curve, s, a, b, Some(o))?;
    let q = q.as_slice();
    let w = q.iter().map(|h| h.w).reduce(Ivl::hull)?;
    if w.lo <= 0.0 {
        return None;
    }
    let mut point = [Ivl::new(f64::INFINITY, f64::NEG_INFINITY); D];
    for h in q {
        for (x, y) in point.iter_mut().zip(h.p) {
            let c = y / h.w;
            *x = Ivl::new(x.lo.min(c.lo), x.hi.max(c.hi));
        }
    }
    if !derivative {
        for (x, &c) in point.iter_mut().zip(&o) {
            *x = *x + Ivl::from(c);
        }
        return Some(Hull {
            point,
            d: [Ivl::new(0.0, 0.0); D],
        });
    }
    let rational = curve.is_rational();
    // The derivative's Bezier points: the differences of the points over `b - a`, whose
    // rounding grows as the range shrinks against its span; below a 1024th of the span
    // (a cut next to a knot) the direction's blossoms instead, at about half again the
    // cost of the points (module docs).
    let knots = curve.knots();
    let width = knots.get(s + 1)? - knots.get(s)?;
    let steps: Vec<Homog<D>> = if (b - a) * NARROW < width {
        let scale = Ivl::from(p as f64);
        hodograph(curve, s, a, b, Some(o))?
            .into_iter()
            .map(|h| Homog {
                p: h.p.map(|y| y * scale),
                w: h.w * scale,
            })
            .collect()
    } else {
        let scale = Ivl::from(p as f64) / (Ivl::from(b) - Ivl::from(a));
        q.windows(2)
            .map(|pair| match pair {
                [h0, h1] => {
                    let mut p = h1.p;
                    for (x, &y0) in p.iter_mut().zip(&h0.p) {
                        *x = (*x - y0) * scale;
                    }
                    Some(Homog {
                        p,
                        w: (h1.w - h0.w) * scale,
                    })
                }
                _ => None,
            })
            .collect::<Option<_>>()?
    };
    let mut dp = [Ivl::new(0.0, 0.0); D];
    let mut dw = Ivl::new(0.0, 0.0);
    for (k, h) in steps.into_iter().enumerate() {
        let (step, sw) = (h.p, h.w);
        if k == 0 {
            dp = step;
            dw = sw;
        } else {
            for (x, y) in dp.iter_mut().zip(step) {
                *x = x.hull(y);
            }
            dw = dw.hull(sw);
        }
    }
    let d = if rational {
        let mut out = dp;
        for (x, &c) in out.iter_mut().zip(&point) {
            *x = (*x - dw * c) / w;
        }
        out
    } else {
        dp
    };
    for (x, &c) in point.iter_mut().zip(&o) {
        *x = *x + Ivl::from(c);
    }
    Some(Hull { point, d })
}

/// The boxes of a curve's derivatives of orders `1..=K` over `[a, b]`, `a < b`.
///
/// Inside the domain, per order `k`, the hull of the `k`-th hodograph's B-spline control
/// points, `P(k)[i] = (p - k + 1) (P(k-1)[i+1] - P(k-1)[i]) / (U[i+p+1] - U[i+k])`
/// (Piegl-Tiller §3.3, eq. 3.8), over every span the range meets, each step enclosed. Each
/// span's `k`-th derivative is a polynomial piece in its own `p - k + 1` of them, so their
/// box holds it over the whole span, any part of the range included; at an interior knot
/// both sides' pieces are in. An order above the degree is zero. Past an end of the domain
/// the end piece is continued: order `k` there is order `k`'s box at the end plus the
/// overshoot times order `k + 1`'s box (the mean value theorem), from the degree down.
///
/// A rational curve takes those boxes of its homogeneous points `A = w (P - o)` (about the
/// first control point met, `o`) and of its weight `w`, and each order by the quotient rule
/// `C^(k) = (A^(k) - sum_i C(k, i) w^(i) C^(k-i)) / w` (Piegl-Tiller eq. 4.8), from `seed`:
/// boxes of the point and the first derivative over the range (the caller's, the control
/// hull's met with the evaluator's), the first derivative's met with the rule's. Every
/// factor holds its value at each parameter of the range, so the quotient does.
///
/// The interval evaluator's derivative over a range that meets a span only in part grows
/// with the control points' size over the knot spacing (the basis functions' dependency),
/// and a traced curve of thousands of short spans makes that many times the derivative's
/// own variation (research 80, `BL31c`); a short rational piece cut from a longer curve the
/// same (row `PF992`: a quartic's 4th-order box 1e6 times its own over a 0.145 span). These
/// boxes grow only with the derivative's variation over the spans met. `None` for a range
/// that misses the domain, a weight box that is not positive, or a derivative not finite;
/// [`derivatives_continued`] reads a range wholly past an end.
pub(crate) fn derivatives<const D: usize, const K: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
    seed: ([Ivl; D], [Ivl; D]),
) -> Option<[[Ivl; D]; K]> {
    boxes_over(curve, a, b, seed, false)
}

/// [`derivatives`], and also over a range wholly past an end of the domain, no farther past
/// it than the domain is long: there the curve is its end piece continued, so the boxes are
/// that piece's at the end, continued to the range (row `PF1756`: a round's spine, a screw's
/// helical edge, read past its vertex by the trace's run-out). The domain's length is as far
/// as a trace runs on past an end (the pin extends a blend's surface past its ends by at most
/// the edge's parameter range to find where a rail ends, `fillet_geom/p2.rs`, the blend
/// trace's run-on reach), so a farther range is `None` as before. Only the callers that read
/// a curve past its ends on purpose call it.
pub(crate) fn derivatives_continued<const D: usize, const K: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
    seed: ([Ivl; D], [Ivl; D]),
) -> Option<[[Ivl; D]; K]> {
    let (low, high) = curve.knot_vector().ends();
    let len = high - low;
    if low - a > len || b - high > len {
        return None;
    }
    boxes_over(curve, a, b, seed, true)
}

/// [`derivatives`]' boxes; with `past`, a range wholly past an end takes the end piece's
/// boxes continued ([`derivatives_continued`]), otherwise it is `None`.
fn boxes_over<const D: usize, const K: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
    seed: ([Ivl; D], [Ivl; D]),
    past: bool,
) -> Option<[[Ivl; D]; K]> {
    if !(a.is_finite() && b.is_finite() && a < b) {
        return None;
    }
    let (low, high) = curve.knot_vector().ends();
    // The part of the range in the domain; with `past`, the end the range lies wholly past
    // (the curve there is its end piece continued, so the boxes are that piece's, continued).
    let (x, y) = if past {
        (a.max(low).min(high), b.min(high).max(low))
    } else {
        (a.max(low), b.min(high))
    };
    if x.is_nan() || y.is_nan() || x > y || (!past && x >= y) {
        return None;
    }
    // How far each `t` of the range is past the domain (`t - low` below it, `t - high`
    // above, nought inside): it rises with `t`, so the range's is its ends'.
    let past = |t: f64| {
        if t < low {
            t - low
        } else if t > high {
            t - high
        } else {
            0.0
        }
    };
    let over = Ivl::new(past(a), past(b));
    let mut out = [[Ivl::from(0.0); D]; K];
    match curve.weights() {
        None => {
            let points = curve.points();
            let mut boxes = hodograph_boxes(curve, x, y, |i| Some(points.get(i)?.map(Ivl::from)))?;
            // order 0 is the rational rule's; it does not reach the orders above it
            boxes.remove(0);
            continued(&mut boxes, over)?;
            if !boxes.iter().flatten().all(|v| v.is_finite()) {
                return None;
            }
            for (slot, b) in out.iter_mut().zip(&boxes) {
                *slot = *b;
            }
        }
        Some(ws) => {
            let p = curve.degree();
            let kv = curve.knot_vector();
            let first = kv.span(x, Approach::Above).ok()?;
            let last = kv.span(y, Approach::Below).ok()?.max(first);
            let start = first.checked_sub(p)?;
            // a weight scale is a free factor of the curve ([`blossoms`])
            let norm = exact_norm(curve, start..=last)?;
            let points = curve.points();
            let stored = curve.weighted_points()?;
            let o = *points.get(start)?;
            let mut a_boxes = hodograph_boxes(curve, x, y, |i| {
                let w = ws.get(i)? * norm;
                Some(less(stored.get(i)?, (w, norm), &o))
            })?;
            let mut w_boxes =
                hodograph_boxes(curve, x, y, |i| Some([Ivl::from(ws.get(i)? * norm)]))?;
            continued(&mut a_boxes, over)?;
            continued(&mut w_boxes, over)?;
            let w = w_boxes.first()?[0];
            if w.lo.is_nan() || w.lo <= 0.0 {
                return None;
            }
            let (point, d1) = seed;
            let mut c: Vec<[Ivl; D]> = Vec::with_capacity(K + 1);
            c.push(core::array::from_fn(|j| {
                point.get(j).copied().unwrap_or_else(Ivl::whole)
                    - Ivl::from(o.get(j).copied().unwrap_or(f64::NAN))
            }));
            let zero = Ivl::from(0.0);
            for k in 1..=K {
                let mut num = a_boxes.get(k).copied().unwrap_or([zero; D]);
                // `C(k, i)`, exact: a product of small integers
                let mut binom = 1.0;
                for i in 1..=k {
                    binom = binom * ((k + 1 - i) as f64) / (i as f64);
                    let Some(&[wi]) = w_boxes.get(i) else {
                        break;
                    };
                    let lower = c.get(k - i)?;
                    for (v, &ci) in num.iter_mut().zip(lower) {
                        *v = *v - Ivl::from(binom) * wi * ci;
                    }
                }
                let mut ck = num.map(|v| v / w);
                if k == 1 {
                    for (v, &s) in ck.iter_mut().zip(&d1) {
                        let (lo, hi) = (v.lo.max(s.lo), v.hi.min(s.hi));
                        if lo <= hi {
                            *v = Ivl::new(lo, hi);
                        }
                    }
                }
                c.push(ck);
            }
            for (slot, b) in out.iter_mut().zip(c.iter().skip(1)) {
                *slot = *b;
            }
        }
    }
    out.iter().flatten().all(|v| v.is_finite()).then_some(out)
}

/// `boxes` (orders `k..`, one apart) continued past an end of the domain by `over`: from the
/// top order down, each order plus the overshoot times the next's (the mean value theorem).
fn continued<const E: usize>(boxes: &mut [[Ivl; E]], over: Ivl) -> Option<()> {
    if over.lo < 0.0 || over.hi > 0.0 {
        for k in (0..boxes.len().saturating_sub(1)).rev() {
            let up = *boxes.get(k + 1)?;
            let row = boxes.get_mut(k)?;
            for (v, u) in row.iter_mut().zip(up) {
                *v = *v + over * u;
            }
        }
    }
    Some(())
}

/// [`derivatives`]' boxes of orders `0..=p` over `[a, b]` inside the domain, of the control
/// points `point(i)` over `curve`'s knots (its own points, or a rational curve's homogeneous
/// ones or weights).
fn hodograph_boxes<const D: usize, const E: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
    point: impl Fn(usize) -> Option<[Ivl; E]>,
) -> Option<Vec<[Ivl; E]>> {
    let kv = curve.knot_vector();
    let p = curve.degree();
    let knots = curve.knots();
    let first = kv.span(a, Approach::Above).ok()?;
    let last = kv.span(b, Approach::Below).ok()?.max(first);
    let start = first.checked_sub(p)?;
    // the control points of the spans met, differenced order by order in place; a point
    // whose basis function has no support (a gap of no length, at a knot of multiplicity
    // over `p - k`) weighs nothing in any span, and is left out
    let mut q: Vec<Option<[Ivl; E]>> = (start..=last)
        .map(|i| point(i).map(Some))
        .collect::<Option<_>>()?;
    let boxed = |q: &[Option<[Ivl; E]>]| {
        let mut boxed: Option<[Ivl; E]> = None;
        for c in q.iter().flatten() {
            boxed = Some(match boxed {
                None => *c,
                Some(mut acc) => {
                    for (v, y) in acc.iter_mut().zip(c) {
                        *v = v.hull(*y);
                    }
                    acc
                }
            });
        }
        boxed
    };
    let mut boxes = Vec::with_capacity(p + 1);
    boxes.push(boxed(&q)?);
    for k in 1..=p {
        let scale = Ivl::from((p - k + 1) as f64);
        for j in 0..q.len().checked_sub(1)? {
            let i = start + j;
            // The knots are exact: only two equal ones leave a point with no support. The
            // enclosure of a gap under 1e-300 holds zero, and its quotient is the whole line.
            let (below, above) = (*knots.get(i + k)?, *knots.get(i + p + 1)?);
            let next = *q.get(j + 1)?;
            let row = q.get_mut(j)?;
            *row = match (*row, next) {
                (Some(c0), Some(c1)) if below < above => {
                    let gap = Ivl::from(above) - Ivl::from(below);
                    let mut d = c1;
                    for (v, y0) in d.iter_mut().zip(c0) {
                        *v = (*v - y0) * scale / gap;
                    }
                    Some(d)
                }
                _ => None,
            };
        }
        q.pop();
        boxes.push(boxed(&q)?);
    }
    Some(boxes)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_nurbs::KnotVector;

    /// A polynomial curve's boxes do not read the seed.
    const NO_SEED: ([Ivl; 2], [Ivl; 2]) = ([Ivl::new(0.0, 0.0); 2], [Ivl::new(0.0, 0.0); 2]);

    fn holds(b: Ivl, x: f64) -> bool {
        b.lo <= x && x <= b.hi
    }

    #[test]
    fn whole_bezier_spans_read_their_poles_only_at_full_multiplicity() {
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 3., 3., 3.]).unwrap();
        let points = vec![[0., 2.], [1., 4.], [3., 1.], [4., 7.], [5., 8.], [6., 1.]];
        let c = NurbsCurve::new(knots, points, Some(vec![1., 3., 1., 2., 4., 1.])).unwrap();
        let same = |q: &[Homog<2>], r: &[Homog<2>]| {
            assert_eq!(q.len(), r.len());
            for (p, t) in q.iter().zip(r) {
                assert_eq!((p.p, p.w), (t.p, t.w));
            }
        };
        for origin in [None, Some([1e6, -1e5])] {
            let read = span_poles(&c, 2, origin).unwrap();
            let poles = [read(0).unwrap(), read(1).unwrap(), read(2).unwrap()];
            same(&controls(&c, 2, 0., 1., origin).unwrap(), &poles);
            // Cutting either end, or a knot shared less than twice, requires the recurrence.
            for (i, a, b) in [(2, 0., 0.75), (2, 0.25, 1.), (4, 1., 2.), (5, 2., 3.)] {
                same(
                    &controls(&c, i, a, b, origin).unwrap(),
                    &blossoms(&c, i, a, b, origin, false).unwrap(),
                );
            }
        }
    }

    /// A whole Bezier span's poles lie in the recurrence's boxes, which hold the exact ones, and
    /// are no wider than their own rounding: at every degree to 7, with weights from `2^-900` to
    /// `2^900`, at an end of the curve and between two others, about no origin and a far one.
    #[test]
    fn a_whole_spans_poles_lie_in_the_recurrences_boxes() {
        for p in 1..=7_usize {
            let count = 3 * p + 1;
            let mut knots = vec![-0.3; p + 1];
            for at in [0.1, 0.7] {
                knots.extend(vec![at; p]);
            }
            knots.extend(vec![1.9; p + 1]);
            let points: Vec<[f64; 2]> = (0..count)
                .map(|i| [1e5 + (i as f64) / 3.0, (i * i % 11) as f64 / 7.0 - 1e3])
                .collect();
            let weights = |by: f64| {
                Some(
                    (0..count)
                        .map(|i| by * (1.0 + (i % 4) as f64 / 3.0))
                        .collect(),
                )
            };
            // 2^900
            let scale = f64::from_bits((1023 + 900) << 52);
            for w in [None, weights(1.0), weights(scale), weights(1.0 / scale)] {
                let knots = KnotVector::new(p, knots.clone()).unwrap();
                let c = NurbsCurve::new(knots, points.clone(), w).unwrap();
                for s in [p, 2 * p, 3 * p] {
                    let (a, b) = (c.knots()[s], c.knots()[s + 1]);
                    for about in [None, Some([1e5, -1e3])] {
                        let read = controls(&c, s, a, b, about).unwrap();
                        let wide = blossoms(&c, s, a, b, about, false).unwrap();
                        assert_eq!((read.len(), wide.len()), (p + 1, p + 1));
                        for (r, w) in read.iter().zip(&wide) {
                            for (r, w) in r.p.iter().chain([&r.w]).zip(w.p.iter().chain([&w.w])) {
                                assert!(w.lo <= r.lo && r.hi <= w.hi, "{p} {s}: {r:?} {w:?}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// Weights `257 x 2^-1015`, `2^60` and `2^60`: scaled by the last, the first falls between two
    /// subnormals, and as a double it was rounded by a part in 257 (row PF8613). All three points
    /// have the `x` they are taken about, so the first blossom's `x` is zero, and its weight is the
    /// first point's. At `x = 2^90` the rounding is more than an interval's least widening, 1e-300,
    /// which hides it at a part's size. A weight a rounding under `2^-962` is scaled to halfway
    /// between the greatest subnormal and the least normal double, and rounds to the normal one.
    #[test]
    fn a_weight_far_below_the_others_is_not_rounded() {
        let two_to = |n: i64| f64::from_bits(u64::try_from(1023 + n).unwrap() << 52);
        let big = two_to(60);
        let cases = [
            (two_to(90), 257.0 * two_to(-1015)),
            (two_to(100), two_to(-962).next_down()),
        ];
        let both = cases.into_iter().map(|(x, small)| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[x, 0.0], [x, 1.0], [x, 2.0]];
            let c = NurbsCurve::<2>::new(knots, points, Some(vec![small, big, big])).unwrap();
            (small, controls(&c, 2, 0.0, 1.0, Some([x, 0.0])).unwrap())
        });
        for (small, q) in both {
            assert!(holds(q[0].p[0], 0.0), "{:?}", q[0].p);
            // The scale is free, one for all three: as the last weight's, a power of two.
            let scale = q[2].w.lo / big;
            assert!(
                holds(q[0].w * Ivl::from(1.0 / scale), small),
                "{:?}",
                q[0].w
            );
            assert!(holds(q[2].w * Ivl::from(1.0 / scale), big), "{:?}", q[2].w);
        }
    }

    /// Control points at height `2^-16` under a weight of `2^-1060`, which stores them at zero:
    /// the boxes of the point and of the first three derivatives are the stored curve's, whose
    /// height is zero all along, over the whole span and over parts of it (row PF8799). The
    /// point's box is as narrow as that curve; a derivative's holds it.
    #[test]
    fn the_boxes_hold_a_curve_whose_numerators_underflow() {
        let y = 1.0 / 65_536.0;
        let w = f64::from_bits(1 << 14);
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, y], [1.0, y], [2.0, 2.0 * y], [4.0, y]];
        let c = NurbsCurve::<2>::new(knots, points, Some(vec![w, 2.0 * w, w, w])).unwrap();
        assert_eq!(c.point(0.5, Approach::Above).unwrap()[1], 0.0);
        for (a, b) in [(0.0, 1.0), (0.25, 0.5), (0.5, 0.5 + 1.0 / 4096.0)] {
            let h = hull(&c, a, b).unwrap();
            let ds = derivatives::<2, 3>(&c, a, b, (h.point, h.d)).unwrap();
            assert_eq!(
                hull_point(&c, a, b).unwrap().map(|x| x.lo),
                h.point.map(|x| x.lo)
            );
            assert!(holds(h.point[1], 0.0) && h.point[1].hi - h.point[1].lo < 1e-9);
            for x in [h.d[1], ds[0][1], ds[1][1], ds[2][1]] {
                assert!(holds(x, 0.0), "{a} {b}: {x:?}");
            }
        }
    }

    /// A cubic of two spans and a rational quadratic quarter circle: the hull over each
    /// range holds every sampled point and derivative, and shrinks as the range does.
    #[test]
    fn the_hull_holds_the_curve_and_shrinks() {
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cubic = NurbsCurve::<2>::new(
            kv,
            vec![[0.0, 0.0], [1.0, 3.0], [2.0, -1.0], [4.0, 2.0], [5.0, 0.0]],
            None,
        )
        .unwrap();
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let quarter = NurbsCurve::<2>::new(
            kv,
            vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            Some(vec![1.0, s, 1.0]),
        )
        .unwrap();
        for c in [&cubic, &quarter] {
            for (a, b) in [(0.0, 1.0), (0.1, 0.7), (0.35, 0.45), (0.6, 0.61)] {
                let h = hull(c, a, b).unwrap();
                for i in 0..=64 {
                    let t = a + (b - a) * f64::from(i) / 64.0;
                    let (pt, [dv]) = c.jet::<1>(t, Approach::Above).unwrap();
                    for k in 0..2 {
                        assert!(holds(h.point[k], pt[k]), "{a} {b} {t} point {k}");
                        assert!(holds(h.d[k], dv[k]), "{a} {b} {t} derivative {k}");
                    }
                }
            }
            let wide = hull(c, 0.5, 0.6).unwrap().point[0];
            let narrow = hull(c, 0.5, 0.51).unwrap().point[0];
            let (ww, wn) = (wide.hi - wide.lo, narrow.hi - narrow.lo);
            assert!(wn < 0.2 * ww, "{wn} against {ww}");
        }
    }

    /// Pin #33579 (`bounding_box_of_a_quartic_through_evenly_spaced_points_covers_its_overshoot`,
    /// issue 33569): the quartic Bezier x(t) = t - 27 t (t - 1/3)(t - 2/3)(t - 1), x control
    /// values 0, 7/4, -2, 9/4, 1, is at 0, 1/3, 2/3, 1 at four evenly spaced points, which the
    /// pin read as a line and boxed by its ends. It reaches about 1.2214 near t = 0.9024 and
    /// -0.2214 near t = 0.0976 (x'(t) = 0 there; by symmetry x(1 - t) = 1 - x(t)). The hull
    /// covers both, and a degree-4 line of evenly spaced points is boxed by its ends.
    #[test]
    fn the_hull_of_a_quartic_through_evenly_spaced_points_covers_its_overshoot() {
        let bezier = |xs: [f64; 5]| {
            let kv =
                KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            NurbsCurve::<2>::new(kv, xs.map(|x| [x, 0.0]).to_vec(), None).unwrap()
        };
        let x = |t: f64| t - 27.0 * t * (t - 1.0 / 3.0) * (t - 2.0 / 3.0) * (t - 1.0);
        let c = bezier([0.0, 1.75, -2.0, 2.25, 1.0]);
        for t in [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 0.0976, 0.9024] {
            let (pt, _) = c.jet::<1>(t, Approach::Above).unwrap();
            assert!((pt[0] - x(t)).abs() < 1e-12, "{t} {pt:?}");
        }
        assert!((x(0.9024) - 1.2214).abs() < 1e-4);
        let b = hull(&c, 0.0, 1.0).unwrap().point[0];
        assert!(b.hi >= 1.2215 && b.lo <= -0.2215, "{b:?}");
        let straight = bezier([0.0, 0.25, 0.5, 0.75, 1.0]);
        let b = hull(&straight, 0.0, 1.0).unwrap().point[0];
        // a straight quartic's hull is its segment, widened only by the outward rounding
        assert!(b.lo <= 0.0 && b.hi >= 1.0, "{b:?}");
        assert!(b.lo > -1e-12 && b.hi < 1.0 + 1e-12, "{b:?}");
    }

    /// The points' box alone is the full hull's point box bit for bit, on a polynomial and a
    /// rational curve, over wide ranges, ranges across knots and runs of whole spans, and
    /// ranges narrower than a 1024th of their span (where the derivative takes the
    /// direction's blossoms), in two and three dimensions.
    #[test]
    fn the_point_box_alone_is_the_hulls_bit_for_bit() {
        fn same<const D: usize>(c: &NurbsCurve<D>) {
            let ranges = [
                (0.0, 1.0),
                (0.1, 0.7),
                (0.2, 0.9),
                (0.35, 0.45),
                (0.6, 0.61),
                (0.4, 0.4 + 1e-5),
                (0.3, 0.3 + 3e-13),
                (0.123_456, 0.123_457),
                (-0.05, 0.02),
                (0.97, 1.04),
            ];
            for (a, b) in ranges {
                let want = hull(c, a, b).map(|h| h.point);
                let got = hull_point(c, a, b);
                let bits =
                    |x: Option<[Ivl; D]>| x.map(|p| p.map(|i| (i.lo.to_bits(), i.hi.to_bits())));
                assert_eq!(bits(got), bits(want), "{a} {b}");
                assert!(got.is_some() || a < 0.0 || b > 1.0, "{a} {b}");
            }
        }
        let kv = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.4, 0.5, 0.8, 1.0, 1.0, 1.0, 1.0],
        )
        .unwrap();
        let pts2 = vec![
            [0.0, 0.0],
            [1.0, 3.0],
            [2.0, -1.0],
            [4.0, 2.0],
            [5.0, 0.0],
            [6.5, 1.5],
            [7.0, -2.0],
            [9.0, 0.5],
        ];
        let pts3: Vec<[f64; 3]> = pts2
            .iter()
            .enumerate()
            .map(|(i, p)| [p[0], p[1], 0.3 * i as f64 - 1.0])
            .collect();
        let w = vec![1.0, 2.5, 0.7, 1.0, 1.3, 0.9, 2.0, 1.0];
        same(&NurbsCurve::<2>::new(kv.clone(), pts2.clone(), None).unwrap());
        same(&NurbsCurve::<2>::new(kv.clone(), pts2, Some(w.clone())).unwrap());
        same(&NurbsCurve::<3>::new(kv.clone(), pts3.clone(), None).unwrap());
        same(&NurbsCurve::<3>::new(kv, pts3, Some(w)).unwrap());
    }

    /// A uniform weight scale is a free factor: a 2-D and a 3-D rational cubic at weight
    /// 1e-300 and 1e300 have the same hull boxes (points and derivatives) as at weight 1.
    #[test]
    fn a_uniform_weight_scale_leaves_the_hull_alone() {
        fn same<const D: usize>(pts: &[[f64; D]]) {
            let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let base = |s: f64| {
                let w = vec![s * 1.0, s * 2.5, s * 0.7, s * 1.0];
                NurbsCurve::<D>::new(kv.clone(), pts.to_vec(), Some(w)).unwrap()
            };
            let want = hull(&base(1.0), 0.1, 0.8).unwrap();
            for s in [1e-300, 1e300] {
                let h = hull(&base(s), 0.1, 0.8).unwrap();
                for k in 0..D {
                    for (a, b) in [(h.point[k], want.point[k]), (h.d[k], want.d[k])] {
                        let tol = 1e-9 * (1.0 + b.lo.abs().max(b.hi.abs()));
                        assert!(
                            (a.lo - b.lo).abs() < tol && (a.hi - b.hi).abs() < tol,
                            "{s:e} {a:?} {b:?}"
                        );
                    }
                }
            }
        }
        same::<2>(&[[0.0, 0.0], [1.0, 3.0], [2.0, -1.0], [4.0, 2.0]]);
        same::<3>(&[
            [0.0, 0.0, 1.0],
            [1.0, 3.0, 0.0],
            [2.0, -1.0, 2.0],
            [4.0, 2.0, 5.0],
        ]);
    }

    /// A range of a few ulps against a knot (where a cut lands next to one) keeps a
    /// derivative box as tight as the curve's derivative there, holding it: by the
    /// direction's blossom, not a difference of points over the range's width.
    #[test]
    fn an_ulp_range_keeps_a_tight_derivative() {
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0], [1.0, 3.0], [2.0, -1.0], [4.0, 2.0], [5.0, 0.0]];
        let cubic = NurbsCurve::<2>::new(kv.clone(), pts.clone(), None).unwrap();
        let rational = NurbsCurve::<2>::new(kv, pts, Some(vec![1.0, 2.0, 0.5, 1.5, 1.0])).unwrap();
        for c in [&cubic, &rational] {
            for (a, b) in [
                (0.4 - 4.0 * f64::EPSILON, 0.4),
                (0.4, 0.4 + 4.0 * f64::EPSILON),
            ] {
                let h = hull(c, a, b).unwrap();
                let (_, [dv]) = c.jet::<1>(0.4, Approach::Above).unwrap();
                for k in 0..2 {
                    let tol = 1e-9 * (1.0 + dv[k].abs());
                    assert!(
                        h.d[k].lo - tol <= dv[k] && dv[k] <= h.d[k].hi + tol,
                        "{a} {k}"
                    );
                    assert!(h.d[k].hi - h.d[k].lo < 1e-6, "{a} {k} {:?}", h.d[k]);
                }
            }
        }
    }

    /// The derivative does not depend on where the curve sits: a rational quarter circle of
    /// radius 1 moved 1e6 out keeps a derivative box as tight as at the origin (to its
    /// rounding there) and holds the true derivative, sampled. Taken about the world
    /// origin, the box grew with the distance (research 74 §89: about ±7e5 for a speed of
    /// 1.4).
    #[test]
    fn a_far_rational_arc_keeps_a_tight_derivative() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let arc = |o: f64| {
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            NurbsCurve::<3>::new(
                kv,
                vec![[o + 1.0, o, o], [o + 1.0, o + 1.0, o], [o, o + 1.0, o]],
                Some(vec![1.0, s, 1.0]),
            )
            .unwrap()
        };
        let (near, far) = (arc(0.0), arc(1e6));
        for (a, b) in [(0.1, 0.7), (0.35, 0.45), (0.6, 0.6 + 1e-6)] {
            let (hn, hf) = (hull(&near, a, b).unwrap(), hull(&far, a, b).unwrap());
            for k in 0..3 {
                let (wn, wf) = (hn.d[k].hi - hn.d[k].lo, hf.d[k].hi - hf.d[k].lo);
                assert!(wf <= wn + 1e-9, "{a} {b} {k}: far {wf:e} near {wn:e}");
            }
            for i in 0..=16 {
                let t = a + (b - a) * f64::from(i) / 16.0;
                let (_, [dv]) = far.jet::<1>(t, Approach::Above).unwrap();
                for k in 0..3 {
                    let tol = 1e-9 * (1.0 + dv[k].abs());
                    assert!(
                        hf.d[k].lo - tol <= dv[k] && dv[k] <= hf.d[k].hi + tol,
                        "{a} {b} {t} {k}"
                    );
                }
            }
        }
    }

    /// A weight at zero has no hull; an empty or reversed range has none either.
    #[test]
    fn no_hull_without_positive_weights_or_a_range() {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::<2>::new(
            kv,
            vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            Some(vec![1.0, -0.5, 1.0]),
        );
        if let Ok(c) = c {
            assert!(hull(&c, 0.0, 1.0).is_none());
        }
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let line = NurbsCurve::<2>::new(kv, vec![[0.0, 0.0], [1.0, 1.0]], None).unwrap();
        assert!(hull(&line, 0.5, 0.5).is_none());
        assert!(hull(&line, 0.6, 0.5).is_none());
        assert!(hull(&line, 0.0, f64::INFINITY).is_none());
    }

    /// A cubic on uneven knots, one of them double: each order's box holds every sampled
    /// derivative of that order over each range (both sides of a knot), the fourth is zero,
    /// and past the domain, a range wholly past an end too, the boxes hold the end pieces
    /// continued.
    #[test]
    fn the_derivative_boxes_hold_the_derivatives() {
        let kv = KnotVector::new(
            3,
            vec![
                0.0, 0.0, 0.0, 0.0, 0.1, 0.25, 0.25, 0.6, 0.65, 1.0, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        let pts = vec![
            [0.0, 0.0],
            [1.0, 3.0],
            [2.0, -1.0],
            [4.0, 2.0],
            [5.0, 0.0],
            [3.0, -2.0],
            [6.0, 1.0],
            [7.0, 4.0],
            [8.0, 0.0],
        ];
        let c = NurbsCurve::<2>::new(kv, pts, None).unwrap();
        for (a, b) in [
            (0.0, 1.0),
            (0.05, 0.3),
            (0.2, 0.62),
            (0.61, 0.64),
            (0.7, 0.71),
        ] {
            let d = derivatives::<2, 4>(&c, a, b, NO_SEED).unwrap();
            for i in 0..=200 {
                let t = a + (b - a) * f64::from(i) / 200.0;
                for side in [Approach::Above, Approach::Below] {
                    let (_, dv) = c.jet::<3>(t, side).unwrap();
                    for (k, row) in dv.iter().enumerate() {
                        for (x, &v) in row.iter().enumerate() {
                            let bx = d[k][x];
                            let slack = 1e-9 * (1.0 + v.abs());
                            assert!(
                                bx.lo - slack <= v && v <= bx.hi + slack,
                                "{a} {b} {t} order {} axis {x}: {v} not in {bx:?}",
                                k + 1
                            );
                        }
                    }
                }
            }
            assert!(d[3].iter().all(|x| x.lo == 0.0 && x.hi == 0.0));
        }
        // past the ends, the end pieces continued; a range wholly past an end only by
        // `derivatives_continued`, and only within the domain's length of it (row PF1756)
        for (a, b, wholly) in [
            (-0.1, 0.05, false),
            (0.9, 1.2, false),
            (1.1, 1.5, true),
            (-0.3, -0.1, true),
        ] {
            let d = if wholly {
                assert!(derivatives::<2, 3>(&c, a, b, NO_SEED).is_none());
                derivatives_continued::<2, 3>(&c, a, b, NO_SEED).unwrap()
            } else {
                derivatives::<2, 3>(&c, a, b, NO_SEED).unwrap()
            };
            for i in 0..=200 {
                let t = a + (b - a) * f64::from(i) / 200.0;
                let (_, dv) = c.jet::<3>(t, Approach::Above).unwrap();
                for (k, row) in dv.iter().enumerate() {
                    for (x, &v) in row.iter().enumerate() {
                        let slack = 1e-9 * (1.0 + v.abs());
                        let bx = d[k][x];
                        assert!(bx.lo - slack <= v && v <= bx.hi + slack, "{t} {k} {x}");
                    }
                }
            }
        }
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let quarter = NurbsCurve::<2>::new(
            kv,
            vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            Some(vec![1.0, s, 1.0]),
        )
        .unwrap();
        for (a, b) in [(2.1, 2.5), (-1.3, -0.1)] {
            assert!(derivatives::<2, 2>(&c, a, b, NO_SEED).is_none());
            assert!(derivatives_continued::<2, 2>(&c, a, b, NO_SEED).is_none());
        }
        let seed = hull(&quarter, 0.2, 0.5).unwrap();
        assert!(derivatives::<2, 2>(&quarter, 0.2, 0.5, (seed.point, seed.d)).is_some());
    }

    /// A span shorter than the 1e-300 an interval difference is widened by is still a span: its
    /// second derivative, `2^1001` here, is not left out of the boxes.
    #[test]
    fn the_derivative_boxes_keep_a_span_shorter_than_the_rounding() {
        let gap = f64::from_bits((1023 - 1000) << 52);
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, gap, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [2.0, 0.0]];
        let c = NurbsCurve::<2>::new(kv, pts, None).unwrap();
        let exact = 2.0 / gap;
        let boxes = derivatives::<2, 2>(&c, 0.0, 1.0, NO_SEED);
        assert!(
            boxes.is_none_or(|[_, d2]| d2[0].lo <= exact && exact <= d2[0].hi),
            "{exact:e} not in {boxes:?}"
        );
    }

    /// The same curve for first spans of `2^-900` to `2^-1074`, with and without weights, over the
    /// whole domain, the short span alone, and on past the start: its second derivative there is
    /// `2^(e + 1)`, past the largest double from `2^-1023` on. A box is given for every span the
    /// widening leaves above zero, and none for the others, where the quotient is the whole line.
    #[test]
    fn the_second_derivative_over_a_short_span_is_held_or_not_told() {
        for e in [900_u32, 990, 996, 997, 1000, 1022, 1023, 1074] {
            // 2^-e, a subnormal number past 2^-1022
            let bits = if e < 1023 {
                u64::from(1023 - e) << 52
            } else {
                1 << (1074 - e)
            };
            let gap = f64::from_bits(bits);
            let exact = 2.0 / gap;
            let pts = vec![[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [2.0, 0.0]];
            for weights in [None, Some(vec![1.0; 4]), Some(vec![0.25; 4])] {
                let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, gap, 1.0, 1.0, 1.0]).unwrap();
                let c = NurbsCurve::<2>::new(kv, pts.clone(), weights).unwrap();
                for (a, b) in [(0.0, 1.0), (0.0, gap), (-gap, gap)] {
                    let whole = ([Ivl::whole(); 2], [Ivl::whole(); 2]);
                    let boxes = derivatives::<2, 2>(&c, a, b, whole);
                    if e < 997 && c.weights().is_none() {
                        assert!(boxes.is_some(), "2^-{e} {a:e} {b:e}");
                    }
                    if e >= 997 {
                        assert!(boxes.is_none(), "2^-{e} {a:e} {b:e}: {boxes:?}");
                    }
                    if let Some([_, d2]) = boxes {
                        assert!(holds(d2[0], exact), "2^-{e} {a:e} {b:e}: {d2:?}");
                    }
                }
            }
        }
    }

    /// Rational curves (row `PF992`): a quarter circle, a short quartic piece of weights
    /// near 11 (as cut from a longer arc), and a cubic of two spans. Over ranges of several
    /// widths, inside and past the domain (wholly past an end too, by
    /// [`derivatives_continued`]), each order's box holds the sampled derivatives;
    /// and over a range a 14th of the quartic's span its 4th-order box is narrower than the
    /// interval evaluator's.
    #[test]
    fn rational_derivative_boxes_hold_the_derivatives() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let quarter = NurbsCurve::<2>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            Some(vec![1.0, s, 1.0]),
        )
        .unwrap();
        let (l, h) = (-s, -0.5626);
        let quartic = NurbsCurve::<2>::new(
            KnotVector::new(4, vec![l, l, l, l, l, h, h, h, h, h]).unwrap(),
            vec![[4.0, 6.0], [4.3, 6.6], [4.5, 7.2], [4.8, 7.7], [4.94, 8.18]],
            Some(vec![12.5, 11.989, 11.583, 11.259, 11.002]),
        )
        .unwrap();
        let cubic = NurbsCurve::<2>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 3.0], [2.0, -1.0], [4.0, 2.0], [5.0, 0.0]],
            Some(vec![1.0, 0.5, 2.0, 0.8, 1.0]),
        )
        .unwrap();
        for c in [&quarter, &quartic, &cubic] {
            let (lo, hi) = c.knot_vector().ends();
            let len = hi - lo;
            for (fa, fb) in [
                (0.5_f64, 1.0_f64),
                (0.3, 0.2),
                (0.45, 0.07),
                (0.6, 0.01),
                (0.42, 1e-4),
                (0.0, 0.05),
                (1.0, 0.04),
            ]
            .map(|(m, w)| ((m - 0.5 * w).max(-0.02), (m + 0.5 * w).min(1.02)))
            .into_iter()
            // wholly past an end (row PF1756)
            .chain([(1.005, 1.03), (-0.04, -0.01)])
            {
                let (a, b) = (lo + len * fa, lo + len * fb);
                let seed = hull(c, a, b).unwrap();
                let seed = (seed.point, seed.d);
                // inside the domain the two agree; wholly past it only the continued one reads
                let plain = derivatives::<2, 5>(c, a, b, seed);
                let d = derivatives_continued::<2, 5>(c, a, b, seed).unwrap();
                assert_eq!(plain.is_none(), b <= lo || a >= hi);
                assert!(plain.is_none_or(|p| p == d));
                for i in 0..=200 {
                    let t = a + (b - a) * f64::from(i) / 200.0;
                    for side in [Approach::Above, Approach::Below] {
                        let (_, dv) = c.jet::<5>(t, side).unwrap();
                        for (k, row) in dv.iter().enumerate() {
                            for (x, &v) in row.iter().enumerate() {
                                let bx = d[k][x];
                                let slack = 1e-9 * (1.0 + v.abs());
                                assert!(
                                    bx.lo - slack <= v && v <= bx.hi + slack,
                                    "{a} {b} {t} order {} axis {x}: {v} not in {bx:?}",
                                    k + 1
                                );
                            }
                        }
                    }
                }
            }
        }
        let (a, b) = (-0.635, -0.625);
        let seed = hull(&quartic, a, b).unwrap();
        let d = derivatives::<2, 4>(&quartic, a, b, (seed.point, seed.d)).unwrap();
        let (_, e) = quartic.jet_over::<Ivl, 4>(Ivl::new(a, b), Approach::Above);
        for x in 0..2 {
            let (ours, theirs) = (d[3][x], e[3][x]);
            assert!(
                ours.hi - ours.lo < 0.01 * (theirs.hi - theirs.lo),
                "{ours:?} against {theirs:?}"
            );
        }
        // a weight box that reaches zero has no quotient
        let dipping = NurbsCurve::<2>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            Some(vec![1.0, -0.2, 1.0]),
        );
        if let Ok(c) = dipping {
            let seed = ([Ivl::whole(); 2], [Ivl::whole(); 2]);
            assert!(derivatives::<2, 2>(&c, 0.2, 0.5, seed).is_none());
        }
    }

    /// The blossoms of the first form of this function, one full de Boor triangle per
    /// blossom (no row shared), for a curve whose weights need no scale.
    fn each_triangle<const D: usize>(
        curve: &NurbsCurve<D>,
        s: usize,
        a: f64,
        b: f64,
        derivative: bool,
    ) -> Vec<Homog<D>> {
        let p = curve.degree();
        let knots = curve.knots();
        let first = s - p;
        let (count, lead) = if derivative { (p, 1) } else { (p + 1, 0) };
        let mut out = Vec::new();
        for j in 0..count {
            let mut d: Vec<Homog<D>> = (0..=p)
                .map(|i| {
                    let k = first + i;
                    match curve.weights() {
                        Some(w) => Homog {
                            p: curve.weighted_points().unwrap()[k].map(Ivl::from),
                            w: Ivl::from(w[k]),
                        },
                        None => Homog {
                            p: curve.points()[k].map(Ivl::from),
                            w: Ivl::from(1.0),
                        },
                    }
                })
                .collect();
            for r in 1..=p {
                let u = Ivl::from(if r > p - j { b } else { a });
                for i in (r..=p).rev() {
                    let span = Ivl::from(knots[s + 1 + i - r]) - Ivl::from(knots[first + i]);
                    let (alpha, beta) = if r <= lead {
                        let inv = Ivl::from(1.0) / span;
                        (inv, -inv)
                    } else {
                        (
                            (u - Ivl::from(knots[first + i])) / span,
                            (Ivl::from(knots[s + 1 + i - r]) - u) / span,
                        )
                    };
                    d[i] = d[i - 1].lerp(d[i], alpha, beta);
                }
            }
            out.push(d[p]);
        }
        out
    }

    /// Factors used again, and the line's short way, give the bounds of a triangle per blossom
    /// bit for bit: every degree to nine and the highest, in the plane and in space, with and
    /// without weights, over knots repeated any number of times on either side of the span, over
    /// a net with no repeated knot at all (a periodic curve's), and at a zero knot of both signs.
    #[test]
    fn reused_factors_equal_a_triangle_per_blossom() {
        fn check<const D: usize>(p: usize, knots: &[f64], s: usize) -> usize {
            let n = knots.len() - p - 1;
            let pts: Vec<[f64; D]> = (0..n)
                .map(|i| core::array::from_fn(|j| ((7 * i + 3 * j) % 11) as f64 * 0.31 - 1.0))
                .collect();
            let ws = (0..n).map(|i| 1.0 + 0.19 * (i % 5) as f64).collect();
            let bits = |h: &Homog<D>| {
                let x = h.p.iter().chain([&h.w]);
                x.flat_map(|x| [x.lo.to_bits(), x.hi.to_bits()])
                    .collect::<Vec<_>>()
            };
            let (l, r) = (knots[s], knots[s + 1]);
            let at = |t: f64| l + (r - l) * t;
            let mut seen = 0;
            for weights in [None, Some(ws)] {
                let kv = KnotVector::new(p, knots.to_vec()).unwrap();
                let c = NurbsCurve::<D>::new(kv, pts.clone(), weights).unwrap();
                for (a, b) in [
                    (l, r),
                    (l, at(0.3)),
                    (at(0.7), r),
                    (at(0.2), at(0.9)),
                    (at(0.4), at(0.4).next_up()),
                ] {
                    for derivative in [false, true] {
                        let got = blossoms(&c, s, a, b, None, derivative).unwrap();
                        let want = each_triangle(&c, s, a, b, derivative);
                        assert_eq!(got.len(), want.len());
                        for (g, w) in got.iter().zip(&want) {
                            assert_eq!(
                                bits(g),
                                bits(w),
                                "degree {p} {knots:?} span {s} [{a}, {b}] derivative {derivative}"
                            );
                            seen += 1;
                        }
                    }
                }
            }
            seen
        }
        let both = |p, knots: &[f64], s| check::<2>(p, knots, s) + check::<3>(p, knots, s);
        let mut seen = 0;
        for p in (1..=9).chain([MAX_DEGREE]) {
            let some = |m: usize| p <= 9 || m == 1 || m + 1 >= p;
            for left in (1..=p).filter(|&m| some(m)) {
                for right in (1..=p).filter(|&m| some(m)) {
                    let mut knots = vec![-0.7; p + 1];
                    knots.extend(core::iter::repeat_n(0.1, left));
                    knots.extend(core::iter::repeat_n(0.43, right));
                    knots.extend(vec![1.9; p + 1]);
                    seen += both(p, &knots, p + left);
                }
            }
            let single: Vec<f64> = (0..2 * p + 4).map(|i| 0.37 * i as f64).collect();
            seen += both(p, &single, p + 1);
            let mut signed = vec![-0.0; p + 1];
            signed[p] = 0.0;
            signed.extend(vec![1.0; p + 1]);
            seen += both(p, &signed, p);
        }
        assert!(seen > 50_000, "{seen}");
    }

    /// Sharing the triangle at `a` across blossoms runs the same interval operations on
    /// the same operands as one triangle per blossom: every bound of every blossom (points
    /// and hodograph, polynomial and rational) is bit for bit the same.
    #[test]
    fn shared_rows_equal_a_triangle_per_blossom() {
        let bits = |h: &Homog<2>| {
            let mut v: Vec<u64> =
                h.p.iter()
                    .flat_map(|x| [x.lo, x.hi])
                    .map(f64::to_bits)
                    .collect();
            v.extend([h.w.lo.to_bits(), h.w.hi.to_bits()]);
            v
        };
        let check = |c: &NurbsCurve<2>, s, a, b| {
            for derivative in [false, true] {
                let got = blossoms(c, s, a, b, None, derivative).unwrap();
                let want = each_triangle(c, s, a, b, derivative);
                assert_eq!(got.len(), want.len());
                for (g, w) in got.iter().zip(&want) {
                    assert_eq!(
                        bits(g),
                        bits(w),
                        "span {s} [{a}, {b}] derivative {derivative}"
                    );
                }
            }
        };
        let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0], [1.0, 3.0], [2.0, -1.0], [4.0, 2.0], [5.0, 0.0]];
        let poly = NurbsCurve::<2>::new(kv(), pts.clone(), None).unwrap();
        let rational =
            NurbsCurve::<2>::new(kv(), pts, Some(vec![1.0, 1.5, 0.7, 1.2, 1.9])).unwrap();
        for c in [&poly, &rational] {
            for (s, a, b) in [
                (3, 0.05, 0.31),
                (3, 0.1, 0.4),
                (4, 0.4, 0.9),
                (4, 0.45, 0.4500001),
            ] {
                check(c, s, a, b);
            }
        }
        // Repeated interior knots share the final interval in earlier rows too.
        for multiplicity in [2, 3] {
            let mut knots = vec![0.0; 4];
            knots.extend(std::iter::repeat_n(0.5, multiplicity));
            knots.extend([1.0; 4]);
            let n = 4 + multiplicity;
            let ws = (0..n).map(|i| 1.0 + 0.1 * i as f64).collect();
            for weights in [None, Some(ws)] {
                let pts = (0..n).map(|i| [i as f64, (i % 3) as f64]).collect();
                let c = NurbsCurve::new(KnotVector::new(3, knots.clone()).unwrap(), pts, weights)
                    .unwrap();
                check(&c, 3, 0.05, 0.5);
                check(&c, 3 + multiplicity, 0.5, 0.97);
            }
        }
        // The shortest hodograph (one point) and the longest live row.
        for p in [1, MAX_DEGREE] {
            let mut knots = vec![0.0; p + 1];
            knots.extend(std::iter::repeat_n(1.0, p + 1));
            let pts = (0..=p).map(|i| [i as f64, (i % 3) as f64]).collect();
            let c = NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts, None).unwrap();
            check(&c, p, 0.125, 0.875);
        }
    }
}
