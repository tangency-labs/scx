// Written for solidcorex. Apache-2.0.
//! The offset of a planar polynomial B-spline as one compact quintic B-spline on the curve's
//! own parameter, with a certified bound on its distance from the exact offset (the pin's
//! `nurbs::planar_offset`, #27558). [`super::OffsetMethod::Hermite`] runs it from
//! [`Curve::planar_offset_by`](crate::Curve::planar_offset_by). The blend's closed-form round
//! between a plane and an extruded wall uses it too, for its plane row and to prove that row
//! again ([`certify_offset_piece`]).
//!
//! The work is done in the plane's own coordinates, `[x, y]`. The offset of `B(t)` by `d` is
//! `O(t) = B(t) + d n(t)`, where `n` is the unit normal to the right of `B'`, `(y', -x') / |B'|`.
//! `O` is not polynomial, so it is fitted. Each span gets one quintic Hermite piece through
//! `O`, `O'` and `O''` at the span's ends. A span is halved only where its piece is not
//! proved within the tolerance. The error of a quintic piece falls with the sixth power of
//! the span, a cubic's with the fourth, so it needs about three times fewer spans at part
//! tolerances. The pieces join with one derivative (each inner break is a knot four times),
//! so the fit is one clamped quintic B-spline. It is then refitted on fewer of its knots by
//! [`scx_nurbs::fit::fit_shared_knots`]. Every knot of `B` is held four times there,
//! because `O` is at most once differentiable at a cubic's knot (`O''` takes `B'''`).
//!
//! **A knot where `B` is not twice differentiable** (row `PF2635`). `O' = B' (1 + d kappa)`
//! takes `B''` through the curvature, so where `B` is tangent-continuous (C1, or only G1)
//! but its curvature jumps, `O'` jumps in length at the knot: `O` is only tangent-continuous
//! there, and two Hermite pieces joined with one derivative are off by the jump. Dropping the
//! joint point `P` puts the B-spline's point there at `J = (h_r L4 + h_l R1) / (h_l + h_r)`,
//! from the two pieces' inner neighbours `L4 = P - h_l O'_l / 5` and `R1 = P + h_r O'_r / 5`;
//! the B-spline is then the one with `P` kept (the knot five times) plus `(J - P) N(t)` for a
//! basis function `0 <= N <= 1`, so it moves by at most `|J - P|`. A joint is dropped only
//! where that move and the two pieces' proved bounds stay within the tolerance; elsewhere `P`
//! is kept and the knot is five times (the pieces meet in a point, tangent but of two
//! speeds). Where `O` is once differentiable `J - P` is rounding, so the joint drops as before.
//! The refit holds such a knot as often as the dense fit has it. The pin's
//! `hermite_offset` drops every joint, so it has no fit of such a profile.
//!
//! # The certificate
//!
//! Take a piece `F` and the profile `B` on the same span. Write `D = F - B`, `p = D x B'`,
//! `q = D . B'` and `s = |B'|^2`; all are polynomials. Then
//! `|F - O| = sqrt((p / sqrt(s) - d)^2 + q^2 / s)`. Where `p d >= 0`, `|p / sqrt(s) - d| <= max|p^2 - d^2 s| / (min s |d|)`, and
//! `|q| / sqrt(s) <= max|q| / sqrt(min s)`. Each max and min is taken over the Bernstein
//! coefficients on the span (the convex hull property). A span whose bound is too coarse is
//! split in two (de Casteljau) and bounded again: an adaptive refinement by the stated bound,
//! not a retry. Each bound is grown by the pin's relative rounding allowance [`ROUNDING`].
//!
//! The same polynomials prove the offset regular. `O' = B' (1 + d c / |B'|^3)` with
//! `c = B' x B''`, so `O` runs the way `B` does while that factor stays positive. A fit is
//! refused unless the factor is proved at least [`MIN_SPEED_RATIO`] everywhere. That is what the
//! fit asks, not where the offset folds: it folds, and is not one curve, where the factor reaches
//! zero (the distance passes a radius of curvature on the concave side). The distance bound does
//! not use the factor: a caller that has proved the offset regular itself says so
//! ([`Regular::Known`]) and has a fit right up to the fold. How the fit turns there is not in
//! that bound; [`turns_no_tighter`] proves it of the stored fit itself, from its derivatives in
//! outward rounding: halving rounded positions can lose a turn altogether.
//!
//! | solidcore at the pin (`nurbs::planar_offset`) | here |
//! |---|---|
//! | `PlanarSpline`, `ProfilePiece`, `bezier_pieces`, `blossom`, `bezier_blossom` | a [`NurbsCurve<2>`], [`Piece`], [`pieces`] (over [`scx_nurbs::bezier::bezier_spans`]) |
//! | `profile_on_knots` | [`NurbsCurve::embed`] (exact operators: elevation and knot insertion) |
//! | `binom`, `product`, `elevate`, `elevate_points`, `split_points`, `restrict` | [`scx_nurbs::bezier`]'s `product_matrix`, `elevate`, `split`; [`restrict`] |
//! | `coeff_min`, `coeff_max_abs`, `sub`, `scale`, `hodograph`, `xs`, `ys`, `cross_poly`, `dot_poly` | the same, private |
//! | `piece_bound`, `certify_offset_piece` | [`certify_offset_piece`] |
//! | `offset_jet`, `hermite`, `hermite_offset` | the same, private |
//! | `fit_planar_offset`, `coarsened`, `coarsened_at` | [`fit_offset`] |
//! | `split_profile_at` | [`split_at`] |
//! | `None` | [`Refusal`], by name |

use scx_num::budget::{Budget, Exhausted};
use scx_num::de_casteljau::part_by;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_nurbs::bezier::{
    HomogeneousSpan, bezier_spans_paid, binomial, elevate, product_matrix, split,
};
use scx_nurbs::fit::{HeldKnot, fit_shared_knots};
use scx_nurbs::{KnotVector, NurbsCurve};

/// A point in the plane's own coordinates.
pub type P2 = [f64; 2];

/// The least `|O'| / |B'|` a fitted offset may have anywhere (the pin's `MIN_SPEED_RATIO`).
pub const MIN_SPEED_RATIO: f64 = 0.1;

/// How a fit knows that the offset runs the way the profile does (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Regular {
    /// Proved with the fit: its speed is at least [`MIN_SPEED_RATIO`] of the profile's.
    Prove,
    /// The caller has proved it, down to any speed above zero: only the distance is proved here,
    /// which does not need it (row `PF7924`: a drafted wall short of its fold by its own check).
    Known,
}

/// The most spans a fit may have (the pin's `MAX_OFFSET_SPANS`).
pub const MAX_OFFSET_SPANS: usize = 1024;

/// How many times a span's bound is split at most when a finished fit is proved (the pin's
/// `MAX_BOUND_SPLITS`).
const MAX_BOUND_SPLITS: u32 = 6;

/// How many times a candidate Hermite span's bound is split before the span itself is
/// halved (the pin's `SEARCH_SPLITS`): halving the span is the cheaper way down while its
/// true error is over.
const SEARCH_SPLITS: u32 = 2;

/// The relative rounding allowance on every bound formed from Bernstein coefficients (the
/// pin's `ROUNDING`): far above the error of the few products and sums that form them.
pub const ROUNDING: f64 = 1.0e-12;

/// The degree of a fitted offset (the pin's `FIT_DEGREE`).
pub const FIT_DEGREE: usize = 5;

/// The share of the tolerance the Hermite pieces take (the pin's `DENSE_SHARE`); the refit
/// gets the rest, and is proved against the exact offset again, whole.
const DENSE_SHARE: f64 = 0.4;

/// The shares of what the dense fit leaves that the refit tries as its budget against the
/// dense fit (the pin's `COARSE_SHARES`; a pin retry, RD80).
const COARSE_SHARES: [f64; 2] = [1.0, 0.5];

/// One Bezier piece of a planar polynomial B-spline over `[a, b]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The span's start.
    pub a: f64,
    /// The span's end.
    pub b: f64,
    /// Its Bezier control points (degree + 1 of them).
    pub cps: Vec<P2>,
}

/// A fitted offset ([`fit_offset`]).
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetFit {
    /// The offset, a clamped polynomial B-spline of [`FIT_DEGREE`] on the profile's
    /// parameter, every knot of the profile among its knots.
    pub curve: NurbsCurve<2>,
    /// Proved: `|F(t) - O(t)| <= bound` for every `t` of the domain.
    pub bound: f64,
    /// Whether the refit took its second, smaller budget ([`COARSE_SHARES`]) or the dense
    /// fit was kept after the refit was not proved: the pin's retry (RD80), owing
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry).
    pub retried: bool,
}

/// Why a planar offset has no quintic fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Refusal {
    /// The profile is not a clamped polynomial B-spline, or a span has no length.
    Profile,
    /// The offset folds, or the profile's speed vanishes, within a span: no fit is proved
    /// regular ([`MIN_SPEED_RATIO`]).
    Folds,
    /// The fit needs more than [`MAX_OFFSET_SPANS`] spans.
    Spans,
    /// The stored fit was not proved within the tolerance.
    NotProved,
}

impl Refusal {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Profile => "offset_hermite_profile",
            Self::Folds => "offset_hermite_folds",
            Self::Spans => "offset_hermite_spans",
            Self::NotProved => "offset_hermite_not_proved",
        }
    }
}

/// Why [`fit_offset`] stopped: a refusal by name, or the budget.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NoFit {
    /// No fit (by name).
    Refused(Refusal),
    /// The budget ran out.
    Exhausted(Exhausted),
}

impl From<Exhausted> for NoFit {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

/// The Bezier pieces of a clamped polynomial B-spline over its domain, in order. `None` for a
/// rational curve, one not clamped, or a span of no length.
#[must_use]
pub fn pieces(c: &NurbsCurve<2>) -> Option<Vec<Piece>> {
    let Ok(pieces) = pieces_paid(c, &mut |_| Ok::<_, core::convert::Infallible>(()));
    pieces
}

/// [`pieces`], `pay` asked for the numbers the curve is cut with before it is
/// ([`bezier_spans_paid`]).
///
/// # Errors
///
/// What `pay` answers, at once.
pub fn pieces_paid<E>(
    c: &NurbsCurve<2>,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Option<Vec<Piece>>, E> {
    if c.weights().is_some() {
        return Ok(None);
    }
    Ok(bezier_spans_paid(c, pay)?.and_then(|spans| pieces_of(c, spans)))
}

/// The Bezier spans of `c`, each with its ends.
fn pieces_of(c: &NurbsCurve<2>, spans: Vec<HomogeneousSpan<2>>) -> Option<Vec<Piece>> {
    let mut breaks: Vec<f64> = c.knot_vector().breakpoints().map(|(u, _)| u).collect();
    breaks.dedup();
    if breaks.len() != spans.len() + 1 {
        return None;
    }
    spans
        .into_iter()
        .zip(breaks.windows(2))
        .map(|(span, w)| match *w {
            [a, b] if b > a => Some(Piece {
                a,
                b,
                cps: span.into_iter().map(|(p, _)| p).collect(),
            }),
            _ => None,
        })
        .collect()
}

/// The Bezier `c` restricted to `[t0, t1]` of its own `[0, 1]`, as its own `[0, 1]`; `None`
/// for no points or a parameter not finite.
///
/// Cut at `t0` first ([`part_by`]), and not past the curve's end. [`scx_nurbs::bezier::part`] cuts
/// at `t1` first, which rounds differently, and [`fit_offset`] would take other knots: inside a
/// piece of the profile the second derivative of its Hermite pieces jumps by rounding alone, and
/// the refit raises the knots where it jumps most ([`fit_shared_knots`]).
#[must_use]
pub fn restrict(c: &[P2], t0: f64, t1: f64) -> Option<Vec<P2>> {
    if c.is_empty() || !(t0.is_finite() && t1.is_finite()) {
        return None;
    }
    let t1 = t1.max(t0).min(1.0);
    Some(part_by(c, [t0, t1], |&[ax, ay], &[bx, by], t| {
        [(1.0 - t) * ax + t * bx, (1.0 - t) * ay + t * by]
    }))
}

/// The Bezier `c` raised to `degree` (exact); as it is when already of that degree or more.
fn raised(c: &[P2], degree: usize) -> Option<Vec<P2>> {
    let by = (degree + 1).saturating_sub(c.len());
    if by == 0 {
        return Some(c.to_vec());
    }
    elevate(c, by).ok()
}

fn coeff_min(c: &[f64]) -> f64 {
    c.iter().copied().fold(f64::INFINITY, f64::min)
}

fn coeff_max_abs(c: &[f64]) -> f64 {
    c.iter().copied().fold(0.0, |m, x| m.max(x.abs()))
}

/// The Bernstein coefficients of the product of two polynomials in Bernstein form on the
/// same interval.
fn product(f: &[f64], g: &[f64]) -> Option<Vec<f64>> {
    let (m, n) = (f.len().checked_sub(1)?, g.len().checked_sub(1)?);
    let mat = product_matrix(m, n).ok()?;
    let mut out = vec![0.0; m + n + 1];
    for (k, (o, row)) in out.iter_mut().zip(&mat).enumerate() {
        for (i, (&w, &fi)) in row.iter().zip(f).enumerate() {
            if w != 0.0
                && let Some(&gj) = k.checked_sub(i).and_then(|j| g.get(j))
            {
                *o += w * fi * gj;
            }
        }
    }
    Some(out)
}

/// A Bernstein polynomial raised by `by` degrees (exact).
fn elevate_poly(f: &[f64], by: usize) -> Option<Vec<f64>> {
    if by == 0 {
        return Some(f.to_vec());
    }
    let as1: Vec<[f64; 1]> = f.iter().map(|&x| [x]).collect();
    Some(elevate(&as1, by).ok()?.into_iter().map(|[x]| x).collect())
}

fn sub(f: &[f64], g: &[f64]) -> Vec<f64> {
    f.iter().zip(g).map(|(a, b)| a - b).collect()
}

fn scale(f: &[f64], s: f64) -> Vec<f64> {
    f.iter().map(|a| a * s).collect()
}

/// The hodograph (the derivative in the Bezier's own `[0, 1]`).
fn hodograph(c: &[P2]) -> Vec<P2> {
    let n = c.len().saturating_sub(1) as f64;
    c.windows(2)
        .filter_map(|w| match *w {
            [p, q] => Some([n * (q[0] - p[0]), n * (q[1] - p[1])]),
            _ => None,
        })
        .collect()
}

fn coord(c: &[P2], i: usize) -> Vec<f64> {
    c.iter()
        .map(|p| p.get(i).copied().unwrap_or(f64::NAN))
        .collect()
}

fn cross_poly(a: &[P2], b: &[P2]) -> Option<Vec<f64>> {
    Some(sub(
        &product(&coord(a, 0), &coord(b, 1))?,
        &product(&coord(a, 1), &coord(b, 0))?,
    ))
}

fn dot_poly(a: &[P2], b: &[P2]) -> Option<Vec<f64>> {
    let x = product(&coord(a, 0), &coord(b, 0))?;
    let y = product(&coord(a, 1), &coord(b, 1))?;
    Some(x.iter().zip(&y).map(|(p, q)| p + q).collect())
}

/// A polynomial's coefficients in the Bernstein form, enclosed, each times its binomial: a product
/// is then the plain convolution, by whole numbers alone, and the signs are the coefficients'.
type Scaled = Vec<Ivl>;

/// One span of a curve by its derivatives `C'` and `C''` in the curve's own parameter: their Bezier
/// coefficients over the span, enclosed. Halving halves these. The positions are never halved:
/// far from the origin the rounding of a halved position is more than a short span's turn, and
/// what is differentiated from it need not hold the curve's (row `PF7924`).
pub(super) struct Bends {
    pub(super) d1: Vec<[Ivl; 2]>,
    d2: Vec<[Ivl; 2]>,
}

/// The enclosed combination `(x a + y b) / (a + b)`, the point itself where the other's weight is
/// exactly 0.
fn between(x: [Ivl; 2], a: Ivl, y: [Ivl; 2], b: Ivl) -> [Ivl; 2] {
    let zero = Ivl::from(0.0);
    if b == zero {
        return x;
    }
    if a == zero {
        return y;
    }
    let whole = a.add_ulp(b);
    [0, 1].map(|i: usize| match (x.get(i), y.get(i)) {
        (Some(x), Some(y)) => x.mul_ulp(a).add_ulp(y.mul_ulp(b)).div_ulp(whole),
        _ => Ivl::whole(),
    })
}

/// The derivative's B-spline points on one span: `ctrl` the span's `p + 1` points and `knots` the
/// `2 p` knots about it. Each divisor is at least the span's length.
fn derived(ctrl: &[[Ivl; 2]], knots: &[f64]) -> Vec<[Ivl; 2]> {
    let p = ctrl.len().saturating_sub(1);
    ctrl.windows(2)
        .zip(knots.iter().zip(knots.iter().skip(p)))
        .filter_map(|(w, (&t0, &t1))| {
            let &[x, y] = w else { return None };
            let len = Ivl::from(t1).sub_ulp(Ivl::from(t0));
            let by = |x: Ivl, y: Ivl| Ivl::from(p as f64).mul_ulp(y.sub_ulp(x)).div_ulp(len);
            Some([by(x[0], y[0]), by(x[1], y[1])])
        })
        .collect()
}

/// The Bezier points over the span `[a, b]` of the B-spline points `ctrl` on it, `knots` the `2 p`
/// knots about it: the blossom at `a` and `b` (knot insertion, enclosed).
fn over_span(ctrl: &[[Ivl; 2]], knots: &[f64], a: f64, b: f64) -> Option<Vec<[Ivl; 2]>> {
    let p = ctrl.len().checked_sub(1)?;
    (0..=p)
        .map(|m| {
            let mut d = ctrl.to_vec();
            for r in 1..=p {
                let u = if r <= p - m { a } else { b };
                d = d
                    .windows(2)
                    .enumerate()
                    .map(|(j, w)| {
                        let (&t0, &t1) = (knots.get(j + r - 1)?, knots.get(j + p)?);
                        let &[x, y] = w else { return None };
                        let [to, from] =
                            [(t1, u), (u, t0)].map(|(p, q)| Ivl::from(p).sub_ulp(Ivl::from(q)));
                        Some(between(x, to, y, from))
                    })
                    .collect::<Option<_>>()?;
            }
            d.first().copied()
        })
        .collect()
}

/// The span of `c` that starts at its knot `k`; `None` where the knots there are not `c`'s.
pub(super) fn bends(c: &NurbsCurve<2>, k: usize) -> Option<Bends> {
    let p = c.degree();
    let first = k.checked_sub(p)?;
    let ctrl: Vec<[Ivl; 2]> = c
        .points()
        .get(first..=k)?
        .iter()
        .map(|q| q.map(Ivl::from))
        .collect();
    let knots = c.knots().get(first + 1..=k + p)?;
    let (&a, &b) = (c.knots().get(k)?, c.knots().get(k + 1)?);
    let inner = |t: &[f64]| t.get(1..t.len().saturating_sub(1)).map(<[f64]>::to_vec);
    let q1 = derived(&ctrl, knots);
    let k1 = inner(knots)?;
    let d1 = over_span(&q1, &k1, a, b)?;
    let d2 = if p < 2 {
        vec![[Ivl::from(0.0); 2]]
    } else {
        over_span(&derived(&q1, &k1), &inner(&k1)?, a, b)?
    };
    Some(Bends { d1, d2 })
}

/// The Bezier points `c` over each half of their span, enclosed (de Casteljau at 1/2).
pub(super) fn halved(c: &[[Ivl; 2]]) -> [Vec<[Ivl; 2]>; 2] {
    let half = Ivl::from(0.5);
    let (mut left, mut right) = (Vec::with_capacity(c.len()), Vec::with_capacity(c.len()));
    let mut d = c.to_vec();
    while let (Some(&l), Some(&r)) = (d.first(), d.last()) {
        left.push(l);
        right.push(r);
        d = d
            .windows(2)
            .filter_map(|w| match *w {
                [x, y] => Some([
                    x[0].add_ulp(y[0]).mul_ulp(half),
                    x[1].add_ulp(y[1]).mul_ulp(half),
                ]),
                _ => None,
            })
            .collect();
    }
    right.reverse();
    [left, right]
}

/// The binomials of `degree`; not a number (nothing is proved with it) past the whole doubles.
fn binomials(degree: usize) -> Vec<f64> {
    (0..=degree)
        .map(|i| binomial(degree, i).unwrap_or(f64::NAN))
        .collect()
}

/// The coordinate `i` of the Bezier points `c`, [`Scaled`].
fn scaled(c: &[[Ivl; 2]], i: usize) -> Scaled {
    c.iter()
        .zip(binomials(c.len().saturating_sub(1)))
        .map(|(q, w)| {
            q.get(i)
                .copied()
                .unwrap_or_else(Ivl::whole)
                .mul_ulp(Ivl::from(w))
        })
        .collect()
}

fn convolved(f: &[Ivl], g: &[Ivl]) -> Scaled {
    let mut out = vec![Ivl::from(0.0); (f.len() + g.len()).saturating_sub(1)];
    for (i, &x) in f.iter().enumerate() {
        for (o, &y) in out.iter_mut().skip(i).zip(g) {
            *o = o.add_ulp(x.mul_ulp(y));
        }
    }
    out
}

fn combined(f: &[Ivl], g: &[Ivl], with: fn(Ivl, Ivl) -> Ivl) -> Scaled {
    f.iter().zip(g).map(|(&x, &y)| with(x, y)).collect()
}

/// The most spans and halves the turn proofs of one wall read together ([`near_fold`] and
/// [`turns_no_tighter`] of both its rows): each read is a few hundred products. Reading every span
/// of two generators and two rows on one knot vector of twice [`MAX_OFFSET_SPANS`] once takes
/// 12 of these 32 parts, the rest is for the halves.
pub const MAX_TURN_WORK: usize = 32 * MAX_OFFSET_SPANS;

/// What a turn proof asks at every point of a curve, with `s = |C'|^2` and `c = C' x C''`:
/// `s >= slow`, and `cube s^3 > square c^2` unless `lean c >= 0`.
struct Ask {
    slow: Ivl,
    cube: Ivl,
    square: Ivl,
    lean: Option<f64>,
    /// How often a span is halved at most.
    splits: u32,
}

impl Ask {
    /// Whether it is proved everywhere on `curve`. `more` is asked before each span is prepared and
    /// before each span or half is read, and nothing is proved once it says no.
    fn proved(&self, curve: &NurbsCurve<2>, more: More<'_>) -> bool {
        let p = curve.degree();
        if curve.weights().is_some() || p == 0 {
            return false;
        }
        let ends = curve.knots().windows(2).enumerate();
        ends.skip(p)
            .take(curve.points().len().saturating_sub(p))
            .filter(|(_, w)| matches!(w, [a, b] if a < b))
            .all(|(k, _)| more() && bends(curve, k).is_some_and(|b| self.over(&b, 0, more)))
    }

    /// [`Self::proved`] over one span: by its coefficients, or by those of its halves. A value at
    /// an end that is proved not to be as asked ends it.
    fn over(&self, b: &Bends, depth: u32, more: More<'_>) -> bool {
        if !more() {
            return false;
        }
        let [x1, y1] = [0, 1].map(|i| scaled(&b.d1, i));
        let [x2, y2] = [0, 1].map(|i| scaled(&b.d2, i));
        let s = combined(&convolved(&x1, &x1), &convolved(&y1, &y1), Ivl::add_ulp);
        let c = combined(&convolved(&x1, &y2), &convolved(&y1, &x2), Ivl::sub_ulp);
        let over: Scaled = s
            .iter()
            .zip(binomials(s.len().saturating_sub(1)))
            .map(|(s, w)| s.sub_ulp(self.slow.mul_ulp(Ivl::from(w))))
            .collect();
        let s3 = convolved(&convolved(&s, &s), &s);
        let c2 = convolved(&c, &c);
        // raised to the degree of `s^3`: times the powers of (1 - t) + t
        let raise: Scaled = binomials(s3.len().saturating_sub(c2.len()))
            .into_iter()
            .map(Ivl::from)
            .collect();
        let turn: Scaled = s3
            .iter()
            .zip(convolved(&c2, &raise))
            .map(|(&s3, c2)| self.cube.mul_ulp(s3).sub_ulp(self.square.mul_ulp(c2)))
            .collect();
        let away: Option<Scaled> = self
            .lean
            .map(|d| c.iter().map(|c| c.mul_ulp(Ivl::from(d))).collect());
        // the first and the last coefficient are the values at the ends
        let fails = |over: Option<&Ivl>, turn: Option<&Ivl>, away: Option<Option<&Ivl>>| {
            over.is_none_or(|v| v.hi < 0.0)
                || turn.is_none_or(|v| v.hi <= 0.0)
                    && away.is_none_or(|v| v.is_none_or(|v| v.hi < 0.0))
        };
        let ends = |f: fn(&Scaled) -> Option<&Ivl>| fails(f(&over), f(&turn), away.as_ref().map(f));
        if ends(|p| p.first()) || ends(|p| p.last()) {
            return false;
        }
        let not_below = |p: &Scaled| p.iter().all(|v| v.lo >= 0.0);
        if not_below(&over)
            && (away.as_ref().is_some_and(not_below) || turn.iter().all(|v| v.lo > 0.0))
        {
            return true;
        }
        if depth >= self.splits {
            return false;
        }
        let ([l1, r1], [l2, r2]) = (halved(&b.d1), halved(&b.d2));
        self.over(&Bends { d1: l1, d2: l2 }, depth + 1, more)
            && self.over(&Bends { d1: r1, d2: r2 }, depth + 1, more)
    }
}

/// Asked by a turn proof before each of its reads; `false` ends it, nothing proved.
pub type More<'a> = &'a mut dyn FnMut() -> bool;

/// One of `left`, where there is one: a [`More`] that reads no more than `left`
/// ([`MAX_TURN_WORK`]).
pub fn take_one(left: &mut usize) -> bool {
    left.checked_sub(1).map(|l| *left = l).is_some()
}

fn squared(x: f64) -> Ivl {
    Ivl::from(x).mul_ulp(Ivl::from(x))
}

/// Whether the offset by `d` of `profile` is close to a fold: somewhere its speed is not proved at
/// least [`MIN_SPEED_RATIO`] of the profile's, within the splits a finished fit is proved in and
/// the reads `more` allows. Read from the profile's enclosed derivatives, so `false` is
/// proved of the stored curve.
#[must_use]
pub fn near_fold(profile: &NurbsCurve<2>, d: f64, more: More<'_>) -> bool {
    // 1 + d c / |B'|^3 >= m: at least 1 where d c >= 0, elsewhere (1 - m)^2 s^3 > d^2 c^2
    let kept = Ivl::from(1.0).sub_ulp(Ivl::from(MIN_SPEED_RATIO));
    let ask = Ask {
        slow: Ivl::from(0.0),
        cube: kept.mul_ulp(kept),
        square: squared(d),
        lean: Some(d),
        splits: MAX_BOUND_SPLITS,
    };
    !ask.proved(profile, more)
}

/// Whether the offset by `d` of `profile` is proved to run on everywhere: the profile stops nowhere
/// and the factor `1 + d kappa` of its offset's speed is above zero, however little. Paid and read
/// from the enclosed derivatives as [`near_fold`] is.
pub(super) fn runs_on(profile: &NurbsCurve<2>, d: f64, more: More<'_>) -> bool {
    let ask = |square: Ivl, lean: Option<f64>| Ask {
        slow: Ivl::from(0.0),
        cube: Ivl::from(1.0),
        square,
        lean,
        splits: MAX_TURN_SPLITS,
    };
    // no radius asked: |B'|^6 > 0. The offset is asked with it, as a straight piece's lean is
    // level where it stops too.
    ask(Ivl::from(0.0), None).proved(profile, more)
        && ask(squared(d), Some(d)).proved(profile, more)
}

/// The halvings of a span in which [`turns_no_tighter`] is proved: the least of a radius just
/// above the bound is closed in on quadratically in the length.
const MAX_TURN_SPLITS: u32 = 24;

/// Whether `curve`, as stored, is proved to turn nowhere within the radius `radius` and to run
/// nowhere slower than `speed`: `|C'|^2 >= speed^2` and `|C'|^6 > radius^2 (C' x C'')^2` by the
/// Bernstein coefficients of its derivatives, enclosed from its control points and halved as
/// derivatives, a span halved while they are not all above. `false` where that is not
/// established: for a curve that turns tighter or runs slower, a rational one, or one not proved
/// within [`MAX_TURN_SPLITS`] halvings or the reads `more` allows. A bound on a curve's
/// distance from another says nothing of either.
#[must_use]
pub fn turns_no_tighter(curve: &NurbsCurve<2>, radius: f64, speed: f64, more: More<'_>) -> bool {
    let ask = Ask {
        slow: squared(speed),
        cube: Ivl::from(1.0),
        square: squared(radius),
        lean: None,
        splits: MAX_TURN_SPLITS,
    };
    ask.proved(curve, more)
}

/// The proved bound of `|F - O|` for the profile piece `bz` and the fitted piece `fz`, both
/// on the same span (their own `[0, 1]`), offset `d`, split while over `tol` up to
/// `max_depth`; `None` where `F` is not proved on the offset's side or the offset regular
/// within the splits (the pin's `piece_bound`).
fn piece_bound(
    bz: &[P2],
    fz: &[P2],
    d: f64,
    (tol, known): (f64, Regular),
    depth: u32,
    max_depth: u32,
) -> Option<f64> {
    let try_split = |bz: &[P2], fz: &[P2]| -> Option<f64> {
        if depth >= max_depth.min(MAX_BOUND_SPLITS) {
            return None;
        }
        let (bl, br) = split(bz, 0.5).ok()?;
        let (fl, fr) = split(fz, 0.5).ok()?;
        let l = piece_bound(&bl, &fl, d, (tol, known), depth + 1, max_depth)?;
        let r = piece_bound(&br, &fr, d, (tol, known), depth + 1, max_depth)?;
        Some(l.max(r))
    };
    // the two on one degree: the profile's piece raised to the fit's, or the other way
    let degree = bz.len().max(fz.len()).saturating_sub(1);
    let (bz_e, fz_e) = (raised(bz, degree)?, raised(fz, degree)?);
    let (bz, fz) = (bz_e.as_slice(), fz_e.as_slice());
    let db: Vec<P2> = fz
        .iter()
        .zip(bz)
        .map(|(f, b)| [f[0] - b[0], f[1] - b[1]])
        .collect();
    let b1 = hodograph(bz);
    let b2 = hodograph(&b1);
    let p = cross_poly(&db, &b1)?;
    let q = dot_poly(&db, &b1)?;
    let s = dot_poly(&b1, &b1)?;
    let s_min = coeff_min(&s);
    let s_mag = coeff_max_abs(&s);
    // the offset regular: 1 + d c / |B'|^3 >= MIN_SPEED_RATIO, c = B' x B''. Where d c >= 0
    // it is at least 1; elsewhere (1 - m)^2 s^3 - d^2 c^2 > 0 proves it
    let c = cross_poly(&b1, &b2).unwrap_or_else(|| vec![0.0]);
    let regular = known == Regular::Known || coeff_min(&scale(&c, d)) >= 0.0 || {
        let s3 = product(&product(&s, &s)?, &s)?;
        let c2 = product(&c, &c)?;
        let m = (1.0 - MIN_SPEED_RATIO) * (1.0 - MIN_SPEED_RATIO);
        let lhs = scale(&s3, m);
        let rhs = scale(
            &elevate_poly(&c2, s3.len().saturating_sub(c2.len()))?,
            d * d,
        );
        let h = sub(&lhs, &rhs);
        coeff_min(&h) > ROUNDING * coeff_max_abs(&lhs).max(coeff_max_abs(&rhs))
    };
    // F on the offset's side: p d >= 0
    let side = coeff_min(&scale(&p, d)) >= 0.0;
    if !(regular && side && s_min > ROUNDING * s_mag && s_min > 0.0) {
        return try_split(bz, fz);
    }
    let p2 = product(&p, &p)?;
    let ds = scale(&elevate_poly(&s, p2.len().saturating_sub(s.len()))?, d * d);
    let g = sub(&p2, &ds);
    let g_err = ROUNDING * (coeff_max_abs(&p2) + coeff_max_abs(&ds));
    let normal = (coeff_max_abs(&g) + g_err) / (s_min * d.abs());
    let q_err = ROUNDING * coeff_max_abs(&q).max(f64::MIN_POSITIVE);
    let tangential = (coeff_max_abs(&q) + q_err) / s_min.sqrt();
    let bound = hypot(normal, tangential);
    // a bound over the tolerance may only be the convex hull's slack: the halves' bounds
    // close in on the true error (quadratically in the length), so it is split while over
    if bound > tol
        && let Some(finer) = try_split(bz, fz)
    {
        return Some(finer.min(bound));
    }
    Some(bound)
}

/// The proved bound of `|F - O|` (module docs) for the profile's Bezier piece `bz` and a
/// Bezier `fz` on the same span (their own `[0, 1]`), offset `d`, split while over `tol`, as a
/// fit's pieces are proved (the pin's `certify_offset_piece`). `None` where `F` is not proved
/// on the offset's side or the offset regular within the splits.
#[must_use]
pub fn certify_offset_piece(bz: &[P2], fz: &[P2], d: f64, tol: f64) -> Option<f64> {
    if bz.len() < 2 || fz.len() < 2 || !d.is_finite() || d == 0.0 || tol.is_nan() {
        return None;
    }
    piece_bound(bz, fz, d, (tol, Regular::Prove), 0, MAX_BOUND_SPLITS)
}

/// The exact offset's point and its first two derivatives in `t` at the start (`end` false)
/// or end of the profile piece `bz` on `[a, b]`: `O' = B' k`, `k = 1 + d kappa`,
/// `O'' = B'' k + B' d kappa'`, `kappa = c / |B'|^3`, `c = B' x B''`,
/// `kappa' = (B' x B''') / |B'|^3 - 3 c (B' . B'') / |B'|^5`. `None` where the offset folds
/// there (within [`MIN_SPEED_RATIO`], unless it is known not to) or the speed vanishes.
fn offset_jet(bz: &[P2], [a, b]: [f64; 2], end: bool, d: f64, known: Regular) -> Option<[P2; 3]> {
    let h = b - a;
    let b1 = hodograph(bz);
    let b2 = hodograph(&b1);
    let b3 = hodograph(&b2);
    let pick = |c: &[P2]| {
        if end {
            c.last().copied()
        } else {
            c.first().copied()
        }
    };
    let p = pick(bz)?;
    // a line has no second derivative, a line or a parabola no third: zero
    let (v, w, z) = (
        pick(&b1)?,
        pick(&b2).unwrap_or([0.0, 0.0]),
        pick(&b3).unwrap_or([0.0, 0.0]),
    );
    let (v, w, z) = (
        [v[0] / h, v[1] / h],
        [w[0] / (h * h), w[1] / (h * h)],
        [z[0] / (h * h * h), z[1] / (h * h * h)],
    );
    let s = v[0] * v[0] + v[1] * v[1];
    if s <= 0.0 || !s.is_finite() {
        return None;
    }
    let len = s.sqrt();
    let n = [v[1] / len, -v[0] / len];
    let c = v[0] * w[1] - v[1] * w[0];
    let kappa = c / (s * len);
    let k = 1.0 + d * kappa;
    if k.is_nan() || (known == Regular::Prove && k < MIN_SPEED_RATIO) {
        return None;
    }
    let c1 = v[0] * z[1] - v[1] * z[0];
    let vw = v[0] * w[0] + v[1] * w[1];
    let kappa1 = c1 / (s * len) - 3.0 * c * vw / (s * s * len);
    Some([
        [p[0] + d * n[0], p[1] + d * n[1]],
        [v[0] * k, v[1] * k],
        [w[0] * k + v[0] * d * kappa1, w[1] * k + v[1] * d * kappa1],
    ])
}

/// The quintic Hermite piece through the offset's jets at the ends of `[a, b]`:
/// `P1 = P0 + h/5 O'`, `P2 = P0 + 2h/5 O' + h^2/20 O''`, mirrored at the end.
fn hermite(bz: &[P2], a: f64, b: f64, d: f64, known: Regular) -> Option<Vec<P2>> {
    let [p0, v0, a0] = offset_jet(bz, [a, b], false, d, known)?;
    let [p1, v1, a1] = offset_jet(bz, [a, b], true, d, known)?;
    let h = b - a;
    let (f, g) = (h / 5.0, h * h / 20.0);
    Some(vec![
        p0,
        [p0[0] + f * v0[0], p0[1] + f * v0[1]],
        [
            p0[0] + 2.0 * f * v0[0] + g * a0[0],
            p0[1] + 2.0 * f * v0[1] + g * a0[1],
        ],
        [
            p1[0] - 2.0 * f * v1[0] + g * a1[0],
            p1[1] - 2.0 * f * v1[1] + g * a1[1],
        ],
        [p1[0] - f * v1[0], p1[1] - f * v1[1]],
        p1,
    ])
}

/// The profile's pieces cut at `breaks` (each break inside or at the end of a piece), the
/// pin's `split_profile_at`. `None` where a break is outside the pieces.
#[must_use]
pub fn split_at(pieces: &[Piece], breaks: &[f64]) -> Option<Vec<Piece>> {
    breaks
        .windows(2)
        .map(|w| {
            let (&a, &b) = (w.first()?, w.get(1)?);
            let mid = 0.5 * (a + b);
            // the first that holds `mid`: they follow one another
            let at = pieces.partition_point(|p| p.b < mid);
            let pc = pieces.get(at).filter(|p| p.a <= mid && mid <= p.b)?;
            let h = pc.b - pc.a;
            let u0 = ((a - pc.a) / h).clamp(0.0, 1.0);
            let u1 = ((b - pc.a) / h).clamp(0.0, 1.0);
            Some(Piece {
                a,
                b,
                cps: restrict(&pc.cps, u0, u1)?,
            })
        })
        .collect()
}

/// The proved bound of `curve` against the exact offset by `d` of the profile `pieces`,
/// span by span, cut at the curve's breaks (each a break of the profile's or inside one of its
/// pieces), as the pin proves a finished fit (`hermite_offset`, `coarsened_at`); `None` past `tol` or where
/// not proved. A fit written on more knots ([`NurbsCurve::embed`]) is proved again by it, its
/// rounding counted.
#[must_use]
pub fn proved(
    pieces: &[Piece],
    curve: &NurbsCurve<2>,
    d: f64,
    tol: f64,
    known: Regular,
) -> Option<f64> {
    let Ok(bound) = proved_paid(pieces, curve, d, tol, known, &mut |_| {
        Ok::<_, core::convert::Infallible>(())
    });
    bound
}

/// [`proved`], `pay` asked for the numbers the curve is cut with ([`pieces_paid`]) and, for none,
/// before each span is proved.
///
/// # Errors
///
/// What `pay` answers, at once.
pub fn proved_paid<E>(
    pieces: &[Piece],
    curve: &NurbsCurve<2>,
    d: f64,
    tol: f64,
    known: Regular,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Option<f64>, E> {
    let Some(stored) = pieces_paid(curve, pay)? else {
        return Ok(None);
    };
    let mut breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(u, _)| u).collect();
    breaks.dedup();
    let Some(cut) = split_at(pieces, &breaks).filter(|c| c.len() == stored.len()) else {
        return Ok(None);
    };
    let mut bound = 0.0_f64;
    for (sp, pc) in stored.iter().zip(&cut) {
        pay(0)?;
        match piece_bound(&pc.cps, &sp.cps, d, (tol, known), 0, MAX_BOUND_SPLITS) {
            Some(b) if bound.max(b) <= tol => bound = bound.max(b),
            _ => return Ok(None),
        }
    }
    Ok(Some(bound))
}

/// The offset by `d` of the profile given as its Bezier pieces (consecutive, the profile's
/// knots at their joins), fitted within `tol` of the exact offset at the same parameter: one
/// clamped quintic B-spline (the pin's `fit_planar_offset`). The Hermite pieces through the
/// offset's jets, a span halved where its piece is not proved within `0.4 tol`, are refitted
/// on as few of their knots as hold it, each knot of the profile held four times; the refit
/// is kept when it has fewer control points and is proved within `tol` of the exact offset.
/// The budget is charged one per Hermite piece tried.
///
/// The pin's retry (RD80, [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry)): the refit's
/// budget against the dense fit is first what the dense fit leaves, then, where the proof
/// against the exact offset fails (the certificate's slack), half of it; where neither is
/// proved, or the refit has no fewer points, the dense fit is kept. [`OffsetFit::retried`]
/// says when a second try or the dense fallback answered.
pub fn fit_offset(
    pieces: &[Piece],
    d: f64,
    tol: f64,
    budget: &mut Budget,
) -> Result<OffsetFit, NoFit> {
    if pieces.is_empty()
        || tol.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
        || !d.is_finite()
        || d == 0.0
    {
        return Err(NoFit::Refused(Refusal::Profile));
    }
    // its budget counts the pieces tried
    let mut tried = |n: Work| match n {
        Work::Try => budget.charge(1),
        Work::Walk(_) => Ok(()),
    };
    let dense = hermite_offset(pieces, d, DENSE_SHARE * tol, Regular::Prove, &mut tried)?
        .map_err(NoFit::Refused)?;
    for (i, share) in COARSE_SHARES.iter().enumerate() {
        if let Some(fit) = coarsened(pieces, d, tol, &dense, share * (1.0 - DENSE_SHARE) * tol) {
            return Ok(OffsetFit {
                retried: i > 0,
                ..fit
            });
        }
    }
    Ok(OffsetFit {
        retried: true,
        ..dense
    })
}

/// The offset by `d` of the profile given as its Bezier pieces, fitted within `tol` of the
/// exact offset at the same parameter by [`fit_offset`]'s Hermite pieces alone (the pin's
/// `hermite_offset`, the fit [`fit_offset`] keeps where its refit is not proved): one quintic
/// Hermite piece per span through the offset's jets, a span halved where its piece is not
/// proved within `tol`, joined with one derivative. No refit, so no retry:
/// [`OffsetFit::retried`] is `false`. For a caller that rules a surface between such rows
/// and prefers a few more control points to the refit's second budget (row `PF2469`).
/// `pay` is asked for one before each Hermite piece tried, for the numbers of the fitted curve
/// before it is cut to be proved, and for none before each of its spans is proved.
///
/// # Errors
///
/// What `pay` answers, at once; within, the [`Refusal`] as [`fit_offset`].
pub fn fit_dense<E>(
    pieces: &[Piece],
    d: f64,
    tol: f64,
    known: Regular,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Result<OffsetFit, Refusal>, E> {
    if pieces.is_empty()
        || tol.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
        || !d.is_finite()
        || d == 0.0
    {
        return Ok(Err(Refusal::Profile));
    }
    hermite_offset(pieces, d, tol, known, &mut |w| match w {
        Work::Try => pay(1),
        Work::Walk(n) => pay(n),
    })
}

/// What [`hermite_offset`] asks for before it does it.
enum Work {
    /// One Hermite piece tried.
    Try,
    /// So many of the fitted curve's numbers read, or none: the next of its spans proved.
    Walk(usize),
}

/// [`fit_offset`]'s first step (the pin's `hermite_offset`): one quintic Hermite piece per
/// span through the offset's jets, a span halved where its piece is not proved within `tol`,
/// joined with one derivative; the stored curve proved again from its own control points.
fn hermite_offset<E>(
    pieces: &[Piece],
    d: f64,
    tol: f64,
    known: Regular,
    pay: &mut dyn FnMut(Work) -> Result<(), E>,
) -> Result<Result<OffsetFit, Refusal>, E> {
    let mut out: Vec<(f64, f64, Vec<P2>, f64)> = Vec::new();
    for pc in pieces {
        if pc.b.partial_cmp(&pc.a) != Some(core::cmp::Ordering::Greater) {
            return Ok(Err(Refusal::Profile));
        }
        // a stack of sub-spans of this piece, in its own [0, 1], the left half on top
        let mut todo: Vec<(f64, f64)> = vec![(0.0, 1.0)];
        let mut done: Vec<(f64, f64, Vec<P2>, f64)> = Vec::new();
        while let Some((u0, u1)) = todo.pop() {
            if out.len() + done.len() + todo.len() > MAX_OFFSET_SPANS {
                return Ok(Err(Refusal::Spans));
            }
            pay(Work::Try)?;
            let Some(bz) = restrict(&pc.cps, u0, u1) else {
                return Ok(Err(Refusal::Profile));
            };
            let a = pc.a + u0 * (pc.b - pc.a);
            let b = pc.a + u1 * (pc.b - pc.a);
            let Some(fz) = hermite(&bz, a, b, d, known) else {
                return Ok(Err(Refusal::Folds));
            };
            match piece_bound(&bz, &fz, d, (tol, known), 0, SEARCH_SPLITS) {
                Some(e) if e <= tol => done.push((a, b, fz, e)),
                _ => {
                    let m = 0.5 * (u0 + u1);
                    if !(m > u0 && m < u1) {
                        return Ok(Err(Refusal::Folds));
                    }
                    todo.push((m, u1));
                    todo.push((u0, m));
                }
            }
        }
        out.extend(done);
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    let Some(curve) = joined(&out, tol) else {
        return Ok(Err(Refusal::Profile));
    };
    let bound = proved_paid(pieces, &curve, d, tol, known, &mut |n| pay(Work::Walk(n)))?;
    Ok(bound.ok_or(Refusal::NotProved).map(|bound| OffsetFit {
        curve,
        bound,
        retried: false,
    }))
}

/// The Hermite pieces `out` (each its span, its points and its bound), in order, as one curve
/// joined with one derivative where that stays within `tol`.
fn joined(out: &[(f64, f64, Vec<P2>, f64)], tol: f64) -> Option<NurbsCurve<2>> {
    // each inner breakpoint a knot FIT_DEGREE - 1 times, the joint point dropped (both
    // Hermite pieces take O' at the joint), unless O' jumps there by more than the tolerance
    // leaves: then the joint is kept and the knot is FIT_DEGREE times (module docs)
    let first = out.first()?;
    let mut knots = vec![first.0; FIT_DEGREE + 1];
    let mut points = vec![*first.2.first()?];
    for (i, (a, b, fz, e)) in out.iter().enumerate() {
        points.extend(fz.iter().skip(1).take(FIT_DEGREE - 1));
        let joint = *fz.last()?;
        match out.get(i + 1) {
            None => {
                points.push(joint);
                knots.extend(core::iter::repeat_n(*b, FIT_DEGREE + 1));
            }
            Some((_, nb, nz, ne)) => {
                let drop = joint_move(fz, b - a, nz, nb - b).is_some_and(|m| e.max(*ne) + m <= tol);
                if drop {
                    knots.extend(core::iter::repeat_n(*b, FIT_DEGREE - 1));
                } else {
                    points.push(joint);
                    knots.extend(core::iter::repeat_n(*b, FIT_DEGREE));
                }
            }
        }
    }
    KnotVector::new(FIT_DEGREE, knots)
        .and_then(|k| NurbsCurve::new(k, points, None))
        .ok()
}

/// How far the B-spline's point at the joint of the Hermite pieces `l` (span `hl`) and `r`
/// (span `hr`) moves from their joint when the joint is dropped (module docs): `|J - P|`,
/// `J = (hr L4 + hl R1) / (hl + hr)`, `P` the left piece's end. `None` for pieces not
/// quintic or a sum not finite.
fn joint_move(l: &[P2], hl: f64, r: &[P2], hr: f64) -> Option<f64> {
    let (&p, &l4, &r1) = (l.get(FIT_DEGREE)?, l.get(FIT_DEGREE - 1)?, r.get(1)?);
    let w = hl + hr;
    let j = [(hr * l4[0] + hl * r1[0]) / w, (hr * l4[1] + hl * r1[1]) / w];
    let m = hypot(j[0] - p[0], j[1] - p[1]);
    m.is_finite().then_some(m)
}

/// The dense fit refitted on fewer of its knots with the refit's budget `budget` against it
/// (the pin's `coarsened_at`): kept only with fewer control points, every profile knot among
/// its knots, and proved within `tol` of the exact offset.
fn coarsened(
    pieces: &[Piece],
    d: f64,
    tol: f64,
    dense: &OffsetFit,
    budget: f64,
) -> Option<OffsetFit> {
    let profile_knots: Vec<f64> = pieces.iter().skip(1).map(|p| p.a).collect();
    // (the offset is at most once differentiable there: O'' takes the profile's B'''; where
    // the dense fit kept the joint, only tangent-continuous, so held as often as it has it)
    let held: Vec<HeldKnot> = profile_knots
        .iter()
        .map(|&at| HeldKnot {
            at,
            multiplicity: dense
                .curve
                .knot_vector()
                .multiplicity(at)
                .max(dense.curve.degree().saturating_sub(1))
                .max(1),
        })
        .collect();
    let fit = fit_shared_knots(core::slice::from_ref(&dense.curve), &[budget], &held, true).ok()?;
    let curve = fit.curves.into_iter().next()?;
    if curve.points().len() >= dense.curve.points().len() {
        return None;
    }
    let breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(u, _)| u).collect();
    if !profile_knots.iter().all(|u| breaks.contains(u)) {
        return None;
    }
    let bound = proved(pieces, &curve, d, tol, Regular::Prove)?;
    Some(OffsetFit {
        curve,
        bound,
        retried: false,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
    use super::*;
    use scx_nurbs::Approach;

    /// [`fit_dense`] with nothing to pay.
    fn dense_fit(pieces: &[Piece], d: f64, tol: f64) -> OffsetFit {
        let mut free = |_| Ok::<_, core::convert::Infallible>(());
        let Ok(fit) = fit_dense(pieces, d, tol, Regular::Prove, &mut free);
        fit.unwrap()
    }

    /// As many reads as `left`.
    fn reads(mut left: usize) -> impl FnMut() -> bool {
        move || take_one(&mut left)
    }

    /// The pin's test profile: a cubic Bezier that is not a circle.
    fn cubic() -> Vec<Piece> {
        vec![Piece {
            a: 0.0,
            b: 1.0,
            cps: vec![[0.0, 0.0], [10.0, 0.0], [20.0, 10.0], [30.0, 10.0]],
        }]
    }

    fn eval(c: &[P2], t: f64) -> P2 {
        let (l, _) = split(c, t).unwrap();
        *l.last().unwrap()
    }

    /// A straight piece of degree one has no second derivative: its offset is the parallel
    /// line, not a fold (a drafted wall over a line's NURBS image, row PF2469).
    #[test]
    fn a_degree_one_pieces_offset_is_its_parallel_line() {
        let pcs = vec![Piece {
            a: 0.0,
            b: 2.0,
            cps: vec![[0.0, 0.0], [10.0, 0.0]],
        }];
        for d in [0.5, -0.5] {
            let fit = dense_fit(&pcs, d, 1.0e-9);
            assert!(fit.bound <= 1.0e-9);
            for t in [0.0, 0.3, 1.0] {
                let q = fit.curve.point(2.0 * t, Approach::Above).unwrap();
                assert!(
                    (q[0] - 10.0 * t).abs() < 1.0e-9 && (q[1] + d).abs() < 1.0e-9,
                    "{q:?}"
                );
            }
        }
    }

    /// The pin's `a_bezier_offset_is_one_compact_spline_within_its_bound`: sampled against
    /// the exact offset at the same parameter (a lower bound of the true error, which the
    /// certificate must not undercut).
    #[test]
    fn a_bezier_offset_is_one_compact_spline_within_its_bound() {
        let pcs = cubic();
        let pc = &pcs[0];
        for d in [2.0, -2.0] {
            let fit = fit_offset(&pcs, d, 1.0e-6, &mut Budget::unlimited()).unwrap();
            assert!(fit.bound <= 1.0e-6);
            assert_eq!(fit.curve.degree(), FIT_DEGREE);
            let mut worst = 0.0_f64;
            for i in 0..=400 {
                let t = f64::from(i) / 400.0;
                let f = fit.curve.point(t, Approach::Above).unwrap();
                let b = eval(&pc.cps, t);
                let v = eval(&hodograph(&pc.cps), t);
                let len = hypot(v[0], v[1]);
                let o = [b[0] + d * v[1] / len, b[1] - d * v[0] / len];
                worst = worst.max(hypot(f[0] - o[0], f[1] - o[1]));
            }
            assert!(
                worst <= fit.bound,
                "sampled {worst} over the bound {}",
                fit.bound
            );
            // compact: far fewer points than one cubic Hermite piece per station
            assert!(
                fit.curve.points().len() < 40,
                "{}",
                fit.curve.points().len()
            );
        }
    }

    /// The pin's `an_offset_past_a_radius_of_curvature_is_refused`: the cubic's tightest
    /// bend has a radius of a few mm, so 50 mm into it folds.
    #[test]
    fn an_offset_past_a_radius_of_curvature_is_refused() {
        let pcs = cubic();
        for d in [50.0, -50.0] {
            assert_eq!(
                fit_offset(&pcs, d, 1.0e-6, &mut Budget::unlimited()),
                Err(NoFit::Refused(Refusal::Folds))
            );
        }
    }

    /// The pin's `the_profile_on_the_fits_knots_is_the_profile` (its `profile_on_knots` is
    /// [`NurbsCurve::embed`] here).
    #[test]
    fn the_profile_on_the_fits_knots_is_the_profile() {
        let pcs = cubic();
        let fit = fit_offset(&pcs, 2.0, 1.0e-6, &mut Budget::unlimited()).unwrap();
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let profile = NurbsCurve::new(k, pcs[0].cps.clone(), None).unwrap();
        let on = profile.embed(fit.curve.knot_vector()).unwrap();
        assert_eq!(on.knots(), fit.curve.knots());
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let a = on.point(t, Approach::Above).unwrap();
            let b = eval(&pcs[0].cps, t);
            assert!(hypot(a[0] - b[0], a[1] - b[1]) < 1.0e-12);
        }
    }

    /// Row PF7924: the parabola `(u, u^2)` over `[-1, 1]` turns within 1/2 at the least, at speed 1.
    /// Both are proved a millionth below, and refused a millionth above.
    #[test]
    fn a_curves_least_radius_and_speed_are_proved_from_below() {
        let k = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(k, vec![[-1.0, 1.0], [0.0, -1.0], [1.0, 1.0]], None).unwrap();
        for (radius, speed, holds) in [
            (0.499_999, 0.999_999, true),
            (0.500_001, 0.5, false),
            (0.1, 1.000_001, false),
        ] {
            assert_eq!(
                turns_no_tighter(&c, radius, speed, &mut reads(MAX_TURN_WORK)),
                holds,
                "{radius} {speed}"
            );
        }
        // an offset to the left, where it turns, is near its fold from nine tenths of 1/2 on
        for (d, near) in [(-0.449, false), (-0.451, true), (5.0, false)] {
            assert_eq!(near_fold(&c, d, &mut reads(MAX_TURN_WORK)), near, "{d}");
        }
    }

    /// The quintic on `knots` with the points `(i 2^-27, up + q_i 2^-46)`: at `up` 64 the last is
    /// one spacing of the doubles.
    fn short_turn(knots: Vec<f64>, q: &[f64], up: f64) -> NurbsCurve<2> {
        let [x, e] = [27_u64, 46].map(|k| 1.0 / (1_u64 << k) as f64);
        let points = (0..)
            .zip(q)
            .map(|(i, q)| [f64::from(i) * x, up + q * e])
            .collect();
        NurbsCurve::new(KnotVector::new(5, knots).unwrap(), points, None).unwrap()
    }

    /// Row PF7924: a turn is not lost where the span is short and far from the origin. The quintic's
    /// derivatives at 1/2 are `(5 x, 5 e)` and `(0, 15 e)` over its unit parameter, a radius of
    /// 0.0065104 mm, its least. Halved as rounded points at 64, both halves came out with no second
    /// derivative inside, so a radius of 0.01 was called proved, and the offset by 0.0062, at 0.048
    /// of the profile's speed, clear of its fold. The same with 64 taken away. And over two spans,
    /// whose knot has to be filled up: the least radius 0.0033957, turning right (a separate script,
    /// from the B-spline's own derivatives).
    #[test]
    fn a_short_turn_far_from_the_origin_is_not_lost() {
        let h = 1.0 / f64::from(1 << 20);
        let one = [vec![0.0; 6], vec![h; 6]].concat();
        let two = [vec![0.0; 6], vec![0.5 * h], vec![h; 6]].concat();
        for up in [64.0, 0.0] {
            for (knots, q, least, side) in [
                (
                    &one,
                    &[0.0, 0.0, 0.0, 1.0, 3.0, 5.0][..],
                    0.006_510_416,
                    -1.0,
                ),
                (
                    &two,
                    &[0.0, 0.0, 0.0, 1.0, 3.0, 5.0, 5.0][..],
                    0.003_395_7,
                    1.0,
                ),
            ] {
                let c = short_turn(knots.clone(), q, up);
                let turns = |r| turns_no_tighter(&c, r, 0.01, &mut reads(MAX_TURN_WORK));
                assert!(!turns(0.01) && !turns(1.001 * least), "{up} {least}");
                assert!(turns(0.999 * least), "{up} {least}");
                let near = |d| near_fold(&c, d, &mut reads(MAX_TURN_WORK));
                assert!(near(-0.0062) && near(side * 0.91 * least), "{up} {least}");
                assert!(!near(side * 0.89 * least), "{up} {least}");
            }
        }
    }

    /// Row PF7924: the turn proofs pay for each span prepared and each span or half read, failed ones
    /// too, and prove nothing once the work is spent. A row of 2,048 spans takes two each; a proof
    /// that cannot close (the radius asked a rounding under the least) stops at its depth.
    #[test]
    fn the_turn_proofs_end_with_their_work() {
        let spans = 2 * MAX_OFFSET_SPANS;
        let n = i32::try_from(spans).unwrap();
        let mut knots = vec![0.0; 3];
        knots.extend((1..n).map(f64::from));
        knots.extend([f64::from(n); 3]);
        // the parabola y = x^2 / 2^12, its points at the knots' means
        let at = |i: usize| 0.5 * (knots[i + 1] + knots[i + 2]);
        let points = (0..spans + 2)
            .map(|i| [at(i), knots[i + 1] * knots[i + 2] / 4096.0])
            .collect();
        let c = NurbsCurve::new(KnotVector::new(2, knots.clone()).unwrap(), points, None).unwrap();
        // both proofs share it
        let mut left = 4 * spans;
        assert!(turns_no_tighter(&c, 2000.0, 0.9, &mut || take_one(
            &mut left
        )));
        assert_eq!(left, 2 * spans);
        assert!(!near_fold(&c, -1000.0, &mut || take_one(&mut left)));
        assert_eq!(left, 0);
        let mut left = 4 * spans - 1;
        assert!(turns_no_tighter(&c, 2000.0, 0.9, &mut || take_one(
            &mut left
        )));
        assert!(near_fold(&c, -1000.0, &mut || take_one(&mut left)));
        assert_eq!(left, 0);

        let k = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 2.0, 2.0, 2.0]).unwrap();
        let c = NurbsCurve::new(k, vec![[-1.0, 1.0], [0.5, -2.0], [2.0, 4.0]], None).unwrap();
        let mut left = MAX_TURN_WORK;
        assert!(!turns_no_tighter(&c, 0.5, 0.5, &mut || take_one(&mut left)));
        let used = MAX_TURN_WORK - left;
        assert!((10..200).contains(&used), "{used}");
        assert!(!turns_no_tighter(&c, 0.49, 0.5, &mut reads(3)));
    }

    /// Row PF2635: a profile tangent-continuous at its knot (one derivative there) but with
    /// its curvature jumping, so the offset's speed jumps there. Both fits are within their
    /// bound of the exact offset (sampled at the same parameter on each side), the knot kept
    /// five times (the pieces meet tangent, of two speeds); before, the pieces were joined
    /// with one derivative and the fit was not proved.
    #[test]
    fn a_profile_whose_curvature_jumps_at_a_knot_is_fitted_tangent_there() {
        // C1 at t = 1 (the legs [10, 0] either side), curvature 0 on the left, not on the right
        let pcs = vec![
            Piece {
                a: 0.0,
                b: 1.0,
                cps: vec![[0.0, 0.0], [10.0, 0.0], [20.0, 0.0], [30.0, 0.0]],
            },
            Piece {
                a: 1.0,
                b: 2.0,
                cps: vec![[30.0, 0.0], [40.0, 0.0], [50.0, 5.0], [55.0, 15.0]],
            },
        ];
        for d in [2.0, -2.0] {
            let dense = dense_fit(&pcs, d, 1.0e-6);
            let fit = fit_offset(&pcs, d, 1.0e-6, &mut Budget::unlimited()).unwrap();
            for f in [&dense, &fit] {
                assert!(f.bound <= 1.0e-6);
                assert_eq!(f.curve.knot_vector().multiplicity(1.0), FIT_DEGREE);
                let mut worst = 0.0_f64;
                for (pc, side) in pcs.iter().zip([Approach::Below, Approach::Above]) {
                    for i in 0..=200 {
                        let t = f64::from(i) / 200.0;
                        let q = f.curve.point(pc.a + t, side).unwrap();
                        let b = eval(&pc.cps, t);
                        let v = eval(&hodograph(&pc.cps), t);
                        let len = hypot(v[0], v[1]);
                        let o = [b[0] + d * v[1] / len, b[1] - d * v[0] / len];
                        worst = worst.max(hypot(q[0] - o[0], q[1] - o[1]));
                    }
                }
                assert!(worst <= f.bound, "sampled {worst} over {}", f.bound);
            }
        }
        // its left piece made to match the right's second derivative at the knot: the
        // offset is once differentiable there and the joint drops, as before
        let mut c2 = pcs;
        c2[0].cps = vec![[0.0, 5.0], [10.0, 5.0], [20.0, 0.0], [30.0, 0.0]];
        let fit = dense_fit(&c2, 2.0, 1.0e-6);
        assert_eq!(fit.curve.knot_vector().multiplicity(1.0), FIT_DEGREE - 1);
    }

    /// The certificate of a piece moved off the offset is the move, to within its slack:
    /// it is never below the true distance.
    #[test]
    fn a_moved_piece_is_bounded_by_at_least_its_move() {
        let pcs = cubic();
        let fit = fit_offset(&pcs, 2.0, 1.0e-6, &mut Budget::unlimited()).unwrap();
        let stored = pieces(&fit.curve).unwrap();
        let cut = split_at(&pcs, &[stored[0].a, stored[0].b]).unwrap();
        let moved: Vec<P2> = stored[0]
            .cps
            .iter()
            .map(|p| [p[0] + 1.0e-3, p[1]])
            .collect();
        let b = certify_offset_piece(&cut[0].cps, &moved, 2.0, 1.0e-6).unwrap();
        assert!(b >= 1.0e-3 - 1.0e-6, "{b}");
        assert!(b < 2.0e-3, "{b}");
    }
}
