// Written for solidcorex. Apache-2.0.
// A port of the pin's planar spline search (solidcore-kernel `curve/fit_projection.rs`:
// `bspline_closest`, `points_aabb_dist2`, `span_bezier_ctrl`, `bezier_halves`, at pin
// 303f928276), a file the header check's older pin does not hold. Changes: typed refusals for the pin's `None`; the knots of all three modes held as one
// clamped vector (the pin's closures give the same values); the basis and its derivatives
// from `scx_nurbs` (`KnotVector::basis_derivs`, the pin's A2.3); the hull bounds kept on the
// safe side of the rounding of their own arithmetic; charged to a budget and polled; at a
// corner foot the side is read from both tangents (outside the bend), where the pin took the
// tangent of whichever span it searched first (bug:spline-corner-side).

//! The nearest point of a planar control spline to a point, with what a sketch solver needs
//! for its gradient there (pin `curve::fit_projection::bspline_closest`, called by SolidCraft's
//! sketch solver for a point held on a control spline).
//!
//! The spline is given as the sketch holds it: control points, a degree and its knots, either
//! clamped uniform on `[0, 1]` (the degree lowered to the points' count less one), closed
//! uniform (the points wrapped, knots `0, 1, 2, ...`) or given (a clamped vector, all weights
//! equal). The search is the pin's: every knot span's control box bounds the distance from
//! below, the spans are taken nearest first and each is searched as its Bezier piece, halved
//! until its hodograph shows the piece monotone in the distance (no foot inside) or convex in
//! it (one foot, found by a bracketed Newton); a span or piece whose box lies beyond the best
//! distance so far (with the pin's margin) is passed over. The bounds are certified: each is
//! kept on the safe side of the rounding of its own arithmetic, so no piece holding a nearer
//! point is passed over and no piece with two feet is taken for convex. Past the pin's floor
//! (24 halvings or a piece of `1e-12` of its span) a piece is settled by its foot and ends.
//!
//! Around the foot the pin's reading is kept: the signed distance (positive on the left of the
//! tangent), the unit left normal, the active control points and their basis values, and
//! whether the envelope-theorem gradient applies there ([`PlanarClosest::smooth_foot`], the
//! pin's `analytic_grad_ok`), with the pin's own constants for "interior", "at a corner",
//! "square to the tangent" and "a near tie". A near tie is as the pin notes it while it
//! searches: any point it evaluates (a foot, a span end or the end of a piece it settles)
//! further than the tie band from the best point and as near within that band. That counts
//! some points beside a lone foot (a span end or halving point a little way along the curve,
//! whose distance differs by under the band); the flag then only sends the caller to the pin's
//! central difference (sampled, `Owed::SplineGradDiff`), which agrees there.

use scx_num::budget::{Budget, Stop};
use scx_nurbs::{Approach, KnotVector, NurbsError};

use crate::error::CurveError;

/// The pin's highest degree of a control spline (`fit_projection::MAX_DEGREE`).
pub const MAX_SPLINE_DEGREE: usize = 9;

/// The pin's most control points of a control spline (`fit_projection::MAX_CONTROLS`).
pub const MAX_SPLINE_POINTS: usize = 16_384;

/// The most control points of one span (`fit_projection::MAX_BSPLINE_COLS`).
const COLS: usize = MAX_SPLINE_DEGREE + 1;

/// The knots of a planar control spline.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SplineKnots<'a> {
    /// Clamped uniform on `[0, 1]`; the degree is lowered to the points' count less one.
    OpenUniform,
    /// Closed: the first `degree` points repeated after the last, knots `0, 1, 2, ...`, the
    /// domain `[degree, count + degree]`.
    ClosedUniform,
    /// A clamped knot vector of `count + degree + 1` knots.
    Given(&'a [f64]),
}

/// Why [`bspline_closest`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PlanarClosestError {
    /// Fewer than two points, or more than [`MAX_SPLINE_POINTS`].
    PointCount,
    /// A point or the query is not finite.
    NotFinite,
    /// A degree of 0 or past [`MAX_SPLINE_DEGREE`], or (closed) not below the points' count.
    Degree,
    /// Given knots that are not a clamped vector of `count + degree + 1`, nondecreasing,
    /// with a finite domain and no interior knot held more than `degree` times.
    Knots,
    /// Weights that differ (a rational spline), or are not finite and positive, one per point.
    Rational,
    /// The knot vector is refused by the kernel.
    Nurbs(NurbsError),
    /// A span's Bezier form or the foot cannot be evaluated: a knot difference of zero or a
    /// value that is not finite in the pin's arithmetic (its `None`).
    Degenerate,
    /// The search: out of budget or stopped.
    Search(CurveError),
}

/// The nearest point of a planar control spline to a query.
#[derive(Debug, Clone, PartialEq)]
pub struct PlanarClosest {
    /// The foot's parameter.
    pub at: f64,
    /// The distance to the foot, positive where the query is on the left of the tangent.
    pub signed_distance: f64,
    /// The unit left normal at the foot; `None` where the tangent has no length (the pin's
    /// `1e-12`).
    pub normal: Option<[f64; 2]>,
    /// The degree used (an open uniform spline's lowered one).
    pub degree: usize,
    /// The control points active at the foot (indices into the given points), `degree + 1`.
    pub controls: Vec<usize>,
    /// Their basis values at the foot.
    pub basis: Vec<f64>,
    /// The foot is interior, on a smooth joint, square to the tangent and with no near tie:
    /// the distance's gradient in the control points is the basis times the normal there.
    pub smooth_foot: bool,
}

type P = [f64; 2];

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P, b: P) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn distance(a: P, b: P) -> f64 {
    scx_num::fmath::hypot(a[0] - b[0], a[1] - b[1])
}

/// The relative rounding a hull bound allows for: a difference, a product and a sum of two,
/// each rounded once, with room.
const ROUNDING: f64 = 8.0 * f64::EPSILON;

/// The squared distance from `q` to the box of `pts`, rounded down: a lower bound on the
/// squared distance to any curve inside their hull (pin `points_aabb_dist2`).
fn box_dist2(pts: &[P], q: P) -> f64 {
    let Some(&first) = pts.first() else {
        return 0.0;
    };
    let (mut lo, mut hi) = (first, first);
    for p in pts {
        lo = [lo[0].min(p[0]), lo[1].min(p[1])];
        hi = [hi[0].max(p[0]), hi[1].max(p[1])];
    }
    let gap = |q: f64, lo: f64, hi: f64| {
        if q < lo {
            lo - q
        } else if q > hi {
            q - hi
        } else {
            0.0
        }
    };
    let (dx, dy) = (gap(q[0], lo[0], hi[0]), gap(q[1], lo[1], hi[1]));
    (dx * dx + dy * dy) * (1.0 - ROUNDING)
}

/// `a . b` and a bound on its rounding.
fn dot_err(a: P, b: P) -> (f64, f64) {
    (
        dot(a, b),
        ROUNDING * ((a[0] * b[0]).abs() + (a[1] * b[1]).abs()),
    )
}

/// The Bezier control polygon of knot span `[knot(s), knot(s + 1)]` by local blossoming (pin
/// `span_bezier_ctrl`); `None` where a knot difference is zero or a value not finite.
fn span_bezier(
    s: usize,
    k: usize,
    ctrl: &[P; COLS],
    knot: &dyn Fn(usize) -> f64,
) -> Option<[P; COLS]> {
    let (u_lo, u_hi) = (knot(s), knot(s.checked_add(1)?));
    let mut bez = [[0.0; 2]; COLS];
    for i in 0..=k {
        let mut d = *ctrl;
        for r in 1..=k {
            let u = if r <= k - i { u_lo } else { u_hi };
            for j in (r..=k).rev() {
                let t_l = knot(s.checked_sub(k)?.checked_add(j)?);
                let t_r = knot(s.checked_add(j)?.checked_add(1)?.checked_sub(r)?);
                let denom = t_r - t_l;
                if denom == 0.0 || !denom.is_finite() {
                    return None;
                }
                let alpha = (u - t_l) / denom;
                if !alpha.is_finite() {
                    return None;
                }
                let (prev, curr) = (*d.get(j - 1)?, *d.get(j)?);
                *d.get_mut(j)? = [
                    prev[0] * (1.0 - alpha) + curr[0] * alpha,
                    prev[1] * (1.0 - alpha) + curr[1] * alpha,
                ];
            }
        }
        *bez.get_mut(i)? = *d.get(k)?;
    }
    Some(bez)
}

/// The two halves of a degree-`k` Bezier polygon at `t = 1/2` (pin `bezier_halves`).
fn halves(piece: &[P; COLS], k: usize) -> Option<([P; COLS], [P; COLS])> {
    let mut work = *piece;
    let mut left = [[0.0; 2]; COLS];
    let mut right = [[0.0; 2]; COLS];
    *left.get_mut(0)? = *work.first()?;
    *right.get_mut(k)? = *work.get(k)?;
    for r in 1..=k {
        for j in 0..=(k - r) {
            let (a, b) = (*work.get(j)?, *work.get(j + 1)?);
            *work.get_mut(j)? = [(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5];
        }
        *left.get_mut(r)? = *work.first()?;
        *right.get_mut(k - r)? = *work.get(k - r)?;
    }
    Some((left, right))
}

/// The pin's `check_control` on given knots: nondecreasing and finite, the first and last
/// `degree + 1` equal, a domain of positive length, no interior knot at an end or held more
/// than `degree` times.
fn clamped(knots: &[f64], degree: usize, n: usize) -> bool {
    let (Some(&lo), Some(&hi)) = (knots.get(degree), knots.get(n)) else {
        return false;
    };
    if !knots.iter().all(|v| v.is_finite())
        || knots.iter().zip(knots.iter().skip(1)).any(|(a, b)| b < a)
        || !(hi - lo > 0.0 && (hi - lo).is_finite())
    {
        return false;
    }
    if knots.iter().take(degree + 1).any(|k| *k != lo) || knots.iter().skip(n).any(|k| *k != hi) {
        return false;
    }
    let mut run = 0;
    let interior = knots
        .iter()
        .zip(knots.iter().skip(1))
        .take(n - 1)
        .skip(degree);
    for (before, x) in interior {
        run = if before == x { run + 1 } else { 1 };
        if *x == lo || *x == hi || run > degree {
            return false;
        }
    }
    true
}

/// The spline's degree, knot vector and wrap.
struct Spline {
    k: usize,
    knots: KnotVector,
    /// The number of control points the knots carry (`count`, or `count + degree` closed).
    carried: usize,
    periodic: bool,
}

fn spline(
    n: usize,
    degree: usize,
    knots: SplineKnots<'_>,
    weights: Option<&[f64]>,
) -> Result<Spline, PlanarClosestError> {
    type E = PlanarClosestError;
    let (k, vector, carried, periodic) = match knots {
        SplineKnots::Given(given) => {
            let w = weights.unwrap_or(&[]);
            if !w.is_empty()
                && (w.len() != n
                    || !w.iter().all(|w| w.is_finite() && *w > 0.0)
                    || w.iter().any(|v| Some(v) != w.first()))
            {
                return Err(E::Rational);
            }
            if !(1..=MAX_SPLINE_DEGREE).contains(&degree) || n <= degree {
                return Err(E::Degree);
            }
            if given.len() != n + degree + 1 || !clamped(given, degree, n) {
                return Err(E::Knots);
            }
            (degree, given.to_vec(), n, false)
        }
        SplineKnots::ClosedUniform => {
            if !(1..=MAX_SPLINE_DEGREE).contains(&degree) || n < degree + 1 {
                return Err(E::Degree);
            }
            let knots = (0..=n + 2 * degree).map(|j| j as f64).collect();
            (degree, knots, n + degree, true)
        }
        SplineKnots::OpenUniform => {
            if degree == 0 {
                return Err(E::Degree);
            }
            let k = degree.min(MAX_SPLINE_DEGREE).min(n - 1);
            let spans = (n - k) as f64;
            let knot = |j: usize| {
                if j <= k {
                    0.0
                } else if j >= n {
                    1.0
                } else {
                    (j - k) as f64 / spans
                }
            };
            (k, (0..=n + k).map(knot).collect(), n, false)
        }
    };
    let knots = KnotVector::new(k, vector).map_err(E::Nurbs)?;
    Ok(Spline {
        k,
        knots,
        carried,
        periodic,
    })
}

/// The best point so far and whether a distinct point ties it (pin `BestState`).
struct Best {
    d: f64,
    u: f64,
    span: usize,
    pt: P,
    d1: P,
    near_tie: bool,
}

/// One evaluated point: parameter, point, first derivative.
#[derive(Clone, Copy)]
struct Seen {
    u: f64,
    pt: P,
    d1: P,
}

/// The pin's tie band of two distances, `1e-5 (1 + d)`.
fn tie_band(d: f64) -> f64 {
    1e-5 * (1.0 + d)
}

/// The pin's margin past the best distance within which a span or piece is still searched
/// (so a distinct branch inside the tie band is met), `1e-4 (1 + d)`, squared.
fn guard2(d: f64) -> f64 {
    let g = d + 1e-4 * (1.0 + d);
    g * g
}

impl Best {
    /// The pin's `consider`: take `seen` where it is nearer (a hair nearer, or as near at a
    /// smaller parameter), and note a near tie where a distinct point (`1e-4` of the domain
    /// and the band away) is as near within the band; a point clearly nearer clears it.
    fn consider(&mut self, s: usize, seen: Seen, q: P, sep: &dyn Fn(f64, f64) -> f64, len: f64) {
        let d = distance(seen.pt, q);
        if !d.is_finite() {
            return;
        }
        let band = tie_band(self.d.min(d));
        let had = self.d.is_finite();
        let distinct = had && sep(seen.u, self.u) > 1e-4 * len && distance(seen.pt, self.pt) > band;
        if distinct && (d - self.d).abs() <= band {
            self.near_tie = true;
        }
        let better = !had
            || d + 1e-12 * (1.0 + d) < self.d
            || ((d - self.d).abs() <= 1e-12 * (1.0 + d) && seen.u < self.u);
        if better {
            let near_tie = self.near_tie && had && d + band >= self.d;
            *self = Self {
                d,
                u: seen.u,
                span: s,
                pt: seen.pt,
                d1: seen.d1,
                near_tie,
            };
        }
    }
}

/// The nearest point of the planar spline `ctrl` of `degree` on `knots` to `q`, with the
/// active control points, their basis values, the unit left normal and the signed distance
/// there (module docs). `weights` are taken only with given knots and only all equal (a
/// non-rational spline), as the pin takes them. Charged to `budget` (one unit for each span
/// and piece opened and each Newton step), polled against `stop`.
///
/// # Errors
///
/// [`PlanarClosestError`]: each refusal of the pin's `None`, and the search's budget or stop.
pub fn bspline_closest(
    ctrl: &[[f64; 2]],
    degree: usize,
    knots: SplineKnots<'_>,
    weights: Option<&[f64]>,
    q: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PlanarClosest, PlanarClosestError> {
    type E = PlanarClosestError;
    let n = ctrl.len();
    if !(2..=MAX_SPLINE_POINTS).contains(&n) {
        return Err(E::PointCount);
    }
    if !q.iter().chain(ctrl.iter().flatten()).all(|v| v.is_finite()) {
        return Err(E::NotFinite);
    }
    let Spline {
        k,
        knots: vector,
        carried,
        periodic,
    } = spline(n, degree, knots, weights)?;
    let all = vector.knots();
    let (u_min, u_max) = (
        all.get(k).copied().ok_or(E::Knots)?,
        all.get(carried).copied().ok_or(E::Knots)?,
    );
    let len = u_max - u_min;
    let knot = |j: usize| all.get(j).copied().unwrap_or(u_max);
    let sep = |a: f64, b: f64| {
        let diff = (a - b).abs();
        if periodic {
            diff.min((len - diff).abs())
        } else {
            diff
        }
    };
    let tick = |budget: &mut Budget| -> Result<(), PlanarClosestError> {
        budget
            .charge(1)
            .map_err(|e| E::Search(CurveError::Exhausted(e)))?;
        stop.check().map_err(|_| E::Search(CurveError::Stopped))
    };
    let span_points = |s: usize| span_points(ctrl, s, k);
    let jet = |s: usize, pts: &[P; COLS], u: f64| jet(&vector, s, pts, u);

    // Every span of positive length by its box's lower bound, nearest first.
    let mut candidates: Vec<(f64, usize)> = (k..carried)
        .filter(|&s| knot(s + 1) > knot(s))
        .map(|s| (box_dist2(span_points(s).get(..=k).unwrap_or(&[]), q), s))
        .collect();
    if candidates.is_empty() {
        return Err(E::Knots);
    }
    candidates.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut best = Best {
        d: f64::INFINITY,
        u: u_min,
        span: 0,
        pt: [0.0; 2],
        d1: [0.0; 2],
        near_tie: false,
    };
    let kf = k as f64;
    for (lb2, s) in candidates {
        if best.d.is_finite() && lb2 > guard2(best.d) {
            break;
        }
        tick(budget)?;
        let (u_lo, u_hi) = (knot(s), knot(s + 1));
        let span_len = u_hi - u_lo;
        let pts = span_points(s);
        let take = |best: &mut Best, u: f64| {
            if let Some((pt, d1, _)) = jet(s, &pts, u) {
                best.consider(s, Seen { u, pt, d1 }, q, &sep, len);
            }
        };
        take(&mut best, u_lo);
        take(&mut best, u_hi);
        // The pin's `refine_interval`: Newton on `f = (C - q) . C'` kept inside the bracket
        // `[lo, hi]` it shrinks, to `1e-14` of the span, at most 28 steps.
        let refine = |budget: &mut Budget, mut lo: f64, mut hi: f64| -> Result<f64, E> {
            let mut u = 0.5 * (lo + hi);
            let tol = 1e-14 * span_len;
            for _ in 0..28 {
                tick(budget)?;
                let Some((pt, d1, d2)) = jet(s, &pts, u) else {
                    break;
                };
                let h = sub(pt, q);
                let f = dot(h, d1);
                let df = dot(d1, d1) + dot(h, d2);
                if f < 0.0 {
                    lo = u;
                } else if f > 0.0 {
                    hi = u;
                } else {
                    return Ok(u);
                }
                let next = if df.is_finite() && df > 1e-300 {
                    let step = u - f / df;
                    if step.is_finite() && (step - u).abs() <= tol && step >= lo && step <= hi {
                        return Ok(u);
                    }
                    if step > lo && step < hi {
                        step
                    } else {
                        0.5 * (lo + hi)
                    }
                } else {
                    0.5 * (lo + hi)
                };
                let done = next == u || (hi - lo) <= tol;
                u = next;
                if done {
                    break;
                }
            }
            Ok(u)
        };

        let bez = span_bezier(s, k, &pts, &knot).ok_or(E::Degenerate)?;
        let mut stack: Vec<([P; COLS], f64, f64, u8)> = vec![(bez, 0.0, 1.0, 0)];
        while let Some((piece, t0, t1, depth)) = stack.pop() {
            let poly = piece.get(..=k).ok_or(E::Degenerate)?;
            if best.d.is_finite() && box_dist2(poly, q) > guard2(best.d) {
                continue;
            }
            tick(budget)?;
            // Hodograph control points D_j = k (B_{j+1} - B_j).
            let mut hodo = [[0.0; 2]; COLS];
            for (h, w) in hodo.iter_mut().zip(poly.windows(2)) {
                if let [a, b] = w {
                    *h = [(b[0] - a[0]) * kf, (b[1] - a[1]) * kf];
                }
            }
            let hodo = hodo.get(..k).ok_or(E::Degenerate)?;
            // Hull bounds on f(t) = (B(t) - q) . B'(t): every product of a point and a
            // hodograph point, each widened by its rounding.
            let (mut min_f, mut max_f) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in poly {
                let h = sub(*p, q);
                for d in hodo {
                    let (v, e) = dot_err(h, *d);
                    min_f = min_f.min(v - e);
                    max_f = max_f.max(v + e);
                }
            }
            if min_f > 0.0 {
                take(&mut best, u_lo + t0 * span_len);
                continue;
            }
            if max_f < 0.0 {
                take(&mut best, u_lo + t1 * span_len);
                continue;
            }
            // Hull lower bound on f'(t) = |B'(t)|^2 + (B(t) - q) . B''(t): above zero, f rises
            // and the piece has one foot at most.
            let mut min_dd = f64::INFINITY;
            for a in hodo {
                for b in hodo {
                    let (v, e) = dot_err(*a, *b);
                    min_dd = min_dd.min(v - e);
                }
            }
            let min_h_dd = if k >= 2 {
                let km1 = (k - 1) as f64;
                let mut m = f64::INFINITY;
                for w in hodo.windows(2) {
                    let [a, b] = w else { continue };
                    let dd = [(b[0] - a[0]) * km1, (b[1] - a[1]) * km1];
                    for p in poly {
                        let (v, e) = dot_err(sub(*p, q), dd);
                        m = m.min(v - e);
                    }
                }
                m
            } else {
                0.0
            };
            let convex = min_dd.is_finite() && min_h_dd.is_finite() && min_dd + min_h_dd > 0.0;
            // The pin's floor: 24 halvings, or a piece of 1e-12 of the span.
            if convex || depth >= 24 || (t1 - t0) <= 1e-12 {
                let (ua, ub) = (u_lo + t0 * span_len, u_lo + t1 * span_len);
                let u = refine(budget, ua, ub)?;
                take(&mut best, u);
                if !convex {
                    take(&mut best, ua);
                    take(&mut best, ub);
                }
                continue;
            }
            let (left, right) = halves(&piece, k).ok_or(E::Degenerate)?;
            let tm = 0.5 * (t0 + t1);
            let lb_l = box_dist2(left.get(..=k).ok_or(E::Degenerate)?, q);
            let lb_r = box_dist2(right.get(..=k).ok_or(E::Degenerate)?, q);
            // the nearer half first, to tighten the best distance before the other
            let next = depth + 1;
            if lb_l <= lb_r {
                stack.push((right, tm, t1, next));
                stack.push((left, t0, tm, next));
            } else {
                stack.push((left, t0, tm, next));
                stack.push((right, tm, t1, next));
            }
        }
    }
    if !best.d.is_finite() {
        return Err(E::Degenerate);
    }
    read_foot(ctrl, &best, q, k, &vector, periodic, (u_min, u_max))
}

/// The control points of span `s` (wrapped on a closed spline).
fn span_points(ctrl: &[P], s: usize, k: usize) -> [P; COLS] {
    let mut pts = [[0.0; 2]; COLS];
    let n = ctrl.len().max(1);
    for (r, p) in pts.iter_mut().enumerate().take(k + 1) {
        *p = ctrl.get((s + r - k) % n).copied().unwrap_or_default();
    }
    pts
}

/// The point and first two derivatives on span `s` at `u` (`u` at the span's top end is read
/// from below, so in span `s`); `None` where the basis is not finite.
fn jet(vector: &KnotVector, s: usize, pts: &[P; COLS], u: f64) -> Option<(P, P, P)> {
    let top = vector.knots().get(s + 1).copied()?;
    let side = if u >= top {
        Approach::Below
    } else {
        Approach::Above
    };
    let b = vector.basis_derivs::<3>(u, side).ok()?;
    if b.span() != s {
        return None;
    }
    let mut out = [[0.0; 2]; 3];
    for (row, o) in out.iter_mut().enumerate() {
        for (p, w) in pts.iter().zip(b.row(row)?) {
            o[0] += p[0] * w;
            o[1] += p[1] * w;
        }
    }
    let [c, d1, d2] = out;
    Some((c, d1, d2))
}

/// The pin's reading of the best point: signed distance, normal, active controls and basis,
/// and the gradient flag.
fn read_foot(
    ctrl: &[P],
    best: &Best,
    q: P,
    k: usize,
    vector: &KnotVector,
    periodic: bool,
    (u_min, u_max): (f64, f64),
) -> Result<PlanarClosest, PlanarClosestError> {
    let len = u_max - u_min;
    let all = vector.knots();
    let knot = |j: usize| all.get(j).copied().unwrap_or(u_max);
    let s = best.span;
    let delta = sub(q, best.pt);
    let d = scx_num::fmath::hypot(delta[0], delta[1]);
    let t_len = scx_num::fmath::hypot(best.d1[0], best.d1[1]);
    // The pin's constants: interior past 1e-7 of the domain; a joint within 1e-7 of its span
    // and held `degree` times is a corner; a tangent over 1e-12; square within 1e-6 (1 + d).
    let interior = periodic || (best.u > u_min + 1e-7 * len && best.u < u_max - 1e-7 * len);
    let (span_lo, span_hi) = (knot(s), knot(s + 1));
    let span_eps = 1e-7 * (span_hi - span_lo);
    let left_corner = (best.u - span_lo).abs() <= span_eps
        && (knot(s) - knot(s.saturating_sub(k - 1))).abs() <= 1e-12;
    let right_corner =
        (span_hi - best.u).abs() <= span_eps && (knot(s + k) - knot(s + 1)).abs() <= 1e-12;
    let square = t_len > 1e-12 && dot(delta, best.d1).abs() <= 1e-6 * t_len * (1.0 + d);
    let normal = (t_len > 1e-12).then(|| [-best.d1[1] / t_len, best.d1[0] / t_len]);
    let mut side = cross(best.d1, delta);
    // At a corner the tangents of the two spans meeting there can put the query on opposite
    // sides; it is then in the corner's normal cone, outside the bend: on the right of a left
    // turn. (The pin took the tangent of the span it searched first.)
    let corner = if left_corner {
        Some(span_lo)
    } else if right_corner {
        Some(span_hi)
    } else {
        None
    };
    if let Some(c) = corner {
        let tangent = |u: f64, approach: Approach| {
            let span = vector.span(u, approach).ok()?;
            jet(vector, span, &span_points(ctrl, span, k), u).map(|(_, d1, _)| d1)
        };
        let before = if c > u_min {
            tangent(c, Approach::Below)
        } else if periodic {
            tangent(u_max, Approach::Below)
        } else {
            None
        };
        let after = if c < u_max {
            tangent(c, Approach::Above)
        } else if periodic {
            tangent(u_min, Approach::Above)
        } else {
            None
        };
        if let (Some(a), Some(b)) = (before, after) {
            let turn = cross(a, b);
            if cross(a, delta) * cross(b, delta) < 0.0 && turn != 0.0 {
                side = -turn;
            }
        }
    }
    let signed_distance = if side >= 0.0 { d } else { -d };
    let approach = if best.u >= span_hi {
        Approach::Below
    } else {
        Approach::Above
    };
    let basis = vector
        .basis(best.u, approach)
        .map_err(PlanarClosestError::Nurbs)?;
    let n = ctrl.len();
    let controls = (basis.first()..=basis.span()).map(|i| i % n).collect();
    let smooth_foot = interior
        && !left_corner
        && !right_corner
        && square
        && !best.near_tie
        && signed_distance.is_finite()
        && normal.is_some_and(|v| v.iter().all(|x| x.is_finite()));
    Ok(PlanarClosest {
        at: best.u,
        signed_distance,
        normal,
        degree: k,
        controls,
        basis: basis.values().to_vec(),
        smooth_foot,
    })
}
