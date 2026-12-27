// Written for solidcorex. Apache-2.0.
//! A point or a pcurve a little past a NURBS surface's knot range, and a piece of an
//! iso-line within reach of a point (the pin's off-range half of `eval/collapse.rs`).
//!
//! A pcurve fitted by another system can end a little past its patch's knot range. The
//! surface has no points there, but its end spans' polynomials continue, and a move back
//! onto the range shifts the surface by an amount that can be bounded:
//!
//! - [`NurbsSurface::partial_bound`]: on a polynomial net (one weight), `|∂S/∂d|` over a
//!   strip is at most the largest length of the derivative's B-spline coefficients
//!   `p (P_(i+1) − P_i) / (t_(i+p+1) − t_(i+1))`. Past the range the Bernstein basis of
//!   degree `q` sums in absolute value to at most `(1 + 2o/h)^q`, `h` the shorter end span.
//! - The private `rational_partial_bound`: on a rational net, each piece of the strip is put
//!   in Bézier form, and Floater's hodograph of a rational Bézier curve bounds `|∂S/∂d|`
//!   from the pieces' weights and points. The net is first moved by minus the middle of its
//!   points' box, so the rounding follows the net's size and not its distance from the
//!   origin. A piece is cut into `2^L` parts, up to [`RATIONAL_BOUND_LEVELS`], until the
//!   bound meets a target.
//! - [`NurbsSurface::strip_shift_bound`]: how far the surface moves when a point of a strip
//!   moves by `o` within it.
//! - [`NurbsSurface::collapse_near`]: a point past the range is asked at the range's nearest
//!   point, with the reach less twice the bound on the move (the triangle inequality), and
//!   refused where that shift is not under the reach.
//!   [`NurbsSurface::collapse_near_certified`] answers "no pole" there instead, where the
//!   shift is under twice the reach.
//! - [`NurbsSurface::pcurve_onto_knots`]: a pcurve's control points moved onto the range,
//!   with a certified bound on how far that moves the surface under it.
//! - [`NurbsSurface::iso_within`]: whether a piece of an iso-line lies within reach of a
//!   point. The piece's Bézier forms lie in their control points' hull (positive weights).
//!
//! | pin (`eval/collapse.rs`) | here |
//! |---|---|
//! | `iso_within` (NURBS) | [`NurbsSurface::iso_within`]: the piece's Bézier forms per knot span in place of `pcurve::segment`'s one knot-inserted curve, each with de Boor's rounding |
//! | `iso_within`'s `Plane` and `Revolved` arms | not here: a plane's iso-line is a segment (`scx-surface`'s), and the pin refuses a revolution |
//! | `collapse_near`, `collapse_near_certified` | [`NurbsSurface::collapse_near`], [`NurbsSurface::collapse_near_certified`] |
//! | `onto_range` | private `onto_range` |
//! | `partial_bound` | [`NurbsSurface::partial_bound`] |
//! | `bezier_piece` | private `bezier_piece` |
//! | `rational_partial_bound`, `RATIONAL_BOUND_LEVELS` | private `rational_partial_bound`, [`RATIONAL_BOUND_LEVELS`] |
//! | `strip_shift_bound` | [`NurbsSurface::strip_shift_bound`] |
//! | `OntoKnots`, `pcurve_onto_knots` | [`OntoKnots`], [`NurbsSurface::pcurve_onto_knots`] |
//! | `spline::onto_knots` (`BOUNDARY_ROUNDING`), `uv::wrap_into` (`WRAP_SLACK`), as these use them | private `onto_knots` ([`ON_RANGE_SLACK`]), `wrap_into` |
//! | refusals of a weight not positive, a point not finite, a pcurve whose knots do not fit, a knot of multiplicity above the degree | none: a [`NurbsSurface`] and a [`NurbsCurve`] have none |
//! | `EvalError::OffRange`, `Unevaluable`, `Invalid` messages | [`CollapseCause`] variants |
//!
//! A surface with a period along a direction is closed there: a parameter past the range
//! is moved by whole periods onto it (the pin's `wrap`), and a pcurve is not moved onto it.

use core::cmp::Ordering;

use scx_num::certified::{UNIT, gamma};
use scx_nurbs::NurbsCurve;

use super::{Collapse, Hom, de_boor, index, indices, norm, other, refused, root, sunk};
use crate::{CollapseCause, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// How far past its knot range, relative to the range's magnitude (at least 1), a parameter
/// is still the range's end (the pin's `BOUNDARY_ROUNDING` in `eval/spline.rs`): rounding,
/// not a point past it.
pub const ON_RANGE_SLACK: f64 = 1e-9;

/// How far past an end of a period, relative to its size, a parameter is still that end and
/// not moved a period (the pin's `WRAP_SLACK` in `eval/uv.rs`).
const WRAP_SLACK: f64 = 1e-12;

/// One net row's control in Bézier form over a piece: the Euclidean point, its error, the
/// weight and the weight's error.
type BezierRow<const D: usize> = ([f64; D], f64, f64, f64);

/// The finest level the rational bound cuts a piece at: `2^6 = 64` parts (the pin's
/// `RATIONAL_BOUND_LEVELS`).
pub const RATIONAL_BOUND_LEVELS: u32 = 6;

/// A pcurve put on a surface's knot range ([`NurbsSurface::pcurve_onto_knots`]).
#[derive(Debug, Clone, PartialEq)]
pub struct OntoKnots {
    /// The pcurve, its control points on the knot range, its knots and weights kept.
    pub pcurve: NurbsCurve<2>,
    /// A certified bound on how far the surface's point under the pcurve moves, at any
    /// parameter, from where the pcurve was to where it is now.
    pub displacement: f64,
}

/// `n` as a float, exact for every count here.
fn count(n: usize) -> f64 {
    u32::try_from(n).map_or(f64::INFINITY, f64::from)
}

/// The index across of the control row at `t` where `t` is an end of `d`'s knots with full
/// multiplicity bordering a span of positive length (the pin's `clamped_end`).
fn clamped_end(d: &Dir<'_>, t: f64) -> Option<usize> {
    let at = Some(&t);
    if d.k.first() == at && d.k.get(d.p) == at && d.k.get(d.p + 1).is_some_and(|&k| k > t) {
        return Some(0);
    }
    let last = d.n.checked_sub(1)?;
    (d.k.last() == at && d.k.get(d.n) == at && d.k.get(last).is_some_and(|&k| k < t))
        .then_some(last)
}

/// Whether the point `p` of weight `w` and its stored product `x` are one rounding of each other in
/// the range where that is a part in `2^53`: `x` as `w p`, or `p` as `x / w`. Not where either is under
/// the normal range, nor where a net whose products lost digits there has had its weights scaled up.
fn rounded_once<const D: usize>(p: &[f64; D], w: f64, x: &[f64; D]) -> bool {
    let normal = |c: f64| c.abs() >= f64::MIN_POSITIVE;
    p.iter().zip(x).all(|(&p, &x)| {
        (x == p * w && normal(x)) || (p == x / w && normal(p)) || (x == 0.0 && p == 0.0)
    })
}

fn minus<const D: usize>(a: [f64; D], b: [f64; D]) -> [f64; D] {
    let mut out = a;
    for (o, y) in out.iter_mut().zip(b) {
        *o -= y;
    }
    out
}

/// `(1 + 2 o / h)^power`.
fn grow(o: f64, h: f64, power: usize) -> f64 {
    (0..power).fold(1.0, |acc, _| acc * (1.0 + 2.0 * o / h))
}

/// `t` on the range `[lo, hi]`: itself, or the end it is past by no more than
/// [`ON_RANGE_SLACK`] of the range's magnitude; `None` past that.
fn onto_knots(t: f64, (lo, hi): (f64, f64)) -> Option<f64> {
    let slack = ON_RANGE_SLACK * (hi - lo).abs().max(lo.abs()).max(hi.abs()).max(1.0);
    if t < lo {
        (t >= lo - slack).then_some(lo)
    } else if t > hi {
        (t <= hi + slack).then_some(hi)
    } else {
        Some(t)
    }
}

/// `x` moved by whole periods into `[a, b]` when it lies outside, an end when it is past it
/// by rounding only (the pin's `wrap_into`).
fn wrap_into(x: f64, (a, b): (f64, f64)) -> f64 {
    let period = b - a;
    if (a..=b).contains(&x) || period.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return x;
    }
    let slack = WRAP_SLACK * period.max(a.abs()).max(b.abs());
    if x > b && x - b <= slack {
        return b;
    }
    if x < a && a - x <= slack {
        return a;
    }
    let w = x - ((x - a) / period).floor() * period;
    w.clamp(a, b)
}

/// The surface's continuous knots leave a span empty where one is needed.
const fn empty_span() -> NurbsSurfaceError {
    NurbsSurfaceError::Defect {
        why: "a continuous knot vector with an empty span inside its range",
    }
}

/// The Bézier form over `[x0, x1]` of the piece on knot span `k` of the homogeneous B-spline
/// of degree `p` on `knots` whose control points are `at(i)` (the pin's `bezier_piece`): its
/// `p + 1` points, the `m`-th the blossom at `x0` taken `p − m` times and at `x1` `m` times
/// (the piece continued past its span where `[x0, x1]` runs past it), each with its
/// rounding. A level whose coefficient `α` lies outside `[0, 1]` grows its inputs by at most
/// `|1 − α| + |α|`, so the rounding is the inputs' and de Boor's `γ_(12p+4)` of their largest
/// coordinate and what is lost under the normal range
/// ([`sunk`]), all times the product of the levels' growths. `None` for knots or points
/// that do not fit.
fn bezier_piece<const D: usize>(
    p: usize,
    knots: &[f64],
    k: usize,
    at: impl Fn(usize) -> Option<Hom<D>>,
    [x0, x1]: [f64; 2],
) -> Option<Vec<Hom<D>>> {
    if p > scx_nurbs::MAX_DEGREE {
        return None;
    }
    let first = k.checked_sub(p)?;
    let mut input = [Hom::<D>::ZERO; scx_nurbs::MAX_DEGREE + 1];
    let (mut ex, mut ew, mut sx, mut sw) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (j, slot) in input.iter_mut().take(p + 1).enumerate() {
        let q = at(first + j)?;
        ex = ex.max(q.ex);
        ew = ew.max(q.ew);
        sx = q.x.iter().fold(sx, |s, c| s.max(c.abs()));
        sw = sw.max(q.w.abs());
        *slot = q;
    }
    let mut out = Vec::with_capacity(p + 1);
    for m in 0..=p {
        let mut d = input;
        let mut growth = 1.0f64;
        let mut levels = 0;
        for r in 1..=p {
            let x = if r + m <= p { x0 } else { x1 };
            let mut most = 1.0f64;
            let mut mixed = false;
            for j in (r..=p).rev() {
                let i = first + j;
                let lo = *knots.get(i)?;
                let span = *knots.get(i + p + 1 - r)? - lo;
                if span.partial_cmp(&0.0) != Some(Ordering::Greater) {
                    return None;
                }
                let a = (x - lo) / span;
                most = most.max((1.0 - a).abs() + a.abs());
                mixed |= a != 0.0 && a != 1.0;
                let prev = *d.get(j - 1)?;
                let cur = d.get_mut(j)?;
                for (c, q) in cur.x.iter_mut().zip(prev.x) {
                    *c = (1.0 - a) * q + a * *c;
                }
                cur.w = (1.0 - a) * prev.w + a * cur.w;
            }
            growth *= most;
            levels += u32::from(mixed);
        }
        // The growth's own products, rounded up.
        let g = growth * (1.0 + gamma(p + 1));
        let mut b = *d.get(p)?;
        b.ex = g * (ex + gamma(12 * p + 4) * sx + sunk(levels, sx));
        b.ew = g * (ew + gamma(12 * p + 4) * sw + sunk(levels, sw));
        out.push(b);
    }
    Some(out)
}

/// One direction's knots: the degree, the knots, the number of control points.
struct Dir<'a> {
    p: usize,
    k: &'a [f64],
    n: usize,
    range: (f64, f64),
}

impl Dir<'_> {
    /// The end span holding `c` (as de Boor takes it): its first control point index and
    /// its length, and the direction's shortest span.
    fn end_span(&self, c: f64) -> Result<(usize, f64, f64)> {
        let last = self.n.checked_sub(1).ok_or_else(empty_span)?;
        let mut at = self.p;
        while at < last && self.k.get(at + 1).is_some_and(|y| *y <= c) {
            at += 1;
        }
        let knot = |i: usize| self.k.get(i).copied().ok_or_else(empty_span);
        let h = knot(at + 1)? - knot(at)?;
        let shortest = (self.p..=last)
            .filter_map(|i| Some(self.k.get(i + 1)? - self.k.get(i)?))
            .filter(|h| *h > 0.0)
            .fold(f64::INFINITY, f64::min);
        if !(h > 0.0 && shortest > 0.0 && shortest.is_finite()) {
            return Err(empty_span());
        }
        Ok((at - self.p, h, shortest))
    }

    /// The shorter of the two end spans.
    fn shorter_end(&self) -> Result<f64> {
        let knot = |i: usize| self.k.get(i).copied().ok_or_else(empty_span);
        let last = self.n.checked_sub(1).ok_or_else(empty_span)?;
        let h = (knot(self.p + 1)? - knot(self.p)?).min(knot(self.n)? - knot(last)?);
        if h > 0.0 { Ok(h) } else { Err(empty_span()) }
    }

    /// The knot spans (`[k[s], k[s + 1]]`, not empty) that meet `[a, b]`, the first and last
    /// taking in what lies past the range's ends: each with its part of `[a, b]`.
    fn spans(&self, [a, b]: [f64; 2]) -> Result<Vec<(usize, [f64; 2])>> {
        let open: Vec<usize> = (self.p..self.n)
            .filter(|&s| matches!((self.k.get(s), self.k.get(s + 1)), (Some(x), Some(y)) if x < y))
            .collect();
        let (Some(&first), Some(&last)) = (open.first(), open.last()) else {
            return Err(empty_span());
        };
        let mut out = Vec::new();
        for &s in &open {
            let (Some(&x), Some(&y)) = (self.k.get(s), self.k.get(s + 1)) else {
                return Err(empty_span());
            };
            let lo = if s == first { a } else { a.max(x) };
            let hi = if s == last { b } else { b.min(y) };
            if lo <= hi {
                out.push((s, [lo, hi]));
            }
        }
        Ok(out)
    }

    /// The step `t_(i+p+1) − t_(i+1)` of the derivative's coefficient `i`.
    fn step(&self, i: usize) -> Result<f64> {
        let step = self.k.get(i + self.p + 1).ok_or_else(empty_span)?
            - self.k.get(i + 1).ok_or_else(empty_span)?;
        if step > 0.0 {
            Ok(step)
        } else {
            Err(empty_span())
        }
    }
}

impl<const D: usize> NurbsSurface<D> {
    fn dir(&self, axis: ParamAxis) -> Dir<'_> {
        let kv = self.knot_vector(axis);
        Dir {
            p: kv.degree(),
            k: kv.knots(),
            n: kv.point_count(),
            range: kv.ends(),
        }
    }

    /// The net's indices of point `along` (along `axis`) and `across`.
    const fn at(axis: ParamAxis, along: usize, across: usize) -> (usize, usize) {
        match axis {
            ParamAxis::U => (along, across),
            ParamAxis::V => (across, along),
        }
    }

    /// The Euclidean control point `along`, `across`.
    fn euclidean(&self, axis: ParamAxis, along: usize, across: usize) -> Result<[f64; D]> {
        let (i, j) = Self::at(axis, along, across);
        self.points().get(i, j).copied().ok_or_else(empty_span)
    }

    /// Whether every weight is the same: a polynomial surface written with weights.
    fn one_weight(&self) -> bool {
        self.weights().is_none_or(|w| {
            let first = w.points().first().copied();
            w.points().iter().all(|x| Some(*x) == first)
        }) && self
            .weighted_points()
            .zip(self.weights())
            .is_none_or(|(wp, w)| {
                let stored = wp.points().iter().zip(w.points());
                (stored.zip(self.points().points())).all(|((x, &w), p)| rounded_once(p, w, x))
            })
    }

    /// `uv` with each periodic direction moved by whole periods onto its range.
    fn wrapped(&self, uv: [f64; 2]) -> [f64; 2] {
        let mut out = uv;
        for (x, axis) in out.iter_mut().zip([ParamAxis::U, ParamAxis::V]) {
            if self.period(axis).is_some() {
                *x = wrap_into(*x, self.knot_vector(axis).ends());
            }
        }
        out
    }

    /// `uv` wrapped and put on the range (each parameter itself, an end it is past by
    /// rounding, or the end it is past), with how far it is past each range.
    fn placed(&self, uv: [f64; 2]) -> ([f64; 2], [f64; 2]) {
        let mut near = self.wrapped(uv);
        let mut off = [0.0f64; 2];
        for ((x, o), axis) in near
            .iter_mut()
            .zip(&mut off)
            .zip([ParamAxis::U, ParamAxis::V])
        {
            let range = self.knot_vector(axis).ends();
            if let Some(on) = onto_knots(*x, range) {
                *x = on;
            } else {
                let t = *x;
                *x = if t < range.0 { range.0 } else { range.1 };
                *o = (t - *x).abs() * (1.0 + UNIT);
            }
        }
        (near, off)
    }

    /// Where `uv` is off the knot range (the pin's `onto_range`): the nearest point of the
    /// range and a certified bound `δ` on twice the distance a move between them shifts the
    /// surface's points, along either iso-line; `None` on the range (or past it by
    /// rounding only).
    ///
    /// For a direction `e` that `uv` is off by `o_e`, the strip of the net over `e`'s end
    /// span and the whole of the other direction `f` bounds `|∂S/∂e|` by its derivative's
    /// coefficients' largest length `M_e`, continued past the range:
    /// `M_e (1 + 2o_e/h_e)^(p_e − 1) (1 + 2o_f/h_f)^(p_f)`, `h_f` the shortest span along
    /// `f`. `δ` is twice the sum over the directions of `o_e` times that, rounded up. Where
    /// such a strip has more than one weight and `uv` is off along one direction only, the
    /// shift is bounded by the rational bound over the strip between `uv` and the nearest
    /// point and the whole range across; off both ranges then it is refused.
    fn onto_range(&self, uv: [f64; 2]) -> Result<Option<([f64; 2], f64)>> {
        let (near, off) = self.placed(uv);
        if off == [0.0, 0.0] {
            return Ok(None);
        }
        let axes = [ParamAxis::U, ParamAxis::V];
        let dirs = axes.map(|a| self.dir(a));
        let mut span = [(0usize, 0.0f64, 0.0f64); 2];
        for ((slot, d), c) in span.iter_mut().zip(&dirs).zip(near) {
            *slot = d.end_span(c)?;
        }
        // Whether a strip the bound takes (each overrun direction's end span along it, the
        // whole range across) has a weight other than the net's first.
        let weighted = match self.weights() {
            None => false,
            Some(w) => {
                let w0 = w.points().first().copied();
                let mut weighted = false;
                for ((&e, &o), (&(first, _, _), d)) in
                    axes.iter().zip(&off).zip(span.iter().zip(&dirs))
                {
                    if o == 0.0 {
                        continue;
                    }
                    for i in first..=first + d.p {
                        for j in 0..self.dir(other(e)).n {
                            let (iu, iv) = Self::at(e, i, j);
                            weighted |= w.get(iu, iv).copied() != w0;
                        }
                    }
                }
                weighted
            }
        };
        if weighted {
            let e = match off {
                [o, 0.0] if o > 0.0 => ParamAxis::U,
                [0.0, o] if o > 0.0 => ParamAxis::V,
                _ => return Err(refused(CollapseCause::RationalPastBoth)),
            };
            let i = index(e);
            let (o, x, t) = (
                off.get(i).copied().unwrap_or(0.0),
                near.get(i).copied().unwrap_or(0.0),
                self.wrapped(uv).get(i).copied().unwrap_or(0.0),
            );
            let along = if t < x { [x - o, x] } else { [x, x + o] };
            let (a, b) = self.knot_vector(other(e)).ends();
            let (bound, eps) = self.rational_partial_bound(e, along, [a, b], f64::INFINITY)?;
            let delta = 2.0 * (o * bound + 2.0 * eps) * (1.0 + gamma(4));
            if !delta.is_finite() {
                return Err(refused(CollapseCause::BoundNotFinite));
            }
            return Ok(Some((near, delta)));
        }
        let mut shift = 0.0f64;
        for e in axes {
            let f = other(e);
            let (ie, jf) = (index(e), index(f));
            let o_e = off.get(ie).copied().unwrap_or(0.0);
            let o_f = off.get(jf).copied().unwrap_or(0.0);
            let (Some(de), Some(df)) = (dirs.get(ie), dirs.get(jf)) else {
                return Err(empty_span());
            };
            if o_e == 0.0 || de.p == 0 {
                continue;
            }
            let (Some(&(first, h_e, _)), Some(&(_, _, h_f))) = (span.get(ie), span.get(jf)) else {
                return Err(empty_span());
            };
            let mut top = 0.0f64;
            for a in first..first + de.p {
                let step = de.step(a)?;
                for b in 0..df.n {
                    let (x, y) = (self.euclidean(e, a, b)?, self.euclidean(e, a + 1, b)?);
                    // The difference's length with its rounding on the points' own sizes.
                    let len = norm(&minus(y, x)) + gamma(8) * (norm(&x) + norm(&y));
                    top = top.max(count(de.p) * len / step);
                }
            }
            shift += o_e * top * grow(o_e, h_e, de.p - 1) * grow(o_f, h_f, df.p);
        }
        // Twice the bound, rounded up over its few dozen operations.
        let delta = 2.0 * shift * (1.0 + gamma(64));
        if !delta.is_finite() {
            return Err(refused(CollapseCause::BoundNotFinite));
        }
        Ok(Some((near, delta)))
    }

    /// [`Self::collapse`] at `uv` on the knot range, or past it (a pcurve's end fitted a
    /// little past the range): there it is asked at the range's nearest point with the reach
    /// less a certified bound `δ` on twice the move's shift, rounded down. By the triangle
    /// inequality an iso-line of diameter at most `reach − δ` there has one of at most
    /// `reach` at `uv`, so a pole answered is a pole within `reach`. A periodic direction is
    /// moved by whole periods first; a parameter past the range by rounding only
    /// ([`ON_RANGE_SLACK`]) is its end.
    ///
    /// # Errors
    ///
    /// [`CollapseCause::OffRange`] where the shift is not under `reach` (at reach 0, any
    /// shift), [`CollapseCause::RationalPastBoth`], [`CollapseCause::ContinuedWeight`],
    /// [`CollapseCause::WeightProducts`] and [`CollapseCause::BoundNotFinite`] where the
    /// shift is not bounded, and as [`Self::collapse`].
    pub fn collapse_near(&self, uv: [f64; 2], reach: f64) -> Result<Collapse> {
        self.check_collapse(uv, reach, &[])?;
        let Some((near, shift)) = self.onto_range(uv)? else {
            return self.collapse(self.placed(uv).0, reach);
        };
        if shift.partial_cmp(&reach) != Some(Ordering::Less) {
            return Err(refused(CollapseCause::OffRange { uv, shift, reach }));
        }
        // The difference rounded down, so the reach asked is never above reach − δ.
        self.collapse(near, (reach - shift) * (1.0 - 2.0 * UNIT))
    }

    /// [`Self::collapse_near`], except where `uv` is off the range by a shift `δ` not under
    /// `reach` but under twice it: there the point is not certified a pole, so
    /// [`Collapse::Neither`] is answered, not refused. Every other answer and refusal is
    /// [`Self::collapse_near`]'s.
    ///
    /// # Errors
    ///
    /// As [`Self::collapse_near`].
    pub fn collapse_near_certified(&self, uv: [f64; 2], reach: f64) -> Result<Collapse> {
        self.check_collapse(uv, reach, &[])?;
        if let Some((_, shift)) = self.onto_range(uv)?
            && shift.partial_cmp(&reach) != Some(Ordering::Less)
            && shift < reach + reach
        {
            return Ok(Collapse::Neither);
        }
        self.collapse_near(uv, reach)
    }

    /// [`Self::iso_within`], but telling an open enclosure (`None`) from a certified
    /// excursion (`Some(false)`), as the pin's `eval::collapse::iso_reach` (#26121).
    ///
    /// A whole side at a clamped end across (`uv`'s other parameter a clamped end, `range`
    /// the whole of a direction clamped at both ends) is the net's own control row: no
    /// de Boor or knot insertion is taken, so the row is enclosed from the control points as
    /// written (the pin's `clamped_row_reach`), and a side whose controls all lie within the
    /// reach is within it, whatever its weights. Of a degree-one row on knots that rise
    /// strictly, every control is a point of the side, so one certified outside the ball is
    /// an excursion: `Some(false)`. A rational net keeps the products `w P` rounded, and its points
    /// are read as their quotients by `w`: with a weight of `1e-320` those are `2e-4` of the point
    /// off it. Where a product is more than one rounding off, both must lie within the reach, and the
    /// quotient tells an excursion.
    /// Otherwise (a row not inside, or a piece that is not a
    /// whole clamped side) the hull of [`Self::iso_within`] answers `Some(true)` or `None`.
    ///
    /// # Errors
    ///
    /// As [`Self::iso_within`].
    pub fn iso_reach(
        &self,
        axis: ParamAxis,
        uv: [f64; 2],
        range: [f64; 2],
        centre: [f64; D],
        reach: f64,
    ) -> Result<Option<bool>> {
        let wrapped = self.wrapped(uv);
        self.check_collapse(wrapped, reach, &[axis])?;
        let (a, b) = (range[0].min(range[1]), range[0].max(range[1]));
        if !(a.is_finite() && b.is_finite() && centre.iter().all(|x| x.is_finite())) {
            return Err(refused(CollapseCause::Strip));
        }
        let (along, across) = (self.dir(axis), self.dir(other(axis)));
        let t0 = wrapped.get(index(other(axis))).copied().unwrap_or(f64::NAN);
        let row = clamped_end(&across, t0).filter(|_| {
            (a, b) == along.range
                && clamped_end(&along, along.range.0).is_some()
                && clamped_end(&along, along.range.1).is_some()
        });
        if let Some(c) = row {
            // A degree-one row on strictly rising knots: its controls are points of the side.
            let vertices = along.p == 1
                && along
                    .k
                    .get(along.p..=along.n)
                    .is_some_and(|k| k.iter().zip(k.iter().skip(1)).all(|(a, b)| a < b));
            let mut inside = true;
            for l in 0..along.n {
                let (i, j) = Self::at(axis, l, c);
                if self
                    .weights()
                    .is_some_and(|w| w.get(i, j).is_none_or(|&w| w <= 0.0))
                {
                    return Ok(None);
                }
                let p = *self.points().get(i, j).ok_or_else(empty_span)?;
                // The least and the most `q` is from the centre, `lost` off its own number beside
                // the relative rounding: the point as held is within half an ulp of the one
                // written (`x / w` for a net given homogeneous), and each difference within half
                // an ulp of its own.
                let from_centre = |q: [f64; D], lost: f64| {
                    let d = minus(q, centre);
                    let n = norm(&d);
                    let e = gamma(2) * (norm(&q) + n) + lost;
                    (n * (1.0 - gamma(6)) - e, n * (1.0 + gamma(6)) + e)
                };
                let (mut least, mut most) = from_centre(p, 0.0);
                if let Some((wp, w)) = self.weighted_points().zip(self.weights()) {
                    let x = *wp.get(i, j).ok_or_else(empty_span)?;
                    let w = *w.get(i, j).ok_or_else(empty_span)?;
                    if !rounded_once(&p, w, &x) {
                        // The quotient, rounded once, by no less than the least number.
                        let read = from_centre(x.map(|c| c / w), root(D) * f64::from_bits(1));
                        least = read.0;
                        most = if read.1 <= most { most } else { read.1 };
                    }
                }
                if most <= reach {
                    continue;
                }
                inside = false;
                if vertices && least > reach {
                    return Ok(Some(false));
                }
            }
            return Ok(inside.then_some(true));
        }
        Ok(self
            .iso_within(axis, uv, range, centre, reach)?
            .then_some(true))
    }

    /// Whether the piece of the iso-line along `axis` through `uv` over the parameters
    /// `range` (either order) lies within `reach` of `centre`, certified: each knot span's
    /// part of the piece in Bézier form lies in its control points' hull (positive weights),
    /// so it is inside the ball when they are, by their rounding. `false` where that is not
    /// certified (a point outside, a weight not certified positive). A periodic direction
    /// across is moved by whole periods first.
    ///
    /// # Errors
    ///
    /// [`CollapseCause::Strip`] for a range or centre that is not finite,
    /// [`CollapseCause::Range`] for a range off the knot range, as [`Self::collapsed`] for
    /// `uv` and `reach`, and [`CollapseCause::NotCertified`] for a point whose rounding is
    /// not bounded.
    pub fn iso_within(
        &self,
        axis: ParamAxis,
        uv: [f64; 2],
        range: [f64; 2],
        centre: [f64; D],
        reach: f64,
    ) -> Result<bool> {
        let uv = self.wrapped(uv);
        self.check_collapse(uv, reach, &[axis])?;
        let (a, b) = (range[0].min(range[1]), range[0].max(range[1]));
        if !(a.is_finite() && b.is_finite() && centre.iter().all(|x| x.is_finite())) {
            return Err(refused(CollapseCause::Strip));
        }
        let (along, across) = (self.dir(axis), self.dir(other(axis)));
        let t0 = uv.get(index(other(axis))).copied().unwrap_or(f64::NAN);
        let rational = !self.one_weight();
        let net = |l: usize, c: usize| -> Option<Hom<D>> {
            let (i, j) = Self::at(axis, l, c);
            match self.weighted_points().zip(self.weights()) {
                Some((wp, w)) if rational => Some(Hom {
                    x: *wp.get(i, j)?,
                    w: *w.get(i, j)?,
                    ex: 0.0,
                    ew: 0.0,
                }),
                _ => Some(Hom {
                    x: *self.points().get(i, j)?,
                    w: 1.0,
                    ex: 0.0,
                    ew: 0.0,
                }),
            }
        };
        // The iso-line's control points: each line's point at t0, de Boor across.
        let mut line = Vec::with_capacity(along.n);
        for l in 0..along.n {
            let mut q =
                de_boor(across.p, across.k, across.n, |c| net(l, c), t0).ok_or_else(empty_span)?;
            if !rational {
                // A polynomial line's weight is exactly one, not the rounded sum of its basis.
                q.w = 1.0;
                q.ew = 0.0;
            }
            line.push(q);
        }
        let (lo, hi) = along.range;
        if !(lo <= a && b <= hi) {
            return Err(refused(CollapseCause::Range {
                axis,
                range: [a, b],
            }));
        }
        let at = |j: usize| line.get(j).copied();
        let mut pieces = Vec::new();
        if a < b {
            for (s, [x0, x1]) in along.spans([a, b])? {
                if x1 > x0 {
                    pieces.extend(
                        bezier_piece(along.p, along.k, s, at, [x0, x1]).ok_or_else(empty_span)?,
                    );
                }
            }
        } else {
            pieces.push(de_boor(along.p, along.k, along.n, at, a).ok_or_else(empty_span)?);
        }
        for h in pieces {
            if h.w.partial_cmp(&h.ew) != Some(Ordering::Greater) {
                return Ok(false);
            }
            let (p, e) = h
                .euclid()
                .ok_or_else(|| refused(CollapseCause::NotCertified { axis, uv }))?;
            if (norm(&minus(p, centre)) * (1.0 + gamma(6)) + e)
                .partial_cmp(&reach)
                .is_none_or(Ordering::is_gt)
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// A certified bound on `|∂S/∂axis|` of a polynomial net (one weight) over the points
    /// whose other parameter lies in `across` (on its knot range) or past an end of the
    /// range `across` reaches by at most `beyond_across`, and whose `axis` parameter is on
    /// its knot range or past either end by at most `beyond`: how far the surface moves per
    /// unit of `axis` there.
    ///
    /// On the range `∂S/∂axis` at a fixed other parameter is the B-spline whose coefficients
    /// are `p (Q_(i+1) − Q_i) / (t_(i+p+1) − t_(i+1))` over the iso-line's control points,
    /// within their largest length. Over a strip those are the net's lines that are not zero
    /// on it; at one parameter (nothing past it) that iso-line's own, by de Boor across.
    /// Past the range the end spans' polynomials continue: `(1 + 2 beyond / h)^(p − 1)`
    /// along, `(1 + 2 beyond_across / h_f)^q` across, `h` the shorter end span. Rounded up.
    ///
    /// # Errors
    ///
    /// [`CollapseCause::Strip`] for a strip or distance that is not finite or negative,
    /// [`CollapseCause::RationalNet`] for a net of more than one weight,
    /// [`CollapseCause::Range`] for `across` off its range, and
    /// [`CollapseCause::BoundNotFinite`].
    pub fn partial_bound(
        &self,
        axis: ParamAxis,
        across: [f64; 2],
        beyond: f64,
        beyond_across: f64,
    ) -> Result<f64> {
        let distance = |x: f64| x >= 0.0 && x.is_finite();
        if !(distance(beyond) && distance(beyond_across) && across.iter().all(|x| x.is_finite())) {
            return Err(refused(CollapseCause::Strip));
        }
        if !self.one_weight() {
            return Err(refused(CollapseCause::RationalNet));
        }
        let f = other(axis);
        let (d, df) = (self.dir(axis), self.dir(f));
        let (a, b) = (across[0].min(across[1]), across[0].max(across[1]));
        let (Some(a), Some(b)) = (onto_knots(a, df.range), onto_knots(b, df.range)) else {
            return Err(refused(CollapseCause::Range {
                axis: f,
                range: across,
            }));
        };
        // Each iso-line's control points along `axis` with their rounding: one line at a
        // single parameter across, else every line the strip meets.
        let mut lines: Vec<Vec<([f64; D], f64)>> = Vec::new();
        if a == b && beyond_across == 0.0 {
            let mut line = Vec::with_capacity(d.n);
            for i in 0..d.n {
                let at = |j: usize| {
                    self.euclidean(axis, i, j).ok().map(|x| Hom {
                        x,
                        w: 1.0,
                        ex: 0.0,
                        ew: 0.0,
                    })
                };
                let mut h = de_boor(df.p, df.k, df.n, at, a).ok_or_else(empty_span)?;
                // A polynomial line's weight is exactly one.
                h.w = 1.0;
                h.ew = 0.0;
                line.push(
                    h.euclid()
                        .ok_or_else(|| refused(CollapseCause::BoundNotFinite))?,
                );
            }
            lines.push(line);
        } else {
            let (first, end) = indices(df.p, df.k, df.n, Some([a, b])).ok_or_else(empty_span)?;
            for j in first..=end {
                lines.push(
                    (0..d.n)
                        .map(|i| self.euclidean(axis, i, j).map(|x| (x, 0.0)))
                        .collect::<Result<_>>()?,
                );
            }
        }
        let mut top = 0.0f64;
        for line in &lines {
            for (i, pair) in line.windows(2).enumerate() {
                let step = d.step(i)?;
                let [(x, ex), (y, ey)] = *pair else {
                    return Err(empty_span());
                };
                let len = norm(&minus(y, x)) + ex + ey + gamma(8) * (norm(&x) + norm(&y));
                top = top.max(count(d.p) * len / step);
            }
        }
        let along = if beyond > 0.0 && d.p > 1 {
            grow(beyond, d.shorter_end()?, d.p - 1)
        } else {
            1.0
        };
        let side = if beyond_across > 0.0 && df.p > 0 {
            grow(beyond_across, df.shorter_end()?, df.p)
        } else {
            1.0
        };
        let bound = top * along * side * (1.0 + gamma(24));
        if !bound.is_finite() {
            return Err(refused(CollapseCause::BoundNotFinite));
        }
        Ok(bound)
    }

    /// A certified bound `B` on `|∂S'/∂axis|` of the net moved by minus the middle `c0` of its
    /// points' box, over the strip `along` (on the knot range or past an end of it) ×
    /// `across` (on its range), and a certified bound `ε` on `|S − c0 − S'|` there, `S'` the
    /// moved net's surface as rounded (the pin's `rational_partial_bound`). So `S` moves by
    /// at most `B |Δx| + 2ε` along `axis` within the strip.
    ///
    /// On each piece of `along` (cut at the knots), every line of the net along `axis` is in
    /// Bézier form ([`bezier_piece`]): points `E_kj` with weights `w_kj`. At a parameter
    /// across, the iso-line over the piece is the rational Bézier curve of the points
    /// `Σ_j M_j b_kj`, whose derivative (M. S. Floater, "Derivatives of rational Bézier
    /// curves", CAGD 9 (1992)) is at most
    /// `(p / L) max_k [ω⁺ |R_(k+1) − R_k| + |ω_(k+1) − ω_k| max_m |R_k − R_m|] / ω⁻`, with
    /// `|R_k − R_m| ≤ max_j |E_kj − E_mj| + max_(j,l) |w_kj w_ml − w_kl w_mj| max_j |E_mj − c| / ω⁻²`
    /// (`c` the middle of the rows' box). Every quantity carries its rounding. A piece is cut
    /// into `2^L` equal parts at level `L = 0, 1, …` up to [`RATIONAL_BOUND_LEVELS`] until the
    /// bound is at most `target`; the least bound found is returned.
    fn rational_partial_bound(
        &self,
        axis: ParamAxis,
        along: [f64; 2],
        across: [f64; 2],
        target: f64,
    ) -> Result<(f64, f64)> {
        if !(along.iter().chain(&across).all(|x| x.is_finite())
            && along[0] < along[1]
            && across[0] <= across[1])
        {
            return Err(refused(CollapseCause::Strip));
        }
        let f = other(axis);
        let (d, df) = (self.dir(axis), self.dir(f));
        let p = d.p;
        if !(df.range.0 <= across[0] && across[1] <= df.range.1) {
            return Err(refused(CollapseCause::Range {
                axis: f,
                range: across,
            }));
        }
        // The net moved by minus the middle `c0` of its points' box, rounded and taken as
        // exact: each point's move is off by at most `δ` (the product `w c0` and the
        // difference, over the weight), so `S − c0 − S'` is at most `δ` times the sum of its
        // basis' sizes (`eps` below).
        let (mut lo, mut hi) = ([f64::INFINITY; D], [f64::NEG_INFINITY; D]);
        for q in self.points().points() {
            for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(q) {
                *l = l.min(*x);
                *h = h.max(*x);
            }
        }
        let mut c0 = [0.0f64; D];
        for ((c, l), h) in c0.iter_mut().zip(lo).zip(hi) {
            if l <= h {
                *c = 0.5 * (l + h);
            }
        }
        let c0_size = c0.iter().fold(0.0f64, |s, x| s.max(x.abs()));
        let (mut delta, mut heaviest) = (0.0f64, 0.0f64);
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let mut moved: Vec<Hom<D>> = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                let (x, w) = match self.weighted_points().zip(self.weights()) {
                    Some((wp, ws)) => (
                        *wp.get(i, j).ok_or_else(empty_span)?,
                        *ws.get(i, j).ok_or_else(empty_span)?,
                    ),
                    None => (*self.points().get(i, j).ok_or_else(empty_span)?, 1.0),
                };
                let mut h = x;
                for (y, c) in h.iter_mut().zip(c0) {
                    *y -= w * c;
                }
                let size = c0_size * w.abs() + h.iter().fold(0.0f64, |s, x| s.max(x.abs()));
                delta = delta.max(root(D) * gamma(2) * size / w.abs());
                heaviest = heaviest.max(w.abs());
                moved.push(Hom {
                    x: h,
                    w,
                    ex: 0.0,
                    ew: 0.0,
                });
            }
        }
        let point = |l: usize, c: usize| -> Option<Hom<D>> {
            let (i, j) = Self::at(axis, l, c);
            moved.get(i.checked_mul(cols)?.checked_add(j)?).copied()
        };
        let windows = df.spans(across)?;
        // The bound over one piece `[x0, x1]` of knot span `sd` along `axis`, every span
        // across, with the least weight there.
        let on_piece = |sd: usize, piece: [f64; 2]| -> Result<(f64, f64)> {
            let length = piece[1] - piece[0];
            let (mut bound, mut least) = (0.0f64, f64::INFINITY);
            for &(sf, _) in &windows {
                // The rows not zero on this span across, each in Bézier form over the piece:
                // the Euclidean point, its error, the weight and the weight's error.
                let mut rows: Vec<Vec<BezierRow<D>>> = Vec::new();
                for j in sf.checked_sub(df.p).ok_or_else(empty_span)?..=sf {
                    let b =
                        bezier_piece(p, d.k, sd, |i| point(i, j), piece).ok_or_else(empty_span)?;
                    let mut row = Vec::with_capacity(b.len());
                    for h in b {
                        if h.w.partial_cmp(&h.ew) != Some(Ordering::Greater) {
                            return Err(refused(CollapseCause::ContinuedWeight { axis, piece }));
                        }
                        let (e, err) = h
                            .euclid()
                            .ok_or_else(|| refused(CollapseCause::BoundNotFinite))?;
                        row.push((e, err, h.w, h.ew));
                    }
                    rows.push(row);
                }
                let all = || rows.iter().flatten();
                let low = all()
                    .map(|r| (r.2 - r.3) * (1.0 - gamma(2)))
                    .fold(f64::INFINITY, f64::min);
                let high = all()
                    .map(|r| (r.2 + r.3) * (1.0 + gamma(2)))
                    .fold(0.0, f64::max);
                if !(low > 0.0 && high.is_finite()) {
                    return Err(refused(CollapseCause::ContinuedWeight { axis, piece }));
                }
                // With `low * low` normal the weights' products below are, and their rounding
                // is the relative one `gamma` counts.
                if (low * low)
                    .partial_cmp(&f64::MIN_POSITIVE)
                    .is_none_or(Ordering::is_lt)
                {
                    return Err(refused(CollapseCause::WeightProducts));
                }
                least = least.min(low);
                let (mut blo, mut bhi) = ([f64::INFINITY; D], [f64::NEG_INFINITY; D]);
                for r in all() {
                    for ((l, h), x) in blo.iter_mut().zip(bhi.iter_mut()).zip(r.0) {
                        *l = l.min(x);
                        *h = h.max(x);
                    }
                }
                let mut c = [0.0f64; D];
                for ((m, l), h) in c.iter_mut().zip(blo).zip(bhi) {
                    *m = 0.5 * (l + h);
                }
                let radius = all()
                    .map(|r| norm(&minus(r.0, c)) * (1.0 + gamma(6)) + r.1)
                    .fold(0.0, f64::max);
                let at = |j: usize, k: usize| rows.get(j).and_then(|r| r.get(k)).copied();
                // Not finite where the weights' products overflow or the net's points do: each
                // term is refused before a maximum could drop a NaN.
                let finite = |x: f64| -> Result<f64> {
                    if x.is_finite() {
                        Ok(x)
                    } else {
                        Err(refused(CollapseCause::BoundNotFinite))
                    }
                };
                // |R_a − R_b| over every parameter across this span.
                let apart = |a: usize, b: usize| -> Result<f64> {
                    let (mut near, mut cross) = (0.0f64, 0.0f64);
                    for j in 0..rows.len() {
                        let ((ea, xa, wa, va), (eb, xb, wb, vb)) = (
                            at(j, a).ok_or_else(empty_span)?,
                            at(j, b).ok_or_else(empty_span)?,
                        );
                        near = near.max(finite(norm(&minus(ea, eb)) * (1.0 + gamma(6)) + xa + xb)?);
                        for l in 0..rows.len() {
                            let ((_, _, wal, val), (_, _, wbl, vbl)) = (
                                at(l, a).ok_or_else(empty_span)?,
                                at(l, b).ok_or_else(empty_span)?,
                            );
                            let (x, y) = (wa * wbl, wal * wb);
                            let e = (x - y).abs()
                                + gamma(3) * (x.abs() + y.abs())
                                + va * wbl.abs()
                                + wa.abs() * vbl
                                + va * vbl
                                + val * wb.abs()
                                + wal.abs() * vb
                                + val * vb;
                            cross = cross.max(finite(e)?);
                        }
                    }
                    // The weights' part, divided first; below the normal range its rounding is
                    // not relative, and at zero it would leave the weights' move out.
                    let part = finite(cross / (low * low))? * radius;
                    if !(part >= f64::MIN_POSITIVE || radius == 0.0) {
                        return Err(refused(CollapseCause::WeightProducts));
                    }
                    finite(near + part)
                };
                // How far the weights move from one Bézier point to the next, over every row.
                let mut turns = Vec::with_capacity(p);
                let mut most_turn = 0.0f64;
                for k in 0..p {
                    let mut turn = 0.0f64;
                    for j in 0..rows.len() {
                        let ((_, _, wa, va), (_, _, wb, vb)) = (
                            at(j, k).ok_or_else(empty_span)?,
                            at(j, k + 1).ok_or_else(empty_span)?,
                        );
                        turn = turn.max((wb - wa).abs() * (1.0 + UNIT) + va + vb);
                    }
                    most_turn = most_turn.max(turn);
                    turns.push(turn);
                }
                // `ω_(k+1) / Ω` is at most `ω_max / ω_min` of the iso-line's weights, which
                // differ by at most `p` steps of `most_turn`: the smaller of the two bounds.
                let heavy = high.min((low + count(p) * most_turn) * (1.0 + gamma(4)));
                let mut top = 0.0f64;
                for (k, turn) in turns.iter().enumerate() {
                    let step = apart(k, k + 1)?;
                    let mut far = 0.0f64;
                    for m in 0..=p {
                        far = far.max(apart(k, m)?);
                    }
                    top = top.max(heavy * step + turn * far);
                }
                // The quotient by the piece's length and the least weight, then the sums and
                // products, rounded up. A positive `top` whose bound is zero or not normal is
                // refused (the length times the weight overflowed).
                let b = count(p) * top / (length * (1.0 - gamma(1)) * low) * (1.0 + gamma(32));
                if !(b.is_finite() && (b >= f64::MIN_POSITIVE || top == 0.0)) {
                    return Err(refused(CollapseCause::BoundNotFinite));
                }
                bound = bound.max(b);
            }
            Ok((bound, least))
        };
        let pieces = d.spans(along)?;
        let (mut bound, mut least) = (f64::INFINITY, f64::INFINITY);
        'levels: for level in 0..=RATIONAL_BOUND_LEVELS {
            let cuts = 1usize << level;
            let mut at_level = 0.0f64;
            for &(sd, [x0, x1]) in &pieces {
                let cut = |c: usize| {
                    if c == cuts {
                        x1
                    } else {
                        x0 + (x1 - x0) * (count(c) / count(cuts))
                    }
                };
                for c in 0..cuts {
                    let (a, b) = (cut(c), cut(c + 1));
                    // A part of no length is a point of its neighbours' closed parts.
                    if b.partial_cmp(&a) != Some(Ordering::Greater) {
                        continue;
                    }
                    let (here, low) = on_piece(sd, [a, b])?;
                    at_level = at_level.max(here);
                    if level == 0 {
                        least = least.min(low);
                    } else if at_level >= bound {
                        // This level cannot improve on the last.
                        continue 'levels;
                    }
                }
            }
            bound = bound.min(at_level);
            if bound <= target {
                break;
            }
        }
        // The moved net's error: `δ` times `w⁺ Σ |N_i| / W` over the strip, the B-splines'
        // sizes summing to 1 on the range and to at most `(1 + 2 o / h)^p` past it by `o`.
        let beyond = (d.range.0 - along[0]).max(along[1] - d.range.1).max(0.0) * (1.0 + UNIT);
        let grown = if beyond > 0.0 {
            grow(beyond, d.shorter_end()?, p)
        } else {
            1.0
        };
        let eps = delta * heaviest * grown / least * (1.0 + gamma(2 * p + 8));
        if !(bound.is_finite() && eps.is_finite()) {
            return Err(refused(CollapseCause::BoundNotFinite));
        }
        Ok((bound, eps))
    }

    /// A certified bound on how far the surface moves when a point of the strip `along` ×
    /// `across` (`along` on the knot range of `axis` or past either end, `across` across)
    /// moves along `axis` by at most `o` within the strip: on a polynomial net `o` times the
    /// [`Self::partial_bound`] over `across` (past its range by what it reaches past it) with
    /// `axis` past its range by what `along` reaches past it; on a rational net `o B + 2ε` of
    /// the rational bound over the strip, which takes `across` on its range only. Rounded up.
    ///
    /// # Errors
    ///
    /// [`CollapseCause::Strip`] for a strip or a move that is not finite, empty or negative,
    /// and as the bounds are refused.
    pub fn strip_shift_bound(
        &self,
        axis: ParamAxis,
        along: [f64; 2],
        across: [f64; 2],
        o: f64,
    ) -> Result<f64> {
        if !(o >= 0.0
            && o.is_finite()
            && along.iter().chain(&across).all(|x| x.is_finite())
            && along[0] <= along[1]
            && across[0] <= across[1])
        {
            return Err(refused(CollapseCause::Strip));
        }
        // How far the strip `[lo, hi]` reaches past the range `(a, b)`, rounded up.
        let past_by =
            |[lo, hi]: [f64; 2], (a, b): (f64, f64)| (a - lo).max(hi - b).max(0.0) * (1.0 + UNIT);
        let (rd, rf) = (
            self.knot_vector(axis).ends(),
            self.knot_vector(other(axis)).ends(),
        );
        let shift = if self.one_weight() {
            let on = [across[0].clamp(rf.0, rf.1), across[1].clamp(rf.0, rf.1)];
            o * self.partial_bound(axis, on, past_by(along, rd), past_by(across, rf))?
        } else {
            let (bound, eps) = self.rational_partial_bound(axis, along, across, f64::INFINITY)?;
            o * bound + 2.0 * eps
        };
        let shift = shift * (1.0 + gamma(4));
        if shift.is_finite() {
            Ok(shift)
        } else {
            Err(refused(CollapseCause::BoundNotFinite))
        }
    }

    /// A pcurve whose control points run a little past the knot range, put on it: each
    /// control point moved onto the range (along u by at most `o_u`, along v by at most
    /// `o_v`), with a certified bound on how far that moves the surface under the pcurve;
    /// `None` when its control points lie on the range.
    ///
    /// A B-spline is a convex combination of its control points (with positive weights
    /// too), so the moved pcurve lies on the range and each of its points moves by at most
    /// `o_u` along u and `o_v` along v. On a polynomial net the surface moves by at most
    /// `o_u B_u + o_v B_v`, the two [`Self::partial_bound`]s over the moved points' strips.
    /// On a rational net the pcurve may run past one range only: a point moves only where a
    /// control point past it counts, so within the strip of the control points within the
    /// pcurve's degree of one past the range, and the surface moves by at most `o B + 2ε` of
    /// the rational bound there, its parts cut until the bound meets the tolerance. The
    /// displacement is the sum, rounded up.
    ///
    /// # Errors
    ///
    /// [`CollapseCause::Tolerance`] for a tolerance that is not finite or negative,
    /// [`CollapseCause::Periodic`] for a surface periodic along a direction (its parameter
    /// wraps), [`CollapseCause::RationalPastBoth`], [`CollapseCause::Displacement`] where
    /// the displacement is above `tolerance`, and as the bounds are refused.
    pub fn pcurve_onto_knots(
        &self,
        pcurve: &NurbsCurve<2>,
        tolerance: f64,
    ) -> Result<Option<OntoKnots>> {
        if !(tolerance >= 0.0 && tolerance.is_finite()) {
            return Err(refused(CollapseCause::Tolerance { tolerance }));
        }
        for axis in [ParamAxis::U, ParamAxis::V] {
            if self.period(axis).is_some() {
                return Err(refused(CollapseCause::Periodic { axis }));
            }
        }
        let (ru, rv) = (
            self.knot_vector(ParamAxis::U).ends(),
            self.knot_vector(ParamAxis::V).ends(),
        );
        let clamp = |x: f64, (a, b): (f64, f64)| x.clamp(a, b);
        // The overrun past a range, rounded up (its subtraction).
        let over = |x: f64, (a, b): (f64, f64)| (a - x).max(x - b).max(0.0) * (1.0 + UNIT);
        let points = pcurve.points();
        let (mut ou, mut ov) = (0.0f64, 0.0f64);
        let mut hu = [f64::INFINITY, f64::NEG_INFINITY];
        let mut hv = hu;
        for &[u, v] in points {
            (ou, ov) = (ou.max(over(u, ru)), ov.max(over(v, rv)));
            let (cu, cv) = (clamp(u, ru), clamp(v, rv));
            hu = [hu[0].min(cu), hu[1].max(cu)];
            hv = [hv[0].min(cv), hv[1].max(cv)];
        }
        if ou == 0.0 && ov == 0.0 {
            return Ok(None);
        }
        let shift = if self.one_weight() {
            let mut shift = 0.0f64;
            if ou > 0.0 {
                shift += ou * self.partial_bound(ParamAxis::U, hv, ou, ov)?;
            }
            if ov > 0.0 {
                shift += ov * self.partial_bound(ParamAxis::V, hu, ov, 0.0)?;
            }
            shift
        } else {
            if ou > 0.0 && ov > 0.0 {
                return Err(refused(CollapseCause::RationalPastBoth));
            }
            let (axis, o, range, across_range) = if ou > 0.0 {
                (ParamAxis::U, ou, ru, rv)
            } else {
                (ParamAxis::V, ov, rv, ru)
            };
            let degree = pcurve.degree();
            let split = |c: &[f64; 2]| match axis {
                ParamAxis::U => (c[0], c[1]),
                ParamAxis::V => (c[1], c[0]),
            };
            // A point of the pcurve moves only where a control point past the range counts:
            // between control points within the degree of it.
            let mut along = [f64::INFINITY, f64::NEG_INFINITY];
            let mut across = along;
            for (i, c) in points.iter().enumerate() {
                if over(split(c).0, range) == 0.0 {
                    continue;
                }
                for c in points
                    .iter()
                    .take(i + degree + 1)
                    .skip(i.saturating_sub(degree))
                {
                    let (x, y) = split(c);
                    let (x0, y0) = (clamp(x, range), clamp(y, across_range));
                    along = [along[0].min(x).min(x0), along[1].max(x).max(x0)];
                    across = [across[0].min(y0), across[1].max(y0)];
                }
            }
            let (bound, eps) = self.rational_partial_bound(axis, along, across, tolerance / o)?;
            o * bound + 2.0 * eps
        };
        let displacement = shift * (1.0 + gamma(4));
        if displacement
            .partial_cmp(&tolerance)
            .is_none_or(Ordering::is_gt)
        {
            return Err(refused(CollapseCause::Displacement {
                displacement,
                tolerance,
            }));
        }
        let moved = points
            .iter()
            .map(|&[u, v]| [clamp(u, ru), clamp(v, rv)])
            .collect();
        let pcurve = NurbsCurve::new(
            pcurve.knot_vector().clone(),
            moved,
            pcurve.weights().map(<[f64]>::to_vec),
        )
        .map_err(|_| NurbsSurfaceError::Defect {
            why: "a valid pcurve's points moved onto a finite range do not make a curve",
        })?;
        Ok(Some(OntoKnots {
            pcurve,
            displacement,
        }))
    }
}

#[cfg(test)]
mod tests;
