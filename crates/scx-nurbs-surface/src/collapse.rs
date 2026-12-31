// Written for solidcorex. Apache-2.0.
//! Collapsed directions of a NURBS surface (its poles), and the normal approached at one
//! (PT64).
//!
//! The iso-line along `axis` through `uv` (the other parameter held at its value) is the
//! B-spline whose control points are the net's lines across `axis` evaluated at that value
//! (de Boor across, homogeneous for a rational surface). It is one point if and only if those
//! control points are one point: a B-spline basis is a partition of unity with linearly
//! independent functions on each span, so a curve is constant on a span only where the
//! span's control points coincide. With every weight positive (a [`NurbsSurface`] has no
//! other) the line lies in the hull of its control points, so it lies within `reach` of a
//! point when their bounding box's diagonal does. Both questions are decided on the control
//! points, with their rounding bounded (Higham's `γ_n`): no derivative, no sample, no
//! absolute threshold, so the answer is the same at any offset and any scale.
//!
//! [`NurbsSurface::collapsed`] asks one direction (over the iso-line's whole range or a part,
//! a trimmed face's), [`NurbsSurface::collapse`] both, as a [`Collapse`].
//!
//! To rounding is not exactly: a line within its rounding of a point may still move, and the
//! partial along it is then not zero. A proof that drops that partial asks
//! [`NurbsSurface::one_point_exactly`], which compares the control points as numbers.
//!
//! At a pole `S_u × S_v` vanishes, but along a line of parameters `uv + t dir`, `t > 0`, the
//! normal has a limit: with `D = dir_u ∂/∂u + dir_v ∂/∂v`,
//! `S_u × S_v = Σ_k t^k N_k / k!`, `N_k = Σ_m C(k, m) D^m S_u × D^(k−m) S_v`, and the normal
//! tends to the first `N_k` that does not vanish. [`NurbsSurface::pole_normal`] takes the
//! partials to the fourth order on the piece `dir` points into, enclosed
//! ([`NurbsSurface::partials_over_piece`] on the point box), sets the pure partials along a
//! collapsed direction to exact zero (the line along it is one point, so they are
//! identically zero), and sums `N_k` in outward-rounded intervals: `N_k` is certified not to
//! vanish when an interval of it excludes zero. No threshold here either.
//!
//! | solidcore at the pin (`eval/collapse.rs`, `eval/pole.rs`) | here |
//! |---|---|
//! | `Collapse {Neither, U, V, Both}`, `Collapse::of` | [`Collapse`], [`Collapse::of`] |
//! | `collapsed(s, uv, d, reach)`, `collapsed_on(.., range)` (`EvalSurface::Nurbs`) | [`NurbsSurface::collapsed`] with `range` `None` or `Some` |
//! | `collapse(s, uv, reach)` | [`NurbsSurface::collapse`] |
//! | `Hom`, `de_boor`, `Row`, `indices`, `iso_line`, `decide` | private here, the same bounds |
//! | `iso_line`'s mixed-sign branch, `Row`'s points at infinity, 0 / 0 points | none: a [`NurbsSurface`] has positive weights only |
//! | `along` for `Plane`, `Revolved`; `circle`, `radius`, `norms` | none: analytic poles are the analytic surfaces' (`Sphere::poles`, `Cone::pole`, `Torus::pole` in scx-geom) |
//! | `pole::limit_along`, `directional`, `zero_collapsed` | [`NurbsSurface::pole_normal`]: interval sums in place of the pin's error sums over `certified_partials` |
//! | `collapse::certified_partials` | [`NurbsSurface::partials_over_piece`] on a point box (NS4) |
//! | `Surface::get_singularities`, `find_singularities` (p3: sampled sides, two tolerances) | [`NurbsSurface::boundary_collapsed`] at reach 0 and at the tolerance; pole points are [`NurbsSurface::point`] |
//! | `Surface::evaluate_normal_at_singularity` (p5: the mean of 17 sampled normals beside it) | [`NurbsSurface::pole_normal`]: the exact limit |
//! | `Surface::is_singularity` (p5: a short first derivative or a point near a pole) | [`NurbsSurface::collapse`] at `uv` |
//! | `iso_within`, `collapse_near`, `collapse_near_certified`, `onto_range`, `partial_bound`, `bezier_piece`, `rational_partial_bound`, `strip_shift_bound`, `pcurve_onto_knots` | the `near` module: [`NurbsSurface::iso_within`], [`NurbsSurface::collapse_near`], [`NurbsSurface::partial_bound`], [`NurbsSurface::strip_shift_bound`], [`NurbsSurface::pcurve_onto_knots`] |
//! | `EvalError::Refused`, `Malformed`, `Degenerate` | [`CollapseCause`] under [`NurbsSurfaceError::Collapse`] |

use scx_algo::bernstein::binomial;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::certified::{UNIT, above, gamma};
use scx_num::eft::{fma, two_prod};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_SQ;
use scx_nurbs::{Approach, MAX_DEGREE};

use crate::{
    About, Boundary, CollapseCause, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result,
};

/// The directions a surface is collapsed along at a parameter point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Collapse {
    /// Neither iso-line is a point.
    Neither,
    /// The iso-line along u (v held) is one point.
    U,
    /// The iso-line along v (u held) is one point.
    V,
    /// Both are: a doubly degenerate corner.
    Both,
}

impl Collapse {
    /// The verdict from the two answers, u first.
    #[must_use]
    pub const fn of(u: bool, v: bool) -> Self {
        match (u, v) {
            (false, false) => Self::Neither,
            (true, false) => Self::U,
            (false, true) => Self::V,
            (true, true) => Self::Both,
        }
    }

    /// Whether the iso-line along `axis` is one point.
    #[must_use]
    pub const fn along(self, axis: ParamAxis) -> bool {
        matches!(
            (self, axis),
            (Self::Both, _) | (Self::U, ParamAxis::U) | (Self::V, ParamAxis::V)
        )
    }
}

/// The normal approached at a pole ([`NurbsSurface::pole_normal`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoleNormal {
    /// The unit normal, along `S_u × S_v`'s limit.
    pub normal: [f64; 3],
    /// The order `k` of the first term `N_k` certified not to vanish: 0 off a pole.
    pub order: usize,
    /// How far `normal` may be from the unit vector along `N_k`, as a length: the enclosure's
    /// half diagonal over what is left of its middle, and the rounding. Infinite where the
    /// enclosure is wider than its middle is long.
    pub error: f64,
    /// How far from the pole, as a length, one of the terms before `N_k` may still lead over it. 0 where
    /// each of them is zero exactly, and off a pole. By the partials to the fourth order; infinite where
    /// it is not bounded.
    pub passed: f64,
}

/// The least weight whose products with the errors here keep their digits, `2^-970`, about `1e-292`:
/// the least normal number over the spacing of numbers at 1.
const LIGHTEST: f64 = f64::MIN_POSITIVE / f64::EPSILON;

/// What one level of a convex combination loses beside its part of the inputs: each of its two
/// products under the normal range is rounded by up to half the least number, whatever its size. With
/// `2^-1060` for a weight that is `6e-5` of a unit. Twice that here, for the rounding of the bound.
/// Nothing at a coefficient of 0 or 1, where the combination is exact, nor of points all 0.
fn sunk(levels: u32, most: f64) -> f64 {
    if most > 0.0 {
        f64::from(levels) * f64::from_bits(2)
    } else {
        0.0
    }
}

/// A homogeneous point with certified bounds on the rounding of its coordinates (`ex` on
/// each coordinate, `ew` on the weight).
#[derive(Clone, Copy)]
struct Hom<const D: usize> {
    x: [f64; D],
    w: f64,
    ex: f64,
    ew: f64,
}

impl<const D: usize> Hom<D> {
    const ZERO: Self = Self {
        x: [0.0; D],
        w: 0.0,
        ex: 0.0,
        ew: 0.0,
    };

    /// The Euclidean point and a certified bound on its distance from the true one, or
    /// `None` where the weight is not certified positive or a value is not finite.
    fn euclid(self) -> Option<([f64; D], f64)> {
        if !(self.w > self.ew && self.w.is_finite() && self.x.iter().all(|c| c.is_finite())) {
            return None;
        }
        let p = self.x.map(|c| c / self.w);
        let len = norm(&p);
        // The numerator's and the weight's errors over the weight's floor, and the
        // division's own rounding.
        let over = self.w - self.ew;
        let e = if over < LIGHTEST {
            // Divided first: the products would lose their digits.
            root(D) * (self.ex / over) + len * (self.ew / over)
        } else {
            (root(D) * self.ex + len * self.ew) / over
        } + 2.0 * UNIT * len;
        (len.is_finite() && e.is_finite()).then_some((p, e))
    }
}

/// `sqrt(n)` rounded up.
fn root(n: usize) -> f64 {
    let n = u32::try_from(n).map_or(f64::INFINITY, f64::from);
    n.sqrt() * (1.0 + gamma(1))
}

fn norm<const D: usize>(p: &[f64; D]) -> f64 {
    p.iter().map(|c| c * c).sum::<f64>().sqrt()
}

/// The length of `p` where the squares of its parts may leave the range: by the largest of them. To
/// `gamma(8)` of itself, and to the least number.
fn length(p: &[f64; 3]) -> f64 {
    let most = p.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if most > 0.0 && most.is_finite() {
        most * norm(&p.map(|x| x / most))
    } else {
        // nothing, or not finite: a part that is not a number is not lost
        p.iter().map(|x| x.abs()).sum()
    }
}

/// The bounding box of an iso-line's control points, the largest of their rounding bounds, and the
/// largest of the parts of those that go with the points' size: all but what is [`sunk`].
struct Row<const D: usize> {
    lo: [f64; D],
    hi: [f64; D],
    err: f64,
    own: f64,
}

impl<const D: usize> Row<D> {
    const fn new() -> Self {
        Self {
            lo: [f64::INFINITY; D],
            hi: [f64::NEG_INFINITY; D],
            err: 0.0,
            own: 0.0,
        }
    }

    fn push(&mut self, (p, e): ([f64; D], f64), own: f64) {
        for ((lo, hi), c) in self.lo.iter_mut().zip(self.hi.iter_mut()).zip(p) {
            *lo = lo.min(c);
            *hi = hi.max(c);
        }
        self.err = self.err.max(e);
        self.own = self.own.max(own);
    }

    /// The box's diagonal, a certified bound on its error, and the same of the points' own rounding
    /// alone: every point within `err`, so each extent within `2 err` and the diagonal within
    /// `2 √D err`; the extents' differences, squares, sum and root rounded within `γ_(D+3)`.
    fn diameter(&self) -> (f64, [f64; 2]) {
        let mut d = [0.0; D];
        for ((x, lo), hi) in d.iter_mut().zip(self.lo).zip(self.hi) {
            *x = hi - lo;
        }
        let diag = norm(&d);
        let off = |e: f64| 2.0 * root(D) * e + gamma(D + 3) * diag;
        (diag, [off(self.err), off(self.own)])
    }
}

/// Whether a line whose control points' box has diagonal `diameter`, within `err`, is one point to
/// rounding, or within `reach`.
///
/// `own` is the part of `err` that goes with the points' size, and it alone can pass a gap for
/// rounding. What is lost under the normal range is an amount of its own, `6e-5` at a weight of
/// `2^-1060`: a gap within it may be one. Where it is the larger part, the line is a point only by
/// `same`, which says that its points are made of the same numbers.
fn decide(
    diameter: f64,
    [err, own]: [f64; 2],
    reach: f64,
    same: impl FnOnce() -> Result<bool>,
) -> Result<bool> {
    Ok((diameter <= own && (err <= 2.0 * own || same()?))
        || (reach > 0.0 && diameter + err <= reach))
}

/// The first of the `p + 1` control points a B-spline of degree `p` on `knots` with `n` of them is
/// made of at `t` (in the domain).
fn first_read(p: usize, knots: &[f64], n: usize, t: f64) -> usize {
    // the span `t` is in starts at the last of the knots `p..n` that is not after it
    let starts = knots.get(p + 1..n).unwrap_or_default();
    starts.partition_point(|x| *x <= t)
}

/// The control points' index span `[first, end]` of the iso-line of degree `p` on `knots`
/// over `n` points, over its whole range or `range` clamped to it; `None` when the clamped
/// range is empty.
fn indices(p: usize, knots: &[f64], n: usize, range: Option<[f64; 2]>) -> Option<(usize, usize)> {
    let (lo, hi) = (*knots.get(p)?, *knots.get(n)?);
    let (a, b) = match range {
        Some([a, b]) => (a.min(b).max(lo), a.max(b).min(hi)),
        None => (lo, hi),
    };
    if a.is_nan() || b.is_nan() || a > b {
        return None;
    }
    // The last span in [p, n − 1] whose start is at or before `a`, and the last whose start is before `b`.
    let first = first_read(p, knots, n, a);
    let before = knots.get(p + 1..n)?.partition_point(|x| *x < b);
    Some((first, p + before.max(first)))
}

/// The point at `t` (in the domain) of the homogeneous B-spline of degree `p` on `knots`
/// whose control points are `at(i)`, `i < n`, by de Boor's algorithm, with its rounding:
/// the inputs' plus `γ_(12p+4)` of their largest coordinate (each of the `p` levels rounds
/// its coefficient by three operations and its convex combination by four), and what is lost under
/// the normal range ([`sunk`]). `None` for
/// knots or points that do not fit.
fn de_boor<const D: usize>(
    p: usize,
    knots: &[f64],
    n: usize,
    at: impl Fn(usize) -> Option<Hom<D>>,
    t: f64,
) -> Option<Hom<D>> {
    if n <= p {
        return None;
    }
    let first = first_read(p, knots, n, t);
    let (mut q, [ex, ew]) = de_boor_apart(p, knots, first, at, t)?;
    q.ex += ex;
    q.ew += ew;
    Some(q)
}

/// [`de_boor`] with what is lost under the normal range, on each coordinate and on the weight, apart
/// from the point's own rounding. `first` is [`first_read`] at `t`: found once for a row of lines.
fn de_boor_apart<const D: usize>(
    p: usize,
    knots: &[f64],
    first: usize,
    at: impl Fn(usize) -> Option<Hom<D>>,
    t: f64,
) -> Option<(Hom<D>, [f64; 2])> {
    if p > MAX_DEGREE {
        return None;
    }
    let mut d = [Hom::<D>::ZERO; MAX_DEGREE + 1];
    let (mut ex, mut ew, mut sx, mut sw) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (j, slot) in d.iter_mut().take(p + 1).enumerate() {
        let q = at(first + j)?;
        ex = ex.max(q.ex);
        ew = ew.max(q.ew);
        sx = q.x.iter().fold(sx, |s, c| s.max(c.abs()));
        sw = sw.max(q.w.abs());
        *slot = q;
    }
    let mut levels = 0;
    for r in 1..=p {
        let mut mixed = false;
        for j in (r..=p).rev() {
            let i = first + j;
            let lo = *knots.get(i)?;
            let span = *knots.get(i + p + 1 - r)? - lo;
            if !above(span, 0.0) {
                return None;
            }
            let a = (t - lo) / span;
            mixed |= a != 0.0 && a != 1.0;
            let prev = *d.get(j - 1)?;
            let cur = d.get_mut(j)?;
            for (c, q) in cur.x.iter_mut().zip(prev.x) {
                *c = (1.0 - a) * q + a * *c;
            }
            cur.w = (1.0 - a) * prev.w + a * cur.w;
        }
        levels += u32::from(mixed);
    }
    let g = gamma(12 * p + 4);
    let mut out = *d.get(p)?;
    out.ex = ex + g * sx;
    out.ew = ew + g * sw;
    Some((out, [sunk(levels, sx), sunk(levels, sw)]))
}

const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

const fn index(axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    }
}

fn refused(cause: CollapseCause) -> NurbsSurfaceError {
    NurbsSurfaceError::Collapse(cause)
}

impl<const D: usize> NurbsSurface<D> {
    /// Checks `uv` (finite, the parameter across `axis` in its domain) and `reach` (finite,
    /// not negative).
    fn check_collapse(&self, uv: [f64; 2], reach: f64, axes: &[ParamAxis]) -> Result<()> {
        if !(reach.is_finite() && reach >= 0.0) {
            return Err(refused(CollapseCause::Reach { reach }));
        }
        for axis in [ParamAxis::U, ParamAxis::V] {
            let t = uv.get(index(axis)).copied().unwrap_or(f64::NAN);
            if !t.is_finite() {
                return Err(refused(CollapseCause::ParameterNotFinite { axis }));
            }
        }
        for &axis in axes {
            let across = other(axis);
            let t = uv.get(index(across)).copied().unwrap_or(f64::NAN);
            let (lo, hi) = self.knot_vector(across).ends();
            if !(lo <= t && t <= hi) {
                return Err(refused(CollapseCause::ParameterOutside {
                    axis: across,
                    at: t,
                    domain: [lo, hi],
                }));
            }
        }
        Ok(())
    }

    /// Whether the iso-line along `axis` through `uv` (the other parameter held at its
    /// value in `uv`) is one point to rounding, or, for `reach > 0`, lies within `reach` of
    /// one point (its diameter, rounding included, is at most `reach`). Over the line's
    /// whole range for `range` `None`, or over the parameters of `range` along `axis` only
    /// (a trimmed face's; clamped to the domain, either order). Certified on the control
    /// points (module doc).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Collapse`] over [`CollapseCause::ParameterNotFinite`],
    /// [`CollapseCause::ParameterOutside`] (the parameter across `axis` off its domain),
    /// [`CollapseCause::Reach`], [`CollapseCause::Range`] (not finite, or off the domain),
    /// or [`CollapseCause::NotCertified`] (a line point whose rounding is not bounded: an
    /// overflow).
    pub fn collapsed(
        &self,
        axis: ParamAxis,
        uv: [f64; 2],
        reach: f64,
        range: Option<[f64; 2]>,
    ) -> Result<bool> {
        self.line_collapsed(axis, uv, reach, range, &mut |_| Ok(()))
    }

    /// [`Self::collapsed`], paid for: `pay` is called before the points of [`ROW_BLOCK`] lines across
    /// `axis` or fewer are read, with how many control points that is, and its error ends the reading.
    fn line_collapsed(
        &self,
        axis: ParamAxis,
        uv: [f64; 2],
        reach: f64,
        range: Option<[f64; 2]>,
        pay: &mut dyn FnMut(usize) -> Result<()>,
    ) -> Result<bool> {
        self.check_collapse(uv, reach, &[axis])?;
        if let Some(r) = range
            && !r.iter().all(|x| x.is_finite())
        {
            return Err(refused(CollapseCause::Range { axis, range: r }));
        }
        let across = other(axis);
        let t0 = uv.get(index(across)).copied().unwrap_or(f64::NAN);
        let (along_kv, across_kv) = (self.knot_vector(axis), self.knot_vector(across));
        let (pd, kd, nd) = (along_kv.degree(), along_kv.knots(), along_kv.point_count());
        let (po, ko, no) = (
            across_kv.degree(),
            across_kv.knots(),
            across_kv.point_count(),
        );
        let (first, end) = indices(pd, kd, nd, range).ok_or_else(|| {
            refused(CollapseCause::Range {
                axis,
                range: range.unwrap_or([f64::NAN; 2]),
            })
        })?;
        // The net's point `along` (index along `axis`) and `across`.
        let net = |along: usize, across: usize| -> Option<Hom<D>> {
            let (i, j) = match axis {
                ParamAxis::U => (along, across),
                ParamAxis::V => (across, along),
            };
            match self.weighted_points().zip(self.weights()) {
                Some((wp, w)) => Some(Hom {
                    x: *wp.get(i, j)?,
                    w: *w.get(i, j)?,
                    ex: 0.0,
                    ew: 0.0,
                }),
                None => Some(Hom {
                    x: *self.points().get(i, j)?,
                    w: 1.0,
                    ex: 0.0,
                    ew: 0.0,
                }),
            }
        };
        let rational = self.weights().is_some();
        // every line is read at `t0`, from the same points across
        let from = first_read(po, ko, no, t0);
        let mut row = Row::<D>::new();
        for j in first..=end {
            if (j - first) % ROW_BLOCK == 0 {
                pay((end + 1 - j).min(ROW_BLOCK) * (po + 1))?;
            }
            let (mut q, [ex, mut ew]) = de_boor_apart(po, ko, from, |i| net(j, i), t0).ok_or(
                NurbsSurfaceError::Defect {
                    why: "a valid surface's line does not fit its knots",
                },
            )?;
            if !rational {
                // A polynomial surface's weight is exactly one, not the rounded sum of its
                // basis.
                q.w = 1.0;
                q.ew = 0.0;
                ew = 0.0;
            }
            let bounded = |q: Hom<D>| {
                let e = q.euclid();
                e.ok_or_else(|| refused(CollapseCause::NotCertified { axis, uv }))
            };
            let (_, own) = bounded(q)?;
            q.ex += ex;
            q.ew += ew;
            row.push(bounded(q)?, own);
        }
        let (diag, errs) = row.diameter();
        if !(diag.is_finite() && errs.iter().all(|e| e.is_finite())) {
            return Err(refused(CollapseCause::NotCertified { axis, uv }));
        }
        // Every line's points that are read at `t0`, equal to the bit to the first line's.
        let same = || {
            for start in (first..=end).step_by(ROW_BLOCK) {
                let block = start..(end + 1).min(start + ROW_BLOCK);
                pay(block.len() * (po + 1))?;
                for i in from..=from + po {
                    let one = net(first, i).map(|h| (h.x, h.w));
                    if !block.clone().all(|j| net(j, i).map(|h| (h.x, h.w)) == one) {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        };
        decide(diag, errs, reach, same)
    }

    /// Which directions are collapsed at `uv` ([`Self::collapsed`] along u and along v, each
    /// over its whole range), exactly to rounding at `reach` 0, or within `reach`.
    ///
    /// # Errors
    ///
    /// As [`Self::collapsed`]; both parameters must be in the domain.
    pub fn collapse(&self, uv: [f64; 2], reach: f64) -> Result<Collapse> {
        self.check_collapse(uv, reach, &[ParamAxis::U, ParamAxis::V])?;
        Ok(Collapse::of(
            self.collapsed(ParamAxis::U, uv, reach, None)?,
            self.collapsed(ParamAxis::V, uv, reach, None)?,
        ))
    }

    /// Whether the natural boundary `side` is one point (a pole side), to rounding at
    /// `reach` 0 or within `reach`: [`Self::collapsed`] along the side at its parameter.
    /// The pin's `GetSingularities` sampled each side's speed and box against two
    /// tolerances; here the side's control points decide, and its `singular` and
    /// `approx_singular` bits are this at reach 0 and at the approximation tolerance.
    ///
    /// # Errors
    ///
    /// As [`Self::collapsed`] ([`CollapseCause::Reach`], [`CollapseCause::NotCertified`]).
    pub fn boundary_collapsed(&self, side: Boundary, reach: f64) -> Result<bool> {
        // At reach 0 the answer is the net's alone: kept at its first ask, an error not kept.
        if reach == 0.0
            && let Some(cell) = self.pole_side_cell(side)
        {
            if let Some(&kept) = cell.get() {
                return Ok(kept);
            }
            let found = self.side_collapsed(side, reach, &mut |_| Ok(()))?;
            return Ok(*cell.get_or_init(|| found));
        }
        self.side_collapsed(side, reach, &mut |_| Ok(()))
    }

    /// [`Self::boundary_collapsed`] for a search with a budget: a unit for every control point read,
    /// paid for a block of the side at a time with `stop` asked, and nothing kept.
    ///
    /// # Errors
    ///
    /// As [`Self::boundary_collapsed`]; [`NurbsSurfaceError::Exhausted`] when `budget` runs out and
    /// [`NurbsSurfaceError::Stopped`] when `stop` is set: the side is then not told.
    pub fn boundary_collapsed_within(
        &self,
        side: Boundary,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        self.side_collapsed(side, reach, &mut |reads| {
            stop.check().map_err(NurbsSurfaceError::Stopped)?;
            let paid = budget.charge(reads as u64);
            paid.map_err(NurbsSurfaceError::Exhausted)
        })
    }

    /// Whether the iso-line along `axis` at the parameter `at` across it is proved to be one point,
    /// as numbers: no rounding is allowed for, unlike [`Self::collapsed`] at reach 0. Then the
    /// partials along the line are exactly zero on it.
    ///
    /// Proved where the line's control points are a row of the net itself: at a clamped end, or
    /// at a knot across `axis` as often repeated as the degree. That row is the one of the
    /// domain's own spans that end at `at`, the spans the line is evaluated on: knots repeated
    /// before the first of them (or past the last) belong to rows the line does not read. `false`
    /// where the spans on the two sides of `at` read two rows. The row is one point if and only
    /// if its homogeneous points `(w P, w)` are proportional, `w_0 X_i = w_i X_0`, which the exact
    /// products settle (the weights are positive). `false` for any other line, and where a
    /// product leaves the range its error is exact in.
    #[must_use]
    pub fn one_point_exactly(&self, axis: ParamAxis, at: f64) -> bool {
        let Some(row) = self.row_at(axis, at) else {
            return false;
        };
        let homogeneous = |j: usize| -> Option<([f64; D], f64)> {
            let (i, j) = along(axis, row, j);
            match self.weighted_points().zip(self.weights()) {
                Some((wp, w)) => Some((*wp.get(i, j)?, *w.get(i, j)?)),
                None => Some((*self.points().get(i, j)?, 1.0)),
            }
        };
        let Some((x0, w0)) = homogeneous(0) else {
            return false;
        };
        (1..self.knot_vector(axis).point_count()).all(|j| {
            homogeneous(j).is_some_and(|(x, w)| {
                x.iter()
                    .zip(x0)
                    .all(|(&x, x0)| same_product([x, w0], [x0, w]))
            })
        })
    }

    /// The row of the net along `axis` the iso-line at `at` across it is, where it is one
    /// ([`Self::one_point_exactly`]).
    fn row_at(&self, axis: ParamAxis, at: f64) -> Option<usize> {
        let across = self.knot_vector(other(axis));
        let (p, n) = (across.degree(), across.point_count());
        let k = across.knots();
        // the row whose basis function is one at `at`, every other zero, on each nonempty span
        // of the domain that ends there: `at` fills the row's inner knots, the span's own among them
        #[allow(clippy::float_cmp)] // a row of the net is met at the knot itself
        let row_of = |span: usize| -> Option<Option<usize>> {
            let (lo, hi) = (*k.get(span)?, *k.get(span + 1)?);
            if !(lo < hi && (lo == at || hi == at)) {
                return None;
            }
            let row = if lo == at { span - p } else { span };
            let inner = k.get(row + 1..=row + p)?;
            Some((!inner.is_empty() && inner.iter().all(|&x| x == at)).then_some(row))
        };
        let mut rows = (p..n).filter_map(row_of);
        let row = rows.next()??;
        rows.all(|r| r == Some(row)).then_some(row)
    }

    /// What rounding the products left on the rows the iso-lines along `axis` at `ats` are
    /// ([`Self::one_point_exactly`] says which), where the stored homogeneous points `H` of each are one
    /// point's products rounded (row `PF7505`): there is a `Q` with `H = fl(w Q)`, bit for bit, at every
    /// control of the row. Each coordinate of `Q` is looked for alone, among the numbers within two of
    /// the first control's quotient. It is read off the stored numbers and says nothing of how
    /// the net was made; and nothing of the side of the stored surface, which may turn beside such a row.
    ///
    /// `None` for a net with no weights, where a line is no row, a row has no such `Q`, or a product
    /// leaves the range its error is exact in.
    #[must_use]
    pub fn rows_rounding(&self, axis: ParamAxis, ats: &[f64]) -> Option<RowsRounding<D>> {
        let (w, h) = (self.weights()?, self.weighted_points()?);
        let count = self.knot_vector(axis).point_count();
        let (nr, nc) = (h.nrows(), h.ncols());
        let mut errors = vec![[0.0; D]; nr * nc];
        let mut points = Vec::with_capacity(ats.len());
        let mut by = 0.0_f64;
        for &at in ats {
            let row = self.row_at(axis, at)?;
            let controls = (0..count)
                .map(|j| {
                    let (i, j) = along(axis, row, j);
                    Some((i * nc + j, h.get(i, j)?, *w.get(i, j)?))
                })
                .collect::<Option<Vec<_>>>()?;
            let &(_, first, w0) = controls.first()?;
            let mut q = [0.0; D];
            for (d, (q, h0)) in q.iter_mut().zip(first).enumerate() {
                #[allow(clippy::float_cmp)] // the stored product itself, not one near it
                let makes = |x: f64| {
                    controls.iter().all(|&(_, h, w)| {
                        product_and_error(x, w)
                            .zip(h.get(d))
                            .is_some_and(|((p, _), &h)| p == h)
                    })
                };
                *q = near_quotient(h0 / w0).into_iter().find(|&x| makes(x))?;
            }
            for (k, _, w) in controls {
                let e = errors.get_mut(k)?;
                for (e, &q) in e.iter_mut().zip(&q) {
                    // `H - w Q`, exactly: `w Q` is its rounded product `H` and that product's error
                    *e = -product_and_error(q, w)?.1;
                }
                by = by.max(length_over(e, w));
            }
            points.push(q);
        }
        let net = Self::from_homogeneous(
            self.knot_vector(ParamAxis::U).clone(),
            self.knot_vector(ParamAxis::V).clone(),
            Net::new(nr, nc, errors).ok()?,
            w.clone(),
        )
        .ok()?
        .with_periods_of(self.periods());
        by.is_finite().then_some(RowsRounding { net, by, points })
    }

    /// How far the net's row along `axis` at the low or the `high` end across it stands off one point,
    /// as [`Self::one_point_exactly`] and [`Self::rows_rounding`] find it: 0 where it is one as
    /// numbers; where the stored products are one point's, rounded, an upper bound of how far any
    /// point of the row is from that point, if it is under `within`. `None` for any other row, and
    /// for an end that is not clamped.
    ///
    /// For a search with a budget (row PF10695): only the row is read and nothing is kept of it.
    /// `pay` is called before every block of [`ROW_BLOCK`] controls or fewer, with how many it is, also
    /// for a candidate that is not the point, and its error ends the reading.
    ///
    /// # Errors
    ///
    /// Those of `pay`.
    pub(crate) fn end_row_stands(
        &self,
        (axis, high): (ParamAxis, bool),
        within: f64,
        pay: &mut dyn FnMut(usize) -> Result<()>,
    ) -> Result<Option<f64>> {
        let Some(row) = self.end_row(axis, high) else {
            return Ok(None);
        };
        let count = self.knot_vector(axis).point_count();
        let read = |j: usize| -> Option<([f64; D], f64)> {
            let (i, j) = along(axis, row, j);
            match self.weighted_points().zip(self.weights()) {
                Some((h, w)) => Some((*h.get(i, j)?, *w.get(i, j)?)),
                None => Some((*self.points().get(i, j)?, 1.0)),
            }
        };
        // whether the row's controls from the one numbered `from` on all pass `holds`
        let mut all = |from: usize, holds: &mut dyn FnMut([f64; D], f64) -> bool| -> Result<bool> {
            for start in (from..count).step_by(ROW_BLOCK) {
                let block = start..count.min(start + ROW_BLOCK);
                pay(block.len())?;
                for j in block {
                    if !read(j).is_some_and(|(h, w)| holds(h, w)) {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        };
        let Some((first, w0)) = read(0) else {
            return Ok(None);
        };
        let mut one = |h: [f64; D], w: f64| {
            let mut each = h.iter().zip(first);
            each.all(|(&x, x0)| same_product([x, w0], [x0, w]))
        };
        if all(1, &mut one)? {
            return Ok(Some(0.0));
        }
        if self.weights().is_none() {
            return Ok(None);
        }
        let mut q = [0.0; D];
        for (d, (q, h0)) in q.iter_mut().zip(first).enumerate() {
            let mut found = None;
            for x in near_quotient(h0 / w0) {
                #[allow(clippy::float_cmp)] // the stored product itself, not one near it
                let mut makes = |h: [f64; D], w: f64| {
                    product_and_error(x, w)
                        .zip(h.get(d))
                        .is_some_and(|((p, _), &h)| p == h)
                };
                if all(0, &mut makes)? {
                    found = Some(x);
                    break;
                }
            }
            let Some(x) = found else {
                return Ok(None);
            };
            *q = x;
        }
        let mut by = 0.0_f64;
        let near = all(0, &mut |_, w| {
            let mut e = [0.0; D];
            for (e, q) in e.iter_mut().zip(q) {
                let Some((_, error)) = product_and_error(q, w) else {
                    return false;
                };
                *e = error;
            }
            let far = length_over(&e, w);
            by = by.max(far);
            far < within
        })?;
        Ok(near.then_some(by))
    }

    /// The row of the net along `axis` at the low or the `high` end across it, `None` where that end
    /// is not clamped: [`Self::row_at`] there, found by search in the sorted knots.
    fn end_row(&self, axis: ParamAxis, high: bool) -> Option<usize> {
        let across = self.knot_vector(other(axis));
        if !across.is_clamped() {
            return None;
        }
        let (k, (lo, hi)) = (across.knots(), across.ends());
        if high {
            // the last span ends at the first knot there, and its last point is the row
            k.partition_point(|&x| x < hi).checked_sub(1)
        } else {
            // the first span starts at the last knot there, and its first point is the row
            k.partition_point(|&x| x <= lo)
                .checked_sub(across.degree() + 1)
        }
    }

    /// [`Self::boundary_collapsed`], worked out.
    fn side_collapsed(
        &self,
        side: Boundary,
        reach: f64,
        pay: &mut dyn FnMut(usize) -> Result<()>,
    ) -> Result<bool> {
        let (lo, hi) = (self.domain().min(), self.domain().max());
        let at = match side {
            Boundary::UMin | Boundary::VMin => [lo.x, lo.y],
            Boundary::UMax => [hi.x, lo.y],
            Boundary::VMax => [lo.x, hi.y],
        };
        self.line_collapsed(side.along(), at, reach, None, pay)
    }
}

/// What [`NurbsSurface::rows_rounding`] finds on a net's rows.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RowsRounding<const D: usize> {
    /// The net whose homogeneous points are the products' errors `H - w Q`, exact, on those rows and
    /// zero elsewhere, on the same knots and weights. The surface less this one has the point `Q` on each
    /// row, exactly, and every other homogeneous point as stored.
    pub net: NurbsSurface<D>,
    /// An upper bound of the length of any point of [`RowsRounding::net`]: each is a mean of the
    /// quotients `(H - w Q) / w` by positive weights.
    pub by: f64,
    /// Each row's `Q`, in the order asked.
    pub points: Vec<[f64; D]>,
}

/// The most controls of a row [`NurbsSurface::end_row_stands`] reads for one payment, and the most lines
/// `line_collapsed` does.
pub(crate) const ROW_BLOCK: usize = 64;

/// The numbers a stored product by a weight may be of, whose quotient by it is `x`: within two of
/// it, the nearest first.
const fn near_quotient(x: f64) -> [f64; 5] {
    let (up, down) = (x.next_up(), x.next_down());
    [x, up, down, up.next_up(), down.next_down()]
}

/// An upper bound of the length of `e / w`.
fn length_over<const D: usize>(e: &[f64; D], w: f64) -> f64 {
    let square = |&e: &f64| (Ivl::from(e) / Ivl::from(w)).square();
    let sum = e.iter().map(square).fold(Ivl::from(0.0), |a, b| a + b);
    sum.sqrt().hi
}

/// The index in the net of the `j`th point of its row `row` along `axis`.
const fn along(axis: ParamAxis, row: usize, j: usize) -> (usize, usize) {
    match axis {
        ParamAxis::U => (j, row),
        ParamAxis::V => (row, j),
    }
}

/// `a b` as its rounded product and that product's error, exactly; `None` where the product is so
/// large or so small that its error may not be a number of the format.
pub(crate) fn product_and_error(a: f64, b: f64) -> Option<(f64, f64)> {
    let (p, e) = two_prod(a, b);
    let whole = a == 0.0 || b == 0.0 || (1e-280..=1e280).contains(&p.abs());
    whole.then_some((p, e))
}

/// How far a side's homogeneous coordinate `x` of weight `w` is from the product `a w`, where that is
/// `a` to the pin's `gamma(32)` (`detect_pole`); `None` where it is farther, or where the numbers
/// cannot tell. What is allowed past the rounding is of the point `x / w`, never of `x` alone, which a
/// small weight makes any distance: `f64::MIN_POSITIVE` of the point, and what a product
/// loses under the least normal number, `2^-52` of the point at most. A weight that is not normal has no
/// such bound, and a product past the range is near nothing.
pub(crate) fn near_product(x: f64, a: f64, w: f64) -> Option<f64> {
    if !w.is_normal() {
        return None;
    }
    let least = f64::from_bits(1);
    let allowed = gamma(32) * (x.abs() + a.abs() * w) + f64::MIN_POSITIVE * w + least;
    let miss = fma(-a, w, x).abs();
    (allowed.is_finite() && miss <= allowed).then_some(miss)
}

/// Whether `a b = c d` as real numbers. `false` where a product is so large or so small that its
/// rounding error may not be a number of the format.
#[allow(clippy::float_cmp)] // the two parts of an exact product are compared as numbers
pub(crate) fn same_product([a, b]: [f64; 2], [c, d]: [f64; 2]) -> bool {
    // the rounded product and its error are one pair for one real number
    product_and_error(a, b)
        .zip(product_and_error(c, d))
        .is_some_and(|((p, e), (q, f))| p == q && e == f)
}

/// The highest order of partial the pole normal reads.
const ORDER: usize = 4;

/// `x^n` as a point interval's power, rounded outward.
fn power(x: f64, n: usize) -> Ivl {
    (0..n).fold(Ivl::from(1.0), |acc, _| acc.mul_ulp(Ivl::from(x)))
}

fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [
        a1.mul_ulp(b2).sub_ulp(a2.mul_ulp(b1)),
        a2.mul_ulp(b0).sub_ulp(a0.mul_ulp(b2)),
        a0.mul_ulp(b1).sub_ulp(a1.mul_ulp(b0)),
    ]
}

impl NurbsSurface<3> {
    /// The unit normal approached at `uv` along the parameter direction `dir` (from `uv`
    /// into the domain), and the order of the first non-vanishing term of `S_u × S_v`'s
    /// expansion along it (module doc). Off a pole it is the normal at `uv` on the piece
    /// `dir` points into, order 0. The collapsed directions are [`Self::collapse`]'s at
    /// `reach`: 0 for exact poles, more for a pole an importer left spread within it (its
    /// pure partials along the collapsed direction then read as zero).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Collapse`] over [`CollapseCause::Direction`] (`dir` zero or not
    /// finite), [`CollapseCause::HighOrderPole`] (every term to order 3 may vanish: a pole of
    /// higher order, or one this enclosure cannot separate from zero), and the errors of
    /// [`Self::collapse`] and [`Self::partials_over_piece`].
    pub fn pole_normal(&self, uv: [f64; 2], dir: [f64; 2], reach: f64) -> Result<PoleNormal> {
        let side = |x: f64| {
            if x < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        self.pole_normal_on(uv, dir.map(side), dir, reach)
    }

    /// [`Self::pole_normal`] on the piece `sides` picks at a knot of each direction, for a `dir`
    /// that does not say: one straight into the net from a pole's side runs along the knot line
    /// it starts on, and the pieces to its two sides may have two limits.
    ///
    /// # Errors
    ///
    /// As [`Self::pole_normal`].
    pub fn pole_normal_on(
        &self,
        uv: [f64; 2],
        sides: [Approach; 2],
        dir: [f64; 2],
        reach: f64,
    ) -> Result<PoleNormal> {
        self.pole_normal_from(uv, sides, dir, reach, 0)
    }

    /// [`Self::pole_normal_on`] by the first term of order `from` or more that is certified not to
    /// vanish. The terms before it count as passed over, whether they vanish or not:
    /// [`PoleNormal::passed`] says over what length one of them may lead.
    ///
    /// # Errors
    ///
    /// As [`Self::pole_normal`].
    pub fn pole_normal_from(
        &self,
        uv: [f64; 2],
        sides: [Approach; 2],
        dir: [f64; 2],
        reach: f64,
        from: usize,
    ) -> Result<PoleNormal> {
        if !(dir.iter().all(|x| x.is_finite()) && dir.iter().any(|x| *x != 0.0)) {
            return Err(refused(CollapseCause::Direction { dir }));
        }
        let verdict = self.collapse(uv, reach)?;
        let [u, v] = uv;
        let [a, b] = dir;
        let span = |axis: ParamAxis, t: f64, side: Approach| {
            self.knot_vector(axis)
                .span(t, side)
                .map_err(|cause| NurbsSurfaceError::Basis { axis, cause })
        };
        let [su, sv] = sides;
        let spans = [span(ParamAxis::U, u, su)?, span(ParamAxis::V, v, sv)?];
        let mut jet =
            self.partials_over_piece::<ORDER>(spans, [Ivl::from(u), Ivl::from(v)], About::Middle)?;
        // The pure partials along a collapsed direction are identically zero.
        for n in 1..=ORDER {
            for (axis, (i, j)) in [(ParamAxis::U, (n, 0)), (ParamAxis::V, (0, n))] {
                if verdict.along(axis)
                    && let Some(x) = jet.get_mut(i, j)
                {
                    *x = [Ivl::from(0.0); 3];
                }
            }
        }
        let zero = [Ivl::from(0.0); 3];
        // `D^m` of `S_u` (`first` U) or `S_v` (V).
        let directional = |first: ParamAxis, m: usize| -> [Ivl; 3] {
            (0..=m).fold(zero, |acc, r| {
                let (i, j) = match first {
                    ParamAxis::U => (r + 1, m - r),
                    ParamAxis::V => (r, m - r + 1),
                };
                let s = jet.get(i, j).unwrap_or([Ivl::whole(); 3]);
                let c = Ivl::from(binomial(m, r))
                    .mul_ulp(power(a, r))
                    .mul_ulp(power(b, m - r));
                let mut out = acc;
                for (o, x) in out.iter_mut().zip(s) {
                    *o = o.add_ulp(x.mul_ulp(c));
                }
                out
            })
        };
        // the most each term passed over may be, as a length
        let mut before = [0.0; ORDER];
        for k in 0..ORDER {
            let mut n = zero;
            for m in 0..=k {
                let term = cross(
                    directional(ParamAxis::U, m),
                    directional(ParamAxis::V, k - m),
                );
                let c = Ivl::from(binomial(k, m));
                for (o, x) in n.iter_mut().zip(term) {
                    *o = o.add_ulp(x.mul_ulp(c));
                }
            }
            if k >= from && n.iter().any(|x| x.lo > 0.0 || x.hi < 0.0) {
                let mid = n.map(Ivl::mid);
                let len = length(&mid);
                // under the normal range a length has no bound of its own
                if len >= f64::MIN_POSITIVE && len.is_finite() {
                    // two vectors within `off` of each other, the shorter at least `len - off`
                    // long, have directions within `2 off / (len - off)` of each other
                    let off = length(&n.map(|x| 0.5 * (x.hi - x.lo))).next_up();
                    let error = if off < len {
                        2.0 * off / (len - off) * (1.0 + gamma(16)) + gamma(16)
                    } else {
                        f64::INFINITY
                    };
                    // `t^j N_j / j!` is the longer of the two up to `t^(k-j) = k! |N_j| / (j! |N_k|)`
                    let factorial = |n: usize| (1..=n).fold(1.0, |acc, i| acc * i as f64);
                    let mut to = 0.0_f64;
                    for (j, &most) in before.iter().enumerate().take(k) {
                        if most > 0.0 {
                            let ratio = if off < len {
                                most / (len - off) * factorial(k) / factorial(j)
                            } else {
                                f64::INFINITY
                            };
                            to = to.max(fmath::powf(ratio, 1.0 / (k - j) as f64));
                        }
                    }
                    let passed = if to > 0.0 {
                        // `D^m S = a D^(m-1) S_u + b D^(m-1) S_v`
                        let reached = |m: usize| {
                            let (du, dv) = (
                                directional(ParamAxis::U, m - 1),
                                directional(ParamAxis::V, m - 1),
                            );
                            let mags = |d: [Ivl; 3]| length(&d.map(Ivl::mag)).next_up();
                            // one factor at a time: a power of `to` alone may leave the range
                            (0..m).fold(a.abs() * mags(du) + b.abs() * mags(dv), |x, _| x * to)
                                / factorial(m)
                        };
                        let sum: f64 = (1..=ORDER).map(reached).sum();
                        if sum.is_finite() {
                            sum * (1.0 + gamma(64))
                        } else {
                            f64::INFINITY
                        }
                    } else {
                        0.0
                    };
                    return Ok(PoleNormal {
                        normal: mid.map(|x| x / len),
                        order: k,
                        error,
                        passed,
                    });
                }
            }
            if let Some(most) = before.get_mut(k) {
                *most = match length(&n.map(Ivl::mag)) {
                    0.0 => 0.0,
                    long => (long * (1.0 + gamma(8))).next_up(),
                };
            }
        }
        Err(refused(CollapseCause::HighOrderPole { uv, dir }))
    }

    /// `uv`, a point of a face's own chart, as the net's parameters: a parameter along a
    /// direction the net repeats in ([`Self::period`]) that lies past the knots' range (a face
    /// across a closed net's end runs on past it) is moved by whole periods onto the range, to
    /// the end the way in `dir` leaves from where it lands on one. A parameter on the range is
    /// kept as it is. The pin's `limit_normal` asks its evaluator at the same point of the net.
    #[must_use]
    #[allow(clippy::float_cmp)] // an end of the range is met at the knot itself
    pub fn on_range(&self, uv: [f64; 2], dir: [f64; 2]) -> [f64; 2] {
        let (lo, hi) = (self.domain().min(), self.domain().max());
        let wrap = |x: f64, d: f64, (a, b): (f64, f64), axis: ParamAxis| {
            let Some(period) = self.period(axis) else {
                return x;
            };
            if (a..=b).contains(&x) || !(period > 0.0 && x.is_finite()) {
                return x;
            }
            let y = (x - ((x - a) / period).floor() * period).clamp(a, b);
            if y == a && d < 0.0 {
                b
            } else if y == b && d > 0.0 {
                a
            } else {
                y
            }
        };
        let ([u, v], [du, dv]) = (uv, dir);
        [
            wrap(u, du, (lo.x, hi.x), ParamAxis::U),
            wrap(v, dv, (lo.y, hi.y), ParamAxis::V),
        ]
    }
}

/// A pole's normal from [`NurbsSurface::pole_normal_or_mean`]: the certified limit, or the
/// pin's sampled mean where the limit cannot be read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PoleNormalRead {
    /// The certified limit ([`NurbsSurface::pole_normal`]).
    Limit(PoleNormal),
    /// The pin's mean of sampled normals beside the pole, where the limit refused
    /// [`CollapseCause::HighOrderPole`]: [`Basis::Sampled`], owed [`Owed::PoleNormalMean`]
    /// ([`MEAN_BASIS`]).
    Mean {
        /// The unit mean normal.
        normal: [f64; 3],
    },
}

impl PoleNormalRead {
    /// The unit normal, whichever arm gave it.
    #[must_use]
    pub const fn normal(&self) -> [f64; 3] {
        match self {
            Self::Limit(p) => p.normal,
            Self::Mean { normal } => *normal,
        }
    }

    /// What the normal rests on: `None` for the certified limit, the debt for the mean.
    #[must_use]
    pub fn owed(&self) -> Option<Owed> {
        match self {
            Self::Limit(_) => None,
            Self::Mean { .. } => MEAN_BASIS.owed(),
        }
    }
}

/// The basis of a [`PoleNormalRead::Mean`]: read at samples.
pub const MEAN_BASIS: Basis = Basis::Sampled {
    owed: Owed::PoleNormalMean,
};

/// The normals [`NurbsSurface::pole_normal_or_mean`]'s mean sums (the pin's loop count).
const MEAN_SAMPLES: u32 = 17;
/// The fraction of the domain the mean's iso line stands off the pole (the pin's `/ 100.00`).
const MEAN_STEP_OFF: f64 = 100.0;

impl NurbsSurface<3> {
    /// The normal at a pole `uv`, approached along `dir`: a named fork (site class `pending`,
    /// [`Owed::PoleNormalMean`]). The certified limit, [`Self::pole_normal`], answers first in
    /// every mode; where it refuses [`CollapseCause::HighOrderPole`], the pin's
    /// `Surface::evaluate_normal_at_singularity` (p5) answers, marked sampled: a route by
    /// the limit's answer, the pin's only method there (PORT FIRST, 12-14), not a retry of
    /// the same question.
    ///
    /// The mean: where the iso line along v through `uv` is one point ([`Collapse::V`]),
    /// the normalised sum of the unit normals at 17 parameters `v_i = v0 + i/17 (v1 - v0)` of
    /// the v range on the iso line `u + du`, `du` a hundredth of the u range (`u - du` where
    /// that steps past the domain); along u the same with the roles swapped. Each normal is
    /// read on the pieces below (the pin's `Side::Left`). It does not depend on `dir`. Where
    /// the partial across the collapsed line vanishes at `uv` too (a cone's apex: the pin's
    /// `is_singularity` reads `Both` there and refuses), there is no mean.
    ///
    /// # Errors
    ///
    /// Those of [`Self::pole_normal`] other than `HighOrderPole`; `HighOrderPole` itself
    /// where the mean cannot be read either: a point collapsed along both directions or
    /// along neither, or whose partial across the collapsed line vanishes (the pin errs or
    /// reads no pole there), a sampled normal that vanishes
    /// (the pin's `Unitize` failing), or a sum of zero (`NormalsCancel` in the pin); the
    /// errors of [`Self::jet`] at a sample.
    pub fn pole_normal_or_mean(
        &self,
        uv: [f64; 2],
        dir: [f64; 2],
        reach: f64,
    ) -> Result<PoleNormalRead> {
        match self.pole_normal(uv, dir, reach) {
            Ok(p) => Ok(PoleNormalRead::Limit(p)),
            Err(NurbsSurfaceError::Collapse(CollapseCause::HighOrderPole { .. })) => {
                // sampled: PoleNormalMean, the pin's only method for this pole.
                match self.mean_normal(uv, reach)? {
                    Some(normal) => Ok(PoleNormalRead::Mean { normal }),
                    None => Err(refused(CollapseCause::HighOrderPole { uv, dir })),
                }
            }
            Err(e) => Err(e),
        }
    }

    /// The pin's mean of sampled normals beside a pole ([`Self::pole_normal_or_mean`]):
    /// `None` where it has none.
    fn mean_normal(&self, uv: [f64; 2], reach: f64) -> Result<Option<[f64; 3]>> {
        // The iso line held fixed runs across the collapsed one: along v collapsed, u steps.
        let steps_u = match self.collapse(uv, reach)? {
            Collapse::V => true,
            Collapse::U => false,
            Collapse::Both | Collapse::Neither => return Ok(None),
        };
        // The pin's `is_singularity` reads the pole `Both` (and its mean sums nothing, so it
        // refuses `NormalsCancel`) where the partial across the collapsed line vanishes too,
        // `|S_across|² < EFF_ZERO_SQ` (its first test, ported with its constant): a cone's
        // apex, where no one normal exists. Its nearly-zero branch (a ratio of the two partials
        // and a second-derivative test on its non-zero-derivative evaluator) is not ported.
        let jet = self.jet::<1>(uv, [Approach::Below; 2])?;
        let across = if steps_u {
            jet.get(1, 0)
        } else {
            jet.get(0, 1)
        };
        if across.is_none_or(|d| d.iter().map(|x| x * x).sum::<f64>() < EFF_ZERO_SQ) {
            return Ok(None);
        }
        let [u, v] = uv;
        let (lo, hi) = (self.domain().min(), self.domain().max());
        // (the stepped parameter, its range; the running parameter's range)
        let ((at, s_lo, s_hi), (r_lo, r_hi)) = if steps_u {
            ((u, lo.x, hi.x), (lo.y, hi.y))
        } else {
            ((v, lo.y, hi.y), (lo.x, hi.x))
        };
        let delta = (s_hi - s_lo) / MEAN_STEP_OFF;
        let mut held = at + delta;
        if held > s_hi {
            held = at - delta;
        }
        let mut sum = [0.0; 3];
        for i in 0..MEAN_SAMPLES {
            // The pin's `uv_domain.evaluate(t, t)`: the low end plus `t` of the range.
            let r = r_lo + f64::from(i) / f64::from(MEAN_SAMPLES) * (r_hi - r_lo);
            let point = if steps_u { [held, r] } else { [r, held] };
            let jet = self.jet::<1>(point, [Approach::Below; 2])?;
            let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
                return Ok(None);
            };
            let n = cross_f(su, sv);
            let len = norm(&n);
            if !(len > 0.0 && len.is_finite()) {
                return Ok(None);
            }
            for (s, x) in sum.iter_mut().zip(n) {
                *s += x / len;
            }
        }
        let len = norm(&sum);
        Ok((len > 0.0 && len.is_finite()).then(|| sum.map(|x| x / len)))
    }
}

/// `a × b` in floats.
fn cross_f(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

mod near;

pub use near::{ON_RANGE_SLACK, OntoKnots, RATIONAL_BOUND_LEVELS};

#[cfg(test)]
mod tests;
