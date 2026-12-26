// Written for solidcorex. Apache-2.0.
//! A surface extended past one side by a tangent-plane (G1), curvature (G2) or ruled (G1)
//! continuation: the pin's `nurbs::srf_adv::p3::extend_by_param_dist` (SMLib
//! `N_SrfExtendByParamDist`) for its G1, G2 and G1R modes. Its C-max mode, the end span's
//! own polynomial carried on, is [`NurbsSurface::extended`].
//!
//! Every side is extended as the side `u = u_min` of the surface [`NurbsSurface::turned`]
//! to it (exact: reversal negates, swapping copies), and turned back.
//!
//! - **Ruled** ([`SideContinuity::Ruled`], the pin's G1R): one span of degree 1 along the
//!   boundary's tangent lines, degree raised to the surface's, appended past the side; then
//!   one copy of the old boundary knot removed where the result stays within
//!   [`EXTEND_REMOVAL`]. Where the weight ratios of a rational surface vary along the side
//!   the far row is the homogeneous ruled row the pin builds since #21383, which keeps every
//!   weight positive; otherwise the pin's (and SMLib's) row on the space line with the inner
//!   row's weight.
//! - **G1, G2** (Shetty and White, CAD 1991): the knots between the side and the parameter as
//!   far inside as `to` is outside (snapped to a knot within [`KNOT_SNAP`] of the knot range)
//!   are mirrored past the side; that parameter is first made a knot of multiplicity `p`; each
//!   line's points over the mirrored part are reflected in the plane through its boundary
//!   point normal to its first leg. A polynomial G2 extension takes its second row from the C2
//!   condition; a rational one corrects its first row (G1) and its second (G2, a 4 x 2 least
//!   squares system on the line with the largest weight ratio) by Shetty and White's
//!   formulas. The knots made redundant are then removed where the result stays within
//!   tolerance: the mirror parameter's inserted copies within `100` [`EXTEND_REMOVAL`], one
//!   (G1) or two (G2) copies of the old boundary knot within [`EXTEND_REMOVAL`]. An extension
//!   longer than `0.9313` of the knot range is made in two steps, the first to `0.4671` of it
//!   past the side (the pin's constants), at most [`MAX_EXTEND_DEPTH`] deep.
//!
//! The removals are the certified ones of [`NurbsSurface::remove_knot`]: a removal the pin's
//! estimate takes and the certificate does not is left, so the result may keep a knot the
//! pin's drops; its points are the same.

use scx_num::certified::gamma;
use scx_num::dense::least_squares;
use scx_num::extent2d::Extent2d;
use scx_num::matrix::Matrix;

use crate::{Boundary, ExtendCause, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// What an extension does with its old side's knot, left at full multiplicity by the ruled
/// span.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Seam {
    /// One copy removed where the result stays within [`EXTEND_REMOVAL`] (the pin's
    /// `extend_by_param_dist`).
    Removed,
    /// Kept: the base's control net is unchanged inside its domain (ruled only,
    /// [`NurbsSurface::ruled_around`]).
    Kept,
}

/// The pin's `MODEL_TOL`: the tolerance of the knot removals after an extension.
pub const EXTEND_REMOVAL: f64 = 1.0e-7;

/// The pin's `KNOT_TOL` (SMLib's file-private `KN_TOL`): a mirror parameter this close to an
/// interior knot, relative to the knot range, is that knot.
pub const KNOT_SNAP: f64 = 1.0e-6;

/// The pin's step of `srf_adv::p1::extend_to`: one extension reaches at most this fraction
/// of the domain's length past the side.
const EXTEND_STEP: f64 = 0.9;

/// The pin's recursion bound on the two-step split of a long G1 or G2 extension.
pub const MAX_EXTEND_DEPTH: usize = 256;

/// How an extension joins the surface ([`NurbsSurface::extended_side`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SideContinuity {
    /// Tangent planes agree across the old side (the pin's `G1`), by reflection.
    G1,
    /// Curvature too (the pin's `G2`), by reflection and Shetty and White's correction.
    G2,
    /// One ruled span along the side's tangent lines, G1 across it (the pin's `G1R`).
    Ruled,
}

/// A control point in homogeneous form: `w P` and `w` (`w = 1` for a polynomial surface).
#[derive(Debug, Clone, Copy, PartialEq)]
struct H<const D: usize> {
    p: [f64; D],
    w: f64,
}

impl<const D: usize> H<D> {
    /// The point `P` (SMLib's `N_CptToPt`, through the weight's reciprocal).
    fn euclid(self) -> [f64; D] {
        let r = 1.0 / self.w;
        self.p.map(|x| x * r)
    }

    /// `c + a A + b B`, coordinate by coordinate with the weight, summed left to right
    /// (SMLib's `N_TranslateSum2CPts`).
    fn translate_sum(c: Self, a: f64, x: Self, b: f64, y: Self) -> Self {
        let mut p = [0.0; D];
        for (((p, &c), &x), &y) in p.iter_mut().zip(&c.p).zip(&x.p).zip(&y.p) {
            *p = c + a * x + b * y;
        }
        Self {
            p,
            w: c.w + a * x.w + b * y.w,
        }
    }

    fn weighted(e: [f64; D], w: f64) -> Self {
        Self {
            p: e.map(|x| w * x),
            w,
        }
    }

    /// `a A + b B`, coordinate by coordinate with the weight.
    fn combine(a: f64, x: Self, b: f64, y: Self) -> Self {
        let mut p = [0.0; D];
        for ((p, &x), &y) in p.iter_mut().zip(&x.p).zip(&y.p) {
            *p = a * x + b * y;
        }
        Self {
            p,
            w: a * x.w + b * y.w,
        }
    }

    /// The `D + 1` homogeneous coordinates, the weight last.
    fn coords(self) -> Vec<f64> {
        let mut c = self.p.to_vec();
        c.push(self.w);
        c
    }

    fn from_coords(c: &[f64]) -> Self {
        let mut p = [0.0; D];
        for (p, &x) in p.iter_mut().zip(c) {
            *p = x;
        }
        Self {
            p,
            w: c.get(D).copied().unwrap_or(1.0),
        }
    }

    /// The point reflected in the hyperplane through `at` normal to the unit `n`, its weight
    /// kept (SMLib's `N_CptReflect`).
    fn reflected(self, at: [f64; D], n: [f64; D]) -> Self {
        let e = self.euclid();
        let mut d = 0.0;
        for ((&e, &a), &n) in e.iter().zip(&at).zip(&n) {
            d += (e - a) * n;
        }
        let mut q = e;
        for (q, &n) in q.iter_mut().zip(&n) {
            *q -= 2.0 * d * n;
        }
        Self::weighted(q, self.w)
    }
}

/// A surface's homogeneous net, rows along u: `[i][j]`.
type Rows<const D: usize> = Vec<Vec<H<D>>>;

fn rows_of<const D: usize>(s: &NurbsSurface<D>) -> Rows<D> {
    match (s.weighted_points(), s.weights()) {
        (Some(wp), Some(w)) => wp
            .rows()
            .zip(w.rows())
            .map(|(p, w)| p.iter().zip(w).map(|(&p, &w)| H { p, w }).collect())
            .collect(),
        _ => s
            .points()
            .rows()
            .map(|p| p.iter().map(|&p| H { p, w: 1.0 }).collect())
            .collect(),
    }
}

/// The surface on `u` (along the rows), `v` and `rows`: rational when `rational`, else the
/// rows' points (their weights are `1`). It is `like` run on past its low `u` side.
fn surface_of<const D: usize>(
    u: Vec<f64>,
    like: &NurbsSurface<D>,
    rows: &Rows<D>,
    rational: bool,
) -> Result<NurbsSurface<D>> {
    let u = scx_nurbs::KnotVector::new(like.degree(ParamAxis::U), u).map_err(|cause| {
        NurbsSurfaceError::BadKnots {
            axis: ParamAxis::U,
            cause,
        }
    })?;
    let v = like.knot_vector(ParamAxis::V).clone();
    let (r, c) = (rows.len(), rows.first().map_or(0, Vec::len));
    let points: Vec<[f64; D]> = rows.iter().flatten().map(|h| h.p).collect();
    let sides = like.kept_sides(ParamAxis::U, [false, true]);
    if rational {
        let weights: Vec<f64> = rows.iter().flatten().map(|h| h.w).collect();
        let weights = Net::new(r, c, weights)?;
        NurbsSurface::remade_homogeneous(u, v, Net::new(r, c, points)?, weights, sides)
    } else {
        NurbsSurface::remade(u, v, Net::new(r, c, points)?, None, sides)
    }
}

impl<const D: usize> NurbsSurface<D> {
    /// This surface extended past `side` to the parameter `to` (along u for the sides
    /// `u = u_min`, `u = u_max`, along v for the others), joined by `continuity` (module
    /// docs; the pin's `srf_adv::p3::extend_by_param_dist`). Over the old domain the result
    /// is this surface within the removals' tolerance; its new side lies at `to`.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Extension`] for a `to` not past `side`, a boundary leg of no
    /// length (G1, G2), a rational G2 correction that cannot be solved, or a split past
    /// [`MAX_EXTEND_DEPTH`]; [`NurbsSurfaceError::Edit`] and the construction errors where a
    /// knot insertion, a removal or the new net is refused (a weight that is not positive).
    pub fn extended_side(
        &self,
        side: Boundary,
        to: f64,
        continuity: SideContinuity,
    ) -> Result<Self> {
        self.extend_side(side, to, continuity, Seam::Removed)
    }

    /// [`NurbsSurface::extended_side`], the old side's knot kept as `seam` says.
    fn extend_side(
        &self,
        side: Boundary,
        to: f64,
        continuity: SideContinuity,
        seam: Seam,
    ) -> Result<Self> {
        let fail = |cause| NurbsSurfaceError::Extension { side, cause };
        // turned, `u_max` and `v_max` negate their parameter
        let par = match side {
            Boundary::UMin | Boundary::VMin => to,
            Boundary::UMax | Boundary::VMax => -to,
        };
        let a = self.turned(side);
        let u0 = a.knot_vector(ParamAxis::U).ends().0;
        if !par.is_finite() || par >= u0 {
            return Err(fail(ExtendCause::NotPast { to }));
        }
        let e = extend_start(&a, par, continuity, seam, 0).map_err(|e| match e {
            NurbsSurfaceError::Extension { cause, .. } => fail(cause),
            e => e,
        })?;
        Ok(e.unturned(side))
    }

    /// The surface extended by `continuity` until its domain covers `to`: along each
    /// direction without a [`period`](NurbsSurface::period) (a periodic one already reads any
    /// parameter by whole periods), each side `to` reaches past is extended in steps of at
    /// most `0.9` of the domain's length at the time (the pin's `srf_adv::p1::extend_to`,
    /// which `eval_pt_derivs_unbounded` calls before evaluating). A `to` inside the domain
    /// gives the surface, cloned.
    ///
    /// The pin finds the directions to wrap by testing the surface for G1 closure; here they
    /// are the surface's proved periods ([`NurbsSurface::with_period`]).
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::extended_side`] for each step.
    pub fn extended_over(&self, to: Extent2d, continuity: SideContinuity) -> Result<Self> {
        self.extend_over(to, continuity, Seam::Removed)
    }

    /// The surface itself over its domain and its ruled extension ([`SideContinuity::Ruled`],
    /// the pin's G1R) outside it, until the domain covers `to`, as the pin's offset surface
    /// reads its base (`surface::offset_surface::select_surface`: the base inside its natural
    /// domain, the extension only outside). Built as [`NurbsSurface::extended_over`] builds the
    /// ruled extension, but each old side's knot is kept at its full multiplicity, so the
    /// base's control net is unchanged: inside the old domain the result is the base itself
    /// (to rounding), not the base within [`EXTEND_REMOVAL`]. Across the old side it is `C1`
    /// (the ruled span's tangent rows), as the pin's two surfaces meet there. A `to` inside the
    /// domain gives the surface, cloned.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::extended_over`].
    pub fn ruled_around(&self, to: Extent2d) -> Result<Self> {
        self.extend_over(to, SideContinuity::Ruled, Seam::Kept)
    }

    /// [`NurbsSurface::extended_over`], each old side's knot kept as `seam` says.
    fn extend_over(&self, to: Extent2d, continuity: SideContinuity, seam: Seam) -> Result<Self> {
        let mut s = self.clone();
        let mut kinks = [Vec::new(), Vec::new()];
        let mut ran_on = false;
        for ((axis, want), kinks) in [
            (ParamAxis::U, to.x_interval()),
            (ParamAxis::V, to.y_interval()),
        ]
        .into_iter()
        .zip(&mut kinks)
        {
            if s.period(axis).is_some() {
                continue;
            }
            let (min_side, max_side) = match axis {
                ParamAxis::U => (Boundary::UMin, Boundary::UMax),
                ParamAxis::V => (Boundary::VMin, Boundary::VMax),
            };
            let (mut lo, mut hi) = s.knot_vector(axis).ends();
            while want.min() < lo {
                let step = EXTEND_STEP * (hi - lo);
                let at = if lo - want.min() <= step {
                    want.min()
                } else {
                    lo - step
                };
                if s.ruled_strip_kinks(axis, false) {
                    kinks.push(lo);
                }
                s = s.extend_side(min_side, at, continuity, seam)?;
                ran_on = true;
                lo = at;
            }
            while want.max() > hi {
                let step = EXTEND_STEP * (hi - lo);
                let at = if want.max() - hi <= step {
                    want.max()
                } else {
                    hi + step
                };
                if s.ruled_strip_kinks(axis, true) {
                    kinks.push(hi);
                }
                s = s.extend_side(max_side, at, continuity, seam)?;
                ran_on = true;
                hi = at;
            }
        }
        if ran_on && continuity == SideContinuity::Ruled {
            s.set_run_on(self, kinks);
        }
        Ok(s)
    }

    /// Whether the weights of a ruled strip set on past the `last` (else first) end along
    /// `axis` leave it at another slope than the surface's there. The strip is linear in the
    /// homogeneous points, its tangent plane the surface's; with `c` a line's ratio of the
    /// second row's weight to the end row's and `cb` the largest, its slope differs by
    /// `w (cb - 1) (1 / e + p / h)`, `e` its width and `h` the end span
    /// ([`ruled_far_row`]; of one ratio, the far row has the second row's weights). So the
    /// ratio decides for every width, and at 1 the strip carries the homogeneous tangent on.
    /// Off 1 by more than rounding, or not a number, it kinks: the second partials step there.
    fn ruled_strip_kinks(&self, axis: ParamAxis, last: bool) -> bool {
        let Some(w) = self.weights() else {
            return false;
        };
        let n = self.knot_vector(axis).point_count();
        let lines = self.knot_vector(match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        });
        let row = |i: usize, j: usize| {
            let i = if last { n.checked_sub(i + 1)? } else { i };
            match axis {
                ParamAxis::U => w.get(i, j),
                ParamAxis::V => w.get(j, i),
            }
            .copied()
        };
        let ratio = (0..lines.point_count())
            .map(|j| row(1, j).zip(row(0, j)).map_or(f64::NAN, |(i, b)| i / b))
            .reduce(|m, c| if c.is_nan() || c > m { c } else { m })
            .unwrap_or(f64::NAN);
        // the rounding a net's weight is held to ([`scx_nurbs::KnotVector::held`])
        let rounding = gamma(20 * (self.degree(axis) + 1));
        ratio.is_nan() || (ratio - 1.0).abs() > rounding
    }
}

/// [`NurbsSurface::extended_side`] at `u = u_min`, to `par < u_min` (the pin's `extend_rec`,
/// its `start` branch).
#[allow(clippy::too_many_lines)] // one algorithm, as the pin's
fn extend_start<const D: usize>(
    a: &NurbsSurface<D>,
    par: f64,
    cont: SideContinuity,
    seam: Seam,
    depth: usize,
) -> Result<NurbsSurface<D>> {
    let fail = |cause| NurbsSurfaceError::Extension {
        side: Boundary::UMin,
        cause,
    };
    if depth > MAX_EXTEND_DEPTH {
        return Err(fail(ExtendCause::TooDeep));
    }
    let up = a.knots(ParamAxis::U).to_vec();
    let p = a.degree(ParamAxis::U);
    let pf = p as f64;
    let rat = a.is_rational();
    let (u0, ur) = a.knot_vector(ParamAxis::U).ends();
    let len = ur - u0;
    let knot = |k: &[f64], i: usize| k.get(i).copied().ok_or(MISSING);

    if cont != SideContinuity::Ruled && u0 - par > 0.9313 * len {
        let first = extend_start(a, par + 0.4671 * len, cont, seam, depth + 1)?;
        return extend_start(&first, par, cont, seam, depth + 1);
    }
    let pw = rows_of(a);
    let n = pw.len().saturating_sub(1);

    if cont == SideContinuity::Ruled {
        // the knots: `par` p + 1 times, then the old ones after the first
        let mut uq = vec![par; p + 1];
        uq.extend(up.iter().skip(1));
        // the old rows after p new ones
        let d2 = pf;
        let du = -d2 * ((u0 - par) / (knot(&up, p + 1)? - u0));
        let (b, i) = (pw.first().ok_or(MISSING)?, pw.get(1).ok_or(MISSING)?);
        let far: Vec<H<D>> = match mixed_ratio(b, i).filter(|_| rat) {
            Some(cb) => b
                .iter()
                .zip(i)
                .map(|(&b, &i)| ruled_far_row(b, i, -du, cb))
                .collect(),
            None => b
                .iter()
                .zip(i)
                .map(|(&b, &i)| {
                    let (p1, p2) = (b.euclid(), i.euclid());
                    let mut q = p1;
                    for ((q, &x1), &x2) in q.iter_mut().zip(&p1).zip(&p2) {
                        *q = x1 + du * (x2 - x1);
                    }
                    H::weighted(q, i.w)
                })
                .collect(),
        };
        let mut qw: Rows<D> = Vec::with_capacity(n + p + 1);
        qw.push(far.clone());
        // the degree elevation of the ruled span
        for ii in 1..p {
            let d1 = ii as f64 / d2;
            qw.push(
                far.iter()
                    .zip(b)
                    .map(|(&f, &b)| H::combine(1.0 - d1, f, d1, b))
                    .collect(),
            );
        }
        qw.extend(pw.iter().cloned());
        let qs = surface_of(uq, a, &qw, rat)?;
        if seam == Seam::Kept {
            return Ok(qs);
        }
        return Ok(qs.remove_knot(ParamAxis::U, u0, 1, EXTEND_REMOVAL)?.surface);
    }

    // G1, G2: the parameter as far inside as `par` is outside, snapped to a near knot
    let r = up.len() - 1;
    let mut uu = 2.0 * u0 - par;
    let mut nearest: Option<(f64, f64)> = None;
    for &x in up.get(p + 1..r.saturating_sub(p)).unwrap_or(&[]) {
        let d = (uu - x).abs();
        if nearest.is_none_or(|(best, _)| d < best) {
            nearest = Some((d, x));
        }
    }
    if let Some((d, x)) = nearest
        && d < KNOT_SNAP * len
    {
        uu = x;
    }
    // the span ending at `uu` (the pin's right-side search: `U[span] < uu <= U[span + 1]`)
    // and its multiplicity
    let span = up.partition_point(|&k| k < uu).saturating_sub(1);
    let mult = up.iter().filter(|&&k| k == uu).count();
    let rem = p.saturating_sub(mult);
    let surb = if rem > 0 {
        a.insert_knot(ParamAxis::U, uu, rem)?
    } else {
        a.clone()
    };
    let ub = surb.knots(ParamAxis::U).to_vec();
    let rb = ub.len() - 1;
    let bw = rows_of(&surb);
    let kby = span;
    // the knots: the mirrored ones, then surb's from its second
    let mut uq = vec![0.0; span + rb + 1];
    for ii in 1..=rb {
        *uq.get_mut(span + ii).ok_or(MISSING)? = knot(&ub, ii)?;
    }
    let mut jj = span;
    for ii in (p + 1)..=span {
        let x = knot(&uq, jj + 1)? - (knot(&ub, ii)? - knot(&ub, ii - 1)?);
        *uq.get_mut(jj).ok_or(MISSING)? = x;
        jj -= 1;
    }
    let d1 = knot(&uq, jj + 1)? - (knot(&ub, span + 1)? - knot(&ub, span)?);
    for k in uq.iter_mut().take(p + 1) {
        *k = d1;
    }
    // each line across: the new rows `0..kby` from surb's `0..=kby`, reflected
    let lines = bw.first().map_or(0, Vec::len);
    let mut new_rows: Rows<D> = vec![Vec::with_capacity(lines); kby];
    let mut shetty: Option<ShettyWhite> = None;
    let mut rws: Vec<Vec<H<D>>> = Vec::with_capacity(lines);
    for line in 0..lines {
        // rw[kby + j] = bw[j][line] for j in 0..=kby
        let mut rw: Vec<H<D>> = vec![
            H {
                p: [0.0; D],
                w: 1.0
            };
            2 * kby + 1
        ];
        for j in 0..=kby {
            let h = *bw.get(j).and_then(|row| row.get(line)).ok_or(MISSING)?;
            *rw.get_mut(kby + j).ok_or(MISSING)? = h;
        }
        let at = rw.get(kby).ok_or(MISSING)?.euclid();
        let next = rw.get(kby + 1).ok_or(MISSING)?.euclid();
        let normal = unit(at, next).ok_or_else(|| fail(ExtendCause::FlatLeg { line }))?;
        for j in 1..=kby {
            let h = rw.get(kby + j).ok_or(MISSING)?.reflected(at, normal);
            *rw.get_mut(kby - j).ok_or(MISSING)? = h;
        }
        if !rat && cont == SideContinuity::G2 && p > 1 {
            // the second row by the C2 condition
            let d1 =
                2.0 + (knot(&ub, p + 2)? - knot(&ub, p + 1)?) / (knot(&ub, p + 1)? - knot(&ub, 0)?);
            let (c, x, y) = (
                *rw.get(kby + 2).ok_or(MISSING)?,
                *rw.get(kby - 1).ok_or(MISSING)?,
                *rw.get(kby + 1).ok_or(MISSING)?,
            );
            *rw.get_mut(kby - 2).ok_or(MISSING)? = H::translate_sum(c, d1, x, -d1, y);
        }
        rws.push(rw);
    }
    if rat {
        let d1 = 2.0 * pf / (knot(&ub, p + 1)? - knot(&ub, 0)?);
        // the line with the largest weight ratio
        let (mut tal, mut ktal) = (-1.0e20, 0);
        for (line, rw) in rws.iter().enumerate() {
            let (w0, w1) = (
                rw.get(kby).ok_or(MISSING)?.w,
                rw.get(kby + 1).ok_or(MISSING)?.w,
            );
            let d2 = d1 * (w1 - w0) / w0;
            if d2 > tal {
                (tal, ktal) = (d2, line);
            }
        }
        if cont == SideContinuity::G2 && p > 1 {
            let d3 = knot(&ub, p + 1)? - knot(&ub, 0)?;
            let d4 = knot(&ub, p + 2)? - knot(&ub, p + 1)?;
            let row = rws.get(ktal).ok_or(MISSING)?;
            shetty = Some(
                shetty_white(row.get(kby - 2..=kby + 2).ok_or(MISSING)?, pf, d3, d4, tal)
                    .ok_or_else(|| fail(ExtendCause::Correction))?,
            );
        }
        let d1 = 2.0 + tal * (knot(&uq, span + 1)? - knot(&uq, span)?) / pf;
        for rw in &mut rws {
            // the first row for G1
            let (x, y) = (
                *rw.get(kby).ok_or(MISSING)?,
                *rw.get(kby + 1).ok_or(MISSING)?,
            );
            *rw.get_mut(kby - 1).ok_or(MISSING)? = H::combine(d1, x, -1.0, y);
            if let Some(sw) = shetty {
                // the second row for G2
                let d2 = 1.0 / sw.d2;
                let d1 = d1 * (sw.sol0 + 2.0 * tal);
                let h = |k: usize| rw.get(k).map(|h| h.coords()).ok_or(MISSING);
                let (h1, h2, h3, h4) = (h(kby - 1)?, h(kby)?, h(kby + 1)?, h(kby + 2)?);
                let h0: Vec<f64> = h1
                    .iter()
                    .zip(&h2)
                    .zip(&h3)
                    .zip(&h4)
                    .map(|(((&a1, &a2), &a3), &a4)| {
                        a4 + sw.d4 * (a1 - a3) + d2 * (d1 * (a2 - a3) + sw.sol1 * a2)
                    })
                    .collect();
                *rw.get_mut(kby - 2).ok_or(MISSING)? = H::from_coords(&h0);
            }
        }
    }
    for rw in &rws {
        for (row, h) in new_rows.iter_mut().zip(rw) {
            row.push(*h);
        }
    }
    let mut qw = new_rows;
    qw.extend(bw);
    let mut res = surface_of(uq, a, &qw, rat)?;
    if rem > 0 {
        res = res
            .remove_knot(ParamAxis::U, uu, rem, 100.0 * EXTEND_REMOVAL)?
            .surface;
    }
    let ends = if cont == SideContinuity::G1 { 1 } else { 2 };
    Ok(res
        .remove_knot(ParamAxis::U, u0, ends, EXTEND_REMOVAL)?
        .surface)
}

/// A knot or row a valid surface has is missing.
const MISSING: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "an index of a valid surface's knots or net is missing",
};

/// The unit vector from `b` to `a`, `None` for no length.
fn unit<const D: usize>(a: [f64; D], b: [f64; D]) -> Option<[f64; D]> {
    let mut d = [0.0; D];
    for ((d, &a), &b) in d.iter_mut().zip(&a).zip(&b) {
        *d = a - b;
    }
    let len = d.iter().map(|x| x * x).sum::<f64>().sqrt();
    (len > 0.0 && len.is_finite()).then(|| d.map(|x| x / len))
}

/// The largest ratio `w_I / w_B` along the side, `None` when every line has the same
/// (the pin's `mixed_ratio`, #21383).
fn mixed_ratio<const D: usize>(b: &[H<D>], i: &[H<D>]) -> Option<f64> {
    let mut ratios = b.iter().zip(i).map(|(b, i)| i.w / b.w);
    let first = ratios.next()?;
    let (mut cb, mut mixed) = (first, false);
    for c in ratios {
        mixed |= c != first;
        cb = cb.max(c);
    }
    mixed.then_some(cb)
}

/// The far point of a ruled G1 row with mixed ratios (the pin's `ruled_far_row`, #21383):
/// `cb (1 + t) B - t I`, its weight in the factored form `w_B (cb + t (cb - c))`.
fn ruled_far_row<const D: usize>(b: H<D>, i: H<D>, t: f64, cb: f64) -> H<D> {
    let k = cb * (1.0 + t);
    let mut p = [0.0; D];
    for ((p, &x), &y) in p.iter_mut().zip(&b.p).zip(&i.p) {
        *p = k * x - t * y;
    }
    let c = i.w / b.w;
    H {
        p,
        w: b.w * (cb + t * (cb - c)),
    }
}

/// Shetty and White's constants for the rational G2 correction.
#[derive(Debug, Clone, Copy)]
struct ShettyWhite {
    d2: f64,
    d4: f64,
    sol0: f64,
    sol1: f64,
}

/// The least squares solution of Shetty and White's system on one line's points
/// `h[0..5]` about the side (`h[2]` its boundary point): one equation per homogeneous
/// coordinate. `None` where the columns are dependent.
fn shetty_white<const D: usize>(
    h: &[H<D>],
    pf: f64,
    d3: f64,
    d4: f64,
    tal: f64,
) -> Option<ShettyWhite> {
    let d1 = pf / d3;
    let d2 = (pf * (pf - 1.0)) / (d3 * (d3 + d4));
    let d4 = (2.0 * d3 + d4) / d3;
    let d3 = -2.0 * tal * d1;
    let c: Vec<Vec<f64>> = h.iter().map(|h| h.coords()).collect();
    let (h0, h1, h2, h3, h4) = (c.first()?, c.get(1)?, c.get(2)?, c.get(3)?, c.get(4)?);
    let mut a = Vec::with_capacity(2 * (D + 1));
    let mut rhs = Vec::with_capacity(D + 1);
    for k in 0..=D {
        let (a0, a1, a2, a3, a4) = (
            *h0.get(k)?,
            *h1.get(k)?,
            *h2.get(k)?,
            *h3.get(k)?,
            *h4.get(k)?,
        );
        a.push(d1 * (a2 - a3));
        a.push(a2);
        rhs.push(d2 * (d4 * (a3 - a1) + (a0 - a4)) + d3 * (a2 - a3));
    }
    let m = Matrix::from_row_major(D + 1, 2, a).ok()?;
    let sol = least_squares(&m, &rhs, 0.0)?;
    Some(ShettyWhite {
        d2,
        d4,
        sol0: *sol.first()?,
        sol1: *sol.get(1)?,
    })
}
