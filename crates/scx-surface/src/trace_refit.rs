// Written for solidcorex. Apache-2.0.
//! A traced curve family with its runs of short spans collapsed (the pin's
//! `intersect::trace_refit`, `collapse_trace` and `collapse_short_runs`, #28389;
//! solidcore-native): an intersection's 3D curve and its uv curves on one knot vector, each
//! maximal run of spans shorter than a parameter floor turned into one C0 joint, every member
//! within a 3D budget of its source, certified.
//!
//! | solidcore at the pin (`intersect::trace_refit`) | here |
//! |---|---|
//! | `TraceMember` | [`TraceMember`] |
//! | `TraceRefit` | [`TraceRefit`], its curves [`Member`] |
//! | `collapse_trace` | [`collapse_trace`] |
//! | `collapse_short_runs` | [`collapse_short_runs`] |
//! | `short_run`, `collapse_run` (one member) | [`scx_nurbs::short_runs`] |
//! | `surface_bound` (`MoveBound::of_refit`, `speed_over_across_knots`) on a plane or a B-spline surface | [`image_speed`]: a plane's axes, [`crate::no_width::partial_bounds_continued`] on a NURBS surface (copy by copy across a periodic cut) |
//! | `refit_trace`, `fit_family`, `corners`, `inside` | [`refit_trace`] (plane, NURBS and analytic surfaces) |
//! | `InvalidInput` texts | [`TraceRefitError`] |
//!
//! **What for.** The pin's intersector writes one cubic Hermite piece per trace step, its
//! steps as short as `1e-7` next to boundaries; a uv curve with such spans has control legs
//! the body check reads as a radius under its floor or as coincident control points, though it
//! is smooth. The pin collapses those runs (and, failing that, refits the family) where a
//! trim it drops onto such an edge would be refused (`topology::edgeuse::p3::compact_refused_trim`).
//!
//! **The bound of a member.** A 3D member's collapse bound is [`CollapsedRun::moved`]. A uv
//! member on a surface `S` is bounded in uv the same way, and turned into 3D through `S`'s
//! first partials over the box of the run's and the piece's control points (the old and the
//! new curve lie in it over the parameters the collapse moves): for `a`, `b` in a box where
//! `|S_u| <= L_u` and `|S_v| <= L_v`, `|S(a) - S(b)| <= sqrt(L_u^2 + L_v^2) |a - b|`
//! (Cauchy-Schwarz; the box is convex). A NURBS surface is continuous across its knot lines,
//! so the bound over the box holds piece by piece and across them with no jump.
//!
//! **Several runs.** A collapse moves the members over `[a, d]` only and keeps their points at
//! both ends of that to the bit, so its bound adds to those of earlier collapses over the
//! same open parameters, and a member's bound grows by the largest such sum. A run is collapsed
//! only where every member stays within the budget; otherwise it is kept as it is and the next
//! run is tried.
//!
//! **The refit.** [`refit_trace`]: the family fitted compact by
//! [`scx_nurbs::fit::fit_shared_knots_spaced`], then its runs collapsed (its docs).
//!
//! Not here: offset surfaces and their extensions and creases (`MoveBound::of_offset_extension`,
//! `knot_line_jump`, `refit_round_spans`, the clamping charge), the pin's second fit within half
//! the budget, and a caller. The pin calls this from its trim writer
//! (`topology::edgeuse::p3::compact_refused_trim`); scx writes no dropped trim, and the one body
//! a branch-level caller was measured on (PF2251) holds a real hook at its vertex (PF2422), not
//! short legs. So no scx operation calls it yet.

use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_nurbs::fit::{HeldKnot, fit_shared_knots_spaced};
use scx_nurbs::short_runs::{
    CollapsedRun, SmoothedWindow, collapse_run, short_run, smooth_joints, smooth_window, up,
};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use crate::Surface;
use crate::no_width::{partial_bounds, partial_bounds_continued};

/// The share of a uv member's extent its control box grows by for the image bound (`g`, the
/// pin's `GROW_SHARE`, `intersect::trace_refit`).
const GROW_SHARE: f64 = 0.01;

/// A relative jump in a member's first derivative across a knot past which the knot is a
/// corner of the trace, held by the refit as the source holds it (the pin's `CORNER_JUMP`).
const CORNER_JUMP: f64 = 1e-6;

/// A member of a traced family ([`collapse_trace`]).
#[derive(Clone, Copy, Debug)]
pub enum TraceMember<'a> {
    /// A 3D curve, bounded against its source in space.
    Space(&'a NurbsCurve<3>),
    /// A uv curve on a surface, its image bounded through the surface's partials.
    OnSurface(&'a NurbsCurve<2>, &'a Surface),
}

/// A member of a [`TraceRefit`], in the order of the family's members.
#[derive(Clone, Debug, PartialEq)]
pub enum Member {
    /// A 3D curve.
    Space(NurbsCurve<3>),
    /// A uv curve.
    OnSurface(NurbsCurve<2>),
}

impl Member {
    /// The member's knots.
    #[must_use]
    pub fn knots(&self) -> &[f64] {
        match self {
            Self::Space(c) => c.knots(),
            Self::OnSurface(c) => c.knots(),
        }
    }

    /// The member's control points.
    #[must_use]
    pub fn point_count(&self) -> usize {
        match self {
            Self::Space(c) => c.points().len(),
            Self::OnSurface(c) => c.points().len(),
        }
    }
}

/// A traced family with its short runs collapsed ([`collapse_trace`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TraceRefit {
    /// One curve per member, in order, all on one knot vector.
    pub curves: Vec<Member>,
    /// For each member, a certified bound of how far it is from its source in space (for a uv
    /// member: its image on its surface from its source's image).
    pub bounds: Vec<f64>,
    /// The control points of each source curve.
    pub before: usize,
    /// The control points of each result curve.
    pub after: usize,
    /// The parameters over which the curves may differ from their sources (each collapse's,
    /// window's or the whole domain for a refit); outside them they are the sources to the bit.
    pub over: Vec<[f64; 2]>,
}

impl TraceRefit {
    /// The family `curves` as it is, each bound 0, counted against sources of `before`
    /// control points: the start of [`collapse_short_runs`] for a family already refitted
    /// some other way.
    #[must_use]
    pub fn unchanged(curves: Vec<Member>, before: usize) -> Self {
        let after = curves.first().map_or(0, Member::point_count);
        Self {
            bounds: vec![0.0; curves.len()],
            curves,
            before,
            after,
            over: Vec::new(),
        }
    }
}

/// Why [`collapse_trace`] refuses its input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum TraceRefitError {
    /// No members.
    NoMembers,
    /// A budget that is not finite and positive.
    Budget,
    /// A span floor that is not finite and positive.
    Floor,
}

impl core::fmt::Display for TraceRefitError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NoMembers => "a traced family with no members",
            Self::Budget => "a budget not finite and positive",
            Self::Floor => "a span floor not finite and positive",
        })
    }
}

impl core::error::Error for TraceRefitError {}

/// `members` (one knot vector, one degree: an intersection's 3D curve and uv curves as a trace
/// writes them) with their runs of spans under `min_span` collapsed as they are, with no fit,
/// each run into one C0 joint within `budget` in space (module docs); the sources' own points
/// and knots elsewhere, to the bit. `None` where no run is collapsed, a member is rational
/// with a weight other than 1, or the members are not on one knot vector and degree.
///
/// # Errors
///
/// [`TraceRefitError`] for no members, or a budget or floor not finite and positive.
pub fn collapse_trace(
    members: &[TraceMember<'_>],
    budget: f64,
    min_span: f64,
) -> Result<Option<TraceRefit>, TraceRefitError> {
    if members.is_empty() {
        return Err(TraceRefitError::NoMembers);
    }
    if !(budget.is_finite() && budget > 0.0) {
        return Err(TraceRefitError::Budget);
    }
    if !(min_span.is_finite() && min_span > 0.0) {
        return Err(TraceRefitError::Floor);
    }
    let curves: Vec<Member> = members
        .iter()
        .map(|m| match *m {
            TraceMember::Space(c) => Member::Space(c.clone()),
            TraceMember::OnSurface(c, _) => Member::OnSurface(c.clone()),
        })
        .collect();
    let polynomial = members.iter().all(|m| match *m {
        TraceMember::Space(c) => c.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0)),
        TraceMember::OnSurface(c, _) => c.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0)),
    });
    let Some(first) = curves.first() else {
        return Err(TraceRefitError::NoMembers);
    };
    if !polynomial || curves.iter().any(|c| c.knots() != first.knots()) {
        return Ok(None);
    }
    let before = first.point_count();
    let source = TraceRefit::unchanged(curves, before);
    let out = collapse_short_runs(members, source, budget, min_span);
    Ok((out.after < before).then_some(out))
}

/// `refit` (a family of `members`, each with its bound) with each maximal run of its spans
/// under `min_span` collapsed into one C0 joint where every member's bound plus its collapse
/// bound stays within `budget` (module docs, "Several runs"); a run that cannot be collapsed
/// so is kept as it is, and so is `refit` where nothing is collapsed or the result would not
/// have fewer control points than [`TraceRefit::before`].
#[must_use]
pub fn collapse_short_runs(
    members: &[TraceMember<'_>],
    refit: TraceRefit,
    budget: f64,
    min_span: f64,
) -> TraceRefit {
    if !(min_span > 0.0 && min_span.is_finite()) || members.len() != refit.curves.len() {
        return refit;
    }
    let mut curves = refit.curves.clone();
    // each collapse's parameters and its bounds per member: a later collapse whose parameters
    // meet an earlier one's adds to it
    let mut regions: Vec<([f64; 2], Vec<f64>)> = Vec::new();
    let mut grown = vec![0.0_f64; refit.bounds.len()];
    let mut changed = false;
    let mut from = f64::NEG_INFINITY;
    // (each pass collapses a run or moves past it: at most one pass per knot)
    let passes = curves.first().map_or(0, |c| c.knots().len());
    for _ in 0..passes {
        let Some(run) = curves.first().and_then(|c| {
            let kv = match c {
                Member::Space(x) => x.knot_vector(),
                Member::OnSurface(x) => x.knot_vector(),
            };
            short_run(kv, min_span, from)
        }) else {
            break;
        };
        let collapsed = collapse_family(members, &curves, run).map(|(next, extra, over)| {
            // (one collapse ending where this one starts moves nothing there: the joint's
            // point is kept to the bit)
            let mut sum = extra;
            for (r, s) in &regions {
                if r[0] < over[1] && over[0] < r[1] {
                    for (x, y) in sum.iter_mut().zip(s) {
                        *x = up(*x + y);
                    }
                }
            }
            (next, sum, over)
        });
        let fits = |sum: &[f64]| {
            refit
                .bounds
                .iter()
                .zip(sum.iter().zip(&grown))
                .all(|(&b, (&e, &g))| up(b + e.max(g)) <= budget)
        };
        match collapsed.filter(|(_, sum, _)| fits(sum)) {
            Some((next, sum, over)) => {
                for (g, e) in grown.iter_mut().zip(&sum) {
                    *g = g.max(*e);
                }
                regions.push((over, sum));
                curves = next;
                changed = true;
                // (the span starting at `a` is the moved piece's first now, not under the
                // floor: the next run starts past it)
                from = run[0];
            }
            None => from = run[1],
        }
    }
    let after = curves.first().map_or(0, Member::point_count);
    if !changed || after >= refit.before {
        return refit;
    }
    let bounds = refit
        .bounds
        .iter()
        .zip(&grown)
        .map(|(&b, &g)| up(b + g))
        .collect();
    let mut over = refit.over.clone();
    over.extend(regions.iter().map(|(r, _)| *r));
    TraceRefit {
        curves,
        bounds,
        before: refit.before,
        after,
        over,
    }
}

/// The family `curves` with the run `[a, b]` collapsed in every member, each member's
/// collapse bound in space, and the parameters the collapse moves them over; `None` where a
/// member cannot be collapsed or bounded so, or the members part knot vectors.
fn collapse_family(
    members: &[TraceMember<'_>],
    curves: &[Member],
    run: [f64; 2],
) -> Option<(Vec<Member>, Vec<f64>, [f64; 2])> {
    let mut out = Vec::with_capacity(curves.len());
    let mut extra = Vec::with_capacity(curves.len());
    let mut over: Option<[f64; 2]> = None;
    for (m, c) in members.iter().zip(curves) {
        let (next, bound, moved_over) = match (m, c) {
            (TraceMember::Space(_), Member::Space(c)) => {
                let r: CollapsedRun<3> = collapse_run(c, run)?;
                (Member::Space(r.curve), r.moved, r.over)
            }
            (TraceMember::OnSurface(_, s), Member::OnSurface(c)) => {
                let r: CollapsedRun<2> = collapse_run(c, run)?;
                let speed = image_speed(s, r.hull)?;
                (Member::OnSurface(r.curve), up(speed * r.moved), r.over)
            }
            _ => return None,
        };
        if !bound.is_finite() {
            return None;
        }
        if over.is_some_and(|o| o != moved_over) {
            return None;
        }
        over = Some(moved_over);
        out.push(next);
        extra.push(bound);
    }
    let knots = out.first()?.knots();
    if out.iter().any(|c| c.knots() != knots) {
        return None;
    }
    Some((out, extra, over?))
}

/// An upper bound of `sqrt(|S_u|^2 + |S_v|^2)` over the uv box `hull` (`[lo, hi]` in `u`, then
/// in `v`), rounding included: a plane's axes, or the certified partials over the box
/// ([`partial_bounds_continued`]) of a NURBS surface, or of any other surface's exact net
/// over the box ([`Surface::to_nurbs`], on the same parameters: its rounding is a few units
/// in the last place, taken by one more [`up`]); `None` where the net or its partials are not proved there.
/// A box of no width along a side is read as one of the least width past it. A NURBS surface
/// is read as it is evaluated past its domain: along a periodic direction
/// ([`Surface::domain`]) copy for copy (a box across the cut in two parts, each read on the
/// surface's own pieces there), and past a bounded end on its end
/// pieces continued (PF3845: a trace's pcurve on a thread's wall dips `4e-8` past the wall's
/// start, where the rod's rim lies on it): the bound holds at every point of the box. Any
/// other surface's net is exact over the box as given, across a cut too (its closed form is
/// evaluated at every parameter), so its box is not split: a part of a few units in the last
/// place past the cut would be read on a net over a box of no width, many times too fast
/// (a cylinder's by up to 438 times). A NURBS surface closes across its
/// cut only to its rounding scale ([`scx_nurbs_surface::NurbsSurface::with_period`]), so a
/// distance this speed reads across the cut may be short of the points' by that scale.
#[must_use]
pub fn image_speed(s: &Surface, [u, v]: [[f64; 2]; 2]) -> Option<f64> {
    let wide = |[lo, hi]: [f64; 2]| [lo, if hi > lo { hi } else { lo.next_up() }];
    let ([u0, u1], [v0, v1]) = (wide(u), wide(v));
    if !matches!(s, Surface::Nurbs(_)) {
        return speed_over(s, [[u0, u1], [v0, v1]]);
    }
    let mut out = 0.0_f64;
    for &(ua, ub) in &s.parts_read(ParamAxis::U, u0, u1)? {
        for &(va, vb) in &s.parts_read(ParamAxis::V, v0, v1)? {
            out = out.max(speed_over(s, [wide([ua, ub]), wide([va, vb])])?);
        }
    }
    Some(out)
}

/// [`image_speed`] over a box `[[u0, u1], [v0, v1]]` of at least the least width each way,
/// read as given.
fn speed_over(s: &Surface, [[u0, u1], [v0, v1]]: [[f64; 2]; 2]) -> Option<f64> {
    let (su, sv) = match s {
        Surface::Plane(p) => {
            let f = p.frame();
            let norm = |a: [f64; 3]| up(hypot(hypot(a[0], a[1]), a[2]));
            let (x, y) = (f.x(), f.y());
            (norm([x.x, x.y, x.z]), norm([y.x, y.y, y.z]))
        }
        Surface::Nurbs(n) => {
            let uv = Extent2d::from_bounds(u0, v0, u1, v1)?;
            let ([su, sv], _) = partial_bounds_continued(n, &uv)?;
            (su, sv)
        }
        _ => {
            let uv = Extent2d::from_bounds(u0, v0, u1, v1)?;
            let net = s.to_nurbs(&uv).ok()?;
            let ([su, sv], _) = partial_bounds(&net, &uv)?;
            (up(su), up(sv))
        }
    };
    let l = up(hypot(su, sv));
    l.is_finite().then_some(l)
}

/// `members` (as [`collapse_trace`] takes them) refitted together on one coarser knot vector
/// with no span added under `min_span` (`0` for any), each within `budget` in space, then their runs under
/// the floor collapsed ([`collapse_short_runs`]): the pin's `refit_trace` (#28389).
///
/// The fit is [`fit_shared_knots_spaced`] on the members lifted into space (a uv member at
/// height 0), so all share one knot vector, through their ends with their end derivatives, a
/// knot where a member's first derivative jumps (a corner, [`CORNER_JUMP`]) held as the source
/// holds it. A uv member on `S` is fitted within `min(g, budget / L)` in uv, `g` a
/// [`GROW_SHARE`] of its uv extent and `L` [`image_speed`] over its control box grown by `g`
/// and cut to `S`'s domain: the source lies in the box, the fit within `g` of it and in the
/// domain (its control points are), so the segment between their points at one parameter is in
/// the box cut to the domain, which is convex, and their images are within `L` times the uv
/// bound. `None` where the family is not one the fitter takes, a uv member leaves its
/// surface's domain or has no bounded image speed, or the fit is past a budget or has no
/// fewer control points.
///
/// # Errors
///
/// As [`collapse_trace`].
pub fn refit_trace(
    members: &[TraceMember<'_>],
    budget: f64,
    min_span: f64,
) -> Result<Option<TraceRefit>, TraceRefitError> {
    if members.is_empty() {
        return Err(TraceRefitError::NoMembers);
    }
    if !(budget.is_finite() && budget > 0.0) {
        return Err(TraceRefitError::Budget);
    }
    if !(min_span.is_finite() && min_span >= 0.0) {
        return Err(TraceRefitError::Floor);
    }
    Ok(refit_family(members, budget, min_span)
        .map(|refit| collapse_short_runs(members, refit, budget, min_span)))
}

/// [`refit_trace`]'s fit, before its runs are collapsed.
fn refit_family(members: &[TraceMember<'_>], budget: f64, min_span: f64) -> Option<TraceRefit> {
    let polynomial = |w: Option<&[f64]>| w.is_none_or(|w| w.iter().all(|&x| x == 1.0));
    let source_knots = match members.first()? {
        TraceMember::Space(c) => c.knots(),
        TraceMember::OnSurface(c, _) => c.knots(),
    };
    let before = match members.first()? {
        TraceMember::Space(c) => c.points().len(),
        TraceMember::OnSurface(c, _) => c.points().len(),
    };
    // each member lifted into space, its uv budget and image speed (none for a space member)
    let mut lifted = Vec::with_capacity(members.len());
    let mut budgets = Vec::with_capacity(members.len());
    let mut speeds = Vec::with_capacity(members.len());
    for m in members {
        match *m {
            TraceMember::Space(c) => {
                if !polynomial(c.weights()) || c.knots() != source_knots {
                    return None;
                }
                lifted.push(
                    NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), None).ok()?,
                );
                budgets.push(budget);
                speeds.push(None);
            }
            TraceMember::OnSurface(c, s) => {
                if !polynomial(c.weights()) || c.knots() != source_knots {
                    return None;
                }
                let dom = s.domain();
                let axes = [dom.u, dom.v];
                if !c.points().iter().all(|q| inside(&axes, *q)) {
                    return None;
                }
                let mut hull = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
                for q in c.points() {
                    for (h, &x) in hull.iter_mut().zip(q) {
                        h[0] = h[0].min(x);
                        h[1] = h[1].max(x);
                    }
                }
                let g = GROW_SHARE * (hull[0][1] - hull[0][0]).max(hull[1][1] - hull[1][0]);
                if !(g > 0.0 && g.is_finite()) {
                    return None;
                }
                let mut grown = hull;
                for (h, axis) in grown.iter_mut().zip(&axes) {
                    let (lo, hi) = bounds_of(axis);
                    *h = [(h[0] - g).max(lo), (h[1] + g).min(hi)];
                }
                let speed = image_speed(s, grown)?;
                budgets.push(g.min(budget / speed));
                speeds.push(Some(speed));
                let pts = c.points().iter().map(|&[u, v]| [u, v, 0.0]).collect();
                lifted.push(NurbsCurve::new(c.knot_vector().clone(), pts, None).ok()?);
            }
        }
    }
    let held = corners(&lifted)?;
    let fit = fit_shared_knots_spaced(&lifted, &budgets, &held, true, min_span).ok()?;
    if !fit.within(&budgets) || fit.knots.knots().len() >= source_knots.len() {
        return None;
    }
    let mut curves = Vec::with_capacity(members.len());
    let mut bounds = Vec::with_capacity(members.len());
    for ((m, c), (&b, speed)) in members
        .iter()
        .zip(&fit.curves)
        .zip(fit.bounds.iter().zip(&speeds))
    {
        if let (TraceMember::OnSurface(_, s), Some(l)) = (m, speed) {
            let dom = s.domain();
            let axes = [dom.u, dom.v];
            let pts: Vec<[f64; 2]> = c.points().iter().map(|&[u, v, _]| [u, v]).collect();
            if !pts.iter().all(|q| inside(&axes, *q)) {
                return None;
            }
            // (dropping the height moves no point further from its source)
            curves.push(Member::OnSurface(
                NurbsCurve::new(c.knot_vector().clone(), pts, None).ok()?,
            ));
            bounds.push(up(l * b));
        } else {
            curves.push(Member::Space(c.clone()));
            bounds.push(b);
        }
    }
    if !bounds.iter().all(|&b| b <= budget) {
        return None;
    }
    let after = curves.first().map_or(0, Member::point_count);
    let dom = fit.knots.knots();
    let over = vec![[*dom.first()?, *dom.last()?]];
    Some(TraceRefit {
        curves,
        bounds,
        before,
        after,
        over,
    })
}

/// A direction's ends: infinite where it has none (a periodic direction is not cut).
fn bounds_of(d: &ParamDomain) -> (f64, f64) {
    match *d {
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
        ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// Whether `q` is in the domain `axes`.
fn inside(axes: &[ParamDomain; 2], q: [f64; 2]) -> bool {
    axes.iter().zip(q).all(|(a, x)| {
        let (lo, hi) = bounds_of(a);
        lo <= x && x <= hi
    })
}

/// The source's inner knots where a member's first derivative jumps by more than
/// [`CORNER_JUMP`] of its size, each held as often as the source holds it (the pin's
/// `corners`).
fn corners(members: &[NurbsCurve<3>]) -> Option<Vec<HeldKnot>> {
    let first = members.first()?;
    let (lo, hi) = first.knot_vector().ends();
    let mut inner: Vec<(f64, usize)> = Vec::new();
    for &u in first.knots().iter().filter(|u| **u > lo && **u < hi) {
        match inner.last_mut() {
            Some((v, m)) if *v == u => *m += 1,
            _ => inner.push((u, 1)),
        }
    }
    let len = |d: &[f64; 3]| hypot(hypot(d[0], d[1]), d[2]);
    let mut held = Vec::new();
    for &(u, m) in &inner {
        let mut corner = false;
        for c in members {
            let [_, dl] = c.derivs::<2>(u, Approach::Below).ok()?;
            let [_, dr] = c.derivs::<2>(u, Approach::Above).ok()?;
            let jump = [dl[0] - dr[0], dl[1] - dr[1], dl[2] - dr[2]];
            if len(&jump) > CORNER_JUMP * len(&dl).max(len(&dr)) {
                corner = true;
            }
        }
        if corner {
            held.push(HeldKnot {
                at: u,
                multiplicity: m,
            });
        }
    }
    Some(held)
}

/// `members` (as [`collapse_trace`] takes them) with each run of spans under `min_span` and its
/// neighbourhood refitted smooth (PF2478, 12-09 ruling): a march halving into a node leaves
/// runs whose direction its steps do not determine, joined by C0 turns of degrees over
/// nanometres, which a collapse keeps as one joint. Each run `[a, b]` is widened by its own
/// length on either side, out to the breakpoints at or past that (or the domain's ends). Each
/// of `corners` (inner breakpoints, joints the caller reads as turning where the curve does
/// not, PF2836) is a window of the two spans it joins, not widened. Windows that meet are
/// merged; each window is then one smooth piece in every member
/// ([`smooth_window`]: the kept pieces' derivatives at an inner end, a free end at the
/// domain's), where every member's bound stays within `budget` (with the bounds of earlier
/// windows over the same parameters added); a window that does not is kept as it is. A
/// window that would be the whole domain is not smoothed. Then each of `corners` that no
/// window refitted (its window over the budget) is given the derivative that moves its legs least in every member
/// ([`smooth_joints`], PF3845), all in one step under the same budget: a trace's chords
/// about a bend tighter than their spacing turn past the body check's one degree at every
/// joint, and only the legs about each joint move, so a bend of many joints (seam 2's knee,
/// eighteen in `1.7e-4` of parameter) moves the curve far less than one piece through them
/// would. `None` where nothing is smoothed, a member is rational with a weight other than
/// 1, or the members are not on one knot vector and degree.
///
/// # Errors
///
/// As [`collapse_trace`].
pub fn smooth_trace(
    members: &[TraceMember<'_>],
    budget: f64,
    min_span: f64,
    corners: &[f64],
) -> Result<Option<TraceRefit>, TraceRefitError> {
    if members.is_empty() {
        return Err(TraceRefitError::NoMembers);
    }
    if !(budget.is_finite() && budget > 0.0) {
        return Err(TraceRefitError::Budget);
    }
    if !(min_span.is_finite() && min_span > 0.0) {
        return Err(TraceRefitError::Floor);
    }
    let mut curves: Vec<Member> = members
        .iter()
        .map(|m| match *m {
            TraceMember::Space(c) => Member::Space(c.clone()),
            TraceMember::OnSurface(c, _) => Member::OnSurface(c.clone()),
        })
        .collect();
    let polynomial = members.iter().all(|m| match *m {
        TraceMember::Space(c) => c.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0)),
        TraceMember::OnSurface(c, _) => c.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0)),
    });
    let Some(first) = curves.first() else {
        return Err(TraceRefitError::NoMembers);
    };
    if !polynomial || curves.iter().any(|c| c.knots() != first.knots()) {
        return Ok(None);
    }
    let before = first.point_count();
    let windows = match members.first() {
        Some(TraceMember::Space(c)) => smooth_windows(c.knot_vector(), min_span, corners),
        Some(TraceMember::OnSurface(c, _)) => smooth_windows(c.knot_vector(), min_span, corners),
        None => Vec::new(),
    };
    let mut regions: Vec<([f64; 2], Vec<f64>)> = Vec::new();
    let mut grown = vec![0.0_f64; members.len()];
    // One step: `piece` smoothed in every member where each bound, with the bounds of earlier
    // steps over the same parameters added, stays within the budget; else kept as it is.
    let mut step = |piece: Piece<'_>| -> bool {
        let Some((next, extra, over)) = smooth_family(members, &curves, piece) else {
            return false;
        };
        let mut sum = extra;
        for (r, s) in &regions {
            if r[0] < over[1] && over[0] < r[1] {
                for (x, y) in sum.iter_mut().zip(s) {
                    *x = up(*x + y);
                }
            }
        }
        if !sum.iter().zip(&grown).all(|(&e, &g)| e.max(g) <= budget) {
            return false;
        }
        for (g, e) in grown.iter_mut().zip(&sum) {
            *g = g.max(*e);
        }
        regions.push((over, sum));
        curves = next;
        true
    };
    let mut done: Vec<[f64; 2]> = Vec::new();
    for w in windows {
        if step(Piece::Window(w)) {
            done.push(w);
        }
    }
    // The corners no window refitted, once the windows are (a window's piece is `C^1` to the
    // kept pieces at its ends and has no joint inside), all in one step.
    let joints: Vec<f64> = corners
        .iter()
        .copied()
        .filter(|&k| !done.iter().any(|&[s, e]| s <= k && k <= e))
        .collect();
    if !joints.is_empty() {
        step(Piece::Joints(&joints));
    }
    if regions.is_empty() {
        return Ok(None);
    }
    let after = curves.first().map_or(0, Member::point_count);
    Ok(Some(TraceRefit {
        curves,
        bounds: grown,
        before,
        after,
        over: regions.into_iter().map(|(r, _)| r).collect(),
    }))
}

/// The windows [`smooth_trace`] refits on the knot vector `kv`: each maximal run of spans
/// under `min_span` widened by its own length either side, out to the breakpoints at or past
/// that (the domain's ends at most), and the two spans about each of `corners` (an inner
/// breakpoint; one that is not is passed over), windows that meet merged, in order; none that
/// is the whole domain.
fn smooth_windows(kv: &scx_nurbs::KnotVector, min_span: f64, corners: &[f64]) -> Vec<[f64; 2]> {
    let breaks: Vec<f64> = kv.breakpoints().map(|(k, _)| k).collect();
    let (Some(&lo), Some(&hi)) = (breaks.first(), breaks.last()) else {
        return Vec::new();
    };
    let mut raw: Vec<[f64; 2]> = Vec::new();
    let mut from = f64::NEG_INFINITY;
    // (each pass moves past one run: at most one per breakpoint)
    for _ in 0..breaks.len() {
        let Some([a, b]) = short_run(kv, min_span, from) else {
            break;
        };
        from = b;
        let w = b - a;
        let s = breaks
            .iter()
            .rev()
            .copied()
            .find(|&k| k <= a - w)
            .unwrap_or(lo);
        let e = breaks.iter().copied().find(|&k| k >= b + w).unwrap_or(hi);
        raw.push([s, e]);
        if b >= hi {
            break;
        }
    }
    for &k in corners {
        let i = breaks.partition_point(|&x| x < k);
        if breaks.get(i) != Some(&k) || i == 0 {
            continue;
        }
        if let (Some(&s), Some(&e)) = (breaks.get(i - 1), breaks.get(i + 1)) {
            raw.push([s, e]);
        }
    }
    raw.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(raw.len());
    for [s, e] in raw {
        match out.last_mut() {
            Some(last) if last[1] >= s => last[1] = last[1].max(e),
            _ => out.push([s, e]),
        }
    }
    out.retain(|w| !(w[0] <= lo && w[1] >= hi));
    out
}

/// What [`smooth_trace`] smooths in one step of every member.
#[derive(Clone, Copy, Debug)]
enum Piece<'a> {
    /// A window `[s, e]` refitted as one smooth piece ([`smooth_window`]).
    Window([f64; 2]),
    /// C0 joints given one derivative each ([`smooth_joints`]).
    Joints(&'a [f64]),
}

impl Piece<'_> {
    fn smooth<const D: usize>(self, c: &NurbsCurve<D>) -> Option<SmoothedWindow<D>> {
        match self {
            Self::Window(w) => smooth_window(c, w),
            Self::Joints(k) => smooth_joints(c, k),
        }
    }
}

/// The family `curves` (of `members`) with `piece` smoothed in every member, each member's
/// bound in space (a uv member's through its surface's [`image_speed`] over the box of both
/// curves' points there), and the parameters it moves them over; `None` where a member
/// cannot be smoothed or bounded so, or the members part knot vectors.
fn smooth_family(
    members: &[TraceMember<'_>],
    curves: &[Member],
    piece: Piece<'_>,
) -> Option<(Vec<Member>, Vec<f64>, [f64; 2])> {
    let mut out = Vec::with_capacity(curves.len());
    let mut extra = Vec::with_capacity(curves.len());
    let mut over: Option<[f64; 2]> = None;
    for (m, c) in members.iter().zip(curves) {
        let (next, bound, moved_over) = match (m, c) {
            (TraceMember::Space(_), Member::Space(c)) => {
                let r = piece.smooth::<3>(c)?;
                (Member::Space(r.curve), r.moved, r.over)
            }
            (TraceMember::OnSurface(_, s), Member::OnSurface(c)) => {
                let r = piece.smooth::<2>(c)?;
                let speed = image_speed(s, r.hull)?;
                (Member::OnSurface(r.curve), up(speed * r.moved), r.over)
            }
            _ => return None,
        };
        if !bound.is_finite() || over.is_some_and(|o| o != moved_over) {
            return None;
        }
        over = Some(moved_over);
        out.push(next);
        extra.push(bound);
    }
    let knots = out.first()?.knots();
    if out.iter().any(|c| c.knots() != knots) {
        return None;
    }
    Some((out, extra, over?))
}
