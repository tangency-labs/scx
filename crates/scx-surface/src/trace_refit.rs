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
//! | `surface_bound` (`MoveBound::of_refit`, `speed_over_across_knots`) on a plane or a B-spline surface | [`image_speed`]: a plane's axes, [`crate::no_width::partial_bounds`] on a NURBS surface |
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
//! Not here yet (PF2150's later slices): the compact refit itself (`refit_trace`,
//! `fit_shared_knots_spaced`), offset surfaces and their extensions and creases
//! (`MoveBound::of_offset_extension`, `knot_line_jump`), and the trim writer's use of it.

use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_nurbs::NurbsCurve;
use scx_nurbs::short_runs::{CollapsedRun, collapse_run, short_run, up};

use crate::Surface;
use crate::no_width::partial_bounds;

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
    TraceRefit {
        curves,
        bounds,
        before: refit.before,
        after,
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
/// in `v`), rounding included: a plane's axes, or a NURBS surface's certified partials over the
/// box ([`partial_bounds`]); `None` for any other surface, or partials not proved there.
#[must_use]
pub fn image_speed(s: &Surface, [u, v]: [[f64; 2]; 2]) -> Option<f64> {
    let (su, sv) = match s {
        Surface::Plane(p) => {
            let f = p.frame();
            let norm = |a: [f64; 3]| up(hypot(hypot(a[0], a[1]), a[2]));
            let (x, y) = (f.x(), f.y());
            (norm([x.x, x.y, x.z]), norm([y.x, y.y, y.z]))
        }
        Surface::Nurbs(n) => {
            let uv = Extent2d::from_bounds(u[0], v[0], u[1], v[1])?;
            let ([su, sv], _) = partial_bounds(n, &uv)?;
            (su, sv)
        }
        _ => return None,
    };
    let l = up(hypot(su, sv));
    l.is_finite().then_some(l)
}
