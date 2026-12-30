// Written for solidcorex. Apache-2.0.
//! A patch that lies on the field side's surface over its whole extent and is not affine in
//! that surface's uv (row PF686; the pin's `patches::coincide::boundary`). The field path
//! takes a coincident piece whole as a polygon only where the field side's uv is affine in
//! the piece's ([`field`](super::field)'s `overlap`); a patch with a curved side that
//! overlaps the extent with width has no polygon, and was refused.
//!
//! **Lying on the surface is proved.** Every Bézier cell of the patch over its extent is within
//! the coincidence of the field side's implicit form (`|g| < coincident W^k`, the bound the
//! field path takes a coincident piece by), so the whole patch is on that surface and the two
//! share every place inside both faces: [`SharedRegion::InBothFaces`], as two NURBS patches
//! that share a region are answered (row PF694). Where any cell is not proved within it, the
//! pair keeps its refusal.
//!
//! **The points beside the region.** The pin works out the region's outline: each patch's
//! sides where they lie inside the other, joined into loops. Here the outline is the faces'
//! own edges, and the answer names a point of each side that bounds the region: for each of
//! the patch's sides, the middle of the first run of its samples whose feet on the field side
//! lie inside that extent; for each side of the field side's extent, the first place a line
//! of a lattice over the patch leaves the extent across it, bisected. Only feet on the field
//! side are sought (its closed form), never a foot on the patch. They place the region for
//! the readers that ask at points (the faces' sense, the guard), and decide nothing else.
//! Inside is by more than the slack of a part of no width in that surface's uv (the
//! coincidence over the bound of its first partials, the rule `beside` reads a touch by), so a
//! patch that reaches no further into the other extent claims no region. Where no side has
//! such a run, the extents share no part a sample finds, and the pair keeps its refusal.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::field::{bounds, grow, leans, slack, within};
use super::implicit::Implicit;
use super::net::Net;
use super::pieces::breaks;
use crate::error::SsiError;

/// The samples along a side: the ends and the points between them.
const SAMPLES: u32 = 32;

/// The halvings that place a lattice line's exit from the other extent.
const BISECT: u32 = 40;

/// The points beside the region the patch on surface `ns` over `ne` shares with the field
/// side `fs` over `fe`, each given on `ns` and on `fs`; `None` where the patch is not proved
/// to lie on `fs` (`form` its implicit form) or no side has a run inside the other extent.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per cell and per sample.
pub(super) fn region(
    [ns, fs]: [&Surface; 2],
    [ne, fe]: [&Extent2d; 2],
    form: &Implicit,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<[Point2; 2]>>, SsiError> {
    if !lies_on(ns, ne, form, tol, budget, stop)? {
        return Ok(None);
    }
    // Inside by more than the slack of a part of no width, in each surface's uv: a patch that
    // reaches no further into the other is a touch, which is no region.
    let (Some(fe_in), Some(ne_in)) = (
        shrunk(fe, slack(fs, fe, tol)),
        shrunk(ne, slack(ns, ne, tol)),
    ) else {
        return Ok(None);
    };
    let mut at = Vec::new();
    for side in sides(ne) {
        budget.charge(u64::from(SAMPLES) + 1)?;
        stop.check()?;
        let mid = middle_inside(side, |q| {
            let foot = foot_on([ns, fs], fe, q, budget, stop)?;
            fe_in.contains_point(foot, 0.0).then_some([q, foot])
        });
        at.extend(mid);
    }
    // The other extent's sides inside the patch: where a line of the patch's lattice, inside
    // it by its slack, leaves that extent (bisected), the first for each side. Only the field
    // side's feet are sought, which its closed form gives.
    let mut beside: [Option<[Point2; 2]>; 4] = [None; 4];
    for [a, b] in lattice(&ne_in) {
        budget.charge(u64::from(SAMPLES) + 1)?;
        stop.check()?;
        let mut inside = |t: f64| {
            let q = a + (b - a) * t;
            foot_on([ns, fs], fe, q, budget, stop).map(|f| (fe_in.contains_point(f, 0.0), q, f))
        };
        let mut last: Option<(f64, bool)> = None;
        for i in 0..=SAMPLES {
            let t = f64::from(i) / f64::from(SAMPLES);
            let Some((now, ..)) = inside(t) else {
                last = None;
                continue;
            };
            if let Some((t0, was)) = last
                && was != now
            {
                // The ends of the step on each side; the inner one is kept.
                let (mut lo, mut hi) = if was { (t0, t) } else { (t, t0) };
                for _ in 0..BISECT {
                    let mid = 0.5 * (lo + hi);
                    match inside(mid) {
                        Some((true, ..)) => lo = mid,
                        Some((false, ..)) => hi = mid,
                        None => break,
                    }
                }
                if let Some((true, q, f)) = inside(lo)
                    && let Some(slot) = beside.get_mut(nearest_side(&fe_in, f))
                    && slot.is_none()
                {
                    *slot = Some([q, f]);
                }
            }
            last = Some((t, now));
        }
    }
    at.extend(beside.into_iter().flatten());
    Ok((!at.is_empty()).then_some(at))
}

/// The foot on `fs` of `ns` at `q`, a period at a time into `fe`.
fn foot_on(
    [ns, fs]: [&Surface; 2],
    fe: &Extent2d,
    q: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Point2> {
    let foot = fs
        .invert(ns.point(q), None, None, budget, stop)
        .ok()?
        .into_foot()
        .at;
    Some(into(fs, fe, foot))
}

/// The lines of a lattice over `e`, `SAMPLES + 1` each way, each as its two ends.
fn lattice(e: &Extent2d) -> Vec<[Point2; 2]> {
    let (lo, hi) = (e.min(), e.max());
    (0..=SAMPLES)
        .flat_map(|i| {
            let s = f64::from(i) / f64::from(SAMPLES);
            let (x, y) = (lo.x + (hi.x - lo.x) * s, lo.y + (hi.y - lo.y) * s);
            [
                [Point2::new(x, lo.y), Point2::new(x, hi.y)],
                [Point2::new(lo.x, y), Point2::new(hi.x, y)],
            ]
        })
        .collect()
}

/// Which side of `e` (as [`sides`] orders them) `q` lies nearest.
fn nearest_side(e: &Extent2d, q: Point2) -> usize {
    let d = [
        q.y - e.y_min(),
        e.x_max() - q.x,
        e.y_max() - q.y,
        q.x - e.x_min(),
    ];
    let mut k = 0;
    for (i, x) in d.iter().enumerate() {
        if x.abs() < d.get(k).map_or(f64::INFINITY, |y: &f64| y.abs()) {
            k = i;
        }
    }
    k
}

/// Whether the field path sends the patch on `ns` over `ne` to [`region`], decided up front
/// from the geometry, before any trace: the hull of the patch's control points, in the
/// form's local coordinates, lies within the coincidence band of `form` (one interval value,
/// against the least gradient over that hull times the coincidence), and the field side's
/// uv is not affine in the patch's (checked as the field path's `overlap` checks a piece: the
/// corners, the sides' middles and the centre, to half the coincidence), where the field
/// path's polygon takes the patch whole. A route only: [`region`] proves what it answers.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per foot.
pub(super) fn routed(
    [ns, fs]: [&Surface; 2],
    ne: &Extent2d,
    form: &Implicit,
    tol: f64,
    keep: super::pieces::Keep<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    // Only the analytic form is independent of the field side's trim.
    // The affine test still needs the actual surfaces and its budget.
    // perf: a long net can be cut to the same window hundreds of times
    // while the other side is asked over disjoint boxes beside an edge.
    let within = match keep {
        Some((store, ids)) if fs.is_analytic() && matches!(ns, Surface::Nurbs(_)) => {
            let key = (ids, super::pieces::extent_bits(ne), tol.to_bits());
            *store
                .hulls
                .entry(key)
                .or_insert_with(|| hull_within(ns, ne, form, tol))
        }
        _ => hull_within(ns, ne, form, tol),
    };
    Ok(within && !affine([ns, fs], ne, tol, budget, stop)?)
}

/// Whether the control hull of `ns` over `ne` lies within the coincidence band of `form`.
fn hull_within(ns: &Surface, ne: &Extent2d, form: &Implicit, tol: f64) -> bool {
    let (Ok(n), Some(bbox)) = (ns.to_nurbs(ne), ns.box_over(*ne)) else {
        return false;
    };
    let Some(hull) = n
        .points()
        .points()
        .iter()
        .map(|p| form.local_point(*p))
        .reduce(|[a1, a2, a3], [b1, b2, b3]| [a1.hull(b1), a2.hull(b2), a3.hull(b3)])
    else {
        return false;
    };
    let Some(wide) = grow(&bbox, 4.0 * tol) else {
        return false;
    };
    let Some((_, m)) = form.gradient(&wide, Some(hull)) else {
        return false;
    };
    let shift = form.shift(form.reach(&wide));
    let band = (Ivl::from(m) * (Ivl::from(tol) - Ivl::from(shift))).lo;
    band > 0.0 && form.local_value(hull).mag() < band
}

/// Whether the field side's uv is affine in the patch's over `ne`, to half of `tol`.
fn affine(
    [ns, fs]: [&Surface; 2],
    ne: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let (lo, hi) = (ne.min(), ne.max());
    let mut foot = |p: Point2| -> Result<Option<Point2>, SsiError> {
        budget.charge(1)?;
        stop.check()?;
        Ok(fs
            .invert(ns.point(p), None, None, budget, stop)
            .ok()
            .map(|f| f.into_foot().at))
    };
    let (Some(q0), Some(q1), Some(q3)) = (
        foot(lo)?,
        foot(Point2::new(hi.x, lo.y))?,
        foot(Point2::new(lo.x, hi.y))?,
    ) else {
        return Ok(false);
    };
    let d = fs.domain();
    let near = |q: Point2| {
        let fix = |x: f64, n: f64, p: Option<f64>| p.map_or(x, |p| x - p * ((x - n) / p).round());
        Point2::new(fix(q.x, q0.x, d.u.period()), fix(q.y, q0.y, d.v.period()))
    };
    let (q1, q3) = (near(q1), near(q3));
    let (e1, e3) = (q1 - q0, q3 - q0);
    Ok([
        (1.0, 1.0),
        (0.5, 0.0),
        (1.0, 0.5),
        (0.5, 1.0),
        (0.0, 0.5),
        (0.5, 0.5),
    ]
    .iter()
    .all(|&(s, t)| {
        let p = ns.point(Point2::new(
            lo.x + (hi.x - lo.x) * s,
            lo.y + (hi.y - lo.y) * t,
        ));
        (fs.point(q0 + e1 * s + e3 * t) - p).length() <= 0.5 * tol
    }))
}

/// Whether every Bézier cell of `ns` over `ne` is proved within the coincidence of `form`, and
/// none proved to stand at an angle to it ([`leans`], row PF7642): a strip no wider across its
/// lean than the coincidence allows lies within it at any angle.
fn lies_on(
    ns: &Surface,
    ne: &Extent2d,
    form: &Implicit,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let Ok(n) = ns.to_nurbs(ne) else {
        return Ok(false);
    };
    let (Some(us), Some(vs)) = (
        breaks(&n, ParamAxis::U, ne.x_min(), ne.x_max()),
        breaks(&n, ParamAxis::V, ne.y_min(), ne.y_max()),
    ) else {
        return Ok(false);
    };
    for u in us.windows(2) {
        for v in vs.windows(2) {
            budget.charge(1)?;
            stop.check()?;
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return Ok(false);
            };
            let on = Extent2d::from_bounds(u0, v0, u1, v1).and_then(|uv| {
                let net = Net::of(ns, &uv)?;
                let g = form.field(&net)?;
                let wk = net.weight_power(form.degree())?;
                let bbox = ns.box_over(uv)?;
                let b = bounds(form, &bbox, &net, tol)?;
                Some(within(&g, &wk, b.coincident) && !leans(ns, form, uv, &bbox, tol))
            });
            if on != Some(true) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `e` with each side moved in by `r`; `None` where nothing is left.
fn shrunk(e: &Extent2d, r: f64) -> Option<Extent2d> {
    Extent2d::from_bounds(e.x_min() + r, e.y_min() + r, e.x_max() - r, e.y_max() - r)
}

/// The four sides of `e`, each as its two ends.
fn sides(e: &Extent2d) -> [[Point2; 2]; 4] {
    let (lo, hi) = (e.min(), e.max());
    let (lh, hl) = (Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y));
    [[lo, hl], [hl, hi], [hi, lh], [lh, lo]]
}

/// The middle sample of the first run of samples along `side` that `inside` keeps.
fn middle_inside(
    [a, b]: [Point2; 2],
    mut inside: impl FnMut(Point2) -> Option<[Point2; 2]>,
) -> Option<[Point2; 2]> {
    let mut run = Vec::new();
    for i in 0..=SAMPLES {
        let t = f64::from(i) / f64::from(SAMPLES);
        let q = a + (b - a) * t;
        match inside(q) {
            Some(x) => run.push(x),
            None if !run.is_empty() => break,
            None => {}
        }
    }
    run.get(run.len() / 2).copied()
}

/// `uv` on `s`, a period at a time into `e` along each periodic direction where that brings
/// it in.
fn into(s: &Surface, e: &Extent2d, uv: Point2) -> Point2 {
    let d = s.domain();
    let fix = |x: f64, lo: f64, hi: f64, p: Option<f64>| match p {
        Some(p) if x < lo => x + p * ((lo - x) / p).ceil(),
        Some(p) if x > hi => x - p * ((x - hi) / p).ceil(),
        _ => x,
    };
    Point2::new(
        fix(uv.x, e.x_min(), e.x_max(), d.u.period()),
        fix(uv.y, e.y_min(), e.y_max(), d.v.period()),
    )
}
