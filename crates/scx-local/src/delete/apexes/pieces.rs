// Written for solidcorex. Apache-2.0.
//! A cone run on to its point, whole or in pieces (row `PF12140`): a hole's countersink in two
//! halves, as STEP files bring it, or whole over a wall in halves, its rim then in arcs.
//!
//! The pieces part along straight edges of the cone, each through its point; a whole cone has its
//! seam there. At every vertex of
//! the rim where one stands a new edge runs straight on to the point, and between two such edges
//! the piece takes the point as its end there, a collapsed edge of its own. A line from any point
//! of a cone to its point lies on the cone, so nothing is fitted.

use std::collections::BTreeSet;

use super::{
    BTreeMap, Bound, Curve, EdgeShape, Extent3d, FaceId, Length, LocalDefect, LocalError, Plan,
    Point3, Reach, Sense, Work, absent, bound_use, nth,
};
use crate::delete::{Ins, edges_box, pay, planned_reach};
use scx_num::extent1d::Extent1d;

/// What stands off the gap at a vertex of the rim.
enum Off {
    Nothing,
    /// The straight edge the cone's pieces part along, or its seam.
    Straight(scx_curve::Line),
    Other,
}

/// What stands off the gap at the end of the bound `b`.
fn spoke(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    b: &Bound,
    apex: Point3,
) -> Result<Off, LocalError> {
    let body = work.body;
    let v = body.vertex(b.to).ok_or_else(|| absent(b.to.into()))?;
    let mut found = Off::Nothing;
    for e in v.edges() {
        pay(work, 1)?;
        if e.fins().any(|f| gone.contains(&f.face)) {
            continue;
        }
        let (
            EdgeShape::Curve {
                curve: Curve::Line(line),
                ..
            },
            Off::Nothing,
        ) = (e.shape(), &found)
        else {
            return Ok(Off::Other);
        };
        let [p, q] = e.ends();
        let far = if p == b.to { q } else { p };
        let far = body.vertex(far).ok_or_else(|| absent(far.into()))?.point();
        // On towards the point, not back from it.
        if far.distance(apex) <= v.point().distance(apex) {
            return Ok(Off::Other);
        }
        found = Off::Straight(*line);
    }
    Ok(found)
}

/// The parameter of `p`'s foot on `line`, and how far off it `p` lies.
fn foot(line: &scx_curve::Line, p: Point3) -> (f64, f64) {
    let d = line.direction();
    let t = (p - line.origin()).dot(d) / d.dot(d);
    (t, line.point(t).distance(p))
}

/// Plans the closure of the rim `c`, circles of cones whose points lie within the tolerance of
/// `apex`, the first one's; `gone` holds the deleted `faces`. `None` where its vertices hold anything
/// but the pieces' straight edges, and the plan is then as it was.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    (faces, gone): (&[FaceId], &BTreeSet<FaceId>),
    c: &[Bound],
    apex: Point3,
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    // Where a new edge starts, by the bound it stands at the end of, and how it runs to the point.
    let mut starts: Vec<(usize, Curve, Extent1d, Sense)> = Vec::new();
    for (i, b) in c.iter().enumerate() {
        let next = nth(c, (i + 1) % c.len())?;
        match spoke(work, gone, b, apex)? {
            // A vertex of the rim alone goes with the rim.
            Off::Nothing if b.face == next.face => {}
            Off::Nothing | Off::Other => return Ok(None),
            Off::Straight(line) => {
                let at = work.body.vertex(b.to).ok_or_else(|| absent(b.to.into()))?;
                let ((from, off), (to, past)) = (foot(&line, at.point()), foot(&line, apex));
                if off > work.tol || past > work.tol {
                    return Ok(None);
                }
                // On the old edge's line as it runs, for the two to be one edge.
                let up = if from < to {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let ivl = Extent1d::new(from.min(to), from.max(to));
                let Some(ivl) = ivl.filter(|x| x.length() > 0.0) else {
                    return Ok(None);
                };
                starts.push((i, Curve::Line(line), ivl, up));
            }
        }
    }
    if starts.is_empty() {
        return Ok(None);
    }
    let first = plan.edges.len();
    let edge = |k: usize| first + k % starts.len();
    let mut patch: Option<Extent3d> = None;
    let mut grown = Vec::with_capacity(starts.len());
    // Each piece's bounds: from the one after a new edge to the one the next stands at.
    let mut runs = Vec::with_capacity(starts.len());
    for (k, (at, ..)) in starts.iter().enumerate() {
        let (end, ..) = nth(&starts, (k + 1) % starts.len())?;
        let count = (end + c.len() - at - 1) % c.len() + 1;
        // Each bound is read here, its edge's box with it, and once more as the plan is written.
        pay(work, count)?;
        let mut run = Vec::with_capacity(count);
        for j in 0..count {
            run.push(*nth(c, (at + 1 + j) % c.len())?);
        }
        let b = *nth(&run, 0)?;
        if run.iter().any(|x| (x.face, x.lp) != (b.face, b.lp)) {
            return Ok(None);
        }
        for x in &run {
            let u = bound_use(work.body, x)?;
            let own = edges_box(work.body, work.held, &[u])?;
            patch = Some(patch.map_or(own, |p| p.union(own)));
        }
        grown.push((vec![b.face], vec![edge(k), edge(k + 1)]));
        runs.push(run);
    }
    let tip = Extent3d::hull([work.held.point(apex)]).ok_or(LocalDefect::NoBox)?;
    let patch = patch.ok_or(LocalDefect::Boundary)?.union(tip);
    for (at, curve, ivl, _) in &starts {
        pay(work, 1)?;
        // One edge with the old one, which stays: two pieces on one cone aren't made one.
        plan.splits.insert(plan.edges.len());
        plan.seams.insert(nth(c, *at)?.to);
        plan.edges.push((curve.clone(), *ivl, [nth(c, *at)?.to; 2]));
    }
    // The new edge's end at the point.
    let slot = |up: Sense| usize::from(up == Sense::Forward);
    let ends = starts.iter().enumerate();
    plan.fresh
        .push((apex, ends.map(|(k, s)| (edge(k), slot(s.3))).collect()));
    planned_reach(work, faces, (&grown, &BTreeSet::new()), limits, plan)?;
    for (k, run) in runs.iter().enumerate() {
        pay(work, run.len())?;
        let b = nth(run, 0)?;
        let pole = plan.poles.len();
        let (up, back) = (nth(&starts, k)?.3, nth(&starts, (k + 1) % starts.len())?.3);
        plan.poles.push((edge(k), slot(up)));
        let ed = plan.edits.entry((b.face, b.lp)).or_default();
        ed.out.extend(run.iter().map(|x| x.pos));
        ed.new.entry(b.pos).or_default().extend([
            (Ins::New(edge(k)), up),
            (Ins::Pole(pole), Sense::Forward),
            (Ins::New(edge(k + 1)), back.reversed()),
        ]);
        plan.touched.insert(b.face);
    }
    Ok(Some(Reach::whole(patch)))
}
