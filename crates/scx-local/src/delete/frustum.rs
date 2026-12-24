// Written for solidcorex. Apache-2.0.
//! Adjacent flats clipped from a frustum. On a steep taper the cuts can
//! meet on the large cap while leaving separate conical patches at the
//! small end. Each missing arc belongs to a cap, even where the gap
//! visits the same cap several times. No conic intersection is needed.
//!
//! Restrict the construction to a complete shell with one conical
//! support, two transverse caps and the selected axial planes. Restore
//! each cap along its own circular spokes. The gap then lies on that
//! cone. Extend one wall run around the reversed boundary of the gap
//! and let the regular heal merge the other patches. The complete rim
//! circles bound all the new material for the patch interference check.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::extent3d::Extent3d;
use scx_surface::Surface;

use super::{Bound, Ins, Plan, Run, bound_use, nth, put_run, runs_of, straight};
use crate::error::{LocalDefect, LocalError};
use crate::replace::Work;

/// Prefer to keep one uninterrupted section from rim to rim as the
/// seam, farthest from tangency. A rim can meet two wall runs at one
/// vertex, so look at the incident circles, not just the next run.
fn bridge(
    work: &Work<'_, '_>,
    runs: &[Run],
    caps: &BTreeSet<FaceId>,
    rim: &BTreeMap<VertexId, FaceId>,
) -> Result<Option<usize>, LocalError> {
    let mut bridges = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        if caps.contains(&r.face) {
            continue;
        }
        let start = rim.get(&nth(&r.bounds, 0)?.from);
        let end = rim.get(&r.junction);
        if start.is_some() && end.is_some() && start != end {
            let mut score = f64::INFINITY;
            if let [x] = &r.bounds[..] {
                let e = work
                    .body
                    .edge(bound_use(work.body, x)?.edge)
                    .ok_or(LocalDefect::Boundary)?;
                if let EdgeShape::Curve {
                    curve: Curve::Hyperbola(h),
                    ..
                } = e.shape()
                {
                    score = h.semi_y().mm();
                }
            }
            bridges.push((i, score));
        }
    }
    let [(a, x), (b, y)] = bridges[..] else {
        return Ok(None);
    };
    if nth(runs, a)?.face != nth(runs, b)?.face || !x.min(y).is_finite() {
        return Ok(None);
    }
    Ok(Some(if x > y { a } else { b }))
}

pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    if faces.len() < 2 {
        return Ok(None);
    }
    let body = work.body;
    let Some(runs) = runs_of(c) else {
        return Ok(None);
    };
    let mut caps = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut surface = None;
    for r in &runs {
        let s = body.face(r.face).ok_or(LocalDefect::Boundary)?.surface();
        match s {
            Surface::Cone(_) => {
                if surface.is_some_and(|u| u != s) {
                    return Ok(None);
                }
                surface = Some(s);
                walls.insert(r.face);
            }
            Surface::Plane(_) => {
                caps.insert(r.face);
            }
            _ => return Ok(None),
        }
    }
    let Some(Surface::Cone(cone)) = surface else {
        return Ok(None);
    };
    if caps.len() != 2 {
        return Ok(None);
    }
    let axis = cone.frame().z().as_vec();
    let mut members = walls.clone();
    members.extend(&caps);
    members.extend(faces);
    let mut arcs = BTreeMap::new();
    let mut rim = BTreeMap::new();
    let mut circles = BTreeMap::new();
    for &id in &members {
        work.stop.check().map_err(|_| LocalError::Stopped)?;
        work.budget.charge(1).map_err(CurveError::Exhausted)?;
        let f = body.face(id).ok_or(LocalDefect::Boundary)?;
        if f.record().loops.len() != 1 {
            return Ok(None);
        }
        if !walls.contains(&id) {
            let Surface::Plane(p) = f.surface() else {
                return Ok(None);
            };
            let n = p.frame().z().as_vec();
            let off = if caps.contains(&id) {
                n.cross(axis).length()
            } else {
                n.dot(axis).abs()
            };
            if off > 64. * f64::EPSILON {
                return Ok(None);
            }
        }
        for u in f.uses() {
            let e = u.edge();
            let mut fins = e.fins();
            let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                return Ok(None);
            };
            let other = if a.face == id { b.face } else { a.face };
            if id == other || !members.contains(&other) {
                return Ok(None);
            }
            if walls.contains(&id) && walls.contains(&other) {
                return Ok(None);
            }
            if caps.contains(&id) && walls.contains(&other) {
                let EdgeShape::Curve {
                    curve: curve @ Curve::Circle(circle),
                    ..
                } = e.shape()
                else {
                    return Ok(None);
                };
                let off = circle.frame().origin() - cone.frame().origin();
                if off.cross(axis).length() > work.tol
                    || circle.frame().z().as_vec().cross(axis).length() * circle.radius().mm()
                        > work.tol
                    || cone.invert(circle.point(0.), None).foot().distance > work.tol
                    || !scx_curve::circle_gap::same_circle(
                        circles.entry(id).or_insert(*circle),
                        circle,
                        work.tol,
                    )
                {
                    return Ok(None);
                }
                for v in e.ends() {
                    if rim.insert(v, id).is_some_and(|old| old != id) {
                        return Ok(None);
                    }
                    arcs.insert(v, (e.id(), curve.clone()));
                }
            }
        }
    }
    if circles.len() != 2 {
        return Ok(None);
    }
    let Some(anchor) = bridge(work, &runs, &caps, &rim)? else {
        return Ok(None);
    };
    let mut joins = BTreeMap::new();
    let mut cover: Option<Extent3d> = None;
    for (i, r) in runs.iter().enumerate() {
        if !caps.contains(&r.face) {
            continue;
        }
        let start = nth(&r.bounds, 0)?.from;
        if rim.get(&r.junction) != Some(&r.face) || rim.get(&start) != Some(&r.face) {
            return Ok(None);
        }
        let Some((s, curve)) = arcs.get(&start) else {
            return Ok(None);
        };
        let Some(e) = straight(work, *s, curve, start, r.junction)? else {
            return Ok(None);
        };
        let part = work.held.curve(&e.0, 0., std::f64::consts::TAU)?;
        cover = Some(cover.map_or(part, |x| x.union(part)));
        joins.insert(i, e);
    }
    // Walk backwards from the run being replaced, opposite to the
    // cap arcs and the other surviving pieces of this same cone.
    let n = runs.len();
    let extend = nth(&runs, anchor)?;
    let mut back = Vec::new();
    for k in 1..n {
        let i = (anchor + n - k) % n;
        let r = nth(&runs, i)?;
        if let Some((curve, span, ends, sense)) = joins.remove(&i) {
            let id = plan.edges.len();
            plan.edges.push((curve, span, ends));
            put_run(plan, r, vec![(Ins::New(id), sense)])?;
            back.push((Ins::New(id), sense.reversed()));
        } else {
            for x in r.bounds.iter().rev() {
                let u = bound_use(body, x)?;
                back.push((Ins::Old(u.edge), u.sense.reversed()));
                plan.kept.insert(u.edge);
            }
            plan.fuse.push((extend.face, r.face));
        }
    }
    put_run(plan, extend, back)?;
    plan.open.extend(arcs.values().map(|x| x.0));
    Ok(cover)
}
