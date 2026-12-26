// Written for solidcorex. Apache-2.0.
//! A hollow ball can cut one notch across a ridge or two separate
//! windows. Changing between the two loses or creates a pair of
//! corners, so tracing just the old boundary cannot carry the edit.

use super::super::{Motion, Request, own, stage, tick, topology};
use super::{Brep, Cx, Done, FaceId, FaceSide, Length, Moved, OffsetError, Surface};
use scx_brep::{EdgeShape, Origin, Origins, op::Report};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_surface::Sphere;
use std::collections::{BTreeMap, BTreeSet};

fn target(id: FaceId, old: &Sphere, request: Request<'_>) -> Option<Sphere> {
    match request {
        Request::Supports([(key, Surface::Sphere(s))]) if id == *key => Some(*s),
        Request::Motion(Motion::Offset(d)) => Sphere::new(
            *old.frame(),
            Length::from_mm(old.radius().mm() - d.mm()),
            old.sense(),
        )
        .ok(),
        Request::Motion(by) => {
            let (Surface::Sphere(s), _) = Surface::Sphere(*old).transformed(&by.rigid()?).ok()?
            else {
                return None;
            };
            Some(s)
        }
        Request::Supports(_) => None,
    }
}

/// First read the lines of the surviving pieces. Check the finite
/// segments on the healed stock before committing to the cut.
fn crosses(
    body: &Brep,
    old: &Sphere,
    new: &Sphere,
    finite: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    for edge in body.edges() {
        tick(cx, budget)?;
        if !matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            }
        ) {
            continue;
        }
        let p = edge.start().point();
        let span = edge.end().point() - p;
        let Some(axis) = span.normalized() else {
            continue;
        };
        let gap = |s: &Sphere| {
            let v = s.frame().origin() - p;
            let t = v.dot(*axis);
            let h = if finite {
                t.clamp(0., span.length())
            } else {
                t
            };
            (v - *axis * h).length() - s.radius().mm()
        };
        let (before, after) = (gap(old), gap(new));
        if (before < -zone && after > zone) || (before > zone && after < -zone) {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(in crate::direct) fn recut(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else { return Ok(None) };
    let invalid = || topology(ids);
    let face = body.face(*id).ok_or_else(invalid)?;
    let Surface::Sphere(old) = face.surface() else {
        return Ok(None);
    };
    if face.shell(FaceSide::Front).region().is_solid() != (old.sense().sign() > 0.) {
        return Ok(None);
    }
    let Some(new) = target(*id, old, request) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    if new.radius().mm() <= zone || !crosses(body, old, &new, false, cx, budget)? {
        return Ok(None);
    }
    // The same cavity must account for the whole missing ball.
    // Exclude other curved features, outside centres and split balls.
    for wall in body.faces().filter(|f| f.id() != *id) {
        tick(cx, budget)?;
        let Some((p, n)) = crate::thin::outward_plane(wall) else {
            return Ok(None);
        };
        if [old, &new]
            .iter()
            .any(|s| (p - s.frame().origin()).dot(n) <= zone)
        {
            return Ok(None);
        }
    }
    let doc = *cx.doc;
    let Some(base) = super::super::end::scan(cx, budget, |pay| stock(body, *id, doc, pay))? else {
        return Ok(None);
    };
    if !crate::polygons::convex(&base.body) || !crosses(&base.body, old, &new, true, cx, budget)? {
        return Ok(None);
    }
    // Keep all stock corners. Losing a corner can separate a second
    // piece of the ball from the one the caller selected.
    for v in base.body.vertices() {
        tick(cx, budget)?;
        if [old, &new]
            .iter()
            .any(|s| v.point().distance(s.frame().origin()) <= s.radius().mm() + zone)
        {
            return Ok(None);
        }
    }
    let tool = cx
        .metered(budget, |cx| scx_make::sphere(new.frame(), new.radius(), cx))
        .map_err(|e| super::construction(&e))?;
    let cut = stage(
        cx,
        budget,
        |cx| {
            scx_boolean::boolean(&base.body, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    let Some(mut made) = cx.metered(budget, |cx| {
        super::contact::accept(&base.body, &cut.body, &cut.changes, ids, cx)?;
        super::finish_on(&[(*id, Surface::Sphere(new))], base.then(cut.kind()), cx)
    })?
    else {
        return Ok(None);
    };
    super::super::end::scan(cx, budget, |pay| {
        carry_ridges(body, &mut made, pay)?;
        carry_windows(body, *id, &mut made, pay)
    })?
    .ok_or_else(|| topology(ids))?;
    Ok(Some(own(made)))
}

/// An interrupted ridge may stay interrupted while another one
/// opens. Its two pieces never met in the actual edit. The outer
/// endpoint of each finite trim survives on its own side of the gap.
fn carry_ridges(
    body: &Brep,
    made: &mut Done<Moved>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let edges = &mut made.changes.edges;
    for merge in std::mem::take(&mut edges.merged) {
        pay()?;
        let left = merge.survivor;
        let Some(split) = edges.split_of(left) else {
            edges.merged.push(merge);
            continue;
        };
        let ([right], [a, b], []) = (
            merge.absorbed.as_slice(),
            split.pieces.as_slice(),
            merge.taken.as_slice(),
        ) else {
            return None;
        };
        let other = if *a == left {
            *b
        } else if *b == left {
            *a
        } else {
            return None;
        };
        let (lo, hi) = (body.edge(left)?, body.edge(*right)?);
        let (start, end) = (made.body.edge(left)?, made.body.edge(other)?);
        if start.start().id() != lo.start().id() || end.end().id() != hi.end().id() {
            return None;
        }
        let i = edges.created.binary_search_by_key(&other, |x| x.0).ok()?;
        edges.created.get_mut(i)?.1 = Origins::new(vec![Origin::Edge(*right)]);
        edges.removed.push(*right);
        for (old, new) in [(lo.end(), start.end()), (hi.start(), end.start())] {
            inherit(
                &mut made.changes.vertices.created,
                new.id(),
                &[Origin::Vertex(old.id())],
            )?;
        }
    }
    edges.removed.sort_unstable();
    Some(())
}

/// A convex stock wall has at most one inner loop from the ball.
/// A complete window that stays open keeps its wall. Transfer its
/// rim across the temporary closure, never to a different wall or to
/// the outer boundary of a notch.
fn carry_windows(
    body: &Brep,
    sphere: FaceId,
    made: &mut Done<Moved>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    for wall in body.faces() {
        pay()?;
        if wall.id() == sphere || wall.loops().len() != 2 {
            continue;
        }
        let old = wall.loops().nth(1)?;
        let Some(new) = made.body.face(wall.id()).and_then(|f| f.loops().nth(1)) else {
            continue;
        };
        // A chart seam can split a circle. Only assign individual
        // pieces if the old or the new rim is a single edge.
        if old.len() != 1 && new.len() != 1 {
            continue;
        }
        let mut edges = Vec::new();
        let mut vertices = Vec::new();
        for u in old.uses() {
            pay()?;
            edges.push(Origin::Edge(u.edge().id()));
            vertices.push(Origin::Vertex(u.start().id()));
        }
        for u in new.uses() {
            pay()?;
            inherit(&mut made.changes.edges.created, u.edge().id(), &edges)?;
            inherit(
                &mut made.changes.vertices.created,
                u.start().id(),
                &vertices,
            )?;
        }
    }
    Some(())
}

fn inherit<I: Ord + Copy>(created: &mut [(I, Origins)], id: I, from: &[Origin]) -> Option<()> {
    let index = created.binary_search_by_key(&id, |x| x.0).ok()?;
    let (_, sources) = created.get_mut(index)?;
    *sources = Origins::new(sources.iter().chain(from).copied().collect());
    Some(())
}

/// The two surviving pieces of each interrupted ridge must be
/// trims of the same line. Extend that line between its original
/// endpoints. No new plane, line or vertex is fitted here.
fn stock(
    body: &Brep,
    id: FaceId,
    doc: scx_brep::Document,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Done<Moved>> {
    let mut draft = body.edit();
    let mut rim = BTreeSet::new();
    let mut tips = BTreeSet::new();
    let mut walls = BTreeSet::new();
    for u in body.face(id)?.uses() {
        pay()?;
        tips.insert(u.start().id());
        rim.insert(u.edge().id());
        for f in u.edge().fins() {
            pay()?;
            if f.face != id {
                walls.insert(f.face);
            }
        }
    }
    let mut lines = BTreeMap::new();
    let mut removed = BTreeMap::new();
    let mut pieces = Vec::new();
    for v in &tips {
        pay()?;
        for e in body.vertex(*v)?.edges() {
            pay()?;
            if rim.contains(&e.id()) {
                continue;
            }
            let EdgeShape::Curve {
                curve: scx_curve::Curve::Line(l),
                interval,
            } = e.shape()
            else {
                return None;
            };
            if e.geometry().accuracy.is_some()
                || tips.contains(&e.end().id()) && tips.contains(&e.start().id())
            {
                return None;
            }
            pieces.push((e, *l, *interval));
        }
    }
    for &(left, line, i) in &pieces {
        if !tips.contains(&left.end().id()) {
            continue;
        }
        let mut mate = None;
        for &(right, other, j) in &pieces {
            pay()?;
            if other == line && tips.contains(&right.start().id()) && i.max() < j.min() {
                if mate.is_some() {
                    return None;
                }
                mate = Some((right, j));
            }
        }
        let (right, j) = mate?;
        if removed.insert(right.id(), left.id()).is_some() {
            return None;
        }
        let g = draft.edge_mut(left.id())?;
        g.ends[1] = right.end().id();
        let EdgeShape::Curve { interval, .. } = &mut g.shape else {
            return None;
        };
        *interval = Extent1d::new(i.min(), j.max())?;
        lines.insert(left.id(), g.clone());
    }
    if 2 * removed.len() != pieces.len() {
        return None;
    }
    draft.remove_face(id)?;
    // A single plane can have split into islands. Walk its remaining
    // directed edges once, requiring exactly one closed circuit.
    while let Some(wall) = walls.pop_first() {
        let face = body.face(wall)?;
        let mut next = BTreeMap::new();
        let mut group = vec![wall];
        for &other in &walls {
            pay()?;
            let f = body.face(other)?;
            if face.surface() == f.surface() && face.record().sides == f.record().sides {
                group.push(other);
            }
        }
        for f in group {
            if f != wall {
                walls.remove(&f);
                draft.merge_face(f, wall)?;
            }
            for u in body.face(f)?.record().loops.iter().flat_map(|lp| &lp.uses) {
                pay()?;
                if rim.contains(&u.edge) || removed.contains_key(&u.edge) {
                    continue;
                }
                let g = lines.get(&u.edge).unwrap_or(body.edge(u.edge)?.geometry());
                if next
                    .insert(g.start(u.sense), (g.end(u.sense), u.clone()))
                    .is_some()
                {
                    return None;
                }
            }
        }
        let start = *next.keys().next()?;
        let mut at = start;
        let mut uses = Vec::new();
        while let Some((end, u)) = next.remove(&at) {
            uses.push(u);
            at = end;
        }
        if !next.is_empty() || at != start {
            return None;
        }
        draft.edit_face(wall, |r| r.loops = vec![scx_brep::LoopRecord::new(uses)])?;
        draft.write_pcurves(wall, &doc).ok()?;
    }
    for e in rim {
        draft.remove_edge(e)?;
    }
    for (lost, keep) in removed {
        draft.merge_edge(lost, keep)?;
    }
    for v in tips {
        draft.remove_vertex(v)?;
    }
    let (stock, changes) = draft.finish(&doc).ok()?;
    Some(Done::new(stock, changes, Report::empty(0)))
}
