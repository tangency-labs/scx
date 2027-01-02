// Written for solidcorex. Apache-2.0.
//! A blended edge's end vertex where the body touches itself, split into one vertex per fan
//! of faces before the blend and joined again after it (row `PF1564`; the pin's
//! `parameters_split_blended_vertex_fans` and `join_blended_vertex_fans`, the fork's
//! `SmFilletExecutive::SplitBlendedVertexFans` / `JoinBlendedVertexFans`, WR-665).
//!
//! **Split.** Each asked edge's two end vertices, once each and not one made here, are split
//! by their fans ([`scx_local::split_vertex_fans`]). A vertex with one fan is left as it is.
//! So each fan's corner is planned on its own: on two cubes' worth of material that touch
//! along one point (the pin's `issue_2088` up-down squares), an edge of one fan ends square on
//! that fan's faces and does not meet the other fan's.
//!
//! **A touch along an edge** (scx#1346). Two blocks that touch along an edge share it, an edge of
//! four faces, so the fans at its ends hold together by it. Where an asked edge ends at one, that
//! edge is split first, into one for each side ([`scx_local::split_touching_edge`]): across the
//! material where the asked edges ending there are convex, so that each block is blended as if it
//! stood alone, across the space where they are concave, whose rounds fill it. It is left as it
//! is where an asked edge there is neither, or two differ, and where its sides do not come apart.
//! After the blend the two are one edge again over the stretch both still have
//! ([`scx_local::join_touching_edges`]).
//!
//! **Join.** After the blend, the vertices of the result still at a split point (within their
//! own reach of it: the zone, or a recorded accuracy past it) are joined into the first of
//! them ([`scx_local::join_vertex_fans`]). Where the blend took the point away, none is left.
//!
//! The split and the join change no geometry. Their changes are composed with the blend's,
//! so the result's changes are told from the body as given.
//!
//! **Differences from the pin.** A vertex is split only where its edges, joined through the
//! faces they share, fall into two groups or more. A face that touches itself at the vertex
//! (its loop passing it in two fans) joins them into one group, and that vertex is left as
//! it is; the pin's split cuts it.
//!
//! **Seam run-ons.** As the pin, the edges that continue an asked edge across a seam's vertex
//! (`parameters_runs_on_across_seams`, added to the edge list before the split; scx's
//! `insert::runs_on_across_seams`) have their ends split too, so a run-on's far end where the
//! body touches itself is split as an asked edge's is.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, Origin, Vertex, VertexId};
use scx_curve::Curve;
use scx_local::{LocalError, TouchSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;

use crate::error::PlanError;
use crate::plan::{Bend, BlendAsk, Character};
use crate::{Blended, InsertError, NoItems};

/// The body with its asked edges' ends split by their fans, what that changed, and the
/// points split.
pub(crate) struct Split {
    /// The body split.
    pub body: Brep,
    /// What the split changed.
    pub changes: Changes,
    /// The point of each vertex split, in order.
    pub points: Vec<Point3>,
    /// The edges split along a touch.
    pub touches: Vec<Touch>,
}

/// An edge the body touched itself along, split.
pub(crate) struct Touch {
    /// The asked edge's end it was split for.
    vertex: VertexId,
    /// The edges it is now, one a side.
    edges: Vec<EdgeId>,
}

impl Touch {
    /// The edge `split` parted, with an end `vertex` of it.
    pub(crate) fn new(vertex: VertexId, split: &scx_local::TouchSplit) -> Self {
        Self {
            vertex,
            edges: split.edges.clone(),
        }
    }
}

impl Split {
    /// `before`, then the edit of its body that gave `done`.
    pub(crate) fn then(before: Option<Self>, done: Done<scx_local::NoItems>) -> Self {
        match before {
            None => Self {
                body: done.body,
                changes: done.changes,
                points: Vec::new(),
                touches: Vec::new(),
            },
            Some(s) => Self {
                changes: s.changes.then(done.changes, &done.body, |o| o),
                body: done.body,
                ..s
            },
        }
    }
}

/// Runs `f` on a budget of its own, whose work is noted however `f` ends.
pub(crate) fn paid<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &Stop) -> Result<T, InsertError>,
) -> Result<T, InsertError> {
    let mut budget = cx.budget();
    let made = f(&mut budget, cx.stop);
    cx.scratch.note_charged(budget.uncounted());
    made
}

/// Pays for `items` before they are read, and polls the stop.
fn pay(budget: &mut Budget, stop: &Stop, items: usize) -> Result<(), InsertError> {
    stop.check()?;
    Ok(budget.charge(items as u64)?)
}

/// `cause` of a split or a join at `vertex`: a stop and a spent budget as themselves, which no retry
/// of the blend may take for a refusal.
pub(crate) fn fans(vertex: VertexId, cause: LocalError, cx: &Cx<'_>) -> InsertError {
    match cause.kind() {
        ErrorKind::Cancelled => InsertError::Stopped,
        ErrorKind::Exhausted => InsertError::Exhausted(Exhausted {
            limit: cx.budget().limit(),
        }),
        _ => InsertError::Fans { vertex, cause },
    }
}

/// The edges of more than two faces at the ends of the asked edges, none of them asked, each with
/// the end and the side of the touch that stays whole (module docs). An asked edge's bend is read
/// as the plan reads it; one not read gives no side, and the plan refuses it by name.
fn touching(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, (VertexId, TouchSide)>, InsertError> {
    let mut out: BTreeMap<EdgeId, Option<(VertexId, TouchSide)>> = BTreeMap::new();
    let mut asked: BTreeSet<EdgeId> = BTreeSet::new();
    for a in asks {
        pay(budget, stop, a.edges.len())?;
        asked.extend(&a.edges);
    }
    for (e, size) in (asks.iter()).flat_map(|a| a.edges.iter().map(|&e| (e, a.size.scale().mm()))) {
        let Some(edge) = body.edge(e) else { continue };
        let ends: BTreeSet<VertexId> = edge.ends().into_iter().collect();
        let mut near: Vec<(EdgeId, VertexId)> = Vec::new();
        for v in ends {
            for g in body.vertex(v).into_iter().flat_map(Vertex::edges) {
                pay(budget, stop, 1)?;
                if g.fins().len() >= 4 && !asked.contains(&g.id()) {
                    near.push((g.id(), v));
                }
            }
        }
        if near.is_empty() {
            continue;
        }
        let side = match crate::plan::character(body, e, size, budget, stop) {
            Ok(Character::Sharp(Bend::Convex)) => Some(TouchSide::Material),
            Ok(Character::Sharp(Bend::Concave)) => Some(TouchSide::Void),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(PlanError::Exhausted(x)) => return Err(x.into()),
            Ok(Character::Smooth) | Err(_) => None,
        };
        for (g, v) in near {
            out.entry(g)
                .and_modify(|was| *was = was.filter(|w| Some(w.1) == side))
                .or_insert_with(|| side.map(|s| (v, s)));
        }
    }
    Ok((out.into_iter())
        .filter_map(|(e, at)| Some((e, at?)))
        .collect())
}

/// [`Split`] of `body` for `asks`: `None` where no end vertex has more than one fan, nor an edge
/// of a touch (module docs). Its steps share one budget, and their work is noted in the scratch.
///
/// # Errors
///
/// [`InsertError::Fans`] where a split is refused or unsupported; a stop and a spent budget.
pub(crate) fn split(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Split>, InsertError> {
    let mut done: BTreeSet<VertexId> = BTreeSet::new();
    let mut out: Option<Split> = None;
    // (#2864) the edges an asked edge runs on into across a seam's vertex, whose far ends
    // the pin splits too: it adds them to the edge list before its split
    // perf: the seam walk runs here and again before the plan (SD46's walk, topology, knot
    // reads and one tangent test per end of each asked edge)
    let ran = crate::insert::runs_on_across_seams(body, asks)?;
    let asks = ran.as_deref().unwrap_or(asks);
    let mut left = cx.budget();
    // perf: the edges at each asked edge's ends counted for their faces; a split only at a touch
    let touching = cx.metered(&mut left, |cx| {
        paid(cx, |budget, stop| touching(body, asks, budget, stop))
    })?;
    for (edge, (vertex, side)) in touching {
        let on = out.as_ref().map_or(body, |s| &s.body);
        let Some(split) = cx.metered(&mut left, |cx| {
            scx_local::split_touching_edge(on, edge, side, cx)
                .map_err(|cause| fans(vertex, cause, cx))
        })?
        else {
            continue;
        };
        let points: Vec<Point3> = (split.made.iter())
            .filter_map(|&v| split.done.body.vertex(v).map(Vertex::point))
            .collect();
        let touch = Touch::new(vertex, &split);
        done.extend(split.made);
        let next = Split::then(out.take(), split.done);
        let s = out.insert(next);
        s.points.extend(points);
        s.touches.push(touch);
    }
    for &e in asks.iter().flat_map(|a| &a.edges) {
        let ends = match body.edge(e) {
            Some(edge) => edge.geometry().ends,
            // an edge not in the body: the plan refuses it by name
            None => continue,
        };
        for v in ends {
            if !done.insert(v) {
                continue;
            }
            let on = out.as_ref().map_or(body, |s| &s.body);
            // one fan (or a wire edge, or fans sharing an edge): nothing to split, read
            // before the split's draft is made
            if !may_split(on, v) {
                continue;
            }
            let split = cx.metered(&mut left, |cx| {
                scx_local::split_vertex_fans(on, v, cx).map_err(|cause| fans(v, cause, cx))
            })?;
            if split.made.is_empty() {
                continue;
            }
            let point = on.vertex(v).map(Vertex::point);
            done.extend(split.made.iter().copied());
            let scx_local::FansSplit { done: d, .. } = split;
            let next = Split::then(out.take(), d);
            let s = out.insert(next);
            s.points.extend(point);
        }
    }
    Ok(out)
}

/// Whether `v` has more than one fan, read without a draft: its edges, joined where they
/// bound one face, are not all one group. Edges of one fan are joined through the face
/// corners between them, so two groups are two fans. A face that touches itself at the vertex
/// joins its fans into one group here, and is not split (module docs).
fn may_split(body: &Brep, v: VertexId) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let mut faces: Vec<BTreeSet<FaceId>> = Vec::new();
    for e in vertex.edges() {
        let fs: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        if fs.is_empty() {
            // a wire edge: the split leaves the vertex
            return false;
        }
        faces.push(fs);
    }
    // the edges reached from the first through the faces they share; one left over is
    // another fan's
    let Some((first, mut rest)) = faces.split_first().map(|(f, r)| (f.clone(), r.to_vec())) else {
        return false;
    };
    let mut reached = first;
    loop {
        let before = rest.len();
        rest.retain(|fs| {
            if reached.is_disjoint(fs) {
                return true;
            }
            reached.extend(fs.iter().copied());
            false
        });
        if rest.is_empty() {
            return false;
        }
        if rest.len() == before {
            return true;
        }
    }
}

/// The edges each side of each of `touches` is after the edits `changes` that made `body`. The
/// changes are read once, whatever the touches: what joined a side's edge, then what it was cut in.
fn now(
    touches: &[Touch],
    changes: &Changes,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Vec<EdgeId>>>, InsertError> {
    // what each edge of a side is as one edge, itself where nothing took it
    let mut one: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for e in touches.iter().flat_map(|t| &t.edges) {
        pay(budget, stop, 1)?;
        one.insert(*e, *e);
    }
    for m in &changes.edges.merged {
        pay(budget, stop, 1 + m.absorbed.len())?;
        for e in &m.absorbed {
            if let Some(into) = one.get_mut(e) {
                *into = m.survivor;
            }
        }
    }
    let mut pieces: BTreeMap<EdgeId, Vec<EdgeId>> =
        one.values().map(|&e| (e, Vec::new())).collect();
    for s in &changes.edges.split {
        pay(budget, stop, 1)?;
        if let Some(pieces) = pieces.get_mut(&s.from) {
            pay(budget, stop, s.pieces.len())?;
            pieces.clone_from(&s.pieces);
        }
    }
    // one taken away and made again, not said to be a cut ([`crate::insert::pieces_of`])
    let mut again: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    for e in &changes.edges.removed {
        pay(budget, stop, 1)?;
        if pieces.get(e).is_some_and(Vec::is_empty) {
            again.insert(*e, Vec::new());
        }
    }
    if !again.is_empty() {
        for (made, from) in &changes.edges.created {
            pay(budget, stop, 1)?;
            if let [Origin::Edge(from)] = from.as_slice()
                && let Some(pieces) = again.get_mut(from)
            {
                pieces.push(*made);
            }
        }
    }
    pieces.extend(again);
    let mut out = Vec::with_capacity(touches.len());
    for t in touches {
        let mut sides = Vec::with_capacity(t.edges.len());
        for e in &t.edges {
            let e = one.get(e).copied().unwrap_or(*e);
            let mut side = pieces.get(&e).cloned().unwrap_or_default();
            if side.is_empty() {
                side.push(e);
            }
            pay(budget, stop, side.len())?;
            side.retain(|&e| body.edge(e).is_some());
            sides.push(side);
        }
        out.push(sides);
    }
    Ok(out)
}

/// The slots of a body's vertices a walk reads from one payment, and poll of the stop, to the next.
const BLOCK: usize = 256;

/// The vertices of `body` that are `there`, in id order. `pay` is asked for each block of slots before it
/// is read, those left empty too: a body may have many more of them than vertices.
fn standing(
    body: &Brep,
    there: impl Fn(Vertex<'_>) -> bool,
    mut pay: impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<Vec<VertexId>, InsertError> {
    let end = u32::try_from(body.vertex_slots()).unwrap_or(u32::MAX);
    let mut out = Vec::new();
    for from in (0..end).step_by(BLOCK) {
        let block = from..end.min(from.saturating_add(BLOCK as u32));
        pay(block.len())?;
        out.extend(
            block
                .map(VertexId::from_raw)
                .filter(|&v| body.vertex(v).is_some_and(&there)),
        );
    }
    Ok(out)
}

/// How far along a touch from its end [`grazes`] reads, in zones: at most, and at least.
const BESIDE: [f64; 2] = [10.0, 2.0];

/// The halvings [`near_end`] makes at most.
const HALVINGS: usize = 128;

/// A point of `curve` close to its place `end` at the parameter `from`, on the way to `to`: from halfway
/// on, halved until it is within [`BESIDE`] zones of it. Measured on the curve itself, whatever its speed.
/// `None` where that falls short of the lesser distance: the stretch is too short to read, or not read.
fn near_end(
    curve: &Curve,
    [from, to]: [f64; 2],
    end: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, InsertError> {
    let mut step = 0.5 * (to - from);
    for _ in 0..HALVINGS {
        pay(budget, stop, 1)?;
        let at = curve.point(from + step);
        let far = at.distance(end);
        if far <= BESIDE[0] * zone {
            return Ok((far >= BESIDE[1] * zone).then_some(at));
        }
        step *= 0.5;
    }
    Ok(None)
}

/// Whether another part of the body still runs along one of `edges`, what one side of a touch has
/// left where the blend took another side's edge whole: a round as large as the touch is long
/// comes level with it at its end, and the parts stay within the resolution of one another over a
/// stretch neither has an edge for. Read at one point near each end ([`near_end`]), on the faces at
/// the vertices that stand there apart from the edge's own: a flat face leaves the line faster.
///
/// It says nothing of the rest of the edge: a part that leaves the line at its end and comes back
/// to it further on is not seen. An end not read, or too short to read, is taken to graze.
fn grazes(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone();
    for e in edges.iter().filter_map(|&e| body.edge(e)) {
        pay(budget, stop, 1 + e.fins().len())?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let own: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        for (v, ways) in [
            (e.start(), [interval.min(), interval.max()]),
            (e.end(), [interval.max(), interval.min()]),
        ] {
            let mut beside: BTreeSet<FaceId> = BTreeSet::new();
            let there =
                |w: Vertex<'_>| w.id() != v.id() && w.point().distance(v.point()) <= zone.mm();
            for w in standing(body, there, |n| pay(budget, stop, n))? {
                for x in body.vertex(w).into_iter().flat_map(Vertex::edges) {
                    pay(budget, stop, 1 + x.fins().len())?;
                    beside.extend(x.fins().map(|f| f.face).filter(|f| !own.contains(f)));
                }
            }
            if beside.is_empty() {
                continue;
            }
            let Some(at) = near_end(curve, ways, v.point(), zone.mm(), budget, stop)? else {
                return Ok(true);
            };
            for f in beside {
                match scx_bodyq::point_on_face(body, f, at, zone, budget, stop) {
                    Ok(None) => {}
                    Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                        return Err(Exhausted { limit }.into());
                    }
                    Err(scx_bodyq::BodyqError::Cancelled) => return Err(InsertError::Stopped),
                    // what is not read is not taken for a body that is right
                    Ok(Some(_)) | Err(_) => return Ok(true),
                }
            }
        }
    }
    Ok(false)
}

/// `said`, told of the body `joined` made of `from`, and with what that join says but for its work.
fn after(said: Report<NoItems>, from: &Brep, joined: &Done<scx_local::NoItems>) -> Report<NoItems> {
    let mut said = crate::insert::retold(said, from, &joined.changes, &joined.body);
    let mut told = joined.report.clone().kind();
    told.work = 0;
    said.extend(told);
    said
}

/// `body` without those of `edges` that one face alone has left, on both sides: it stood on the touch
/// (a side that a pocket's corner lies on), and runs on across it. The ends no edge is left at go too, and
/// two edges of one line that met there are one. `None` where there is none.
///
/// # Errors
///
/// A spent budget, a stop, and a body that does not finish.
fn across(
    body: &Brep,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<scx_local::NoItems>>, InsertError> {
    let doc = *cx.doc;
    let proofs = cx.settings.proofs;
    paid(cx, |budget, stop| {
        pay(budget, stop, edges.len())?;
        let bare: BTreeSet<EdgeId> = (edges.iter())
            .filter_map(|&e| body.edge(e))
            .filter(|e| e.is_bare_slit())
            .map(scx_brep::Edge::id)
            .collect();
        if bare.is_empty() {
            return Ok(None);
        }
        let faces: BTreeSet<FaceId> = (bare.iter())
            .filter_map(|&e| body.edge(e))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        let uses = |f: &FaceId| {
            let loops = body.face(*f).map(|f| f.loops().map(|l| l.uses().len()));
            loops.map_or(0, Iterator::sum::<usize>)
        };
        pay(budget, stop, faces.iter().map(uses).sum())?;
        let mut draft = body.edit();
        let gone = draft.take_out_slits(bare, body.resolution().zone());
        if gone.is_empty() {
            return Ok(None);
        }
        let ends: BTreeSet<VertexId> = (gone.iter())
            .filter_map(|&e| body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        for v in ends {
            match draft.vertex(v).map_or(0, |v| v.edges().count()) {
                0 => {
                    draft.remove_vertex(v);
                }
                2 => {
                    let join = draft.join_curves_at_fitting(v, &doc, proofs, budget, stop);
                    if join.is_err() {
                        // two that are not of one curve stay two; a spent budget and a stop end it
                        pay(budget, stop, 0)?;
                    }
                }
                _ => {}
            }
        }
        let (made, changes) =
            (draft.finish(&doc)).map_err(|u| InsertError::Finish(Box::new(u.cause), None))?;
        Ok(Some(Done::new(made, changes, Report::empty(budget.used()))))
    })
}

/// `blended`, the blend of `split`'s body, with the edges of each touch joined, and then its
/// vertices still at one of the points split into the first of them there (module docs), its
/// changes composed after `split`'s. The steps share one budget; what the blend said of what is still
/// in the body is kept, and the report counts their work after the blend's.
///
/// # Errors
///
/// [`InsertError::Fans`] where a join is refused; a stop and a spent budget.
pub(crate) fn join(
    (before, points, touches): (Changes, Vec<Point3>, Vec<Touch>),
    blended: Blended,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = blended;
    let corners = crate::made_corner::traced(corners, &before);
    let began = cx.scratch.charged();
    let mut left = cx.budget();
    // what the blend said and what the joins say, an accuracy raised: each told of the body as it is after the
    // next join, so that a vertex kept by one and taken in by another is the one left. The joins' work is what
    // they and the searches between them charge, counted once at the end
    let mut said = done.report;
    let mut body = done.body;
    // perf: the blend's changes read once; a touch the blend took one side of is read at its ends below
    let sides = if touches.is_empty() {
        Vec::new()
    } else {
        cx.metered(&mut left, |cx| {
            paid(cx, |budget, stop| {
                now(&touches, &done.changes, &body, budget, stop)
            })
        })?
    };
    let mut changes = before.then(done.changes, &body, |o| o);
    // what the touches' sides have left
    let mut stay: Vec<EdgeId> = Vec::new();
    // no touch has an edge of another's, so joining one leaves the others' edges as they are
    for (t, sides) in touches.iter().zip(sides) {
        let joined = cx.metered(&mut left, |cx| {
            scx_local::join_touching_edges(&body, &sides.concat(), cx)
                .map_err(|cause| fans(t.vertex, cause, cx))
        })?;
        let mut edges = sides.concat();
        for cut in joined.iter().flat_map(|j| &j.changes.edges.split) {
            edges.extend(&cut.pieces);
        }
        // read once the sides that still have an edge are one: they touch each other as before
        if sides.iter().any(Vec::is_empty) {
            let on = joined.as_ref().map_or(&body, |j| &j.body);
            let beside = cx.metered(&mut left, |cx| {
                paid(cx, |budget, stop| {
                    pay(budget, stop, edges.len())?;
                    grazes(on, &edges, budget, stop)
                })
            })?;
            if beside {
                return Err(InsertError::Fans {
                    vertex: t.vertex,
                    cause: scx_local::FanRefusal::Grazes.into(),
                });
            }
        }
        stay.extend(edges);
        if let Some(joined) = joined {
            said = after(said, &body, &joined);
            changes = changes.then(joined.changes, &joined.body, |o| o);
            body = joined.body;
        }
    }
    let zone = body.resolution().zone().mm();
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    for at in points {
        let there = |v: Vertex<'_>| v.point().distance(at) <= reach(v.accuracy());
        let near = cx.metered(&mut left, |cx| {
            paid(cx, |budget, stop| {
                standing(&body, there, |n| pay(budget, stop, n))
            })
        })?;
        let Some((&survivor, rest)) = near.split_first() else {
            continue;
        };
        for &other in rest {
            let joined = cx.metered(&mut left, |cx| {
                scx_local::join_vertex_fans(&body, survivor, other, cx)
                    .map_err(|cause| fans(other, cause, cx))
            })?;
            said = after(said, &body, &joined);
            changes = changes.then(joined.changes, &joined.body, |o| o);
            body = joined.body;
        }
    }
    if let Some(joined) = cx.metered(&mut left, |cx| across(&body, &stay, cx))? {
        said = after(said, &body, &joined);
        changes = changes.then(joined.changes, &joined.body, |o| o);
        body = joined.body;
    }
    // one raise of each entity, the joins' own among them
    let said = crate::insert::retold(said, &body, &Changes::default(), &body);
    let work = cx.scratch.charged().saturating_sub(began);
    let report = crate::insert::reported(&body, work).then(said);
    Ok(Blended::new(
        Done::new(body, changes, report),
        made,
        corners,
    ))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{PlainCx, WarningKind};
    use scx_brep::{Document, Entity, compound};
    use scx_curve::Line;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::*;

    const ZONE: f64 = 1e-5;

    /// How far from its start [`near_end`] reads `curve` over `[0, 1]`, in zones.
    fn read(curve: &Curve) -> Option<f64> {
        let end = curve.point(0.0);
        let budget = &mut Budget::unlimited();
        near_end(curve, [0.0, 1.0], end, ZONE, budget, &Stop::new())
            .unwrap()
            .map(|p| p.distance(end) / ZONE)
    }

    #[test]
    fn an_end_is_read_near_it_whatever_the_parameter() {
        let line = |unit: f64| Curve::Line(Line::new(Point3::ORIGIN, Vec3::X * unit).unwrap());
        // the same ten zones, whether a unit of the parameter is a micron or a kilometre
        for unit in [1e-3, 1.0, 1e3, 1e6] {
            let far = read(&line(unit)).unwrap();
            assert!((2.0..=10.0).contains(&far), "{unit}: {far}");
        }
        // a line eight zones long is read halfway, one of three is too short to read
        assert!((read(&line(8.0 * ZONE)).unwrap() - 4.0).abs() < 1e-9);
        assert_eq!(read(&line(3.0 * ZONE)), None);
        // a spline that starts a million times slower than it goes on
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1e-6, 2e-6, 10.0].map(|x| [x, 0.0, 0.0]).to_vec();
        let slow = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let far = read(&slow).unwrap();
        assert!((1.25..=10.0).contains(&far), "{far}");
    }

    /// Two blocks of 10 that share a line, and the asks: an edge that ends on it, and one away from it.
    fn blocks() -> (Brep, [Vec<BlendAsk>; 2]) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut block = |x: f64| {
            let at = Frame::new(Point3::new(x, x, 0.0), Vec3::Z, Vec3::X).unwrap();
            let made = scx_make::block(&at, [Length::from_mm(10.0); 3], &mut *cx);
            made.unwrap().body
        };
        let (a, b) = (block(0.0), block(10.0));
        let body = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let ask = |mid: Point3| {
            let e = body.edges().find(|e| {
                let at = [e.start().point(), e.end().point()];
                (at[0] + (at[1] - at[0]) * 0.5).distance(mid) < 1e-9
            });
            vec![BlendAsk {
                edges: vec![e.unwrap().id()],
                size: crate::Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }]
        };
        let asks = [
            ask(Point3::new(5.0, 10.0, 10.0)),
            ask(Point3::new(5.0, 0.0, 10.0)),
        ];
        (body, asks)
    }

    #[test]
    fn a_search_for_vertices_pays_for_empty_slots_before_it_reads_them() {
        let (dense, _) = blocks();
        for holes in [0, 8192, 65_536] {
            let mut draft = dense.edit();
            draft.skip(scx_brep::EntityKind::Vertex, holes).unwrap();
            let body = draft.finish(&Document::default()).unwrap().0;
            let slots = body.vertex_slots();
            assert_eq!(slots, dense.vertex_slots() + holes as usize);
            let all = standing(&body, |_| true, |_| Ok(())).unwrap();
            assert_eq!(all.len(), dense.vertices().len());

            // none found: every slot is paid for, a block at a time
            let mut asked: Vec<usize> = Vec::new();
            let none = standing(
                &body,
                |_| false,
                |n| {
                    asked.push(n);
                    Ok(())
                },
            );
            assert!(none.unwrap().is_empty());
            assert_eq!(asked.iter().sum::<usize>(), slots);
            assert!(asked.iter().all(|&n| n <= BLOCK), "{asked:?}");

            // a grant one short, and a stop at any block, most of them in the holes
            let mut budget = Budget::new(slots as u64 - 1);
            let stop = Stop::new();
            let got = standing(&body, |_| false, |n| pay(&mut budget, &stop, n));
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{holes}");
            for k in 0..asked.len() {
                let (stop, mut read) = (Stop::new(), 0);
                let got = standing(
                    &body,
                    |_| false,
                    |_| {
                        if read == k {
                            stop.set();
                        }
                        read += 1;
                        Ok(stop.check()?)
                    },
                );
                assert!(matches!(got, Err(InsertError::Stopped)), "{k}");
                assert_eq!(read, k + 1);
            }
        }
    }

    /// Two blocks of 10 at one corner are split there on the budget the other steps share: each grant short of the
    /// work noted ran out, by that name, and the work noted holds the split's own.
    #[test]
    fn a_split_at_a_corner_ends_where_its_grant_does() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut block = |x: f64| {
            let at = Frame::new(Point3::new(x, x, x), Vec3::Z, Vec3::X).unwrap();
            let made = scx_make::block(&at, [Length::from_mm(10.0); 3], &mut *cx);
            made.unwrap().body
        };
        let (a, b) = (block(0.0), block(10.0));
        let body = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let corner = Point3::new(10.0, 10.0, 10.0);
        let edge = body
            .edges()
            .find(|e| e.start().point() == corner || e.end().point() == corner);
        let asks = [BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: crate::Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        let run = |limit: u64| {
            let mut own = PlainCx::with_budget(limit);
            let mut cx = own.cx(&doc);
            let got = split(&body, &asks, &mut cx).map(|s| s.map(|s| s.body.vertices().len()));
            (got, cx.scratch.charged())
        };
        let (got, work) = run(u64::MAX);
        assert_eq!(got.unwrap(), Some(16));
        let at = body.vertices().find(|v| v.point() == corner).unwrap().id();
        let alone = scx_local::split_vertex_fans(&body, at, &mut PlainCx::new().cx(&doc));
        let alone = alone.unwrap().done.report.work;
        assert!(alone > 0 && work > alone, "{work} of which {alone}");
        assert_eq!(run(work).0.unwrap(), Some(16));
        for limit in 0..work {
            let got = run(limit).0;
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{limit} of {work}: {got:?}"
            );
        }
    }

    /// The search for touches is paid for whether it finds one or not, and a grant that ends within
    /// the reading of the asked edge's bend is no edge without one.
    #[test]
    fn the_search_for_a_touch_ends_where_its_grant_does() {
        let (body, asks) = blocks();
        for (asks, found) in asks.iter().zip([1, 0]) {
            let stop = Stop::new();
            let mut budget = Budget::unlimited();
            let got = touching(&body, asks, &mut budget, &stop).unwrap();
            assert_eq!(got.len(), found);
            let work = budget.used();
            assert!(work > 0);
            let got = touching(&body, asks, &mut Budget::new(work), &stop).unwrap();
            assert_eq!(got.len(), found);
            for grant in 0..work {
                let got = touching(&body, asks, &mut Budget::new(grant), &stop);
                assert!(
                    matches!(got, Err(InsertError::Exhausted(_))),
                    "{grant} of {work}: {got:?}"
                );
            }
            stop.set();
            let got = touching(&body, asks, &mut Budget::unlimited(), &stop);
            assert!(matches!(got, Err(InsertError::Stopped)));
        }
    }

    /// Two unit blocks 0.016 apart, a corner of the second moved half way to the first's and
    /// said to reach its edges: joined there after a blend, the corner kept reaches further than
    /// it did. That, and the work it took, is in the blend's report.
    #[test]
    fn what_a_join_raises_is_in_the_blends_report() {
        let doc = Document::default();
        let cube = |x: f64, y: f64| {
            let (z, x_axis) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let at = Frame::new(Point3::new(x, y, y), z, x_axis).unwrap();
            made::block(&at, [Length::from_mm(1.0); 3], &doc)
                .unwrap()
                .body
        };
        let body = compound(&[&cube(0.0, 0.0), &cube(1.016, 1.0)], &doc)
            .unwrap()
            .0;
        let corner = |x: f64| {
            let p = Point3::new(x, 1.0, 1.0);
            let mut near = body.vertices().filter(|v| v.point().distance(p) < 1e-9);
            near.next().unwrap().id()
        };
        let (kept, moved) = (corner(1.0), corner(1.016));
        let mut draft = body.edit();
        let v = draft.vertex_mut(moved).unwrap();
        v.point = Point3::new(1.008, 1.0, 1.0);
        v.accuracy = Recorded::measured(Length::from_mm(0.01)).map(Arc::new);
        let body = draft.finish(&doc).unwrap().0;

        let done = Done::new(body, Changes::default(), Report::empty(7));
        let blended = Blended::new(done, Vec::new(), Vec::new());
        let mut own = PlainCx::new();
        let at = [Point3::new(1.0, 1.0, 1.0)];
        let about = (Changes::default(), at.to_vec(), Vec::new());
        let out = join(about, blended, &mut own.cx(&doc)).unwrap();
        assert_eq!(out.done.body.vertices().count(), 15);
        let report = &out.done.report;
        let raised: Vec<Entity> = report.raised.iter().map(|r| r.entity).collect();
        assert_eq!(raised, [Entity::Vertex(kept)]);
        let said = |w: &&scx_brep::op::Warning| w.kind == WarningKind::AccuracyRaised;
        assert_eq!(report.warnings.iter().filter(said).count(), 1);
        assert!(own.charged() > 0);
        assert_eq!(report.work, 7 + own.charged());
    }
}
