// Written for solidcorex. Apache-2.0.
//! Tightening wide accuracies (the pin's `heal::bad_gaps::tighten_wide_tolerances`, PR
//! #25309, which its heal runs last): an imported edge can record an accuracy at or past
//! the ratio limit (09 §6, [`MAX_ACCURACY_RATIO`] zones) although its curve and uses fit a
//! much thinner tube. The full check finds such an edge ([`scx_check::Finding::WideEdge`]),
//! and its end vertices with it. Each is given the accuracy its stored geometry measurably
//! needs, where that is under the limit. Every curve, pcurve, surface and point stays as it
//! is; only accuracies go down.
//!
//! **Edges** in id order, each at or past the limit, with a curve: what its stored geometry
//! needs ([`scx_brep::need::edge_need`], the one measure the blend's band test reads too,
//! row `PF2298`), each gap bracketed to [`WIDTH`] times the limit, as the pin's
//! `certified_edge_face_gap(limit / 100)`:
//!
//! - each face it bounds: the smaller certified upper bound of the curve's gap from the
//!   face's whole surface and the gap of a use's lift from the curve (the lift lies in the
//!   face). These are the check's two answers to "the edge lies on the face" (scx-check
//!   `gaps`);
//! - each end: the curve's end against its vertex is held by the two reaches added (09 §3),
//!   so the edge needs what the vertex's reach leaves of that gap;
//! - at least the zone.
//!
//! The largest of these, recorded `Measured`, is kept when it is under the limit and under
//! the edge's reach, and the body with it finishes. A gap that does not settle (a budget
//! stop, a face neither of whose answers bounds it) leaves the edge as it is, as the pin's
//! `continue` does. The
//! pin's own terms that scx does not have: its trim gap (the use's lift from the curve is
//! held by the use's own bound, which is not changed), its face tolerances (scx faces
//! record none) and its `Invariant 5` (vertex at least each edge: scx adds the reaches).
//!
//! **Clearance**: a thinner tube can leave the neighbourhood of a
//! wide vertex elsewhere (scx-check `tube`: an edge near an anchor's reach is excused), so
//! each vertex still wide and proved clear on the input is asked again on the body with
//! the edge ([`scx_check::tube_clearance`]); an edge that would leave one unclear is left
//! as it is. The pin does not ask this.
//!
//! **Vertices** at an end of a tightened edge, at or past the limit
//! ([`scx_brep::need::vertex_need`]): each curve end at the vertex against its point, less
//! that edge's reach (with the tightened ones), and at least the zone. Kept when under the limit and under the vertex's reach, and the body with it
//! finishes (which proves every use's end against it). A vertex at a collapsed edge, or
//! with a use that collapses to a point, is left as it is: those uses are held by the
//! vertex's reach too. A vertex at an end of a tightened edge whose record is still past the
//! zone, where the curve ends off it past the zone and the vertex's accuracy, is raised to
//! hold that end by itself, asked or not (`PF3406`: an edge's own record never reaches
//! across its end's gap); this is the one accuracy that may go up.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::need::{edge_need, vertex_need};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeShape, Entity, FaceId, UseGeom, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::certified::gamma;
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_surface::{Aim, pcurve_edge_gap, vertex_curve_gap};

use crate::error::{HealCause, RepairCause, RepairError};
use crate::heal::reach;
use scx_num::units::Length;

/// The width each gap is bracketed to: this times the limit (the pin's `limit / 100`).
const WIDTH: f64 = 1e-2;

/// What the tightening did: the body and its changes.
pub(crate) struct Tightened {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
}

/// Whether every vertex of `clear` is still proved clear on `body`.
fn still_clear(body: &Brep, clear: &[VertexId], cx: &mut Cx<'_>) -> Result<bool, RepairError> {
    for &v in clear {
        let found = scx_check::tube_clearance(body, Entity::Vertex(v), cx).map_err(checked)?;
        if !found.is_clean() {
            return Ok(false);
        }
    }
    Ok(true)
}

fn checked(e: scx_check::CheckError) -> RepairError {
    match e {
        scx_check::CheckError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        _ => RepairError::Cancelled,
    }
}

fn finished(d: &Draft, cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    d.clone().finish(cx.doc).ok()
}

/// The finished body of the last edit kept, with its changes, and the items kept.
type Kept<T> = (Option<(Brep, Changes)>, Vec<T>);

/// The edits of `planned` kept on `d`: all at once when the body with them all finishes and
/// `accept`s, else (for [`Over::Limit`], the heal's own route) each on its own in order (an
/// item read only from the input, so one pass is the fixpoint); the finished body of the
/// last kept, and the items kept. [`Over::Stated`] keeps all or none, as the pin's
/// `tightened_to_finer` takes the whole tightened operand or leaves it as it came.
fn keep<T: Copy>(
    d: &mut Draft,
    planned: &[T],
    write: impl Fn(&mut Draft, T) -> Option<()>,
    mut accept: impl FnMut(&Brep, &mut Cx<'_>) -> Result<bool, RepairError>,
    over: Over,
    cx: &mut Cx<'_>,
) -> Result<Kept<T>, RepairError> {
    let mut trial = d.clone();
    let all = planned.iter().all(|&t| write(&mut trial, t).is_some());
    if all
        && let Some(done) = finished(&trial, cx)
        && accept(&done.0, cx)?
    {
        *d = trial;
        return Ok((Some(done), planned.to_vec()));
    }
    if matches!(over, Over::Stated(_)) {
        return Ok((None, Vec::new()));
    }
    let (mut last, mut kept) = (None, Vec::new());
    for &t in planned {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let mut trial = d.clone();
        if write(&mut trial, t).is_none() {
            continue;
        }
        let Some(done) = finished(&trial, cx) else {
            continue;
        };
        if !accept(&done.0, cx)? {
            continue;
        }
        *d = trial;
        last = Some(done);
        kept.push(t);
    }
    Ok((last, kept))
}

/// `body` with its wide edges and their wide end vertices tightened (see the
/// [module](self)); `None` when nothing is.
///
/// # Errors
///
/// [`RepairError::Exhausted`] or [`RepairError::Cancelled`] from the clearance search.
pub(crate) fn tighten_wide(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Tightened>, RepairError> {
    tightened(body, Over::Limit, budget, cx)
}

/// Which accuracies [`tightened`] takes down.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Over {
    /// Those at or past the ratio limit, to under it (the heal's last step).
    Limit,
    /// Those taken from a file and not measured ([`Basis::Stated`]) past the floor (at
    /// least the zone), to what the stored geometry needs and at least the floor
    /// ([`narrowed`], row `PF2284`).
    Stated(f64),
}

impl Over {
    /// Whether an entity whose recorded accuracy is `r` (reach `reach`) is asked.
    fn asks(self, r: Option<&Recorded>, reach: f64, zone: f64, limit: f64) -> bool {
        match self {
            Self::Limit => reach >= limit,
            Self::Stated(floor) => {
                reach > floor.max(zone) && r.is_some_and(|r| matches!(r.basis, Basis::Stated))
            }
        }
    }

    /// Whether `need` is kept in place of reach `reach`.
    fn keeps(self, need: f64, reach: f64, limit: f64) -> bool {
        need < reach
            && match self {
                Self::Limit => need < limit,
                Self::Stated(_) => true,
            }
    }

    /// The record for an accuracy of `need`: [`Basis::Measured`] for the heal; for a stated
    /// one, none where it is within the zone (the entity is then within the resolution).
    fn recorded(self, need: f64, zone: f64) -> Option<Arc<Recorded>> {
        match self {
            Self::Stated(_) if need <= zone => None,
            _ => Recorded::measured(Length::from_mm(need)).map(Arc::new),
        }
    }

    /// The least accuracy written: the zone, or a stated one's floor.
    fn floor(self, zone: f64) -> f64 {
        match self {
            Self::Limit => zone,
            Self::Stated(floor) => floor.max(zone),
        }
    }

    /// The width each gap is bracketed to: [`WIDTH`] times the limit for the heal; the zone
    /// for a stated accuracy, as the blend's band reads one (`scx-blend` `band_accuracy`).
    fn width(self, zone: f64, limit: f64) -> f64 {
        match self {
            Self::Limit => WIDTH * limit,
            Self::Stated(_) => zone,
        }
    }
}

/// `body` with the accuracies `over` names tightened (see the [module](self)); `None` when
/// nothing is.
fn tightened(
    body: &Brep,
    over: Over,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Tightened>, RepairError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let limit = zone * MAX_ACCURACY_RATIO;
    let wide_edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| over.asks(e.accuracy(), reach(e.accuracy(), res), zone, limit))
        .map(scx_brep::Edge::id)
        .collect();
    let mut planned = Vec::new();
    for e in wide_edges {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let Some(need) = body
            .edge(e)
            .and_then(|edge| {
                edge_need(edge, res, over.width(zone, limit), budget, cx.stop)
                    .ok()
                    .flatten()
            })
            .map(|n| n.max(over.floor(zone)))
        else {
            continue;
        };
        let re = reach(body.edge(e).and_then(scx_brep::Edge::accuracy), res);
        if over.keeps(need, re, limit) {
            planned.push((e, need));
        }
    }
    let mut d = body.edit();
    let mut last = None;
    if !planned.is_empty() {
        // perf: one clearance search per wide vertex here and per body tried below (one,
        // unless the edits together are refused); only a body with a wide edge pays it.
        let mut clear = Vec::new();
        for v in body.vertices() {
            if reach(v.accuracy(), res) >= limit
                && scx_check::tube_clearance(body, Entity::Vertex(v.id()), cx)
                    .map_err(checked)?
                    .is_clean()
            {
                clear.push(v.id());
            }
        }
        let write_edge = |d: &mut Draft, (e, need): (EdgeId, f64)| {
            scx_brep::op::rewrite(&mut d.edge_mut(e)?.accuracy, over.recorded(need, zone));
            Some(())
        };
        let (edges_done, kept) = keep(
            &mut d,
            &planned,
            write_edge,
            |b, cx| still_clear(b, &clear, cx),
            over,
            cx,
        )?;
        if let Some(done) = edges_done {
            let ends: BTreeSet<VertexId> = kept
                .iter()
                .filter_map(|&(e, _)| body.edge(e).map(scx_brep::Edge::ends))
                .flatten()
                .collect();
            let mut vertices = Vec::new();
            for v in ends {
                let Some(vx) = done.0.vertex(v) else {
                    continue;
                };
                let rv = reach(vx.accuracy(), res);
                let narrowed = if over.asks(vx.accuracy(), rv, zone, limit) {
                    vertex_need(&done.0, v)
                        .map(|n| n.max(over.floor(zone)))
                        .filter(|&n| over.keeps(n, rv, limit))
                } else {
                    None
                };
                let now =
                    narrowed.unwrap_or_else(|| vx.accuracy().map_or(0.0, |r| r.acc.length().mm()));
                let need = match held_ends(&done.0, v, zone, now) {
                    Some(held) => Some(held.max(narrowed.unwrap_or(0.0))),
                    None => narrowed,
                };
                if let Some(need) = need {
                    vertices.push((v, need));
                }
            }
            let write_vertex = |d: &mut Draft, (v, need): (VertexId, f64)| {
                scx_brep::op::rewrite(&mut d.vertex_mut(v)?.accuracy, over.recorded(need, zone));
                Some(())
            };
            last = Some(done);
            if !vertices.is_empty()
                && let (Some(done), _) =
                    keep(&mut d, &vertices, write_vertex, |_, _| Ok(true), over, cx)?
            {
                last = Some(done);
            }
        }
    }
    if let Over::Stated(floor) = over {
        let now = last.as_ref().map_or(body, |l| &l.0);
        let uses = use_needs(now, zone, floor.max(zone), budget, cx.stop)?;
        let write_use = |d: &mut Draft, (f, l, k, need): (FaceId, usize, usize, f64)| {
            d.edit_face(f, |r| {
                scx_brep::op::rewrite(
                    &mut r.loops.get_mut(l)?.uses.get_mut(k)?.bound,
                    over.recorded(need, zone),
                );
                Some(())
            })?
        };
        if !uses.is_empty()
            && let (Some(done), _) = keep(&mut d, &uses, write_use, |_, _| Ok(true), over, cx)?
        {
            last = Some(done);
        }
    }
    Ok(last.map(|(body, changes)| Tightened { body, changes }))
}

/// What vertex `v` of `body` needs to hold the ends of its edges by itself, where its
/// accuracy `now` would leave an end to an edge's own record (`PF3406`, the 12-13 review):
/// an edge whose record is its construction's ([`Basis::Stated`] is an importer's tube) and
/// past the zone, whose curve ends off `v` past the zone and `now` (with the rounding of the
/// two points), is held by the vertex, never by its own record (scx-check's
/// `Finding::LooseEdge` reads exactly that). The tightened edge's record is such a
/// construction ([`Basis::Measured`]): narrowed to the floor, it may read wider than the
/// zone while its end stands off the vertex by more than the vertex's stated accuracy, so
/// the vertex is raised to the end's certified gap, even where that is under the floor.
/// `None` where no end needs it.
fn held_ends(body: &Brep, v: VertexId, zone: f64, now: f64) -> Option<f64> {
    let vx = body.vertex(v)?;
    let p = vx.point();
    let rounding = gamma(64) * p.x.abs().max(p.y.abs()).max(p.z.abs());
    let mut need: Option<f64> = None;
    for e in vx.edges() {
        let made = e
            .accuracy()
            .is_some_and(|r| !matches!(r.basis, Basis::Stated) && r.acc.length().mm() > zone);
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !made {
            continue;
        }
        let [s, t] = e.ends();
        for (end, at) in [(s, interval.min()), (t, interval.max())] {
            if end != v {
                continue;
            }
            let Ok(gap) = vertex_curve_gap(p, curve, at) else {
                continue;
            };
            let gap = gap.upper() + rounding;
            if gap > zone + now + rounding {
                need = Some(need.map_or(gap, |n: f64| n.max(gap)));
            }
        }
    }
    need
}

/// Each use of `body` whose bound was taken from a file ([`Basis::Stated`]) past `floor`,
/// as (face, loop, place in the loop, need): the certified gap of its pcurve's lift from
/// the edge's curve ([`pcurve_edge_gap`], to the zone), at least `floor`, where that is
/// under the bound. A use
/// whose gap does not settle keeps its bound, as an edge does.
///
/// # Errors
///
/// [`RepairError::Cancelled`] when `stop` is set.
fn use_needs(
    body: &Brep,
    zone: f64,
    floor: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, usize, usize, f64)>, RepairError> {
    let mut out = Vec::new();
    for f in body.faces() {
        let surface = f.surface();
        for (l, lp) in f.record().loops.iter().enumerate() {
            for (k, u) in lp.uses.iter().enumerate() {
                let Some(bound) = u.bound.as_deref() else {
                    continue;
                };
                let was = bound.acc.length().mm();
                if !Over::Stated(floor).asks(Some(bound), was.max(zone), zone, f64::INFINITY) {
                    continue;
                }
                stop.check().map_err(|_| RepairError::Cancelled)?;
                let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
                    continue;
                };
                let Some(EdgeShape::Curve { curve, interval }) =
                    body.edge(u.edge).map(scx_brep::Edge::shape)
                else {
                    continue;
                };
                let Ok(gap) =
                    pcurve_edge_gap(surface, pc, curve, interval, Aim::Width(zone), budget, stop)
                else {
                    continue;
                };
                let need = gap.upper().max(floor);
                if need < was {
                    out.push((f.id(), l, k, need));
                }
            }
        }
    }
    Ok(out)
}

/// The share of the other operand's shortest edge an operand's accuracy may reach before a
/// Boolean merges that edge's ends: the pin's `operand_tolerances::FEATURE_MARGIN` (0.25,
/// also `solidcore-step`'s), of an intersection tolerance, which is twice an accuracy
/// (the pin's `zone_tolerance`, half of it).
const FEATURE_SHARE: f64 = 0.25 * 0.5;

/// The accuracy `other` needs an operand joined to it to resolve its features at (the pin's
/// `need` in `tightened_to_finer`): [`FEATURE_SHARE`] of its shortest edge (the distance of
/// the two vertices of an edge that has two), at least the widest accuracy `other` records
/// and at least the zone.
fn feature_need(other: &Brep, zone: f64) -> f64 {
    let res = other.resolution();
    let mut need = zone;
    let mut shortest = f64::INFINITY;
    for e in other.edges() {
        need = need.max(reach(e.accuracy(), res));
        let [s, t] = e.ends();
        if s == t {
            continue;
        }
        if let (Some(p), Some(q)) = (other.vertex(s), other.vertex(t)) {
            let d = p.point().distance(q.point());
            if d > 0.0 && d < shortest {
                shortest = d;
            }
        }
    }
    for v in other.vertices() {
        need = need.max(reach(v.accuracy(), res));
    }
    for f in other.faces() {
        for u in f.record().loops.iter().flat_map(|l| &l.uses) {
            need = need.max(reach(u.bound.as_deref(), res));
        }
    }
    if shortest.is_finite() {
        need = need.max(FEATURE_SHARE * shortest);
    }
    need
}

/// `body`, an operand of a Boolean with `other`, with each vertex, edge and use bound whose
/// accuracy was taken from a file and not measured ([`Basis::Stated`], an imported record's
/// stored tolerance) past what `other` needs ([`feature_need`]: a share of its shortest edge,
/// at least its own widest accuracy) narrowed to what its stored geometry needs, at least
/// that (row `PF2284`, the pin's `boolean::operand_tolerances::tightened_to_finer`).
///
/// A file states one round tolerance for everything (0.01 mm); kept as the accuracy, it
/// makes a face reach past a finer body's short edges, and the Boolean merges them
/// (`chain_cut_twice`). The pin tightens the coarser operand of each Boolean to that need
/// and grows each entity back to its own gaps after a trial check; scx measures the gaps
/// (the heal's own measure, [`module`](self): the certified gaps of each edge's curve from
/// its faces and of its ends from its vertices, each end vertex's curve ends, each use's
/// pcurve from its edge) and writes the larger of gap and need directly, all edits or none
/// (the body with them must finish). An entity whose gap does not settle keeps its stated
/// accuracy. Every curve, pcurve, surface and point stays as it is; only accuracies go
/// down, recorded [`Basis::Measured`] as the heal's are, or dropped where within the zone,
/// except a vertex holding a narrowed edge's end that the edge's narrowed record past the
/// zone would otherwise bridge, which is raised to that end's gap (`PF3406`).
/// An operand with nothing stated past the need (one no finer than `other`, or already
/// narrowed) is returned as it is, for one pass over its entities. The caller runs it on
/// each operand against the other before the Boolean, as it runs
/// [`squeezed_into`](crate::squeezed_into).
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`](crate::RepairCause::OtherDocument) when either body was
///   finished under another resolution;
/// - [`RepairError::Exhausted`] or [`RepairError::Cancelled`] from `cx`.
pub fn narrowed(
    body: &Brep,
    other: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Done<HealCause>, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res || other.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mut budget = cx.budget();
    let floor = feature_need(other, res.zone().mm());
    // perf: one certified gap search per face and end of each edge and per use with a
    // stated accuracy past the floor, and one finish of the body per kind narrowed (row
    // PF2284); a pass over the entities otherwise.
    let (body, changes) = match tightened(body, Over::Stated(floor), &mut budget, cx)? {
        Some(t) => (t.body, t.changes),
        None => (body.clone(), Changes::default()),
    };
    let work = budget.used();
    Ok(Done::new(
        body,
        changes,
        Report::new(Vec::new(), Vec::new(), Vec::new(), work),
    ))
}
