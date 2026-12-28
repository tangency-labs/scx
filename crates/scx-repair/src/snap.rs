// Written for solidcorex. Apache-2.0.
//! Snapping curve ends onto their vertex (the pin's `heal::bad_gaps::try_snap_edge_ends`,
//! PR #25631, which the Repair Part runs in `repair_bad_gaps` after its edge raises): a
//! vertex whose reach is too wide for the body, because curve ends stand off it, gets those
//! ends moved onto its point and the reach they then need.
//!
//! **Items** ([`hold_gaps`](crate::hold_gaps), after its edges): each vertex the check's
//! vertex clearance ([`scx_check::vertex_clearance`], asked of a body with a vertex wider
//! than the zone) finds, or leaves undecided, reaching an entity it does not bound
//! ([`Finding::TubeNotClear`]) or within coincidence of another vertex by its own reach
//! at or past the ratio limit, or the gaps find wide past twice the ratio limit
//! ([`Finding::WideVertex`]), in id order; and each end vertex of an edge the edge pass
//! would refuse on the ratio limit whose miss is that end's gap ([`ends_off`]). These are the pin's vertices whose growth is
//! refused (`BallReachesOtherTopology`, `ExceedsRatioLimit`): scx records the grown reach
//! already, where the pin would grow it (an imported record's ends are held by raising the
//! vertex, `scx-import-sc`'s `Trust::Heal`), so the check finds what the pin's growth
//! refuses. The pin's other trigger, a curve end past its two tolerances (`SmBrep::Test
//! #61`), has no body here: finish refuses one.
//!
//! **The snap** (the pin's `try_snap_edge_ends`). Each curve end at the vertex further than
//! the zone from its point is moved onto it, where that is within `max_gap`
//! ([`HoldCause::EndTooFar`], the pin's `ExceedsMaxGap`): a line is rebuilt between its
//! ends, a NURBS curve, clamped there, has its end control point moved, weight kept (the
//! pin's `re_ended_ends`). Each use's pcurve on a plane is written again as the curve's
//! exact image there (the pin's `rebuild_edgeuse_trim` through `plane_map` and
//! `planar_trim`); on any other face the draft's writer writes it again ([`refit`]: its
//! exact form, else a certified fit, where the pin fits a trim). A curve of another kind is
//! [`HoldCause::EndKind`]. An edge the edge pass refused is not snapped, as in the pin.
//!
//! **Stale trims** (the pin's loop trim rebuild, pass 4c: `find_loop_offender_edgeuses`,
//! `try_rebuild_loop_trims`). Each face, of any kind, with a use at the vertex whose bound
//! is past the zone (a record's pcurve that strays from its edge, held by its bound and the
//! vertex's raised reach) has those uses written again by the draft's writer from their
//! edges' curves ([`refit`]), with or without a snapped end. A face whose pcurves cannot be
//! written again certified is [`HoldCause::EndPcurve`]; a vertex with no end off and no
//! such use, [`HoldCause::NoEndOff`]. The pin rebuilds a trim at any loop failing
//! `SmTrimmingTools` tests 0-2; scx's finish refuses such a loop, so an imported one is held
//! by raised reaches, and only a vertex taken here (one too wide for the body) is narrowed.
//!
//! **Certified.** For each snapped edge:
//!
//! - its curve's gap from each face (a line's lift on a plane is affine, so its two ends
//!   bound it; a NURBS curve's, and any curve's on another face, by [`curve_surface_gap`])
//!   is within `max_gap`. The edge's reach becomes it (lowered where the snap removed the
//!   miss it recorded). Where it is past the edge's reach, the edge's reach grows to it, recorded `Measured` and reported
//!   raised, under the ratio limit, and its tube proved clear, as an edge [`hold_gaps`]
//!   holds (the pin's `certify_curve_face_gaps` and `check_edge_tolerance_caps`);
//! - on a plane, the projection's lift lies on the plane, so the use's gap from the curve is
//!   that same face gap: the use's bound is it, `Measured`, or none within the zone; on
//!   another face, the writer's certified bound;
//! - it is proved longer than its reach ([`HoldCause::TooShort`], the pin's
//!   `ExceedsEdgeLength`).
//!
//! The vertex is then given what its ends need ([`vertex_need`], the one measure the
//! tightening reads), when that is below its reach, and the body with it must finish
//! ([`HoldCause::VertexFinish`]: finish proves every use's end against it), need under twice
//! the ratio limit ([`HoldCause::VertexLimit`]) and the vertex's ball be proved clear
//! ([`HoldCause::VertexNotClear`], the pin's `verify_edge_clearance`).
//!
//! **Not ported, by scx's design.** The pin's `Invariant 5` growth of each end vertex to the
//! edge's tolerance (scx adds the two reaches), its `GUARD_ULPS` (the check compares the
//! same certified bound), its snapshots and restore (each item is finished on a copy of the
//! draft; one refused is never kept), and its half-tolerance share at a refused vertex (the
//! check asks each end against the sum of its reaches).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::need::{reach, vertex_need};
use scx_brep::op::{Cx, Raise};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, Given, UseGeom, VertexId};
use scx_check::{Finding, Findings, Undecided};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Bracket, Surface, curve_surface_gap, vertex_curve_gap};

use crate::error::{HoldCause, RepairError};
use crate::heal::{distance, lift, moved, on_plane, trim};
use crate::hold::{WIDTH, within};

/// The vertices to snap: each the check finds not clear, or undecided, or wide, or within
/// coincidence of another vertex by its own reach (the pin's ball reaching other topology);
/// each with the vertices it was found within coincidence of, which the snap must clear.
pub(crate) fn items(
    found: &Findings,
    near: Option<&Findings>,
    body: &Brep,
) -> BTreeMap<VertexId, Vec<VertexId>> {
    let res = body.resolution();
    let limit = res.zone().mm() * MAX_ACCURACY_RATIO;
    // A vertex within coincidence of another by its own reach, that reach at or past the
    // ratio limit: below it the pin's growth refuses nothing and no snap is asked.
    let wide = |v: VertexId, d: f64| {
        body.vertex(v).is_some_and(|x| {
            let r = reach(x.accuracy(), res);
            r >= d && r >= limit
        })
    };
    let mut out: BTreeMap<VertexId, Vec<VertexId>> = BTreeMap::new();
    for f in found
        .list
        .iter()
        .chain(near.into_iter().flat_map(|n| &n.list))
    {
        match *f {
            Finding::TubeNotClear {
                entity: Entity::Vertex(v),
                ..
            }
            | Finding::WideVertex { vertex: v, .. } => {
                out.entry(v).or_default();
            }
            Finding::VerticesWithinCoincidence { a, b, distance, .. } => {
                for (v, w) in [(a, b), (b, a)] {
                    if wide(v, distance.lower()) {
                        let p = out.entry(v).or_default();
                        if !p.contains(&w) {
                            p.push(w);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    for u in found
        .undecided
        .iter()
        .chain(near.into_iter().flat_map(|n| &n.undecided))
    {
        match *u {
            Undecided::TubeNotClear {
                entity: Entity::Vertex(v),
                ..
            } => {
                out.entry(v).or_default();
            }
            Undecided::VerticesWithinCoincidence { a, b, .. } => {
                for (v, w) in [(a, b), (b, a)] {
                    if wide(v, 0.0) {
                        let p = out.entry(v).or_default();
                        if !p.contains(&w) {
                            p.push(w);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    out
}

/// An edge as the snap leaves it: its curve and interval, each use's pcurve and bound, and
/// its reach where it grows.
struct Snapped {
    edge: EdgeId,
    curve: Curve,
    interval: Extent1d,
    pcurves: Vec<(FaceId, Sense, Curve2, Option<Arc<Recorded>>)>,
    /// Its faces that are not planes: their pcurves are written again ([`refit`]).
    refit: Vec<FaceId>,
    grown: Option<f64>,
    /// What the snapped curve needs of its reach (mm), at least the zone.
    need: f64,
}

/// What a kept snap leaves: the draft with it, the body it finishes to, the raises and the
/// number of edges snapped.
pub(crate) struct Kept {
    pub(crate) draft: Draft,
    pub(crate) body: Brep,
    pub(crate) raised: Vec<Raise>,
    pub(crate) edges: Vec<EdgeId>,
    pub(crate) work: u64,
}

/// The vertices of edge `e` in `body` whose curve end stands off them past the zone and
/// within `max_gap`, when the largest such end gap may be as large as `miss` (mm, the
/// upper bound of a gap bracketed as [`hold_gaps`](crate::hold_gaps) brackets it): an edge
/// whose off-face miss is that of an end off its vertex, which the snap answers before
/// the edge is refused on the ratio limit (PF2476: the pin's edge pass refuses no such
/// edge, its imported tolerance already covering the miss). Empty otherwise.
pub(crate) fn ends_off(body: &Brep, e: EdgeId, miss: f64, max_gap: f64) -> Vec<VertexId> {
    let zone = body.resolution().zone().mm();
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut widest = 0.0_f64;
    for (v, at) in edge
        .ends()
        .into_iter()
        .zip([interval.min(), interval.max()])
    {
        let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
            continue;
        };
        let Ok(gap) = vertex_curve_gap(p, curve, at) else {
            continue;
        };
        if gap.upper() > zone && gap.upper() <= max_gap {
            widest = widest.max(gap.upper());
            if !out.contains(&v) {
                out.push(v);
            }
        }
    }
    // `miss` is a bracket's upper bound, bracketed to `WIDTH` of `max_gap`: its lower bound
    // within the end's gap.
    if miss - WIDTH * max_gap <= widest {
        out
    } else {
        Vec::new()
    }
}

/// The unit interval a rebuilt line and its pcurves run over (the heal's).
fn unit() -> Option<Extent1d> {
    Extent1d::new(0.0, 1.0)
}

/// Edge `e` of `body` with its ends at `v` moved onto `p` where `to` says, certified.
#[allow(clippy::too_many_arguments)]
fn snap_edge(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    to: [Option<Point3>; 2],
    max_gap: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Snapped, HoldCause> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let limit = zone * MAX_ACCURACY_RATIO;
    let kind = HoldCause::EndKind { vertex: v, edge: e };
    let edge = body.edge(e).ok_or(HoldCause::Collapsed { edge: e })?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(HoldCause::Collapsed { edge: e });
    };
    let aim = Aim::Decide {
        allowance: max_gap,
        width: WIDTH * max_gap,
    };
    // The uses on planes, whose pcurves are written here, and the other faces, whose
    // pcurves the draft's writer writes again once the curve is in ([`refit`]).
    let mut planes = Vec::new();
    let mut others: Vec<(FaceId, &Surface)> = Vec::new();
    for u in edge.uses() {
        match (u.face().surface(), u.geom()) {
            (Surface::Plane(pl), UseGeom::Pcurve { .. }) => {
                planes.push((u.face().id(), u.sense(), *pl));
            }
            (Surface::Plane(_), _) => return Err(kind),
            (surface, _) => {
                if !others.iter().any(|(f, _)| *f == u.face().id()) {
                    others.push((u.face().id(), surface));
                }
            }
        }
    }
    // The new curve, and each use's pcurve with its gap from the curve (the face's gap).
    let mut faces: Vec<(FaceId, Sense, Curve2, f64)> = Vec::new();
    let (new, over) = match curve {
        Curve::Line(_) => {
            let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let e0 = to[0].unwrap_or(a);
            let e1 = to[1].unwrap_or(b);
            let dir = e1 - e0;
            let line = Line::new(e0, dir).map_err(|_| kind.clone())?;
            for (f, s, pl) in &planes {
                let (pc, gap) = lift(pl, e0, dir).ok_or_else(|| kind.clone())?;
                let g = within(e, Ok(gap), max_gap)?;
                faces.push((*f, *s, Curve2::Line(pc), g));
            }
            (Curve::Line(line), unit().ok_or_else(|| kind.clone())?)
        }
        Curve::Nurbs(n) => {
            let trimmed = trim(n, *interval).ok_or_else(|| kind.clone())?;
            let m = Arc::new(moved(&trimmed, to).ok_or_else(|| kind.clone())?);
            let c = Curve::Nurbs(Arc::clone(&m));
            let domain = m.domain();
            for (f, s, pl) in &planes {
                let pc = on_plane(pl, &m).ok_or_else(|| kind.clone())?;
                let surface = Surface::Plane(*pl);
                let gap = curve_surface_gap(&c, &domain, &surface, aim, budget, stop);
                let g = within(e, gap, max_gap)?;
                faces.push((*f, *s, Curve2::Nurbs(Arc::new(pc)), g));
            }
            (c, domain)
        }
        _ => return Err(kind),
    };
    // The curve's certified gap from each other face (the pin's `certify_curve_face_gaps`).
    let mut gaps = Vec::with_capacity(others.len());
    for (_, surface) in &others {
        let gap = curve_surface_gap(&new, &over, surface, aim, budget, stop);
        gaps.push(within(e, gap, max_gap)?);
    }
    // The edge's reach becomes what the snapped curve needs (its gap from each face), as
    // the vertex's does below: a reach recorded for the miss the snap removed is lowered.
    let need = faces
        .iter()
        .map(|x| x.3)
        .chain(gaps.iter().copied())
        .fold(0.0, f64::max);
    let re = reach(edge.accuracy(), res);
    let grown = (need > re).then_some(need);
    let held = need.max(zone);
    if grown.is_some() && held >= limit {
        return Err(HoldCause::Limit {
            edge: e,
            need: Length::from_mm(held),
            limit: Length::from_mm(limit),
        });
    }
    // `SmEdge::Test #7`: the reach strictly under the edge's length, proved.
    let short = |length: Option<Bracket>| HoldCause::TooShort {
        edge: e,
        need: Length::from_mm(held),
        length,
    };
    let length = new
        .length_bracket(over, WIDTH * held)
        .map_err(|_| short(None))?;
    if held >= length.lower {
        return Err(short(Bracket::new(length.lower, length.upper)));
    }
    let pcurves = faces
        .into_iter()
        .map(|(f, s, pc, gap)| {
            let bound = (gap > zone)
                .then(|| Recorded::measured(Length::from_mm(gap)).map(Arc::new))
                .flatten();
            (f, s, pc, bound)
        })
        .collect();
    Ok(Snapped {
        edge: e,
        curve: new,
        interval: over,
        pcurves,
        refit: others.into_iter().map(|(f, _)| f).collect(),
        grown,
        need: held,
    })
}

/// `d` with `s` written: the raise it makes, if its reach grows; `Err` when the draft
/// cannot be written (a bug).
fn write(d: &mut Draft, body: &Brep, s: &Snapped) -> Result<Option<Raise>, ()> {
    let zone = body.resolution().zone();
    let g = d.edge_mut(s.edge).ok_or(())?;
    g.shape = EdgeShape::Curve {
        curve: s.curve.clone(),
        interval: s.interval,
    };
    let mut raise = None;
    let before = match g.accuracy.as_deref() {
        Some(r) if r.acc.length().mm() > zone.mm() => r.acc,
        _ => Accuracy::new(zone).ok_or(())?,
    };
    if s.grown.is_some() && s.need > before.length().mm() {
        let rec = Recorded::measured(Length::from_mm(s.need))
            .map(Arc::new)
            .ok_or(())?;
        raise = Some(Raise {
            entity: Entity::Edge(s.edge),
            before,
            after: rec.acc,
        });
        scx_brep::op::rewrite(&mut g.accuracy, Some(rec));
    } else if s.need < before.length().mm() {
        scx_brep::op::rewrite(
            &mut g.accuracy,
            if s.need > zone.mm() {
                Some(
                    Recorded::measured(Length::from_mm(s.need))
                        .map(Arc::new)
                        .ok_or(())?,
                )
            } else {
                None
            },
        );
    }
    for (f, sense, pc, bound) in &s.pcurves {
        let (edge, interval) = (s.edge, s.interval);
        d.edit_face(*f, |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                if u.edge == edge && u.sense == *sense {
                    u.geom = UseGeom::Pcurve {
                        curve: pc.clone(),
                        interval,
                    };
                    u.bound.clone_from(bound);
                }
            }
        })
        .ok_or(())?;
    }
    Ok(raise)
}

/// The faces of the uses at `vx` whose bound is past `zone`, on edges not in `keep`: each
/// a record's stale trim held by its bound (see [`refit`]).
fn stale_faces(vx: scx_brep::Vertex<'_>, zone: f64, keep: &BTreeSet<EdgeId>) -> BTreeSet<FaceId> {
    vx.edges()
        .filter(|e| !keep.contains(&e.id()))
        .flat_map(scx_brep::Edge::uses)
        .filter(|u| u.bound().is_some_and(|b| b.acc.length().mm() > zone))
        .map(|u| u.face().id())
        .collect()
}

/// Face `f` of `d` with the pcurves of the snapped edges in `rewrite` written again from
/// their new curves (the pin's `rebuild_edgeuse_trim`), and with them each use at vertex
/// `v` of an edge not in `keep` that carries a bound past the zone: a record's pcurve held
/// to the vertex's raised reach, which the snap lowers (the pin's loop trim rebuild, pass
/// 4c). `keep` holds the edges the edge pass refused (the pin's pass 4c skips them) and the
/// snapped edges, whose uses on a plane [`write`] has written. Each is written as
/// [`Draft::fitted_loops`] writes it: its exact form where one exists, else a certified
/// fit. Every other use keeps its pcurve and bound ([`Given`]).
///
/// # Errors
///
/// [`HoldCause::EndPcurve`]: the writer's refusal, or a fit not proved or past its edge's
/// reach and the zone (the writer's raise), which the snap does not take.
#[allow(clippy::too_many_arguments)]
fn refit(
    d: &mut Draft,
    body: &Brep,
    f: FaceId,
    v: VertexId,
    rewrite: &BTreeSet<EdgeId>,
    keep: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), HoldCause> {
    let zone = body.resolution().zone().mm();
    let refused = |cause| HoldCause::EndPcurve {
        vertex: v,
        face: f,
        cause,
    };
    let at_v =
        |e: EdgeId| !keep.contains(&e) && body.edge(e).is_some_and(|x| x.ends().contains(&v));
    let Some(view) = d.face(f) else {
        return Err(refused(None));
    };
    let surface = view.surface().clone();
    let mut loops = Vec::new();
    let mut given = Vec::new();
    for l in &view.record().loops {
        let mut uses = Vec::new();
        for u in &l.uses {
            uses.push((u.edge, u.sense));
            let stale = at_v(u.edge)
                && u.bound
                    .as_deref()
                    .is_some_and(|b| b.acc.length().mm() > zone);
            if rewrite.contains(&u.edge) || stale {
                continue;
            }
            if let UseGeom::Pcurve { curve, interval } = &u.geom {
                given.push(Given {
                    edge: u.edge,
                    sense: u.sense,
                    pcurve: curve.clone(),
                    interval: *interval,
                    bound: u.bound.clone(),
                });
            }
        }
        loops.push(uses);
    }
    let (records, fitted) = d
        .fitted_loops(
            &surface,
            &loops,
            &given,
            cx.doc,
            cx.settings.proofs,
            budget,
            cx.stop,
        )
        .map_err(|c| refused(Some(c)))?;
    if fitted.iter().any(|x| !x.proved || x.raise.is_some()) {
        return Err(refused(None));
    }
    d.edit_face(f, |rec| {
        for (l, w) in rec.loops.iter_mut().zip(records) {
            for (u, w) in l.uses.iter_mut().zip(w.uses) {
                u.geom = w.geom;
                u.bound = w.bound;
            }
        }
    })
    .ok_or_else(|| refused(None))
}

fn checked(e: scx_check::CheckError) -> RepairError {
    match e {
        scx_check::CheckError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        _ => RepairError::Cancelled,
    }
}

/// Vertex `v` of `body` with its curve ends snapped onto it (see the [module](self)), on a
/// copy of `d`; edges in `refused` are left as they are.
///
/// # Errors
///
/// [`RepairError`] when the budget runs out or `cx.stop` is set, or the draft cannot be
/// written (a bug).
pub(crate) fn snap(
    body: &Brep,
    d: &Draft,
    v: VertexId,
    partners: &[VertexId],
    refused: &BTreeSet<EdgeId>,
    max_gap: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Kept, HoldCause>, RepairError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let wide = 2.0 * MAX_ACCURACY_RATIO * zone;
    let draft_bug = || RepairError::Defect(crate::error::RepairDefect::Draft);
    let vx = body.vertex(v).ok_or_else(draft_bug)?;
    let p = vx.point();
    let mut snapped = Vec::new();
    let mut seen = BTreeSet::new();
    for edge in vx.edges() {
        let e = edge.id();
        if refused.contains(&e) || !seen.insert(e) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let mut to = [None; 2];
        for ((slot, end), at) in to
            .iter_mut()
            .zip(edge.ends())
            .zip([interval.min(), interval.max()])
        {
            if end != v {
                continue;
            }
            let Ok(gap) = vertex_curve_gap(p, curve, at) else {
                return Ok(Err(HoldCause::EndKind { vertex: v, edge: e }));
            };
            if gap.upper() <= zone {
                continue;
            }
            if gap.upper() > max_gap {
                return Ok(Err(HoldCause::EndTooFar {
                    vertex: v,
                    edge: e,
                    gap,
                    max_gap: Length::from_mm(max_gap),
                }));
            }
            *slot = Some(p);
        }
        if to.iter().all(Option::is_none) {
            continue;
        }
        match snap_edge(body, v, e, to, max_gap, budget, cx.stop) {
            Ok(s) => snapped.push(s),
            Err(cause) => return Ok(Err(cause)),
        }
    }
    // The faces with a use at the vertex held by a bound past the zone: a record's stale
    // trim, which the vertex's raised reach holds (the pin's loop trim rebuild, pass 4c,
    // which runs whether or not an end was snapped). Each is written again ([`refit`]).
    let moved: BTreeSet<EdgeId> = snapped.iter().map(|s| s.edge).collect();
    let keep: BTreeSet<EdgeId> = moved.union(refused).copied().collect();
    let stale = stale_faces(vx, zone, &keep);
    if snapped.is_empty() && stale.is_empty() {
        return Ok(Err(HoldCause::NoEndOff { vertex: v }));
    }
    let mut trial = d.clone();
    let mut raised = Vec::new();
    for s in &snapped {
        raised.extend(write(&mut trial, body, s).map_err(|()| draft_bug())?);
    }
    let mut refits: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    for s in &snapped {
        for &f in &s.refit {
            refits.entry(f).or_default().insert(s.edge);
        }
    }
    for f in stale {
        refits.entry(f).or_default();
    }
    for (f, rewrite) in &refits {
        if let Err(cause) = refit(&mut trial, body, *f, v, rewrite, &keep, budget, cx) {
            return Ok(Err(cause));
        }
    }
    let finish = |t: &Draft, cx: &Cx<'_>| t.clone().finish(cx.doc).map_err(|u| u.cause);
    let mut out = match finish(&trial, cx) {
        Ok((b, _)) => b,
        Err(cause) => {
            return Ok(Err(HoldCause::VertexFinish {
                vertex: v,
                cause: Box::new(cause),
            }));
        }
    };
    // The reach its ends now need, where that is below what it records.
    let before = reach(vx.accuracy(), res);
    let need = vertex_need(&out, v).unwrap_or(before);
    if need >= wide {
        return Ok(Err(HoldCause::VertexLimit {
            vertex: v,
            need: Length::from_mm(need),
            limit: Length::from_mm(wide),
        }));
    }
    if need < before {
        trial.vertex_mut(v).ok_or_else(draft_bug)?.accuracy = if need > zone {
            Recorded::measured(Length::from_mm(need)).map(Arc::new)
        } else {
            None
        };
        out = match finish(&trial, cx) {
            Ok((b, _)) => b,
            Err(cause) => {
                return Ok(Err(HoldCause::VertexFinish {
                    vertex: v,
                    cause: Box::new(cause),
                }));
            }
        };
    }
    let mut work = 0_u64;
    let ball = scx_check::tube_clearance(&out, Entity::Vertex(v), cx).map_err(checked)?;
    work = work.saturating_add(ball.spent.work);
    if !ball.is_clean() {
        return Ok(Err(HoldCause::VertexNotClear {
            vertex: v,
            finding: ball.list.into_iter().next().map(Box::new),
        }));
    }
    // Each vertex it was within coincidence of: now apart past the larger reach (the
    // check's rule, 04's merged points).
    let at = out.vertex(v).ok_or_else(draft_bug)?;
    for &w in partners {
        let other = out.vertex(w).ok_or_else(draft_bug)?;
        let allowed = reach(at.accuracy(), res).max(reach(other.accuracy(), res));
        let apart = distance(at.point(), other.point()).is_some_and(|d| d.lower() > allowed);
        if !apart {
            return Ok(Err(HoldCause::VertexNotClear {
                vertex: v,
                finding: None,
            }));
        }
    }
    for s in snapped.iter().filter(|s| s.grown.is_some()) {
        let tube = scx_check::tube_clearance(&out, Entity::Edge(s.edge), cx).map_err(checked)?;
        work = work.saturating_add(tube.spent.work);
        if !tube.is_clean() {
            return Ok(Err(HoldCause::NotClear {
                edge: s.edge,
                finding: tube.list.into_iter().next().map(Box::new),
            }));
        }
    }
    Ok(Ok(Kept {
        draft: trial,
        body: out,
        raised,
        edges: snapped.iter().map(|s| s.edge).collect(),
        work,
    }))
}
