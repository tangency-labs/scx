// Written for solidcorex. Apache-2.0.
//! Holding measured gaps (the pin's `heal::bad_gaps`, PRs #24171 and #24787, which the
//! Repair Part runs as `repair_bad_gaps`): an edge whose curve strays from a face, or whose
//! pcurve strays from it, past what the body records is given the accuracy that covers the
//! certified gap, where that gap is within the caller's `max_gap`.
//!
//! **Items:** each edge the check's gaps ([`scx_check::gaps`], [`Scope::Full`]) find, or
//! leave undecided, off a face ([`Finding::EdgeOffFace`]) or with a use off it
//! ([`Finding::PcurveOffEdge`]), in edge id order: the pin's `Test #4`.
//!
//! **The raise** (the pin's `try_heal_edge`). Each gap is bracketed again, to within
//! [`WIDTH`] times `max_gap` or until it is decided against `max_gap`
//! ([`scx_surface::curve_surface_gap`] for a face, [`scx_surface::pcurve_edge_gap`] for a
//! use). The edge's accuracy becomes the largest face gap's upper bound and each use's bound
//! its own, recorded `Measured`, each in `report.raised`: an accuracy the body measurably
//! has, as [`sew`](crate::sew) records a sewn edge's. An item is done only when:
//!
//! - every gap is certified within `max_gap` ([`HoldCause::TooFar`],
//!   [`HoldCause::Undecided`]): the pin's `ExceedsMaxGap` and `NotCertifiedWithinMaxGap`;
//! - the edge's new reach is below the ratio limit ([`HoldCause::Limit`]): the pin's
//!   `ExceedsRatioLimit` (`LARGE_SMALL_SIZE_RATIO`); the pin's `MAX_ZONE_TOL` is this
//!   limit. `max_gap` may be past it, as the pin's may: the snap below grows nothing;
//! - the edge is proved longer than its new reach ([`HoldCause::TooShort`], the pin's
//!   `ExceedsEdgeLength`, `SmEdge::Test #7`): the curve's certified length bracket;
//! - the raised edge's tube reaches no entity it does not bound ([`HoldCause::NotClear`],
//!   the pin's `TubeReachesOtherTopology`), by [`scx_check::tube_clearance`] on the body with
//!   the raise, at any width as the pin probes it;
//! - the body with the raise finishes ([`HoldCause::Finish`]).
//!
//! **Snapped ends** (the pin's #25631, `try_snap_edge_ends`): after the edges, each vertex
//! the check finds not clear, wide, or within coincidence of another by its own reach has its
//! curve ends moved back onto it, within `max_gap`, so its raised reach can come back down
//! (`snap.rs`); each such vertex is one more item.
//!
//! **Not ported, by scx's design.**
//!
//! - The pin grows each end vertex to the edge's new tolerance (`Invariant 5`). scx adds the
//!   two reaches where an end meets its vertex (09 §3), so a vertex needs no raise for its
//!   edge's, as in [`centre_wide_vertices`](crate::centre_wide_vertices).
//! - The pin's vertex raises (`try_recenter_vertex`, `try_heal_vertex`: `Test #0` to `#3`,
//!   a curve or use end off its vertex) have no defect to act on here: finish refuses a body
//!   whose curve or use ends stand off their vertices past their reaches
//!   (`GeometryCause::EdgeEndOffVertex`, `UseEndOffVertex`), and an imported record's are
//!   raised to the measured gap when it is opened (`scx-import-sc`, `Trust::Heal`).
//! - The pin's `GUARD_ULPS` above each bound: the check compares the same certified upper
//!   bound with the recorded reach, so no rounding slack is owed; and its line evaluation
//!   slack: scx's curves are enclosed as they are evaluated.
//!
//! **Put back:** each raise is finished on a copy of the draft; one refused is never kept,
//! and the input is never written, so the pin's restore on failure is by construction.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Raise, Report, Skipped};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape, Entity, Fin, UseGeom};
use scx_check::{Finding, Scope, Undecided};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::units::{Accuracy, Length};
use scx_surface::{Aim, Bracket, GapError, curve_surface_gap, pcurve_edge_gap};

use crate::error::{HoldCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

/// The width each gap is bracketed to: this times `max_gap` (as [`sew`](crate::sew)'s
/// too-far pairs are searched).
pub(crate) const WIDTH: f64 = 1e-3;

/// What an item holds: the edge's new reach where it grows, and each use's.
struct Plan {
    edge: Option<f64>,
    uses: Vec<(Fin, f64)>,
}

/// The gaps an item asks about: the faces the edge is off and the fins whose uses are.
#[derive(Default)]
struct Off {
    faces: Vec<scx_brep::FaceId>,
    fins: Vec<Fin>,
}

/// A `Measured` record of `mm`: an accuracy the body measurably has.
pub(crate) fn measured(mm: f64) -> Option<Arc<Recorded>> {
    Accuracy::new(Length::from_mm(mm)).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        })
    })
}

/// The items: each edge off a face or with a use off it, found or undecided.
fn items(found: &scx_check::Findings) -> BTreeMap<EdgeId, Off> {
    let mut out: BTreeMap<EdgeId, Off> = BTreeMap::new();
    let mut face = |e: EdgeId, f| {
        let off = out.entry(e).or_default();
        if !off.faces.contains(&f) {
            off.faces.push(f);
        }
    };
    for f in &found.list {
        if let Finding::EdgeOffFace { edge, face: g, .. } = *f {
            face(edge, g);
        }
    }
    for u in &found.undecided {
        if let Undecided::EdgeOffFace { edge, face: g, .. } = *u {
            face(edge, g);
        }
    }
    let fins = found
        .list
        .iter()
        .filter_map(|f| match *f {
            Finding::PcurveOffEdge { edge, fin, .. } => Some((edge, fin)),
            _ => None,
        })
        .chain(found.undecided.iter().filter_map(|u| match *u {
            Undecided::PcurveOffEdge { edge, fin, .. } => Some((edge, fin)),
            _ => None,
        }));
    for (e, fin) in fins {
        let off = out.entry(e).or_default();
        if !off.fins.contains(&fin) {
            off.fins.push(fin);
        }
    }
    out
}

/// A gap bracketed for the raise: within `max_gap`, its upper bound.
pub(crate) fn within(
    edge: EdgeId,
    gap: Result<Bracket, GapError>,
    max_gap: f64,
) -> Result<f64, HoldCause> {
    let max = Length::from_mm(max_gap);
    match gap {
        Ok(b) => match b.exceeds(max_gap) {
            Some(false) => Ok(b.upper()),
            Some(true) => Err(HoldCause::TooFar {
                edge,
                gap: b,
                max_gap: max,
            }),
            None => Err(HoldCause::Undecided {
                edge,
                gap: Some(b),
                max_gap: max,
            }),
        },
        Err(GapError::Undecided { reached, .. }) => Err(HoldCause::Undecided {
            edge,
            gap: Some(reached),
            max_gap: max,
        }),
        Err(cause) => Err(HoldCause::Unmeasured {
            edge,
            cause: Box::new(cause),
        }),
    }
}

/// The raise of `e` (the pin's `try_heal_edge`, up to its clearance probe).
fn plan(
    body: &Brep,
    e: EdgeId,
    off: &Off,
    max_gap: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Plan, HoldCause> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let limit = zone * MAX_ACCURACY_RATIO;
    let edge = body.edge(e).ok_or(HoldCause::Collapsed { edge: e })?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(HoldCause::Collapsed { edge: e });
    };
    let aim = Aim::Decide {
        allowance: max_gap,
        width: WIDTH * max_gap,
    };
    let reach = edge
        .accuracy()
        .map_or(zone, |r| r.acc.length().mm().max(zone));
    let mut need: Option<f64> = None;
    for &f in &off.faces {
        let Some(face) = body.face(f) else { continue };
        let gap = curve_surface_gap(curve, interval, face.surface(), aim, budget, stop);
        let g = within(e, gap, max_gap)?;
        need = Some(need.map_or(g, |n| n.max(g)));
    }
    let mut uses = Vec::new();
    for u in edge.uses() {
        if !off.fins.contains(&u.fin()) {
            continue;
        }
        let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
            return Err(HoldCause::Collapsed { edge: e });
        };
        let gap = pcurve_edge_gap(u.face().surface(), pc, curve, interval, aim, budget, stop);
        let g = within(e, gap, max_gap)?;
        uses.push((u.fin(), g));
    }
    let grown = need.filter(|&n| n > reach);
    let new = grown.unwrap_or(reach);
    if new >= limit {
        return Err(HoldCause::Limit {
            edge: e,
            need: Length::from_mm(new),
            limit: Length::from_mm(limit),
        });
    }
    if grown.is_some() {
        // `SmEdge::Test #7`: the tolerance strictly under the edge's length, proved.
        let short = |length: Option<Bracket>| HoldCause::TooShort {
            edge: e,
            need: Length::from_mm(new),
            length,
        };
        let length = curve
            .length_bracket(*interval, WIDTH * new)
            .map_err(|_| short(None))?;
        if new >= length.lower {
            return Err(short(Bracket::new(length.lower, length.upper)));
        }
    }
    Ok(Plan { edge: grown, uses })
}

/// `draft` with `plan` written; the raises it makes.
fn apply(draft: &mut Draft, body: &Brep, e: EdgeId, plan: &Plan) -> Option<Vec<Raise>> {
    // A reach: the recorded accuracy, at least the zone (finish's rule).
    let zone = body.resolution().zone();
    let acc = |r: Option<&Recorded>| match r {
        Some(r) if r.acc.length().mm() > zone.mm() => Some(r.acc),
        _ => Accuracy::new(zone),
    };
    let mut raised = Vec::new();
    if let Some(need) = plan.edge {
        let before = acc(body.edge(e)?.accuracy())?;
        let rec = measured(need)?;
        raised.push(Raise {
            entity: Entity::Edge(e),
            before,
            after: rec.acc,
        });
        draft.edge_mut(e)?.accuracy = Some(rec);
    }
    for &(fin, need) in &plan.uses {
        let face = body.face(fin.face)?;
        let before_bound = face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .find(|u| u.record().edge == e && u.sense() == fin.sense)?
            .bound();
        let before = acc(before_bound)?;
        if need <= before.length().mm() {
            continue;
        }
        let rec = measured(need)?;
        raised.push(Raise {
            entity: Entity::Face(fin.face),
            before,
            after: rec.acc,
        });
        let f = draft.face_mut(fin.face)?;
        let u = f
            .loops
            .iter_mut()
            .flat_map(|l| l.uses.iter_mut())
            .find(|u| u.edge == e && u.sense == fin.sense)?;
        u.bound = Some(rec);
    }
    Some(raised)
}

/// `body`'s edges off their faces or uses held within `max_gap` (see the [module](self)).
///
/// Items are the edges the check's gaps find off, in id order; `on_failure` says what one
/// that cannot be held does (01 §5.2). Under [`OnItemFailure::Skip`] the body comes back
/// with the items that were held and each other in `report.skipped` (round 1: an item's
/// raise reads only the input body and its own edge, so one pass is the fixpoint). A body
/// with no such edge is returned as it is.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
///   [`RepairCause::Gap`] for a `max_gap` not finite or not above zero;
/// - by `on_failure`: [`RepairError::Cause`] with the lowest item's [`HoldCause`], or
///   [`RepairError::Items`] with every one;
/// - [`RepairError::Exhausted`] when the budget runs out, [`RepairError::Cancelled`] when
///   `cx.stop` is set; [`RepairError::Defect`] when the draft of kept raises does not
///   finish: a bug.
pub fn hold_gaps(
    body: &Brep,
    max_gap: Length,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<HoldCause>, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    let limit = MAX_ACCURACY_RATIO * res.zone().mm();
    let g = max_gap.mm();
    // A gap past the ratio limit is taken (the pin's `max_gap`): no raise past the limit is
    // kept ([`HoldCause::Limit`]), but an end within it is snapped, which grows nothing.
    if !(g.is_finite() && g > 0.0) {
        return Err(RepairError::Cause(RepairCause::gap(
            max_gap,
            Length::from_mm(limit),
        )));
    }
    let checked = |e: scx_check::CheckError| match e {
        scx_check::CheckError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        _ => RepairError::Cancelled,
    };
    let found = scx_check::gaps(body, cx, Scope::Full).map_err(checked)?;
    let mut work = found.spent.work;
    let items = items(&found);
    let mut budget = cx.budget();
    let mut d = body.edit();
    let mut raised = Vec::new();
    let mut failed: Vec<Skipped<HoldCause>> = Vec::new();
    let mut refused = std::collections::BTreeSet::new();
    // Edges refused on the ratio limit whose miss is an end off its vertex: the snap below
    // answers them first (PF2476), each with its item, its cause and those vertices. Not a
    // retry: one planned snap, and the refusal stands otherwise.
    let mut deferred: Vec<(usize, EdgeId, HoldCause, Vec<scx_brep::VertexId>)> = Vec::new();
    for (item, (&e, off)) in items.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let cause = match plan(body, e, off, g, &mut budget, cx.stop) {
            Err(cause @ HoldCause::Limit { need, .. }) => {
                let ends = crate::snap::ends_off(body, e, need.mm(), g);
                if !ends.is_empty() {
                    deferred.push((item, e, cause, ends));
                    continue;
                }
                cause
            }
            Err(cause) => cause,
            Ok(p) => {
                let mut trial = d.clone();
                let made = apply(&mut trial, body, e, &p)
                    .ok_or(RepairError::Defect(RepairDefect::Draft))?;
                match trial.clone().finish(cx.doc) {
                    Err(u) => HoldCause::Finish {
                        edge: e,
                        cause: Box::new(u.cause),
                    },
                    Ok((b, _)) if p.edge.is_some() => {
                        let tube =
                            scx_check::tube_clearance(&b, Entity::Edge(e), cx).map_err(checked)?;
                        work = work.saturating_add(tube.spent.work);
                        if tube.is_clean() {
                            d = trial;
                            raised.extend(made);
                            continue;
                        }
                        HoldCause::NotClear {
                            edge: e,
                            finding: tube.list.into_iter().next().map(Box::new),
                        }
                    }
                    Ok(_) => {
                        d = trial;
                        raised.extend(made);
                        continue;
                    }
                }
            }
        };
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Hold(cause)));
        }
        refused.insert(e);
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    // The vertices whose ends are snapped (the pin's pass 4a), after the edges.
    // Each snap is planned on the body as the items before it left it.
    // The gaps ask no clearance: a vertex's ball and its coincident vertices are asked
    // here (PF2476), and only of a body with a vertex at or past the ratio limit, the only
    // kind the check asks a ball of and the snap takes.
    let wide = body
        .vertices()
        .any(|v| scx_brep::need::reach(v.accuracy(), res) >= limit);
    // perf: SD270, the vertex clearance on a body with a vertex at the ratio limit (+1.4%
    // whole test on a refused snap).
    let near = if wide {
        let near = scx_check::vertex_clearance(body, cx).map_err(checked)?;
        work = work.saturating_add(near.spent.work);
        Some(near)
    } else {
        None
    };
    let mut snaps = crate::snap::items(&found, near.as_ref(), body);
    for (_, _, _, ends) in &deferred {
        for &v in ends {
            snaps.entry(v).or_default();
        }
    }
    let mut answered = std::collections::BTreeSet::new();
    // Vertices kept: snapped, or with their stale trims written again.
    let mut kept_vertices = 0_usize;
    // The body as the raises leave it: the input until something is kept (no copy where
    // nothing is snapped).
    let mut now: Option<Brep> = None;
    if !raised.is_empty() && !snaps.is_empty() {
        now = Some(
            d.clone()
                .finish(cx.doc)
                .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?
                .0,
        );
    }
    for (k, (v, partners)) in snaps.into_iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let item = items.len() + k;
        let at = now.as_ref().unwrap_or(body);
        let cause = match crate::snap::snap(at, &d, v, &partners, &refused, g, &mut budget, cx)? {
            Ok(kept) => {
                d = kept.draft;
                now = Some(kept.body);
                raised.extend(kept.raised);
                kept_vertices += 1;
                answered.extend(kept.edges);
                work = work.saturating_add(kept.work);
                continue;
            }
            Err(cause) => cause,
        };
        if on_failure == OnItemFailure::Stop {
            // The lowest item first: an edge left for the snaps comes before any vertex.
            let first = deferred
                .into_iter()
                .find(|x| !answered.contains(&x.1))
                .map_or(cause, |x| x.2);
            return Err(RepairError::Cause(RepairCause::Hold(first)));
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    // An edge left for the snaps that no kept snap moved keeps its refusal.
    for (item, e, cause, _) in deferred {
        if answered.contains(&e) {
            continue;
        }
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Hold(cause)));
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    failed.sort_by_key(|s| s.item);
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Hold(s.cause),
                })
                .collect(),
        ));
    }
    work = work.saturating_add(budget.used());
    let report = Report::new(Vec::new(), failed, raised, work);
    if report.raised.is_empty() && kept_vertices == 0 {
        return Ok(Done::new(
            body.clone(),
            scx_brep::Changes::default(),
            report,
        ));
    }
    let (out, changes) = d
        .finish(cx.doc)
        .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?;
    Ok(Done::new(out, changes, report))
}
