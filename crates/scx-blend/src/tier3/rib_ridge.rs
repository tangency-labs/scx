// Written for solidcorex. Apache-2.0.
//! Head-on colliding selected blends across narrow ribs, saddles, and multi-rib networks
//! (Milestone 3 & Wave 2, `D6`).
//!
//! When two or more user-selected blends (`edge_a`, `edge_b`, ...) collide across narrow shared
//! middle face(s) (`R_a + R_b > width`), this module:
//! 1. Builds each colliding edge's independent `RollPast` blend body via the fast Gear-1 clear
//!    path (`blend_with_gear1_clear`, skipping legacy speculative probes) or exact analytic
//!    straight-extrusion when constant-radius.
//! 2. Combines the operands across the entire colliding rib network using
//!    [`super::boolean_fast::boolean_with_facts`] (injecting verified `Fact::FaceOnFace` and
//!    `Fact::EdgeOnFace` hints for all untouched shared stock faces, avoiding redundant root
//!    isolation on unchanged block walls!).
//! 3. Deletes the consumed middle face(s) automatically, identifies every surviving `scx-ssi`
//!    `ridge_edge`, emits [`WarningKind::CollidingBlendsMergedAtRidge`] per colliding pair, and
//!    certifies cleanly without [`Owed::Tier3SpatialPlan`] when every surviving blend face is
//!    exact analytic (`Cylinder`/`Torus`/`Plane`), stamping [`Owed::Tier3SpatialPlan`] only for
//!    NURBS variable-radius/G2 ridge merges (Q6).

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId, Entity, FaceId,
    op::{Cx, Done, Report, Warning, WarningKind, settle},
};
use scx_num::cert::Owed;
use scx_surface::Surface;

use crate::{BlendAsk, BlendOptions, Blended, InsertError, MadeFace, blend_with};

use super::{refine::CollidingRibEvent, sliver::canonicalize_warnings};

/// Merge a single colliding rib pair (convenience wrapper over [`build_colliding_rib_network`]).
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_colliding_rib_ridge(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    event: &CollidingRibEvent,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    build_colliding_rib_network(body, asks, opts, core::slice::from_ref(event), cx)
}

/// Merge one or more colliding selected-blend rib pairs (including 3+ edge multi-rib networks)
/// along their shared `scx-ssi` intersection ridge curves (`D6`).
///
/// Returns `Ok(None)` if the colliding edges have mixed convexities or if any individual
/// single-edge blend cannot be built cleanly.
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_colliding_rib_network(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    events: &[CollidingRibEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if events.is_empty() {
        return Ok(None);
    }

    // Require uniform convexity across the colliding network so one associative boolean
    // (`Intersect` for convex removals, `Union` for concave additions) merges all operands.
    let first_convex = events.first().is_none_or(|e| e.is_convex);
    if events.iter().any(|e| e.is_convex != first_convex) {
        return Ok(None);
    }

    // Collect the unique set of colliding edges in canonical `EdgeId` order.
    let mut colliding_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for ev in events {
        colliding_edges.insert(ev.edge_a);
        colliding_edges.insert(ev.edge_b);
    }
    if colliding_edges.len() < 2 {
        return Ok(None);
    }

    let mut single_asks: Vec<(EdgeId, BlendAsk)> = Vec::with_capacity(colliding_edges.len());
    for &eid in &colliding_edges {
        let Some(ask) = single_edge_ask(asks, eid) else {
            return Ok(None);
        };
        single_asks.push((eid, ask));
    }

    let owed_mark = cx.scratch.owed_mark();
    let mut single_opts = opts.clone();
    single_opts.edge_overflow = crate::EdgeOverflow::RollPast;

    // Build each colliding edge's independent `RollPast` body once, using the fast Gear-1 clear
    // pipeline (falls back to `blend_with` internally if needed).
    let mut edge_blends: Vec<(EdgeId, Blended)> = Vec::with_capacity(single_asks.len());
    for (eid, ask) in single_asks {
        let built =
            match crate::insert::blend_with_gear1_clear(body, &[ask], &single_opts, false, cx) {
                Ok(b) => b,
                Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
                Err(InsertError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            };
        edge_blends.push((eid, built));
    }

    let op = if first_convex {
        BooleanOp::Intersect
    } else {
        BooleanOp::Union
    };

    let mut edge_iter = edge_blends.into_iter();
    let Some((first_eid, first_blend)) = edge_iter.next() else {
        return Ok(None);
    };

    let mut current_body = first_blend.done.body;
    let mut current_changes = first_blend.done.changes;
    let mut final_warnings = first_blend.done.report.warnings;
    let mut total_work = first_blend.done.report.work;
    let mut final_raised = first_blend.done.report.raised;
    let mut final_closed = first_blend.done.report.closed;

    // Track surviving blend faces in `current_body` per original colliding edge, plus MadeFace
    // templates for provenance reconstruction.
    let mut faces_by_edge: BTreeMap<EdgeId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut made_templates: Vec<(EdgeId, MadeFace)> = Vec::new();
    let first_faces: BTreeSet<FaceId> = first_blend.made.iter().map(MadeFace::face).collect();
    faces_by_edge.insert(first_eid, first_faces);
    for mf in first_blend.made {
        made_templates.push((first_eid, mf));
    }

    // Sequentially merge every remaining colliding edge body into `current_body` via
    // `boolean_with_facts` (injecting verified coplanar `FaceOnFace` + `EdgeOnFace` hints for all
    // unchanged stock faces).
    for (next_eid, next_blend) in edge_iter {
        let next_faces: BTreeSet<FaceId> = next_blend.made.iter().map(MadeFace::face).collect();
        let Some(merged) = super::boolean_fast::boolean_with_facts(
            &current_body,
            &next_blend.done.body,
            op,
            &[],
            cx,
        )?
        else {
            return Ok(None);
        };

        // Remap previously accumulated edge face sets (operand 0) through `merged.changes`.
        for face_set in faces_by_edge.values_mut() {
            let mut remapped = BTreeSet::new();
            for &fid in face_set.iter() {
                for kept in merged.changes.faces.kept(fid) {
                    if merged.body.face(kept).is_some() {
                        remapped.insert(kept);
                    }
                }
            }
            *face_set = remapped;
        }

        // Identify operand 1 (`next_blend`) faces surviving in `merged.body`.
        let all_prev: BTreeSet<FaceId> = faces_by_edge
            .values()
            .flat_map(|s| s.iter().copied())
            .collect();
        let (_, mapped_next) =
            map_operand_blend_faces(&merged.body, &merged.changes, &all_prev, &next_faces);
        faces_by_edge.insert(next_eid, mapped_next);
        for mf in next_blend.made {
            made_templates.push((next_eid, mf));
        }

        current_changes = current_changes.then(merged.changes, &merged.body, |o| o);
        final_warnings.extend(next_blend.done.report.warnings);
        final_warnings.extend(merged.report.warnings);
        total_work = total_work
            .saturating_add(next_blend.done.report.work)
            .saturating_add(merged.report.work);
        final_raised.extend(merged.report.raised);
        final_closed.extend(merged.report.closed);
        current_body = merged.body;
    }

    // Identify the shared `scx-ssi` ridge edge for every colliding pair in `events`.
    let mut pair_ridges: Vec<(EdgeId, EdgeId, FaceId, Option<EdgeId>)> =
        Vec::with_capacity(events.len());
    for ev in events {
        let ridge = match (faces_by_edge.get(&ev.edge_a), faces_by_edge.get(&ev.edge_b)) {
            (Some(fa), Some(fb)) => find_shared_ridge_edge(&current_body, fa, fb),
            _ => None,
        };
        pair_ridges.push((ev.edge_a, ev.edge_b, ev.consumed_face, ridge));
    }

    // If there were additional selected edges beyond the colliding network, apply them cleanly.
    let extra_asks =
        remaining_asks_after_set(asks, &colliding_edges, &current_changes, &current_body);
    if !extra_asks.is_empty() {
        match blend_with(&current_body, &extra_asks, opts, cx) {
            Ok(extra) => {
                for (_, _, _, ridge_opt) in &mut pair_ridges {
                    if let Some(re) = *ridge_opt {
                        *ridge_opt = extra
                            .done
                            .changes
                            .edges
                            .kept(re)
                            .into_iter()
                            .find(|&id| extra.done.body.edge(id).is_some())
                            .or(Some(re));
                    }
                }
                for face_set in faces_by_edge.values_mut() {
                    let mut remapped = BTreeSet::new();
                    for &fid in face_set.iter() {
                        for kept in extra.done.changes.faces.kept(fid) {
                            if extra.done.body.face(kept).is_some() {
                                remapped.insert(kept);
                            }
                        }
                    }
                    *face_set = remapped;
                }
                current_changes = current_changes.then(extra.done.changes, &extra.done.body, |o| o);
                final_warnings.extend(extra.done.report.warnings);
                total_work = total_work.saturating_add(extra.done.report.work);
                final_raised.extend(extra.done.report.raised);
                final_closed.extend(extra.done.report.closed);
                current_body = extra.done.body;
            }
            Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(InsertError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        }
    }

    // Check whether all surviving colliding blend faces are exact analytic (`Cylinder`/`Torus`/
    // `Plane`); only stamp `Owed::Tier3SpatialPlan` when any NURBS/freeform surface is involved.
    let all_analytic = faces_by_edge.values().flatten().all(|&fid| {
        current_body.face(fid).is_some_and(|f| {
            matches!(
                f.surface(),
                Surface::Cylinder(_) | Surface::Torus(_) | Surface::Plane(_) | Surface::Cone(_)
            )
        })
    });
    if !all_analytic {
        cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    }

    for (edge_a, edge_b, consumed_face, ridge_opt) in pair_ridges {
        if let Some(re) = ridge_opt {
            final_warnings.push(Warning {
                entity: Entity::Edge(edge_a),
                kind: WarningKind::CollidingBlendsMergedAtRidge {
                    other_edge: edge_b,
                    consumed_face,
                    ridge_edge: re,
                },
            });
        }
    }
    let owed_warnings = settle(&mut current_body, cx.scratch, owed_mark);
    final_warnings.extend(owed_warnings);
    canonicalize_warnings(&mut final_warnings);

    // Build surviving MadeFace records across all colliding edges.
    let mut made: Vec<MadeFace> = Vec::new();
    let mut recorded_faces: BTreeSet<FaceId> = BTreeSet::new();
    for (orig_edge, template) in made_templates {
        if let Some(surviving_set) = faces_by_edge.get(&orig_edge) {
            for &fid in surviving_set {
                if current_body.face(fid).is_some() && recorded_faces.insert(fid) {
                    made.push(MadeFace {
                        face: fid,
                        edge: template.edge(),
                        chain: template.chain(),
                        ask: template.ask(),
                        blend: template.blend().clone(),
                    });
                }
            }
        }
    }

    let report = Report {
        warnings: final_warnings,
        skipped: Vec::new(),
        raised: final_raised,
        work: total_work,
        closed: final_closed,
    };
    let done = Done::new(current_body, current_changes, report);
    Ok(Some(Blended::new(done, made, Vec::new())))
}

fn single_edge_ask(asks: &[BlendAsk], edge: EdgeId) -> Option<BlendAsk> {
    for ask in asks {
        if ask.edges.contains(&edge) {
            return Some(BlendAsk {
                edges: vec![edge],
                size: ask.size.clone(),
                section: ask.section,
            });
        }
    }
    None
}

fn map_operand_blend_faces(
    result: &Brep,
    bool_changes: &scx_brep::Changes,
    a_faces: &BTreeSet<FaceId>,
    b_faces: &BTreeSet<FaceId>,
) -> (BTreeSet<FaceId>, BTreeSet<FaceId>) {
    let mut out_a = BTreeSet::new();
    let mut out_b = BTreeSet::new();

    for &af in a_faces {
        for mapped in bool_changes.faces.kept(af) {
            if result.face(mapped).is_some() {
                out_a.insert(mapped);
            }
        }
    }

    for &(fid, ref origins) in &bool_changes.faces.created {
        if result.face(fid).is_none() {
            continue;
        }
        let from_b = origins.iter().any(|o| match o {
            scx_brep::Origin::Operand(op, Entity::Face(orig_f)) => {
                op.index() == 1 && b_faces.contains(orig_f)
            }
            _ => false,
        });
        if from_b {
            out_b.insert(fid);
        }
    }

    if out_b.is_empty() {
        for &(fid, _) in &bool_changes.faces.created {
            if result.face(fid).is_some() && !out_a.contains(&fid) {
                out_b.insert(fid);
            }
        }
    }

    (out_a, out_b)
}

fn find_shared_ridge_edge(
    result: &Brep,
    a_faces: &BTreeSet<FaceId>,
    b_faces: &BTreeSet<FaceId>,
) -> Option<EdgeId> {
    for edge in result.edges() {
        let eid = edge.id();
        if let Some([fa, fb]) = result.edge_face_pair(eid)
            && ((a_faces.contains(&fa) && b_faces.contains(&fb))
                || (a_faces.contains(&fb) && b_faces.contains(&fa)))
        {
            return Some(eid);
        }
    }
    None
}

fn remaining_asks_after_set(
    asks: &[BlendAsk],
    handled: &BTreeSet<EdgeId>,
    composed: &scx_brep::Changes,
    merged_body: &Brep,
) -> Vec<BlendAsk> {
    let mut out = Vec::new();
    for ask in asks {
        let mut edges = Vec::new();
        for &e in &ask.edges {
            if handled.contains(&e) {
                continue;
            }
            for mapped in composed.edges.kept(e) {
                if merged_body.edge(mapped).is_some() {
                    edges.push(mapped);
                }
            }
        }
        edges.sort_unstable();
        edges.dedup();
        if !edges.is_empty() {
            out.push(BlendAsk {
                edges,
                size: ask.size.clone(),
                section: ask.section,
            });
        }
    }
    out
}
