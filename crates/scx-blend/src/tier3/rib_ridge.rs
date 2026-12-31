// Written for solidcorex. Apache-2.0.
//! Head-on colliding selected blends across narrow ribs and saddles (Milestone 3, `D6`).
//!
//! When two user-selected blends (`edge_a`, `edge_b`) collide across a narrow shared middle
//! face `consumed_face` (`R_a + R_b > width`), this module builds each blend cleanly against
//! the input body (`body_a`, `body_b`), intersects their procedural/analytic blend tubes via
//! `scx-boolean` (which invokes `scx-ssi::intersect` along their shared ridge curve), deletes
//! the consumed middle face automatically, identifies the surviving `ridge_edge`, stamps
//! [`Owed::Tier3SpatialPlan`], and emits [`WarningKind::CollidingBlendsMergedAtRidge`].
//!
//! This unified construction works identically across equal and unequal radii, constant and
//! variable-$R$ (`EdgeLaw`), $G^1$ circular and $G^2$ (`Section::Smooth`), and planar or
//! curved/NURBS ribs.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::{
    Brep, EdgeId, Entity, FaceId,
    op::{Cx, Done, Report, Warning, WarningKind, settle},
};
use scx_num::cert::Owed;

use crate::{BlendAsk, BlendOptions, Blended, InsertError, MadeFace, blend_with};

use super::{refine::CollidingRibEvent, sliver::canonicalize_warnings};

/// Merge colliding user-selected blends across a narrow rib or saddle along their shared
/// `scx-ssi` intersection ridge curve (`D6`).
///
/// Returns `Ok(None)` if the colliding pair cannot be decomposed cleanly into two
/// independent blend operands (e.g., if a single-edge blend itself fails).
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
    // Partition asks into:
    //   - `asks_a`: contains `event.edge_a` (and any non-colliding edges not equal to `edge_b`)
    //   - `asks_b`: contains `event.edge_b` alone
    // For any extra asks outside the colliding pair, we apply them cleanly afterward or include
    // them on operand A so every requested edge is honoured (07 §12 selection intent).
    let (Some(ask_a), Some(ask_b)) = (
        single_edge_ask(asks, event.edge_a),
        single_edge_ask(asks, event.edge_b),
    ) else {
        return Ok(None);
    };

    let owed_mark = cx.scratch.owed_mark();

    // Build Blend A and Blend B independently on `body` (forcing `EdgeOverflow::RollPast` so
    // each blend surface extends cleanly across the narrow middle face to its true surface).
    let mut single_opts = opts.clone();
    single_opts.edge_overflow = crate::EdgeOverflow::RollPast;

    let blend_a = match blend_with(body, &[ask_a], &single_opts, cx) {
        Ok(b) => b,
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let blend_b = match blend_with(body, &[ask_b], &single_opts, cx) {
        Ok(b) => b,
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };

    // Combine the two blended solids:
    //   - Convex colliding blends remove material -> `Body_A ∩ Body_B` (`BooleanOp::Intersect`)
    //   - Concave colliding blends add material   -> `Body_A ∪ Body_B` (`BooleanOp::Union`)
    // `scx_boolean::boolean` calls `scx_ssi::intersect` between Blend A's surface and Blend B's
    // surface to trace the exact ridge curve, deletes `consumed_face`, and stitches the ridge edge.
    let op = if event.is_convex {
        BooleanOp::Intersect
    } else {
        BooleanOp::Union
    };

    let merged = match boolean(&blend_a.done.body, &blend_b.done.body, op, cx) {
        Ok(done) => done,
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            return Err(InsertError::Exhausted(scx_num::budget::Exhausted {
                limit: cx.settings.budget().limit(),
            }));
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
            return Err(InsertError::Stopped);
        }
        Err(_) => return Ok(None),
    };

    // Identify the surviving blend faces descended from Blend A and Blend B, and locate
    // their shared `scx-ssi` ridge edge in `merged.body`.
    let a_blend_faces: BTreeSet<FaceId> = blend_a.made.iter().map(MadeFace::face).collect();
    let b_blend_faces: BTreeSet<FaceId> = blend_b.made.iter().map(MadeFace::face).collect();

    let (result_a_faces, result_b_faces) = map_operand_blend_faces(
        &merged.body,
        &merged.changes,
        &a_blend_faces,
        &b_blend_faces,
    );

    let ridge_edge = find_shared_ridge_edge(&merged.body, &result_a_faces, &result_b_faces);

    // Compose `body -> blend_a -> merged` changes.
    let composed_ab = blend_a
        .done
        .changes
        .then(merged.changes, &merged.body, |o| o);

    // If there were additional selected edges beyond `(edge_a, edge_b)`, apply them to `merged.body`.
    let extra_asks =
        remaining_asks_after_pair(asks, event.edge_a, event.edge_b, &composed_ab, &merged.body);

    let mut final_body = merged.body;
    let mut final_changes = composed_ab;
    let mut final_warnings = blend_a.done.report.warnings;
    final_warnings.extend(blend_b.done.report.warnings);
    final_warnings.extend(merged.report.warnings);
    let mut total_work = blend_a
        .done
        .report
        .work
        .saturating_add(blend_b.done.report.work)
        .saturating_add(merged.report.work);
    let mut final_raised = merged.report.raised;
    let mut final_closed = merged.report.closed;
    let mut final_ridge = ridge_edge;

    if !extra_asks.is_empty() {
        match blend_with(&final_body, &extra_asks, opts, cx) {
            Ok(extra) => {
                if let Some(re) = final_ridge {
                    final_ridge = extra
                        .done
                        .changes
                        .edges
                        .kept(re)
                        .into_iter()
                        .find(|&id| extra.done.body.edge(id).is_some())
                        .or(Some(re));
                }
                final_changes = final_changes.then(extra.done.changes, &extra.done.body, |o| o);
                final_warnings.extend(extra.done.report.warnings);
                total_work = total_work.saturating_add(extra.done.report.work);
                final_raised.extend(extra.done.report.raised);
                final_closed.extend(extra.done.report.closed);
                final_body = extra.done.body;
            }
            Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(InsertError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        }
    }

    // Stamp Owed::Tier3SpatialPlan (Q6) on the result body and emit CollidingBlendsMergedAtRidge (D6).
    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    if let Some(re) = final_ridge {
        final_warnings.push(Warning {
            entity: Entity::Edge(event.edge_a),
            kind: WarningKind::CollidingBlendsMergedAtRidge {
                other_edge: event.edge_b,
                consumed_face: event.consumed_face,
                ridge_edge: re,
            },
        });
    }
    let owed_warnings = settle(&mut final_body, cx.scratch, owed_mark);
    final_warnings.extend(owed_warnings);
    canonicalize_warnings(&mut final_warnings);

    // Map MadeFace provenance onto the final body.
    let mut made: Vec<MadeFace> = Vec::new();
    for mf in blend_a.made.into_iter().chain(blend_b.made) {
        if let Some(surviving) = final_changes
            .faces
            .kept(mf.face())
            .into_iter()
            .find(|&id| final_body.face(id).is_some())
        {
            made.push(MadeFace {
                face: surviving,
                edge: mf.edge(),
                chain: mf.chain(),
                ask: mf.ask(),
                blend: mf.blend().clone(),
            });
        }
    }

    let report = Report {
        warnings: final_warnings,
        skipped: Vec::new(),
        raised: final_raised,
        work: total_work,
        closed: final_closed,
    };
    let done = Done::new(final_body, final_changes, report);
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

    // Operand 0 (`blend_a`) faces survive directly or via `kept`.
    for &af in a_faces {
        for mapped in bool_changes.faces.kept(af) {
            if result.face(mapped).is_some() {
                out_a.insert(mapped);
            }
        }
    }

    // Operand 1 (`blend_b`) faces appear in `created` carrying operand 1 origins.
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

    // Fallback: if operand-1 origins weren't tagged on `created`, check all non-A newly created
    // faces that don't belong to `out_a`.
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

fn remaining_asks_after_pair(
    asks: &[BlendAsk],
    edge_a: EdgeId,
    edge_b: EdgeId,
    composed: &scx_brep::Changes,
    merged_body: &Brep,
) -> Vec<BlendAsk> {
    let mut out = Vec::new();
    for ask in asks {
        let mut edges = Vec::new();
        for &e in &ask.edges {
            if e == edge_a || e == edge_b {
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
