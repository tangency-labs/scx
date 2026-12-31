// Written for solidcorex. Apache-2.0.
//! Smooth ($G^1$) micro-sliver absorption (`D4`) and D190 (`< Document::resolution()`)
//! zero-width face collapse handling (`D5`) for Milestone 1.

use std::collections::BTreeSet;

use scx_brep::{
    Brep, EdgeId, Entity, FaceId,
    op::{Cx, Warning, WarningKind, settle},
};
use scx_num::cert::Owed;

use crate::{BlendAsk, BlendOptions, Blended, InsertError, blend_with};

use super::refine::{CollapsedFaceEvent, SmoothSliverEvent};

/// Absorb confirmed smooth ($G^1$) micro-sliver chains before blending (`D4`, Option A1).
///
/// Deletes the narrow smooth sliver face chain(s) cleanly via `scx_local::delete_picks_alone`,
/// remaps all asked edges through [`scx_brep::Changes::edges`], blends on the healed body,
/// composes lineage (`Changes::then`) and reports (`Report::then`), stamps
/// [`Owed::Tier3SpatialPlan`], and emits [`WarningKind::SmoothSliverConsumed`] for every
/// consumed sliver face.
///
/// Returns `Ok(None)` when the slivers cannot be cleanly absorbed via local face deletion
/// so the caller can continue with the remaining Tier-3 or core blend routes.
///
/// # Errors
///
/// Returns [`InsertError`] only when blending the healed body itself fails with a hard
/// budget/stop error.
pub fn absorb_smooth_slivers(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    slivers: &[SmoothSliverEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if slivers.is_empty() {
        return Ok(None);
    }

    let mut to_delete: Vec<FaceId> = Vec::new();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for ev in slivers {
        for &fid in &ev.consumed_slivers {
            if seen.insert(fid) {
                to_delete.push(fid);
            }
        }
    }
    if to_delete.is_empty() {
        return Ok(None);
    }

    let owed_mark = cx.scratch.owed_mark();
    let Ok(deleted) = scx_local::delete_picks_alone(body, &to_delete, cx) else {
        return Ok(None);
    };

    // Remap every BlendAsk edge from `body` to `deleted.body` via Changes::edges.
    let mut remapped_asks: Vec<BlendAsk> = Vec::with_capacity(asks.len());
    for ask in asks {
        let mut new_edges: Vec<EdgeId> = Vec::new();
        for &e in &ask.edges {
            let mapped: Vec<EdgeId> = deleted
                .changes
                .edges
                .kept(e)
                .into_iter()
                .filter(|&id| deleted.body.edge(id).is_some())
                .collect();
            if mapped.is_empty() {
                // If an asked edge disappeared during sliver deletion, find the replacement edge
                // between the surviving opposing support and the smooth continuation target.
                if let Some(ev) = slivers.iter().find(|s| s.blend_edge == e)
                    && let Some(orig_pair) = body.edge_face_pair(e)
                {
                    let other_orig = if ev.consumed_slivers.contains(&orig_pair[0]) {
                        orig_pair[1]
                    } else {
                        orig_pair[0]
                    };
                    let other_new = deleted.changes.faces.kept(other_orig);
                    let target_new = deleted.changes.faces.kept(ev.target_face);
                    for edge_view in deleted.body.edges() {
                        let eid = edge_view.id();
                        if let Some([fa, fb]) = deleted.body.edge_face_pair(eid)
                            && ((other_new.contains(&fa) && target_new.contains(&fb))
                                || (other_new.contains(&fb) && target_new.contains(&fa)))
                        {
                            new_edges.push(eid);
                        }
                    }
                }
            } else {
                new_edges.extend(mapped);
            }
        }
        new_edges.sort_unstable();
        new_edges.dedup();
        if new_edges.is_empty() {
            return Ok(None);
        }
        remapped_asks.push(BlendAsk {
            edges: new_edges,
            size: ask.size.clone(),
            section: ask.section,
        });
    }

    let mut blended = match blend_with(&deleted.body, &remapped_asks, opts, cx) {
        Ok(b) => b,
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };

    // Compose lineage & reports cleanly from `body -> deleted.body -> blended.done.body`.
    blended.done.changes = deleted
        .changes
        .then(blended.done.changes, &blended.done.body, |o| o);
    blended.done.report.work = blended.done.report.work.saturating_add(deleted.report.work);

    // Stamp Owed::Tier3SpatialPlan on the result body (using `None` because the input sliver
    // faces were deleted from the result) and attach structured SmoothSliverConsumed warnings.
    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    for &fid in &to_delete {
        blended.done.report.warnings.push(Warning {
            entity: Entity::Face(fid),
            kind: WarningKind::SmoothSliverConsumed,
        });
    }
    let owed_warnings = settle(&mut blended.done.body, cx.scratch, owed_mark);
    blended.done.report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut blended.done.report.warnings);

    Ok(Some(blended))
}

/// Inspect a completed [`Blended`] result against confirmed `< Document::resolution()` (D190)
/// [`CollapsedFaceEvent`]s and emit [`WarningKind::FaceCollapsedToBoundary`] for every
/// collapsed face that was deleted cleanly into its surviving outer boundary edge (`D5`).
pub fn annotate_collapsed_faces(blended: &mut Blended, collapsed: &[CollapsedFaceEvent], res: f64) {
    if collapsed.is_empty() {
        return;
    }

    for ev in collapsed {
        // Ruling D190: strictly `< res` collapses; width `== res` stays.
        if ev.max_remaining_width >= res {
            continue;
        }
        let face_survived = blended
            .done
            .changes
            .faces
            .kept(ev.consumed_face)
            .into_iter()
            .any(|fid| blended.done.body.face(fid).is_some());
        if face_survived {
            continue;
        }
        let surviving_edge = blended
            .done
            .changes
            .edges
            .kept(ev.surviving_boundary_edge)
            .into_iter()
            .find(|&eid| blended.done.body.edge(eid).is_some())
            .unwrap_or(ev.surviving_boundary_edge);
        blended.done.report.warnings.push(Warning {
            entity: Entity::Face(ev.consumed_face),
            kind: WarningKind::FaceCollapsedToBoundary {
                surviving_boundary_edge: surviving_edge,
            },
        });
    }
    canonicalize_warnings(&mut blended.done.report.warnings);
}

/// Sort and deduplicate warnings in canonical `(entity, kind)` order.
pub(crate) fn canonicalize_warnings(warnings: &mut Vec<Warning>) {
    warnings.sort_by(|a, b| a.entity.cmp(&b.entity).then_with(|| a.kind.cmp(&b.kind)));
    warnings.dedup();
}
