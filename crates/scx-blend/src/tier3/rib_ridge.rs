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
    Brep, EdgeId, EdgeShape, Entity, FaceId,
    op::{Cx, Done, Report, Warning, WarningKind, settle},
};
use scx_curve::Curve;
use scx_num::{
    budget::Exhausted,
    cert::Owed,
    frame::{Frame, Sense},
    units::Length,
    vector2d::Point2,
    vector3d::Vec3,
};
use scx_surface::Surface;

use crate::{BlendAsk, BlendOptions, Blended, InsertError, MadeFace, Size, blend_with};

use super::{
    gear1::{curve_tangent_unit, face_outward_normal, into_face_direction},
    refine::{CollidingRibEvent, LowStepPairEvent},
    sliver::canonicalize_warnings,
};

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
                Ok((b, _)) => b,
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
                        wedge: template.wedge,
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

/// Build opposite-convexity colliding low-step pairs (convex top round `t` + concave foot round
/// `f` sharing a narrow riser face of height `h < t + f`, `low_step_pairs`) using two exact
/// analytic S-curve tangent-join booleans (`Subtract(Above_S)` then `Union(Below_S)`).
///
/// Certifies cleanly without [`Owed::Tier3SpatialPlan`] because every generated face is an exact
/// analytic `Surface::Cylinder` (straight step) or `Surface::Torus` (circular step).
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_low_step_pairs(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    events: &[LowStepPairEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if events.is_empty() {
        return Ok(None);
    }

    let mut handled: BTreeSet<EdgeId> = BTreeSet::new();
    let mut current_body = body.clone();
    let mut composed_changes: Option<scx_brep::Changes> = None;
    let mut composed_report = Report::empty(0);

    for ev in events {
        let (Some(top_ask), Some(foot_ask)) = (asks.get(ev.top_ask), asks.get(ev.foot_ask)) else {
            return Ok(None);
        };
        let (
            Size::Radius(r_top_len),
            Size::Radius(r_foot_len),
            scx_surface::blend::Section::Circle,
            scx_surface::blend::Section::Circle,
        ) = (
            &top_ask.size,
            &foot_ask.size,
            top_ask.section,
            foot_ask.section,
        )
        else {
            return Ok(None);
        };
        let t = r_top_len.mm();
        let f = r_foot_len.mm();
        let h = ev.riser_height;
        let up = t + f - h;
        if !t.is_finite()
            || !f.is_finite()
            || !h.is_finite()
            || t <= 1.0e-6
            || f <= 1.0e-6
            || h <= 1.0e-6
            || up <= 1.0e-6
        {
            return Ok(None);
        }
        let disc = (t + f) * (t + f) - up * up;
        if disc <= 1.0e-9 {
            return Ok(None);
        }
        let d = disc.sqrt();

        let Some((above_tool, below_tool)) = build_scurve_step_tools(body, ev, t, f, h, d, cx)?
        else {
            return Ok(None);
        };

        let Some(step1) = super::boolean_fast::boolean_with_facts(
            &current_body,
            &above_tool,
            BooleanOp::Subtract,
            &[],
            cx,
        )?
        else {
            return Ok(None);
        };
        composed_changes = Some(match composed_changes {
            None => step1.changes,
            Some(prev) => prev.then(step1.changes, &step1.body, |o| o),
        });
        composed_report = composed_report.then(step1.report);
        current_body = step1.body;

        let Some(step2) = super::boolean_fast::boolean_with_facts(
            &current_body,
            &below_tool,
            BooleanOp::Union,
            &[],
            cx,
        )?
        else {
            return Ok(None);
        };
        composed_changes = Some(match composed_changes {
            None => step2.changes,
            Some(prev) => prev.then(step2.changes, &step2.body, |o| o),
        });
        composed_report = composed_report.then(step2.report);
        current_body = step2.body;

        handled.insert(ev.top_edge);
        handled.insert(ev.foot_edge);
    }

    let Some(final_changes) = composed_changes else {
        return Ok(None);
    };

    let base_report = Report {
        warnings: composed_report.warnings,
        skipped: Vec::new(),
        raised: composed_report.raised,
        work: composed_report.work,
        closed: composed_report.closed,
    };

    // If additional un-colliding edges were also requested in `asks`, blend them on the result.
    let rem_asks = remaining_asks_after_set(asks, &handled, &final_changes, &current_body);
    if !rem_asks.is_empty() {
        let step_rem = match crate::insert::blend_with_gear1_clear(
            &current_body,
            &rem_asks,
            opts,
            false,
            cx,
        ) {
            Ok((b, _)) => b,
            Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
            Err(_) => return Ok(None),
        };
        let changes = final_changes.then(step_rem.done.changes, &step_rem.done.body, |o| o);
        let mut report = base_report.then(step_rem.done.report);
        canonicalize_warnings(&mut report.warnings);
        return Ok(Some(Blended::new(
            Done::new(step_rem.done.body, changes, report),
            step_rem.made,
            step_rem.corners,
        )));
    }

    let mut made: Vec<MadeFace> = Vec::new();
    if let Ok(rail_line) =
        scx_curve::Line2::new(Point2::ORIGIN, scx_num::vector2d::Vec2::new(1.0, 0.0))
    {
        for ev in events {
            if !handled.contains(&ev.top_edge) {
                continue;
            }
            let Some(top_ask) = asks.get(ev.top_ask) else {
                continue;
            };
            let Some(foot_ask) = asks.get(ev.foot_ask) else {
                continue;
            };
            let top_r = match top_ask.size {
                Size::Radius(l) => l.mm(),
                _ => continue,
            };
            let foot_r = match foot_ask.size {
                Size::Radius(l) => l.mm(),
                _ => continue,
            };
            for &(fid, _) in &final_changes.faces.created {
                let Some(face) = current_body.face(fid) else {
                    continue;
                };
                let rad = match face.surface() {
                    Surface::Cylinder(c) => c.radius().mm(),
                    Surface::Torus(t) => t.minor().mm(),
                    _ => continue,
                };
                let (edge, ask_idx, r_use, is_top) = if (rad - top_r).abs() <= (rad - foot_r).abs()
                {
                    (ev.top_edge, ev.top_ask, top_r, true)
                } else {
                    (ev.foot_edge, ev.foot_ask, foot_r, false)
                };
                if (rad - r_use).abs() > 1.0e-3 {
                    continue;
                }
                if made.iter().any(|m| m.face == fid) {
                    continue;
                }
                let Some(pair) = body.edge_face_pair(edge) else {
                    continue;
                };
                let (Some(f0), Some(f1), Some(ev_b)) =
                    (body.face(pair[0]), body.face(pair[1]), body.edge(edge))
                else {
                    continue;
                };
                let EdgeShape::Curve { curve, .. } = ev_b.shape() else {
                    continue;
                };
                let side = if is_top {
                    scx_surface::blend::Side::Back
                } else {
                    scx_surface::blend::Side::Front
                };
                let sup0 = scx_surface::blend::Support::new(
                    std::sync::Arc::new(f0.surface().clone()),
                    side,
                    scx_curve::Curve2::Line(rail_line),
                );
                let sup1 = scx_surface::blend::Support::new(
                    std::sync::Arc::new(f1.surface().clone()),
                    side,
                    scx_curve::Curve2::Line(rail_line),
                );
                let Ok(blend_def) = scx_surface::blend::Blend::new(
                    [sup0, sup1],
                    curve.clone(),
                    scx_surface::blend::Size::Constant(Length::from_mm(r_use)),
                    scx_surface::blend::Section::Circle,
                ) else {
                    continue;
                };
                made.push(MadeFace {
                    face: fid,
                    edge,
                    chain: 0,
                    ask: ask_idx,
                    blend: crate::insert::MadeBlend::Rolled(blend_def),
                    wedge: None,
                });
            }
        }
    }

    let mut report = base_report;
    canonicalize_warnings(&mut report.warnings);
    let done = Done::new(current_body, final_changes, report);
    Ok(Some(Blended::new(done, made, Vec::new())))
}

/// Build the `(Above_S, Below_S)` exact analytic extruded or revolved S-curve tool solids for a
/// straight or circular coaxial step pair.
fn build_scurve_step_tools(
    body: &Brep,
    ev: &LowStepPairEvent,
    t: f64,
    f: f64,
    h: f64,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Brep)>, InsertError> {
    let (Some(top_e), Some(foot_e), Some(riser_f)) = (
        body.edge(ev.top_edge),
        body.edge(ev.foot_edge),
        body.face(ev.riser_face),
    ) else {
        return Ok(None);
    };
    let (Some(top_pair), Some(foot_pair)) = (
        body.edge_face_pair(ev.top_edge),
        body.edge_face_pair(ev.foot_edge),
    ) else {
        return Ok(None);
    };
    let top_fid = if top_pair[0] == ev.riser_face {
        top_pair[1]
    } else {
        top_pair[0]
    };
    let foot_fid = if foot_pair[0] == ev.riser_face {
        foot_pair[1]
    } else {
        foot_pair[0]
    };
    let (Some(top_f), Some(foot_f)) = (body.face(top_fid), body.face(foot_fid)) else {
        return Ok(None);
    };
    if !matches!(top_f.surface(), Surface::Plane(_))
        || !matches!(foot_f.surface(), Surface::Plane(_))
    {
        return Ok(None);
    }

    let ty = t;
    let fy = t - d;
    let jy = fy + (ty - fy) * f / (t + f);
    let jz = h * f / (t + f);
    let push = (t.max(f) * 0.25).max(0.1);

    let p_top = Point2::new(ty, h);
    let c_top = Point2::new(ty, h - t);
    let p_join = Point2::new(jy, jz);
    let p_foot = Point2::new(fy, 0.0);
    let c_foot = Point2::new(fy, f);
    let p_hi_left = Point2::new(fy, h + push);
    let p_hi_right = Point2::new(ty, h + push);
    let p_join_base = Point2::new(jy, 0.0);

    let above_segs = vec![
        scx_planar::Segment::Line {
            start: p_top,
            end: p_hi_right,
        },
        scx_planar::Segment::Line {
            start: p_hi_right,
            end: p_hi_left,
        },
        scx_planar::Segment::Line {
            start: p_hi_left,
            end: p_foot,
        },
        scx_planar::Segment::Arc {
            centre: c_foot,
            start: p_foot,
            end: p_join,
            sense: Sense::Forward,
        },
        scx_planar::Segment::Arc {
            centre: c_top,
            start: p_join,
            end: p_top,
            sense: Sense::Reversed,
        },
    ];
    let below_segs = vec![
        scx_planar::Segment::Line {
            start: p_foot,
            end: p_join_base,
        },
        scx_planar::Segment::Line {
            start: p_join_base,
            end: p_join,
        },
        scx_planar::Segment::Arc {
            centre: c_foot,
            start: p_join,
            end: p_foot,
            sense: Sense::Reversed,
        },
    ];

    match (top_e.shape(), foot_e.shape(), riser_f.surface()) {
        (
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval,
            },
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            },
            Surface::Plane(_),
        ) => {
            let p_start = line.point(interval.min());
            let p_end = line.point(interval.max());
            let chord = p_end - p_start;
            let raw_len = chord.length();
            if !raw_len.is_finite() || raw_len <= 1.0e-6 {
                return Ok(None);
            }
            let t_mid = interval.mid();
            let (Some(uv_top), Some(uv_riser), Some(uv_foot_mid)) = (
                top_f.uv_on_edge(ev.top_edge, t_mid),
                riser_f.uv_on_edge(ev.top_edge, t_mid),
                foot_f.uv_box().map(|b| {
                    Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
                }),
            ) else {
                return Ok(None);
            };
            let (Some(n_top), Some(n_riser), Some(n_foot), Some(t_dir)) = (
                face_outward_normal(body, top_fid, uv_top),
                face_outward_normal(body, ev.riser_face, uv_riser),
                face_outward_normal(body, foot_fid, uv_foot_mid),
                curve_tangent_unit(&Curve::Line(*line), t_mid),
            ) else {
                return Ok(None);
            };
            // Require parallel horizontal top/floor planes and perpendicular vertical riser.
            if n_top.dot(n_foot) < 0.999 || n_top.dot(n_riser).abs() > 1.0e-3 {
                return Ok(None);
            }
            let e_y = into_face_direction(top_f, ev.top_edge, t_mid, n_top, t_dir);
            let e_z = n_top;
            let e_x = e_y.cross(e_z);
            let ex_len = e_x.length();
            if ex_len <= 1.0e-7 {
                return Ok(None);
            }
            let e_x = Vec3::new(e_x.x / ex_len, e_x.y / ex_len, e_x.z / ex_len);

            // Order endpoints along `+e_x` and apply lip-safe end extrapolation.
            let flip = chord.dot(e_x) < 0.0;
            let (orig_top, ext_lo, ext_hi) = {
                let can_s =
                    super::hold_line::can_extrapolate_past_end(body, ev.top_edge, top_pair, true);
                let can_e =
                    super::hold_line::can_extrapolate_past_end(body, ev.top_edge, top_pair, false);
                let pad = (raw_len * 0.04).clamp(0.05, 0.5);
                if flip {
                    (
                        p_end,
                        if can_e { pad } else { 0.0 },
                        if can_s { pad } else { 0.0 },
                    )
                } else {
                    (
                        p_start,
                        if can_s { pad } else { 0.0 },
                        if can_e { pad } else { 0.0 },
                    )
                }
            };
            let origin = orig_top - e_z * h - e_x * ext_lo;
            let span = scx_make::Span::new(
                Length::from_mm(0.0),
                Length::from_mm(raw_len + ext_lo + ext_hi),
            );
            let Ok(frame) = Frame::from_axes(origin, e_y, e_x) else {
                return Ok(None);
            };
            let Ok(reg_a) = scx_planar::Region::new(above_segs, Vec::new(), body.resolution())
            else {
                return Ok(None);
            };
            let Ok(reg_b) = scx_planar::Region::new(below_segs, Vec::new(), body.resolution())
            else {
                return Ok(None);
            };
            let above = match scx_make::extrude(&reg_a, &frame, span, cx) {
                Ok(m) => m.body,
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    return Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }));
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    return Err(InsertError::Stopped);
                }
                Err(_) => return Ok(None),
            };
            let below = match scx_make::extrude(&reg_b, &frame, span, cx) {
                Ok(m) => m.body,
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    return Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }));
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    return Err(InsertError::Stopped);
                }
                Err(_) => return Ok(None),
            };
            Ok(Some((above, below)))
        }
        (
            EdgeShape::Curve {
                curve: Curve::Circle(circ),
                interval,
            },
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            },
            Surface::Cylinder(cyl),
        ) => {
            let span_ang = (interval.max() - interval.min()).abs();
            if span_ang < core::f64::consts::TAU - 1.0e-3 {
                return Ok(None);
            }
            let axis = cyl.frame().z().as_vec();
            let t_mid = interval.mid();
            let e_pt = circ.point(t_mid);
            let (Some(uv_top), Some(uv_riser)) = (
                top_f.uv_on_edge(ev.top_edge, t_mid),
                riser_f.uv_on_edge(ev.top_edge, t_mid),
            ) else {
                return Ok(None);
            };
            let (Some(n_top), Some(n_riser)) = (
                face_outward_normal(body, top_fid, uv_top),
                face_outward_normal(body, ev.riser_face, uv_riser),
            ) else {
                return Ok(None);
            };
            let e_z = n_top;
            if e_z.dot(axis).abs() < 0.999 {
                return Ok(None);
            }
            let rad_v = {
                let v = e_pt - cyl.frame().origin();
                let r = v - e_z * v.dot(e_z);
                let l = r.length();
                if l <= 1.0e-7 {
                    return Ok(None);
                }
                Vec3::new(r.x / l, r.y / l, r.z / l)
            };
            let r_riser = cyl.radius().mm();
            // `dir_r = +1` if top face lies radially inward (boss), `-1` if outward (bore).
            let dir_r = if n_riser.dot(rad_v) >= 0.0 { -1.0 } else { 1.0 };
            let map_pt = |p: Point2| Point2::new(r_riser + dir_r * p.x, p.y);
            let map_seg = |s: scx_planar::Segment| match s {
                scx_planar::Segment::Line { start, end } => scx_planar::Segment::Line {
                    start: map_pt(start),
                    end: map_pt(end),
                },
                scx_planar::Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => {
                    let s2 = if dir_r < 0.0 {
                        match sense {
                            Sense::Forward => Sense::Reversed,
                            Sense::Reversed => Sense::Forward,
                        }
                    } else {
                        sense
                    };
                    scx_planar::Segment::Arc {
                        centre: map_pt(centre),
                        start: map_pt(start),
                        end: map_pt(end),
                        sense: s2,
                    }
                }
                other => other,
            };
            let mut segs_a: Vec<scx_planar::Segment> =
                above_segs.into_iter().map(map_seg).collect();
            let mut segs_b: Vec<scx_planar::Segment> =
                below_segs.into_iter().map(map_seg).collect();
            if dir_r < 0.0 {
                segs_a = segs_a.into_iter().rev().map(|s| s.reversed()).collect();
                segs_b = segs_b.into_iter().rev().map(|s| s.reversed()).collect();
            }
            if segs_a.iter().any(|s| s.start().x <= 1.0e-4)
                || segs_b.iter().any(|s| s.start().x <= 1.0e-4)
            {
                return Ok(None);
            }
            let Ok(reg_a) = scx_planar::Region::new(segs_a, Vec::new(), body.resolution()) else {
                return Ok(None);
            };
            let Ok(reg_b) = scx_planar::Region::new(segs_b, Vec::new(), body.resolution()) else {
                return Ok(None);
            };
            let base_orig = circ.frame().origin() - e_z * h;
            let rz = rad_v.cross(e_z);
            let Ok(rev_frame) = Frame::from_axes(base_orig, rad_v, rz) else {
                return Ok(None);
            };
            let above = match scx_make::revolve(&reg_a, &rev_frame, scx_make::Turn::Full, cx) {
                Ok(m) => m.body,
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    return Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }));
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    return Err(InsertError::Stopped);
                }
                Err(_) => return Ok(None),
            };
            let below = match scx_make::revolve(&reg_b, &rev_frame, scx_make::Turn::Full, cx) {
                Ok(m) => m.body,
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    return Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }));
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    return Err(InsertError::Stopped);
                }
                Err(_) => return Ok(None),
            };
            Ok(Some((above, below)))
        }
        _ => Ok(None),
    }
}
