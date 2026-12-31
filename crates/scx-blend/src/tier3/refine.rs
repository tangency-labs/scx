// Written for solidcorex. Apache-2.0.
//! Deterministic CPU exact `f64` Newton refinement over canonicalized broadphase
//! [`CandidateSitePair`] records (`§3`, `§5.3` rule 4).
//!
//! Consumes candidates strictly after [`scx_algo::spatial::canonicalize_candidates`] so
//! every floating-point refinement executes in identical order regardless of thread count
//! or future GPU warp scheduling.

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::spatial::{CandidateSitePair, SiteRole};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

use crate::{BlendAsk, InsertError};

use super::{
    footprint::FootprintRange,
    gear1::{
        Gear1Flag, SMOOTH_G1_ANGLE_RAD, SelectedEdgeInfo, curve_tangent_unit,
        edge_dihedral_and_convexity, estimate_edge_to_edge_distance, face_outward_normal,
        into_face_direction, is_smooth_seam, project_point_onto_surface_fast, sample_edge_points,
    },
    snapshot::{SiteEntity, Tier3Scene},
};

/// One exact `f64` station of a Mode B (`Edge-Face`) hold-line rolling ball.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoldLineStation {
    /// Parameter along the 1D cliff edge curve.
    pub cliff_param: f64,
    /// Contact point on the 1D sharp cliff edge.
    pub cliff_point: Point3,
    /// Tangent foot UV on the kept support face.
    pub kept_uv: Point2,
    /// Tangent foot 3D point on the kept support face.
    pub kept_point: Point3,
    /// Outward unit normal of the kept support face at `kept_uv`.
    pub kept_normal: Vec3,
    /// Rolling-ball center `c`.
    pub center: Point3,
    /// Effective rolling-ball radius realized at this station.
    pub effective_r: f64,
    /// Corresponding point on the original selected blend edge (for wedge construction).
    pub edge_point: Point3,
}

/// Confirmed smooth ($G^1$) micro-sliver absorption event (`D4`, Milestone 1).
#[derive(Debug, Clone, PartialEq)]
pub struct SmoothSliverEvent {
    /// Selected blend edge whose rail rolls across the smooth seam(s).
    pub blend_edge: EdgeId,
    /// Ordered chain of narrow smooth ($G^1$) sliver faces consumed before reaching `target_face`.
    pub consumed_slivers: Vec<FaceId>,
    /// Final smooth continuation face that carries the surviving contact rail.
    pub target_face: FaceId,
}

/// Confirmed zero-width collapsed face event (`D5` + ruling `D190`: width `< Document::resolution()`).
#[derive(Debug, Clone, PartialEq)]
pub struct CollapsedFaceEvent {
    /// Selected blend edge that collapses the face.
    pub blend_edge: EdgeId,
    /// Narrow support/rim face whose remaining width everywhere is `< Document::resolution()`.
    pub consumed_face: FaceId,
    /// Surviving outer boundary edge to which the blend stitches.
    pub surviving_boundary_edge: EdgeId,
    /// Maximum remaining strip width measured across the span (`< eps_res`).
    pub max_remaining_width: f64,
}

/// Confirmed Mode B sharp cliff-edge hold-line event (`D4`, Milestone 2).
#[derive(Debug, Clone, PartialEq)]
pub struct CliffHoldLineEvent {
    /// Selected blend edge on the input body.
    pub blend_edge: EdgeId,
    /// Originating ask index.
    pub ask_index: usize,
    /// Support face on which the rolling ball stays tangent.
    pub kept_face: FaceId,
    /// Narrow support face whose far edge is the sharp cliff hold-line.
    pub cliff_face: FaceId,
    /// Unselected sharp 1D boundary edge acting as the hold-line barrier.
    pub cliff_edge: EdgeId,
    /// Whether `cliff_edge` itself is a convex outer drop-off (`true`) or a concave wall-foot
    /// (`false`, e.g. a rising step riser subject to `WallFoot::CutUnder`).
    pub cliff_edge_is_convex: bool,
    /// Whether the blend is convex (`true`) or concave (`false`).
    pub is_convex: bool,
    /// Requested blend radius (nominal).
    pub requested_r: f64,
    /// Minimum realized effective radius across the solved hold-line stations.
    pub min_effective_r: f64,
    /// Whether `cliff_face` collapsed strictly below `Document::resolution()` (D190).
    pub cliff_face_collapsed: bool,
    /// Refined exact `f64` hold-line rolling-ball stations along the span.
    pub stations: Vec<HoldLineStation>,
}

/// Confirmed swallowtail curvature-fold event (Milestone 2).
#[derive(Debug, Clone, PartialEq)]
pub struct SwallowtailEvent {
    /// Selected blend edge exhibiting a rolling-ball fold.
    pub blend_edge: EdgeId,
    /// Support face whose curvature folds tighter than `R_eff`.
    pub face: FaceId,
    /// Minimum curvature radius encountered along the run.
    pub min_curvature_radius: f64,
    /// Maximum effective blend radius `R_eff`.
    pub requested_r: f64,
}

/// Confirmed head-on colliding selected blends across a narrow rib or saddle (`D6`, Milestone 3).
#[derive(Debug, Clone, PartialEq)]
pub struct CollidingRibEvent {
    /// First colliding selected edge (`edge_a < edge_b`).
    pub edge_a: EdgeId,
    /// Second colliding selected edge.
    pub edge_b: EdgeId,
    /// Narrow middle face between `edge_a` and `edge_b` that is consumed.
    pub consumed_face: FaceId,
    /// Whether both colliding edges are convex (`true`) or concave (`false`).
    pub is_convex: bool,
    /// Measured face width between `edge_a` and `edge_b`.
    pub face_width: f64,
    /// Combined setback reach of both blends across `consumed_face`.
    pub combined_reach: f64,
    /// Seed points from canonical oracle cells where the two blend envelopes collide.
    pub seed_points: Vec<Point3>,
}

/// Confirmed opposite-convexity colliding step-pair event: convex top edge and concave foot
/// edge sharing a narrow riser face with `r_top + r_foot > riser_height` (`low_step_pairs`).
#[derive(Debug, Clone, PartialEq)]
pub struct LowStepPairEvent {
    /// Convex top edge of the step.
    pub top_edge: EdgeId,
    /// Originating ask index for `top_edge`.
    pub top_ask: usize,
    /// Concave foot edge of the step.
    pub foot_edge: EdgeId,
    /// Originating ask index for `foot_edge`.
    pub foot_ask: usize,
    /// Shared narrow riser face consumed by the tangent S-curve join.
    pub riser_face: FaceId,
    /// Measured riser height between `top_edge` and `foot_edge`.
    pub riser_height: f64,
}

/// Confirmed non-local foreign boss/wall obstruction event (`§4.1` role 5).
#[derive(Debug, Clone, PartialEq)]
pub struct ForeignObstructionEvent {
    /// Selected blend edge whose envelope reaches the foreign face.
    pub blend_edge: EdgeId,
    /// Non-incident foreign obstacle face.
    pub obstacle_face: FaceId,
    /// Minimum exact distance measured from the blend spine/ball to `obstacle_face`.
    pub clearance: f64,
}

/// Complete deterministic set of refined Tier-3 events produced from a [`Tier3Scene`] and
/// canonicalized oracle candidates.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RefinedPlan {
    /// Multi-hop smooth ($G^1$) micro-sliver absorptions.
    pub smooth_slivers: Vec<SmoothSliverEvent>,
    /// Zero-width collapsed faces (width `< Document::resolution()`, D190).
    pub collapsed_faces: Vec<CollapsedFaceEvent>,
    /// Mode B sharp cliff-edge hold-line clamps.
    pub cliff_hold_lines: Vec<CliffHoldLineEvent>,
    /// Curvature-fold / swallowtail detections.
    pub swallowtails: Vec<SwallowtailEvent>,
    /// Head-on colliding selected blends across narrow ribs/saddles (same convexity).
    pub colliding_ribs: Vec<CollidingRibEvent>,
    /// Opposite-convexity colliding step pairs (convex top + concave foot on a low riser).
    pub low_step_pairs: Vec<LowStepPairEvent>,
    /// Exact-verified non-local foreign face obstructions.
    pub foreign_obstructions: Vec<ForeignObstructionEvent>,
}

impl RefinedPlan {
    /// Whether exact CPU refinement confirmed at least one Tier-3 overflow/collision event.
    #[must_use]
    pub fn has_events(&self) -> bool {
        !self.smooth_slivers.is_empty()
            || !self.collapsed_faces.is_empty()
            || !self.cliff_hold_lines.is_empty()
            || !self.swallowtails.is_empty()
            || !self.colliding_ribs.is_empty()
            || !self.low_step_pairs.is_empty()
            || !self.foreign_obstructions.is_empty()
    }
}

/// Refine canonicalized broadphase `candidates` on the exact `f64` B-Rep surfaces and curves.
///
/// # Errors
///
/// Returns [`InsertError::Exhausted`] if `budget` runs out or [`InsertError::Stopped`] if
/// `stop` is triggered.
pub fn refine_candidates(
    body: &Brep,
    asks: &[BlendAsk],
    scene: &Tier3Scene,
    gear1_flags: &[Gear1Flag],
    candidates: &[CandidateSitePair],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RefinedPlan, InsertError> {
    let res = body.resolution().zone().mm();
    let mut plan = RefinedPlan::default();

    // Index selected edges by EdgeId and by primary support FaceId.
    let mut edge_by_id: BTreeMap<EdgeId, SelectedEdgeInfo> = BTreeMap::new();
    let mut face_to_edges: BTreeMap<FaceId, Vec<SelectedEdgeInfo>> = BTreeMap::new();
    for &info in &scene.selected_edges {
        edge_by_id.insert(info.edge, info);
        face_to_edges.entry(info.faces[0]).or_default().push(info);
        face_to_edges.entry(info.faces[1]).or_default().push(info);
    }

    // Group oracle seed boxes by canonical `(site_a, site_b)` pair.
    let mut pair_seeds: BTreeMap<(u32, u32), Vec<Point3>> = BTreeMap::new();
    for cand in candidates {
        let p = Point3::new(
            f64::from(cand.box_center[0]),
            f64::from(cand.box_center[1]),
            f64::from(cand.box_center[2]),
        );
        pair_seeds
            .entry((cand.site_a, cand.site_b))
            .or_default()
            .push(p);
    }

    // 1. Refine Smooth G1 micro-sliver chains (`SmoothGroup`s with non-empty continuations).
    let mut recorded_sliver_edges: BTreeSet<(EdgeId, FaceId)> = BTreeSet::new();
    for group in &scene.smooth_groups {
        stop.check().map_err(|_| InsertError::Stopped)?;
        if group.continuations.is_empty() {
            continue;
        }
        let Some(&info) = edge_by_id.get(&group.blend_edge) else {
            continue;
        };
        budget.charge(4).map_err(InsertError::Exhausted)?;

        // Walk the ordered BFS smooth continuation chain: accumulate every sliver face whose
        // width across the rail is smaller than the remaining setback reach (strictly `< res`
        // left over per D190).
        let mut remaining_reach = info.footprint.setback_reach;
        let mut prev_edge = group.blend_edge;
        let mut prev_face = group.primary_face;
        let mut consumed: Vec<FaceId> = Vec::new();
        let mut target_face: Option<FaceId> = None;

        for &(cont_face, seam_edge) in &group.continuations {
            let strip_w = estimate_edge_to_edge_distance(body, prev_edge, seam_edge);
            if strip_w - remaining_reach < res {
                consumed.push(prev_face);
                remaining_reach = (remaining_reach - strip_w).max(0.0);
                prev_edge = seam_edge;
                prev_face = cont_face;
                target_face = Some(cont_face);
            } else {
                break;
            }
        }

        if let Some(target) = target_face
            && !consumed.is_empty()
            && recorded_sliver_edges.insert((group.blend_edge, target))
        {
            plan.smooth_slivers.push(SmoothSliverEvent {
                blend_edge: group.blend_edge,
                consumed_slivers: consumed,
                target_face: target,
            });
        }
    }

    // 2. Refine colliding selected blends across narrow ribs/saddles (D6).
    let mut seen_ribs: BTreeSet<(EdgeId, EdgeId, FaceId)> = BTreeSet::new();
    for flag in gear1_flags {
        if let Gear1Flag::CompetingBlendCollision {
            edge_a,
            edge_b,
            shared_face,
            combined_reach,
            face_width,
        } = *flag
        {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(8).map_err(InsertError::Exhausted)?;
            if !seen_ribs.insert((edge_a, edge_b, shared_face)) {
                continue;
            }
            let (Some(&ia), Some(&ib)) = (edge_by_id.get(&edge_a), edge_by_id.get(&edge_b)) else {
                continue;
            };
            // Exact tangent full-rounds (e.g. `2 * r == wall_width` on `tube_on_leg` or
            // `cylinder_out_of_nowhere`) are handled cleanly by the core tangent-join engine;
            // only strictly overlapping competing blends (`combined_reach > face_width + 10*res`)
            // form a head-on collision.
            if combined_reach <= face_width + 10.0 * res {
                continue;
            }
            // Confirm the two edges actually march head-on toward each other across `shared_face`
            // (filtering out perpendicular/adjacent edges of a closed tangent outline separated by
            // a small corner arc, such as `acid_5_far_box`).
            let edge_into_mid = |eid: EdgeId| -> Option<Vec3> {
                let fv = body.face(shared_face)?;
                let ev = body.edge(eid)?;
                let EdgeShape::Curve { curve, interval } = ev.shape() else {
                    return None;
                };
                let t_mid = 0.5 * (interval.min() + interval.max());
                let uv = fv.uv_on_edge(eid, t_mid)?;
                let n_out = face_outward_normal(body, shared_face, uv)?;
                let t_unit = curve_tangent_unit(curve, t_mid)?;
                Some(into_face_direction(fv, eid, t_mid, n_out, t_unit))
            };
            let (Some(into_a), Some(into_b)) = (edge_into_mid(edge_a), edge_into_mid(edge_b))
            else {
                continue;
            };
            if into_a.dot(into_b) > -0.25 {
                continue;
            }
            if ia.is_convex != ib.is_convex {
                let (top_info, foot_info) = if ia.is_convex { (ia, ib) } else { (ib, ia) };
                plan.low_step_pairs.push(LowStepPairEvent {
                    top_edge: top_info.edge,
                    top_ask: top_info.ask_index,
                    foot_edge: foot_info.edge,
                    foot_ask: foot_info.ask_index,
                    riser_face: shared_face,
                    riser_height: face_width,
                });
                continue;
            }
            // Collect any matching oracle seed points between the outer support faces of edge_a and edge_b.
            let outer_a = if ia.faces[0] == shared_face {
                ia.faces[1]
            } else {
                ia.faces[0]
            };
            let outer_b = if ib.faces[0] == shared_face {
                ib.faces[1]
            } else {
                ib.faces[0]
            };
            let mut seeds = Vec::new();
            if let (Some(&sa), Some(&sb)) = (
                scene.face_sites.get(&outer_a),
                scene.face_sites.get(&outer_b),
            ) {
                let key = (sa.min(sb), sa.max(sb));
                if let Some(pts) = pair_seeds.get(&key) {
                    seeds.extend(pts.iter().copied().take(16));
                }
            }
            plan.colliding_ribs.push(CollidingRibEvent {
                edge_a,
                edge_b,
                consumed_face: shared_face,
                is_convex: ia.is_convex,
                face_width,
                combined_reach,
                seed_points: seeds,
            });
        }
    }

    // 3. Refine Mode B Sharp Cliff Hold-Lines & D190 (< eps_res) Zero-Width Collapsed Faces.
    let mut rib_faces: BTreeSet<FaceId> = plan
        .colliding_ribs
        .iter()
        .map(|r| r.consumed_face)
        .collect();
    for step in &plan.low_step_pairs {
        rib_faces.insert(step.riser_face);
    }
    let sliver_faces: BTreeSet<FaceId> = plan
        .smooth_slivers
        .iter()
        .flat_map(|s| s.consumed_slivers.iter().copied())
        .collect();
    let mut seen_cliffs: BTreeSet<(EdgeId, EdgeId)> = BTreeSet::new();

    for group in &scene.smooth_groups {
        let Some(&info) = edge_by_id.get(&group.blend_edge) else {
            continue;
        };
        if rib_faces.contains(&group.primary_face) || sliver_faces.contains(&group.primary_face) {
            continue;
        }
        let kept_face = if info.faces[0] == group.primary_face {
            info.faces[1]
        } else {
            info.faces[0]
        };
        let Some(ask) = asks.get(info.ask_index) else {
            continue;
        };

        for &(cliff_edge, cliff_face) in &group.sharp_boundaries {
            stop.check().map_err(|_| InsertError::Stopped)?;
            if cliff_face != group.primary_face || !seen_cliffs.insert((info.edge, cliff_edge)) {
                continue;
            }
            if is_smooth_seam(body, cliff_edge, SMOOTH_G1_ANGLE_RAD) {
                continue;
            }

            // Use face-specific setback for asymmetric chamfers (so a short side that fits
            // never triggers a false cliff clamp because the other side has a larger distance).
            let face_reach = if let Some([d0, d1]) =
                super::hold_line::chamfer_setbacks(&ask.size, info.faces, info.dihedral_rad)
            {
                if cliff_face == info.faces[0] {
                    d0
                } else if cliff_face == info.faces[1] {
                    d1
                } else {
                    info.footprint.setback_reach
                }
            } else {
                info.footprint.setback_reach
            };

            // Verify `cliff_edge` genuinely opposes `info.edge` across its span (rejecting short
            // oblique corner bevels, filled-corner window cuts, or local notches).
            if !cliff_edge_opposes_blend_span(body, info.edge, cliff_edge, face_reach) {
                continue;
            }

            let face_width = estimate_edge_to_edge_distance(body, info.edge, cliff_edge);
            let remaining = face_width - face_reach;
            // D190: width `== eps_res` stays; only strictly `< eps_res` collapses or clamps.
            // Guard against normal/dihedral floating-point rounding (~64 ulp) so an exact
            // `Document::resolution()` strip is never falsely collapsed.
            let ulp_guard = 64.0 * f64::EPSILON * (1.0 + face_width.abs());
            if remaining + ulp_guard >= res {
                continue;
            }

            budget.charge(16).map_err(InsertError::Exhausted)?;

            // Check whether oracle also saw the `(kept_face, cliff_edge)` pair (or the rail
            // directly reached `cliff_edge` within `< res`).
            let is_exact_collapse = remaining.abs() + ulp_guard < res;
            if is_exact_collapse {
                plan.collapsed_faces.push(CollapsedFaceEvent {
                    blend_edge: info.edge,
                    consumed_face: cliff_face,
                    surviving_boundary_edge: cliff_edge,
                    max_remaining_width: remaining.max(0.0),
                });
            }

            // Solve exact f64 Mode B hold-line rolling-ball stations tangent to `kept_face`
            // and passing through `cliff_edge`.
            let stations = solve_hold_line_stations(body, ask, info, kept_face, cliff_edge, 9);
            if stations.len() >= 2 {
                let min_eff = stations
                    .iter()
                    .map(|s| s.effective_r)
                    .fold(f64::INFINITY, f64::min);
                let cliff_edge_is_convex = body.edge_face_pair(cliff_edge).is_some_and(|pair| {
                    let ordered = if pair[0] <= pair[1] {
                        pair
                    } else {
                        [pair[1], pair[0]]
                    };
                    edge_dihedral_and_convexity(body, cliff_edge, ordered).1
                });
                plan.cliff_hold_lines.push(CliffHoldLineEvent {
                    blend_edge: info.edge,
                    ask_index: info.ask_index,
                    kept_face,
                    cliff_face,
                    cliff_edge,
                    cliff_edge_is_convex,
                    is_convex: info.is_convex,
                    requested_r: info.footprint.r_eff_max,
                    min_effective_r: if min_eff.is_finite() {
                        min_eff
                    } else {
                        info.footprint.r_eff_min
                    },
                    cliff_face_collapsed: remaining < res,
                    stations,
                });
            } else if !is_exact_collapse && remaining < res {
                // Even if Newton couldn't solve a hold-line (e.g., degenerate height), record
                // the collapsed face event when width < eps_res.
                plan.collapsed_faces.push(CollapsedFaceEvent {
                    blend_edge: info.edge,
                    consumed_face: cliff_face,
                    surviving_boundary_edge: cliff_edge,
                    max_remaining_width: remaining.max(0.0),
                });
            }
        }
    }

    // 4. Carry forward confirmed curvature-fold (swallowtail) flags.
    let mut seen_folds: BTreeSet<(EdgeId, FaceId)> = BTreeSet::new();
    for flag in gear1_flags {
        if let Gear1Flag::CurvatureFold {
            edge,
            face,
            min_curvature_radius,
            requested_r,
        } = *flag
            && seen_folds.insert((edge, face))
        {
            plan.swallowtails.push(SwallowtailEvent {
                blend_edge: edge,
                face,
                min_curvature_radius,
                requested_r,
            });
        }
    }

    // 5. Verify ForeignObstacle candidate pairs from canonicalized oracle output on exact surfaces.
    let mut seen_obs: BTreeSet<(EdgeId, FaceId)> = BTreeSet::new();
    for (&(sa, sb), seeds) in &pair_seeds {
        stop.check().map_err(|_| InsertError::Stopped)?;
        let (Some(ma), Some(mb)) = (
            scene
                .snapshot
                .sites
                .get(usize::try_from(sa).unwrap_or(usize::MAX)),
            scene
                .snapshot
                .sites
                .get(usize::try_from(sb).unwrap_or(usize::MAX)),
        ) else {
            continue;
        };
        let (obs_site, sup_site) = match (ma.site_role(), mb.site_role()) {
            (
                Some(SiteRole::ForeignObstacle),
                Some(SiteRole::PrimarySupport | SiteRole::SmoothContinuation),
            ) => (sa, sb),
            (
                Some(SiteRole::PrimarySupport | SiteRole::SmoothContinuation),
                Some(SiteRole::ForeignObstacle),
            ) => (sb, sa),
            _ => continue,
        };
        let (Some(SiteEntity::Face(obs_face)), Some(SiteEntity::Face(sup_face))) = (
            scene
                .site_entities
                .get(usize::try_from(obs_site).unwrap_or(usize::MAX)),
            scene
                .site_entities
                .get(usize::try_from(sup_site).unwrap_or(usize::MAX)),
        ) else {
            continue;
        };
        let Some(edges_on_sup) = face_to_edges.get(sup_face) else {
            continue;
        };
        for &info in edges_on_sup {
            if !seen_obs.insert((info.edge, *obs_face)) {
                continue;
            }
            budget.charge(4).map_err(InsertError::Exhausted)?;
            let reach = info.footprint.r_eff_max.max(info.footprint.setback_reach);
            if let Some(clearance) = verify_obstacle_clearance(body, info, *obs_face, seeds)
                && clearance < reach - res
            {
                plan.foreign_obstructions.push(ForeignObstructionEvent {
                    blend_edge: info.edge,
                    obstacle_face: *obs_face,
                    clearance,
                });
            }
        }
    }

    Ok(plan)
}

/// Solve `n_stations` exact `f64` Mode B (`Edge-Face`) rolling-ball stations tangent to
/// `kept_face` and passing through the 1D sharp `cliff_edge`.
#[must_use]
pub fn solve_hold_line_stations(
    body: &Brep,
    ask: &BlendAsk,
    info: SelectedEdgeInfo,
    kept_face_id: FaceId,
    cliff_edge_id: EdgeId,
    n_stations: usize,
) -> Vec<HoldLineStation> {
    let (Some(kept_face), Some(cliff_edge), Some(blend_edge)) = (
        body.face(kept_face_id),
        body.edge(cliff_edge_id),
        body.edge(info.edge),
    ) else {
        return Vec::new();
    };
    let EdgeShape::Curve {
        curve: cliff_curve,
        interval: cliff_ivl,
    } = cliff_edge.shape()
    else {
        return Vec::new();
    };
    let EdgeShape::Curve {
        curve: blend_curve,
        interval: blend_ivl,
    } = blend_edge.shape()
    else {
        return Vec::new();
    };

    let b0 = blend_curve.point(blend_ivl.min());
    let b1 = blend_curve.point(blend_ivl.max());
    let c0 = cliff_curve.point(cliff_ivl.min());
    let c1 = cliff_curve.point(cliff_ivl.max());
    let is_closed = (b0 - b1).length() <= 1.0e-5 && (c0 - c1).length() <= 1.0e-5;
    let cliff_span = cliff_ivl.max() - cliff_ivl.min();

    // Align cliff curve start parameter and direction with blend_edge so stations pair 1:1
    // even when a closed cylinder/disc seam lies at an arbitrary azimuth (AGENTS.md).
    let (cliff_offset_tau, flip_cliff) = if is_closed && cliff_span.abs() > 1.0e-12 {
        let mut best_tau = 0.0_f64;
        let mut best_dist = f64::INFINITY;
        let probes = 64_u32;
        for j in 0..probes {
            let tau = f64::from(j) / f64::from(probes);
            let p = cliff_curve.point(cliff_ivl.min() + tau * cliff_span);
            let d = (p - b0).length();
            if d < best_dist {
                best_dist = d;
                best_tau = tau;
            }
        }
        let t_b0 = curve_tangent_unit(blend_curve, blend_ivl.min());
        let t_c0 = curve_tangent_unit(cliff_curve, cliff_ivl.min() + best_tau * cliff_span);
        let flip = match (t_b0, t_c0) {
            (Some(tb), Some(tc)) => tb.dot(tc) < 0.0,
            _ => false,
        };
        (best_tau, flip)
    } else {
        let flip =
            (c0 - b0).length() + (c1 - b1).length() > (c1 - b0).length() + (c0 - b1).length();
        (0.0, flip)
    };

    let count = if is_closed {
        n_stations.max(25)
    } else {
        n_stations.max(2)
    };
    let denom = f64::from(u32::try_from(count - 1).unwrap_or(1));
    let mut stations = Vec::with_capacity(count);

    for k in 0..count {
        let tau = f64::from(u32::try_from(k).unwrap_or(0)) / denom;
        let t_blend = blend_ivl.min() + tau * (blend_ivl.max() - blend_ivl.min());
        let tau_cliff = if is_closed {
            let raw = if flip_cliff {
                cliff_offset_tau - tau
            } else {
                cliff_offset_tau + tau
            };
            raw.rem_euclid(1.0)
        } else if flip_cliff {
            1.0 - tau
        } else {
            tau
        };
        let t_cliff = cliff_ivl.min() + tau_cliff * cliff_span;

        let e_pt = blend_curve.point(t_blend);
        let q_pt = cliff_curve.point(t_cliff);
        let r_target = FootprintRange::evaluate_at(ask, tau, info.dihedral_rad);

        let Some(uv_edge) = kept_face.uv_on_edge(info.edge, t_blend) else {
            continue;
        };
        let Some(n_edge) = face_outward_normal(body, kept_face_id, uv_edge) else {
            continue;
        };
        let Some(t_edge) = curve_tangent_unit(blend_curve, t_blend) else {
            continue;
        };
        let into = into_face_direction(kept_face, info.edge, t_blend, n_edge, t_edge);
        let t_cliff_unit = curve_tangent_unit(cliff_curve, t_cliff).unwrap_or(t_edge);

        // At open-edge endpoints (k == 0 or k == count - 1), provide a small inward tangent nudge
        // for `contains_uv` boundary verification so 1e-15 floating-point rounding on rotated trim
        // boundaries never drops an endpoint station (Repro 1: turned wall along (0.8, 0.6)).
        let end_inward = if is_closed {
            None
        } else if k == 0 {
            Some(t_edge)
        } else if k + 1 == count {
            Some(Vec3::new(-t_edge.x, -t_edge.y, -t_edge.z))
        } else {
            None
        };

        if let Some(st) = solve_single_hold_line_station(
            body,
            kept_face_id,
            kept_face.surface(),
            uv_edge,
            e_pt,
            into,
            q_pt,
            t_cliff,
            t_cliff_unit,
            end_inward,
            info.is_convex,
            r_target,
        ) {
            stations.push(st);
        } else if !is_closed && (k == 0 || k + 1 == count) {
            // Never silently return a truncated open-edge blend missing either endpoint span.
            return Vec::new();
        }
    }

    stations
}

/// Damped `f64` Newton solver for a single Mode B (`Edge-Face`) hold-line rolling-ball station:
/// finds `uv` on `kept_surf` such that the rolling ball tangent to `kept_surf` at `p = S(uv)`
/// (inward normal `m = side_sign * n_out(uv)`) passes through `q_pt` with:
/// 1. `(q_pt - p) · t_cliff_unit = 0` (station perpendicularity)
/// 2. `r(uv) = |q_pt - p|^2 / (2 * (q_pt - p) · m) = r_target` (requested rolling radius)
#[allow(clippy::too_many_arguments)]
fn solve_single_hold_line_station(
    body: &Brep,
    kept_face_id: FaceId,
    kept_surf: &Surface,
    uv_edge: Point2,
    e_pt: Point3,
    into_dir: Vec3,
    q_pt: Point3,
    cliff_param: f64,
    t_cliff_unit: Vec3,
    end_inward: Option<Vec3>,
    is_convex: bool,
    r_target: f64,
) -> Option<HoldLineStation> {
    if !r_target.is_finite() || r_target <= 1.0e-9 {
        return None;
    }
    let side_sign = if is_convex { -1.0 } else { 1.0 };
    let n0 = face_outward_normal(body, kept_face_id, uv_edge)?;
    let m0 = Vec3::new(n0.x * side_sign, n0.y * side_sign, n0.z * side_sign);

    // Closed-form initial seed on the tangent plane at `e_pt`:
    // height of `q_pt` along ball inward normal `m0`.
    let dq0 = q_pt - e_pt;
    let h0 = dq0.dot(m0);
    if h0 <= 1.0e-9 {
        return None;
    }
    // Effective target radius must be strictly larger than `h0 / 2` for a real sphere through `q_pt`.
    let r_use = if 2.0 * r_target > h0 + 1.0e-9 {
        r_target
    } else {
        0.5 * h0 * 1.05
    };
    let d_along = (2.0 * r_use * h0 - h0 * h0).max(0.0).sqrt();
    // Project `q_pt` onto the tangent plane and step along `into_dir` by `d_along`.
    let q_proj = q_pt - m0 * h0;
    let p_seed = q_proj + into_dir * d_along;
    let mut uv = project_point_onto_surface_fast(kept_surf, p_seed, uv_edge)?;

    // Damped 2D finite-difference Newton refinement on true `kept_surf(u, v)` to satisfy:
    //   f0(u, v) = (q_pt - S(u,v)) · t_cliff_unit = 0
    //   f1(u, v) = |q_pt - S(u,v)|^2 - 2 * r_use * ((q_pt - S(u,v)) · m(u,v)) = 0
    let residual = |pt_uv: Point2| -> Option<[f64; 2]> {
        let p = kept_surf.point(pt_uv);
        let n = face_outward_normal(body, kept_face_id, pt_uv)?;
        let m = Vec3::new(n.x * side_sign, n.y * side_sign, n.z * side_sign);
        let dq = q_pt - p;
        let f0 = dq.dot(t_cliff_unit);
        let f1 = dq.dot(dq) - 2.0 * r_use * dq.dot(m);
        Some([f0, f1])
    };

    let eps_fd = 1.0e-7;
    for _ in 0..16 {
        let Some([f0, f1]) = residual(uv) else {
            break;
        };
        if f0.abs() <= 1.0e-11 && f1.abs() <= 1.0e-10 * r_use.max(1.0) {
            break;
        }
        let Some([fu0, fu1]) = residual(Point2::new(uv.x + eps_fd, uv.y)) else {
            break;
        };
        let Some([fv0, fv1]) = residual(Point2::new(uv.x, uv.y + eps_fd)) else {
            break;
        };
        let j00 = (fu0 - f0) / eps_fd;
        let j10 = (fu1 - f1) / eps_fd;
        let j01 = (fv0 - f0) / eps_fd;
        let j11 = (fv1 - f1) / eps_fd;
        let det = j00 * j11 - j01 * j10;
        if !det.is_finite() || det.abs() <= 1.0e-18 {
            break;
        }
        let du = -(j11 * f0 - j01 * f1) / det;
        let dv = -(-j10 * f0 + j00 * f1) / det;
        if !du.is_finite() || !dv.is_finite() {
            break;
        }
        // Backtracking line search to guarantee monotone residual reduction.
        let base_norm = f0 * f0 + f1 * f1;
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..6 {
            let cand = Point2::new(uv.x + alpha * du, uv.y + alpha * dv);
            if let Some([c0, c1]) = residual(cand)
                && c0 * c0 + c1 * c1 < base_norm
            {
                uv = cand;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    // Verify final foot is valid and compute exact center & realized radius.
    let kept_point = kept_surf.point(uv);
    let kept_normal = face_outward_normal(body, kept_face_id, uv)?;
    let m = Vec3::new(
        kept_normal.x * side_sign,
        kept_normal.y * side_sign,
        kept_normal.z * side_sign,
    );
    let dq = q_pt - kept_point;
    let denom = 2.0 * dq.dot(m);
    if !denom.is_finite() || denom <= 1.0e-12 {
        return None;
    }
    let effective_r = dq.dot(dq) / denom;
    if !effective_r.is_finite() || effective_r <= 1.0e-9 {
        return None;
    }
    // Check that the foot stays on the valid side of the kept face (not outside its trim loop).
    // On open-edge endpoints (`end_inward == Some(dir)`), allow a tiny inward tangent nudge so
    // rotated trim edges don't fail due to 1e-15 floating-point rounding right on the boundary.
    if let Some(face) = body.face(kept_face_id)
        && matches!(face.contains_uv(uv), Some(UvSide::Outside))
    {
        let rescued = end_inward.is_some_and(|dir| {
            let eps_in = body.resolution().zone().mm().max(1.0e-5) * 4.0;
            let p_in = kept_point + dir * eps_in;
            project_point_onto_surface_fast(kept_surf, p_in, uv)
                .is_some_and(|uv_in| !matches!(face.contains_uv(uv_in), Some(UvSide::Outside)))
        });
        if !rescued {
            return None;
        }
    }
    let center = kept_point + m * effective_r;

    Some(HoldLineStation {
        cliff_param,
        cliff_point: q_pt,
        kept_uv: uv,
        kept_point,
        kept_normal,
        center,
        effective_r,
        edge_point: e_pt,
    })
}

fn verify_obstacle_clearance(
    body: &Brep,
    info: SelectedEdgeInfo,
    obstacle_face: FaceId,
    seeds: &[Point3],
) -> Option<f64> {
    let obs = body.face(obstacle_face)?;
    let ev = body.edge(info.edge)?;
    let uv_box = obs.uv_box()?;
    let surf = obs.surface();
    let edge_pts = sample_edge_points(body, info.edge, 13);
    if edge_pts.is_empty() {
        return None;
    }

    let u_lo = uv_box.min().x;
    let u_hi = uv_box.max().x;
    let v_lo = uv_box.min().y;
    let v_hi = uv_box.max().y;
    let mid_uv = Point2::new(0.5 * (u_lo + u_hi), 0.5 * (v_lo + v_hi));

    let mut best = f64::INFINITY;
    for &ep in &edge_pts {
        if let Some(uv) = project_point_onto_surface_fast(surf, ep, mid_uv) {
            if matches!(obs.contains_uv(uv), Some(UvSide::Outside)) {
                // On tapered/tilted obstacles (e.g. cones), perpendicular projection from the
                // blend edge can land slightly past `v_lo`/`v_hi`; clamp to the trim box as well.
                let clamped = Point2::new(uv.x.clamp(u_lo, u_hi), uv.y.clamp(v_lo, v_hi));
                if !matches!(obs.contains_uv(clamped), Some(UvSide::Outside)) {
                    let fp = surf.point(clamped);
                    let d = (ep - fp).length();
                    if d < best {
                        best = d;
                    }
                }
            } else {
                let fp = surf.point(uv);
                let d = (ep - fp).length();
                if d < best {
                    best = d;
                }
            }
        }
    }

    // Also project sample points on `obstacle_face` (8x3 UV grid covering all octants of
    // periodic cylinders/cones/spheres/tori, plus all boundary trim edges such as cone/post
    // footprints) onto the blend edge curve so obstacles are detected regardless of seam angle.
    if let EdgeShape::Curve { curve, interval } = ev.shape() {
        let mut obs_pts: Vec<Point3> = Vec::with_capacity(48);
        for iu in 0..8_u32 {
            let tu = f64::from(iu) / 8.0;
            let u = u_lo + tu * (u_hi - u_lo);
            for iv in 0..3_u32 {
                let tv = f64::from(iv) * 0.5;
                let v = v_lo + tv * (v_hi - v_lo);
                let uv = Point2::new(u, v);
                if !matches!(obs.contains_uv(uv), Some(UvSide::Outside)) {
                    obs_pts.push(surf.point(uv));
                }
            }
        }
        for lp in obs.loops() {
            for edge_use in lp.uses() {
                if let EdgeShape::Curve {
                    curve: bc,
                    interval: bi,
                } = edge_use.edge().shape()
                {
                    let b0 = bi.min();
                    let bspan = bi.max() - b0;
                    for k in 0..8_u32 {
                        let t = b0 + bspan * (f64::from(k) / 8.0);
                        obs_pts.push(bc.point(t));
                    }
                }
            }
        }
        for p in obs_pts {
            let closest_pt = if let scx_curve::Curve::Line(line) = curve {
                let dir = line.direction();
                let d2 = dir.length_squared();
                let t = if d2 > 1.0e-18 {
                    ((p - line.origin()).dot(dir) / d2).clamp(interval.min(), interval.max())
                } else {
                    interval.min()
                };
                line.point(t)
            } else {
                // Nearest of sampled edge points.
                let Some(&first_ep) = edge_pts.first() else {
                    continue;
                };
                let mut best_p = first_ep;
                let mut best_d2 = f64::INFINITY;
                for &ep in &edge_pts {
                    let d2 = (p - ep).length_squared();
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_p = ep;
                    }
                }
                best_p
            };
            let d = (p - closest_pt).length();
            if d < best {
                best = d;
            }
        }
    }

    for &sp in seeds.iter().take(4) {
        if let Some(uv) = project_point_onto_surface_fast(surf, sp, mid_uv)
            && !matches!(obs.contains_uv(uv), Some(UvSide::Outside))
        {
            let fp = surf.point(uv);
            let d = (sp - fp).length();
            if d < best {
                best = d;
            }
        }
    }
    best.is_finite().then_some(best)
}

/// Verify that `cliff_edge` genuinely opposes `blend_edge` across its span rather than being a
/// short oblique corner bevel, inner-loop island, or local notch.
fn cliff_edge_opposes_blend_span(
    body: &Brep,
    blend_edge: EdgeId,
    cliff_edge: EdgeId,
    reach: f64,
) -> bool {
    let (Some(be), Some(ce)) = (body.edge(blend_edge), body.edge(cliff_edge)) else {
        return false;
    };
    let (
        EdgeShape::Curve {
            curve: bc,
            interval: bi,
        },
        EdgeShape::Curve {
            curve: cc,
            interval: ci,
        },
    ) = (be.shape(), ce.shape())
    else {
        return false;
    };

    let b0 = bc.point(bi.min());
    let b1 = bc.point(bi.max());
    let c0 = cc.point(ci.min());
    let c1 = cc.point(ci.max());
    let b_closed = (b0 - b1).length() <= 1.0e-5;
    let c_closed = (c0 - c1).length() <= 1.0e-5;

    // A closed island loop is never a cliff for an open blend edge, nor vice versa.
    if b_closed != c_closed {
        return false;
    }
    if b_closed {
        // Closed loops (boss/bore/disc rims): check that cliff loop stays within reasonable
        // distance around the whole perimeter (rejecting small distant holes on a disc).
        if let (scx_curve::Curve::Circle(c_b), scx_curve::Curve::Circle(c_c)) = (bc, cc) {
            let center_dist = (c_b.frame().origin() - c_c.frame().origin()).length();
            let rad_diff = (c_b.radius().mm() - c_c.radius().mm()).abs();
            return (center_dist + rad_diff) <= reach * 2.5 + 1.0;
        }
        let b_mid = bc.point(bi.mid());
        let c_pts = sample_edge_points(body, cliff_edge, 32);
        if c_pts.is_empty() {
            return false;
        }
        let min_d = c_pts
            .iter()
            .map(|&p| (p - b_mid).length())
            .fold(f64::INFINITY, f64::min);
        return min_d <= reach * 2.5 + 1.0;
    }

    // Open edges: require tangents at midpoints to be roughly aligned (not perpendicular end cuts)
    // and cliff chord projection along blend chord to cover most of the blend edge's span.
    let chord_b = b1 - b0;
    let len_b = chord_b.length();
    let chord_c = c1 - c0;
    let len_c = chord_c.length();
    if len_b <= 1.0e-7 || len_c <= 1.0e-7 {
        return false;
    }
    let dir_b = Vec3::new(chord_b.x / len_b, chord_b.y / len_b, chord_b.z / len_b);
    let dir_c = Vec3::new(chord_c.x / len_c, chord_c.y / len_c, chord_c.z / len_c);
    if dir_b.dot(dir_c).abs() < 0.5 {
        return false;
    }

    // Project cliff endpoints onto blend chord axis and verify span overlap >= 50% of blend span
    // (allowing angled/leaning side walls where the far edge is shorter or longer than the near edge).
    let s0 = (c0 - b0).dot(dir_b);
    let s1 = (c1 - b0).dot(dir_b);
    let c_lo = s0.min(s1);
    let c_hi = s0.max(s1);
    let overlap = (c_hi.min(len_b) - c_lo.max(0.0)).max(0.0);
    overlap >= 0.5 * len_b || len_b <= reach * 2.0
}
