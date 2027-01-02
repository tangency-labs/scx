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
    gear1::{
        Gear1Flag, SMOOTH_G1_ANGLE_RAD, SelectedEdgeInfo, UnreadReason, coaxial_plane_sphere_roll,
        curve_tangent_unit, edge_dihedral_and_convexity, edge_to_edge_lower_bound,
        estimate_edge_to_edge_distance, face_outward_normal, into_face_direction, is_smooth_seam,
        point_to_segment_distance, project_point_onto_surface_fast, sample_edge_points,
        segment_to_segment_distance, shares_vertex, tangent_uv_step,
    },
    snapshot::{SiteEntity, SmoothStep, Tier3Scene},
};

/// Reason a confirmed sharp cliff edge could not produce a full Mode B hold-line station trace.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnsolvedCliffReason {
    /// Fewer than two valid rolling-ball stations converged along the cliff edge.
    NoConvergedStations,
    /// The cliff edge's convexity or dihedral angle could not be read without guessing.
    UnreadCliffConvexity,
}

/// Confirmed sharp cliff edge reached by a blend rail whose Mode B hold-line stations could not
/// be solved cleanly (recorded explicitly rather than misclassified as a zero-width collapse).
#[derive(Debug, Clone, PartialEq)]
pub struct UnsolvedCliffEvent {
    /// Selected blend edge reaching the cliff.
    pub blend_edge: EdgeId,
    /// Support face whose far sharp boundary was reached.
    pub cliff_face: FaceId,
    /// Unselected sharp boundary edge that could not be solved.
    pub cliff_edge: EdgeId,
    /// Measured lower-bound width across `cliff_face`.
    pub face_width: f64,
    /// Specific reason the hold-line could not be solved.
    pub reason: UnsolvedCliffReason,
}

/// Explicit record of a geometric fact that could not be read during Tier-3 spatial search.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UnreadFact {
    /// A selected or neighborhood edge had unreadable curve, convexity, dihedral, or bounds.
    Edge {
        /// Edge whose fact could not be read.
        edge: EdgeId,
        /// Reason the edge fact was unreadable.
        reason: UnreadReason,
    },
    /// A face had unreadable UV/3D bounds and could not be enclosed in the spatial snapshot.
    Face {
        /// Face whose bounds could not be read.
        face: FaceId,
        /// Reason the face bounds were unreadable.
        reason: UnreadReason,
    },
}

/// One exact `f64` station of a Mode B (`Edge-Face`) hold-line rolling ball.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoldLineStation {
    /// Parameter along the 1D cliff edge curve.
    pub cliff_param: f64,
    /// Contact point on the 1D sharp cliff edge.
    pub cliff_point: Point3,
    /// Tangent foot UV on the kept support face (clamped to the patch domain at an open-edge
    /// endpoint of a bounded planar NURBS patch when the normal plane extends slightly past the
    /// open end cap).
    pub kept_uv: Point2,
    /// Tangent foot 3D point on the kept support surface (or its exact tangent plane at an
    /// open-edge endpoint of a planar NURBS patch).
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

/// Confirmed exact full-round touch event where two opposing same-bend selected blends meet
/// tangentially across a shared face (`|combined_reach - face_width| <= 10 * res`, rule `F3`).
#[derive(Debug, Clone, PartialEq)]
pub struct FullRoundTouchEvent {
    /// First selected edge (`edge_a < edge_b`).
    pub edge_a: EdgeId,
    /// Second selected edge.
    pub edge_b: EdgeId,
    /// Shared face exactly consumed by the two tangent blends.
    pub consumed_face: FaceId,
    /// Whether both edges are convex (`true`) or concave (`false`).
    pub is_convex: bool,
    /// Measured face width between `edge_a` and `edge_b`.
    pub face_width: f64,
    /// Combined setback reach of both blends across `consumed_face`.
    pub combined_reach: f64,
}

/// Confirmed non-local foreign boss/wall obstruction event (`§4.1` role 5).
#[derive(Debug, Clone, PartialEq)]
pub struct ForeignObstructionEvent {
    /// Selected blend edge whose envelope reaches the foreign face.
    pub blend_edge: EdgeId,
    /// Non-incident foreign obstacle face.
    pub obstacle_face: FaceId,
    /// Verified witness-point Euclidean distance from `blend_edge` (including any outward-leaning
    /// end run-on extension) to a confirmed point on the trimmed `obstacle_face`.
    ///
    /// This is an upper bound (a witness distance to a found obstruction point): it is never less
    /// than the true minimum clearance, and may be larger even on flat walls (for example, a curved
    /// rim beside a flat wall). Callers must not compare it against a size as a certified lower
    /// bound.
    pub clearance: f64,
}

/// Summary outcome of exact Tier-3 refinement after Gear-1 escalation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PlanVerdict {
    /// Refinement proved the edge-band spatial neighborhood free of foreign obstacles, colliding
    /// strips, curvature folds, and support overflows.
    ///
    /// This verdict does not certify whether shared corner construction succeeds (for example
    /// high-valence `blend_corner` or variable-radius `blend_via_setback`), nor does it check
    /// minimum radius or model-resolution thresholds (`trace_size` / `blend_too_small`).
    #[default]
    ProvedClear,
    /// Refinement confirmed at least one concrete overflow, cliff, sliver, rib, or obstacle event.
    EventsFound,
    /// Escalation could not be proved clear or resolved into a concrete event (e.g. unread
    /// geometry, unsolved cliff, or unresolved Gear-1 boundary/foreign flag).
    Undecided,
}

/// Why an escalated Gear-1 flag remained undecided after exact Tier-3 refinement.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UndecidedReason {
    /// A Gear-1 boundary overflow flag was neither proved clear nor resolved into a cliff/sliver/rib event.
    UnresolvedBoundaryOverflow,
    /// A Gear-1 foreign-face interference flag could not be proved clear or confirmed obstructed.
    UnresolvedForeignInterference,
    /// A curved/NURBS obstacle had a lower bound inside blend reach without a confirmed closest point.
    UnverifiedObstacleBounds,
    /// The picked edge curves inward on a support face tighter than its face setback (`k * s > 1`).
    TightEdgeCurvature,
    /// A curved non-analytic support face could not be proved curvature-fold-free across the whole edge.
    UnprovedSupportFold,
    /// An outward-leaning curved/grazing edge end lacked a proved finite run-on bound.
    UnboundedEndExtension,
    /// Inward directions at the closest pair of points between two competing blend edges could not be read.
    UnreadCompetingBlendDirection,
    /// Dihedral angle varies along the edge without a proved whole-edge lower bound.
    UnprovedVariableDihedral,
    /// Curved edge's in-face geodesic curvature was not proved bounded over the whole edge.
    UnprovedEdgeCurvature,
    /// A support face curves toward the rolling ball in the cross-section without a proved
    /// closed-form reach bound (contact setback exceeds `r / tan(theta / 2)`).
    CurvedSupportReach,
    /// Two competing selected blends share a support face whose extended envelopes overlap
    /// without head-on opposing directions (e.g. perpendicular bands overlapping across a cut
    /// corner).
    OverlappingNonOpposingBands,
}

/// Explicit record of an escalated neighborhood that Tier-3 refinement could neither prove clear
/// nor resolve into a concrete geometric event.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UndecidedEvent {
    /// Selected blend edge involved.
    pub blend_edge: EdgeId,
    /// Optional face involved (support face or foreign obstacle face).
    pub face: Option<FaceId>,
    /// Optional boundary edge involved.
    pub boundary_edge: Option<EdgeId>,
    /// Why the neighborhood remained undecided.
    pub reason: UndecidedReason,
}

/// Complete deterministic set of refined Tier-3 events produced from a [`Tier3Scene`] and
/// canonicalized oracle candidates.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RefinedPlan {
    /// Summary outcome distinguishing proved-clear, concrete events, and undecided escalations.
    pub verdict: PlanVerdict,
    /// Multi-hop smooth ($G^1$) micro-sliver absorptions.
    pub smooth_slivers: Vec<SmoothSliverEvent>,
    /// Zero-width collapsed faces (width `< Document::resolution()`, D190).
    pub collapsed_faces: Vec<CollapsedFaceEvent>,
    /// Mode B sharp cliff-edge hold-line clamps.
    pub cliff_hold_lines: Vec<CliffHoldLineEvent>,
    /// Confirmed sharp cliffs whose Mode B hold-line could not be solved cleanly.
    pub unsolved_cliffs: Vec<UnsolvedCliffEvent>,
    /// Curvature-fold / swallowtail detections.
    pub swallowtails: Vec<SwallowtailEvent>,
    /// Head-on colliding selected blends across narrow ribs/saddles (same convexity).
    pub colliding_ribs: Vec<CollidingRibEvent>,
    /// Opposite-convexity colliding step pairs (convex top + concave foot on a low riser).
    pub low_step_pairs: Vec<LowStepPairEvent>,
    /// Exact full-round touches (`|combined_reach - face_width| <= 10 * res`, rule `F3`).
    pub full_round_touches: Vec<FullRoundTouchEvent>,
    /// Exact-verified non-local foreign face obstructions.
    pub foreign_obstructions: Vec<ForeignObstructionEvent>,
    /// Geometric facts that could not be read during Gear-1, snapshot, or refinement.
    pub unread_facts: Vec<UnreadFact>,
    /// Escalated Gear-1 flags that were neither proved clear nor resolved into concrete events.
    pub undecided: Vec<UndecidedEvent>,
}

impl RefinedPlan {
    /// Whether exact CPU refinement confirmed at least one Tier-3 overflow/collision/unread/undecided event.
    #[must_use]
    pub fn has_events(&self) -> bool {
        !self.smooth_slivers.is_empty()
            || !self.collapsed_faces.is_empty()
            || !self.cliff_hold_lines.is_empty()
            || !self.unsolved_cliffs.is_empty()
            || !self.swallowtails.is_empty()
            || !self.colliding_ribs.is_empty()
            || !self.low_step_pairs.is_empty()
            || !self.full_round_touches.is_empty()
            || !self.foreign_obstructions.is_empty()
            || !self.unread_facts.is_empty()
            || !self.undecided.is_empty()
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

    // Propagate any unread facts observed in Gear 1 or snapshot construction.
    for flag in gear1_flags {
        if let Gear1Flag::UnreadGeometry { edge, reason } = *flag {
            let fact = UnreadFact::Edge { edge, reason };
            if !plan.unread_facts.contains(&fact) {
                plan.unread_facts.push(fact);
            }
        }
    }
    for &fid in &scene.unread_faces {
        let fact = UnreadFact::Face {
            face: fid,
            reason: UnreadReason::MissingBounds,
        };
        if !plan.unread_facts.contains(&fact) {
            plan.unread_facts.push(fact);
        }
    }
    for &eid in &scene.unread_edges {
        let fact = UnreadFact::Edge {
            edge: eid,
            reason: UnreadReason::MissingBounds,
        };
        if !plan.unread_facts.contains(&fact) {
            plan.unread_facts.push(fact);
        }
    }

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

        // Walk the parent-preserving BFS smooth continuation graph: track remaining setback reach
        // per reached face starting from the face-specific setback of `group.primary_face` so
        // asymmetric chamfers and branching smooth regions never mix siblings' distances.
        let initial_reach = info
            .footprint
            .setback_for_face(group.primary_face, info.faces);
        let mut remaining_by_face: BTreeMap<FaceId, (EdgeId, f64)> = BTreeMap::new();
        remaining_by_face.insert(group.primary_face, (group.blend_edge, initial_reach));
        let mut consumed: Vec<FaceId> = Vec::new();
        let mut consumed_set: BTreeSet<FaceId> = BTreeSet::new();
        let mut target_face: Option<FaceId> = None;

        for &SmoothStep {
            from_face,
            seam_edge,
            to_face,
        } in &group.continuations
        {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(2).map_err(InsertError::Exhausted)?;
            let Some(&(prev_edge, remaining_reach)) = remaining_by_face.get(&from_face) else {
                continue;
            };
            // Smooth seams sharing an end vertex with `prev_edge` run *along* the chain (e.g.
            // rounded-corner neighbor cylinders) rather than across the support width.
            if shares_vertex(body, prev_edge, seam_edge) {
                continue;
            }
            let strip_w = estimate_edge_to_edge_distance(body, prev_edge, seam_edge);
            if strip_w - remaining_reach < res {
                if consumed_set.insert(from_face) {
                    consumed.push(from_face);
                }
                let next_reach = (remaining_reach - strip_w).max(0.0);
                remaining_by_face.insert(to_face, (seam_edge, next_reach));
                target_face = Some(to_face);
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
            // `cylinder_out_of_nowhere`) are recorded as `FullRoundTouchEvent` (`F3` rule)
            // while strictly overlapping competing blends (`combined_reach > face_width + 10*res`)
            // form a head-on collision (`F2` rule).
            let is_exact_full_round = combined_reach <= face_width + 10.0 * res;
            if is_exact_full_round && (face_width - combined_reach).abs() > 10.0 * res {
                continue;
            }
            // Confirm the two edges actually march head-on toward each other across `shared_face`
            // at their *closest* pair of points (seam-rotation invariant, e.g. a tube whose inner
            // and outer rim seams are turned 90° apart, while still filtering out perpendicular
            // edges separated by a small corner arc). If directions cannot be read, record an
            // explicit `UndecidedEvent` rather than silently dropping the collision flag.
            let Some((ta, tb, pa, pb)) =
                closest_point_pair_on_edges(body, edge_a, edge_b, budget, stop)?
            else {
                let ev = UndecidedEvent {
                    blend_edge: edge_a,
                    face: Some(shared_face),
                    boundary_edge: Some(edge_b),
                    reason: UndecidedReason::UnreadCompetingBlendDirection,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
                continue;
            };
            let edge_into_at = |eid: EdgeId, t: f64| -> Option<Vec3> {
                let fv = body.face(shared_face)?;
                let ev = body.edge(eid)?;
                let EdgeShape::Curve { curve, .. } = ev.shape() else {
                    return None;
                };
                let uv = fv.uv_on_edge(eid, t)?;
                let n_out = face_outward_normal(body, shared_face, uv)?;
                let t_unit = curve_tangent_unit(curve, t)?;
                Some(into_face_direction(fv, eid, t, n_out, t_unit))
            };
            let (Some(into_a), Some(into_b)) = (edge_into_at(edge_a, ta), edge_into_at(edge_b, tb))
            else {
                let ev = UndecidedEvent {
                    blend_edge: edge_a,
                    face: Some(shared_face),
                    boundary_edge: Some(edge_b),
                    reason: UndecidedReason::UnreadCompetingBlendDirection,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
                continue;
            };
            let sep = pb - pa;
            if into_a.dot(into_b) > -0.25 || sep.dot(into_a) < -res || (-sep).dot(into_b) < -res {
                // Non-opposing (e.g. perpendicular/skew) competing bands can still overlap on
                // `shared_face` (such as two edges beside a small cut corner); never drop the
                // collision flag into `ProvedClear`.
                let ev = UndecidedEvent {
                    blend_edge: edge_a,
                    face: Some(shared_face),
                    boundary_edge: Some(edge_b),
                    reason: UndecidedReason::OverlappingNonOpposingBands,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
                continue;
            }
            if is_exact_full_round {
                if ia.is_convex == ib.is_convex {
                    plan.full_round_touches.push(FullRoundTouchEvent {
                        edge_a,
                        edge_b,
                        consumed_face: shared_face,
                        is_convex: ia.is_convex,
                        face_width,
                        combined_reach,
                    });
                }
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
    for fr in &plan.full_round_touches {
        rib_faces.insert(fr.consumed_face);
    }
    let mut seen_cliffs: BTreeSet<(EdgeId, EdgeId)> = BTreeSet::new();

    for group in &scene.smooth_groups {
        let Some(&info) = edge_by_id.get(&group.blend_edge) else {
            continue;
        };
        if rib_faces.contains(&group.primary_face) {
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

            let face_reach = info.footprint.setback_for_face(cliff_face, info.faces);

            // Verify `cliff_edge` genuinely opposes `info.edge` across a non-trivial projected
            // sub-span (accepting multi-piece subdivided far edges while rejecting perpendicular
            // end cuts and closed/open mismatches).
            if !cliff_edge_opposes_blend_span(body, info.edge, cliff_edge, face_reach) {
                continue;
            }

            let shared_verts: Vec<Point3> = {
                let mut pts = Vec::with_capacity(2);
                if let (Some(be), Some(ce)) = (body.edge(info.edge), body.edge(cliff_edge)) {
                    let be_ends = be.ends();
                    let ce_ends = ce.ends();
                    for &v in &be_ends {
                        if (ce_ends[0] == v || ce_ends[1] == v)
                            && let Some(vp) = body.vertex(v).map(scx_brep::Vertex::point)
                        {
                            pts.push(vp);
                        }
                    }
                }
                pts
            };
            let shares_vertex = !shared_verts.is_empty();
            let (face_width, max_interior_width) = if shares_vertex {
                let Some((min_in, max_in)) =
                    interior_edge_to_edge_width(body, info.edge, cliff_edge, &shared_verts, res)
                else {
                    let ev = UndecidedEvent {
                        blend_edge: info.edge,
                        face: Some(cliff_face),
                        boundary_edge: Some(cliff_edge),
                        reason: UndecidedReason::UnresolvedBoundaryOverflow,
                    };
                    if !plan.undecided.contains(&ev) {
                        plan.undecided.push(ev);
                    }
                    continue;
                };
                (min_in, max_in)
            } else {
                let w = edge_to_edge_lower_bound(body, info.edge, cliff_edge)
                    .unwrap_or_else(|| estimate_edge_to_edge_distance(body, info.edge, cliff_edge));
                let max_w = max_span_edge_to_edge_width(body, info.edge, cliff_edge, budget, stop)?
                    .unwrap_or(w)
                    .max(w);
                (w, max_w)
            };
            let remaining = face_width - face_reach;
            let max_remaining = max_interior_width - face_reach;
            // D190: width `== eps_res` stays; only strictly `< eps_res` collapses or clamps.
            // Guard against normal/dihedral floating-point rounding (~64 ulp) so an exact
            // `Document::resolution()` strip is never falsely collapsed.
            let ulp_guard = 64.0 * f64::EPSILON * (1.0 + max_interior_width.abs());
            if remaining + ulp_guard >= res {
                continue;
            }

            budget.charge(16).map_err(InsertError::Exhausted)?;

            // D190 zero-width collapse: ONLY when the *entire* span collapses below
            // `Document::resolution()` (both minimum AND maximum remaining width within `< res`,
            // or the whole face width `< res`). A tapered face that hits `0` at one end while
            // staying wide at the other (e.g. a 5 -> 10 high wall with `r = 5`) is never reported
            // as fully collapsed.
            let is_exact_collapse = if shares_vertex {
                max_interior_width < res
            } else {
                (remaining.abs() + ulp_guard < res && max_remaining.abs() + ulp_guard < res)
                    || max_interior_width < res
            };
            if is_exact_collapse {
                plan.collapsed_faces.push(CollapsedFaceEvent {
                    blend_edge: info.edge,
                    consumed_face: cliff_face,
                    surviving_boundary_edge: cliff_edge,
                    max_remaining_width: max_remaining.max(0.0),
                });
            }

            // Solve exact f64 Mode B hold-line rolling-ball stations tangent to `kept_face`
            // and passing through `cliff_edge`.
            let stations = solve_hold_line_stations_budgeted(
                body, ask, info, kept_face, cliff_edge, 9, budget, stop,
            )?;
            if stations.len() >= 2 {
                let min_eff = stations
                    .iter()
                    .map(|s| s.effective_r)
                    .fold(f64::INFINITY, f64::min);
                let cliff_convexity = body.edge_face_pair(cliff_edge).and_then(|pair| {
                    let ordered = if pair[0] <= pair[1] {
                        pair
                    } else {
                        [pair[1], pair[0]]
                    };
                    edge_dihedral_and_convexity(body, cliff_edge, ordered).map(|(_, c)| c)
                });
                let Some(cliff_edge_is_convex) = cliff_convexity else {
                    let fact = UnreadFact::Edge {
                        edge: cliff_edge,
                        reason: UnreadReason::UnreadDihedralOrConvexity,
                    };
                    if !plan.unread_facts.contains(&fact) {
                        plan.unread_facts.push(fact);
                    }
                    plan.unsolved_cliffs.push(UnsolvedCliffEvent {
                        blend_edge: info.edge,
                        cliff_face,
                        cliff_edge,
                        face_width,
                        reason: UnsolvedCliffReason::UnreadCliffConvexity,
                    });
                    continue;
                };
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
                    cliff_face_collapsed: is_exact_collapse,
                    stations,
                });
            } else if !is_exact_collapse {
                // Record explicitly when a confirmed cliff could not produce a valid hold-line
                // station trace, instead of misclassifying the face as zero-width collapsed.
                plan.unsolved_cliffs.push(UnsolvedCliffEvent {
                    blend_edge: info.edge,
                    cliff_face,
                    cliff_edge,
                    face_width,
                    reason: UnsolvedCliffReason::NoConvergedStations,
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
    // Exclude drop-off faces directly across a confirmed convex cliff or collapsed-face boundary
    // owned by the same blend edge: those faces belong to the cliff event itself, not a separate
    // foreign wall/boss obstructing the blend rail.
    let mut event_owned_drop_faces: BTreeSet<(EdgeId, FaceId)> = BTreeSet::new();
    let other_face_across = |edge: EdgeId, sup_face: FaceId| -> Option<FaceId> {
        let [fa, fb] = body.edge_face_pair(edge)?;
        if fa == sup_face {
            Some(fb)
        } else if fb == sup_face {
            Some(fa)
        } else {
            None
        }
    };
    let edge_is_convex = |edge: EdgeId| -> bool {
        body.edge_face_pair(edge).is_some_and(|pair| {
            let ordered = if pair[0] <= pair[1] {
                pair
            } else {
                [pair[1], pair[0]]
            };
            edge_dihedral_and_convexity(body, edge, ordered).is_some_and(|(_, c)| c)
        })
    };
    for cliff in &plan.cliff_hold_lines {
        if cliff.cliff_edge_is_convex
            && let Some(drop_face) = other_face_across(cliff.cliff_edge, cliff.cliff_face)
        {
            event_owned_drop_faces.insert((cliff.blend_edge, drop_face));
        }
    }
    for unsolved in &plan.unsolved_cliffs {
        if edge_is_convex(unsolved.cliff_edge)
            && let Some(drop_face) = other_face_across(unsolved.cliff_edge, unsolved.cliff_face)
        {
            event_owned_drop_faces.insert((unsolved.blend_edge, drop_face));
        }
    }
    for collapsed in &plan.collapsed_faces {
        if edge_is_convex(collapsed.surviving_boundary_edge)
            && let Some(drop_face) =
                other_face_across(collapsed.surviving_boundary_edge, collapsed.consumed_face)
        {
            event_owned_drop_faces.insert((collapsed.blend_edge, drop_face));
        }
    }
    for rib in &plan.colliding_ribs {
        if let (Some(ia), Some(ib)) = (edge_by_id.get(&rib.edge_a), edge_by_id.get(&rib.edge_b)) {
            let outer_a = if ia.faces[0] == rib.consumed_face {
                ia.faces[1]
            } else {
                ia.faces[0]
            };
            let outer_b = if ib.faces[0] == rib.consumed_face {
                ib.faces[1]
            } else {
                ib.faces[0]
            };
            event_owned_drop_faces.insert((rib.edge_a, outer_b));
            event_owned_drop_faces.insert((rib.edge_b, outer_a));
        }
    }
    for step in &plan.low_step_pairs {
        if let (Some(it), Some(ifoot)) = (
            edge_by_id.get(&step.top_edge),
            edge_by_id.get(&step.foot_edge),
        ) {
            let outer_t = if it.faces[0] == step.riser_face {
                it.faces[1]
            } else {
                it.faces[0]
            };
            let outer_f = if ifoot.faces[0] == step.riser_face {
                ifoot.faces[1]
            } else {
                ifoot.faces[0]
            };
            event_owned_drop_faces.insert((step.top_edge, outer_f));
            event_owned_drop_faces.insert((step.foot_edge, outer_t));
        }
    }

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
            if event_owned_drop_faces.contains(&(info.edge, *obs_face)) {
                continue;
            }
            if !seen_obs.insert((info.edge, *obs_face)) {
                continue;
            }
            budget.charge(4).map_err(InsertError::Exhausted)?;
            let reach = info.footprint.r_eff_max.max(info.footprint.setback_reach);
            let _ = seeds;
            let Some(ask) = asks.get(info.ask_index) else {
                continue;
            };
            match assess_obstacle_against_blend(
                body, info, ask, *obs_face, reach, res, budget, stop,
            )? {
                ObstacleAssessment::ProvedClear => {}
                ObstacleAssessment::Confirmed(clearance) => {
                    plan.foreign_obstructions.push(ForeignObstructionEvent {
                        blend_edge: info.edge,
                        obstacle_face: *obs_face,
                        clearance,
                    });
                }
                ObstacleAssessment::Undecided => {
                    let ev = UndecidedEvent {
                        blend_edge: info.edge,
                        face: Some(*obs_face),
                        boundary_edge: None,
                        reason: UndecidedReason::UnverifiedObstacleBounds,
                    };
                    if !plan.undecided.contains(&ev) {
                        plan.undecided.push(ev);
                    }
                }
            }
        }
    }

    // 6. Reconcile all Gear-1 escalation flags so no escalation silently returns an empty plan.
    // First reconcile ForeignInterference flags so any newly confirmed foreign obstructions are
    // visible when checking BoundaryOverflow flags below.
    for flag in gear1_flags {
        stop.check().map_err(|_| InsertError::Stopped)?;
        if let Gear1Flag::ForeignInterference { edge, foreign_face } = *flag {
            if event_owned_drop_faces.contains(&(edge, foreign_face))
                || plan
                    .foreign_obstructions
                    .iter()
                    .any(|f| f.blend_edge == edge && f.obstacle_face == foreign_face)
            {
                continue;
            }
            let Some(&info) = edge_by_id.get(&edge) else {
                continue;
            };
            let Some(ask) = asks.get(info.ask_index) else {
                continue;
            };
            let reach = info.footprint.r_eff_max.max(info.footprint.setback_reach);
            budget.charge(4).map_err(InsertError::Exhausted)?;
            match assess_obstacle_against_blend(
                body,
                info,
                ask,
                foreign_face,
                reach,
                res,
                budget,
                stop,
            )? {
                ObstacleAssessment::ProvedClear => {}
                ObstacleAssessment::Confirmed(clearance) => {
                    plan.foreign_obstructions.push(ForeignObstructionEvent {
                        blend_edge: edge,
                        obstacle_face: foreign_face,
                        clearance,
                    });
                }
                ObstacleAssessment::Undecided => {
                    let ev = UndecidedEvent {
                        blend_edge: edge,
                        face: Some(foreign_face),
                        boundary_edge: None,
                        reason: UndecidedReason::UnresolvedForeignInterference,
                    };
                    if !plan.undecided.contains(&ev) {
                        plan.undecided.push(ev);
                    }
                }
            }
        }
    }

    let edge_has_boundary_resolution = |edge: EdgeId, face: FaceId, be: EdgeId| -> bool {
        plan.smooth_slivers.iter().any(|s| {
            s.blend_edge == edge && (s.consumed_slivers.contains(&face) || s.target_face == face)
        }) || plan.collapsed_faces.iter().any(|c| {
            c.blend_edge == edge && (c.consumed_face == face || c.surviving_boundary_edge == be)
        }) || plan
            .cliff_hold_lines
            .iter()
            .any(|c| c.blend_edge == edge && (c.cliff_face == face || c.cliff_edge == be))
            || plan
                .unsolved_cliffs
                .iter()
                .any(|c| c.blend_edge == edge && (c.cliff_face == face || c.cliff_edge == be))
            || plan
                .colliding_ribs
                .iter()
                .any(|r| (r.edge_a == edge || r.edge_b == edge) && r.consumed_face == face)
            || plan
                .low_step_pairs
                .iter()
                .any(|s| (s.top_edge == edge || s.foot_edge == edge) && s.riser_face == face)
            || plan.foreign_obstructions.iter().any(|f| {
                f.blend_edge == edge
                    && body
                        .edge_face_pair(be)
                        .is_some_and(|[fa, fb]| fa == f.obstacle_face || fb == f.obstacle_face)
            })
    };

    for flag in gear1_flags {
        stop.check().map_err(|_| InsertError::Stopped)?;
        match *flag {
            Gear1Flag::BoundaryOverflow {
                edge,
                face,
                boundary_edge,
                ..
            } if !edge_has_boundary_resolution(edge, face, boundary_edge) => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: Some(face),
                    boundary_edge: Some(boundary_edge),
                    reason: UndecidedReason::UnresolvedBoundaryOverflow,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            Gear1Flag::TightEdgeCurvature { edge, face, .. } => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: Some(face),
                    boundary_edge: None,
                    reason: UndecidedReason::TightEdgeCurvature,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            Gear1Flag::UnprovedSupportFold { edge, face } => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: Some(face),
                    boundary_edge: None,
                    reason: UndecidedReason::UnprovedSupportFold,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            Gear1Flag::UnboundedEndExtension { edge } => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: None,
                    boundary_edge: None,
                    reason: UndecidedReason::UnboundedEndExtension,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            Gear1Flag::VariableDihedral { edge } => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: None,
                    boundary_edge: None,
                    reason: UndecidedReason::UnprovedVariableDihedral,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            Gear1Flag::UnprovedEdgeCurvature { edge, face } => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: Some(face),
                    boundary_edge: None,
                    reason: UndecidedReason::UnprovedEdgeCurvature,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            Gear1Flag::CurvedSupportReach { edge, face } => {
                let ev = UndecidedEvent {
                    blend_edge: edge,
                    face: Some(face),
                    boundary_edge: None,
                    reason: UndecidedReason::CurvedSupportReach,
                };
                if !plan.undecided.contains(&ev) {
                    plan.undecided.push(ev);
                }
            }
            _ => {}
        }
    }

    let has_concrete_events = !plan.smooth_slivers.is_empty()
        || !plan.collapsed_faces.is_empty()
        || !plan.cliff_hold_lines.is_empty()
        || !plan.swallowtails.is_empty()
        || !plan.colliding_ribs.is_empty()
        || !plan.low_step_pairs.is_empty()
        || !plan.foreign_obstructions.is_empty();
    let has_unresolved = !plan.unsolved_cliffs.is_empty()
        || !plan.unread_facts.is_empty()
        || !plan.undecided.is_empty();
    plan.verdict = if has_concrete_events {
        PlanVerdict::EventsFound
    } else if has_unresolved {
        PlanVerdict::Undecided
    } else {
        PlanVerdict::ProvedClear
    };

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
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    solve_hold_line_stations_budgeted(
        body,
        ask,
        info,
        kept_face_id,
        cliff_edge_id,
        n_stations,
        &mut budget,
        &stop,
    )
    .unwrap_or_default()
}

#[allow(clippy::too_many_arguments)]
fn solve_hold_line_stations_budgeted(
    body: &Brep,
    ask: &BlendAsk,
    info: SelectedEdgeInfo,
    kept_face_id: FaceId,
    cliff_edge_id: EdgeId,
    n_stations: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<HoldLineStation>, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let (Some(kept_face), Some(cliff_edge), Some(blend_edge)) = (
        body.face(kept_face_id),
        body.edge(cliff_edge_id),
        body.edge(info.edge),
    ) else {
        return Ok(Vec::new());
    };
    let EdgeShape::Curve {
        curve: cliff_curve,
        interval: cliff_ivl,
    } = cliff_edge.shape()
    else {
        return Ok(Vec::new());
    };
    let EdgeShape::Curve {
        curve: blend_curve,
        interval: blend_ivl,
    } = blend_edge.shape()
    else {
        return Ok(Vec::new());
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
    let blend_span = blend_ivl.max() - blend_ivl.min();
    let blend_samples: Vec<(f64, Point3)> = if is_closed {
        Vec::new()
    } else {
        (0..=32_u32)
            .map(|i| {
                let f = f64::from(i) / 32.0;
                let t = blend_ivl.min() + f * blend_span;
                (t, blend_curve.point(t))
            })
            .collect()
    };
    let project_onto_blend = |q: Point3| -> f64 {
        if let scx_curve::Curve::Line(line) = blend_curve {
            let dir = line.direction();
            let d2 = dir.length_squared();
            if d2 > 1.0e-18 {
                let t_mid = blend_ivl.mid();
                let p_mid = line.point(t_mid);
                return (t_mid + (q - p_mid).dot(dir) / d2).clamp(blend_ivl.min(), blend_ivl.max());
            }
        }
        let mut best_t = blend_ivl.mid();
        let mut best_d2 = f64::INFINITY;
        for &(t, bp) in &blend_samples {
            let d2 = (q - bp).length_squared();
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = t;
            }
        }
        // Refine locally with a few damped Gauss-Newton steps along `blend_curve`.
        let mut t = best_t;
        for _ in 0..6 {
            let jet = blend_curve.jet::<1>(t, scx_nurbs::Approach::Above);
            let p = jet.point;
            let d1 = jet.d[0];
            let d2 = d1.length_squared();
            if !d2.is_finite() || d2 <= 1.0e-18 {
                break;
            }
            let step = (q - p).dot(d1) / d2;
            if !step.is_finite() {
                break;
            }
            let next = (t + step).clamp(blend_ivl.min(), blend_ivl.max());
            if (next - t).abs() <= 1.0e-12 {
                t = next;
                break;
            }
            t = next;
        }
        t
    };

    let mut stations = Vec::with_capacity(count);
    let law_map = super::footprint::EdgeLawMapping::resolve(body, ask, info.edge);

    for k in 0..count {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(2).map_err(InsertError::Exhausted)?;
        let tau = f64::from(u32::try_from(k).unwrap_or(0)) / denom;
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
        let q_pt = cliff_curve.point(t_cliff);

        // Pair each cliff station with its true closest parameter along `blend_curve` so both
        // full-span and multi-piece subdivided far edges align accurately with their sub-span.
        let t_blend = if is_closed {
            blend_ivl.min() + tau * blend_span
        } else {
            project_onto_blend(q_pt)
        };
        let tau_blend = if blend_span.abs() > 1.0e-12 {
            ((t_blend - blend_ivl.min()) / blend_span).clamp(0.0, 1.0)
        } else {
            tau
        };

        let e_pt = blend_curve.point(t_blend);
        let r_target = law_map.eval_radius_at(ask, t_blend, info.dihedral_rad);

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

        // At open-edge endpoints (or near an open blend end), provide the inward tangent along
        // `blend_curve` so longitudinal end-cap offset on sloping far edges or rotated NURBS
        // boundaries does not falsely reject valid stations.
        let end_inward = if is_closed {
            None
        } else if tau_blend <= 0.05 {
            Some(t_edge)
        } else if tau_blend >= 0.95 {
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
            return Ok(Vec::new());
        }
    }

    Ok(stations)
}

/// Damped `f64` Newton solver for a single Mode B (`Edge-Face`) hold-line rolling-ball station:
/// finds `uv` on `kept_surf` such that the rolling ball of center `C = S(uv) + r_use * m(uv)`
/// (inward normal `m = side_sign * n_out(uv)`) tangent to `kept_surf` at `P = S(uv)` passes
/// through `q_pt = E(t)` with:
/// 1. `(C - q_pt) · t_cliff_unit = 0` (ball center lies in normal plane of the cliff edge)
/// 2. `|C - q_pt|^2 = r_use^2`, i.e., `|q_pt - P|^2 - 2 * r_use * ((q_pt - P) · m) = 0`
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

    // Closed-form exact seed on the tangent plane at `e_pt`:
    // Solve `v = C - q_pt` satisfying:
    //   v · m0 = r_use - h0,   v · t_cliff_unit = 0,   |v|^2 = r_use^2.
    let dq0 = q_pt - e_pt;
    let h0 = dq0.dot(m0);
    if h0 <= 1.0e-9 {
        return None;
    }
    let mt = m0.dot(t_cliff_unit);
    let m_perp = m0 - t_cliff_unit * mt;
    let k = m_perp.length_squared();
    if !k.is_finite() || k <= 1.0e-12 {
        return None;
    }
    // Minimum radius for a real ball tangent to the plane and normal to `t_cliff_unit` through `q_pt`:
    // `r^2 >= (r - h0)^2 / k`  <=>  `(1 - k) r^2 - 2 h0 r + h0^2 <= 0` -> `r >= h0 / (1 + sqrt(k))`.
    let k_sqrt = k.sqrt();
    let r_min = h0 / (1.0 + k_sqrt);
    let r_use = if r_target > r_min * (1.0 + 1.0e-6) {
        r_target
    } else {
        r_min * 1.05
    };
    let v_m = m_perp * ((r_use - h0) / k);
    let w_raw = m0.cross(t_cliff_unit);
    let w_len = w_raw.length();
    if !w_len.is_finite() || w_len <= 1.0e-12 {
        return None;
    }
    let w_unit = {
        let u = Vec3::new(w_raw.x / w_len, w_raw.y / w_len, w_raw.z / w_len);
        if u.dot(into_dir) >= 0.0 {
            u
        } else {
            Vec3::new(-u.x, -u.y, -u.z)
        }
    };
    let d_w = (r_use * r_use - v_m.length_squared()).max(0.0).sqrt();
    let delta_seed = dq0 + (v_m + w_unit * d_w - m0 * r_use);
    let p_seed = e_pt + delta_seed;

    let nurbs_dom = match kept_surf {
        Surface::Nurbs(n) => Some(n.domain()),
        _ => None,
    };
    let clamp_uv = |q: Point2| -> Point2 {
        if let Some(dom) = nurbs_dom {
            Point2::new(
                q.x.clamp(dom.min().x, dom.max().x),
                q.y.clamp(dom.min().y, dom.max().y),
            )
        } else {
            q
        }
    };

    // Seed directly via the local tangent step `(su, sv) · (du, dv) = delta_seed` so planar
    // faces incur zero world-origin cancellation even at 1e5+ from the origin.
    let uv_init = tangent_uv_step(kept_surf, uv_edge, delta_seed).unwrap_or(uv_edge);
    let mut uv = if matches!(kept_surf, Surface::Plane(_)) {
        clamp_uv(uv_init)
    } else {
        clamp_uv(project_point_onto_surface_fast(kept_surf, p_seed, uv_init)?)
    };

    let coord_scale = q_pt.x.abs().max(q_pt.y.abs()).max(q_pt.z.abs()).max(1.0);
    let tol_f0 = 1.0e-11_f64.max(64.0 * f64::EPSILON * coord_scale);
    let tol_f1 =
        (1.0e-10 * r_use.max(1.0)).max(128.0 * f64::EPSILON * coord_scale * r_use.max(1.0));

    // Damped 2D finite-difference Newton refinement on true `kept_surf(u, v)` to satisfy:
    //   f0(u, v) = (r_use * m(u,v) - (q_pt - S(u,v))) · t_cliff_unit = 0
    //   f1(u, v) = |q_pt - S(u,v)|^2 - 2 * r_use * ((q_pt - S(u,v)) · m(u,v)) = 0
    // Computing `dq = q_pt - p` first avoids catastrophic cancellation far from the origin (1e5).
    let residual = |pt_uv: Point2| -> Option<[f64; 2]> {
        let p = kept_surf.point(pt_uv);
        let n = face_outward_normal(body, kept_face_id, pt_uv)?;
        let m = Vec3::new(n.x * side_sign, n.y * side_sign, n.z * side_sign);
        let dq = q_pt - p;
        let f0 = (m * r_use - dq).dot(t_cliff_unit);
        let f1 = dq.dot(dq) - 2.0 * r_use * dq.dot(m);
        Some([f0, f1])
    };

    let (eps_u, eps_v) = if let Some(dom) = nurbs_dom {
        (
            ((dom.max().x - dom.min().x).abs() * 1.0e-6).clamp(1.0e-9, 1.0e-4),
            ((dom.max().y - dom.min().y).abs() * 1.0e-6).clamp(1.0e-9, 1.0e-4),
        )
    } else {
        let fd = (1.0e-7 * coord_scale.sqrt()).clamp(1.0e-7, 1.0e-4);
        (fd, fd)
    };

    for _ in 0..16 {
        let Some([f0, f1]) = residual(uv) else {
            break;
        };
        if f0.abs() <= tol_f0 && f1.abs() <= tol_f1 {
            break;
        }
        // Choose forward or backward finite-difference step strictly inside any bounded NURBS
        // knot domain so boundary stations (u = u_hi or v = v_hi) never read outside domain.
        let du_fd = if let Some(dom) = nurbs_dom {
            if uv.x + eps_u <= dom.max().x {
                eps_u
            } else {
                -eps_u
            }
        } else {
            eps_u
        };
        let dv_fd = if let Some(dom) = nurbs_dom {
            if uv.y + eps_v <= dom.max().y {
                eps_v
            } else {
                -eps_v
            }
        } else {
            eps_v
        };

        let Some([fu0, fu1]) = residual(Point2::new(uv.x + du_fd, uv.y)) else {
            break;
        };
        let Some([fv0, fv1]) = residual(Point2::new(uv.x, uv.y + dv_fd)) else {
            break;
        };
        let j00 = (fu0 - f0) / du_fd;
        let j10 = (fu1 - f1) / du_fd;
        let j01 = (fv0 - f0) / dv_fd;
        let j11 = (fv1 - f1) / dv_fd;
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
        for _ in 0..8 {
            let cand = clamp_uv(Point2::new(uv.x + alpha * du, uv.y + alpha * dv));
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
    let center = kept_point + m * effective_r;

    // Verify ball center lies in the normal plane of `cliff_edge` (`|(C - E(t)) · E'(t)| <= tol`),
    // using local `dq` to avoid 1e5 cancellation.
    let mut kept_point = kept_point;
    let mut center = center;
    let mut effective_r = effective_r;
    let plane_err = (m * effective_r - dq).dot(t_cliff_unit).abs();
    let on_nurbs_boundary = nurbs_dom.is_some_and(|dom| {
        (uv.x - dom.min().x).abs() <= eps_u * 2.0
            || (uv.x - dom.max().x).abs() <= eps_u * 2.0
            || (uv.y - dom.min().y).abs() <= eps_v * 2.0
            || (uv.y - dom.max().y).abs() <= eps_v * 2.0
    });
    let mut kept_normal = kept_normal;
    let plane_tol = (1.0e-5 * effective_r.max(1.0)).max(256.0 * f64::EPSILON * coord_scale);
    if plane_err > plane_tol {
        // On an open endpoint of a bounded *planar* NURBS patch (`end_inward.is_some()`), a
        // sloping far edge can place the true normal-plane contact point slightly past the
        // patch's open end boundary. Restrict this tangent-plane continuation strictly to planar
        // NURBS (never returning an off-surface point on a curved NURBS), and re-project onto the
        // patch whenever the continued point falls back inside its domain.
        let is_planar_nurbs = matches!(
            kept_surf,
            Surface::Nurbs(n) if n.is_planar(body.resolution().zone().mm().max(1.0e-5))
        );
        let continued = if on_nurbs_boundary
            && is_planar_nurbs
            && let Some(dir) = end_inward
        {
            let h_b = dq.dot(m);
            let mt_b = m.dot(t_cliff_unit);
            let m_perp_b = m - t_cliff_unit * mt_b;
            let kb = m_perp_b.length_squared();
            let w_raw_b = m.cross(t_cliff_unit);
            let w_len_b = w_raw_b.length();
            if h_b > 1.0e-9 && kb.is_finite() && kb > 1.0e-12 && w_len_b > 1.0e-12 {
                let r_min_b = h_b / (1.0 + kb.sqrt());
                let r_b = if r_target > r_min_b * (1.0 + 1.0e-6) {
                    r_target
                } else {
                    r_min_b * 1.05
                };
                let v_mb = m_perp_b * ((r_b - h_b) / kb);
                let u_b = Vec3::new(
                    w_raw_b.x / w_len_b,
                    w_raw_b.y / w_len_b,
                    w_raw_b.z / w_len_b,
                );
                let w_b = if u_b.dot(into_dir) >= 0.0 {
                    u_b
                } else {
                    Vec3::new(-u_b.x, -u_b.y, -u_b.z)
                };
                let d_wb = (r_b * r_b - v_mb.length_squared()).max(0.0).sqrt();
                let c_ext = q_pt + v_mb + w_b * d_wb;
                let p_ext = c_ext - m * r_b;
                let eps_in = body.resolution().zone().mm().max(1.0e-5) * 4.0;
                let past_end = (e_pt - p_ext).dot(dir).max(0.0);
                let err_ext = (c_ext - q_pt).dot(t_cliff_unit).abs();
                if past_end <= r_b + eps_in && err_ext <= plane_tol {
                    if let Some(proj_uv) = project_point_onto_surface_fast(kept_surf, p_ext, uv) {
                        let sp = kept_surf.point(proj_uv);
                        if sp.distance(p_ext) <= plane_tol
                            && let Some(sn) = face_outward_normal(body, kept_face_id, proj_uv)
                        {
                            uv = proj_uv;
                            kept_point = sp;
                            kept_normal = sn;
                        } else {
                            kept_point = p_ext;
                        }
                    } else {
                        kept_point = p_ext;
                    }
                    center = c_ext;
                    effective_r = r_b;
                    true
                } else {
                    false
                }
            } else {
                false
            }
        } else {
            false
        };
        if !continued {
            return None;
        }
    }

    // Check that the foot stays on the valid lateral side of the kept face (not past its far edge).
    // On open-edge endpoints (`end_inward == Some(dir)`), a sloping far edge (e.g. narrowing strip)
    // can place the true normal-plane contact point slightly past the open end cap along `-dir`,
    // and rotated NURBS trims can perturb boundary UV by ~1e-15; slide longitudinally along `dir`
    // into the face interior (bounded by `r_use`) to confirm lateral containment.
    if let Some(face) = body.face(kept_face_id)
        && matches!(face.contains_uv(uv), Some(UvSide::Outside))
    {
        let rescued = end_inward.is_some_and(|dir| {
            let eps_in = body.resolution().zone().mm().max(1.0e-5) * 4.0;
            let past_end = (e_pt - kept_point).dot(dir).max(0.0);
            if past_end > effective_r + eps_in {
                return false;
            }
            let disp = dir * (past_end + eps_in);
            let uv_in = if matches!(kept_surf, Surface::Plane(_)) {
                tangent_uv_step(kept_surf, uv, disp)
            } else {
                let init = tangent_uv_step(kept_surf, uv, disp).unwrap_or(uv);
                project_point_onto_surface_fast(kept_surf, kept_point + disp, init)
            };
            uv_in.is_some_and(|u| !matches!(face.contains_uv(u), Some(UvSide::Outside)))
        });
        if !rescued {
            return None;
        }
    }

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

/// Verified closest-point witness lying on a trimmed obstacle face.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ConfirmedWitness {
    pub distance: f64,
    pub edge_t: f64,
    pub face_point: Point3,
}

/// Proved lower bound and optional trimmed-face confirmed witness between a blend edge and an
/// obstacle face.
///
/// - `lower_bound` is mathematically proved `<= inf_{p in edge, q in face} dist(p, q)` and safe
///   for certifying clearance (`lower_bound >= reach`).
/// - `confirmed` is `Some(witness)` ONLY when `witness.face_point` is verified to lie on the
///   trimmed `obstacle_face` (inside its outer loop and outside inner hole loops, or on one of
///   its boundary edges), preventing untrimmed surfaces or empty UV-box corners from emitting
///   spurious `ForeignObstructionEvent`s.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ObstacleClearance {
    pub lower_bound: f64,
    pub confirmed: Option<ConfirmedWitness>,
}

/// Outcome of exact obstacle assessment against a blend's swept region.
#[derive(Debug, Clone, Copy)]
enum ObstacleAssessment {
    /// Proved clear of the blend's swept region (either by proved distance lower bound or by
    /// exact planar wedge/core separation).
    ProvedClear,
    /// Confirmed trimmed witness point entering the blend's swept region at Euclidean distance `d`
    /// from the picked blend edge.
    Confirmed(f64),
    /// Could not be proved clear or confirmed on the trimmed face inside the swept region.
    Undecided,
}

/// Interior strip width `(min_width, max_width)` between `blend_edge` and a corner-sharing
/// `cliff_edge`, measured strictly away from shared corner vertices so touching at a corner
/// (`distance == 0`) is never misclassified as a zero-width collapsed face.
fn interior_edge_to_edge_width(
    body: &Brep,
    blend_edge: EdgeId,
    cliff_edge: EdgeId,
    shared_verts: &[Point3],
    res: f64,
) -> Option<(f64, f64)> {
    let ce = body.edge(cliff_edge)?;
    let EdgeShape::Curve { curve, interval } = ce.shape() else {
        return None;
    };
    let lo = interval.min();
    let span = interval.max() - lo;
    if !lo.is_finite() || !span.is_finite() || span.abs() <= 1.0e-15 {
        return None;
    }
    let corner_guard = (4.0 * res).max(1.0e-4);
    let mut min_w = f64::INFINITY;
    let mut max_w = 0.0_f64;
    let mut count = 0_usize;
    let steps = 18_u32;
    for k in 1..steps {
        let t = lo + span * (f64::from(k) / f64::from(steps));
        let p = curve.point(t);
        if shared_verts
            .iter()
            .any(|&vp| p.distance(vp) <= corner_guard)
        {
            continue;
        }
        let Some(d) = super::gear1::point_to_edge_lower_bound(body, blend_edge, p) else {
            continue;
        };
        if d.is_finite() {
            min_w = min_w.min(d);
            max_w = max_w.max(d);
            count += 1;
        }
    }
    (count > 0 && min_w.is_finite()).then_some((min_w, max_w))
}

/// Find the closest parameter pair `(t_a, t_b, p_a, p_b)` between edges `edge_a` and `edge_b`.
///
/// When the minimum distance is achieved across an extended overlap span (e.g. two concentric
/// half-circles whose seams are rotated `90°` apart), selects the most *interior* pair within
/// the minimum-distance band so tangent and inward-normal evaluations sit cleanly away from
/// seam endpoints.
fn closest_point_pair_on_edges(
    body: &Brep,
    edge_a: EdgeId,
    edge_b: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64, Point3, Point3)>, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let (Some(ea), Some(eb)) = (body.edge(edge_a), body.edge(edge_b)) else {
        return Ok(None);
    };
    let (
        EdgeShape::Curve {
            curve: ca,
            interval: ia,
        },
        EdgeShape::Curve {
            curve: cb,
            interval: ib,
        },
    ) = (ea.shape(), eb.shape())
    else {
        return Ok(None);
    };
    let la = ia.min();
    let sa = ia.max() - la;
    let lb = ib.min();
    let sb = ib.max() - lb;
    if !la.is_finite() || !sa.is_finite() || !lb.is_finite() || !sb.is_finite() {
        return Ok(None);
    }

    let steps = 32_u32;
    let mut cands: Vec<(f64, f64, Point3, Point3, f64)> = Vec::with_capacity(66);
    let mut best_d = f64::INFINITY;

    for k in 0..=steps {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let ta = la + sa * (f64::from(k) / f64::from(steps));
        let pa = ca.point(ta);
        if let Some((tb, d)) = closest_param_on_curve(cb, *ib, pa) {
            let pb = cb.point(tb);
            if d < best_d {
                best_d = d;
            }
            cands.push((ta, tb, pa, pb, d));
        }
    }
    for k in 0..=steps {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let tb = lb + sb * (f64::from(k) / f64::from(steps));
        let pb = cb.point(tb);
        if let Some((ta, d)) = closest_param_on_curve(ca, *ia, pb) {
            let pa = ca.point(ta);
            if d < best_d {
                best_d = d;
            }
            cands.push((ta, tb, pa, pb, d));
        }
    }

    if !best_d.is_finite() {
        return Ok(None);
    }
    let band = (1.0e-3 * best_d.max(1.0)).max(1.0e-5);
    let interior_score = |ta: f64, tb: f64| -> f64 {
        let ua = if sa.abs() > 1.0e-15 {
            ((ta - la) / sa).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let ub = if sb.abs() > 1.0e-15 {
            ((tb - lb) / sb).clamp(0.0, 1.0)
        } else {
            0.5
        };
        ua.min(1.0 - ua).min(ub.min(1.0 - ub))
    };

    let mut chosen: Option<(f64, f64, Point3, Point3, f64, f64)> = None;
    for &(ta, tb, pa, pb, d) in &cands {
        if d <= best_d + band {
            let score = interior_score(ta, tb);
            let better = match chosen {
                None => true,
                Some((_, _, _, _, best_score, best_cd)) => {
                    score > best_score + 1.0e-9
                        || ((score - best_score).abs() <= 1.0e-9 && d < best_cd)
                }
            };
            if better {
                chosen = Some((ta, tb, pa, pb, score, d));
            }
        }
    }
    Ok(chosen.map(|(ta, tb, pa, pb, _, _)| (ta, tb, pa, pb)))
}

/// Measure the maximum span width from `blend_edge` across to `cliff_edge` (sampling `blend_edge`
/// and taking exact closest distance to `cliff_edge`), used to verify whether an entire strip
/// collapses everywhere rather than pinching at only one end.
fn max_span_edge_to_edge_width(
    body: &Brep,
    blend_edge: EdgeId,
    cliff_edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let (Some(be), Some(ce)) = (body.edge(blend_edge), body.edge(cliff_edge)) else {
        return Ok(None);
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
        return Ok(None);
    };
    let lo = bi.min();
    let span = bi.max() - lo;
    if !lo.is_finite() || !span.is_finite() {
        return Ok(None);
    }
    let steps = 16_u32;
    let mut max_w = 0.0_f64;
    let mut count = 0_usize;
    for k in 0..=steps {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let t = lo + span * (f64::from(k) / f64::from(steps));
        let p = bc.point(t);
        if let Some((_, d)) = closest_param_on_curve(cc, *ci, p)
            && d.is_finite()
        {
            max_w = max_w.max(d);
            count += 1;
        }
    }
    Ok((count > 0 && max_w.is_finite()).then_some(max_w))
}

/// Exact closest parameters `(s_a, s_b)` in `[0, 1]^2` and distance between 3D line segments
/// `[a0, a1]` and `[b0, b1]`.
fn segment_to_segment_closest(
    a0: Point3,
    a1: Point3,
    b0: Point3,
    b1: Point3,
) -> (f64, f64, Point3, Point3, f64) {
    let d1 = a1 - a0;
    let d2 = b1 - b0;
    let r = a0 - b0;
    let a = d1.dot(d1);
    let e = d2.dot(d2);
    let f = d2.dot(r);

    let (s, t) = if a <= 1.0e-24 && e <= 1.0e-24 {
        (0.0, 0.0)
    } else if a <= 1.0e-24 {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = d1.dot(r);
        if e <= 1.0e-24 {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = d1.dot(d2);
            let denom = a * e - b * b;
            let mut s_val = if denom > 1.0e-24 {
                ((b * f - c * e) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t_val = (b * s_val + f) / e;
            if t_val < 0.0 {
                t_val = 0.0;
                s_val = (-c / a).clamp(0.0, 1.0);
            } else if t_val > 1.0 {
                t_val = 1.0;
                s_val = ((b - c) / a).clamp(0.0, 1.0);
            }
            (s_val, t_val)
        }
    };
    let pa = a0 + d1 * s;
    let pb = b0 + d2 * t;
    (s, t, pa, pb, pa.distance(pb))
}

/// Closest parameter `t` in `interval` on `curve` to point `q` (exact for `Line` and `Circle`,
/// sampled for general curves), returning `(t, distance)`.
fn closest_param_on_curve(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    q: Point3,
) -> Option<(f64, f64)> {
    let lo = interval.min();
    let hi = interval.max();
    if let scx_curve::Curve::Line(line) = curve {
        let a = line.point(lo);
        let b = line.point(hi);
        let ab = b - a;
        let ab2 = ab.dot(ab);
        let u = if ab2 > 1.0e-24 {
            ((q - a).dot(ab) / ab2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let t = lo + u * (hi - lo);
        let p = a + ab * u;
        let d = p.distance(q);
        return d.is_finite().then_some((t, d));
    }
    if let scx_curve::Curve::Circle(circ) = curve {
        let o = circ.frame().origin();
        let r = circ.radius().mm();
        if r.is_finite() && r > 1.0e-12 {
            // Oriented basis matching `circ.point(t)` directly (sense-invariant).
            let u_x = (circ.point(0.0) - o) * (1.0 / r);
            let u_y = (circ.point(0.5 * std::f64::consts::PI) - o) * (1.0 / r);
            let v = q - o;
            let px = v.dot(u_x);
            let py = v.dot(u_y);
            let mut best_t = lo;
            let mut best_d = circ.point(lo).distance(q);
            let d_hi = circ.point(hi).distance(q);
            if d_hi < best_d {
                best_d = d_hi;
                best_t = hi;
            }
            if scx_num::fmath::hypot(px, py) > 1.0e-15 {
                let two_pi = 2.0 * std::f64::consts::PI;
                let theta = scx_num::fmath::atan2(py, px);
                let cand = theta + ((lo - theta) / two_pi).ceil() * two_pi;
                if cand <= hi + 1.0e-12 {
                    let t_c = cand.clamp(lo, hi);
                    let d_c = circ.point(t_c).distance(q);
                    if d_c < best_d {
                        best_d = d_c;
                        best_t = t_c;
                    }
                }
            }
            return best_d.is_finite().then_some((best_t, best_d));
        }
    }
    let steps = 32_u32;
    let span = hi - lo;
    let mut best_t = lo;
    let mut best_d = f64::INFINITY;
    for k in 0..=steps {
        let t = lo + span * (f64::from(k) / f64::from(steps));
        let d = curve.point(t).distance(q);
        if d < best_d {
            best_d = d;
            best_t = t;
        }
    }
    // Refine locally with damped Newton steps minimizing 0.5 * |C(t) - q|^2 so elliptical and
    // spline edges find the exact closest point regardless of seam placement.
    let mut t = best_t;
    for _ in 0..8 {
        let jet = curve.jet::<2>(t, scx_nurbs::Approach::Above);
        let diff = jet.point - q;
        let d1 = jet.d[0];
        let d2 = jet.d[1];
        let grad = diff.dot(d1);
        let hess = d1.dot(d1) + diff.dot(d2);
        let denom = if hess.is_finite() && hess > 1.0e-12 {
            hess
        } else {
            d1.dot(d1)
        };
        if !grad.is_finite() || !denom.is_finite() || denom <= 1.0e-20 {
            break;
        }
        let step = -grad / denom;
        if !step.is_finite() || step.abs() <= 1.0e-12 {
            break;
        }
        let mut alpha = 1.0_f64;
        let mut improved = false;
        for _ in 0..6 {
            let cand = (t + alpha * step).clamp(lo, hi);
            let cd = curve.point(cand).distance(q);
            if cd.is_finite() && cd < best_d {
                best_d = cd;
                t = cand;
                improved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !improved {
            break;
        }
    }
    best_d.is_finite().then_some((t, best_d))
}

/// Find the closest verified witness lying on any boundary edge of `obs` (guaranteed on the
/// trimmed face), and also collect the exact proved lower bound across all boundary edges if every
/// boundary edge has a valid lower bound.
fn trimmed_boundary_bounds(
    body: &Brep,
    edge_id: Option<EdgeId>,
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    obs: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<f64>, Option<ConfirmedWitness>), InsertError> {
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut min_lb = f64::INFINITY;
    let mut all_lbs_valid = true;
    let mut edge_count = 0_usize;
    let mut best_w: Option<ConfirmedWitness> = None;

    let line_seg = match curve {
        scx_curve::Curve::Line(l) => Some((l.point(interval.min()), l.point(interval.max()))),
        _ => None,
    };

    for u in obs.uses() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let be = u.edge().id();
        if !seen.insert(be) {
            continue;
        }
        edge_count += 1;
        let lb_opt = if let Some(eid) = edge_id {
            edge_to_edge_lower_bound(body, eid, be)
        } else if let Some((a0, a1)) = line_seg {
            super::gear1::segment_to_edge_lower_bound(body, a0, a1, be)
        } else if let scx_curve::Curve::Circle(circ) = curve {
            super::gear1::circle_arc_to_edge_lower_bound(
                body,
                circ,
                interval.min(),
                interval.max(),
                be,
            )
        } else {
            None
        };
        if let Some(lb) = lb_opt {
            min_lb = min_lb.min(lb);
        } else {
            all_lbs_valid = false;
        }
        let EdgeShape::Curve {
            curve: b_curve,
            interval: b_ivl,
        } = u.edge().shape()
        else {
            continue;
        };
        if let (Some((a0, a1)), scx_curve::Curve::Line(bl)) = (line_seg, b_curve) {
            let b0 = bl.point(b_ivl.min());
            let b1 = bl.point(b_ivl.max());
            let (s_a, _s_b, _pa, pb, dist) = segment_to_segment_closest(a0, a1, b0, b1);
            let edge_t = interval.min() + s_a * (interval.max() - interval.min());
            if dist.is_finite() && best_w.is_none_or(|w| dist < w.distance) {
                best_w = Some(ConfirmedWitness {
                    distance: dist,
                    edge_t,
                    face_point: pb,
                });
            }
        } else {
            let subs = 16_u32;
            let blo = b_ivl.min();
            let bspan = b_ivl.max() - blo;
            for k in 0..=subs {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let bt = blo + bspan * (f64::from(k) / f64::from(subs));
                let bp = b_curve.point(bt);
                if let Some((et, dist)) = closest_param_on_curve(curve, interval, bp)
                    && best_w.is_none_or(|w| dist < w.distance)
                {
                    best_w = Some(ConfirmedWitness {
                        distance: dist,
                        edge_t: et,
                        face_point: bp,
                    });
                }
            }
        }
    }

    let boundary_lb = (edge_count > 0 && all_lbs_valid && min_lb.is_finite()).then_some(min_lb);
    Ok((boundary_lb, best_w))
}

/// Verify that `foot` from a closed-form analytic `invert` lies inside/on the trimmed face `obs`.
fn verified_analytic_witness(
    obs: scx_brep::Face<'_>,
    edge_t: f64,
    foot: &scx_num::invert::Foot<Point2, Point3>,
) -> Option<ConfirmedWitness> {
    if !foot.distance.is_finite() {
        return None;
    }
    if matches!(
        obs.contains_uv(foot.at),
        Some(UvSide::Inside | UvSide::Near)
    ) {
        Some(ConfirmedWitness {
            distance: foot.distance,
            edge_t,
            face_point: foot.point,
        })
    } else {
        None
    }
}

/// Proved, seam-invariant clearance bounds between `edge_id` and `obstacle_face`.
///
/// Combines exact analytic surface lower bounds (`Cylinder`, `Sphere`, `Cone`, `Torus`, `Plane`,
/// NURBS Bézier hulls) with the certified edge-to-face AABB lower bound via `max`. Every
/// `confirmed` witness is verified to lie on the trimmed `obstacle_face` (inside its trim loops
/// or on one of its boundary edges).
pub(crate) fn obstacle_clearance_bounds(
    body: &Brep,
    edge_id: EdgeId,
    obstacle_face: FaceId,
) -> Option<ObstacleClearance> {
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    obstacle_clearance_bounds_budgeted(body, edge_id, obstacle_face, &mut budget, &stop)
        .ok()
        .flatten()
}

pub(crate) fn obstacle_clearance_bounds_budgeted(
    body: &Brep,
    edge_id: EdgeId,
    obstacle_face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ObstacleClearance>, InsertError> {
    let Some(obs) = body.face(obstacle_face) else {
        return Ok(None);
    };
    let Some(ev) = body.edge(edge_id) else {
        return Ok(None);
    };
    let &EdgeShape::Curve {
        ref curve,
        interval,
    } = ev.shape()
    else {
        return Ok(None);
    };
    obstacle_clearance_bounds_on_curve(body, Some(edge_id), curve, interval, obs, budget, stop)
}

/// Proved, seam-invariant clearance bounds between `info.edge` (including any outward-leaning end
/// run-on extension) and `obstacle_face`.
pub(crate) fn obstacle_clearance_bounds_extended(
    body: &Brep,
    info: SelectedEdgeInfo,
    obstacle_face: FaceId,
) -> Option<ObstacleClearance> {
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    obstacle_clearance_bounds_extended_budgeted(body, info, obstacle_face, &mut budget, &stop)
        .ok()
        .flatten()
}

pub(crate) fn obstacle_clearance_bounds_extended_budgeted(
    body: &Brep,
    info: SelectedEdgeInfo,
    obstacle_face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ObstacleClearance>, InsertError> {
    if !info.end_extension.has_extension() {
        return obstacle_clearance_bounds_budgeted(body, info.edge, obstacle_face, budget, stop);
    }
    let Some(obs) = body.face(obstacle_face) else {
        return Ok(None);
    };
    let Some(ev) = body.edge(info.edge) else {
        return Ok(None);
    };
    let &EdgeShape::Curve {
        ref curve,
        interval,
    } = ev.shape()
    else {
        return Ok(None);
    };

    if let scx_curve::Curve::Line(line) = curve {
        let span = interval.max() - interval.min();
        let len = (line.point(interval.max()) - line.point(interval.min())).length();
        let speed = if span.abs() > 1.0e-15 {
            len / span
        } else {
            1.0
        };
        if speed.is_finite() && speed > 1.0e-12 {
            let ext_min = interval.min() - info.end_extension.start.run_on / speed;
            let ext_max = interval.max() + info.end_extension.end.run_on / speed;
            if let Some(ext_ivl) = scx_num::extent1d::Extent1d::new(ext_min, ext_max) {
                return obstacle_clearance_bounds_on_curve(
                    body, None, curve, ext_ivl, obs, budget, stop,
                );
            }
        }
    }
    if let Some((_, ext_min, ext_max)) = super::gear1::extended_circle_interval(body, &info)
        && let Some(ext_ivl) = scx_num::extent1d::Extent1d::new(ext_min, ext_max)
    {
        return obstacle_clearance_bounds_on_curve(body, None, curve, ext_ivl, obs, budget, stop);
    }

    let Some(mut combined) = obstacle_clearance_bounds_on_curve(
        body,
        Some(info.edge),
        curve,
        interval,
        obs,
        budget,
        stop,
    )?
    else {
        return Ok(None);
    };
    for (tail_idx, (t0, t1)) in super::gear1::extended_tangent_tails(body, &info)
        .into_iter()
        .enumerate()
    {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let dir = t1 - t0;
        let len = dir.length();
        if !len.is_finite() || len <= 1.0e-12 {
            continue;
        }
        let Ok(tail_line) = scx_curve::Line::new(t0, dir) else {
            continue;
        };
        let Some(unit_ivl) = scx_num::extent1d::Extent1d::new(0.0, 1.0) else {
            continue;
        };
        let tail_curve = scx_curve::Curve::Line(tail_line);
        if let Some(mut tb) = obstacle_clearance_bounds_on_curve(
            body,
            None,
            &tail_curve,
            unit_ivl,
            obs,
            budget,
            stop,
        )? {
            combined.lower_bound = combined.lower_bound.min(tb.lower_bound);
            if let Some(ref mut w) = tb.confirmed {
                let is_start = tail_idx == 0 && info.end_extension.start.run_on > 0.0;
                w.edge_t = if is_start {
                    interval.min()
                } else {
                    interval.max()
                };
                if combined
                    .confirmed
                    .is_none_or(|cur| w.distance < cur.distance)
                {
                    combined.confirmed = Some(*w);
                }
            }
        }
    }
    Ok(Some(combined))
}

#[allow(clippy::too_many_arguments)]
fn obstacle_clearance_bounds_on_curve(
    body: &Brep,
    edge_id: Option<EdgeId>,
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    obs: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ObstacleClearance>, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let aabb_lb = obs
        .bounding_box()
        .and_then(|fb| curve_to_box_lower_bound(curve, interval, fb.min(), fb.max()));

    let uvb_opt = obs.uv_box();
    let uvb_ref = uvb_opt.as_ref();

    let (surf_lb, surf_confirmed): (Option<f64>, Option<ConfirmedWitness>) = match obs.surface() {
        Surface::Cylinder(cyl) => {
            let o = cyl.frame().origin();
            let ax = cyl.frame().z().as_vec();
            let r = cyl.radius().mm();
            let d_opt = if let Some(uvb) = uvb_opt {
                let v_lo = uvb.min().y;
                let v_hi = uvb.max().y;
                let coaxial = if let scx_curve::Curve::Circle(circ) = curve {
                    let c_ax = circ.frame().z().as_vec();
                    let dot = c_ax.dot(ax).abs().min(1.0);
                    if dot >= 1.0 - 1.0e-12 {
                        let circ_r = circ.radius().mm();
                        // Cross-product length computes sin(tilt) without catastrophic cancellation
                        // near dot == 1; subtract certified axial and radial tilt margins.
                        let sin_tilt = c_ax.cross(ax).length();
                        let ax_err = circ_r * sin_tilt + 1.0e-12 * circ_r.max(1.0);
                        let rad_err = circ_r * (1.0 - dot).max(0.0) + 1.0e-12 * circ_r.max(1.0);
                        let v = circ.frame().origin() - o;
                        let z_c = v.dot(ax);
                        let d_ax = (axis_gap(z_c, z_c, v_lo, v_hi) - ax_err).max(0.0);
                        let d_rad_o = (v - ax * z_c).length();
                        let d_rad = (((circ_r - r).abs() - d_rad_o).max(d_rad_o - circ_r - r)
                            - rad_err)
                            .max(0.0);
                        let d = scx_num::fmath::hypot(d_ax, d_rad);
                        d.is_finite().then_some(d)
                    } else {
                        None
                    }
                } else {
                    None
                };
                let a0 = o + ax * v_lo;
                let a1 = o + ax * v_hi;
                let seg_lb =
                    curve_to_segment_lower_bound(curve, interval, a0, a1).map(|d| (d - r).max(0.0));
                match (coaxial, seg_lb) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    (Some(a), None) => Some(a),
                    (None, Some(b)) => Some(b),
                    (None, None) => None,
                }
            } else {
                curve_to_line_lower_bound(curve, interval, o, ax).map(|d| (d - r).max(0.0))
            };

            let mut best_w =
                trimmed_boundary_bounds(body, edge_id, curve, interval, obs, budget, stop)?.1;
            // Also check exact closest analytic foot on the cylinder, verifying `obs.contains_uv`.
            let candidate_ts: Vec<f64> =
                if let (scx_curve::Curve::Line(line), Some(uvb)) = (curve, uvb_opt) {
                    let a0 = line.point(interval.min());
                    let a1 = line.point(interval.max());
                    let b0 = o + ax * uvb.min().y;
                    let b1 = o + ax * uvb.max().y;
                    let (s, _, _, _, _) = segment_to_segment_closest(a0, a1, b0, b1);
                    vec![interval.min() + s * (interval.max() - interval.min())]
                } else {
                    let n = 16_u32;
                    let lo = interval.min();
                    let span = interval.max() - lo;
                    (0..=n)
                        .map(|k| lo + span * (f64::from(k) / f64::from(n)))
                        .collect()
                };
            for t in candidate_ts {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let inv = cyl.invert(curve.point(t), uvb_ref);
                if let Some(w) = verified_analytic_witness(obs, t, inv.foot())
                    && best_w.is_none_or(|cur| w.distance < cur.distance)
                {
                    best_w = Some(w);
                }
            }
            (d_opt, best_w)
        }
        Surface::Sphere(sph) => {
            let o = sph.frame().origin();
            let r = sph.radius().mm();
            let d = curve_to_point_lower_bound(curve, interval, o).map(|d| (d - r).max(0.0));
            let mut best_w =
                trimmed_boundary_bounds(body, edge_id, curve, interval, obs, budget, stop)?.1;
            if let Some((t_best, _)) = closest_param_on_curve(curve, interval, o) {
                let inv = sph.invert(curve.point(t_best), uvb_ref);
                if let Some(w) = verified_analytic_witness(obs, t_best, inv.foot())
                    && best_w.is_none_or(|cur| w.distance < cur.distance)
                {
                    best_w = Some(w);
                }
            }
            (d, best_w)
        }
        Surface::Cone(co) => {
            let o = co.frame().origin();
            let ax = co.frame().z().as_vec();
            let r0 = co.radius().mm();
            let slope = co.slope_along_z();
            let d = if let Some(uvb) = uvb_opt {
                let v_lo = uvb.min().y;
                let v_hi = uvb.max().y;
                let bands = 16_u32;
                let mut best = f64::INFINITY;
                let mut ok = true;
                for k in 0..bands {
                    stop.check().map_err(|_| InsertError::Stopped)?;
                    budget.charge(1).map_err(InsertError::Exhausted)?;
                    let va = v_lo + (v_hi - v_lo) * (f64::from(k) / f64::from(bands));
                    let vb = v_lo + (v_hi - v_lo) * (f64::from(k + 1) / f64::from(bands));
                    let r_hi = (r0 + slope * va).abs().max((r0 + slope * vb).abs());
                    let Some(d_band) =
                        curve_to_segment_lower_bound(curve, interval, o + ax * va, o + ax * vb)
                    else {
                        ok = false;
                        break;
                    };
                    best = best.min((d_band - r_hi).max(0.0));
                }
                (ok && best.is_finite()).then_some(best)
            } else {
                None
            };
            let mut best_w =
                trimmed_boundary_bounds(body, edge_id, curve, interval, obs, budget, stop)?.1;
            let n = 16_u32;
            let lo = interval.min();
            let span = interval.max() - lo;
            for k in 0..=n {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let t = lo + span * (f64::from(k) / f64::from(n));
                let inv = co.invert(curve.point(t), uvb_ref);
                if let Some(w) = verified_analytic_witness(obs, t, inv.foot())
                    && best_w.is_none_or(|cur| w.distance < cur.distance)
                {
                    best_w = Some(w);
                }
            }
            (d, best_w)
        }
        Surface::Torus(tor) => {
            let o = tor.frame().origin();
            let ax = tor.frame().z().as_vec();
            let major = tor.major().mm();
            let minor = tor.minor().mm();
            let lb = curve_to_torus_bounds(curve, interval, o, ax, major, minor, budget, stop)?
                .map(|(l, _)| l);
            let mut best_w =
                trimmed_boundary_bounds(body, edge_id, curve, interval, obs, budget, stop)?.1;
            let n = 16_u32;
            let lo = interval.min();
            let span = interval.max() - lo;
            for k in 0..=n {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let t = lo + span * (f64::from(k) / f64::from(n));
                let inv = tor.invert(curve.point(t), uvb_ref);
                if let Some(w) = verified_analytic_witness(obs, t, inv.foot())
                    && best_w.is_none_or(|cur| w.distance < cur.distance)
                {
                    best_w = Some(w);
                }
            }
            (lb, best_w)
        }
        Surface::Plane(pl) => {
            let o = pl.frame().origin();
            let n = pl.frame().z().as_vec();
            let plane_lb = curve_to_plane_lower_bound(curve, interval, o, n);
            let rect_lb = uvb_opt.and_then(|uvb| {
                curve_to_plane_rect_lower_bound(curve, interval, pl.frame(), uvb.min(), uvb.max())
            });
            let mut base_lb = match (plane_lb, rect_lb) {
                (Some(a), Some(b)) => Some(a.max(b)),
                (Some(a), None) => Some(a),
                (None, Some(b)) => Some(b),
                (None, None) => None,
            };

            let (boundary_lb, mut best_w) =
                trimmed_boundary_bounds(body, edge_id, curve, interval, obs, budget, stop)?;

            if let scx_curve::Curve::Line(line) = curve {
                // Exact minimum-distance theorem for a line segment against a trimmed planar face:
                // any strict interior minimum occurs at an endpoint or plane crossing whose
                // orthogonal projection lies inside the trimmed face; otherwise the exact minimum
                // is achieved on the face's boundary edges.
                let t0 = interval.min();
                let t1 = interval.max();
                let p0 = line.point(t0);
                let p1 = line.point(t1);
                let d0 = (p0 - o).dot(n);
                let d1 = (p1 - o).dot(n);
                let mut interior_ts = Vec::with_capacity(3);
                interior_ts.push(t0);
                interior_ts.push(t1);
                let denom = d1 - d0;
                if denom.abs() > 1.0e-15 {
                    let frac = (-d0 / denom).clamp(0.0, 1.0);
                    interior_ts.push(t0 + frac * (t1 - t0));
                }
                let mut interior_min = f64::INFINITY;
                for t in interior_ts {
                    let inv = pl.invert(line.point(t), uvb_ref);
                    if let Some(w) = verified_analytic_witness(obs, t, inv.foot()) {
                        interior_min = interior_min.min(w.distance);
                        if best_w.is_none_or(|cur| w.distance < cur.distance) {
                            best_w = Some(w);
                        }
                    }
                }
                if let Some(blb) = boundary_lb {
                    let exact_trimmed_lb = blb.min(interior_min);
                    base_lb = Some(base_lb.map_or(exact_trimmed_lb, |b| b.max(exact_trimmed_lb)));
                }
            } else {
                let subs = 16_u32;
                let lo = interval.min();
                let span = interval.max() - lo;
                for k in 0..=subs {
                    stop.check().map_err(|_| InsertError::Stopped)?;
                    budget.charge(1).map_err(InsertError::Exhausted)?;
                    let t = lo + span * (f64::from(k) / f64::from(subs));
                    let inv = pl.invert(curve.point(t), uvb_ref);
                    if let Some(w) = verified_analytic_witness(obs, t, inv.foot())
                        && best_w.is_none_or(|cur| w.distance < cur.distance)
                    {
                        best_w = Some(w);
                    }
                }
            }
            (base_lb, best_w)
        }
        Surface::Nurbs(ns) => {
            let curve_mid = curve.point(0.5 * (interval.min() + interval.max()));
            let hull_lb = uvb_opt.and_then(|uvb| {
                let mut best = f64::INFINITY;
                let mut count = 0_usize;
                let ok = ns.visit_hulls_over(&uvb, |hull| {
                    count += 1;
                    if count > 256 {
                        return None;
                    }
                    let hb = hull.bbox()?;
                    let mut d = curve_to_box_lower_bound(curve, interval, hb.min(), hb.max())?;
                    // Rotation-invariant certified separating-slab lower bounds via
                    // `Hull::range_along` (outward-rounded over every Bézier control point).
                    let hc = Point3::new(
                        0.5 * (hb.min().x + hb.max().x),
                        0.5 * (hb.min().y + hb.max().y),
                        0.5 * (hb.min().z + hb.max().z),
                    );
                    let sep_dir = (hc - curve_mid)
                        .normalized()
                        .map(scx_num::vector3d::UnitVec3::as_vec);
                    for dir in [hull.axis(), sep_dir].into_iter().flatten() {
                        let len = dir.length();
                        if !len.is_finite() || len <= 1.0e-12 {
                            continue;
                        }
                        let unit = dir * (1.0 / len);
                        let s_ivl = hull.range_along(unit);
                        if s_ivl.lo.is_finite()
                            && s_ivl.hi.is_finite()
                            && let Some((c_lo, c_hi)) = curve_range_along(curve, interval, unit)
                        {
                            let slab_d = (s_ivl.lo - c_hi).max(c_lo - s_ivl.hi).max(0.0);
                            if slab_d.is_finite() {
                                d = d.max(slab_d);
                            }
                        }
                    }
                    if d < best {
                        best = d;
                    }
                    Some(())
                });
                (ok.is_some() && best.is_finite()).then_some(best)
            });
            let mut best_w =
                trimmed_boundary_bounds(body, edge_id, curve, interval, obs, budget, stop)?.1;
            if let Some(uvb) = uvb_opt {
                let n = 4_u32;
                let u_lo = uvb.min().x;
                let u_span = uvb.max().x - u_lo;
                let v_lo = uvb.min().y;
                let v_span = uvb.max().y - v_lo;
                for iu in 0..=n {
                    for iv in 0..=n {
                        stop.check().map_err(|_| InsertError::Stopped)?;
                        budget.charge(1).map_err(InsertError::Exhausted)?;
                        let u = u_lo + u_span * (f64::from(iu) / f64::from(n));
                        let v = v_lo + v_span * (f64::from(iv) / f64::from(n));
                        let uv = Point2::new(u, v);
                        if !matches!(obs.contains_uv(uv), Some(UvSide::Inside | UvSide::Near)) {
                            continue;
                        }
                        let pt = obs.surface().point(uv);
                        if let Some((et, d)) = closest_param_on_curve(curve, interval, pt)
                            && best_w.is_none_or(|cur| d < cur.distance)
                        {
                            best_w = Some(ConfirmedWitness {
                                distance: d,
                                edge_t: et,
                                face_point: pt,
                            });
                        }
                    }
                }
            }
            (hull_lb, best_w)
        }
        _ => (None, None),
    };

    let lower_bound = match (surf_lb, aabb_lb) {
        (Some(s), Some(b)) => s.max(b),
        (Some(s), None) => s,
        (None, Some(b)) => b,
        (None, None) => return Ok(None),
    };
    let confirmed = surf_confirmed.map(|mut w| {
        if w.distance < lower_bound {
            w.distance = lower_bound;
        }
        w
    });
    Ok(Some(ObstacleClearance {
        lower_bound,
        confirmed,
    }))
}

/// Sutherland-Hodgman clip of a 3D polygon `poly` against the half-space `eval(p) >= 0.0`.
fn clip_polygon_half_space(poly: &[Point3], eval: impl Fn(Point3) -> f64) -> Vec<Point3> {
    if poly.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(poly.len() + 2);
    let Some(&last) = poly.last() else {
        return Vec::new();
    };
    let mut prev = last;
    let mut prev_d = eval(prev);
    for &curr in poly {
        let curr_d = eval(curr);
        let prev_in = prev_d >= 0.0;
        let curr_in = curr_d >= 0.0;
        if prev_in != curr_in {
            let denom = prev_d - curr_d;
            if denom.abs() > 1.0e-15 {
                let t = (prev_d / denom).clamp(0.0, 1.0);
                out.push(prev + (curr - prev) * t);
            }
        }
        if curr_in {
            out.push(curr);
        }
        prev = curr;
        prev_d = curr_d;
    }
    out
}

/// Exact cross-section blend wedge & arc/chamfer/chord geometry at parameter `edge_t` along
/// `info.edge`.
struct CrossSectionWedge {
    edge_point: Point3,
    edge_tangent: Vec3,
    n0: Vec3,
    n1: Vec3,
    into0: Vec3,
    into1: Vec3,
    side_sign: f64,
    ball_center_offset: Vec3,
    radius: f64,
    is_circle: bool,
    is_chord: bool,
    chamfer_q0: Vec3,
    chamfer_normal: Vec3,
}

fn cross_section_wedge_at(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    edge_t: f64,
) -> Option<CrossSectionWedge> {
    cross_section_wedge_with_radius(body, info, ask, edge_t, None)
}

fn cross_section_wedge_with_radius(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    edge_t: f64,
    radius_override: Option<f64>,
) -> Option<CrossSectionWedge> {
    let ev = body.edge(info.edge)?;
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return None;
    };
    let t_ref = edge_t.clamp(interval.min(), interval.max());
    let f0 = body.face(info.faces[0])?;
    let f1 = body.face(info.faces[1])?;
    let uv0 = f0.uv_on_edge(info.edge, t_ref)?;
    let uv1 = f1.uv_on_edge(info.edge, t_ref)?;
    let mut n0 = face_outward_normal(body, info.faces[0], uv0)?;
    let mut n1 = face_outward_normal(body, info.faces[1], uv1)?;
    let mut t_unit = curve_tangent_unit(curve, t_ref)?;
    let mut into0 = into_face_direction(f0, info.edge, t_ref, n0, t_unit);
    let mut into1 = into_face_direction(f1, info.edge, t_ref, n1, t_unit);
    if into0.length() <= 1.0e-9 || into1.length() <= 1.0e-9 {
        return None;
    }

    let edge_point = if (edge_t - t_ref).abs() <= 1.0e-12 {
        curve.point(edge_t)
    } else {
        match curve {
            scx_curve::Curve::Line(_) => curve.point(edge_t),
            scx_curve::Curve::Circle(circ) => {
                let o = circ.frame().origin();
                let r = circ.radius().mm();
                if !r.is_finite() || r <= 1.0e-12 {
                    return None;
                }
                let u_x = (circ.point(0.0) - o) * (1.0 / r);
                let u_y = (circ.point(0.5 * std::f64::consts::PI) - o) * (1.0 / r);
                let axis_raw = u_x.cross(u_y);
                let axis_len = axis_raw.length();
                if !axis_len.is_finite() || axis_len <= 1.0e-12 {
                    return None;
                }
                let k = axis_raw * (1.0 / axis_len);
                let delta = edge_t - t_ref;
                let cos_d = scx_num::fmath::cos(delta);
                let sin_d = scx_num::fmath::sin(delta);
                let rot = |v: Vec3| -> Vec3 {
                    v * cos_d + k.cross(v) * sin_d + k * (k.dot(v) * (1.0 - cos_d))
                };
                n0 = rot(n0);
                n1 = rot(n1);
                into0 = rot(into0);
                into1 = rot(into1);
                t_unit = curve_tangent_unit(curve, edge_t)?;
                curve.point(edge_t)
            }
            _ => return None,
        }
    };

    let dot = n0.dot(n1).clamp(-1.0, 1.0);
    let denom = 1.0 + dot;
    if !denom.is_finite() || denom <= 1.0e-9 {
        return None;
    }
    let local_dihedral = (std::f64::consts::PI - scx_num::fmath::acos(dot))
        .clamp(1.0e-5, std::f64::consts::PI - 1.0e-5);
    let side_sign = if info.is_convex { -1.0 } else { 1.0 };
    let radius = radius_override.unwrap_or_else(|| {
        let law_map = super::footprint::EdgeLawMapping::resolve(body, ask, info.edge);
        law_map.eval_radius_at(ask, t_ref, local_dihedral)
    });
    let ball_center_offset = (n0 + n1) * (side_sign * radius / denom);
    let is_chamfer = matches!(ask.size, crate::Size::Chamfer(_));
    let is_chord = is_chamfer || matches!(ask.section, scx_surface::blend::Section::Chord);
    let is_circle = !is_chord && matches!(ask.section, scx_surface::blend::Section::Circle);
    let (s0, s1) = if is_chamfer {
        if radius_override.is_none()
            && let Some([d0, d1]) =
                super::footprint::chamfer_setbacks(&ask.size, info.faces, local_dihedral)
        {
            (d0, d1)
        } else {
            (
                info.footprint.face_setbacks[0],
                info.footprint.face_setbacks[1],
            )
        }
    } else {
        let s = super::footprint::setback_for_radius(radius, local_dihedral);
        (s, s)
    };
    let chamfer_q0 = into0 * s0;
    let chamfer_q1 = into1 * s1;
    let chord = chamfer_q1 - chamfer_q0;
    let raw_ch_n = chord.cross(t_unit);
    let ch_len = raw_ch_n.length();
    let chamfer_normal = if ch_len > 1.0e-12 {
        let mut unit = Vec3::new(
            raw_ch_n.x / ch_len,
            raw_ch_n.y / ch_len,
            raw_ch_n.z / ch_len,
        );
        // Orient chord normal toward the sharp edge (`0 - chamfer_q0`).
        if (-chamfer_q0).dot(unit) < 0.0 {
            unit = Vec3::new(-unit.x, -unit.y, -unit.z);
        }
        unit
    } else {
        Vec3::new(0.0, 0.0, 0.0)
    };
    Some(CrossSectionWedge {
        edge_point,
        edge_tangent: t_unit,
        n0,
        n1,
        into0,
        into1,
        side_sign,
        ball_center_offset,
        radius,
        is_circle,
        is_chord,
        chamfer_q0,
        chamfer_normal,
    })
}

impl CrossSectionWedge {
    /// True iff 3D point `q` lies inside the blend's swept solid/arc region in this cross-section
    /// (not across air on the wrong side of a support face, not past the contact setbacks, and
    /// not strictly inside the uncut rolling-ball core behind a circular arc).
    fn contains_point(&self, q: Point3, tol: f64) -> bool {
        let v = q - self.edge_point;
        let v_perp = v - self.edge_tangent * v.dot(self.edge_tangent);
        // 1. Must lie on the active blend side of both support faces (not across air).
        if self.side_sign * v_perp.dot(self.n0) < -tol
            || self.side_sign * v_perp.dot(self.n1) < -tol
        {
            return false;
        }
        if self.is_chord {
            if self.chamfer_normal.length() <= 1.0e-12 {
                return true;
            }
            return (v_perp - self.chamfer_q0).dot(self.chamfer_normal) >= -tol;
        }
        // 2. Must lie within the contact-setback wedge.
        let rel_c = v_perp - self.ball_center_offset;
        if rel_c.dot(self.into0) > tol || rel_c.dot(self.into1) > tol {
            return false;
        }
        // 3. For circular rounds, must lie on the corner side of the blend arc (outside uncut ball core).
        if self.is_circle && rel_c.length() < self.radius - tol {
            return false;
        }
        true
    }
}

/// Exact Sutherland-Hodgman planar wedge-clipping proof for a planar obstacle face against a
/// straight blend edge bounded by two planar support faces.
fn planar_wedge_clip_assessment(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    obs: scx_brep::Face<'_>,
    res: f64,
) -> Option<ObstacleAssessment> {
    let Surface::Plane(obs_pl) = obs.surface() else {
        return None;
    };
    let f0 = body.face(info.faces[0])?;
    let f1 = body.face(info.faces[1])?;
    if !matches!(f0.surface(), Surface::Plane(_)) || !matches!(f1.surface(), Surface::Plane(_)) {
        return None;
    }
    let ev = body.edge(info.edge)?;
    let EdgeShape::Curve {
        curve: scx_curve::Curve::Line(e_line),
        interval,
    } = ev.shape()
    else {
        return None;
    };
    let outer = obs.loops().next()?;
    let mut poly: Vec<Point3> = Vec::new();
    for u in outer.uses() {
        match u.edge().shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            } => {
                poly.push(obs.surface().point(u.start_uv()));
            }
            EdgeShape::Collapsed => {}
            EdgeShape::Curve { .. } => return None,
        }
    }
    if poly.len() < 3 {
        return None;
    }

    let t_mid = 0.5 * (interval.min() + interval.max());
    let wedge =
        cross_section_wedge_with_radius(body, info, ask, t_mid, Some(info.footprint.r_eff_max))?;
    let p0 = e_line.point(interval.min());
    let p1 = e_line.point(interval.max());
    let edge_len = (p1 - p0).length();
    let p0_ext = p0 - wedge.edge_tangent * info.end_extension.start.run_on;
    let p1_ext = p1 + wedge.edge_tangent * info.end_extension.end.run_on;
    let tol = (res * 4.0).max(1.0e-5);

    // Clip outer polygon against the extended blend end bounds + actual flat end-face half-spaces
    // (when proved planar) + 2 support-face half-spaces.
    let mut clipped =
        clip_polygon_half_space(&poly, |q| (q - p0_ext).dot(wedge.edge_tangent) + tol);
    clipped = clip_polygon_half_space(&clipped, |q| (p1_ext - q).dot(wedge.edge_tangent) + tol);
    if let Some((vp_s, n_end_s)) = info.end_extension.start.end_plane {
        clipped = clip_polygon_half_space(&clipped, |q| tol - (q - vp_s).dot(n_end_s));
    }
    if let Some((vp_e, n_end_e)) = info.end_extension.end.end_plane {
        clipped = clip_polygon_half_space(&clipped, |q| tol - (q - vp_e).dot(n_end_e));
    }
    clipped = clip_polygon_half_space(&clipped, |q| wedge.side_sign * (q - p0).dot(wedge.n0) + tol);
    clipped = clip_polygon_half_space(&clipped, |q| wedge.side_sign * (q - p0).dot(wedge.n1) + tol);
    if wedge.is_chord {
        if wedge.chamfer_normal.length() > 1.0e-12 {
            clipped = clip_polygon_half_space(&clipped, |q| {
                let v = q - p0;
                let v_perp = v - wedge.edge_tangent * v.dot(wedge.edge_tangent);
                (v_perp - wedge.chamfer_q0).dot(wedge.chamfer_normal) + tol
            });
        }
    } else {
        clipped = clip_polygon_half_space(&clipped, |q| {
            let v = q - p0;
            let v_perp = v - wedge.edge_tangent * v.dot(wedge.edge_tangent);
            let rel_c = v_perp - wedge.ball_center_offset;
            tol - rel_c.dot(wedge.into0)
        });
        clipped = clip_polygon_half_space(&clipped, |q| {
            let v = q - p0;
            let v_perp = v - wedge.edge_tangent * v.dot(wedge.edge_tangent);
            let rel_c = v_perp - wedge.ball_center_offset;
            tol - rel_c.dot(wedge.into1)
        });
    }

    if clipped.is_empty() {
        return Some(if info.end_extension.is_unbounded() {
            ObstacleAssessment::Undecided
        } else {
            ObstacleAssessment::ProvedClear
        });
    }

    let uvb_opt = obs.uv_box();
    let uvb_ref = uvb_opt.as_ref();
    let is_on_trimmed = |q: Point3| -> bool {
        let inv = obs_pl.invert(q, uvb_ref);
        matches!(
            obs.contains_uv(inv.foot().at),
            Some(UvSide::Inside | UvSide::Near)
        )
    };

    // For non-constant `Size::Law` asks ONLY (never asymmetric `Size::Chamfer`), tighten the wedge
    // to the exact proved de Casteljau sub-interval maximum `r_sub_max` over the clipped polygon's
    // longitudinal `[t_lo, t_hi]` span via `EdgeLawMapping`, and verify any candidate witness
    // against the exact local cross-section wedge at its own `edge_t`.
    if matches!(ask.size, crate::Size::Law(_)) && info.footprint.is_variable() && edge_len > 1.0e-12
    {
        let law_map = super::footprint::EdgeLawMapping::resolve(body, ask, info.edge);
        let span = interval.max() - interval.min();
        let mut t_lo = interval.max();
        let mut t_hi = interval.min();
        for &q in &clipped {
            let raw_tau = ((q - p0).dot(wedge.edge_tangent) / edge_len).clamp(0.0, 1.0);
            let t_q = interval.min() + raw_tau * span;
            t_lo = t_lo.min(t_q);
            t_hi = t_hi.max(t_q);
        }
        let r_sub_max = law_map.max_radius_over(ask, t_lo, t_hi, info.dihedral_rad);
        let sub_wedge_opt =
            cross_section_wedge_with_radius(body, info, ask, t_mid, Some(r_sub_max));
        if let Some(sub_wedge) = sub_wedge_opt {
            if sub_wedge.is_chord {
                if sub_wedge.chamfer_normal.length() > 1.0e-12 {
                    clipped = clip_polygon_half_space(&clipped, |q| {
                        let v = q - p0;
                        let v_perp = v - sub_wedge.edge_tangent * v.dot(sub_wedge.edge_tangent);
                        (v_perp - sub_wedge.chamfer_q0).dot(sub_wedge.chamfer_normal) + tol
                    });
                }
            } else {
                clipped = clip_polygon_half_space(&clipped, |q| {
                    let v = q - p0;
                    let v_perp = v - sub_wedge.edge_tangent * v.dot(sub_wedge.edge_tangent);
                    let rel_c = v_perp - sub_wedge.ball_center_offset;
                    tol - rel_c.dot(sub_wedge.into0)
                });
                clipped = clip_polygon_half_space(&clipped, |q| {
                    let v = q - p0;
                    let v_perp = v - sub_wedge.edge_tangent * v.dot(sub_wedge.edge_tangent);
                    let rel_c = v_perp - sub_wedge.ball_center_offset;
                    tol - rel_c.dot(sub_wedge.into1)
                });
            }
            if clipped.is_empty() {
                return Some(if info.end_extension.is_unbounded() {
                    ObstacleAssessment::Undecided
                } else {
                    ObstacleAssessment::ProvedClear
                });
            }
            // By homothety of the constant-dihedral rolling-ball crescent about the edge,
            // `Crescent(r(t)) ⊆ Crescent(r_sub_max)` for every `r(t) <= r_sub_max`. If every
            // vertex of the convex clipped polygon lies strictly inside the convex ball core
            // `||q_perp - C(r_sub_max)|| < r_sub_max`, then the entire polygon misses
            // `Crescent(r_sub_max)` and therefore misses `Crescent(r(t))` for all `t in [t_lo, t_hi]`.
            if sub_wedge.is_circle {
                let any_in_crescent_max = clipped.iter().any(|&q| {
                    let v = q - p0;
                    let v_perp = v - sub_wedge.edge_tangent * v.dot(sub_wedge.edge_tangent);
                    (v_perp - sub_wedge.ball_center_offset).length() >= sub_wedge.radius - tol
                });
                if !any_in_crescent_max {
                    return Some(if info.end_extension.is_unbounded() {
                        ObstacleAssessment::Undecided
                    } else {
                        ObstacleAssessment::ProvedClear
                    });
                }
            }
        } else if clipped.is_empty() {
            return Some(if info.end_extension.is_unbounded() {
                ObstacleAssessment::Undecided
            } else {
                ObstacleAssessment::ProvedClear
            });
        }
        let mut any_in_unbounded_ext = false;
        let mut min_trimmed_d = f64::INFINITY;
        for &q in &clipped {
            let s_along = (q - p0).dot(wedge.edge_tangent);
            let tau_q = (s_along / edge_len).clamp(0.0, 1.0);
            let t_q = interval.min() + tau_q * span;
            let Some(local_w) = cross_section_wedge_at(body, info, ask, t_q) else {
                continue;
            };
            if !local_w.contains_point(q, tol) {
                continue;
            }
            let past_start = s_along < -tol;
            let past_end = (q - p1).dot(wedge.edge_tangent) > tol;
            if (past_start && info.end_extension.start.unbounded)
                || (past_end && info.end_extension.end.unbounded)
            {
                any_in_unbounded_ext = true;
            }
            if is_on_trimmed(q) {
                min_trimmed_d = min_trimmed_d.min(point_to_segment_distance(q, p0_ext, p1_ext));
            }
        }
        if any_in_unbounded_ext {
            return Some(ObstacleAssessment::Undecided);
        }
        return if min_trimmed_d.is_finite() {
            Some(ObstacleAssessment::Confirmed(min_trimmed_d))
        } else {
            Some(ObstacleAssessment::Undecided)
        };
    }

    let mut any_in_crescent = false;
    let mut any_in_unbounded_ext = false;
    let mut min_trimmed_d = f64::INFINITY;
    for &q in &clipped {
        let in_crescent = if wedge.is_circle {
            let v = q - p0;
            let v_perp = v - wedge.edge_tangent * v.dot(wedge.edge_tangent);
            (v_perp - wedge.ball_center_offset).length() >= wedge.radius - tol
        } else {
            true
        };
        if !in_crescent {
            continue;
        }
        any_in_crescent = true;
        let past_start = (q - p0).dot(wedge.edge_tangent) < -tol;
        let past_end = (q - p1).dot(wedge.edge_tangent) > tol;
        if (past_start && info.end_extension.start.unbounded)
            || (past_end && info.end_extension.end.unbounded)
        {
            any_in_unbounded_ext = true;
        }
        // Always verify clipped vertices against the trimmed face (protects both inner holes
        // and concave outer loops where half-space clip chords can cross exterior air).
        if is_on_trimmed(q) {
            min_trimmed_d = min_trimmed_d.min(point_to_segment_distance(q, p0_ext, p1_ext));
        }
    }

    if !any_in_crescent {
        // Convexity of `||q_perp - C||^2`: every vertex of `outer ∩ wedge` lies strictly inside
        // the uncut ball core, so every point of `obs ∩ wedge` misses the circular blend arc.
        return Some(if info.end_extension.is_unbounded() {
            ObstacleAssessment::Undecided
        } else {
            ObstacleAssessment::ProvedClear
        });
    }
    if any_in_unbounded_ext {
        return Some(ObstacleAssessment::Undecided);
    }
    if min_trimmed_d.is_finite() {
        Some(ObstacleAssessment::Confirmed(min_trimmed_d))
    } else {
        Some(ObstacleAssessment::Undecided)
    }
}

/// Full obstacle assessment combining proved trimmed-face distance lower bounds (extended along
/// any outward-leaning ends), exact planar wedge/ball-core separation, and swept-crescent witness
/// confirmation.
#[allow(clippy::too_many_arguments)]
fn assess_obstacle_against_blend(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    obs_face: FaceId,
    reach: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ObstacleAssessment, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let Some(bounds) =
        obstacle_clearance_bounds_extended_budgeted(body, info, obs_face, budget, stop)?
    else {
        return Ok(ObstacleAssessment::Undecided);
    };
    if bounds.lower_bound >= reach - res && !info.end_extension.is_unbounded() {
        return Ok(ObstacleAssessment::ProvedClear);
    }
    let Some(obs) = body.face(obs_face) else {
        return Ok(ObstacleAssessment::Undecided);
    };

    let tol = (res * 4.0).max(1.0e-5);
    let inside_end_planes = |q: Point3| -> bool {
        if let Some((vp_s, n_s)) = info.end_extension.start.end_plane
            && (q - vp_s).dot(n_s) > tol
        {
            return false;
        }
        if let Some((vp_e, n_e)) = info.end_extension.end.end_plane
            && (q - vp_e).dot(n_e) > tol
        {
            return false;
        }
        true
    };

    // Exact planar wedge + convex ball-core proof for polygonal planar obstacles on straight edges.
    if let Some(planar) = planar_wedge_clip_assessment(body, info, ask, obs, res) {
        return Ok(match planar {
            ObstacleAssessment::ProvedClear => ObstacleAssessment::ProvedClear,
            ObstacleAssessment::Confirmed(d) => {
                // Report the closest confirmed distance on the trimmed face inside the swept blend.
                let reported = bounds
                    .confirmed
                    .filter(|w| {
                        inside_end_planes(w.face_point)
                            && cross_section_wedge_at(body, info, ask, w.edge_t)
                                .is_some_and(|wg| wg.contains_point(w.face_point, tol))
                    })
                    .map_or(d, |w| w.distance.min(d));
                ObstacleAssessment::Confirmed(reported.max(bounds.lower_bound))
            }
            ObstacleAssessment::Undecided => ObstacleAssessment::Undecided,
        });
    }

    let is_var_law = matches!(ask.size, crate::Size::Law(_)) && info.footprint.is_variable();
    let law_map = super::footprint::EdgeLawMapping::resolve(body, ask, info.edge);
    let local_r_at = |edge_t: f64| -> f64 {
        if !is_var_law {
            return info.footprint.r_eff_max;
        }
        law_map.eval_radius_at(ask, edge_t, info.dihedral_rad)
    };
    let local_reach_at = |edge_t: f64| -> f64 {
        if !is_var_law {
            return reach;
        }
        let r_loc = local_r_at(edge_t);
        if !matches!(ask.size, crate::Size::Chamfer(_))
            && let Some(Ok(roll)) =
                coaxial_plane_sphere_roll(body, info.edge, info.faces, info.is_convex, r_loc)
        {
            return r_loc.max(roll.plane_setback).max(roll.sphere_chord_setback);
        }
        let s_loc = super::footprint::setback_for_radius(r_loc, info.dihedral_rad);
        r_loc.max(s_loc)
    };
    let point_in_section_at = |edge_t: f64, q: Point3| -> Option<bool> {
        if !matches!(ask.size, crate::Size::Chamfer(_))
            && let Some(Ok(roll)) = coaxial_plane_sphere_roll(
                body,
                info.edge,
                info.faces,
                info.is_convex,
                local_r_at(edge_t),
            )
        {
            return Some(roll.contains_point(q, tol));
        }
        cross_section_wedge_at(body, info, ask, edge_t).map(|wg| wg.contains_point(q, tol))
    };

    if let Some(w) = bounds.confirmed
        && w.distance < local_reach_at(w.edge_t) - res
        && inside_end_planes(w.face_point)
    {
        if let Some(inside) = point_in_section_at(w.edge_t, w.face_point) {
            if inside {
                return Ok(if info.end_extension.is_unbounded() {
                    ObstacleAssessment::Undecided
                } else {
                    ObstacleAssessment::Confirmed(w.distance)
                });
            }
        } else if !is_var_law {
            return Ok(if info.end_extension.is_unbounded() {
                ObstacleAssessment::Undecided
            } else {
                ObstacleAssessment::Confirmed(w.distance)
            });
        }
    }

    // Check trimmed boundary edges of `obs` for any witness entering the swept blend crescent.
    if let Some(ev) = body.edge(info.edge)
        && let EdgeShape::Curve { curve, interval } = ev.shape()
    {
        let query_ivl = if info.end_extension.has_extension() {
            if let scx_curve::Curve::Line(line) = curve {
                let span = interval.max() - interval.min();
                let len = (line.point(interval.max()) - line.point(interval.min())).length();
                let speed = if span.abs() > 1.0e-15 {
                    len / span
                } else {
                    1.0
                };
                if speed.is_finite() && speed > 1.0e-12 {
                    scx_num::extent1d::Extent1d::new(
                        interval.min() - info.end_extension.start.run_on / speed,
                        interval.max() + info.end_extension.end.run_on / speed,
                    )
                    .unwrap_or(*interval)
                } else {
                    *interval
                }
            } else if let Some((_, ext_min, ext_max)) =
                super::gear1::extended_circle_interval(body, &info)
            {
                scx_num::extent1d::Extent1d::new(ext_min, ext_max).unwrap_or(*interval)
            } else {
                *interval
            }
        } else {
            *interval
        };
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        let mut best_in_crescent = f64::INFINITY;
        for u in obs.uses() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let be = u.edge().id();
            if !seen.insert(be) {
                continue;
            }
            let EdgeShape::Curve {
                curve: b_curve,
                interval: b_ivl,
            } = u.edge().shape()
            else {
                continue;
            };
            let subs = 16_u32;
            let blo = b_ivl.min();
            let bspan = b_ivl.max() - blo;
            for k in 0..=subs {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let bt = blo + bspan * (f64::from(k) / f64::from(subs));
                let bp = b_curve.point(bt);
                if let Some((et, dist)) = closest_param_on_curve(curve, query_ivl, bp)
                    && dist < local_reach_at(et) - res
                    && inside_end_planes(bp)
                    && point_in_section_at(et, bp).unwrap_or(false)
                {
                    best_in_crescent = best_in_crescent.min(dist);
                }
            }
        }
        if best_in_crescent.is_finite() {
            return Ok(if info.end_extension.is_unbounded() {
                ObstacleAssessment::Undecided
            } else {
                ObstacleAssessment::Confirmed(best_in_crescent.max(bounds.lower_bound))
            });
        }
    }

    Ok(ObstacleAssessment::Undecided)
}

fn axis_gap(lo: f64, hi: f64, b_lo: f64, b_hi: f64) -> f64 {
    if hi < b_lo {
        b_lo - hi
    } else if b_hi < lo {
        lo - b_hi
    } else {
        0.0
    }
}

fn box_to_point_distance(enc: Point3<scx_num::interval::Ivl>, p: Point3) -> f64 {
    let dx = axis_gap(enc.x.lo, enc.x.hi, p.x, p.x);
    let dy = axis_gap(enc.y.lo, enc.y.hi, p.y, p.y);
    let dz = axis_gap(enc.z.lo, enc.z.hi, p.z, p.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn box_to_box_distance(enc: Point3<scx_num::interval::Ivl>, bmin: Point3, bmax: Point3) -> f64 {
    let dx = axis_gap(enc.x.lo, enc.x.hi, bmin.x, bmax.x);
    let dy = axis_gap(enc.y.lo, enc.y.hi, bmin.y, bmax.y);
    let dz = axis_gap(enc.z.lo, enc.z.hi, bmin.z, bmax.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn box_to_segment_lower_bound(enc: Point3<scx_num::interval::Ivl>, a: Point3, b: Point3) -> f64 {
    let bmin = Point3::new(enc.x.lo, enc.y.lo, enc.z.lo);
    let bmax = Point3::new(enc.x.hi, enc.y.hi, enc.z.hi);
    segment_to_box_distance(a, b, bmin, bmax)
}

/// Exact minimum Euclidean distance between line segment `[p0, p1]` and axis-aligned box `[bmin, bmax]`.
fn segment_to_box_distance(p0: Point3, p1: Point3, bmin: Point3, bmax: Point3) -> f64 {
    let d = p1 - p0;
    let axes = [
        (p0.x, d.x, bmin.x, bmax.x),
        (p0.y, d.y, bmin.y, bmax.y),
        (p0.z, d.z, bmin.z, bmax.z),
    ];

    // Collect breakpoints in `[0, 1]` where `p_i(t)` crosses `bmin_i` or `bmax_i`.
    let mut breaks = Vec::with_capacity(8);
    breaks.push(0.0_f64);
    breaks.push(1.0_f64);
    for (p0_i, d_i, lo_i, hi_i) in axes {
        if d_i.abs() > 1.0e-15 {
            for target in [lo_i, hi_i] {
                let t = (target - p0_i) / d_i;
                if t > 0.0 && t < 1.0 {
                    breaks.push(t);
                }
            }
        }
    }
    breaks.sort_by(f64::total_cmp);

    let eval_d2 = |t: f64| -> f64 {
        let mut s = 0.0;
        for (p0_i, d_i, lo_i, hi_i) in axes {
            let x = p0_i + t * d_i;
            let g = if x < lo_i {
                lo_i - x
            } else if x > hi_i {
                x - hi_i
            } else {
                0.0
            };
            s += g * g;
        }
        s
    };

    let mut best_d2 = f64::INFINITY;
    for &t in &breaks {
        best_d2 = best_d2.min(eval_d2(t));
    }
    // On each open interval between consecutive breakpoints, the active clamping sign per axis is
    // constant, so `eval_d2(t)` is a single convex quadratic whose stationary point is closed-form.
    for w in breaks.windows(2) {
        let (Some(&ta), Some(&tb)) = (w.first(), w.get(1)) else {
            continue;
        };
        if tb - ta <= 1.0e-15 {
            continue;
        }
        let tm = 0.5 * (ta + tb);
        let mut num = 0.0;
        let mut den = 0.0;
        for (p0_i, d_i, lo_i, hi_i) in axes {
            let xm = p0_i + tm * d_i;
            let target = if xm < lo_i {
                Some(lo_i)
            } else if xm > hi_i {
                Some(hi_i)
            } else {
                None
            };
            if let Some(bound) = target {
                num += (bound - p0_i) * d_i;
                den += d_i * d_i;
            }
        }
        if den > 1.0e-18 {
            let t_star = (num / den).clamp(ta, tb);
            best_d2 = best_d2.min(eval_d2(t_star));
        }
    }
    best_d2.max(0.0).sqrt()
}

fn curve_to_point_lower_bound(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    p: Point3,
) -> Option<f64> {
    if let scx_curve::Curve::Line(line) = curve {
        let d =
            point_to_segment_distance(p, line.point(interval.min()), line.point(interval.max()));
        return d.is_finite().then_some(d);
    }
    let subs = 16_u32;
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut best = f64::INFINITY;
    for k in 0..subs {
        let t0 = lo + span * (f64::from(k) / f64::from(subs));
        let t1 = lo + span * (f64::from(k + 1) / f64::from(subs));
        let enc = curve.enclose_over(t0, t1);
        let d = box_to_point_distance(enc, p);
        if !d.is_finite() {
            return None;
        }
        best = best.min(d);
    }
    best.is_finite().then_some(best)
}

fn curve_to_segment_lower_bound(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    a: Point3,
    b: Point3,
) -> Option<f64> {
    if let scx_curve::Curve::Line(line) = curve {
        let d = segment_to_segment_distance(
            line.point(interval.min()),
            line.point(interval.max()),
            a,
            b,
        );
        return d.is_finite().then_some(d);
    }
    let subs = 16_u32;
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut best = f64::INFINITY;
    for k in 0..subs {
        let t0 = lo + span * (f64::from(k) / f64::from(subs));
        let t1 = lo + span * (f64::from(k + 1) / f64::from(subs));
        let enc = curve.enclose_over(t0, t1);
        let d = box_to_segment_lower_bound(enc, a, b);
        if !d.is_finite() {
            return None;
        }
        best = best.min(d);
    }
    best.is_finite().then_some(best)
}

fn curve_to_line_lower_bound(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    line_o: Point3,
    line_dir: Vec3,
) -> Option<f64> {
    // Project curve sub-enclosures onto the infinite line's perpendicular plane.
    let subs = if matches!(curve, scx_curve::Curve::Line(_)) {
        1_u32
    } else {
        16_u32
    };
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut best = f64::INFINITY;
    for k in 0..subs {
        let t0 = lo + span * (f64::from(k) / f64::from(subs));
        let t1 = lo + span * (f64::from(k + 1) / f64::from(subs));
        let d = if let scx_curve::Curve::Line(line) = curve {
            let p0 = line.point(t0);
            let p1 = line.point(t1);
            // Distance between segment `[p0, p1]` and infinite line `(line_o, line_dir)`:
            // project endpoints into the plane orthogonal to `line_dir` and take distance to origin.
            let v0 = p0 - line_o;
            let v1 = p1 - line_o;
            let q0 = v0 - line_dir * v0.dot(line_dir);
            let q1 = v1 - line_dir * v1.dot(line_dir);
            point_to_segment_distance(
                Point3::ORIGIN,
                Point3::new(q0.x, q0.y, q0.z),
                Point3::new(q1.x, q1.y, q1.z),
            )
        } else {
            let enc = curve.enclose_over(t0, t1);
            let c = Point3::new(
                0.5 * (enc.x.lo + enc.x.hi),
                0.5 * (enc.y.lo + enc.y.hi),
                0.5 * (enc.z.lo + enc.z.hi),
            );
            let hx = 0.5 * (enc.x.hi - enc.x.lo).abs();
            let hy = 0.5 * (enc.y.hi - enc.y.lo).abs();
            let hz = 0.5 * (enc.z.hi - enc.z.lo).abs();
            let half_diag = (hx * hx + hy * hy + hz * hz).sqrt();
            let v = c - line_o;
            let perp = (v - line_dir * v.dot(line_dir)).length();
            (perp - half_diag).max(0.0)
        };
        if !d.is_finite() {
            return None;
        }
        best = best.min(d);
    }
    best.is_finite().then_some(best)
}

fn curve_to_box_lower_bound(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    bmin: Point3,
    bmax: Point3,
) -> Option<f64> {
    if let scx_curve::Curve::Line(line) = curve {
        let d = segment_to_box_distance(
            line.point(interval.min()),
            line.point(interval.max()),
            bmin,
            bmax,
        );
        return d.is_finite().then_some(d);
    }
    let subs = 16_u32;
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut best = f64::INFINITY;
    for k in 0..subs {
        let t0 = lo + span * (f64::from(k) / f64::from(subs));
        let t1 = lo + span * (f64::from(k + 1) / f64::from(subs));
        let enc = curve.enclose_over(t0, t1);
        let d = box_to_box_distance(enc, bmin, bmax);
        if !d.is_finite() {
            return None;
        }
        best = best.min(d);
    }
    best.is_finite().then_some(best)
}

/// Certified scalar projection interval `[min, max]` of `curve(t) · unit_dir` over `interval`,
/// widened outward by floating-point / linear-NURBS error so separating-slab lower bounds stay
/// strictly certified and rotation-invariant.
fn curve_range_along(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    unit_dir: Vec3,
) -> Option<(f64, f64)> {
    let dot_pt = |p: Point3| p.x * unit_dir.x + p.y * unit_dir.y + p.z * unit_dir.z;
    if let scx_curve::Curve::Line(line) = curve {
        let d0 = dot_pt(line.point(interval.min()));
        let d1 = dot_pt(line.point(interval.max()));
        let scale = 1.0 + d0.abs().max(d1.abs());
        let pad = 32.0 * f64::EPSILON * scale;
        let lo = d0.min(d1) - pad;
        let hi = d0.max(d1) + pad;
        return (lo.is_finite() && hi.is_finite()).then_some((lo, hi));
    }
    if let scx_curve::Curve::Nurbs(nc) = curve
        && nc.is_line(1.0e-7)
    {
        let d0 = dot_pt(curve.point(interval.min()));
        let d1 = dot_pt(curve.point(interval.max()));
        let pad = 1.0e-7 + 32.0 * f64::EPSILON * (1.0 + d0.abs().max(d1.abs()));
        let lo = d0.min(d1) - pad;
        let hi = d0.max(d1) + pad;
        return (lo.is_finite() && hi.is_finite()).then_some((lo, hi));
    }
    if let scx_curve::Curve::Circle(circ) = curve {
        let r = circ.radius().mm();
        let subs = 16_u32;
        let lo_t = interval.min();
        let span = interval.max() - lo_t;
        let dt = (span / f64::from(subs)).abs();
        let half_rad = if dt >= 2.0 * std::f64::consts::PI {
            2.0 * r
        } else {
            2.0 * r * scx_num::fmath::sin(0.25 * dt)
        };
        let mut min_v = f64::INFINITY;
        let mut max_v = f64::NEG_INFINITY;
        for k in 0..subs {
            let tm = lo_t + span * ((f64::from(k) + 0.5) / f64::from(subs));
            let d = dot_pt(circ.point(tm));
            min_v = min_v.min(d - half_rad);
            max_v = max_v.max(d + half_rad);
        }
        return (min_v.is_finite() && max_v.is_finite()).then_some((min_v, max_v));
    }
    let subs = 16_u32;
    let lo_t = interval.min();
    let span = interval.max() - lo_t;
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    for k in 0..subs {
        let t0 = lo_t + span * (f64::from(k) / f64::from(subs));
        let t1 = lo_t + span * (f64::from(k + 1) / f64::from(subs));
        let enc = curve.enclose_over(t0, t1);
        let c = Point3::new(
            0.5 * (enc.x.lo + enc.x.hi),
            0.5 * (enc.y.lo + enc.y.hi),
            0.5 * (enc.z.lo + enc.z.hi),
        );
        let hx = 0.5 * (enc.x.hi - enc.x.lo).abs();
        let hy = 0.5 * (enc.y.hi - enc.y.lo).abs();
        let hz = 0.5 * (enc.z.hi - enc.z.lo).abs();
        let rad = hx * unit_dir.x.abs() + hy * unit_dir.y.abs() + hz * unit_dir.z.abs();
        let dc = dot_pt(c);
        min_v = min_v.min(dc - rad);
        max_v = max_v.max(dc + rad);
    }
    (min_v.is_finite() && max_v.is_finite()).then_some((min_v, max_v))
}

fn curve_to_plane_lower_bound(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    plane_o: Point3,
    plane_n: Vec3,
) -> Option<f64> {
    if let scx_curve::Curve::Line(line) = curve {
        let d0 = (line.point(interval.min()) - plane_o).dot(plane_n);
        let d1 = (line.point(interval.max()) - plane_o).dot(plane_n);
        let lb = if d0 * d1 <= 0.0 {
            0.0
        } else {
            d0.abs().min(d1.abs())
        };
        return lb.is_finite().then_some(lb);
    }
    if let scx_curve::Curve::Circle(circ) = curve {
        let r = circ.radius().mm();
        let subs = 16_u32;
        let lo = interval.min();
        let span = interval.max() - lo;
        let dt = (span / f64::from(subs)).abs();
        let half_rad = if dt >= 2.0 * std::f64::consts::PI {
            2.0 * r
        } else {
            2.0 * r * scx_num::fmath::sin(0.25 * dt)
        };
        let mut best = f64::INFINITY;
        for k in 0..subs {
            let tm = lo + span * ((f64::from(k) + 0.5) / f64::from(subs));
            let mid = circ.point(tm);
            let d = ((mid - plane_o).dot(plane_n).abs() - half_rad).max(0.0);
            if !d.is_finite() {
                return None;
            }
            best = best.min(d);
        }
        return best.is_finite().then_some(best);
    }
    let subs = 16_u32;
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut best = f64::INFINITY;
    for k in 0..subs {
        let t0 = lo + span * (f64::from(k) / f64::from(subs));
        let t1 = lo + span * (f64::from(k + 1) / f64::from(subs));
        let enc = curve.enclose_over(t0, t1);
        let c = Point3::new(
            0.5 * (enc.x.lo + enc.x.hi),
            0.5 * (enc.y.lo + enc.y.hi),
            0.5 * (enc.z.lo + enc.z.hi),
        );
        let hx = 0.5 * (enc.x.hi - enc.x.lo).abs();
        let hy = 0.5 * (enc.y.hi - enc.y.lo).abs();
        let hz = 0.5 * (enc.z.hi - enc.z.lo).abs();
        let rad = hx * plane_n.x.abs() + hy * plane_n.y.abs() + hz * plane_n.z.abs();
        let d = ((c - plane_o).dot(plane_n).abs() - rad).max(0.0);
        if !d.is_finite() {
            return None;
        }
        best = best.min(d);
    }
    best.is_finite().then_some(best)
}

/// Proved, rotation-invariant lower bound from `curve` to the finite rectangle
/// `[uv_min.x, uv_max.x] x [uv_min.y, uv_max.y]` in `frame`'s local plane (`z = 0`).
fn curve_to_plane_rect_lower_bound(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    frame: &scx_num::frame::Frame,
    uv_min: Point2,
    uv_max: Point2,
) -> Option<f64> {
    let o = frame.origin();
    let ux = frame.x().as_vec();
    let uy = frame.y().as_vec();
    let uz = frame.z().as_vec();
    let rect_min = Point3::new(uv_min.x, uv_min.y, 0.0);
    let rect_max = Point3::new(uv_max.x, uv_max.y, 0.0);

    if let scx_curve::Curve::Line(line) = curve {
        let to_local = |p: Point3| -> Point3 {
            let d = p - o;
            Point3::new(d.dot(ux), d.dot(uy), d.dot(uz))
        };
        let q0 = to_local(line.point(interval.min()));
        let q1 = to_local(line.point(interval.max()));
        let d = segment_to_box_distance(q0, q1, rect_min, rect_max);
        return d.is_finite().then_some(d);
    }

    if let scx_curve::Curve::Circle(circ) = curve {
        let r = circ.radius().mm();
        let subs = 16_u32;
        let lo = interval.min();
        let span = interval.max() - lo;
        let dt = (span / f64::from(subs)).abs();
        let half_rad = if dt >= 2.0 * std::f64::consts::PI {
            2.0 * r
        } else {
            2.0 * r * scx_num::fmath::sin(0.25 * dt)
        };
        let mut best = f64::INFINITY;
        for k in 0..subs {
            let tm = lo + span * ((f64::from(k) + 0.5) / f64::from(subs));
            let d_c = circ.point(tm) - o;
            let cx_l = d_c.dot(ux);
            let cy_l = d_c.dot(uy);
            let cz_l = d_c.dot(uz);
            let gx = axis_gap(cx_l, cx_l, rect_min.x, rect_max.x);
            let gy = axis_gap(cy_l, cy_l, rect_min.y, rect_max.y);
            let gz = cz_l.abs();
            let dist = ((gx * gx + gy * gy + gz * gz).sqrt() - half_rad).max(0.0);
            if !dist.is_finite() {
                return None;
            }
            best = best.min(dist);
        }
        return best.is_finite().then_some(best);
    }

    let subs = 16_u32;
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut best = f64::INFINITY;
    for k in 0..subs {
        let t0 = lo + span * (f64::from(k) / f64::from(subs));
        let t1 = lo + span * (f64::from(k + 1) / f64::from(subs));
        let enc = curve.enclose_over(t0, t1);
        let c = Point3::new(
            0.5 * (enc.x.lo + enc.x.hi),
            0.5 * (enc.y.lo + enc.y.hi),
            0.5 * (enc.z.lo + enc.z.hi),
        );
        let hx = 0.5 * (enc.x.hi - enc.x.lo).abs();
        let hy = 0.5 * (enc.y.hi - enc.y.lo).abs();
        let hz = 0.5 * (enc.z.hi - enc.z.lo).abs();
        let d_c = c - o;
        let cx_l = d_c.dot(ux);
        let cy_l = d_c.dot(uy);
        let cz_l = d_c.dot(uz);
        let ex = hx * ux.x.abs() + hy * ux.y.abs() + hz * ux.z.abs();
        let ey = hx * uy.x.abs() + hy * uy.y.abs() + hz * uy.z.abs();
        let ez = hx * uz.x.abs() + hy * uz.y.abs() + hz * uz.z.abs();
        let gx = axis_gap(cx_l - ex, cx_l + ex, rect_min.x, rect_max.x);
        let gy = axis_gap(cy_l - ey, cy_l + ey, rect_min.y, rect_max.y);
        let gz = axis_gap(cz_l - ez, cz_l + ez, 0.0, 0.0);
        let dist = (gx * gx + gy * gy + gz * gz).sqrt();
        if !dist.is_finite() {
            return None;
        }
        best = best.min(dist);
    }
    best.is_finite().then_some(best)
}

/// Proved, rotation-invariant `(lower_bound, upper_bound)` on the minimum Euclidean distance
/// from `curve` over `interval` to a torus `(tor_o, tor_ax, major, minor)` via best-first
/// 1-Lipschitz branch-and-bound (converges to `ub - lb <= 1e-5`).
#[allow(clippy::too_many_arguments)]
fn curve_to_torus_bounds(
    curve: &scx_curve::Curve,
    interval: scx_num::extent1d::Extent1d,
    tor_o: Point3,
    tor_ax: Vec3,
    major: f64,
    minor: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let point_dist = |p: Point3| -> f64 {
        let v = p - tor_o;
        let axial = v.dot(tor_ax);
        let radial = (v - tor_ax * axial).length();
        (scx_num::fmath::hypot(radial - major, axial) - minor).abs()
    };

    let lo = interval.min();
    let hi = interval.max();
    if !lo.is_finite() || !hi.is_finite() {
        return Ok(None);
    }

    let mut best_ub = point_dist(curve.point(lo))
        .min(point_dist(curve.point(hi)))
        .min(point_dist(curve.point(0.5 * (lo + hi))));
    if !best_ub.is_finite() {
        return Ok(None);
    }

    let eval_interval = |t0: f64, t1: f64, ub: &mut f64| -> Option<f64> {
        let mid_t = 0.5 * (t0 + t1);
        let dm = point_dist(curve.point(mid_t));
        if !dm.is_finite() {
            return None;
        }
        *ub = ub.min(dm);
        let lb = if let scx_curve::Curve::Line(line) = curve {
            // Exact rotation-invariant half-length of the line sub-segment (1-Lipschitz bound).
            let half_len = 0.5 * (line.point(t1) - line.point(t0)).length();
            (dm - half_len).max(0.0)
        } else {
            let enc = curve.enclose_over(t0, t1);
            let c = Point3::new(
                0.5 * (enc.x.lo + enc.x.hi),
                0.5 * (enc.y.lo + enc.y.hi),
                0.5 * (enc.z.lo + enc.z.hi),
            );
            let hx = 0.5 * (enc.x.hi - enc.x.lo).abs();
            let hy = 0.5 * (enc.y.hi - enc.y.lo).abs();
            let hz = 0.5 * (enc.z.hi - enc.z.lo).abs();
            let half_diag = (hx * hx + hy * hy + hz * hz).sqrt();
            (point_dist(c) - half_diag).max(0.0)
        };
        lb.is_finite().then_some(lb)
    };

    let mut frontier: Vec<(f64, f64, f64)> = Vec::with_capacity(64);
    let Some(init_lb) = eval_interval(lo, hi, &mut best_ub) else {
        return Ok(None);
    };
    frontier.push((lo, hi, init_lb));

    for _ in 0..128 {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        // Pick active sub-interval with smallest lower bound.
        let mut best_idx: Option<usize> = None;
        let mut min_lb = f64::INFINITY;
        for (i, &(_, _, lb)) in frontier.iter().enumerate() {
            if lb < min_lb {
                min_lb = lb;
                best_idx = Some(i);
            }
        }
        let Some(idx) = best_idx else {
            break;
        };
        if best_ub - min_lb <= 1.0e-5 {
            return Ok(Some((min_lb.min(best_ub), best_ub)));
        }
        let (t0, t1, lb) = frontier.swap_remove(idx);
        if lb >= best_ub - 1.0e-5 || (t1 - t0).abs() <= 1.0e-12 {
            frontier.push((t0, t1, lb));
            break;
        }
        let tm = 0.5 * (t0 + t1);
        let Some(lb_l) = eval_interval(t0, tm, &mut best_ub) else {
            return Ok(None);
        };
        let Some(lb_r) = eval_interval(tm, t1, &mut best_ub) else {
            return Ok(None);
        };
        if lb_l < best_ub {
            frontier.push((t0, tm, lb_l));
        }
        if lb_r < best_ub {
            frontier.push((tm, t1, lb_r));
        }
    }

    let final_lb = frontier
        .iter()
        .map(|&(_, _, lb)| lb)
        .fold(best_ub, f64::min)
        .min(best_ub);
    Ok((final_lb.is_finite() && best_ub.is_finite()).then_some((final_lb, best_ub)))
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

    // Project cliff endpoints onto blend chord axis and verify positive span overlap
    // (accepting both full-span far edges and multi-piece subdivided far sides where each piece
    // covers a sub-span of `blend_edge`).
    let s0 = (c0 - b0).dot(dir_b);
    let s1 = (c1 - b0).dot(dir_b);
    let c_lo = s0.min(s1);
    let c_hi = s0.max(s1);
    let overlap = (c_hi.min(len_b) - c_lo.max(0.0)).max(0.0);
    overlap > 1.0e-5 * len_b.max(1.0)
}

#[cfg(test)]
mod tests {
    use scx_curve::{Circle, Curve};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    #[test]
    fn tilted_circle_cylinder_lower_bound_never_exceeds_witness() {
        let tilt = 1.0e-6_f64;
        let c_ax = Vec3::new(0.0, -fmath::sin(tilt), fmath::cos(tilt));
        let frame_res = Frame::new(Point3::new(0.0, 0.0, -0.005), c_ax, Vec3::X);
        assert!(frame_res.is_some(), "tilted frame should be valid");
        let Some(frame) = frame_res else {
            return;
        };
        let circ_res = Circle::new(frame, Length::from_mm(10_000.001), Sense::Forward);
        assert!(circ_res.is_ok(), "circle should be valid");
        let Ok(circ) = circ_res else {
            return;
        };
        let curve = Curve::Circle(circ);
        let ivl_res = Extent1d::new(0.0, 2.0 * std::f64::consts::PI);
        assert!(ivl_res.is_some(), "extent should be valid");
        let Some(ivl) = ivl_res else {
            return;
        };

        let o = Point3::ORIGIN;
        let ax = Vec3::Z;
        let r = 10_000.0_f64;
        let (v_lo, v_hi) = (0.0_f64, 1.0_f64);

        // Compute the exact same parallel-axis bound formula used in `obstacle_clearance_bounds_on_curve`.
        let dot = circ.frame().z().as_vec().dot(ax).abs().min(1.0);
        assert!(dot >= 1.0 - 1.0e-12);
        let circ_r = circ.radius().mm();
        let sin_tilt = circ.frame().z().as_vec().cross(ax).length();
        let ax_err = circ_r * sin_tilt + 1.0e-12 * circ_r.max(1.0);
        let rad_err = circ_r * (1.0 - dot).max(0.0) + 1.0e-12 * circ_r.max(1.0);
        let v = circ.frame().origin() - o;
        let z_c = v.dot(ax);
        let d_ax = (super::axis_gap(z_c, z_c, v_lo, v_hi) - ax_err).max(0.0);
        let d_rad_o = (v - ax * z_c).length();
        let d_rad = (((circ_r - r).abs() - d_rad_o).max(d_rad_o - circ_r - r) - rad_err).max(0.0);
        let lb = fmath::hypot(d_ax, d_rad);

        // True witness at circle point crossing z = 0 (phi = asin(0.005 / (10000.001 * sin(tilt))) = pi/6):
        let phi = std::f64::consts::FRAC_PI_6;
        let p = curve.point(phi);
        let z_clamped = p.z.clamp(v_lo, v_hi);
        let witness = fmath::hypot(p.z - z_clamped, (fmath::hypot(p.x, p.y) - r).abs());
        assert!(
            lb <= witness + 1.0e-12,
            "tilted circle-cylinder lower bound {lb} exceeded true witness {witness} (ivl={ivl:?})"
        );
    }
}
