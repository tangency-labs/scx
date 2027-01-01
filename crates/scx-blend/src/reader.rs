// Written for solidcorex. Apache-2.0.
//! Single-pass read-only fact reader for the rule-based blend planner
//! (`blend-selection-gist.md` §3, §8; PR #4510 review fixes #4–#12).
//!
//! [`read_facts`] inspects a normalized body (`&Brep`) without making any B-Rep mutations and
//! without invoking any geometric builder. It produces a deterministic [`PartFacts`] snapshot:
//! - Per-edge independent `[FootFact; 2]` and `[ObstacleFact; 2]` (side 0 and side 1).
//! - Per-edge independent `[EndFact; 2]` and `[LegacyEndRule; 2]` read from [`crate::blend_ends`]
//!   (`OldRule` + `BlendEnd::rises`, never guessing unreadable ends and never misclassifying a
//!   leaning wall as a rising top).
//! - Network-level [`NetworkFitFact`]s (parallel colliding ribs, isolated vs. at-corner low-step
//!   pairs, exact full-round touches, used-up flat tops, whole-part limits).
//! - Pure-geometric [`CornerNodeFact`]s (`C1`, `C2` Path A with exact common-ball verification
//!   across all incident planes vs. Path B general hole, and mixed corners).
//! - Pre-read builder payloads for whole-body builders already on `main` (`taken_whole`,
//!   `used_up`, `keep_features`).
//!
//! **Currently live vs. reserved rule-table rows (review #5):**
//! - Live readers populate: all `FootFact` variants except `PastSharpOutUnheldOrTangentChain`
//!   outside open tangent-chain cliffs; `ObstacleFact::{Clear, Boss, Wall, VoidPartialInStrip}`;
//!   `EndFact::{EntersSolid, EndTurnGt10Deg, EndTurnLe10Deg, WideningOpening, RisingTopBesideEnd,
//!   OnEarlierRound, RunsIntoCorner, ClosedLoop}`; `FitFact::{BandsApart, ParallelRibOverlap,
//!   LowStepMixedOverlapIsolated, LowStepMixedOverlapAtCorner, FaceUsedUpExact,
//!   FaceConsumedBySingleEdge, WholePartConsumed}`; and all 7 `CornerFact` variants.
//! - Reserved rows whose dedicated readers are not built yet (`StandingOverEnd`,
//!   `SeparatedByShortSharpPiece`, `UsedUpBeforeTurn`, `EndsCrossOnStrip`,
//!   `NarrowFlatEqualOverlap`, `NarrowFlatUnequalOverlap`, `TwoRoundsCantBothHoldFarEdge`,
//!   `LowStepNarrowLowerFlat`, `GeneralMixedBandOverlap`, `VoidWholeInsideStrip`) remain closed
//!   and exhaustively tested in [`crate::rules`]; any body needing them routes cleanly to
//!   [`crate::blend_with`] whole under Option (a).
//!
//! Whenever a required fact cannot be determined, [`read_facts`] returns
//! `Err(ReaderError::Unread(UnreadFact::...))` carrying the exact fact kind and entity IDs, and
//! never silently coerces it to `false` or defaults it to another variant.

use core::f64::consts::PI;
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::spatial::{SpatialSiteOracle, canonicalize_candidates};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::ends::{BlendEnd, EndChoice, NoChoice};
use crate::normal_form::{NormSummary, Normalized};
use crate::rules::{
    CornerFact, EndFact, FitFact, FootFact, LegacyEndRule, ObstacleFact, UnreadFact,
};
use crate::tier3::gear1::{
    Gear1Verdict, SMOOTH_G1_ANGLE_RAD, curve_tangent_unit, edge_dihedral_and_convexity,
    face_outward_normal, is_smooth_seam,
};
use crate::tier3::{RefinedPlan, build_tier3_scene, refine_candidates};
use crate::{BlendAsk, BlendOptions, InsertError, Size};

/// 10-degree end-turn boundary (`#1`–`#6`: `EndTurnGt10Deg` vs. `EndTurnLe10Deg`).
const TEN_DEG_RAD: f64 = 10.0 * PI / 180.0;

/// Error returned by the single-pass read-only [`read_facts_on_budget`] phase.
#[derive(Debug)]
pub enum ReaderError {
    /// A required geometric or topological fact could not be read (`§10 Q#4`, review #8 & #11).
    Unread(UnreadFact),
    /// An underlying kernel error (budget exhausted, stopped, invalid end pick, or other document).
    Insert(Box<InsertError>),
}

impl ReaderError {
    /// Convert this reader error into an [`InsertError`] preserving the exact [`UnreadFact`]
    /// kind and offending entity IDs (review #11).
    #[must_use]
    pub fn into_insert_error(self) -> InsertError {
        match self {
            Self::Insert(e) => *e,
            Self::Unread(unread) => InsertError::UnreadFact(Box::new(unread)),
        }
    }
}

impl fmt::Display for ReaderError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unread(u) => write!(f, "unread blend fact: {u}"),
            Self::Insert(e) => write!(f, "{e}"),
        }
    }
}

impl From<InsertError> for ReaderError {
    fn from(e: InsertError) -> Self {
        Self::Insert(Box::new(e))
    }
}

/// All read-only facts collected for one selected edge.
///
/// When returned by [`crate::read_blend_facts`] or [`crate::plan_blend_rules`], every entity ID
/// (`edge`, `caller_edges`, `faces`, `end_vertices`) is translated back to the caller's input
/// body; if normalization joined two or more caller edges into one normalized edge, `caller_edges`
/// lists all of them in ascending order.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeFacts {
    /// Primary selected edge ID (translated back to caller body by public inspection APIs).
    pub edge: EdgeId,
    /// All caller-body edge IDs represented by this edge (contains multiple IDs when normalization
    /// joined bare-vertex or co-surface-split pieces into one edge).
    pub caller_edges: Vec<EdgeId>,
    /// Originating ask index in the normalized asks slice.
    pub ask_index: usize,
    /// Support faces in canonical `[min, max]` order (`[f0, f0]` when `is_free_sheet_edge`).
    pub faces: [FaceId; 2],
    /// Whether this edge is a free sheet boundary edge (only one incident face; `#303`).
    pub is_free_sheet_edge: bool,
    /// Whether the bend is convex (`true`: removes material) or concave (`false`: adds material).
    pub is_convex: bool,
    /// Independent per-foot facts for side 0 (`faces[0]`) and side 1 (`faces[1]`).
    pub feet: [FootFact; 2],
    /// Independent per-foot orthogonal obstacle facts for side 0 and side 1.
    pub obstacles: [ObstacleFact; 2],
    /// Independent end facts for `[start_vertex, end_vertex]`.
    pub ends: [EndFact; 2],
    /// Pre-D166 legacy end rules for `[start_vertex, end_vertex]` read from [`crate::blend_ends`]
    /// via [`LegacyEndRule::from_old_rule`] (Option A, review #4).
    pub legacy_end_rules: [LegacyEndRule; 2],
    /// End vertices `[start, end]`, or `None` for closed periodic loops.
    pub end_vertices: Option<[VertexId; 2]>,
    /// Whether either support face carries its own periodic seam (never rotated!).
    pub crosses_support_seam: [bool; 2],
    /// Whether a level top rises beside the end (`BlendEnd::rises`, `PF12983`, review #9).
    pub rising_top_at_end: [bool; 2],
}

/// Network-level or whole-part fit fact connecting one or more selected edges/faces.
#[derive(Debug, Clone, PartialEq)]
pub struct NetworkFitFact {
    /// Closed fit fact classification (`F1`–`F3`).
    pub fact: FitFact,
    /// Selected edges participating in this fit event.
    pub edges: Vec<EdgeId>,
    /// Shared or consumed face, if applicable.
    pub face: Option<FaceId>,
}

/// Corner-level fact read at a vertex where two or more selected edges meet (pure geometric
/// predicates including exact common-ball check across all incident planes; review #10).
#[derive(Debug, Clone, PartialEq)]
pub struct CornerNodeFact {
    /// Vertex on the normalized body.
    pub vertex: VertexId,
    /// Selected edges meeting at this vertex (canonical order).
    pub edges: Vec<EdgeId>,
    /// Closed pure-geometric corner classification (`C1`, `C2` Path A / Path B, mixed).
    pub fact: CornerFact,
}

/// Complete, pure-data read-only fact snapshot produced by [`read_facts`].
///
/// Consumed by [`crate::state_machine::plan_execution`] without any `&Brep` reference, enabling
/// zero-body deterministic state-machine unit tests.
#[derive(Debug, Default)]
#[allow(clippy::struct_excessive_bools)]
pub struct PartFacts {
    /// Summary of which valid `one surface = one face` normalizations ran before reading.
    pub norm_summary: NormSummary,
    /// Per-edge independent foot, obstacle, and end facts in canonical ask order.
    pub edges: Vec<EdgeFacts>,
    /// Network-level and whole-part fit facts.
    pub fits: Vec<NetworkFitFact>,
    /// Corner facts at vertices where two or more selected edges meet.
    pub corners: Vec<CornerNodeFact>,
    /// Whether Gear 1 proved all selected edges clear (BVH skipped).
    pub gear1_clear: bool,
    /// Exact refined Tier-3 spatial events (empty when `gear1_clear`).
    pub refined: RefinedPlan,
    /// Work units spent during the read-only pass.
    pub work: u64,
    /// Resolution tolerance (`Document::resolution().zone().mm()`).
    pub res_mm: f64,
    /// Whether explicit end-style stops (`opts.ends.stops() || !opts.end_at.is_empty()`) apply.
    pub has_explicit_end_stops: bool,
    /// Whether every asked edge has a confirmed cliff hold-line event.
    pub all_edges_have_cliffs: bool,
    /// Whether every asked edge has a confirmed foreign obstruction event.
    pub all_edges_have_foreign: bool,
    /// Whether all colliding rib events share one uniform convexity.
    pub colliding_ribs_uniform_convexity: bool,
    /// Read-only confirmation of `keep_features::ahead` interior boss/void loop.
    pub has_legacy_keep_features: bool,
    /// Read-only confirmation of `ball_filled::ahead` whole-part ball/capsule limit.
    pub has_whole_part_ball_filled: bool,
    /// Read-only confirmation of `taken_whole` refusal.
    pub has_taken_whole_refusal: bool,
    /// Read-only confirmation of `taken_whole` at-limit polygon build.
    pub has_taken_whole_at_limit: bool,
    /// Read-only confirmation of `used_up::find` single-edge consumed flat top.
    pub has_used_up_top: bool,
    /// Read-only confirmation of `carry_on::asked` end run-on eligibility.
    pub has_carry_on_candidate: bool,
}

/// Run the single-pass read-only fact reader over a [`Normalized`] request on one shared `budget`.
///
/// Makes zero B-Rep mutations and invokes zero builders.
///
/// # Errors
///
/// Returns [`ReaderError::Unread`] if a required fact cannot be read, or [`ReaderError::Insert`]
/// on budget exhaustion, cancellation, or document mismatch.
pub(crate) fn read_facts_on_budget(
    norm: &Normalized<'_>,
    oracle: &dyn SpatialSiteOracle,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<PartFacts, ReaderError> {
    let mut facts = read_facts_on_body(norm.body(), norm.asks(), norm.opts(), oracle, budget, cx)
        .map_err(|err| match err {
        ReaderError::Unread(u) => ReaderError::Unread(norm.remap_unread_back(&u)),
        ReaderError::Insert(e) => ReaderError::Insert(e),
    })?;
    facts.norm_summary = norm.summary();
    Ok(facts)
}

/// Run the single-pass read-only fact reader directly on `(body, asks, opts)` using a shared
/// `budget`.
///
/// # Errors
///
/// As [`read_facts_on_budget`].
pub(crate) fn read_facts_on_body(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    oracle: &dyn SpatialSiteOracle,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<PartFacts, ReaderError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(ReaderError::from(InsertError::OtherDocument));
    }
    cx.stop.check().map_err(|_| InsertError::Stopped)?;

    let res_mm = body.resolution().zone().mm();
    let has_explicit_end_stops = opts.ends.stops() || !opts.end_at.is_empty();

    if asks.is_empty() {
        return Ok(PartFacts {
            gear1_clear: true,
            res_mm,
            has_explicit_end_stops,
            fits: vec![NetworkFitFact {
                fact: FitFact::BandsApart,
                edges: Vec::new(),
                face: None,
            }],
            ..PartFacts::default()
        });
    }

    // 1. Validate every asked edge and read base local topology/geometry (never coerce unread!).
    let mut edge_facts: Vec<EdgeFacts> = Vec::new();
    let mut edge_to_idx: BTreeMap<EdgeId, usize> = BTreeMap::new();
    // Precompute `face -> has_own_periodic_seam` once per distinct support face (review #12: no O(n^2)).
    let mut face_periodic_seam: BTreeMap<FaceId, bool> = BTreeMap::new();
    // Precompute `vertex -> count of picked edges incident to vertex` once (review #12: O(log n) lookup).
    let mut vertex_picked_count: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut any_free_sheet_edge = false;

    for (ask_index, ask) in asks.iter().enumerate() {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        for &eid in &ask.edges {
            if edge_to_idx.contains_key(&eid) {
                continue;
            }
            cx.stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;

            let Some(ev) = body.edge(eid) else {
                return Err(ReaderError::Unread(UnreadFact::MissingEdge(eid)));
            };
            let EdgeShape::Curve { curve, interval } = ev.shape() else {
                return Err(ReaderError::Unread(UnreadFact::NoEdgeCurve(eid)));
            };
            if !interval.min().is_finite() || !interval.max().is_finite() {
                return Err(ReaderError::Unread(UnreadFact::NoEdgeCurve(eid)));
            }

            let mut incident: Vec<FaceId> = Vec::new();
            for fin in ev.fins() {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if !incident.contains(&fin.face) {
                    incident.push(fin.face);
                }
            }
            incident.sort();

            let (faces, is_free_sheet_edge, is_convex, initial_feet) = match incident.as_slice() {
                [f0] => {
                    if body.face(*f0).is_none() {
                        return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                            edge: eid,
                            face: *f0,
                        }));
                    }
                    any_free_sheet_edge = true;
                    (
                        [*f0, *f0],
                        true,
                        true,
                        [FootFact::OnOwnFace, FootFact::AtFreeSheetEdge],
                    )
                }
                [f0, f1] => {
                    if body.face(*f0).is_none() {
                        return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                            edge: eid,
                            face: *f0,
                        }));
                    }
                    if body.face(*f1).is_none() {
                        return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                            edge: eid,
                            face: *f1,
                        }));
                    }
                    let Some((dihedral, convex)) =
                        edge_dihedral_and_convexity(body, eid, [*f0, *f1])
                    else {
                        return Err(ReaderError::Unread(UnreadFact::ConvexityUnread(eid)));
                    };
                    if !dihedral.is_finite() {
                        return Err(ReaderError::Unread(UnreadFact::ConvexityUnread(eid)));
                    }
                    let feet = if dihedral > PI - SMOOTH_G1_ANGLE_RAD {
                        [FootFact::FeetMeet, FootFact::FeetMeet]
                    } else {
                        [FootFact::OnOwnFace, FootFact::OnOwnFace]
                    };
                    ([*f0, *f1], false, convex, feet)
                }
                other => {
                    if opts.wedges.iter().any(|w| w.edge == eid) && other.len() >= 2 {
                        let (Some(&f0), Some(&f1)) = (other.first(), other.get(1)) else {
                            return Err(ReaderError::Unread(UnreadFact::NonManifoldEdge {
                                edge: eid,
                                face_count: other.len(),
                            }));
                        };
                        let Some((dihedral, convex)) =
                            edge_dihedral_and_convexity(body, eid, [f0, f1])
                        else {
                            return Err(ReaderError::Unread(UnreadFact::ConvexityUnread(eid)));
                        };
                        if !dihedral.is_finite() {
                            return Err(ReaderError::Unread(UnreadFact::ConvexityUnread(eid)));
                        }
                        (
                            [f0, f1],
                            false,
                            convex,
                            [FootFact::OnOwnFace, FootFact::OnOwnFace],
                        )
                    } else {
                        return Err(ReaderError::Unread(UnreadFact::NonManifoldEdge {
                            edge: eid,
                            face_count: other.len(),
                        }));
                    }
                }
            };

            let [v0, v1] = ev.ends();
            let p0 = curve.point(interval.min());
            let p1 = curve.point(interval.max());
            let is_closed_loop = v0 == v1 && (p0 - p1).length() <= 10.0 * res_mm.max(1.0e-5);
            let end_vertices = if is_closed_loop {
                None
            } else {
                *vertex_picked_count.entry(v0).or_insert(0) += 1;
                if v1 != v0 {
                    *vertex_picked_count.entry(v1).or_insert(0) += 1;
                }
                Some([v0, v1])
            };

            let seam0 = cached_face_has_own_periodic_seam(
                body,
                faces[0],
                &mut face_periodic_seam,
                budget,
                cx.stop,
            )?;
            let seam1 = if is_free_sheet_edge {
                false
            } else {
                cached_face_has_own_periodic_seam(
                    body,
                    faces[1],
                    &mut face_periodic_seam,
                    budget,
                    cx.stop,
                )?
            };

            let idx = edge_facts.len();
            edge_to_idx.insert(eid, idx);
            edge_facts.push(EdgeFacts {
                edge: eid,
                caller_edges: vec![eid],
                ask_index,
                faces,
                is_free_sheet_edge,
                is_convex,
                feet: initial_feet,
                obstacles: [ObstacleFact::Clear, ObstacleFact::Clear],
                ends: if is_closed_loop {
                    [EndFact::ClosedLoop, EndFact::ClosedLoop]
                } else {
                    [EndFact::EndTurnGt10Deg, EndFact::EndTurnGt10Deg]
                },
                legacy_end_rules: [LegacyEndRule::IsSquare, LegacyEndRule::IsSquare],
                end_vertices,
                crosses_support_seam: [seam0, seam1],
                rising_top_at_end: [false, false],
            });
        }
    }

    // 2. Read real pre-D166 `OldRule` and `BlendEnd::rises` via `crate::blend_ends` (review #4, #7, #8, #9).
    let mut blend_end_map: BTreeMap<(EdgeId, VertexId), BlendEnd> = BTreeMap::new();
    if !any_free_sheet_edge {
        let ends_read = crate::balance::swept(budget, cx, |cx| {
            crate::ends::blend_ends(body, asks, opts, cx)
        })?;
        for be in ends_read {
            cx.stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            blend_end_map.insert((be.edge, be.vertex), be);
        }
    }

    // 3. Run Gear-1 fast check (skips BVH entirely when `Gear1Verdict::Clear`).
    let (gear1, _) =
        crate::tier3::gear1::check_gear1_cached(body, asks, cx.scratch, budget, cx.stop)?;

    let mut gear1_clear = false;
    let mut refined = RefinedPlan::default();
    let mut has_whole_part_ball_filled = false;
    let mut has_taken_whole_refusal = false;
    let mut has_taken_whole_at_limit = false;
    let mut has_used_up_top = false;
    let mut has_legacy_keep_features = false;
    let mut has_carry_on_candidate = false;
    let mut fits: Vec<NetworkFitFact> = Vec::new();

    match gear1 {
        Gear1Verdict::Clear => {
            gear1_clear = true;
        }
        Gear1Verdict::Escalate { edges, flags } => {
            // Gear 2: build flat SoA snapshot -> oracle -> canonical sort barrier -> exact f64 refinement.
            let scene = build_tier3_scene(body, &edges, budget, cx.stop)?;
            let mut candidates =
                crate::tier3::run_oracle_candidates(&scene, oracle, budget, cx.stop)?;
            canonicalize_candidates(&mut candidates);
            refined = refine_candidates(body, asks, &scene, &flags, &candidates, budget, cx.stop)?;

            // Map refined Tier-3 spatial events onto per-edge `[FootFact; 2]` and `[ObstacleFact; 2]`.
            for sw in &refined.swallowtails {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&sw.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    // #4447 flags tight curvature starting at `0.95 * R` as a warning that
                    // curvature gets tight. For `r <= min_curvature_radius`, nothing folds:
                    // keep the foot as an ordinary `OnOwnFace` (review pass-2 item #1).
                    if sw.requested_r <= sw.min_curvature_radius + res_mm {
                        continue;
                    }
                    let foot_fact = if sw.min_curvature_radius > 2.0 * res_mm {
                        FootFact::TightCurvatureBridgeable
                    } else {
                        FootFact::TightCurvatureUnbuildable
                    };
                    if ef.faces[0] == sw.face {
                        ef.feet[0] = foot_fact;
                    } else if ef.faces[1] == sw.face {
                        ef.feet[1] = foot_fact;
                    }
                }
            }
            for sl in &refined.smooth_slivers {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&sl.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    if sl.consumed_slivers.contains(&ef.faces[0]) {
                        ef.feet[0] = FootFact::PastSmoothBorder;
                    } else if sl.consumed_slivers.contains(&ef.faces[1]) {
                        ef.feet[1] = FootFact::PastSmoothBorder;
                    }
                }
            }
            for cl in &refined.cliff_hold_lines {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&cl.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    let is_typed_angle_chamfer = asks.get(cl.ask_index).is_some_and(|a| {
                        matches!(a.size, Size::Chamfer(crate::Chamfer::DistanceAngle { .. }))
                    });
                    let is_varying_radius = asks
                        .get(cl.ask_index)
                        .is_some_and(|a| matches!(a.size, Size::Law(_)));
                    let foot_fact = if cl.cliff_edge_is_convex {
                        if is_typed_angle_chamfer {
                            FootFact::PastSharpOutTypedAngleChamfer
                        } else if is_varying_radius {
                            FootFact::PastSharpOutHoldableVaryingR
                        } else {
                            FootFact::PastSharpOutHoldableConstantR
                        }
                    } else if cl.cliff_face_collapsed {
                        let shares_other_asked =
                            edge_shares_vertex_with_other(ef.end_vertices, &vertex_picked_count);
                        if shares_other_asked {
                            FootFact::PastWallInFarBoundarySharedCorner
                        } else {
                            FootFact::PastWallInFarBoundaryHoldable
                        }
                    } else {
                        FootFact::PastWallInInterior
                    };
                    if ef.faces[0] == cl.cliff_face {
                        ef.feet[0] = foot_fact;
                    } else if ef.faces[1] == cl.cliff_face {
                        ef.feet[1] = foot_fact;
                    }
                }
            }
            for obs in &refined.foreign_obstructions {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&obs.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    let (side, kind) =
                        classify_foreign_obstacle(body, ef, obs.obstacle_face, budget, cx.stop)?;
                    if side == 0 {
                        ef.obstacles[0] = promote_obstacle(ef.obstacles[0], kind);
                    } else {
                        ef.obstacles[1] = promote_obstacle(ef.obstacles[1], kind);
                    }
                }
            }

            // Populate network fit facts from Tier-3 refinement.
            for rib in &refined.colliding_ribs {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                fits.push(NetworkFitFact {
                    fact: FitFact::ParallelRibOverlap,
                    edges: vec![rib.edge_a, rib.edge_b],
                    face: Some(rib.consumed_face),
                });
            }
            for step in &refined.low_step_pairs {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let top_verts = edge_to_idx
                    .get(&step.top_edge)
                    .and_then(|&i| edge_facts.get(i))
                    .and_then(|ef| ef.end_vertices);
                let foot_verts = edge_to_idx
                    .get(&step.foot_edge)
                    .and_then(|&i| edge_facts.get(i))
                    .and_then(|ef| ef.end_vertices);
                let at_corner = edge_shares_vertex_with_other(top_verts, &vertex_picked_count)
                    || edge_shares_vertex_with_other(foot_verts, &vertex_picked_count);
                fits.push(NetworkFitFact {
                    fact: if at_corner {
                        FitFact::LowStepMixedOverlapAtCorner
                    } else {
                        FitFact::LowStepMixedOverlapIsolated
                    },
                    edges: vec![step.top_edge, step.foot_edge],
                    face: Some(step.riser_face),
                });
            }
            for fr in &refined.full_round_touches {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                fits.push(NetworkFitFact {
                    fact: FitFact::FaceUsedUpExact,
                    edges: vec![fr.edge_a, fr.edge_b],
                    face: Some(fr.consumed_face),
                });
            }

            // Read-only whole-part / flat-top / keep-features / carry-on checks on `main`.
            let tier3_spatial_claimed = !refined.colliding_ribs.is_empty()
                || !refined.low_step_pairs.is_empty()
                || !refined.cliff_hold_lines.is_empty()
                || !refined.smooth_slivers.is_empty()
                || !refined.foreign_obstructions.is_empty()
                || !refined.swallowtails.is_empty();

            if !tier3_spatial_claimed && !has_explicit_end_stops {
                let mitres_free = opts.setbacks.is_empty()
                    && opts.edge_turns.is_empty()
                    && opts.corner_at.is_empty()
                    && opts.turn == crate::TurnChoice::default()
                    && opts.corner == crate::CornerChoice::default();

                if mitres_free && crate::ball_filled::ahead(body, asks, budget, cx.stop)?.is_some()
                {
                    has_whole_part_ball_filled = true;
                    fits.push(NetworkFitFact {
                        fact: FitFact::WholePartConsumed,
                        edges: edge_facts.iter().map(|e| e.edge).collect(),
                        face: None,
                    });
                }

                if !has_whole_part_ball_filled {
                    let taken = crate::balance::swept(budget, cx, |cx| {
                        crate::taken_whole::taken_whole(body, asks, mitres_free, cx)
                    })?;
                    match taken {
                        crate::taken_whole::Taken::No => {}
                        crate::taken_whole::Taken::Refused(_) => {
                            has_taken_whole_refusal = true;
                            fits.push(NetworkFitFact {
                                fact: FitFact::WholePartConsumed,
                                edges: edge_facts.iter().map(|e| e.edge).collect(),
                                face: None,
                            });
                        }
                        crate::taken_whole::Taken::AtLimit(_, _)
                        | crate::taken_whole::Taken::ArchedAtLimit(_, _, _) => {
                            has_taken_whole_at_limit = true;
                            fits.push(NetworkFitFact {
                                fact: FitFact::WholePartConsumed,
                                edges: edge_facts.iter().map(|e| e.edge).collect(),
                                face: None,
                            });
                        }
                    }
                }

                if !has_whole_part_ball_filled
                    && !has_taken_whole_refusal
                    && !has_taken_whole_at_limit
                    && crate::balance::swept(budget, cx, |cx| {
                        crate::used_up::find(body, asks, opts, cx)
                    })?
                    .is_some()
                {
                    has_used_up_top = true;
                    fits.push(NetworkFitFact {
                        fact: FitFact::FaceConsumedBySingleEdge,
                        edges: edge_facts.iter().map(|e| e.edge).collect(),
                        face: None,
                    });
                }
            }

            if !has_explicit_end_stops
                && !has_whole_part_ball_filled
                && !has_taken_whole_refusal
                && !has_taken_whole_at_limit
                && !has_used_up_top
                && any_support_has_unasked_loop(body, &edge_facts, budget, cx.stop)?
            {
                let ahead = crate::keep_features::ahead(body, asks, opts.wall_foot, budget, cx)?;
                if ahead.value.kept.is_some() {
                    has_legacy_keep_features = true;
                    if let Some(ef) = edge_facts.first_mut() {
                        ef.obstacles[0] = promote_obstacle(ef.obstacles[0], ObstacleFact::Boss);
                    }
                }
            }
        }
    }

    let carry_on_allowed = opts.ends != crate::EndStyle::Square
        || opts
            .end_at
            .iter()
            .any(|e| e.style == crate::EndStyle::RunOn);
    if carry_on_allowed
        && opts.corner == crate::CornerChoice::Auto
        && opts.corner_at.is_empty()
        && crate::carry_on::asked(asks, opts).is_some()
    {
        has_carry_on_candidate = true;
    }

    if fits.is_empty() {
        fits.push(NetworkFitFact {
            fact: FitFact::BandsApart,
            edges: edge_facts.iter().map(|e| e.edge).collect(),
            face: None,
        });
    }

    // 4. Classify per-end facts (using `blend_end_map`, never guessing!) and vertex corners
    //    (using exact common-ball check across all incident planes, review #10).
    let mut vertex_to_edges: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (idx, ef) in edge_facts.iter().enumerate() {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if let Some([v0, v1]) = ef.end_vertices {
            vertex_to_edges.entry(v0).or_default().push(idx);
            if v1 != v0 {
                vertex_to_edges.entry(v1).or_default().push(idx);
            }
        }
    }

    let mut corners: Vec<CornerNodeFact> = Vec::new();
    for (&vertex, edge_indices) in &vertex_to_edges {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;

        if edge_indices.len() >= 2 {
            for &idx in edge_indices {
                if let Some(ef) = edge_facts.get_mut(idx)
                    && let Some([v0, v1]) = ef.end_vertices
                {
                    if v0 == vertex {
                        ef.ends[0] = EndFact::RunsIntoCorner;
                        ef.legacy_end_rules[0] = LegacyEndRule::IsSquare;
                    }
                    if v1 == vertex {
                        ef.ends[1] = EndFact::RunsIntoCorner;
                        ef.legacy_end_rules[1] = LegacyEndRule::IsSquare;
                    }
                }
            }
            let corner_fact = classify_corner_vertex(
                body,
                asks,
                &edge_facts,
                vertex,
                edge_indices,
                res_mm,
                budget,
                cx.stop,
            )?;
            let corner_edges: Vec<EdgeId> = edge_indices
                .iter()
                .filter_map(|&idx| edge_facts.get(idx).map(|ef| ef.edge))
                .collect();
            corners.push(CornerNodeFact {
                vertex,
                edges: corner_edges,
                fact: corner_fact,
            });
        } else if let Some(&idx) = edge_indices.first()
            && let Some(ef) = edge_facts.get_mut(idx)
            && let Some([v0, v1]) = ef.end_vertices
        {
            let at_end = v1 == vertex && v0 != vertex;
            let blend_end = blend_end_map.get(&(ef.edge, vertex));
            let (end_fact, legacy_rule, rising) =
                classify_free_end(body, ef, vertex, at_end, blend_end, budget, cx.stop)?;
            if at_end {
                ef.ends[1] = end_fact;
                ef.legacy_end_rules[1] = legacy_rule;
                ef.rising_top_at_end[1] = rising;
            } else {
                ef.ends[0] = end_fact;
                ef.legacy_end_rules[0] = legacy_rule;
                ef.rising_top_at_end[0] = rising;
            }
        }
    }

    // 4b. Upgrade open sharp outer cliffs lying on a smooth tangent continuation (`EndTurnLe10Deg`)
    //     to `FootFact::PastSharpOutUnheldOrTangentChain` (`#7`).
    for ef in &mut edge_facts {
        let on_tangent_chain = ef.end_vertices.is_some()
            && (ef.ends[0] == EndFact::EndTurnLe10Deg || ef.ends[1] == EndFact::EndTurnLe10Deg);
        if on_tangent_chain {
            for foot in &mut ef.feet {
                if matches!(
                    *foot,
                    FootFact::PastSharpOutHoldableConstantR
                        | FootFact::PastSharpOutHoldableVaryingR
                ) {
                    *foot = FootFact::PastSharpOutUnheldOrTangentChain;
                }
            }
        }
    }

    // 5. Precompute pure dispatch coverage metadata so `plan_execution` never touches `&Brep`.
    let cliff_edges: BTreeSet<EdgeId> = refined
        .cliff_hold_lines
        .iter()
        .map(|c| c.blend_edge)
        .collect();
    let all_edges_have_cliffs =
        !edge_facts.is_empty() && edge_facts.iter().all(|ef| cliff_edges.contains(&ef.edge));

    let foreign_edges: BTreeSet<EdgeId> = refined
        .foreign_obstructions
        .iter()
        .map(|f| f.blend_edge)
        .collect();
    let all_edges_have_foreign =
        !edge_facts.is_empty() && edge_facts.iter().all(|ef| foreign_edges.contains(&ef.edge));

    let colliding_ribs_uniform_convexity = refined.colliding_ribs.first().is_some_and(|first| {
        refined
            .colliding_ribs
            .iter()
            .all(|r| r.is_convex == first.is_convex)
    });

    Ok(PartFacts {
        norm_summary: NormSummary::default(),
        edges: edge_facts,
        fits,
        corners,
        gear1_clear,
        refined,
        work: budget.used(),
        res_mm,
        has_explicit_end_stops,
        all_edges_have_cliffs,
        all_edges_have_foreign,
        colliding_ribs_uniform_convexity,
        has_legacy_keep_features,
        has_whole_part_ball_filled,
        has_taken_whole_refusal,
        has_taken_whole_at_limit,
        has_used_up_top,
        has_carry_on_candidate,
    })
}

/// Cached `O(face_uses)` check for whether `face` has an own periodic seam edge (two fins on
/// `face` itself), charging `budget` and polling `stop` (review #12: never re-walked per edge).
fn cached_face_has_own_periodic_seam(
    body: &Brep,
    face_id: FaceId,
    cache: &mut BTreeMap<FaceId, bool>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ReaderError> {
    if let Some(&cached) = cache.get(&face_id) {
        return Ok(cached);
    }
    let Some(fv) = body.face(face_id) else {
        cache.insert(face_id, false);
        return Ok(false);
    };
    let mut has_seam = false;
    for lp in fv.loops() {
        for u in lp.uses() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let mut count = 0_usize;
            for fin in u.edge().fins() {
                if fin.face == face_id {
                    count += 1;
                }
            }
            if count >= 2 {
                has_seam = true;
                break;
            }
        }
        if has_seam {
            break;
        }
    }
    cache.insert(face_id, has_seam);
    Ok(has_seam)
}

/// O(1) lookup via precomputed `vertex_picked_count` (review #12: zero O(n^2) scan).
fn edge_shares_vertex_with_other(
    end_vertices: Option<[VertexId; 2]>,
    vertex_picked_count: &BTreeMap<VertexId, usize>,
) -> bool {
    let Some([v0, v1]) = end_vertices else {
        return false;
    };
    vertex_picked_count.get(&v0).copied().unwrap_or(0) > 1
        || vertex_picked_count.get(&v1).copied().unwrap_or(0) > 1
}

/// Guard checking whether any distinct support face of `edges` contains a loop with no asked edge,
/// visiting each distinct face at most once with budget/stop checks (review #12).
fn any_support_has_unasked_loop(
    body: &Brep,
    edges: &[EdgeFacts],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ReaderError> {
    let asked: BTreeSet<EdgeId> = edges.iter().map(|ef| ef.edge).collect();
    let mut visited_faces: BTreeSet<FaceId> = BTreeSet::new();
    for ef in edges {
        for &fid in &ef.faces {
            if !visited_faces.insert(fid) {
                continue;
            }
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if let Some(fv) = body.face(fid) {
                for lp in fv.loops() {
                    stop.check().map_err(|_| InsertError::Stopped)?;
                    budget.charge(1).map_err(InsertError::Exhausted)?;
                    if lp.uses().all(|u| !asked.contains(&u.edge().id())) {
                        return Ok(true);
                    }
                }
            }
        }
    }
    Ok(false)
}

/// Determine which support side (`0` or `1`) a foreign obstacle face affects and whether it is a
/// `Boss`, `Wall`, or `VoidPartialInStrip` (`#9`), charging budget and polling stop (review #12).
fn classify_foreign_obstacle(
    body: &Brep,
    ef: &EdgeFacts,
    obs_face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(usize, ObstacleFact), ReaderError> {
    let mut touches = |support: FaceId| -> Result<Option<bool>, ReaderError> {
        let Some(fv) = body.face(support) else {
            return Ok(None);
        };
        for (loop_idx, lp) in fv.loops().enumerate() {
            for u in lp.uses() {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if u.edge().fins().any(|fin| fin.face == obs_face) {
                    return Ok(Some(loop_idx > 0));
                }
            }
        }
        Ok(None)
    };

    let (side, support_face, on_inner_loop) = if let Some(inner) = touches(ef.faces[0])? {
        (0, ef.faces[0], inner)
    } else if !ef.is_free_sheet_edge
        && let Some(inner) = touches(ef.faces[1])?
    {
        (1, ef.faces[1], inner)
    } else {
        (0, ef.faces[0], false)
    };

    let kind = if on_inner_loop {
        let mut is_recessed_hole = false;
        if let Some(of) = body.face(obs_face) {
            for lp in of.loops() {
                for u in lp.uses() {
                    stop.check().map_err(|_| InsertError::Stopped)?;
                    budget.charge(1).map_err(InsertError::Exhausted)?;
                    if u.edge().fins().any(|fin| fin.face == support_face)
                        && let Some(pair) = body.edge_face_pair(u.edge().id())
                    {
                        let ordered = if pair[0] <= pair[1] {
                            pair
                        } else {
                            [pair[1], pair[0]]
                        };
                        if edge_dihedral_and_convexity(body, u.edge().id(), ordered)
                            .is_some_and(|(_, is_conv)| is_conv)
                        {
                            is_recessed_hole = true;
                            break;
                        }
                    }
                }
                if is_recessed_hole {
                    break;
                }
            }
        }
        if is_recessed_hole {
            ObstacleFact::VoidPartialInStrip
        } else {
            ObstacleFact::Boss
        }
    } else {
        ObstacleFact::Wall
    };

    Ok((side, kind))
}

/// Merge two obstacle facts on the same foot deterministically
/// (`Wall` > `Boss` > `VoidWholeInsideStrip` > `VoidPartialInStrip` > `Clear`).
const fn promote_obstacle(cur: ObstacleFact, next: ObstacleFact) -> ObstacleFact {
    match (cur, next) {
        (ObstacleFact::Wall, _) | (_, ObstacleFact::Wall) => ObstacleFact::Wall,
        (ObstacleFact::Boss, _) | (_, ObstacleFact::Boss) => ObstacleFact::Boss,
        (ObstacleFact::VoidWholeInsideStrip, _) | (_, ObstacleFact::VoidWholeInsideStrip) => {
            ObstacleFact::VoidWholeInsideStrip
        }
        (ObstacleFact::VoidPartialInStrip, _) | (_, ObstacleFact::VoidPartialInStrip) => {
            ObstacleFact::VoidPartialInStrip
        }
        (ObstacleFact::Clear, ObstacleFact::Clear) => ObstacleFact::Clear,
    }
}

/// Classify a free strip end at `vertex`, returning `(EndFact, LegacyEndRule, rising_top)`.
///
/// Review #4, #8, #9:
/// - Reads `OldRule` and `rises` directly from [`BlendEnd`] (produced by [`crate::blend_ends`]).
/// - **NEVER guesses unreadable ends**: missing edge/vertex/curve/tangent/face/normal or
///   `EndChoice::Unread` / `NoChoice::BehindUnread` returns `Err(ReaderError::Unread(...))`.
/// - **NEVER treats a leaning wall as a rising top**: `RisingTopBesideEnd` comes strictly from
///   `BlendEnd::rises` / `NoChoice::RiseNotFollowed`; any wall across the end (whether 0°, 10°,
///   or 20° leaning) is `EntersSolid`.
fn classify_free_end(
    body: &Brep,
    ef: &EdgeFacts,
    vertex: VertexId,
    at_end: bool,
    blend_end: Option<&BlendEnd>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(EndFact, LegacyEndRule, bool), ReaderError> {
    let Some(ev) = body.edge(ef.edge) else {
        return Err(ReaderError::Unread(UnreadFact::MissingEdge(ef.edge)));
    };
    let Some(vv) = body.vertex(vertex) else {
        return Err(ReaderError::Unread(UnreadFact::EndUnread {
            edge: ef.edge,
            vertex,
        }));
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return Err(ReaderError::Unread(UnreadFact::NoEdgeCurve(ef.edge)));
    };
    let t_end = if at_end {
        interval.max()
    } else {
        interval.min()
    };
    let Some(t_dir) = curve_tangent_unit(curve, t_end) else {
        return Err(ReaderError::Unread(UnreadFact::NoEdgeCurve(ef.edge)));
    };
    let out_dir = if at_end { t_dir } else { -t_dir };
    let cos_ten_deg = scx_num::fmath::cos(TEN_DEG_RAD);

    // Review #4 & #8: consult `BlendEnd` from `crate::blend_ends` first!
    let mut legacy_rule = LegacyEndRule::IsSquare;
    let mut rises_from_ends = false;
    let mut widening_from_ends = false;
    let mut ends_on_wall_from_ends = false;
    if let Some(be) = blend_end {
        legacy_rule = LegacyEndRule::from_old_rule(be.old_rule);
        rises_from_ends = be.rises;
        match &be.choice {
            EndChoice::Unread(_) | EndChoice::None(NoChoice::BehindUnread) => {
                return Err(ReaderError::Unread(UnreadFact::EndUnread {
                    edge: ef.edge,
                    vertex,
                }));
            }
            EndChoice::None(NoChoice::RiseNotFollowed) => {
                rises_from_ends = true;
            }
            EndChoice::None(NoChoice::NotFollowed) => {
                widening_from_ends = true;
            }
            EndChoice::None(NoChoice::EndsOnWall) => {
                ends_on_wall_from_ends = true;
            }
            EndChoice::Offered | EndChoice::None(NoChoice::EndsOnFace | NoChoice::SheetEdge) => {}
        }
    }

    let mut has_turn_le_10 = false;
    let mut enters_solid_wall = ends_on_wall_from_ends;
    let mut meets_earlier_round = false;

    for other_e in vv.edges() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let oid = other_e.id();
        if oid == ef.edge {
            continue;
        }
        if let EdgeShape::Curve {
            curve: oc,
            interval: oiv,
        } = other_e.shape()
        {
            let o_at_start = other_e.start().id() == vertex;
            let ot = if o_at_start { oiv.min() } else { oiv.max() };
            let Some(odir) = curve_tangent_unit(oc, ot) else {
                return Err(ReaderError::Unread(UnreadFact::NoEdgeCurve(oid)));
            };
            let away = if o_at_start { odir } else { -odir };
            if away.dot(out_dir) >= cos_ten_deg {
                has_turn_le_10 = true;
            }
        }

        for fin in other_e.fins() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if fin.face == ef.faces[0] || fin.face == ef.faces[1] {
                continue;
            }
            let Some(end_face) = body.face(fin.face) else {
                return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                    edge: ef.edge,
                    face: fin.face,
                }));
            };
            if !meets_earlier_round
                && is_curved_earlier_round_face(
                    body, ef.edge, ef.faces, vertex, fin.face, oid, budget, stop,
                )?
            {
                meets_earlier_round = true;
            }

            let t_on_other = match other_e.shape() {
                EdgeShape::Curve { interval: oiv, .. } => {
                    if other_e.start().id() == vertex {
                        oiv.min()
                    } else {
                        oiv.max()
                    }
                }
                EdgeShape::Collapsed => {
                    return Err(ReaderError::Unread(UnreadFact::NoEdgeCurve(oid)));
                }
            };
            let Some(uv) = end_face.uv_on_edge(oid, t_on_other) else {
                return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                    edge: ef.edge,
                    face: fin.face,
                }));
            };
            let Some(n_out) = face_outward_normal(body, fin.face, uv) else {
                return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                    edge: ef.edge,
                    face: fin.face,
                }));
            };
            // Review #9: any blocking wall across the end (`n_out · out_dir < -0.15`), whether
            // perpendicular or leaning by 10°/20°, is `EntersSolid` (never `RisingTopBesideEnd`!).
            if n_out.dot(out_dir) < -0.15 {
                enters_solid_wall = true;
            }
        }
    }

    if blend_end.is_none() && has_turn_le_10 {
        legacy_rule = LegacyEndRule::IsRunOn;
    }

    let fact = if meets_earlier_round {
        EndFact::OnEarlierRound
    } else if rises_from_ends {
        EndFact::RisingTopBesideEnd
    } else if widening_from_ends {
        EndFact::WideningOpening
    } else if enters_solid_wall {
        EndFact::EntersSolid
    } else if has_turn_le_10 {
        EndFact::EndTurnLe10Deg
    } else {
        EndFact::EndTurnGt10Deg
    };

    Ok((fact, legacy_rule, rises_from_ends))
}

/// Surface-agnostic geometric & topological check for whether `end_face_id` at `vertex` is a
/// curved earlier-round strip meeting `edge` smoothly on one support face and sharply on the
/// other (Polish #2 — zero `Surface::*` variant matching, so analytic cylinders/tori/spheres and
/// `scx_bodyq::nurbs_twin` spline copies classify identically).
///
/// Checks four purely geometric/topological invariants:
/// 1. `end_face` is non-planar via [`scx_brep::Face::outward_flat_by`] (rejects flat chamfers and
///    planar NURBS faces identically).
/// 2. `smooth_edge` is a smooth ($G^1$) seam directly between `end_face_id` and one support face
///    `f_smooth` of `ef_faces`.
/// 3. `end_face_id` also meets the *other* support face `f_other` of `ef_faces` along a sharp
///    boundary edge at `vertex`.
/// 4. `end_face` has at least two distinct smooth ($G^1$) boundary edges with adjacent faces
///    (bridging two faces smoothly like a round strip, rejecting single-sided curved walls).
#[allow(clippy::too_many_arguments)]
fn is_curved_earlier_round_face(
    body: &Brep,
    edge: EdgeId,
    ef_faces: [FaceId; 2],
    vertex: VertexId,
    end_face_id: FaceId,
    smooth_edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ReaderError> {
    if ef_faces[0] == ef_faces[1] {
        return Ok(false);
    }
    let Some(end_face) = body.face(end_face_id) else {
        return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
            edge,
            face: end_face_id,
        }));
    };
    // 1. Surface-agnostic non-planarity check (handles analytic and NURBS twins identically).
    let flat = end_face
        .outward_flat_by(|n| budget.charge(n))
        .map_err(InsertError::Exhausted)?;
    if flat.is_some() {
        return Ok(false);
    }

    // 2. `smooth_edge` must be a smooth G1 seam between `end_face_id` and one support face.
    let Some(se) = body.edge(smooth_edge) else {
        return Ok(false);
    };
    let mut f_smooth: Option<FaceId> = None;
    for fin in se.fins() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if fin.face == ef_faces[0] || fin.face == ef_faces[1] {
            f_smooth = Some(fin.face);
        }
    }
    let Some(f_smooth) = f_smooth else {
        return Ok(false);
    };
    if !is_smooth_seam(body, smooth_edge, SMOOTH_G1_ANGLE_RAD) {
        return Ok(false);
    }
    let f_other = if f_smooth == ef_faces[0] {
        ef_faces[1]
    } else {
        ef_faces[0]
    };

    // 3. `end_face_id` must meet `f_other` sharply along another edge incident to `vertex`.
    let Some(vv) = body.vertex(vertex) else {
        return Ok(false);
    };
    let mut has_sharp_on_other = false;
    for oe in vv.edges() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let oid = oe.id();
        if oid == edge || oid == smooth_edge {
            continue;
        }
        let mut touches_end = false;
        let mut touches_other = false;
        for fin in oe.fins() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if fin.face == end_face_id {
                touches_end = true;
            }
            if fin.face == f_other {
                touches_other = true;
            }
        }
        if touches_end && touches_other && !is_smooth_seam(body, oid, SMOOTH_G1_ANGLE_RAD) {
            has_sharp_on_other = true;
            break;
        }
    }
    if !has_sharp_on_other {
        return Ok(false);
    }

    // 4. `end_face` smoothly bridges two faces (at least 2 distinct smooth boundary edges with
    //    other faces), distinguishing round strips from single-sided curved walls.
    let mut smooth_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for lp in end_face.loops() {
        for u in lp.uses() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let eid = u.edge().id();
            if smooth_edges.contains(&eid) {
                continue;
            }
            let has_other_face = u.edge().fins().any(|f| f.face != end_face_id);
            if has_other_face && is_smooth_seam(body, eid, SMOOTH_G1_ANGLE_RAD) {
                smooth_edges.insert(eid);
                if smooth_edges.len() >= 2 {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Pure-geometric corner classification (`C1` / `C2` Path A / Path B; review #10: actually solves
/// for a common tangent ball touching ALL incident support planes for `ThreeOrMoreExact`).
#[allow(clippy::too_many_arguments)]
fn classify_corner_vertex(
    body: &Brep,
    asks: &[BlendAsk],
    edges: &[EdgeFacts],
    vertex: VertexId,
    indices: &[usize],
    res_mm: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFact, ReaderError> {
    let mut all_convex = true;
    let mut all_concave = true;
    for &idx in indices {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if let Some(ef) = edges.get(idx) {
            if ef.is_convex {
                all_concave = false;
            } else {
                all_convex = false;
            }
        }
    }
    let same_bend = all_convex || all_concave;

    if indices.len() == 2 {
        let (Some(&i0), Some(&i1)) = (indices.first(), indices.get(1)) else {
            return Ok(CornerFact::TwoAtAngleSameBend);
        };
        let (Some(e0), Some(e1)) = (edges.get(i0), edges.get(i1)) else {
            return Ok(CornerFact::TwoAtAngleSameBend);
        };
        if !same_bend {
            return Ok(CornerFact::TwoAtAngleMixed);
        }
        let tangent = edges_meet_tangentially(body, e0.edge, e1.edge, vertex);
        if tangent {
            let same_ask_spec = match (asks.get(e0.ask_index), asks.get(e1.ask_index)) {
                (Some(a0), Some(a1)) => a0.size == a1.size && a0.section == a1.section,
                _ => false,
            };
            if same_ask_spec {
                Ok(CornerFact::TwoTangentEqual)
            } else {
                Ok(CornerFact::TwoTangentUnequal)
            }
        } else {
            Ok(CornerFact::TwoAtAngleSameBend)
        }
    } else if !same_bend {
        Ok(CornerFact::ThreeOrMoreMixed)
    } else {
        // Review #10 & PR #4473 benchmark item #5:
        // - `ThreeOrMoreExact`: 3+ same-bend planar circles with equal radius AND an actual common
        //   tangent ball center `C` touching EVERY distinct incident plane within tolerance (e.g.
        //   `(2, 2, 2)` cube corner; 4 crossing hipped-roof planes of slopes 1 & 1/2 fail this!).
        // - `ThreeOrMoreSingleFaceFill`: 3 same-bend planar circles with unequal radii (e.g.
        //   `(1, 1, 4)` at a cube corner) that today's single-face `Auto` fill describes directly
        //   (stays on today's fill under `Auto`/`RollingBall`, uses general hole under `Setback`).
        // - `ThreeOrMoreGeneral`: 4+ edges without a common ball (e.g. 4-plane hipped roof), or
        //   3+ edges with non-circle/curved supports that today's single-face fill cannot describe.
        let mut first_r: Option<f64> = None;
        let mut all_equal_r = true;
        let mut distinct_faces: BTreeSet<FaceId> = BTreeSet::new();
        let mut planes: Vec<(Point3, Vec3)> = Vec::new();
        let mut all_planar_circles = true;

        for &idx in indices {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let Some(ef) = edges.get(idx) else {
                all_planar_circles = false;
                break;
            };
            let Some(ask) = asks.get(ef.ask_index) else {
                all_planar_circles = false;
                break;
            };
            let (Size::Radius(r_len), Section::Circle) = (&ask.size, ask.section) else {
                all_planar_circles = false;
                break;
            };
            let r = r_len.mm();
            if let Some(r0) = first_r {
                if (r - r0).abs() > 1.0e-6 {
                    all_equal_r = false;
                }
            } else {
                first_r = Some(r);
            }
            for &fid in &ef.faces {
                if !distinct_faces.insert(fid) {
                    continue;
                }
                let Some(fv) = body.face(fid) else {
                    return Err(ReaderError::Unread(UnreadFact::SupportFaceUnread {
                        edge: ef.edge,
                        face: fid,
                    }));
                };
                let Some((origin, n_out, _)) = fv.outward_flat_by(|n| {
                    budget
                        .charge(n)
                        .map_err(|e| ReaderError::from(InsertError::from(e)))
                })?
                else {
                    all_planar_circles = false;
                    break;
                };
                planes.push((origin, n_out));
            }
            if !all_planar_circles {
                break;
            }
        }

        if all_planar_circles
            && all_equal_r
            && let Some(r) = first_r
            && planes_have_common_tangent_ball(&planes, r, all_convex, res_mm, budget, stop)?
        {
            Ok(CornerFact::ThreeOrMoreExact)
        } else if indices.len() == 3 && all_planar_circles {
            Ok(CornerFact::ThreeOrMoreSingleFaceFill)
        } else {
            Ok(CornerFact::ThreeOrMoreGeneral)
        }
    }
}

/// Pure geometric check (review #10): solve for a common ball center `C` of radius `r` tangent to
/// all incident support planes `(p_i, n_out_i)` (on the interior side when `is_convex`, exterior
/// side when concave), and verify every plane `i = 0..k` lies at signed offset `r` within
/// `10 * res_mm`.
fn planes_have_common_tangent_ball(
    planes: &[(Point3, Vec3)],
    r: f64,
    is_convex: bool,
    res_mm: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, ReaderError> {
    if planes.len() < 3 || !r.is_finite() || r <= 0.0 {
        return Ok(false);
    }
    // Offset equation for each plane `i`: `n_i · C = d_i`, where:
    // - convex (ball inside solid): `(p_i - C) · n_out_i = r`  => `n_out_i · C = n_out_i · p_i - r`
    // - concave (ball outside solid): `(C - p_i) · n_out_i = r` => `n_out_i · C = n_out_i · p_i + r`
    let signed_r = if is_convex { -r } else { r };
    let mut eqs: Vec<(Vec3, f64)> = Vec::with_capacity(planes.len());
    for &(p, n_out) in planes {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let n_len = n_out.length();
        if !n_len.is_finite() || n_len <= 1.0e-12 {
            return Ok(false);
        }
        let u = Vec3::new(n_out.x / n_len, n_out.y / n_len, n_out.z / n_len);
        let d = u.dot(Vec3::new(p.x, p.y, p.z)) + signed_r;
        eqs.push((u, d));
    }

    // Choose the best-conditioned triple `(a, b, c)` maximizing `|det(u_a, u_b, u_c)|`.
    let mut best_det = 0.0_f64;
    let mut best_triple: Option<(usize, usize, usize)> = None;
    let k = eqs.len();
    for i in 0..k {
        for j in (i + 1)..k {
            for m in (j + 1)..k {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let (Some((ui, _)), Some((uj, _)), Some((um, _))) =
                    (eqs.get(i), eqs.get(j), eqs.get(m))
                {
                    let det = ui.dot(uj.cross(*um));
                    if det.abs() > best_det.abs() {
                        best_det = det;
                        best_triple = Some((i, j, m));
                    }
                }
            }
        }
    }

    let Some((ia, ib, ic)) = best_triple else {
        return Ok(false);
    };
    if best_det.abs() <= 1.0e-8 {
        return Ok(false);
    }
    let (Some(&(ua, da)), Some(&(ub, db)), Some(&(uc, dc))) =
        (eqs.get(ia), eqs.get(ib), eqs.get(ic))
    else {
        return Ok(false);
    };

    // Solve `u_a · C = d_a`, `u_b · C = d_b`, `u_c · C = d_c` via exact 3x3 cofactor formula:
    // `C = (d_a (u_b × u_c) + d_b (u_c × u_a) + d_c (u_a × u_b)) / det`.
    let num = ub.cross(uc) * da + uc.cross(ua) * db + ua.cross(ub) * dc;
    let c = Vec3::new(num.x / best_det, num.y / best_det, num.z / best_det);
    if !c.x.is_finite() || !c.y.is_finite() || !c.z.is_finite() {
        return Ok(false);
    }

    let tol = (10.0 * res_mm).max(1.0e-6);
    for &(u, d) in &eqs {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if (u.dot(c) - d).abs() > tol {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Check whether two edges meet tangentially (continuing smoothly through `vertex`).
fn edges_meet_tangentially(body: &Brep, a: EdgeId, b: EdgeId, vertex: VertexId) -> bool {
    let away_dir = |eid: EdgeId| -> Option<Vec3> {
        let ev = body.edge(eid)?;
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            return None;
        };
        let at_start = ev.start().id() == vertex;
        let t = if at_start {
            interval.min()
        } else {
            interval.max()
        };
        let d = curve_tangent_unit(curve, t)?;
        Some(if at_start { d } else { -d })
    };
    let (Some(da), Some(db)) = (away_dir(a), away_dir(b)) else {
        return false;
    };
    da.dot(db) <= -scx_num::fmath::cos(SMOOTH_G1_ANGLE_RAD)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_algo::spatial::CpuSpatialOracle;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::block;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;

    use super::*;

    #[test]
    fn common_tangent_ball_accepts_3_orthogonal_planes_and_rejects_4_plane_hipped_roof() {
        let mut budget = Budget::new(10_000);
        let stop = Stop::new();
        let apex = Point3::new(0.0, 0.0, 10.0);

        // 1. Orthogonal 3-plane cube corner: unique common ball of radius r = 2.0 touches all 3 planes.
        let cube_planes = [
            (apex, Vec3::new(1.0, 0.0, 0.0)),
            (apex, Vec3::new(0.0, 1.0, 0.0)),
            (apex, Vec3::new(0.0, 0.0, 1.0)),
        ];
        assert!(
            planes_have_common_tangent_ball(&cube_planes, 2.0, true, 1.0e-5, &mut budget, &stop)
                .unwrap()
        );

        // 2. Review #10 counterexample: 4 planes of two crossing roofs of slopes 1 and 1/2
        //    meeting at a single apex `(0, 0, 10)`:
        //    - East/West faces: `z = 10 - |x|` (slope 1 -> outward normals `(±1, 0, 1)/sqrt(2)`)
        //    - North/South faces: `z = 10 - 0.5*|y|` (slope 1/2 -> outward normals `(0, ±0.5, 1)/sqrt(1.25)`)
        //    A ball of radius `r` touching E & W has `z_c = 10 - r*sqrt(2)`, while touching N & S
        //    requires `z_c = 10 - r*sqrt(1.25)` -> impossible! Must return `false` (`ThreeOrMoreGeneral`).
        let s1 = 2.0_f64.sqrt();
        let s2 = 1.25_f64.sqrt();
        let hipped_roof_planes = [
            (apex, Vec3::new(1.0 / s1, 0.0, 1.0 / s1)),
            (apex, Vec3::new(-1.0 / s1, 0.0, 1.0 / s1)),
            (apex, Vec3::new(0.0, 0.5 / s2, 1.0 / s2)),
            (apex, Vec3::new(0.0, -0.5 / s2, 1.0 / s2)),
        ];
        assert!(
            !planes_have_common_tangent_ball(
                &hipped_roof_planes,
                2.0,
                true,
                1.0e-5,
                &mut budget,
                &stop
            )
            .unwrap(),
            "4 crossing roof planes of slopes 1 and 1/2 have no common tangent ball"
        );
    }

    #[test]
    fn missing_edge_preserves_exact_unread_fact_and_locus_through_insert_error() {
        let doc = Document::default();
        let mut pcx = PlainCx::new();
        let mut cx = pcx.cx(&doc);
        let b = block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(20.0),
            ],
            &mut cx,
        )
        .unwrap()
        .body;
        let bogus = EdgeId::from_raw(999_999);
        let asks = vec![BlendAsk {
            edges: vec![bogus],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let mut budget = cx.budget();
        let err = read_facts_on_body(
            &b,
            &asks,
            &BlendOptions::default(),
            &CpuSpatialOracle,
            &mut budget,
            &mut cx,
        )
        .unwrap_err();
        assert!(matches!(err, ReaderError::Unread(UnreadFact::MissingEdge(e)) if e == bogus));
        let ins = err.into_insert_error();
        assert_eq!(ins.name(), "blend_unread_missing_edge");
        assert!(!scx_brep::Located::loci(&ins).is_empty());
    }
}
