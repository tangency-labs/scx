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
//! **Currently live vs. reserved rule-table rows (`is_reader_implemented`, 47 live + 10 open):**
//! - Live readers populate: all `FootFact` variants except `FeetMeet`; all 8 `ObstacleFact`
//!   variants (`Clear`, `Boss`, `Wall`, `VoidWholeInsideStrip`, `VoidPartialInStrip`,
//!   `SubsurfaceHollowBrokenOpen`, `MultipleObstacles`, `Undecided`); `EndFact::{EntersSolid,
//!   EndTurnGt10Deg, EndTurnLe10Deg, WideningOpening, RisingTopBesideEnd, OnEarlierRound,
//!   RunsIntoCorner, ClosedLoop}`; `FitFact::{BandsApart, ParallelRibOverlap,
//!   LowStepMixedOverlapIsolated, LowStepMixedOverlapAtCorner, FaceUsedUpExact,
//!   FaceConsumedBySingleEdge, WholePartConsumed}`; and all 8 `CornerFact` variants.
//! - Open rows whose dedicated readers are not built yet (exact 10): `FootFact::FeetMeet`,
//!   `EndFact::{StandingOverEnd, SeparatedByShortSharpPiece, UsedUpBeforeTurn, EndsCrossOnStrip}`,
//!   and `FitFact::{NarrowFlatEqualOverlap, NarrowFlatUnequalOverlap,
//!   TwoRoundsCantBothHoldFarEdge, LowStepNarrowLowerFlat, GeneralMixedBandOverlap}`. They remain
//!   closed and exhaustively tested in [`crate::rules`]; any body needing them routes cleanly to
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
use crate::tier3::{
    RefinedPlan, UndecidedReason, UnreadFact as Tier3UnreadFact, build_tier3_scene,
    refine_candidates,
};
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

/// One spatial stretch along a support foot, canonically ordered by endpoint-oriented `[t0, t1]`,
/// smooth-hop depth, and atomic [`FootFact`] (PR #4510 Pass-2 Body 1 build-order invariance).
#[derive(Debug, Clone, PartialEq)]
pub struct FootStretchFact {
    /// Canonical normalized arc-fraction start in `[0.0, 1.0]` oriented from the
    /// lexicographically smaller 3D endpoint to the larger (`[0.0, 1.0]` for whole-edge events).
    pub t0: f64,
    /// Canonical normalized arc-fraction end in `[0.0, 1.0]`.
    pub t1: f64,
    /// Smooth-border hop depth (`0` on the edge's own support face, `>= 1` after a smooth roll).
    pub hop: u8,
    /// Atomic foot fact observed along this stretch.
    pub fact: FootFact,
}

/// Closed cause recording why spatial refinement left an edge or foot undecided (PR #4510 Pass-2
/// Body 4 — zero `_` wildcards against [`UndecidedReason`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum EdgeUndecidedCause {
    /// Gear-1 boundary overflow flag neither proved clear nor resolved.
    UnresolvedBoundaryOverflow,
    /// Gear-1 foreign-face interference flag neither proved clear nor confirmed obstructed.
    UnresolvedForeignInterference,
    /// Curved/NURBS obstacle lower bound inside reach without a confirmed closest point.
    UnverifiedObstacleBounds,
    /// Picked edge curves inward on a support face tighter than its face setback.
    TightEdgeCurvature,
    /// Non-analytic curved support face not proved curvature-fold-free across the whole edge.
    UnprovedSupportFold,
    /// Outward-leaning curved/grazing edge end lacked a proved finite run-on bound.
    UnboundedEndExtension,
    /// Inward directions at closest pair of two competing blend edges could not be read.
    UnreadCompetingBlendDirection,
    /// Dihedral angle varies along edge without a proved whole-edge lower bound.
    UnprovedVariableDihedral,
    /// Curved edge's in-face geodesic curvature was not proved bounded over the whole edge.
    UnprovedEdgeCurvature,
    /// Support face curves toward the rolling ball without a proved closed-form reach bound.
    CurvedSupportReach,
    /// Competing non-opposing bands overlap on a shared face without head-on opposing directions.
    OverlappingNonOpposingBands,
    /// Confirmed sharp cliff whose Mode B hold-line stations could not be solved cleanly.
    UnsolvedCliff,
    /// Tier-3 spatial search recorded an unread neighborhood fact on this edge or its supports.
    RefinedUnread,
}

impl EdgeUndecidedCause {
    /// Project [`UndecidedReason`] onto this closed enum (zero `_` wildcard arms).
    #[must_use]
    pub const fn from_undecided_reason(reason: UndecidedReason) -> Self {
        match reason {
            UndecidedReason::UnresolvedBoundaryOverflow => Self::UnresolvedBoundaryOverflow,
            UndecidedReason::UnresolvedForeignInterference => Self::UnresolvedForeignInterference,
            UndecidedReason::UnverifiedObstacleBounds => Self::UnverifiedObstacleBounds,
            UndecidedReason::TightEdgeCurvature => Self::TightEdgeCurvature,
            UndecidedReason::UnprovedSupportFold => Self::UnprovedSupportFold,
            UndecidedReason::UnboundedEndExtension => Self::UnboundedEndExtension,
            UndecidedReason::UnreadCompetingBlendDirection => Self::UnreadCompetingBlendDirection,
            UndecidedReason::UnprovedVariableDihedral => Self::UnprovedVariableDihedral,
            UndecidedReason::UnprovedEdgeCurvature => Self::UnprovedEdgeCurvature,
            UndecidedReason::CurvedSupportReach => Self::CurvedSupportReach,
            UndecidedReason::OverlappingNonOpposingBands => Self::OverlappingNonOpposingBands,
        }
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
    /// Independent per-foot facts for side 0 (`faces[0]`) and side 1 (`faces[1]`), reduced
    /// order-independently from [`Self::foot_stretches`].
    pub feet: [FootFact; 2],
    /// Canonically sorted per-stretch foot facts along side 0 and side 1 (build-order invariant).
    pub foot_stretches: [Vec<FootStretchFact>; 2],
    /// Independent per-foot orthogonal obstacle facts for side 0 and side 1, reduced
    /// order-independently from [`Self::obstacle_stretches`].
    pub obstacles: [ObstacleFact; 2],
    /// Canonically sorted & deduplicated obstacle kinds observed on side 0 and side 1.
    pub obstacle_stretches: [Vec<ObstacleFact>; 2],
    /// Canonically sorted & deduplicated causes if spatial refinement left this edge undecided.
    pub undecided_reasons: Vec<EdgeUndecidedCause>,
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
                foot_stretches: [Vec::new(), Vec::new()],
                obstacles: [ObstacleFact::Clear, ObstacleFact::Clear],
                obstacle_stretches: [Vec::new(), Vec::new()],
                undecided_reasons: Vec::new(),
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
    let gear1 = crate::tier3::gear1::check_gear1(body, asks, budget, cx.stop)?;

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

            // Read-only whole-part / flat-top / keep-features checks on `main`.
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

            // Body 2 & Body 3: read `keep_features::ahead` BEFORE foreign-obstacle classification
            // so (a) each hit attaches to its actual `(edge, side)` via `Kept::hits()` (pick-order
            // invariant!), (b) `is_boss == false` maps directly to `VoidWholeInsideStrip` (never
            // `Boss`!), and (c) cap/floor faces of kept features are recognized via `Kept::face_kind`.
            let kept_opt = if !has_explicit_end_stops
                && !has_whole_part_ball_filled
                && !has_taken_whole_refusal
                && !has_taken_whole_at_limit
                && !has_used_up_top
                && any_support_has_unasked_loop(body, &edge_facts, budget, cx.stop)?
            {
                let ahead = crate::keep_features::ahead(body, asks, opts.wall_foot, budget, cx)?;
                ahead.value.kept
            } else {
                None
            };

            if let Some(ref kept) = kept_opt {
                has_legacy_keep_features = true;
                for hit in kept.hits() {
                    cx.stop.check().map_err(|_| InsertError::Stopped)?;
                    budget.charge(1).map_err(InsertError::Exhausted)?;
                    if let Some(&idx) = edge_to_idx.get(&hit.edge)
                        && let Some(ef) = edge_facts.get_mut(idx)
                    {
                        let side =
                            usize::from(!ef.is_free_sheet_edge && ef.faces[1] == hit.support);
                        let kind = if hit.is_boss {
                            ObstacleFact::Boss
                        } else {
                            ObstacleFact::VoidWholeInsideStrip
                        };
                        push_obstacle_stretch(ef, side, kind);
                    }
                }
            }

            // Record smooth continuation faces per `(edge, side)` so a cliff found on a smooth
            // target face records `hop = 1` (enabling `SmoothThenSharpOut` / `SmoothThenWallIn`),
            // and measure the actual canonical `[t0, t1]` span of the smooth seam along `ef.edge`
            // so a split sharp+smooth face cleanly separates into disjoint stretches (Pass-3 Pt 1a).
            let mut smooth_targets: BTreeMap<(EdgeId, FaceId), usize> = BTreeMap::new();
            for sl in &refined.smooth_slivers {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&sl.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    let side_opt = if sl.consumed_slivers.contains(&ef.faces[0]) {
                        Some(0)
                    } else if !ef.is_free_sheet_edge && sl.consumed_slivers.contains(&ef.faces[1]) {
                        Some(1)
                    } else {
                        None
                    };
                    if let Some(side) = side_opt {
                        let primary_face = if side == 0 { ef.faces[0] } else { ef.faces[1] };
                        let next_face = sl
                            .consumed_slivers
                            .iter()
                            .copied()
                            .find(|&f| f != primary_face)
                            .unwrap_or(sl.target_face);
                        let (t0, t1) = canonical_smooth_seam_span(
                            body,
                            ef.edge,
                            primary_face,
                            next_face,
                            budget,
                            cx.stop,
                        )?;
                        push_foot_stretch(
                            ef,
                            side,
                            FootStretchFact {
                                t0,
                                t1,
                                hop: 0,
                                fact: FootFact::PastSmoothBorder,
                            },
                        );
                        smooth_targets.insert((sl.blend_edge, sl.target_face), side);
                    }
                }
            }

            // Map refined Tier-3 spatial events onto per-edge canonical stretches (build-order
            // invariant: never overwrite an earlier stretch on the same foot!).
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
                    let stretch = FootStretchFact {
                        t0: 0.0,
                        t1: 1.0,
                        hop: 0,
                        fact: foot_fact,
                    };
                    if ef.faces[0] == sw.face {
                        push_foot_stretch(ef, 0, stretch);
                    } else if !ef.is_free_sheet_edge && ef.faces[1] == sw.face {
                        push_foot_stretch(ef, 1, stretch);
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
                    let (t0, t1) = canonical_cliff_span(body, ef.edge, &cl.stations);
                    if ef.faces[0] == cl.cliff_face {
                        push_foot_stretch(
                            ef,
                            0,
                            FootStretchFact {
                                t0,
                                t1,
                                hop: 0,
                                fact: foot_fact,
                            },
                        );
                    } else if !ef.is_free_sheet_edge && ef.faces[1] == cl.cliff_face {
                        push_foot_stretch(
                            ef,
                            1,
                            FootStretchFact {
                                t0,
                                t1,
                                hop: 0,
                                fact: foot_fact,
                            },
                        );
                    } else if let Some(&side) = smooth_targets.get(&(cl.blend_edge, cl.cliff_face))
                    {
                        push_foot_stretch(
                            ef,
                            side,
                            FootStretchFact {
                                t0,
                                t1,
                                hop: 1,
                                fact: foot_fact,
                            },
                        );
                    }
                }
            }

            for obs in &refined.foreign_obstructions {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&obs.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    let (side, kind) = classify_foreign_obstacle(
                        body,
                        asks,
                        ef,
                        obs.obstacle_face,
                        kept_opt.as_ref(),
                        res_mm,
                        budget,
                        cx.stop,
                    )?;
                    push_obstacle_stretch(ef, side, kind);
                }
            }

            // Body 4: wire `refined.undecided`, `refined.unsolved_cliffs`, and
            // `refined.unread_facts` explicitly into `EdgeFacts` so an undecided edge/foot NEVER
            // falls through silently as `OnOwnFace` / `S1Plain`!
            for ev in &refined.undecided {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&ev.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    push_undecided_cause(ef, EdgeUndecidedCause::from_undecided_reason(ev.reason));
                    match ev.reason {
                        UndecidedReason::UnresolvedForeignInterference
                        | UndecidedReason::UnverifiedObstacleBounds => {
                            let side =
                                usize::from(!ef.is_free_sheet_edge && ev.face == Some(ef.faces[1]));
                            push_obstacle_stretch(ef, side, ObstacleFact::Undecided);
                        }
                        UndecidedReason::UnresolvedBoundaryOverflow
                        | UndecidedReason::TightEdgeCurvature
                        | UndecidedReason::UnprovedSupportFold
                        | UndecidedReason::UnboundedEndExtension
                        | UndecidedReason::UnreadCompetingBlendDirection
                        | UndecidedReason::UnprovedVariableDihedral
                        | UndecidedReason::UnprovedEdgeCurvature
                        | UndecidedReason::CurvedSupportReach
                        | UndecidedReason::OverlappingNonOpposingBands => {
                            let stretch = FootStretchFact {
                                t0: 0.0,
                                t1: 1.0,
                                hop: 0,
                                fact: FootFact::Undecided,
                            };
                            if ev.face == Some(ef.faces[0]) {
                                push_foot_stretch(ef, 0, stretch);
                            } else if !ef.is_free_sheet_edge && ev.face == Some(ef.faces[1]) {
                                push_foot_stretch(ef, 1, stretch);
                            } else {
                                push_foot_stretch(ef, 0, stretch.clone());
                                if !ef.is_free_sheet_edge {
                                    push_foot_stretch(ef, 1, stretch);
                                }
                            }
                        }
                    }
                }
            }
            for uc in &refined.unsolved_cliffs {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if let Some(&idx) = edge_to_idx.get(&uc.blend_edge)
                    && let Some(ef) = edge_facts.get_mut(idx)
                {
                    push_undecided_cause(ef, EdgeUndecidedCause::UnsolvedCliff);
                    let stretch = FootStretchFact {
                        t0: 0.0,
                        t1: 1.0,
                        hop: 0,
                        fact: FootFact::Undecided,
                    };
                    if ef.faces[0] == uc.cliff_face {
                        push_foot_stretch(ef, 0, stretch);
                    } else if !ef.is_free_sheet_edge && ef.faces[1] == uc.cliff_face {
                        push_foot_stretch(ef, 1, stretch);
                    } else {
                        push_foot_stretch(ef, 0, stretch);
                    }
                }
            }
            for uf in &refined.unread_facts {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                match *uf {
                    Tier3UnreadFact::Edge { edge, .. } => {
                        if let Some(&idx) = edge_to_idx.get(&edge)
                            && let Some(ef) = edge_facts.get_mut(idx)
                        {
                            push_undecided_cause(ef, EdgeUndecidedCause::RefinedUnread);
                            let stretch = FootStretchFact {
                                t0: 0.0,
                                t1: 1.0,
                                hop: 0,
                                fact: FootFact::Undecided,
                            };
                            push_foot_stretch(ef, 0, stretch.clone());
                            if !ef.is_free_sheet_edge {
                                push_foot_stretch(ef, 1, stretch);
                            }
                        }
                    }
                    Tier3UnreadFact::Face { face, .. } => {
                        for ef in &mut edge_facts {
                            if ef.faces[0] == face
                                || (!ef.is_free_sheet_edge && ef.faces[1] == face)
                            {
                                push_undecided_cause(ef, EdgeUndecidedCause::RefinedUnread);
                                let side =
                                    usize::from(!ef.is_free_sheet_edge && ef.faces[1] == face);
                                push_foot_stretch(
                                    ef,
                                    side,
                                    FootStretchFact {
                                        t0: 0.0,
                                        t1: 1.0,
                                        hop: 0,
                                        fact: FootFact::Undecided,
                                    },
                                );
                            }
                        }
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
    //     to `FootFact::PastSharpOutUnheldOrTangentChain` (`#7`), then canonically sort and reduce
    //     `foot_stretches` -> `feet` and `obstacle_stretches` -> `obstacles` (order-independent!).
    for ef in &mut edge_facts {
        let on_tangent_chain = ef.end_vertices.is_some()
            && (ef.ends[0] == EndFact::EndTurnLe10Deg || ef.ends[1] == EndFact::EndTurnLe10Deg);
        let default_feet = if ef.is_free_sheet_edge {
            [FootFact::OnOwnFace, FootFact::AtFreeSheetEdge]
        } else {
            [FootFact::OnOwnFace, FootFact::OnOwnFace]
        };
        for (((stretches, foot), default_foot), (obs_stretches, obs)) in ef
            .foot_stretches
            .iter_mut()
            .zip(ef.feet.iter_mut())
            .zip(default_feet)
            .zip(
                ef.obstacle_stretches
                    .iter_mut()
                    .zip(ef.obstacles.iter_mut()),
            )
        {
            if on_tangent_chain {
                for st in stretches.iter_mut() {
                    if matches!(
                        st.fact,
                        FootFact::PastSharpOutHoldableConstantR
                            | FootFact::PastSharpOutHoldableVaryingR
                    ) {
                        st.fact = FootFact::PastSharpOutUnheldOrTangentChain;
                    }
                }
            }
            canonicalize_foot_stretches(stretches);
            *foot = reduce_foot_stretches(stretches, default_foot);

            obs_stretches.sort();
            obs_stretches.dedup();
            *obs = reduce_obstacle_stretches(obs_stretches);
        }
        ef.undecided_reasons.sort();
        ef.undecided_reasons.dedup();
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

/// Push a foot stretch fact onto `ef.foot_stretches[side]`.
fn push_foot_stretch(ef: &mut EdgeFacts, side: usize, stretch: FootStretchFact) {
    if let Some(slot) = ef.foot_stretches.get_mut(side) {
        slot.push(stretch);
    }
}

/// Push an obstacle fact onto `ef.obstacle_stretches[side]`.
fn push_obstacle_stretch(ef: &mut EdgeFacts, side: usize, obs: ObstacleFact) {
    if obs != ObstacleFact::Clear
        && let Some(slot) = ef.obstacle_stretches.get_mut(side)
    {
        slot.push(obs);
    }
}

/// Push an undecided cause onto `ef.undecided_reasons`.
fn push_undecided_cause(ef: &mut EdgeFacts, cause: EdgeUndecidedCause) {
    ef.undecided_reasons.push(cause);
}

/// Quantize a coordinate to `1e-4` mm for deterministic, rotation/noise-tolerant endpoint ordering.
fn quantize_coord(v: f64) -> i64 {
    #[allow(clippy::cast_possible_truncation)]
    {
        (v * 1.0e4).round() as i64
    }
}

/// Canonical normalized arc-fraction `[t0, t1]` in `[0.0, 1.0]` for a cliff hold-line event's
/// stations along `edge_id`, oriented from the lexicographically smaller 3D endpoint to the larger
/// so reversing edge orientation or flipping build order produces identical `[t0, t1]`.
fn canonical_cliff_span(
    body: &Brep,
    edge_id: EdgeId,
    stations: &[crate::tier3::HoldLineStation],
) -> (f64, f64) {
    let Some(ev) = body.edge(edge_id) else {
        return (0.0, 1.0);
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return (0.0, 1.0);
    };
    let t_min = interval.min();
    let t_max = interval.max();
    let span = t_max - t_min;
    if span <= 1.0e-12 || stations.is_empty() {
        return (0.0, 1.0);
    }
    let p_start = curve.point(t_min);
    let p_end = curve.point(t_max);
    let key_s = (
        quantize_coord(p_start.x),
        quantize_coord(p_start.y),
        quantize_coord(p_start.z),
    );
    let key_e = (
        quantize_coord(p_end.x),
        quantize_coord(p_end.y),
        quantize_coord(p_end.z),
    );
    let reverse = key_e < key_s;

    let project_frac = |pt: Point3| -> f64 {
        let mut best_u = 0.0_f64;
        let mut best_d2 = f64::INFINITY;
        for k in 0..=16_usize {
            let u = (k as f64) / 16.0;
            let q = curve.point(t_min + u * span);
            let diff = pt - q;
            let d2 = diff.dot(diff);
            if d2 < best_d2 {
                best_d2 = d2;
                best_u = u;
            }
        }
        if reverse { 1.0 - best_u } else { best_u }
    };

    let mut lo = 1.0_f64;
    let mut hi = 0.0_f64;
    for st in stations {
        let u = project_frac(st.edge_point);
        if u < lo {
            lo = u;
        }
        if u > hi {
            hi = u;
        }
    }
    if lo > hi {
        (0.0, 1.0)
    } else {
        (lo.clamp(0.0, 1.0), hi.clamp(0.0, 1.0))
    }
}

/// Canonical normalized arc-fraction `[t0, t1]` in `[0.0, 1.0]` along `edge_id` for the smooth
/// seam edge(s) connecting `primary_face` and `next_face` (Pass-3 Point 1a).
fn canonical_smooth_seam_span(
    body: &Brep,
    edge_id: EdgeId,
    primary_face: FaceId,
    next_face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), ReaderError> {
    let Some(ev) = body.edge(edge_id) else {
        return Ok((0.0, 1.0));
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return Ok((0.0, 1.0));
    };
    let t_min = interval.min();
    let t_max = interval.max();
    let span = t_max - t_min;
    if span <= 1.0e-12 {
        return Ok((0.0, 1.0));
    }
    let p_start = curve.point(t_min);
    let p_end = curve.point(t_max);
    let key_s = (
        quantize_coord(p_start.x),
        quantize_coord(p_start.y),
        quantize_coord(p_start.z),
    );
    let key_e = (
        quantize_coord(p_end.x),
        quantize_coord(p_end.y),
        quantize_coord(p_end.z),
    );
    let reverse = key_e < key_s;

    let project_frac = |pt: Point3| -> f64 {
        let mut best_u = 0.0_f64;
        let mut best_d2 = f64::INFINITY;
        for k in 0..=32_usize {
            let u = (k as f64) / 32.0;
            let q = curve.point(t_min + u * span);
            let diff = pt - q;
            let d2 = diff.dot(diff);
            if d2 < best_d2 {
                best_d2 = d2;
                best_u = u;
            }
        }
        if reverse { 1.0 - best_u } else { best_u }
    };

    let mut lo = 1.0_f64;
    let mut hi = 0.0_f64;
    if let Some(pf) = body.face(primary_face) {
        for lp in pf.loops() {
            for u in lp.uses() {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let seam_edge = u.edge();
                if !seam_edge.fins().any(|fin| fin.face == next_face) {
                    continue;
                }
                if let EdgeShape::Curve {
                    curve: sc,
                    interval: siv,
                } = seam_edge.shape()
                {
                    let s_lo = siv.min();
                    let s_span = siv.max() - s_lo;
                    for k in 0..=8_usize {
                        let q = sc.point(s_lo + s_span * ((k as f64) / 8.0));
                        let frac = project_frac(q);
                        if frac < lo {
                            lo = frac;
                        }
                        if frac > hi {
                            hi = frac;
                        }
                    }
                }
            }
        }
    }
    if lo > hi {
        Ok((0.0, 1.0))
    } else {
        Ok((lo.clamp(0.0, 1.0), hi.clamp(0.0, 1.0)))
    }
}

/// Canonically sort and deduplicate `stretches` by `(hop, fact, quantized t0, quantized t1)`.
fn canonicalize_foot_stretches(stretches: &mut Vec<FootStretchFact>) {
    stretches.sort_by(|a, b| {
        (a.hop, a.fact, quantize_coord(a.t0), quantize_coord(a.t1)).cmp(&(
            b.hop,
            b.fact,
            quantize_coord(b.t0),
            quantize_coord(b.t1),
        ))
    });
    stretches.dedup_by(|a, b| {
        a.hop == b.hop
            && a.fact == b.fact
            && quantize_coord(a.t0) == quantize_coord(b.t0)
            && quantize_coord(a.t1) == quantize_coord(b.t1)
    });
}

/// Whether two canonical arc-fraction stretches `[t0, t1]` overlap over a non-degenerate span
/// (disjoint stretches meeting only at a boundary point such as `[0.0, 0.5]` and `[0.5, 1.0]`
/// return `false`).
fn stretches_overlap(a: &FootStretchFact, b: &FootStretchFact) -> bool {
    a.t0.max(b.t0) < a.t1.min(b.t1) - 1.0e-3
}

/// Order-independent reduction of per-stretch foot facts into one closed [`FootFact`] (Pass-2
/// Body 1 & Body 4; Pass-3 Points 2 & 3):
/// - Any `FootFact::Undecided` entry ALWAYS wins (`Undecided` is never hidden behind a found
///   border!).
/// - `SmoothThenSharpOut` / `SmoothThenWallIn` ONLY emit when a `hop >= 1` sharp/wall stretch
///   overlaps a `hop == 0` `PastSmoothBorder` stretch (and there is no competing `hop == 0`
///   border kind).
/// - Two or more distinct `hop == 0` border kinds (including disjoint `[0.0, 0.5]` smooth +
///   `[0.5, 1.0]` sharp) ALWAYS reduce to `FootFact::MultiBorderAlongLength`.
fn reduce_foot_stretches(stretches: &[FootStretchFact], default_foot: FootFact) -> FootFact {
    // Pass-3 Point 3: `Undecided` beside any found border MUST NEVER disappear.
    if stretches.iter().any(|s| s.fact == FootFact::Undecided) {
        return FootFact::Undecided;
    }
    if stretches
        .iter()
        .any(|s| s.fact == FootFact::TightCurvatureUnbuildable)
    {
        return FootFact::TightCurvatureUnbuildable;
    }
    if stretches
        .iter()
        .any(|s| s.fact == FootFact::TightCurvatureBridgeable)
    {
        return FootFact::TightCurvatureBridgeable;
    }

    let is_sharp_out = |f: FootFact| {
        matches!(
            f,
            FootFact::PastSharpOutHoldableConstantR
                | FootFact::PastSharpOutHoldableVaryingR
                | FootFact::PastSharpOutTypedAngleChamfer
                | FootFact::PastSharpOutUnheldOrTangentChain
        )
    };
    let is_wall_in = |f: FootFact| {
        matches!(
            f,
            FootFact::PastWallInFarBoundaryHoldable
                | FootFact::PastWallInFarBoundarySharedCorner
                | FootFact::PastWallInInterior
        )
    };

    let mut hop0_borders: Vec<&FootStretchFact> = Vec::new();
    let mut hop1_borders: Vec<&FootStretchFact> = Vec::new();
    for st in stretches {
        match st.fact {
            FootFact::OnOwnFace | FootFact::AtFreeSheetEdge => {}
            FootFact::Undecided
            | FootFact::PastSmoothBorder
            | FootFact::PastSharpOutHoldableConstantR
            | FootFact::PastSharpOutHoldableVaryingR
            | FootFact::PastSharpOutTypedAngleChamfer
            | FootFact::PastSharpOutUnheldOrTangentChain
            | FootFact::PastWallInFarBoundaryHoldable
            | FootFact::PastWallInFarBoundarySharedCorner
            | FootFact::PastWallInInterior
            | FootFact::MultiBorderAlongLength
            | FootFact::SmoothThenSharpOut
            | FootFact::SmoothThenWallIn
            | FootFact::FeetMeet
            | FootFact::TightCurvatureBridgeable
            | FootFact::TightCurvatureUnbuildable => {
                if st.hop == 0 {
                    hop0_borders.push(st);
                } else {
                    hop1_borders.push(st);
                }
            }
        }
    }

    let mut distinct_hop0: Vec<FootFact> = Vec::new();
    for st in &hop0_borders {
        if !distinct_hop0.contains(&st.fact) {
            distinct_hop0.push(st.fact);
        }
    }

    // Pass-3 Point 2: `SmoothThenSharpOut` / `SmoothThenWallIn` ONLY when a `hop >= 1`
    // sharp/wall border lies behind an overlapping `hop == 0` smooth border, with no other
    // distinct `hop == 0` border kind competing along the edge.
    let hop0_only_smooth = distinct_hop0.as_slice() == [FootFact::PastSmoothBorder];
    if hop0_only_smooth && !hop1_borders.is_empty() {
        let overlapping_hop1: Vec<FootFact> = hop1_borders
            .iter()
            .filter(|h1| hop0_borders.iter().any(|h0| stretches_overlap(h0, h1)))
            .map(|h1| h1.fact)
            .collect();
        if !overlapping_hop1.is_empty() {
            if overlapping_hop1.iter().all(|&f| is_sharp_out(f)) {
                return FootFact::SmoothThenSharpOut;
            }
            if overlapping_hop1.iter().all(|&f| is_wall_in(f)) {
                return FootFact::SmoothThenWallIn;
            }
            return FootFact::MultiBorderAlongLength;
        }
    }

    // Combine any remaining distinct border kinds across `hop == 0` (and any non-overlapping
    // `hop >= 1` stretches). Two or more distinct kinds ALWAYS reduce to `MultiBorderAlongLength`.
    let mut distinct_all = distinct_hop0;
    for st in &hop1_borders {
        if !distinct_all.contains(&st.fact) {
            distinct_all.push(st.fact);
        }
    }
    if distinct_all.len() >= 2 {
        return FootFact::MultiBorderAlongLength;
    }
    if let Some(&only) = distinct_all.first() {
        return only;
    }
    default_foot
}

/// Order-independent reduction of obstacle kinds observed under one foot into a closed
/// [`ObstacleFact`] (never silently drops a second obstacle of a different kind, and never hides
/// `ObstacleFact::Undecided` behind a found obstacle — Pass-3 Point 3!).
fn reduce_obstacle_stretches(obstacles: &[ObstacleFact]) -> ObstacleFact {
    // Pass-3 Point 3: `Undecided` beside any found obstacle MUST NEVER disappear.
    if obstacles.contains(&ObstacleFact::Undecided) {
        return ObstacleFact::Undecided;
    }
    let mut concrete: Vec<ObstacleFact> = Vec::new();
    for &obs in obstacles {
        match obs {
            ObstacleFact::Clear | ObstacleFact::Undecided => {}
            ObstacleFact::MultipleObstacles => return ObstacleFact::MultipleObstacles,
            ObstacleFact::Boss
            | ObstacleFact::Wall
            | ObstacleFact::VoidWholeInsideStrip
            | ObstacleFact::VoidPartialInStrip
            | ObstacleFact::SubsurfaceHollowBrokenOpen => {
                if !concrete.contains(&obs) {
                    concrete.push(obs);
                }
            }
        }
    }
    if concrete.len() >= 2 {
        return ObstacleFact::MultipleObstacles;
    }
    if let Some(&only) = concrete.first() {
        return only;
    }
    ObstacleFact::Clear
}

/// Closest point on `edge_id`'s curve to `query_pt` (charging `budget` and polling `stop`).
fn closest_point_on_edge_curve(
    body: &Brep,
    edge_id: EdgeId,
    query_pt: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3)>, ReaderError> {
    let Some(ev) = body.edge(edge_id) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return Ok(None);
    };
    let t_min = interval.min();
    let t_max = interval.max();
    let span = t_max - t_min;
    let mut best_t = t_min;
    let mut best_p = curve.point(t_min);
    let d0 = query_pt - best_p;
    let mut best_d2 = d0.dot(d0);
    let samples = 16_usize;
    for k in 1..=samples {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let t = t_min + span * (k as f64) / (samples as f64);
        let p = curve.point(t);
        let diff = query_pt - p;
        let d2 = diff.dot(diff);
        if d2 < best_d2 {
            best_d2 = d2;
            best_t = t;
            best_p = p;
        }
    }
    // 6 rounds of local ternary refinement around `best_t`.
    let mut step = span / (samples as f64);
    for _ in 0..6 {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        for delta in [-step * 0.5, step * 0.5] {
            let t = (best_t + delta).clamp(t_min, t_max);
            let p = curve.point(t);
            let diff = query_pt - p;
            let d2 = diff.dot(diff);
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = t;
                best_p = p;
            }
        }
        step *= 0.5;
    }
    Ok(Some((best_t, best_p)))
}

/// Outward unit normal of `face_id` evaluated near `pt` via closest-UV projection.
fn face_outward_normal_near(body: &Brep, face_id: FaceId, pt: Point3) -> Option<Vec3> {
    let fv = body.face(face_id)?;
    let seed = match fv.surface() {
        scx_surface::Surface::Nurbs(n) => {
            let dom = n.domain();
            scx_num::vector2d::Point2::new(
                0.5 * (dom.min().x + dom.max().x),
                0.5 * (dom.min().y + dom.max().y),
            )
        }
        _ => scx_num::vector2d::Point2::new(0.0, 0.0),
    };
    let uv = crate::tier3::gear1::project_point_onto_surface_fast(fv.surface(), pt, seed)
        .unwrap_or(seed);
    face_outward_normal(body, face_id, uv)
}

/// Determine which support side (`0` or `1`) a foreign obstacle face affects and whether it is a
/// `Boss`, `Wall`, `VoidWholeInsideStrip`, `VoidPartialInStrip`, or `SubsurfaceHollowBrokenOpen`
/// (`#9`, Pass-2 Body 3), charging budget and polling stop (review #12).
#[allow(clippy::too_many_arguments)]
fn classify_foreign_obstacle(
    body: &Brep,
    asks: &[BlendAsk],
    ef: &EdgeFacts,
    obs_face: FaceId,
    kept: Option<&crate::keep_features::Kept>,
    res_mm: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(usize, ObstacleFact), ReaderError> {
    // Check whether `obs_face` touches a loop of `support`, returning `Some(loop_idx)`.
    let mut touches = |support: FaceId| -> Result<Option<usize>, ReaderError> {
        let Some(fv) = body.face(support) else {
            return Ok(None);
        };
        for (loop_idx, lp) in fv.loops().enumerate() {
            for u in lp.uses() {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                if u.edge().fins().any(|fin| fin.face == obs_face) {
                    return Ok(Some(loop_idx));
                }
            }
        }
        Ok(None)
    };

    let touch0 = touches(ef.faces[0])?;
    let touch1 = if ef.is_free_sheet_edge {
        None
    } else {
        touches(ef.faces[1])?
    };

    // If `keep_features::ahead` already classified `obs_face` (including a boss's top cap or a
    // pocket's floor face!), keep that exact classification so a single boss/pocket never splits
    // into a spurious `MultipleObstacles` (`Boss + Wall`).
    if let Some(is_boss) = kept.and_then(|k| k.face_kind(obs_face)) {
        let side = usize::from(touch1.is_some());
        let kind = if is_boss {
            ObstacleFact::Boss
        } else {
            ObstacleFact::VoidWholeInsideStrip
        };
        return Ok((side, kind));
    }

    if let Some(loop_idx) = touch0.or(touch1) {
        let (side, support_face) = if touch0.is_some() {
            (0, ef.faces[0])
        } else {
            (1, ef.faces[1])
        };
        let on_inner_loop = loop_idx > 0;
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
                // Body 3: check whether the ENTIRE recessed inner loop lies strictly within the
                // blend strip's footprint reach (`< reach - res_mm`) -> `VoidWholeInsideStrip`.
                let reach = strip_footprint_reach_mm(body, asks, ef);
                let mut max_loop_dist = 0.0_f64;
                let mut measured = false;
                if let Some(sf) = body.face(support_face)
                    && let Some(inner_lp) = sf.loops().nth(loop_idx)
                {
                    for u in inner_lp.uses() {
                        stop.check().map_err(|_| InsertError::Stopped)?;
                        budget.charge(1).map_err(InsertError::Exhausted)?;
                        let p_v = u.edge().start().point();
                        if let Some((_, pe)) =
                            closest_point_on_edge_curve(body, ef.edge, p_v, budget, stop)?
                        {
                            measured = true;
                            let d = (p_v - pe).length();
                            if d > max_loop_dist {
                                max_loop_dist = d;
                            }
                        }
                        if let Some(p_m) = u.edge().middle()
                            && let Some((_, pe)) =
                                closest_point_on_edge_curve(body, ef.edge, p_m, budget, stop)?
                        {
                            measured = true;
                            let d = (p_m - pe).length();
                            if d > max_loop_dist {
                                max_loop_dist = d;
                            }
                        }
                    }
                }
                if measured && reach > 0.0 && max_loop_dist < reach - res_mm {
                    ObstacleFact::VoidWholeInsideStrip
                } else {
                    ObstacleFact::VoidPartialInStrip
                }
            } else {
                ObstacleFact::Boss
            }
        } else {
            ObstacleFact::Wall
        };
        return Ok((side, kind));
    }

    // `obs_face` touches NEITHER support face along a shared edge.
    // Pass-3 Points 1b & 4.1:
    // 1. Find the true rotation- and seam-azimuth-invariant closest point `(p_obs, p_edge)` on
    //    `obs_face` to `ef.edge` (refined across all boundary edge curves + interior projection).
    // 2. Check whether `obs_face` shares ANY vertex with either support face (e.g., an exterior
    //    vertical divider wall meeting the top face at a corner vertex is NEVER a subsurface
    //    hollow).
    // 3. Classify `SubsurfaceHollowBrokenOpen` ONLY when:
    //    - `ef.is_convex` (convex blend cuts into solid),
    //    - `obs_face` shares neither an edge nor a vertex with `ef.faces[0]` / `ef.faces[1]`,
    //    - `h0 < -res_mm && h1 < -res_mm` (strictly buried behind BOTH support planes), AND
    //    - `(p_obs - p_edge) · n_obs > res_mm` (moving from `p_edge` through solid to `p_obs`
    //      exits the solid into an interior hollow rather than meeting an exterior wall!).
    let mut shares_vertex_with = |support: FaceId| -> Result<bool, ReaderError> {
        let (Some(sf), Some(of)) = (body.face(support), body.face(obs_face)) else {
            return Ok(false);
        };
        let mut sup_verts: BTreeSet<VertexId> = BTreeSet::new();
        for lp in sf.loops() {
            for u in lp.uses() {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let [v0, v1] = u.edge().ends();
                sup_verts.insert(v0);
                sup_verts.insert(v1);
            }
        }
        for lp in of.loops() {
            for u in lp.uses() {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let [v0, v1] = u.edge().ends();
                if sup_verts.contains(&v0) || sup_verts.contains(&v1) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    };
    let shares_v0 = shares_vertex_with(ef.faces[0])?;
    let shares_v1 = if ef.is_free_sheet_edge {
        false
    } else {
        shares_vertex_with(ef.faces[1])?
    };

    let best_pair = closest_point_on_face_to_edge(body, obs_face, ef.edge, budget, stop)?;

    if let Some((p_obs, p_edge, _)) = best_pair
        && !ef.is_free_sheet_edge
        && let Some(n0) = face_outward_normal_near(body, ef.faces[0], p_edge)
        && let Some(n1) = face_outward_normal_near(body, ef.faces[1], p_edge)
    {
        let h0 = (p_obs - p_edge).dot(n0);
        let h1 = (p_obs - p_edge).dot(n1);
        let a0 = h0.abs();
        let a1 = h1.abs();
        let side = usize::from(a1 + 1.0e-4 < a0);
        let exits_into_hollow = face_outward_normal_near(body, obs_face, p_obs)
            .is_some_and(|n_obs| (p_obs - p_edge).dot(n_obs) > res_mm);
        if ef.is_convex
            && !shares_v0
            && !shares_v1
            && h0 < -res_mm
            && h1 < -res_mm
            && exits_into_hollow
        {
            return Ok((side, ObstacleFact::SubsurfaceHollowBrokenOpen));
        }
        return Ok((side, ObstacleFact::Wall));
    }

    Ok((0, ObstacleFact::Wall))
}

/// Rotation- and seam-azimuth-invariant closest point `(p_obs, p_edge, dist_sq)` between
/// `obs_face` (all boundary edge curves + interior surface projection) and `blend_edge`.
fn closest_point_on_face_to_edge(
    body: &Brep,
    obs_face: FaceId,
    blend_edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Point3, f64)>, ReaderError> {
    let Some(of) = body.face(obs_face) else {
        return Ok(None);
    };
    let mut best: Option<(Point3, Point3, f64)> = None;
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);

    for lp in of.loops() {
        for u in lp.uses() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let lo = interval.min();
            let hi = interval.max();
            let span = hi - lo;
            if span <= 1.0e-12 {
                let p = curve.point(lo);
                if let Some((_, pe)) =
                    closest_point_on_edge_curve(body, blend_edge, p, budget, stop)?
                {
                    let diff = p - pe;
                    let d2 = diff.dot(diff);
                    if best.is_none_or(|(_, _, cur)| d2 < cur) {
                        best = Some((p, pe, d2));
                    }
                }
                continue;
            }
            let n = 16_usize;
            let mut best_k = 0_usize;
            let mut best_edge_d2 = f64::INFINITY;
            for k in 0..=n {
                let t = lo + span * ((k as f64) / (n as f64));
                let p = curve.point(t);
                if let Some((_, pe)) =
                    closest_point_on_edge_curve(body, blend_edge, p, budget, stop)?
                {
                    let diff = p - pe;
                    let d2 = diff.dot(diff);
                    if d2 < best_edge_d2 {
                        best_edge_d2 = d2;
                        best_k = k;
                    }
                    if best.is_none_or(|(_, _, cur)| d2 < cur) {
                        best = Some((p, pe, d2));
                    }
                }
            }
            // Refine around `best_k` with golden-section search so the minimum is invariant to
            // periodic seam azimuth and rigid-body rotation.
            let step = span / (n as f64);
            let mut a = (lo + step * (best_k as f64) - step).max(lo);
            let mut b = (lo + step * (best_k as f64) + step).min(hi);
            for _ in 0..16_usize {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let c = b - phi * (b - a);
                let d = a + phi * (b - a);
                let pc = curve.point(c);
                let pd = curve.point(d);
                let dc = closest_point_on_edge_curve(body, blend_edge, pc, budget, stop)?.map_or(
                    f64::INFINITY,
                    |(_, pe)| {
                        let diff = pc - pe;
                        let d2 = diff.dot(diff);
                        if best.is_none_or(|(_, _, cur)| d2 < cur) {
                            best = Some((pc, pe, d2));
                        }
                        d2
                    },
                );
                let dd = closest_point_on_edge_curve(body, blend_edge, pd, budget, stop)?.map_or(
                    f64::INFINITY,
                    |(_, pe)| {
                        let diff = pd - pe;
                        let d2 = diff.dot(diff);
                        if best.is_none_or(|(_, _, cur)| d2 < cur) {
                            best = Some((pd, pe, d2));
                        }
                        d2
                    },
                );
                if dc < dd {
                    b = d;
                } else {
                    a = c;
                }
            }
        }
    }

    // Also probe `obs_face` interior by projecting samples along `blend_edge` onto `obs_face`
    // (handles buried horizontal bores whose closest point lies in the cylinder interior rather
    // than on its end rims).
    if let Some(ev) = body.edge(blend_edge)
        && let EdgeShape::Curve { curve, interval } = ev.shape()
    {
        let uvb = of.uv_box();
        let seed = match of.surface() {
            scx_surface::Surface::Nurbs(n) => {
                let d = n.domain();
                scx_num::vector2d::Point2::new(
                    0.5 * (d.min().x + d.max().x),
                    0.5 * (d.min().y + d.max().y),
                )
            }
            _ => uvb.map_or_else(
                || scx_num::vector2d::Point2::new(0.0, 0.0),
                |b| {
                    scx_num::vector2d::Point2::new(
                        0.5 * (b.min().x + b.max().x),
                        0.5 * (b.min().y + b.max().y),
                    )
                },
            ),
        };
        let lo = interval.min();
        let span = interval.max() - lo;
        for k in 0..=8_usize {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let pe = curve.point(lo + span * ((k as f64) / 8.0));
            if let Some(uv) =
                crate::tier3::gear1::project_point_onto_surface_fast(of.surface(), pe, seed)
                && matches!(
                    of.contains_uv(uv),
                    Some(scx_brep::UvSide::Inside | scx_brep::UvSide::Near)
                )
            {
                let p_obs = of.surface().point(uv);
                let diff = p_obs - pe;
                let d2 = diff.dot(diff);
                if best.is_none_or(|(_, _, cur)| d2 < cur) {
                    best = Some((p_obs, pe, d2));
                }
            }
        }
    }

    Ok(best)
}

/// Footprint reach on a support face for `ef` (in mm): `r / tan(dihedral / 2)` for a circular
/// round, or `ask.size.scale().mm()` as a direct fallback.
fn strip_footprint_reach_mm(body: &Brep, asks: &[BlendAsk], ef: &EdgeFacts) -> f64 {
    let Some(ask) = asks.get(ef.ask_index) else {
        return 0.0;
    };
    let r = ask.size.scale().mm();
    if ef.is_free_sheet_edge {
        return r;
    }
    if let Some((dihedral, _)) = edge_dihedral_and_convexity(body, ef.edge, ef.faces) {
        let half = 0.5 * dihedral;
        let t = scx_num::fmath::tan(half);
        if t.is_finite() && t > 1.0e-3 {
            return r / t;
        }
    }
    r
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

    #[test]
    fn pass3_point2_reduce_foot_stretches_respects_hop_and_disjoint_vs_overlapping_intervals() {
        // (a) Disjoint `hop = 0` stretches `[0.0, 0.5]` smooth + `[0.5, 1.0]` sharp
        //     MUST reduce to `MultiBorderAlongLength` (NOT `SmoothThenSharpOut`!).
        let disjoint_sm_sh = [
            FootStretchFact {
                t0: 0.0,
                t1: 0.5,
                hop: 0,
                fact: FootFact::PastSmoothBorder,
            },
            FootStretchFact {
                t0: 0.5,
                t1: 1.0,
                hop: 0,
                fact: FootFact::PastSharpOutHoldableConstantR,
            },
        ];
        assert_eq!(
            reduce_foot_stretches(&disjoint_sm_sh, FootFact::OnOwnFace),
            FootFact::MultiBorderAlongLength
        );
        // Same in reverse order (strictly order-independent).
        let disjoint_sh_sm = [disjoint_sm_sh[1].clone(), disjoint_sm_sh[0].clone()];
        assert_eq!(
            reduce_foot_stretches(&disjoint_sh_sm, FootFact::OnOwnFace),
            FootFact::MultiBorderAlongLength
        );

        // (b) Sequential `hop = 0` smooth `[0.0, 1.0]` + `hop = 1` sharp `[0.0, 1.0]`
        //     MUST reduce to `SmoothThenSharpOut`.
        let sequential_sharp = [
            FootStretchFact {
                t0: 0.0,
                t1: 1.0,
                hop: 0,
                fact: FootFact::PastSmoothBorder,
            },
            FootStretchFact {
                t0: 0.0,
                t1: 1.0,
                hop: 1,
                fact: FootFact::PastSharpOutHoldableConstantR,
            },
        ];
        assert_eq!(
            reduce_foot_stretches(&sequential_sharp, FootFact::OnOwnFace),
            FootFact::SmoothThenSharpOut
        );

        // (c) Sequential `hop = 0` smooth `[0.0, 1.0]` + `hop = 1` wall `[0.0, 1.0]`
        //     MUST reduce to `SmoothThenWallIn`.
        let sequential_wall = [
            FootStretchFact {
                t0: 0.0,
                t1: 1.0,
                hop: 0,
                fact: FootFact::PastSmoothBorder,
            },
            FootStretchFact {
                t0: 0.0,
                t1: 1.0,
                hop: 1,
                fact: FootFact::PastWallInInterior,
            },
        ];
        assert_eq!(
            reduce_foot_stretches(&sequential_wall, FootFact::OnOwnFace),
            FootFact::SmoothThenWallIn
        );
    }

    #[test]
    fn pass3_point3_undecided_beside_found_border_or_obstacle_never_disappears() {
        let foot_with_undecided = [
            FootStretchFact {
                t0: 0.0,
                t1: 0.5,
                hop: 0,
                fact: FootFact::PastSharpOutHoldableConstantR,
            },
            FootStretchFact {
                t0: 0.5,
                t1: 1.0,
                hop: 0,
                fact: FootFact::Undecided,
            },
        ];
        assert_eq!(
            reduce_foot_stretches(&foot_with_undecided, FootFact::OnOwnFace),
            FootFact::Undecided
        );

        let obs_with_undecided = [ObstacleFact::Boss, ObstacleFact::Undecided];
        assert_eq!(
            reduce_obstacle_stretches(&obs_with_undecided),
            ObstacleFact::Undecided
        );
        let obs_multi_with_undecided = [
            ObstacleFact::Boss,
            ObstacleFact::VoidWholeInsideStrip,
            ObstacleFact::Undecided,
        ];
        assert_eq!(
            reduce_obstacle_stretches(&obs_multi_with_undecided),
            ObstacleFact::Undecided
        );
    }
}
