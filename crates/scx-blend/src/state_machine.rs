// Written for solidcorex. Apache-2.0.
//! Deterministic state machine and Option-(a) whole-body executor for the rule-based blend planner
//! (`blend-selection-gist.md` §3, §8, §9; PR #4510 review fixes #1–#3, #5–#7, #11).
//!
//! Strict two-phase architecture:
//!
//! 1. **Pure Planning ([`plan_execution`] / [`plan_execution_with_policy`]):** Consumes only
//!    [`PartFacts`] and [`BlendOptions`] (no `&Brep`, no mutation, zero building), exhaustively
//!    evaluates every per-edge foot/end rule, fit rule, and corner rule from [`crate::rules`],
//!    and computes an ordered [`ExecutionPlan`] plus its Option-(a) [`PlanDispatch`].
//! 2. **Option-(a) Isolated Execution ([`execute_plan`]):** Takes a specialized builder ONLY when
//!    **exactly one** whole-body ready stage applies and covers every picked edge. Multi-stage
//!    requests, partial-coverage requests, explicit `Square`/`RunOn`/`end_at` requests, legacy
//!    `AsBefore` `NoEquivalent`/`Unknown` ends, and rules whose dedicated builders have not yet
//!    moved onto `main` route cleanly to [`crate::blend_with`] whole — decided up front from
//!    [`PartFacts`] with zero `compose_with_remaining_asks`, zero unchecked `blend_with_gear1_clear`
//!    bypass, zero lost corner records, and zero silent retry-on-refusal loops.

use core::fmt;

use scx_algo::spatial::SpatialSiteOracle;
use scx_base::error::ErrorKind;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;

use crate::normal_form::{Normalized, normalize_on_budget};
use crate::reader::{PartFacts, ReaderError, read_facts_on_budget};
use crate::rules::{
    BendSense, CornerPolicy, CornerRule, EndRule, FitRule, FootDecision, ObstacleRule,
    RuleSetPolicy, StripFootRule, StripPairRule, decide_corner, decide_end, decide_fit,
    decide_foot, decide_strip_pair, resolve_end_style,
};
use crate::tier3::PlanVerdict;
use crate::{BlendAsk, BlendOptions, Blended, CreaseError, InsertError, blend_with};

/// Per-edge rule summary recorded in [`ExecutionPlan`].
///
/// When returned by [`plan_blend_rules`], `edge` and `caller_edges` are translated back to the
/// caller's input body (listing every original caller edge whenever normalization joined pieces).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgeRuleSummary {
    /// Primary selected edge ID (caller body when returned by [`plan_blend_rules`]).
    pub edge: EdgeId,
    /// All caller-body edge IDs represented by this edge (multiple IDs when joined during
    /// normalization).
    pub caller_edges: Vec<EdgeId>,
    /// Independent per-foot rule decisions for side 0 and side 1 (`S1`–`S8`).
    pub feet: [FootDecision; 2],
    /// Symmetric pairing rule combining both feet (`side 0` and `side 1`; invariant to face-ID swap).
    pub pair_rule: StripPairRule,
    /// Independent per-end rule decisions for start and end (`E1`–`E3`).
    pub ends: [EndRule; 2],
}

/// Named pre-build policy or geometric rule refusal carrying exact kind and offending entity IDs
/// (review #11: never collapsed into generic `Crease { chain: 0, NoRound }`).
///
/// Every variant carries `edges: Vec<EdgeId>` so when normalization joined two or more caller
/// edges into one normalized edge, every originating caller edge is named.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RuleRefusal {
    /// Opposite-bend overlapping bands refused under [`crate::rules::MixedOverlapPolicy::RefuseNamed`].
    MixedBandOverlap {
        /// Overlapping edges.
        edges: Vec<EdgeId>,
        /// Shared face.
        face: Option<FaceId>,
    },
    /// Mixed-bend corner refused under [`crate::rules::MixedOverlapPolicy::RefuseNamed`].
    MixedCorner {
        /// Corner vertex.
        vertex: VertexId,
        /// Edges meeting at the vertex.
        edges: Vec<EdgeId>,
    },
    /// Unbuildable tight-curvature fold (`StripFootRule::S7Refuse`, `#10`).
    TightCurvatureUnbuildable {
        /// Edge(s) whose support bends tighter than the ball with no valid bridge.
        edges: Vec<EdgeId>,
    },
    /// Two ends cross on the strip before reaching the end face (`EndRule::RefuseEndsCross`).
    EndsCrossOnStrip {
        /// Edge(s) whose ends cross.
        edges: Vec<EdgeId>,
    },
}

impl RuleRefusal {
    /// Stable classification kind for structured error reporting.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::MixedBandOverlap { .. }
            | Self::MixedCorner { .. }
            | Self::TightCurvatureUnbuildable { .. }
            | Self::EndsCrossOnStrip { .. } => ErrorKind::Refused,
        }
    }

    /// Stable machine-readable name of this pre-build refusal.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::MixedBandOverlap { .. } => "blend_rule_mixed_band_overlap",
            Self::MixedCorner { .. } => "blend_rule_mixed_corner",
            Self::TightCurvatureUnbuildable { .. } => "blend_rule_tight_curvature_unbuildable",
            Self::EndsCrossOnStrip { .. } => "blend_rule_ends_cross_on_strip",
        }
    }
}

impl scx_brep::Located for RuleRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::MixedBandOverlap { edges, face } => {
                let mut out = Vec::new();
                for e in edges {
                    out.extend(e.loci());
                }
                if let Some(f) = face {
                    out.extend(f.loci());
                }
                out
            }
            Self::MixedCorner { vertex, edges } => {
                let mut out = vertex.loci();
                for e in edges {
                    out.extend(e.loci());
                }
                out
            }
            Self::TightCurvatureUnbuildable { edges } | Self::EndsCrossOnStrip { edges } => {
                let mut out = Vec::new();
                for e in edges {
                    out.extend(e.loci());
                }
                out
            }
        }
    }
}

impl fmt::Display for RuleRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MixedBandOverlap { .. } => {
                f.write_str("opposite-convexity blend bands overlap under RefuseNamed policy")
            }
            Self::MixedCorner { .. } => {
                f.write_str("mixed-convexity blend corner refused under RefuseNamed policy")
            }
            Self::TightCurvatureUnbuildable { .. } => f.write_str(
                "support surface curves tighter than the blend ball with no valid bridge",
            ),
            Self::EndsCrossOnStrip { .. } => {
                f.write_str("two ends cross on the blend strip before reaching the end face")
            }
        }
    }
}

impl std::error::Error for RuleRefusal {}

/// Which whole-body `S8KeepFeature` builder owns the request.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeepFeatureDispatch {
    /// Interior boss/void removal & restoration already on `main` (`keep_features::blend_kept`).
    LegacyKeepFeatures,
}

/// How `F2MixedOverlap` builds opposite-bend overlapping bands (§10 Q#1 hook).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MixedOverlapDispatch {
    /// Simultaneous tangent S-curve join (isolated low-step riser).
    SimultaneousSJoin,
    /// Two-stage sequential build: outside (convex) edges first, then inside (concave).
    OutsideFirstTwoPass,
}

/// Ordered isolated execution stage identified by [`plan_execution`].
///
/// Canonical precedence order (`0..=11`):
/// 0. [`Self::F3WholePartLimit`]
/// 1. [`Self::F3UsedUpTop`]
/// 2. [`Self::S8KeepFeature`]
/// 3. [`Self::F2CollidingRibs`]
/// 4. [`Self::F2MixedOverlap`]
/// 5. [`Self::S2RollSmooth`]
/// 6. [`Self::S3S4S5CliffHoldLine`]
/// 7. [`Self::S8ForeignWall`]
/// 8. [`Self::S7TightCurvature`]
/// 9. [`Self::E3CarryOn`]
/// 10. [`Self::S1CoreDraft`]
/// 11. [`Self::UndecidedNoPath`]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PlanStage {
    /// Order 0: Whole-part ball/capsule fill or polygon taken-whole limit (`F3`, on `main`).
    F3WholePartLimit {
        /// Whether `ball_filled` builds the whole-part sphere/capsule.
        ball_filled: bool,
        /// Whether `taken_whole` refuses the request.
        refused: bool,
    },
    /// Order 1: Single edge consumes an entire flat top (`used_up::build`, on `main`).
    F3UsedUpTop,
    /// Order 2: Keep boss/void feature (`S8`, `keep_features::blend_kept` on `main`).
    S8KeepFeature(KeepFeatureDispatch),
    /// Order 3: Same-bend colliding selected blends across parallel ribs (`F2`; dedicated builder
    /// moves over in a follow-up PR — delegates to `blend_with` whole under Option (a)).
    F2CollidingRibs,
    /// Order 4: Opposite-bend overlapping bands (`F2` mixed, §10 Q#1; dedicated builder moves over
    /// in a follow-up PR — delegates to `blend_with` whole under Option (a)).
    F2MixedOverlap(MixedOverlapDispatch),
    /// Order 5: Smooth ($G^1$) multi-sliver absorption (`S2`; dedicated builder moves over in a
    /// follow-up PR — delegates to `blend_with` whole under Option (a)).
    S2RollSmooth,
    /// Order 6: Sharp cliff hold-line / roll-past / wall stop / multi-border composite
    /// (`S3`/`S4`/`S5`; moves over first in the follow-up S3/S4 PR — delegates to `blend_with`
    /// whole under Option (a)).
    S3S4S5CliffHoldLine {
        /// Whether every picked edge has a confirmed cliff hold-line event.
        covers_all_edges: bool,
    },
    /// Order 7: Non-local foreign wall/boss/void/subsurface-hollow obstruction (`S8`; dedicated
    /// builder moves over in a follow-up PR — delegates to `blend_with` whole under Option (a)).
    S8ForeignWall {
        /// Whether every picked edge has a confirmed foreign obstruction event.
        covers_all_edges: bool,
    },
    /// Order 8: Tight curvature / swallowtail pruning (`S7`; dedicated builder moves over in a
    /// follow-up PR — delegates to `blend_with` whole under Option (a)).
    S7TightCurvature,
    /// Order 9: Carry-on past strip end (`E3`, `carry_on::carry_on` on `main`).
    E3CarryOn,
    /// Order 10: Core [`crate::blend_with`] engine (`S1Plain` / `S1OpenSheet` / `F3FullRoundExact`
    /// / `E1`–`E2` / `C1`–`C2` / `S3HoldOnEdgeExistingRoute`).
    S1CoreDraft,
    /// Order 11: Spatial refinement left one or more feet/obstacles undecided (PR #4510 Pass-2
    /// Body 4: never silently labeled `S1CoreDraft` / `S1Plain`).
    UndecidedNoPath,
}

impl PlanStage {
    /// Canonical integer precedence rank (`0..=11`), useful for verifying monotonicity.
    #[must_use]
    pub const fn order(&self) -> u8 {
        match self {
            Self::F3WholePartLimit { .. } => 0,
            Self::F3UsedUpTop => 1,
            Self::S8KeepFeature(_) => 2,
            Self::F2CollidingRibs => 3,
            Self::F2MixedOverlap(_) => 4,
            Self::S2RollSmooth => 5,
            Self::S3S4S5CliffHoldLine { .. } => 6,
            Self::S8ForeignWall { .. } => 7,
            Self::S7TightCurvature => 8,
            Self::E3CarryOn => 9,
            Self::S1CoreDraft => 10,
            Self::UndecidedNoPath => 11,
        }
    }

    /// Whether this stage has a whole-body builder currently live on `main` that covers every
    /// picked edge under Option (a) (review #1–#3, #5–#6).
    #[must_use]
    pub const fn has_live_whole_body_builder(&self) -> bool {
        matches!(
            self,
            Self::F3WholePartLimit { .. }
                | Self::F3UsedUpTop
                | Self::S8KeepFeature(KeepFeatureDispatch::LegacyKeepFeatures)
                | Self::E3CarryOn
        )
    }
}

/// Option-(a) up-front execution dispatch chosen purely from [`PartFacts`] and [`ExecutionPlan`]
/// before any builder touches the body (review #1–#3, #5–#7, Pass-2 Body 4).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PlanDispatch {
    /// Refused before building with [`ExecutionPlan::refusal`].
    Refused,
    /// Exactly one whole-body live specialized stage applies and covers every picked edge.
    SingleStage(PlanStage),
    /// Multi-stage request, partial coverage, explicit `Square`/`RunOn`/`end_at`, legacy
    /// `AsBefore` `NoEquivalent`/`Unknown` end, or stage whose dedicated builder is not yet on
    /// `main`: run [`crate::blend_with`] whole without partitioning or skipping any check.
    CoreBlendWithWhole,
    /// Spatial refinement left one or more feet/obstacles undecided: no rule path is claimed
    /// (PR #4510 Pass-2 Body 4; executes via [`crate::blend_with`] whole without claiming `S1Plain`).
    UndecidedNoPath,
}

/// Complete deterministic execution plan computed purely from [`PartFacts`] and [`BlendOptions`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExecutionPlan {
    /// Effective closed rule policy used to compute this plan.
    pub policy: RuleSetPolicy,
    /// Per-edge independent foot and end rule decisions.
    pub edge_decisions: Vec<EdgeRuleSummary>,
    /// Network / whole-part fit rule decisions.
    pub fit_rules: Vec<FitRule>,
    /// Corner rule decisions.
    pub corner_rules: Vec<CornerRule>,
    /// Pre-build refusal, if any (carrying exact kind and entity IDs).
    pub refusal: Option<RuleRefusal>,
    /// All applicable stages in strict canonical precedence order (`0..=11`).
    pub stages: Vec<PlanStage>,
    /// Option-(a) up-front dispatch decision executed by [`execute_plan`].
    pub dispatch: PlanDispatch,
}

impl ExecutionPlan {
    /// The highest-priority stage identified in [`Self::stages`].
    #[must_use]
    pub fn primary_stage(&self) -> Option<&PlanStage> {
        self.stages.first()
    }
}

/// Pure, zero-body state machine: compute the ordered [`ExecutionPlan`] from [`PartFacts`]
/// and [`BlendOptions`] using the locked **Q#1 = A** default.
#[must_use]
pub fn plan_execution(facts: &PartFacts, opts: &BlendOptions) -> ExecutionPlan {
    let policy = RuleSetPolicy::from_options(opts);
    plan_execution_with_policy(facts, opts, policy)
}

/// Pure, zero-body state machine with an explicit [`RuleSetPolicy`] (enabling 1-line testing
/// of the §10 Q#1 [`crate::rules::MixedOverlapPolicy`] hook without constructing any B-Rep).
#[must_use]
pub fn plan_execution_with_policy(
    facts: &PartFacts,
    opts: &BlendOptions,
    policy: RuleSetPolicy,
) -> ExecutionPlan {
    // 1. Evaluate every per-edge foot & end rule exhaustively via `crate::rules` (even when
    //    `Square` / `RunOn` / `end_at` is set; review #7).
    let mut edge_decisions = Vec::with_capacity(facts.edges.len());
    let mut refusal: Option<RuleRefusal> = None;
    let mut has_legacy_end_route = false;

    for ef in &facts.edges {
        let bend = BendSense::from_is_convex(ef.is_convex);
        let d0 = decide_foot(
            bend,
            ef.feet[0],
            ef.obstacles[0],
            policy.overflow,
            policy.wall_foot,
        );
        let d1 = decide_foot(
            bend,
            ef.feet[1],
            ef.obstacles[1],
            policy.overflow,
            policy.wall_foot,
        );
        let pair_rule = decide_strip_pair(bend, d0.foot, d1.foot);
        if pair_rule == StripPairRule::RefuseUnbuildable && refusal.is_none() {
            refusal = Some(RuleRefusal::TightCurvatureUnbuildable {
                edges: vec![ef.edge],
            });
        }

        // Up-front compatibility translator (Option A, polish #1): translate
        // `(EndStyle, LegacyEndRule)` per single end BEFORE calling `decide_end`.
        let (es0, es1) = if let Some([v0, v1]) = ef.end_vertices {
            let style_for = |v: VertexId| {
                opts.end_at
                    .iter()
                    .find(|ea| ea.edge == ef.edge && ea.vertex == v)
                    .map_or(policy.default_end_style, |ea| ea.style)
            };
            (
                resolve_end_style(style_for(v0), ef.legacy_end_rules[0]),
                resolve_end_style(style_for(v1), ef.legacy_end_rules[1]),
            )
        } else {
            (
                resolve_end_style(policy.default_end_style, ef.legacy_end_rules[0]),
                resolve_end_style(policy.default_end_style, ef.legacy_end_rules[1]),
            )
        };
        let e0 = decide_end(ef.ends[0], es0);
        let e1 = decide_end(ef.ends[1], es1);
        if matches!(
            e0,
            EndRule::LegacyRouteNoEquivalent | EndRule::LegacyRouteUnknown
        ) || matches!(
            e1,
            EndRule::LegacyRouteNoEquivalent | EndRule::LegacyRouteUnknown
        ) {
            has_legacy_end_route = true;
        }
        if (e0 == EndRule::RefuseEndsCross || e1 == EndRule::RefuseEndsCross) && refusal.is_none() {
            refusal = Some(RuleRefusal::EndsCrossOnStrip {
                edges: vec![ef.edge],
            });
        }
        edge_decisions.push(EdgeRuleSummary {
            edge: ef.edge,
            caller_edges: ef.caller_edges.clone(),
            feet: [d0, d1],
            pair_rule,
            ends: [e0, e1],
        });
    }

    // 2. Evaluate every network fit rule and check for policy refusals.
    let mut fit_rules = Vec::with_capacity(facts.fits.len());
    for nf in &facts.fits {
        let fr = decide_fit(nf.fact, policy.mixed_overlap);
        if fr == FitRule::F2MixedRefuseNamed && refusal.is_none() {
            refusal = Some(RuleRefusal::MixedBandOverlap {
                edges: nf.edges.clone(),
                face: nf.face,
            });
        }
        fit_rules.push(fr);
    }

    // 3. Evaluate every corner rule from pure geometric facts (zero trial-build flags; review #10).
    let mut corner_rules = Vec::with_capacity(facts.corners.len());
    for cn in &facts.corners {
        let vertex_corner_policy = opts
            .corner_at
            .iter()
            .find(|ca| ca.vertex == cn.vertex)
            .map_or(policy.corner, |ca| CornerPolicy::from_choice(ca.corner));
        let cr = decide_corner(cn.fact, vertex_corner_policy, policy.mixed_overlap);
        if matches!(
            cr,
            CornerRule::C1MixedRefuseNamed | CornerRule::C2MixedRefuseNamed
        ) && refusal.is_none()
        {
            refusal = Some(RuleRefusal::MixedCorner {
                vertex: cn.vertex,
                edges: cn.edges.clone(),
            });
        }
        corner_rules.push(cr);
    }

    // 4. Assemble all applicable stages strictly in canonical precedence order (`0..=11`).
    let mut stages: Vec<PlanStage> = Vec::new();
    if refusal.is_some() {
        return ExecutionPlan {
            policy,
            edge_decisions,
            fit_rules,
            corner_rules,
            refusal,
            stages,
            dispatch: PlanDispatch::Refused,
        };
    }

    // Order 0: `F3WholePartLimit` (`ball_filled` / `taken_whole`).
    if fit_rules.contains(&FitRule::F3WholePartLimit)
        && (facts.has_whole_part_ball_filled
            || facts.has_taken_whole_refusal
            || facts.has_taken_whole_at_limit)
    {
        stages.push(PlanStage::F3WholePartLimit {
            ball_filled: facts.has_whole_part_ball_filled,
            refused: facts.has_taken_whole_refusal,
        });
    }

    // Order 1: `F3UsedUpTop` (`used_up::build`).
    if fit_rules.contains(&FitRule::F3UsedUpTop) && facts.has_used_up_top {
        stages.push(PlanStage::F3UsedUpTop);
    }

    // Order 2: `S8KeepFeature` (`keep_features::blend_kept` on `main`).
    let has_s8_keep_decision = edge_decisions.iter().any(|ed| {
        ed.feet.iter().any(|fd| {
            matches!(
                fd.obstacle,
                ObstacleRule::S8KeepFeature
                    | ObstacleRule::S8KeepHoleWhole
                    | ObstacleRule::S8CompositeObstacles
            )
        })
    });
    if has_s8_keep_decision && facts.has_legacy_keep_features {
        stages.push(PlanStage::S8KeepFeature(
            KeepFeatureDispatch::LegacyKeepFeatures,
        ));
    }

    // Order 3: `F2CollidingRibs` (parallel ribs, `#11`).
    if fit_rules.contains(&FitRule::F2ParallelRibRidge)
        && !facts.refined.colliding_ribs.is_empty()
        && facts.colliding_ribs_uniform_convexity
    {
        stages.push(PlanStage::F2CollidingRibs);
    }

    // Order 4: `F2MixedOverlap` (isolated low-step `F2MixedTopFirst` `#12`, plus general mixed).
    if fit_rules.contains(&FitRule::F2MixedTopFirst) {
        if facts.refined.low_step_pairs.is_empty() {
            stages.push(PlanStage::F2MixedOverlap(
                MixedOverlapDispatch::OutsideFirstTwoPass,
            ));
        } else {
            stages.push(PlanStage::F2MixedOverlap(
                MixedOverlapDispatch::SimultaneousSJoin,
            ));
        }
    } else if fit_rules.contains(&FitRule::F2MixedSimultaneousSJoin)
        && !facts.refined.low_step_pairs.is_empty()
    {
        stages.push(PlanStage::F2MixedOverlap(
            MixedOverlapDispatch::SimultaneousSJoin,
        ));
    } else if fit_rules.contains(&FitRule::F2MixedOutsideFirst) {
        if facts.refined.low_step_pairs.is_empty() {
            stages.push(PlanStage::F2MixedOverlap(
                MixedOverlapDispatch::OutsideFirstTwoPass,
            ));
        } else {
            stages.push(PlanStage::F2MixedOverlap(
                MixedOverlapDispatch::SimultaneousSJoin,
            ));
        }
    }

    // Order 5: `S2RollSmooth`.
    let has_s2_smooth = edge_decisions.iter().any(|ed| {
        ed.feet.iter().any(|fd| {
            matches!(
                fd.foot,
                StripFootRule::S2RollSmooth
                    | StripFootRule::S2RollSmoothThenHoldOnEdge
                    | StripFootRule::S2RollSmoothThenRollPast
                    | StripFootRule::S2RollSmoothThenEndOnWall
                    | StripFootRule::S2RollSmoothThenCutUnderWall
            )
        })
    });
    if has_s2_smooth && !facts.refined.smooth_slivers.is_empty() {
        stages.push(PlanStage::S2RollSmooth);
    }

    // Order 6: `S3`/`S4`/`S5` sharp cliff hold-lines / roll-past / wall stops / composite.
    let has_s3_s4_s5 = edge_decisions.iter().any(|ed| {
        ed.feet.iter().any(|fd| {
            matches!(
                fd.foot,
                StripFootRule::S3HoldOnEdge
                    | StripFootRule::S3HoldAtWallFoot
                    | StripFootRule::S4RollPast
                    | StripFootRule::S4RollPastWarned
                    | StripFootRule::S5EndOnWall
                    | StripFootRule::S5CutUnderWall
                    | StripFootRule::MultiBorderComposite
                    | StripFootRule::S2RollSmoothThenHoldOnEdge
                    | StripFootRule::S2RollSmoothThenRollPast
                    | StripFootRule::S2RollSmoothThenEndOnWall
                    | StripFootRule::S2RollSmoothThenCutUnderWall
            )
        })
    });
    if has_s3_s4_s5 && !facts.refined.cliff_hold_lines.is_empty() {
        stages.push(PlanStage::S3S4S5CliffHoldLine {
            covers_all_edges: facts.all_edges_have_cliffs,
        });
    }

    // Order 7: `S8ForeignWall` (walls/bosses respect `WallFoot`; holes & hollows independent, `#9` & Body 3).
    let has_s8_foreign = edge_decisions.iter().any(|ed| {
        ed.feet.iter().any(|fd| {
            matches!(
                fd.obstacle,
                ObstacleRule::S8KeepFeature
                    | ObstacleRule::S8ForeignWall
                    | ObstacleRule::S8CutUnderForeignWall
                    | ObstacleRule::S8KeepHoleWhole
                    | ObstacleRule::S8TrimHoleMouth
                    | ObstacleRule::S8BreakIntoHollow
                    | ObstacleRule::S8CompositeObstacles
            )
        })
    });
    if has_s8_foreign && !facts.refined.foreign_obstructions.is_empty() {
        stages.push(PlanStage::S8ForeignWall {
            covers_all_edges: facts.all_edges_have_foreign,
        });
    }

    // Order 8: `S7TightCurvature` (bridgeable swallowtail folds, `#10`).
    let has_s7 = edge_decisions
        .iter()
        .any(|ed| ed.feet.iter().any(|fd| fd.foot == StripFootRule::S7Bridge));
    if has_s7 && !facts.refined.swallowtails.is_empty() {
        stages.push(PlanStage::S7TightCurvature);
    }

    // Order 9: `E3CarryOn` (strip runs on past end when read-only `carry_on` applies).
    let has_e3 = edge_decisions.iter().any(|ed| {
        ed.ends.iter().any(|&er| {
            matches!(
                er,
                EndRule::E3CarryOnToWall
                    | EndRule::E3CarryOnToWideningWall
                    | EndRule::E3CarryOnToRisingTop
                    | EndRule::E3CarryOnOverEarlierRound
                    | EndRule::E3CarryBothUntilMeet
                    | EndRule::SwallowedBeforeTurn
            )
        })
    });
    if has_e3 && facts.has_carry_on_candidate {
        stages.push(PlanStage::E3CarryOn);
    }

    // Body 4: check whether ANY edge has an undecided foot/obstacle or refined verdict is
    // `Undecided` — NEVER fall back to claiming `S1CoreDraft` / `S1Plain` when undecided!
    let has_undecided = edge_decisions.iter().any(|ed| {
        ed.pair_rule == StripPairRule::NoPathUndecided
            || ed
                .feet
                .iter()
                .any(|fd| fd.obstacle == ObstacleRule::NoPathUndecided)
    }) || facts
        .edges
        .iter()
        .any(|ef| !ef.undecided_reasons.is_empty())
        || (!facts.gear1_clear && facts.refined.verdict == PlanVerdict::Undecided);

    if has_undecided {
        // Order 11: `UndecidedNoPath` (replaces `S1CoreDraft` so undecided never claims `S1Plain`).
        stages.push(PlanStage::UndecidedNoPath);
    } else {
        // Order 10: `S1CoreDraft` (`blend_with`).
        stages.push(PlanStage::S1CoreDraft);
    }

    // 5. Option (a) dispatch decision (review #1–#3, #5–#7, Pass-2 Body 4).
    let specialized: Vec<&PlanStage> = stages
        .iter()
        .filter(|s| !matches!(s, PlanStage::S1CoreDraft | PlanStage::UndecidedNoPath))
        .collect();
    let dispatch = if has_undecided {
        PlanDispatch::UndecidedNoPath
    } else if facts.has_explicit_end_stops || has_legacy_end_route {
        PlanDispatch::CoreBlendWithWhole
    } else if let [only] = specialized.as_slice()
        && only.has_live_whole_body_builder()
    {
        PlanDispatch::SingleStage((*only).clone())
    } else {
        PlanDispatch::CoreBlendWithWhole
    };

    ExecutionPlan {
        policy,
        edge_decisions,
        fit_rules,
        corner_rules,
        refusal,
        stages,
        dispatch,
    }
}

/// Public read-only inspection API: normalize `body` into `one surface = one face` form and read
/// [`PartFacts`] without modifying the caller's body or invoking any builder.
///
/// Every `EdgeId`, `FaceId`, and `VertexId` in the returned [`PartFacts`] (including `refined`
/// events) is translated back to the caller's input body; when normalization joined two or more
/// caller edges into one normalized edge, `EdgeFacts::caller_edges` lists all of them.
///
/// # Errors
///
/// Returns [`ReaderError::Unread`] if a required fact cannot be determined, or
/// [`ReaderError::Insert`] on invalid document, budget exhaustion, or cancellation.
pub fn read_blend_facts(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<PartFacts, ReaderError> {
    let mut budget = cx.budget();
    let since = cx.scratch.charged();
    let mut res = (|| -> Result<PartFacts, ReaderError> {
        let norm = normalize_on_budget(body, asks, opts, &mut budget, cx)?;
        let mut facts = read_facts_on_budget(&norm, oracle, &mut budget, cx)?;
        norm.remap_facts_back(&mut facts);
        Ok(facts)
    })();
    cx.scratch.note_charged(budget.uncounted());
    if let Ok(facts) = &mut res {
        facts.work = cx.scratch.charged().saturating_sub(since);
    }
    res
}

/// Public read-only planning API: normalize `body`, read [`PartFacts`], and run the pure
/// [`plan_execution`] state machine without building anything.
///
/// Every `EdgeId`, `FaceId`, and `VertexId` in BOTH the returned [`PartFacts`] and
/// [`ExecutionPlan`] (including `edge_decisions`, `fits`, `corners`, `refined`, and `refusal`) is
/// translated back to the caller's input body. Whenever normalization joined two or more caller
/// edges into one normalized edge, `caller_edges` and any `RuleRefusal` list every originating
/// caller edge.
///
/// # Errors
///
/// As [`read_blend_facts`].
pub fn plan_blend_rules(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<(PartFacts, ExecutionPlan), ReaderError> {
    let mut budget = cx.budget();
    let since = cx.scratch.charged();
    let mut res = (|| -> Result<(PartFacts, ExecutionPlan), ReaderError> {
        let norm = normalize_on_budget(body, asks, opts, &mut budget, cx)?;
        let mut facts = read_facts_on_budget(&norm, oracle, &mut budget, cx)?;
        let mut plan = plan_execution(&facts, norm.opts());
        norm.remap_facts_back(&mut facts);
        norm.remap_plan_back(&mut plan);
        Ok((facts, plan))
    })();
    cx.scratch.note_charged(budget.uncounted());
    if let Ok((facts, _)) = &mut res {
        facts.work = cx.scratch.charged().saturating_sub(since);
    }
    res
}

/// Execute `plan` on the [`Normalized`] body under one shared `budget` and unwind normalization
/// back to caller IDs via [`Normalized::finish`].
///
/// In PR #4510, every non-refused request executes through [`blend_with`] whole via
/// [`crate::balance::nested_blend`] so all core guards (`stood`, `too_small`, `ball_ends`,
/// `whole_rim`, `corners_take`, `outline::still`, and `carry_on` fallthrough) remain intact while
/// each stage family migrates together with its builder and checks in dedicated follow-up PRs. Any
/// pre-build [`PlanDispatch::Refused`] remaps all entity IDs (preserving every joined caller edge)
/// back to the caller's input body before returning [`InsertError::RuleRefusal`].
///
/// # Errors
///
/// Returns [`InsertError::RuleRefusal`] on pre-build policy/geometric refusal (with caller-body
/// entity IDs), or [`blend_with`]'s / [`Normalized::finish`]'s [`InsertError`].
pub(crate) fn execute_plan(
    norm: Normalized<'_>,
    plan: &ExecutionPlan,
    orig_opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    match &plan.dispatch {
        PlanDispatch::Refused => {
            if let Some(refusal) = &plan.refusal {
                let caller_refusal = norm.remap_refusal_back(refusal.clone());
                return Err(InsertError::RuleRefusal(Box::new(caller_refusal)));
            }
            Err(InsertError::Crease {
                chain: 0,
                cause: CreaseError::NoRound,
            })
        }
        PlanDispatch::CoreBlendWithWhole
        | PlanDispatch::SingleStage(_)
        | PlanDispatch::UndecidedNoPath => {
            let made = crate::balance::nested_blend(budget, cx, |cx| {
                blend_with(norm.body(), norm.asks(), norm.opts(), cx)
            })?;
            norm.finish(made, orig_opts, budget, cx)
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// Zero-Body State Machine Order & Option-(a) Tests + Body Integration Tests (PR #4510 Review)
// ─────────────────────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_algo::spatial::CpuSpatialOracle;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, Located};
    use scx_make::{Span, block, cylinder, extrude};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;

    use crate::reader::{CornerNodeFact, EdgeFacts, NetworkFitFact};
    use crate::rules::{
        CornerFact, EndFact, FitFact, FootFact, LegacyEndRule, MixedOverlapPolicy, ObstacleFact,
    };
    use crate::tier3::{
        CliffHoldLineEvent, CollidingRibEvent, ForeignObstructionEvent, FullRoundTouchEvent,
        LowStepPairEvent, RefinedPlan, SmoothSliverEvent, SwallowtailEvent,
    };
    use crate::{CornerAt, CornerChoice, EdgeOverflow, EndAt, EndStyle, Size, WallFoot};

    use super::*;

    fn mk_edge(raw: u32, feet: [FootFact; 2], obstacles: [ObstacleFact; 2]) -> EdgeFacts {
        EdgeFacts {
            edge: EdgeId::from_raw(raw),
            caller_edges: vec![EdgeId::from_raw(raw)],
            ask_index: 0,
            faces: [FaceId::from_raw(raw * 2 + 1), FaceId::from_raw(raw * 2 + 2)],
            is_free_sheet_edge: false,
            is_convex: true,
            feet,
            foot_stretches: [Vec::new(), Vec::new()],
            obstacles,
            obstacle_stretches: [Vec::new(), Vec::new()],
            undecided_reasons: Vec::new(),
            ends: [EndFact::EndTurnGt10Deg, EndFact::EndTurnGt10Deg],
            legacy_end_rules: [LegacyEndRule::IsSquare, LegacyEndRule::IsSquare],
            end_vertices: Some([
                VertexId::from_raw(raw * 2 + 1),
                VertexId::from_raw(raw * 2 + 2),
            ]),
            crosses_support_seam: [false, false],
            rising_top_at_end: [false, false],
        }
    }

    fn run_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let mut cx = PlainCx::new();
        f(&mut cx.cx(&doc))
    }

    #[test]
    fn zero_body_stage_ordering_is_strictly_monotonic_and_multi_stage_uses_option_a() {
        let e1 = EdgeId::from_raw(1);
        let e2 = EdgeId::from_raw(2);
        let f1 = FaceId::from_raw(10);
        let f2 = FaceId::from_raw(11);
        let mut facts = PartFacts {
            edges: vec![
                mk_edge(
                    1,
                    [
                        FootFact::PastSmoothBorder,
                        FootFact::PastSharpOutHoldableConstantR,
                    ],
                    [ObstacleFact::Boss, ObstacleFact::Wall],
                ),
                mk_edge(
                    2,
                    [FootFact::TightCurvatureBridgeable, FootFact::OnOwnFace],
                    [ObstacleFact::Clear, ObstacleFact::Clear],
                ),
            ],
            fits: vec![
                NetworkFitFact {
                    fact: FitFact::WholePartConsumed,
                    edges: vec![e1, e2],
                    face: None,
                },
                NetworkFitFact {
                    fact: FitFact::FaceConsumedBySingleEdge,
                    edges: vec![e1],
                    face: Some(f1),
                },
                NetworkFitFact {
                    fact: FitFact::ParallelRibOverlap,
                    edges: vec![e1, e2],
                    face: Some(f1),
                },
                NetworkFitFact {
                    fact: FitFact::LowStepMixedOverlapIsolated,
                    edges: vec![e1, e2],
                    face: Some(f2),
                },
            ],
            has_whole_part_ball_filled: true,
            has_used_up_top: true,
            has_legacy_keep_features: true,
            colliding_ribs_uniform_convexity: true,
            all_edges_have_cliffs: true,
            all_edges_have_foreign: true,
            has_carry_on_candidate: true,
            ..PartFacts::default()
        };
        facts.edges[0].ends = [EndFact::EndTurnLe10Deg, EndFact::EndTurnGt10Deg];
        facts.edges[0].legacy_end_rules = [LegacyEndRule::IsRunOn, LegacyEndRule::IsSquare];
        facts.refined.colliding_ribs.push(CollidingRibEvent {
            edge_a: e1,
            edge_b: e2,
            consumed_face: f1,
            is_convex: true,
            face_width: 2.0,
            combined_reach: 4.0,
            seed_points: Vec::new(),
        });
        facts.refined.low_step_pairs.push(LowStepPairEvent {
            top_edge: e1,
            top_ask: 0,
            foot_edge: e2,
            foot_ask: 0,
            riser_face: f2,
            riser_height: 2.0,
        });
        facts.refined.smooth_slivers.push(SmoothSliverEvent {
            blend_edge: e1,
            consumed_slivers: vec![f1],
            target_face: f2,
        });
        facts.refined.cliff_hold_lines.push(CliffHoldLineEvent {
            blend_edge: e1,
            ask_index: 0,
            kept_face: f1,
            cliff_face: f2,
            cliff_edge: EdgeId::from_raw(99),
            cliff_edge_is_convex: true,
            is_convex: true,
            requested_r: 3.0,
            min_effective_r: 2.5,
            cliff_face_collapsed: true,
            stations: Vec::new(),
        });
        facts
            .refined
            .foreign_obstructions
            .push(ForeignObstructionEvent {
                blend_edge: e1,
                obstacle_face: FaceId::from_raw(50),
                clearance: 0.5,
            });
        facts.refined.swallowtails.push(SwallowtailEvent {
            blend_edge: e2,
            face: f2,
            min_curvature_radius: 1.5,
            requested_r: 3.0,
        });

        let plan = plan_execution(&facts, &BlendOptions::default());
        assert!(plan.refusal.is_none());
        let orders: Vec<u8> = plan.stages.iter().map(PlanStage::order).collect();
        assert_eq!(orders, vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
        // Option (a) (review #1–#3): multiple applicable stages route cleanly to `blend_with` whole!
        assert_eq!(plan.dispatch, PlanDispatch::CoreBlendWithWhole);
    }

    #[test]
    fn zero_body_option_a_single_live_stage_vs_two_stage_vs_refusal_loci() {
        let e1 = EdgeId::from_raw(1);
        let e2 = EdgeId::from_raw(2);
        let f1 = FaceId::from_raw(10);

        // 1. Single live whole-body stage (`F3UsedUpTop`) -> `PlanDispatch::SingleStage`.
        let used_up_only = PartFacts {
            edges: vec![mk_edge(
                1,
                [FootFact::OnOwnFace, FootFact::OnOwnFace],
                [ObstacleFact::Clear, ObstacleFact::Clear],
            )],
            fits: vec![NetworkFitFact {
                fact: FitFact::FaceConsumedBySingleEdge,
                edges: vec![e1],
                face: Some(f1),
            }],
            has_used_up_top: true,
            ..PartFacts::default()
        };
        let p_single = plan_execution(&used_up_only, &BlendOptions::default());
        assert_eq!(
            p_single.dispatch,
            PlanDispatch::SingleStage(PlanStage::F3UsedUpTop)
        );

        // 2. Two live stages (`F3UsedUpTop` + `S8KeepFeature`) -> Option (a) `CoreBlendWithWhole`.
        let mut two_stages = PartFacts {
            edges: vec![mk_edge(
                1,
                [FootFact::OnOwnFace, FootFact::OnOwnFace],
                [ObstacleFact::Boss, ObstacleFact::Clear],
            )],
            fits: vec![NetworkFitFact {
                fact: FitFact::FaceConsumedBySingleEdge,
                edges: vec![e1],
                face: Some(f1),
            }],
            has_used_up_top: true,
            has_legacy_keep_features: true,
            ..PartFacts::default()
        };
        let p_two = plan_execution(&two_stages, &BlendOptions::default());
        assert_eq!(p_two.dispatch, PlanDispatch::CoreBlendWithWhole);

        // 3. Single live stage + explicit `EndStyle::Square` -> `CoreBlendWithWhole` (review #7),
        //    while still populating every rule decision!
        two_stages.has_legacy_keep_features = false;
        two_stages.edges[0].obstacles = [ObstacleFact::Clear, ObstacleFact::Clear];
        two_stages.has_explicit_end_stops = true;
        let p_sq = plan_execution(
            &two_stages,
            &BlendOptions {
                ends: EndStyle::Square,
                ..BlendOptions::default()
            },
        );
        assert_eq!(p_sq.dispatch, PlanDispatch::CoreBlendWithWhole);
        assert_eq!(p_sq.fit_rules, vec![FitRule::F3UsedUpTop]);

        // 4. Named refusal preserves exact kind, stable name, and offending entity loci (review #11).
        let mixed = PartFacts {
            edges: vec![
                mk_edge(
                    1,
                    [FootFact::OnOwnFace, FootFact::OnOwnFace],
                    [ObstacleFact::Clear, ObstacleFact::Clear],
                ),
                mk_edge(
                    2,
                    [FootFact::OnOwnFace, FootFact::OnOwnFace],
                    [ObstacleFact::Clear, ObstacleFact::Clear],
                ),
            ],
            fits: vec![NetworkFitFact {
                fact: FitFact::GeneralMixedBandOverlap,
                edges: vec![e1, e2],
                face: Some(f1),
            }],
            ..PartFacts::default()
        };
        let opts = BlendOptions::default();
        let p_ref = plan_execution_with_policy(
            &mixed,
            &opts,
            RuleSetPolicy::from_options(&opts).with_mixed_overlap(MixedOverlapPolicy::RefuseNamed),
        );
        assert_eq!(p_ref.dispatch, PlanDispatch::Refused);
        let refusal = p_ref.refusal.unwrap();
        let ins = InsertError::RuleRefusal(Box::new(refusal));
        assert_eq!(ins.name(), "blend_rule_mixed_band_overlap");
        assert_eq!(ins.loci().len(), 3);
    }

    #[test]
    fn zero_body_two_rule_per_foot_wall_foot_cut_under_and_holes() {
        let facts = PartFacts {
            edges: vec![
                mk_edge(
                    1,
                    [
                        FootFact::PastSharpOutHoldableConstantR,
                        FootFact::PastWallInFarBoundaryHoldable,
                    ],
                    [ObstacleFact::VoidWholeInsideStrip, ObstacleFact::Wall],
                ),
                mk_edge(
                    2,
                    [
                        FootFact::PastSharpOutTypedAngleChamfer,
                        FootFact::PastWallInFarBoundarySharedCorner,
                    ],
                    [ObstacleFact::VoidPartialInStrip, ObstacleFact::Clear],
                ),
                mk_edge(
                    3,
                    [FootFact::PastSharpOutHoldableVaryingR, FootFact::OnOwnFace],
                    [ObstacleFact::Clear, ObstacleFact::Clear],
                ),
            ],
            fits: vec![NetworkFitFact {
                fact: FitFact::BandsApart,
                edges: vec![
                    EdgeId::from_raw(1),
                    EdgeId::from_raw(2),
                    EdgeId::from_raw(3),
                ],
                face: None,
            }],
            ..PartFacts::default()
        };

        let opts_keep_stop = BlendOptions {
            edge_overflow: EdgeOverflow::KeepEdges,
            wall_foot: WallFoot::Stop,
            ..BlendOptions::default()
        };
        let p_ks = plan_execution(&facts, &opts_keep_stop);
        assert_eq!(
            p_ks.edge_decisions[0].feet[0].foot,
            StripFootRule::S3HoldOnEdge
        );
        assert_eq!(
            p_ks.edge_decisions[2].feet[0].foot,
            StripFootRule::S3HoldOnEdgeExistingRoute
        );
        assert_eq!(
            p_ks.edge_decisions[0].feet[0].obstacle,
            ObstacleRule::S8KeepHoleWhole
        );
        assert_eq!(
            p_ks.edge_decisions[0].feet[1].foot,
            StripFootRule::S3HoldAtWallFoot
        );
        assert_eq!(
            p_ks.edge_decisions[1].feet[0].foot,
            StripFootRule::S4RollPastWarned
        );
        assert_eq!(
            p_ks.edge_decisions[1].feet[1].foot,
            StripFootRule::S4RollPastWarned
        );

        let opts_keep_cut = BlendOptions {
            edge_overflow: EdgeOverflow::KeepEdges,
            wall_foot: WallFoot::CutUnder,
            ..BlendOptions::default()
        };
        let p_kc = plan_execution(&facts, &opts_keep_cut);
        assert_eq!(
            p_kc.edge_decisions[0].feet[1].foot,
            StripFootRule::S5CutUnderWall
        );
        assert_eq!(
            p_kc.edge_decisions[1].feet[1].foot,
            StripFootRule::S5CutUnderWall
        );
        assert_eq!(
            p_kc.edge_decisions[0].feet[0].obstacle,
            ObstacleRule::S8KeepHoleWhole
        );
        assert_eq!(
            p_kc.edge_decisions[1].feet[0].obstacle,
            ObstacleRule::S8TrimHoleMouth
        );
    }

    #[test]
    fn zero_body_end_translator_legacy_routes_and_pure_geometric_corners() {
        let e1 = EdgeId::from_raw(1);
        let e2 = EdgeId::from_raw(2);
        let f_mid = FaceId::from_raw(7);
        let v_end = VertexId::from_raw(4);
        let c_tangent = VertexId::from_raw(10);
        let c_two_angle = VertexId::from_raw(11);
        let c_mixed = VertexId::from_raw(12);
        let c_exact = VertexId::from_raw(13);

        let mut facts = PartFacts {
            edges: vec![
                mk_edge(
                    1,
                    [FootFact::OnOwnFace, FootFact::OnOwnFace],
                    [ObstacleFact::Clear, ObstacleFact::Clear],
                ),
                mk_edge(
                    2,
                    [FootFact::OnOwnFace, FootFact::OnOwnFace],
                    [ObstacleFact::Clear, ObstacleFact::Clear],
                ),
            ],
            fits: vec![NetworkFitFact {
                fact: FitFact::FaceUsedUpExact,
                edges: vec![e1, e2],
                face: Some(f_mid),
            }],
            corners: vec![
                CornerNodeFact {
                    vertex: c_tangent,
                    edges: vec![e1, e2],
                    fact: CornerFact::TwoTangentEqual,
                },
                CornerNodeFact {
                    vertex: c_two_angle,
                    edges: vec![e1, e2],
                    fact: CornerFact::TwoAtAngleSameBend,
                },
                CornerNodeFact {
                    vertex: c_mixed,
                    edges: vec![e1, e2],
                    fact: CornerFact::TwoAtAngleMixed,
                },
                CornerNodeFact {
                    vertex: c_exact,
                    edges: vec![e1, e2],
                    fact: CornerFact::ThreeOrMoreExact,
                },
            ],
            ..PartFacts::default()
        };
        facts.edges[0].ends = [EndFact::StandingOverEnd, EndFact::RisingTopBesideEnd];
        facts.edges[0].legacy_end_rules = [LegacyEndRule::NoEquivalent, LegacyEndRule::Unknown];
        facts.refined.full_round_touches.push(FullRoundTouchEvent {
            edge_a: e1,
            edge_b: e2,
            consumed_face: f_mid,
            is_convex: true,
            face_width: 4.0,
            combined_reach: 4.0,
        });

        let opts = BlendOptions {
            ends: EndStyle::AsBefore,
            end_at: vec![EndAt {
                edge: e1,
                vertex: v_end,
                style: EndStyle::RunOn,
            }],
            corner: CornerChoice::Setback,
            corner_at: vec![CornerAt {
                vertex: c_exact,
                corner: CornerChoice::RollingBall,
            }],
            ..BlendOptions::default()
        };
        facts.has_explicit_end_stops = true;
        let plan = plan_execution(&facts, &opts);
        assert_eq!(
            plan.edge_decisions[0].ends[0],
            EndRule::LegacyRouteNoEquivalent
        );
        assert_eq!(
            plan.edge_decisions[0].ends[1],
            EndRule::E3CarryOnToRisingTop
        );
        assert_eq!(plan.fit_rules, vec![FitRule::F3FullRoundExact]);
        assert_eq!(
            plan.corner_rules,
            vec![
                CornerRule::TangentJoin,
                CornerRule::C1SetbackOrRefuse,
                CornerRule::RefuseMixedSetback,
                CornerRule::C2PathAExact,
            ]
        );
        assert_eq!(plan.dispatch, PlanDispatch::CoreBlendWithWhole);
    }

    #[test]
    fn body_four_plane_hipped_roof_is_general_and_three_plane_cube_corner_is_exact() {
        // 1. 3-plane orthogonal cube corner -> `CornerFact::ThreeOrMoreExact` (has unique common ball).
        let cube = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let corner_v = cube
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 20.0)).length() < 1.0e-3)
            .unwrap()
            .id();
        let cube_edges: Vec<EdgeId> = cube
            .vertex(corner_v)
            .unwrap()
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(cube_edges.len(), 3);
        let (facts_cube, _) = run_cx(|cx| {
            plan_blend_rules(
                &cube,
                &[BlendAsk {
                    edges: cube_edges,
                    size: Size::Radius(Length::from_mm(2.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts_cube
                .corners
                .iter()
                .any(|c| c.fact == CornerFact::ThreeOrMoreExact),
            "3-plane cube corner must classify as ThreeOrMoreExact"
        );

        // 2. Review #10 counterexample: 4 planes of two crossing roofs of slopes 1 and 1/2
        //    meeting at a single apex `(0, 0, 10)` via Boolean intersection of two triangular
        //    prisms (roof A: `z <= 10 - |x|`, roof B: `z <= 10 - 0.5 * |y|`).
        let hipped_roof = run_cx(|cx| {
            // Roof A extruded along Y (`[-25, 25]`): cross-section in XZ plane with slope 1 (`z = 10 - |x|`).
            let frame_xz =
                Frame::from_axes(Point3::new(0.0, -25.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            // Wait: Frame::from_axes(origin, x, z) has y = z × x = Y × X = -Z, so use `(X, -Y)` => `y = Z`.
            let _ = frame_xz;
            let frame_a =
                Frame::from_axes(Point3::new(0.0, -25.0, 0.0), Vec3::X, -Vec3::Y).unwrap();
            // In `frame_a`: local X = +X, local Y = (-Y) × X = +Z, local Z = -Y.
            // Extrude along local Z in `[-50, 0]` covers world `y in [-25, +25]`.
            let segs_a = vec![
                Segment::Line {
                    start: Point2::new(-10.0, 0.0),
                    end: Point2::new(10.0, 0.0),
                },
                Segment::Line {
                    start: Point2::new(10.0, 0.0),
                    end: Point2::new(0.0, 10.0),
                },
                Segment::Line {
                    start: Point2::new(0.0, 10.0),
                    end: Point2::new(-10.0, 0.0),
                },
            ];
            let reg_a = Region::new(segs_a, Vec::new(), cx.doc.resolution()).unwrap();
            let prism_a = extrude(
                &reg_a,
                &frame_a,
                Span::new(Length::from_mm(-50.0), Length::from_mm(0.0)),
                cx,
            )
            .unwrap()
            .body;

            // Roof B extruded along X (`[-15, 15]`): cross-section in YZ plane with slope 1/2 (`z = 10 - 0.5*|y|`).
            let frame_b = Frame::from_axes(Point3::new(-15.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
            // In `frame_b`: local X = +Y, local Y = X × Y = +Z, local Z = +X.
            let segs_b = vec![
                Segment::Line {
                    start: Point2::new(-20.0, 0.0),
                    end: Point2::new(20.0, 0.0),
                },
                Segment::Line {
                    start: Point2::new(20.0, 0.0),
                    end: Point2::new(0.0, 10.0),
                },
                Segment::Line {
                    start: Point2::new(0.0, 10.0),
                    end: Point2::new(-20.0, 0.0),
                },
            ];
            let reg_b = Region::new(segs_b, Vec::new(), cx.doc.resolution()).unwrap();
            let prism_b = extrude(
                &reg_b,
                &frame_b,
                Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
                cx,
            )
            .unwrap()
            .body;

            boolean(&prism_a, &prism_b, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        });

        let apex_v = hipped_roof
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 10.0)).length() < 1.0e-3)
            .unwrap()
            .id();
        let apex_edges: Vec<EdgeId> = hipped_roof
            .vertex(apex_v)
            .unwrap()
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(apex_edges.len(), 4);

        let (facts_roof, _) = run_cx(|cx| {
            plan_blend_rules(
                &hipped_roof,
                &[BlendAsk {
                    edges: apex_edges,
                    size: Size::Radius(Length::from_mm(1.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts_roof
                .corners
                .iter()
                .any(|c| c.vertex == apex_v && c.fact == CornerFact::ThreeOrMoreGeneral),
            "4-plane hipped roof of slopes 1 and 1/2 has NO common tangent ball and must classify as ThreeOrMoreGeneral, got {:?}",
            facts_roof.corners
        );
    }

    #[test]
    fn body_leaning_20_deg_end_wall_is_enters_solid_not_rising_top() {
        // Review #9: an end running into a wall leaning by 20 degrees is `EntersSolid`, NEVER
        // `RisingTopBesideEnd`! Construct an L-shaped block whose blocking end wall leans 20°
        // toward the picked edge (`tan(20°) * 10 ≈ 3.6397 mm`).
        let leaning = run_cx(|cx| {
            let base = block(
                &Frame::WORLD,
                [
                    Length::from_mm(30.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            // Blocking wall on x >= 20, leaning 20° toward -X as z rises from 10 to 20:
            // Profile in XZ plane (`frame_a` with local X = +X, local Y = +Z, local Z = -Y):
            let frame_a = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), Vec3::X, -Vec3::Y).unwrap();
            let lean_dx = 10.0 * scx_num::fmath::tan(20.0 * core::f64::consts::PI / 180.0);
            let segs = vec![
                Segment::Line {
                    start: Point2::new(20.0, 10.0),
                    end: Point2::new(30.0, 10.0),
                },
                Segment::Line {
                    start: Point2::new(30.0, 10.0),
                    end: Point2::new(30.0, 20.0),
                },
                Segment::Line {
                    start: Point2::new(30.0, 20.0),
                    end: Point2::new(20.0 - lean_dx, 20.0),
                },
                Segment::Line {
                    start: Point2::new(20.0 - lean_dx, 20.0),
                    end: Point2::new(20.0, 10.0),
                },
            ];
            let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
            let wall = extrude(
                &reg,
                &frame_a,
                Span::new(Length::from_mm(-20.0), Length::from_mm(0.0)),
                cx,
            )
            .unwrap()
            .body;
            boolean(&base, &wall, BooleanOp::Union, cx).unwrap().body
        });

        // Pick the front-top edge running along X (`y = 0, z = 10, x in [0, 20]`) into the 20° leaning wall at x = 20.
        let edge = leaning
            .edges()
            .find(|e| {
                e.middle().is_some_and(|m| {
                    m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2 && m.x < 19.0
                })
            })
            .unwrap()
            .id();
        let (facts, _) = run_cx(|cx| {
            plan_blend_rules(
                &leaning,
                &[BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(Length::from_mm(2.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts.edges[0].ends.contains(&EndFact::EntersSolid),
            "20-degree leaning wall across end must classify as EntersSolid, got {:?}",
            facts.edges[0].ends
        );
        assert!(
            !facts.edges[0].ends.contains(&EndFact::RisingTopBesideEnd),
            "20-degree leaning wall must NEVER classify as RisingTopBesideEnd"
        );
    }

    #[test]
    fn body_old_rule_and_rising_top_read_from_blend_ends() {
        // Review #4 & #9: verify `crate::ends::blend_ends` populates real `LegacyEndRule`
        // values and detects `EndFact::RisingTopBesideEnd` when a level top rises beside an
        // upright edge within the blend's width (`PF12983`).
        //
        // Construct a block `x in [0, 20], y in [0, 15], z in [0, 10]` with a step rising on
        // `x in [12, 20], y in [0, 15], z in [10, 15]` (step starts 2 mm past `x = 10`), and
        // notch/slot `x in [0, 10], y in [0, 15], z in [0, 10]` — wait: even simpler, take a
        // vertical edge at `(x = 10, y = 0, z in [0, 10])` by extruding an L-profile in XY
        // or unioning a base `x in [0, 25], y in [0, 20], z in [0, 10]` with a raised block
        // on `x in [12, 25], y in [0, 20], z in [10, 16]` and blending the front-left vertical
        // edge at `(x = 10, y = 0)` — let's put the vertical edge at `(x = 0, y = 0, z in [0, 10])`
        // and the step rising at `x = 2` (`x in [2, 20], y in [0, 15], z in [10, 16]`)!
        // With `r = 5.0`, the level top at `z = 10` rises at `x = 2 < 5`, right beside the end!
        let rising_part = run_cx(|cx| {
            let base = block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(15.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let tf = Frame::from_axes(Point3::new(2.0, 0.0, 10.0), Vec3::X, Vec3::Z).unwrap();
            let riser = block(
                &tf,
                [
                    Length::from_mm(18.0),
                    Length::from_mm(15.0),
                    Length::from_mm(6.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&base, &riser, BooleanOp::Union, cx).unwrap().body
        });

        let upright_edge = rising_part
            .edges()
            .find(|e| {
                e.middle().is_some_and(|m| {
                    m.x.abs() < 1.0e-2 && m.y.abs() < 1.0e-2 && (m.z - 5.0).abs() < 1.0e-2
                })
            })
            .unwrap()
            .id();

        let (facts, plan) = run_cx(|cx| {
            plan_blend_rules(
                &rising_part,
                &[BlendAsk {
                    edges: vec![upright_edge],
                    size: Size::Radius(Length::from_mm(5.0)),
                    section: Section::Circle,
                }],
                &BlendOptions {
                    ends: EndStyle::Square,
                    ..BlendOptions::default()
                },
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts.edges[0].rising_top_at_end.contains(&true),
            "level top rising 2 mm beside upright edge with r = 5 mm must set rising_top_at_end, got {:?}",
            facts.edges[0]
        );
        assert!(
            facts.edges[0].ends.contains(&EndFact::RisingTopBesideEnd),
            "must classify the rising-top end as EndFact::RisingTopBesideEnd, got {:?}",
            facts.edges[0].ends
        );
        assert!(
            plan.edge_decisions[0]
                .ends
                .contains(&EndRule::E1StopUnderRise),
            "under EndStyle::Square, rising-top end must decide E1StopUnderRise, got {:?}",
            plan.edge_decisions[0].ends
        );
        // Under explicit EndStyle::Square, Option (a) routes cleanly to CoreBlendWithWhole
        // (and facts were STILL read rather than short-circuited!).
        assert_eq!(plan.dispatch, PlanDispatch::CoreBlendWithWhole);
        // And under `EndStyle::AsBefore`, verify real `OldRule` was read (`IsSquare` for one-piece level top).
        assert!(
            facts.edges[0]
                .legacy_end_rules
                .contains(&LegacyEndRule::IsSquare),
            "one-piece level top with rising step beside end must read OldRule::Is(Square), got {:?}",
            facts.edges[0].legacy_end_rules
        );
    }

    #[test]
    fn body_reader_and_state_machine_classify_clean_rib_fullround_cliff_lowstep_and_boss() {
        // 1. Clean block: Gear-1 clear -> CoreBlendWithWhole, executes cleanly end-to-end.
        let b = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(30.0),
                    Length::from_mm(30.0),
                    Length::from_mm(30.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let e = b
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-3 && (m.z - 30.0).abs() < 1.0e-3)
            })
            .unwrap()
            .id();
        let ask_clean = vec![BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        }];
        let (facts_clean, plan_clean) = run_cx(|cx| {
            plan_blend_rules(
                &b,
                &ask_clean,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(facts_clean.gear1_clear);
        assert!(!facts_clean.norm_summary.any_applied());
        assert_eq!(plan_clean.dispatch, PlanDispatch::CoreBlendWithWhole);

        // 2. Narrow rib (width = 6 mm):
        //    - r = 3.0 mm -> exact full-round touch (`FitFact::FaceUsedUpExact` -> `F3FullRoundExact`).
        //    - r = 4.0 mm -> colliding rib (`FitFact::ParallelRibOverlap` -> `F2CollidingRibs`).
        let rib = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(6.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let rib_e1 = rib
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-3 && (m.z - 20.0).abs() < 1.0e-3)
            })
            .unwrap()
            .id();
        let rib_e2 = rib
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m.y - 6.0).abs() < 1.0e-3 && (m.z - 20.0).abs() < 1.0e-3)
            })
            .unwrap()
            .id();

        let (facts_full, plan_full) = run_cx(|cx| {
            plan_blend_rules(
                &rib,
                &[BlendAsk {
                    edges: vec![rib_e1, rib_e2],
                    size: Size::Radius(Length::from_mm(3.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(!facts_full.refined.full_round_touches.is_empty());
        assert!(plan_full.fit_rules.contains(&FitRule::F3FullRoundExact));

        let (facts_col, plan_col) = run_cx(|cx| {
            plan_blend_rules(
                &rib,
                &[BlendAsk {
                    edges: vec![rib_e1, rib_e2],
                    size: Size::Radius(Length::from_mm(4.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(!facts_col.refined.colliding_ribs.is_empty());
        assert_eq!(plan_col.primary_stage(), Some(&PlanStage::F2CollidingRibs));

        // 3. Sharp cliff hold-line (thin slab H = 2 mm, r = 4 mm):
        let slab = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(30.0),
                    Length::from_mm(20.0),
                    Length::from_mm(2.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let slab_edge = slab
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-3 && (m.z - 2.0).abs() < 1.0e-3)
            })
            .unwrap()
            .id();
        let (facts_cliff, plan_cliff) = run_cx(|cx| {
            plan_blend_rules(
                &slab,
                &[BlendAsk {
                    edges: vec![slab_edge],
                    size: Size::Radius(Length::from_mm(4.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts_cliff.edges[0]
                .feet
                .contains(&FootFact::PastSharpOutHoldableConstantR)
        );
        assert_eq!(
            plan_cliff.primary_stage(),
            Some(&PlanStage::S3S4S5CliffHoldLine {
                covers_all_edges: true
            })
        );

        // 4. Low-step pair (step height H = 3 mm, convex top r = 2 + concave foot r = 2):
        let step_body = run_cx(|cx| {
            let base = block(
                &Frame::WORLD,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(30.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let tf = Frame::from_axes(Point3::new(0.0, 0.0, 10.0), Vec3::X, Vec3::Z).unwrap();
            let top = block(
                &tf,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(15.0),
                    Length::from_mm(3.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&base, &top, BooleanOp::Union, cx).unwrap().body
        });
        let top_e = step_body
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m.y - 15.0).abs() < 1.0e-2 && (m.z - 13.0).abs() < 1.0e-2)
            })
            .unwrap()
            .id();
        let foot_e = step_body
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m.y - 15.0).abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2)
            })
            .unwrap()
            .id();
        let (facts_step, plan_step) = run_cx(|cx| {
            plan_blend_rules(
                &step_body,
                &[
                    BlendAsk {
                        edges: vec![top_e],
                        size: Size::Radius(Length::from_mm(2.0)),
                        section: Section::Circle,
                    },
                    BlendAsk {
                        edges: vec![foot_e],
                        size: Size::Radius(Length::from_mm(2.0)),
                        section: Section::Circle,
                    },
                ],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(!facts_step.refined.low_step_pairs.is_empty());
        assert_eq!(plan_step.fit_rules, vec![FitRule::F2MixedTopFirst]);
        assert_eq!(
            plan_step.primary_stage(),
            Some(&PlanStage::F2MixedOverlap(
                MixedOverlapDispatch::SimultaneousSJoin
            ))
        );

        // 5. Foreign boss post inside fillet band:
        let plate_boss = run_cx(|cx| {
            let plate = block(
                &Frame::WORLD,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let pf = Frame::from_axes(Point3::new(20.0, 3.5, 10.0), Vec3::X, Vec3::Z).unwrap();
            let post = cylinder(&pf, Length::from_mm(2.0), Length::from_mm(6.0), cx)
                .unwrap()
                .body;
            boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
        });
        let front_e = plate_boss
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2)
            })
            .unwrap()
            .id();
        let (facts_boss, plan_boss) = run_cx(|cx| {
            plan_blend_rules(
                &plate_boss,
                &[BlendAsk {
                    edges: vec![front_e],
                    size: Size::Radius(Length::from_mm(4.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(!facts_boss.refined.foreign_obstructions.is_empty());
        assert_eq!(
            plan_boss.primary_stage(),
            Some(&PlanStage::S8KeepFeature(
                KeepFeatureDispatch::LegacyKeepFeatures
            ))
        );
        assert!(plan_boss.stages.contains(&PlanStage::S8ForeignWall {
            covers_all_edges: true
        }));
    }

    #[test]
    fn body_unequal_three_edge_corner_1_1_4_stays_on_today_fill_under_auto() {
        // Benchmark item #5 / PR #4473: `(1, 1, 4)` at a 3-edge cube corner MUST classify as
        // `CornerFact::ThreeOrMoreSingleFaceFill` -> `CornerRule::C2TodayFill` under `Auto`
        // (NEVER `C2PathBGeneralHole`!), and `C2PathBGeneralHole` only when `Setback` is asked.
        let cube = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let corner_v = cube
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 20.0)).length() < 1.0e-3)
            .unwrap()
            .id();
        let edges: Vec<EdgeId> = cube
            .vertex(corner_v)
            .unwrap()
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), 3);
        let asks = vec![
            BlendAsk {
                edges: vec![edges[0]],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![edges[1]],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![edges[2]],
                size: Size::Radius(Length::from_mm(4.0)),
                section: Section::Circle,
            },
        ];

        let (facts_auto, plan_auto) = run_cx(|cx| {
            plan_blend_rules(
                &cube,
                &asks,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts_auto
                .corners
                .iter()
                .any(|c| c.vertex == corner_v && c.fact == CornerFact::ThreeOrMoreSingleFaceFill),
            "(1, 1, 4) cube corner must classify as ThreeOrMoreSingleFaceFill, got {:?}",
            facts_auto.corners
        );
        assert!(
            plan_auto.corner_rules.contains(&CornerRule::C2TodayFill),
            "under Auto, (1, 1, 4) must choose C2TodayFill, got {:?}",
            plan_auto.corner_rules
        );
        assert!(
            !plan_auto
                .corner_rules
                .contains(&CornerRule::C2PathBGeneralHole),
            "under Auto, (1, 1, 4) must NEVER choose C2PathBGeneralHole"
        );

        let (_, plan_setback) = run_cx(|cx| {
            plan_blend_rules(
                &cube,
                &asks,
                &BlendOptions {
                    corner: CornerChoice::Setback,
                    ..BlendOptions::default()
                },
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            plan_setback
                .corner_rules
                .contains(&CornerRule::C2PathBGeneralHole),
            "under explicit Setback, (1, 1, 4) chooses C2PathBGeneralHole, got {:?}",
            plan_setback.corner_rules
        );
    }

    #[test]
    fn body_turned_frame_plain_cliff_rib_post_and_block_over_end() {
        // Solidcorex 60-pair benchmark items #1, #2, #4 in the exact turned frame:
        // origin = (3, 7, 11), x = (0.8, 0.6, 0), z = (0.48, -0.64, 0.6).
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();
        let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
            turned.origin()
                + turned.x().as_vec() * lx
                + turned.y().as_vec() * ly
                + turned.z().as_vec() * lz
        };
        let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
            Frame::from_axes(
                to_world(lx, ly, lz),
                turned.x().as_vec(),
                turned.z().as_vec(),
            )
            .unwrap()
        };
        let vol_of = |body: &Brep| -> f64 {
            let acc = scx_mass::RelAccuracy::new(1.0e-7).unwrap();
            let (mut scratch, mut budget, stop) = (
                scx_brep::op::Scratch::new(),
                Budget::unlimited(),
                scx_num::budget::Stop::new(),
            );
            scx_mass::volume(body, acc, &mut scratch, &mut budget, &stop)
                .unwrap()
                .value
        };

        // (A) Plain 3-thick wall on a plate, one top edge rounded with r = 4 (in turned frame):
        //     must emit ONLY `S3S4S5CliffHoldLine` (ZERO false `S8ForeignWall`!).
        let turned_wall = run_cx(|cx| {
            let plate = block(
                &turned,
                [
                    Length::from_mm(100.0),
                    Length::from_mm(40.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let wall = block(
                &local_frame(10.0, 18.0, 10.0),
                [
                    Length::from_mm(80.0),
                    Length::from_mm(3.0),
                    Length::from_mm(12.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&plate, &wall, BooleanOp::Union, cx).unwrap().body
        });
        let wall_top_mid = to_world(50.0, 18.0, 22.0);
        let wall_edge = turned_wall
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m - wall_top_mid).length() < 0.2)
            })
            .unwrap()
            .id();
        let (facts_wall, plan_wall) = run_cx(|cx| {
            plan_blend_rules(
                &turned_wall,
                &[BlendAsk {
                    edges: vec![wall_edge],
                    size: Size::Radius(Length::from_mm(4.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts_wall.refined.foreign_obstructions.is_empty(),
            "plain 3-thick wall cliff in turned frame must NOT report foreign_obstructions, got {:?}",
            facts_wall.refined.foreign_obstructions
        );
        assert_eq!(
            plan_wall.stages,
            vec![
                PlanStage::S3S4S5CliffHoldLine {
                    covers_all_edges: true
                },
                PlanStage::S1CoreDraft,
            ],
            "plain 3-thick wall cliff must resolve to a single S3S4S5CliffHoldLine stage (+ S1CoreDraft), got {:?}",
            plan_wall.stages
        );

        // (B) Turned 6-thick rib with both top edges rounded r = 4:
        //     must emit ONLY `F2CollidingRibs` (ZERO false `S8ForeignWall`!).
        let turned_rib = run_cx(|cx| {
            block(
                &turned,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(6.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let rib_m1 = to_world(20.0, 0.0, 20.0);
        let rib_m2 = to_world(20.0, 6.0, 20.0);
        let rib_e1 = turned_rib
            .edges()
            .find(|e| e.middle().is_some_and(|m| (m - rib_m1).length() < 0.2))
            .unwrap()
            .id();
        let rib_e2 = turned_rib
            .edges()
            .find(|e| e.middle().is_some_and(|m| (m - rib_m2).length() < 0.2))
            .unwrap()
            .id();
        let (facts_rib, plan_rib) = run_cx(|cx| {
            plan_blend_rules(
                &turned_rib,
                &[BlendAsk {
                    edges: vec![rib_e1, rib_e2],
                    size: Size::Radius(Length::from_mm(4.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            facts_rib.refined.foreign_obstructions.is_empty(),
            "turned 6-thick rib must NOT report foreign_obstructions, got {:?}",
            facts_rib.refined.foreign_obstructions
        );
        assert_eq!(
            plan_rib.stages,
            vec![PlanStage::F2CollidingRibs, PlanStage::S1CoreDraft]
        );

        // (C) Turned plate `100 x 40 x 10` + round post `r = 3` whose foot is `5` from a long
        //     edge (post center at `y = 8`), edge rounded `r = 6`: planner MUST succeed and match
        //     `blend_with`'s exact solid volume!
        let turned_post = run_cx(|cx| {
            let plate = block(
                &turned,
                [
                    Length::from_mm(100.0),
                    Length::from_mm(40.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let post = cylinder(
                &local_frame(50.0, 8.0, 10.0),
                Length::from_mm(3.0),
                Length::from_mm(12.0),
                cx,
            )
            .unwrap()
            .body;
            boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
        });
        let post_edge_mid = to_world(50.0, 0.0, 10.0);
        let post_edge = turned_post
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m - post_edge_mid).length() < 0.2)
            })
            .unwrap()
            .id();
        let post_asks = [BlendAsk {
            edges: vec![post_edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        let ref_post = run_cx(|cx| {
            blend_with(&turned_post, &post_asks, &BlendOptions::default(), cx).unwrap()
        });
        let got_post = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &turned_post,
                &post_asks,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            (vol_of(&got_post.done.body) - vol_of(&ref_post.done.body)).abs() < 1.0e-3,
            "turned post volume mismatch: got={}, ref={}",
            vol_of(&got_post.done.body),
            vol_of(&ref_post.done.body)
        );

        // (D) Turned plate `100 x 40 x 10` + block standing over the edge's end, edge rounded
        //     `r = 3`: planner MUST succeed and match `blend_with`'s exact volume & warnings!
        let turned_over_end = run_cx(|cx| {
            let plate = block(
                &turned,
                [
                    Length::from_mm(100.0),
                    Length::from_mm(40.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let over = block(
                &local_frame(70.0, 0.0, 10.0),
                [
                    Length::from_mm(30.0),
                    Length::from_mm(20.0),
                    Length::from_mm(12.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&plate, &over, BooleanOp::Union, cx).unwrap().body
        });
        let over_edge_mid = to_world(35.0, 0.0, 10.0);
        let over_edge = turned_over_end
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m - over_edge_mid).length() < 0.2)
            })
            .unwrap()
            .id();
        let over_asks = [BlendAsk {
            edges: vec![over_edge],
            size: Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        }];
        let ref_over = run_cx(|cx| {
            blend_with(&turned_over_end, &over_asks, &BlendOptions::default(), cx).unwrap()
        });
        let got_over = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &turned_over_end,
                &over_asks,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            (vol_of(&got_over.done.body) - vol_of(&ref_over.done.body)).abs() < 1.0e-3,
            "turned block-over-end volume mismatch: got={}, ref={}",
            vol_of(&got_over.done.body),
            vol_of(&ref_over.done.body)
        );
        assert_eq!(
            got_over.done.report.warnings.len(),
            ref_over.done.report.warnings.len(),
            "turned block-over-end must preserve all warnings from blend_with"
        );
    }

    #[test]
    fn body_rod_with_flat_9_6_matches_blend_with_square_and_turned_prove_and_sample() {
        // Review pass-2 item #1: Rod of R = 10, length 30, with a flat 9.6 from its axis,
        // rounding one long edge of the flat at r = 9.4, 9.6, 9.7 in square & turned frames,
        // under both Proofs::Prove and Proofs::Sample. Must NEVER refuse with
        // `TightCurvatureUnbuildable` and must match `blend_with` volume on all 12 runs!
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();
        let vol_of = |body: &Brep| -> f64 {
            let acc = scx_mass::RelAccuracy::new(1.0e-7).unwrap();
            let (mut scratch, mut budget, stop) = (
                scx_brep::op::Scratch::new(),
                Budget::unlimited(),
                scx_num::budget::Stop::new(),
            );
            scx_mass::volume(body, acc, &mut scratch, &mut budget, &stop)
                .unwrap()
                .value
        };

        for (label, frame) in [("square", Frame::WORLD), ("turned", turned)] {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let rod = run_cx(|cx| {
                let cyl = cylinder(&frame, Length::from_mm(10.0), Length::from_mm(30.0), cx)
                    .unwrap()
                    .body;
                let cut_frame = Frame::from_axes(
                    to_world(9.6, -15.0, -5.0),
                    frame.x().as_vec(),
                    frame.z().as_vec(),
                )
                .unwrap();
                let cutter = block(
                    &cut_frame,
                    [
                        Length::from_mm(5.0),
                        Length::from_mm(30.0),
                        Length::from_mm(40.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                boolean(&cyl, &cutter, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            // Long edge of the flat lies at `x = 9.6, y = +sqrt(10^2 - 9.6^2) = +2.8, z = 15`.
            let edge_mid = to_world(9.6, 2.8, 15.0);
            let long_edge = rod
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - edge_mid).length() < 0.2))
                .unwrap()
                .id();

            for r in [9.4_f64, 9.6, 9.7] {
                let asks = [BlendAsk {
                    edges: vec![long_edge],
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                }];
                for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
                    let doc = Document::default();
                    let settings = scx_brep::op::Settings::new().with_proofs(proofs);
                    let (mut sc1, stop1) =
                        (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
                    let mut cx1 =
                        Cx::new(&doc, &settings, &mut sc1, &stop1, &scx_brep::op::NoTrace);
                    let ref_made =
                        blend_with(&rod, &asks, &BlendOptions::default(), &mut cx1).unwrap();

                    let (mut sc2, stop2) =
                        (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
                    let mut cx2 =
                        Cx::new(&doc, &settings, &mut sc2, &stop2, &scx_brep::op::NoTrace);
                    let (facts, plan) = plan_blend_rules(
                        &rod,
                        &asks,
                        &BlendOptions::default(),
                        &CpuSpatialOracle,
                        &mut cx2,
                    )
                    .unwrap();
                    assert_ne!(
                        plan.dispatch,
                        PlanDispatch::Refused,
                        "{label} r={r} {proofs:?}: must not refuse when r <= R=10, got {:?}",
                        plan.refusal
                    );
                    assert!(
                        !facts.edges[0]
                            .feet
                            .contains(&FootFact::TightCurvatureUnbuildable),
                        "{label} r={r} {proofs:?}: feet must not be TightCurvatureUnbuildable, got {:?}",
                        facts.edges[0].feet
                    );

                    let (mut sc3, stop3) =
                        (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
                    let mut cx3 =
                        Cx::new(&doc, &settings, &mut sc3, &stop3, &scx_brep::op::NoTrace);
                    let got_made = crate::blend_with_options_and_oracle(
                        &rod,
                        &asks,
                        &BlendOptions::default(),
                        &CpuSpatialOracle,
                        &mut cx3,
                    )
                    .unwrap();
                    let v_ref = vol_of(&ref_made.done.body);
                    let v_got = vol_of(&got_made.done.body);
                    assert!(
                        (v_got - v_ref).abs() < 1.0e-3,
                        "{label} r={r} {proofs:?}: volume mismatch got={v_got}, ref={v_ref}"
                    );
                }
            }
        }
    }

    #[test]
    fn body_requests_reaching_all_four_whole_body_stages_match_blend_with() {
        // Review pass-2 items #2 & #3: concrete 3D requests reaching each of the four whole-body
        // stages (`F3WholePartLimit`, `F3UsedUpTop`, `S8KeepFeature`, `E3CarryOn`) in
        // `plan_blend_rules`, verifying `blend_with_options_and_oracle` matches `blend_with`.
        let vol_of = |body: &Brep| -> f64 {
            let acc = scx_mass::RelAccuracy::new(1.0e-7).unwrap();
            let (mut scratch, mut budget, stop) = (
                scx_brep::op::Scratch::new(),
                Budget::unlimited(),
                scx_num::budget::Stop::new(),
            );
            scx_mass::volume(body, acc, &mut scratch, &mut budget, &stop)
                .unwrap()
                .value
        };

        // 1. `F3WholePartLimit` (`ball_filled`): 10x10x10 cube, all 12 edges rounded at r = 5.0 -> sphere!
        let cube = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(10.0),
                    Length::from_mm(10.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let all_cube_edges: Vec<EdgeId> = cube.edges().map(scx_brep::Edge::id).collect();
        let asks_ball = [BlendAsk {
            edges: all_cube_edges,
            size: Size::Radius(Length::from_mm(5.0)),
            section: Section::Circle,
        }];
        let (_, plan_ball) = run_cx(|cx| {
            plan_blend_rules(
                &cube,
                &asks_ball,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            plan_ball.stages.iter().any(|s| matches!(
                s,
                PlanStage::F3WholePartLimit {
                    ball_filled: true,
                    refused: false
                }
            )),
            "10x10x10 cube all edges r=5 must reach F3WholePartLimit, got {:?}",
            plan_ball.stages
        );
        let ref_ball =
            run_cx(|cx| blend_with(&cube, &asks_ball, &BlendOptions::default(), cx).unwrap());
        let got_ball = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &cube,
                &asks_ball,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!((vol_of(&got_ball.done.body) - vol_of(&ref_ball.done.body)).abs() < 1.0e-3);

        // 2. `F3UsedUpTop` (`used_up::find`, row `PF8550`): arc-bounded wedge (tip at (48, 0),
        //    outer arc R = 50 between y = ±1, extruded 0..20) rounded along its top arc at r = 3.0.
        let used_up_wedge = run_cx(|cx| {
            let mm = Length::from_mm;
            let (y, tip) = (1.0_f64, Point2::new(48.0, 0.0));
            let x = (50.0_f64 * 50.0 - y * y).sqrt();
            let (a, b) = (Point2::new(x, -y), Point2::new(x, y));
            let segs = vec![
                Segment::line(tip, a),
                Segment::arc(Point2::ORIGIN, a, b, scx_num::frame::Sense::Forward),
                Segment::line(b, tip),
            ];
            let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            extrude(&reg, &frame, Span::new(mm(0.0), mm(20.0)), cx)
                .unwrap()
                .body
        });
        let rim_arc = used_up_wedge
            .edges()
            .find(|e| {
                matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(_),
                        ..
                    }
                ) && e.start().point().z > 10.0
            })
            .unwrap()
            .id();
        let asks_used_up = [BlendAsk {
            edges: vec![rim_arc],
            size: Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        }];
        let (_, plan_uu) = run_cx(|cx| {
            plan_blend_rules(
                &used_up_wedge,
                &asks_used_up,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            plan_uu.stages.contains(&PlanStage::F3UsedUpTop),
            "PF8550 arc-wedge must classify PlanStage::F3UsedUpTop, got {:?}",
            plan_uu.stages
        );
        let ref_uu = run_cx(|cx| {
            blend_with(&used_up_wedge, &asks_used_up, &BlendOptions::default(), cx).unwrap()
        });
        let got_uu = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &used_up_wedge,
                &asks_used_up,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!((vol_of(&got_uu.done.body) - vol_of(&ref_uu.done.body)).abs() < 1.0e-3);

        // 3. `S8KeepFeature(LegacyKeepFeatures)`: plate 40x20x10 with a small boss (r=1, h=6)
        //    whose footprint lies wholly inside the r=6 round band at y=3!
        let plate_pin = run_cx(|cx| {
            let plate = block(
                &Frame::WORLD,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let pf = Frame::from_axes(Point3::new(20.0, 3.0, 10.0), Vec3::X, Vec3::Z).unwrap();
            let pin = cylinder(&pf, Length::from_mm(1.0), Length::from_mm(6.0), cx)
                .unwrap()
                .body;
            boolean(&plate, &pin, BooleanOp::Union, cx).unwrap().body
        });
        let pin_edge = plate_pin
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2)
            })
            .unwrap()
            .id();
        let asks_pin = [BlendAsk {
            edges: vec![pin_edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        let (_, plan_pin) = run_cx(|cx| {
            plan_blend_rules(
                &plate_pin,
                &asks_pin,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!(
            plan_pin.stages.contains(&PlanStage::S8KeepFeature(
                KeepFeatureDispatch::LegacyKeepFeatures
            )),
            "boss wholly inside round band must classify S8KeepFeature(LegacyKeepFeatures), got {:?}",
            plan_pin.stages
        );
        let ref_pin =
            run_cx(|cx| blend_with(&plate_pin, &asks_pin, &BlendOptions::default(), cx).unwrap());
        let got_pin = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &plate_pin,
                &asks_pin,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!((vol_of(&got_pin.done.body) - vol_of(&ref_pin.done.body)).abs() < 1.0e-3);

        // 4. `E3CarryOn`: L-block edge ending at a blocking wall with `EndStyle::RunOn`.
        let l_block = run_cx(|cx| {
            let base = block(
                &Frame::WORLD,
                [
                    Length::from_mm(30.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let tf = Frame::from_axes(Point3::new(20.0, 0.0, 10.0), Vec3::X, Vec3::Z).unwrap();
            let wall = block(
                &tf,
                [
                    Length::from_mm(10.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&base, &wall, BooleanOp::Union, cx).unwrap().body
        });
        let run_edge = l_block
            .edges()
            .find(|e| {
                e.middle().is_some_and(|m| {
                    m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2 && m.x < 19.0
                })
            })
            .unwrap()
            .id();
        let asks_run = [BlendAsk {
            edges: vec![run_edge],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let opts_run = BlendOptions {
            ends: EndStyle::RunOn,
            ..BlendOptions::default()
        };
        let (_, plan_run) = run_cx(|cx| {
            plan_blend_rules(&l_block, &asks_run, &opts_run, &CpuSpatialOracle, cx).unwrap()
        });
        assert!(
            plan_run.stages.contains(&PlanStage::E3CarryOn),
            "L-block edge running into wall under EndStyle::RunOn must classify E3CarryOn, got {:?}",
            plan_run.stages
        );
        let ref_run = run_cx(|cx| blend_with(&l_block, &asks_run, &opts_run, cx).unwrap());
        let got_run = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &l_block,
                &asks_run,
                &opts_run,
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        assert!((vol_of(&got_run.done.body) - vol_of(&ref_run.done.body)).abs() < 1.0e-3);
    }

    #[test]
    fn body_spline_copy_post_square_and_turned_have_identical_foot_and_obstacle_facts() {
        // Review pass-2 item #4: Plate `100 x 40 x 10` + round post `r = 3` at `5` from long
        // edge, converted to spline copy (`scx_bodyq::nurbs_twin`), must read identical
        // `FootFact` and `ObstacleFact` in square and turned frames!
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();

        let read_for = |frame: Frame| -> ([FootFact; 2], [ObstacleFact; 2]) {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
                Frame::from_axes(to_world(lx, ly, lz), frame.x().as_vec(), frame.z().as_vec())
                    .unwrap()
            };
            let exact = run_cx(|cx| {
                let plate = block(
                    &frame,
                    [
                        Length::from_mm(100.0),
                        Length::from_mm(40.0),
                        Length::from_mm(10.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let post = cylinder(
                    &local_frame(50.0, 8.0, 10.0),
                    Length::from_mm(3.0),
                    Length::from_mm(12.0),
                    cx,
                )
                .unwrap()
                .body;
                boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
            });
            let spline = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
            let edge_mid = to_world(50.0, 0.0, 10.0);
            let edge = spline
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - edge_mid).length() < 0.2))
                .unwrap()
                .id();
            let (facts, _) = run_cx(|cx| {
                plan_blend_rules(
                    &spline,
                    &[BlendAsk {
                        edges: vec![edge],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            let mut feet = facts.edges[0].feet;
            feet.sort();
            let mut obs = facts.edges[0].obstacles;
            obs.sort();
            (feet, obs)
        };

        let (sq_feet, sq_obs) = read_for(Frame::WORLD);
        let (tr_feet, tr_obs) = read_for(turned);
        assert_eq!(
            sq_feet, tr_feet,
            "spline-copy post FootFacts must match between square and turned frames"
        );
        assert_eq!(
            sq_obs, tr_obs,
            "spline-copy post ObstacleFacts must match between square and turned frames: sq={sq_obs:?}, tr={tr_obs:?}"
        );
        assert!(
            sq_obs.contains(&ObstacleFact::Clear),
            "second face of spline-copy plate must stay Clear (not Wall), got {sq_obs:?}"
        );
    }

    #[test]
    fn body_single_budget_never_double_grants_and_exhausts_under_tight_grant() {
        // Review pass-2 item #5: planner must thread ONE single budget grant across
        // normalize -> read_facts -> execute_plan -> finish so `report.work <= grant` always,
        // and any grant below actual total work returns `ErrorKind::Exhausted`.
        let part = run_cx(|cx| {
            let plate = block(
                &Frame::WORLD,
                [
                    Length::from_mm(100.0),
                    Length::from_mm(40.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let pf = Frame::from_axes(Point3::new(50.0, 8.0, 10.0), Vec3::X, Vec3::Z).unwrap();
            let post = cylinder(&pf, Length::from_mm(3.0), Length::from_mm(12.0), cx)
                .unwrap()
                .body;
            boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
        });
        let edge = part
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2)
            })
            .unwrap()
            .id();
        let asks = [BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];

        // 1. Measure actual total work under unlimited budget.
        let unlimited = run_cx(|cx| {
            crate::blend_with_options_and_oracle(
                &part,
                &asks,
                &BlendOptions::default(),
                &CpuSpatialOracle,
                cx,
            )
            .unwrap()
        });
        let actual_work = unlimited.done.report.work;
        assert!(actual_work > 100);

        // 2. Grant half the actual work -> MUST fail with ErrorKind::Exhausted (zero double-grant!).
        let tight_grant = actual_work / 2;
        let doc = Document::default();
        let tight_settings = scx_brep::op::Settings::new().with_budget(tight_grant);
        let (mut sc1, stop1) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
        let mut cx1 = Cx::new(
            &doc,
            &tight_settings,
            &mut sc1,
            &stop1,
            &scx_brep::op::NoTrace,
        );
        let err = crate::blend_with_options_and_oracle(
            &part,
            &asks,
            &BlendOptions::default(),
            &CpuSpatialOracle,
            &mut cx1,
        )
        .unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::Exhausted,
            "grant {tight_grant} < actual {actual_work} must exhaust, got {err:?}"
        );
        assert!(
            sc1.charged() > 0,
            "balance::route must still record planner work in cx.scratch on exhaustion"
        );

        // 3. Grant sufficient budget -> succeeds with `report.work <= grant` AND exact
        //    `scratch.charged() == report.work` (zero double-counting via `balance::route`!).
        let exact_grant = actual_work.saturating_add(64);
        let ok_settings = scx_brep::op::Settings::new().with_budget(exact_grant);
        let (mut sc2, stop2) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
        let mut cx2 = Cx::new(&doc, &ok_settings, &mut sc2, &stop2, &scx_brep::op::NoTrace);
        let built = crate::blend_with_options_and_oracle(
            &part,
            &asks,
            &BlendOptions::default(),
            &CpuSpatialOracle,
            &mut cx2,
        )
        .unwrap();
        assert!(
            built.done.report.work <= exact_grant,
            "reported work {} must never exceed grant {}",
            built.done.report.work,
            exact_grant
        );
        assert_eq!(
            sc2.charged(),
            built.done.report.work,
            "balance::route must report identical work in cx.scratch and done.report.work"
        );
    }

    #[test]
    fn body_refusal_after_normalize_maps_entity_ids_back_to_caller_body() {
        // Polish #3 & #4: split the top face of a `20 x 15 x 10` block at `x = 10` via
        // `scx_boolean::split_faces` so normalization MUST fire (`own_splits` merges the two top
        // faces and joins the two front-top edge pieces into one normalized edge). Assert:
        // 1. Normalization actually ran (`norm.summary().any_applied()` and 2 edges -> 1 edge).
        // 2. `remap_refusal_back` returns BOTH original caller edges (`e_left` and `e_right`)
        //    and the exact expected caller face IDs (unsplit front face AND merged top face).
        // 3. `InsertError::names` visits BOTH joined caller edges on `InsertError::RuleRefusal`.
        // 4. `plan_blend_rules` translates every ID in BOTH `PartFacts` and `ExecutionPlan` back
        //    to the caller's body, preserving both joined edges in `caller_edges`.
        let split_body = run_cx(|cx| {
            let base = block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(15.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let top_faces: Vec<FaceId> = base
                .faces()
                .filter(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.9))
                .map(scx_brep::Face::id)
                .collect();
            let cut_frame = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
            let tool = scx_surface::Surface::Plane(scx_surface::Plane::new(cut_frame));
            scx_boolean::split_faces(&base, &top_faces, &[scx_boolean::Tool::Surface(&tool)], cx)
                .unwrap()
                .body
        });

        let e_left = split_body
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2 && m.x < 9.0)
            })
            .unwrap()
            .id();
        let e_right = split_body
            .edges()
            .find(|e| {
                e.middle().is_some_and(|m| {
                    m.y.abs() < 1.0e-2 && (m.z - 10.0).abs() < 1.0e-2 && m.x > 11.0
                })
            })
            .unwrap()
            .id();
        assert_ne!(e_left, e_right);
        let expected_edges: std::collections::BTreeSet<EdgeId> =
            [e_left, e_right].into_iter().collect();

        let f_front = split_body
            .faces()
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.y < -0.9))
            .unwrap()
            .id();
        let top_caller_faces: std::collections::BTreeSet<FaceId> = split_body
            .faces()
            .filter(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.9))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(
            top_caller_faces.len(),
            2,
            "split_faces must produce 2 coplanar top faces"
        );

        let asks = [BlendAsk {
            edges: vec![e_left, e_right],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let opts = BlendOptions::default();

        run_cx(|cx| {
            let mut budget = cx.budget();
            let norm = normalize_on_budget(&split_body, &asks, &opts, &mut budget, cx).unwrap();
            assert!(
                norm.summary().any_applied(),
                "Polish #4: normalization MUST actually run on the split-top block"
            );
            assert_eq!(
                norm.asks()[0].edges.len(),
                1,
                "Polish #4: the 2 collinear caller edges must join into 1 normalized edge"
            );
            let norm_edge = norm.asks()[0].edges[0];
            let norm_ev = norm.body().edge(norm_edge).unwrap();
            let norm_v0 = norm_ev.ends()[0];
            let [nf0, nf1] = norm.body().edge_face_pair(norm_edge).unwrap();
            let (norm_top_f, norm_front_f) =
                if norm.body().face(nf0).unwrap().outward_flat().unwrap().1.z > 0.9 {
                    (nf0, nf1)
                } else {
                    (nf1, nf0)
                };

            // 1. Refusal carrying the joined edge + unsplit front face MUST name BOTH caller edges
            //    and the exact front face ID.
            let refusal_front = norm.remap_refusal_back(RuleRefusal::MixedBandOverlap {
                edges: vec![norm_edge],
                face: Some(norm_front_f),
            });
            let RuleRefusal::MixedBandOverlap {
                edges: e_out,
                face: Some(f_front_out),
            } = refusal_front
            else {
                panic!("unexpected refusal variant");
            };
            assert_eq!(
                e_out
                    .iter()
                    .copied()
                    .collect::<std::collections::BTreeSet<_>>(),
                expected_edges,
                "Polish #3: refusal on joined edge must name BOTH caller edges, not just the first"
            );
            assert_eq!(
                f_front_out, f_front,
                "Polish #4: remapped front face must equal the exact caller front FaceId"
            );

            // 2. Refusal carrying the merged top face MUST map back to one of the 2 caller top faces
            //    and `remap_face_all_back` must recover BOTH top caller faces.
            let top_all: std::collections::BTreeSet<FaceId> =
                norm.remap_face_all_back(norm_top_f).into_iter().collect();
            assert_eq!(
                top_all, top_caller_faces,
                "merged top face must trace back to BOTH split caller top faces"
            );
            let refusal_top = norm.remap_refusal_back(RuleRefusal::TightCurvatureUnbuildable {
                edges: vec![norm_edge],
            });
            let mut ins_err = InsertError::RuleRefusal(Box::new(refusal_top));
            let mut visited_edges: std::collections::BTreeSet<EdgeId> =
                std::collections::BTreeSet::new();
            ins_err.names(&mut |name| {
                if let crate::refusal_names::Name::Edge(e) = name {
                    visited_edges.insert(*e);
                }
            });
            assert_eq!(
                visited_edges, expected_edges,
                "InsertError::names must visit ALL joined caller edges in RuleRefusal"
            );

            // 3. UnreadFact remapping recovers one of the expected caller edges and a real caller vertex.
            let unread = norm.remap_unread_back(&crate::rules::UnreadFact::EndUnread {
                edge: norm_edge,
                vertex: norm_v0,
            });
            let crate::rules::UnreadFact::EndUnread {
                edge: ue_out,
                vertex: uv_out,
            } = unread
            else {
                panic!("unexpected unread variant");
            };
            assert!(expected_edges.contains(&ue_out));
            assert!(split_body.vertex(uv_out).is_some());
        });

        // 4. `plan_blend_rules` must translate ALL IDs in BOTH `PartFacts` and `ExecutionPlan`
        //    back to the caller's body (zero normalized IDs leaked) and preserve both joined edges.
        let (facts, plan) = run_cx(|cx| {
            plan_blend_rules(&split_body, &asks, &opts, &CpuSpatialOracle, cx).unwrap()
        });
        assert!(facts.norm_summary.any_applied());
        assert_eq!(facts.edges.len(), 1);
        assert_eq!(
            facts.edges[0]
                .caller_edges
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>(),
            expected_edges,
            "PartFacts::edges[0].caller_edges must list BOTH joined caller edges"
        );
        assert!(expected_edges.contains(&facts.edges[0].edge));
        assert!(facts.edges[0].faces.contains(&f_front));
        assert!(
            facts.edges[0]
                .faces
                .iter()
                .any(|f| top_caller_faces.contains(f))
        );
        assert_eq!(
            plan.edge_decisions[0]
                .caller_edges
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>(),
            expected_edges,
            "ExecutionPlan::edge_decisions[0].caller_edges must list BOTH joined caller edges"
        );
        assert!(expected_edges.contains(&plan.edge_decisions[0].edge));
    }

    #[test]
    fn body_earlier_round_is_surface_agnostic_between_exact_and_nurbs_twin() {
        // Polish #2: 20-cube with top edge `(x = 0, z = 20)` rounded `r = 3`, then adjacent
        // perpendicular top edge `(y = 0, z = 20)` rounded `r = 1`. BOTH the exact body and its
        // `scx_bodyq::nurbs_twin` spline copy MUST classify the end meeting the `r = 3` round as
        // `EndFact::OnEarlierRound` (and NOT `EndTurnLe10Deg`), and build identical solids.
        // Conversely, a flat chamfer on `(x = 0, z = 20)` must NOT read `OnEarlierRound` on either
        // exact or `nurbs_twin`.
        let cube = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let left_top_edge = cube
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.x.abs() < 1.0e-2 && (m.z - 20.0).abs() < 1.0e-2)
            })
            .unwrap()
            .id();

        let exact_rounded = run_cx(|cx| {
            blend_with(
                &cube,
                &[BlendAsk {
                    edges: vec![left_top_edge],
                    size: Size::Radius(Length::from_mm(3.0)),
                    section: Section::Circle,
                }],
                &BlendOptions::default(),
                cx,
            )
            .unwrap()
            .done
            .body
        });
        let nurbs_rounded = scx_bodyq::nurbs_twin(&exact_rounded, &[]).unwrap().body;

        let vol_of = |body: &Brep| -> f64 {
            let acc = scx_mass::RelAccuracy::new(1.0e-7).unwrap();
            let (mut scratch, mut budget, stop) = (
                scx_brep::op::Scratch::new(),
                Budget::unlimited(),
                scx_num::budget::Stop::new(),
            );
            scx_mass::volume(body, acc, &mut scratch, &mut budget, &stop)
                .unwrap()
                .value
        };

        let check_body = |b: &Brep, label: &str| {
            let next_edge = b
                .edges()
                .find(|e| {
                    e.middle().is_some_and(|m| {
                        m.y.abs() < 1.0e-2 && (m.z - 20.0).abs() < 1.0e-2 && m.x > 5.0
                    })
                })
                .unwrap()
                .id();
            let asks = [BlendAsk {
                edges: vec![next_edge],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }];
            let (facts, _) = run_cx(|cx| {
                plan_blend_rules(b, &asks, &BlendOptions::default(), &CpuSpatialOracle, cx).unwrap()
            });
            let mut ends = facts.edges[0].ends;
            ends.sort();
            assert!(
                ends.contains(&EndFact::OnEarlierRound),
                "{label}: end meeting r=3 earlier round must read OnEarlierRound, got {ends:?}"
            );
            assert!(
                ends.contains(&EndFact::EndTurnGt10Deg),
                "{label}: opposite sharp cube corner must read EndTurnGt10Deg, got {ends:?}"
            );
            let built = run_cx(|cx| {
                crate::blend_with_options_and_oracle(
                    b,
                    &asks,
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            vol_of(&built.done.body)
        };

        let vol_exact = check_body(&exact_rounded, "exact");
        let vol_nurbs = check_body(&nurbs_rounded, "nurbs_twin");
        assert!(
            (vol_exact - vol_nurbs).abs() < 1.0e-3,
            "exact ({vol_exact}) and nurbs_twin ({vol_nurbs}) volumes must match"
        );

        // Flat chamfer on `(x = 0, z = 20)` must NOT classify as `OnEarlierRound` (exact or NURBS).
        let exact_chamfered = run_cx(|cx| {
            blend_with(
                &cube,
                &[BlendAsk {
                    edges: vec![left_top_edge],
                    size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(3.0))),
                    section: Section::Chord,
                }],
                &BlendOptions::default(),
                cx,
            )
            .unwrap()
            .done
            .body
        });
        let nurbs_chamfered = scx_bodyq::nurbs_twin(&exact_chamfered, &[]).unwrap().body;
        for (b, label) in [
            (&exact_chamfered, "chamfer exact"),
            (&nurbs_chamfered, "chamfer nurbs"),
        ] {
            let next_edge = b
                .edges()
                .find(|e| {
                    e.middle().is_some_and(|m| {
                        m.y.abs() < 1.0e-2 && (m.z - 20.0).abs() < 1.0e-2 && m.x > 5.0
                    })
                })
                .unwrap()
                .id();
            let (facts, _) = run_cx(|cx| {
                plan_blend_rules(
                    b,
                    &[BlendAsk {
                        edges: vec![next_edge],
                        size: Size::Radius(Length::from_mm(1.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            assert!(
                !facts.edges[0].ends.contains(&EndFact::OnEarlierRound),
                "{label}: flat chamfer must NOT classify as OnEarlierRound, got {:?}",
                facts.edges[0].ends
            );
        }
    }

    #[test]
    fn body_unread_passes_through_to_blend_with_and_refusal_notes_scratch_work() {
        // Polish #1 + `balance::route` refusal accounting:
        // - `plan_blend_rules` reports `Err(ReaderError::Unread(...))` faithfully and notes spent
        //   work in `cx.scratch`.
        // - `blend_with_options_and_oracle` passes an unread-fact request on to `blend_with` while
        //   `blend_with` owns execution, returning `blend_with`'s own result/refusal rather than
        //   `InsertError::UnreadFact`, and notes spent work in `cx.scratch`.
        let cube = run_cx(|cx| {
            block(
                &Frame::WORLD,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                    Length::from_mm(20.0),
                ],
                cx,
            )
            .unwrap()
            .body
        });
        let bogus = EdgeId::from_raw(999_999);
        let asks = [BlendAsk {
            edges: vec![bogus],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];

        // 1. `plan_blend_rules` faithfully returns `ReaderError::Unread(MissingEdge)` and notes scratch work.
        let doc = Document::default();
        let settings = scx_brep::op::Settings::new();
        let (mut sc_plan, stop_plan) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
        let mut cx_plan = Cx::new(
            &doc,
            &settings,
            &mut sc_plan,
            &stop_plan,
            &scx_brep::op::NoTrace,
        );
        let plan_err = plan_blend_rules(
            &cube,
            &asks,
            &BlendOptions::default(),
            &CpuSpatialOracle,
            &mut cx_plan,
        )
        .unwrap_err();
        assert!(
            matches!(
                plan_err,
                ReaderError::Unread(crate::rules::UnreadFact::MissingEdge(e)) if e == bogus
            ),
            "plan_blend_rules must report UnreadFact::MissingEdge, got {plan_err:?}"
        );
        assert!(
            sc_plan.charged() > 0,
            "plan_blend_rules must note spent work in cx.scratch even on Unread"
        );

        // 2. `blend_with_options_and_oracle` passes `Unread` through to `blend_with` (so its error
        //    matches `blend_with`'s own refusal, NOT `InsertError::UnreadFact`), and notes work in scratch.
        let ref_err =
            run_cx(|cx| blend_with(&cube, &asks, &BlendOptions::default(), cx).unwrap_err());
        let (mut sc_exec, stop_exec) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
        let mut cx_exec = Cx::new(
            &doc,
            &settings,
            &mut sc_exec,
            &stop_exec,
            &scx_brep::op::NoTrace,
        );
        let exec_err = crate::blend_with_options_and_oracle(
            &cube,
            &asks,
            &BlendOptions::default(),
            &CpuSpatialOracle,
            &mut cx_exec,
        )
        .unwrap_err();
        assert!(
            !matches!(exec_err, InsertError::UnreadFact(_)),
            "Polish #1: blend_with_options_and_oracle must pass Unread through to blend_with, got {exec_err:?}"
        );
        assert_eq!(exec_err.name(), ref_err.name());
        assert!(
            sc_exec.charged() > 0,
            "balance::route must note spent work in cx.scratch even on refusal"
        );
    }

    #[test]
    fn pass2_body1_build_order_invariance_cut_then_wall_vs_wall_then_cut_square_rotated_and_spline()
    {
        // PR #4510 Pass-2 Body 1: 100×40×30 block; behind front 4 mm (y >= 4):
        //   - left half (x in [0, 50]) cut down to z = 10 (sharp outer drop-off)
        //   - right half (x in [50, 100]) wall rising up to z = 50 (rising inward wall)
        // Front top edge (y = 0, z = 30) rounded with r = 6.
        // MUST produce the EXACT same named path (`MultiBorderAlongLength` -> `MultiBorderComposite`,
        // identical `pair_rule`, `stages`, `dispatch`) in BOTH build orders (`cut-then-wall` vs
        // `wall-then-cut`), square + rotated + spline copy!
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();

        let build_body = |frame: &Frame, cut_first: bool| -> Brep {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
                Frame::from_axes(to_world(lx, ly, lz), frame.x().as_vec(), frame.z().as_vec())
                    .unwrap()
            };
            run_cx(|cx| {
                let base = block(
                    frame,
                    [
                        Length::from_mm(100.0),
                        Length::from_mm(40.0),
                        Length::from_mm(30.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let cutter = block(
                    &local_frame(-1.0, 4.0, 10.0),
                    [
                        Length::from_mm(51.0),
                        Length::from_mm(40.0),
                        Length::from_mm(25.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let wall = block(
                    &local_frame(50.0, 4.0, 30.0),
                    [
                        Length::from_mm(50.0),
                        Length::from_mm(36.0),
                        Length::from_mm(20.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                if cut_first {
                    let cut = boolean(&base, &cutter, BooleanOp::Subtract, cx)
                        .unwrap()
                        .body;
                    boolean(&cut, &wall, BooleanOp::Union, cx).unwrap().body
                } else {
                    let walled = boolean(&base, &wall, BooleanOp::Union, cx).unwrap().body;
                    boolean(&walled, &cutter, BooleanOp::Subtract, cx)
                        .unwrap()
                        .body
                }
            })
        };

        let check_frame = |label: &str, frame: &Frame, spline_copy: bool| {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let target_mid = to_world(50.0, 0.0, 30.0);

            let plan_for = |cut_first: bool| {
                let raw = build_body(frame, cut_first);
                let body = if spline_copy {
                    scx_bodyq::nurbs_twin(&raw, &[]).unwrap().body
                } else {
                    raw
                };
                let edge = body
                    .edges()
                    .find(|e| e.middle().is_some_and(|m| (m - target_mid).length() < 0.5))
                    .unwrap()
                    .id();
                run_cx(|cx| {
                    plan_blend_rules(
                        &body,
                        &[BlendAsk {
                            edges: vec![edge],
                            size: Size::Radius(Length::from_mm(6.0)),
                            section: Section::Circle,
                        }],
                        &BlendOptions::default(),
                        &CpuSpatialOracle,
                        cx,
                    )
                    .unwrap()
                })
            };

            let (facts_cw, plan_cw) = plan_for(true);
            let (_facts_wc, plan_wc) = plan_for(false);

            assert_eq!(
                plan_cw.edge_decisions[0].pair_rule, plan_wc.edge_decisions[0].pair_rule,
                "{label} (spline={spline_copy}): pair_rule must be invariant to cut-then-wall vs wall-then-cut"
            );
            assert_eq!(
                plan_cw.stages, plan_wc.stages,
                "{label} (spline={spline_copy}): stages must be invariant to build order"
            );
            assert_eq!(
                plan_cw.dispatch, plan_wc.dispatch,
                "{label} (spline={spline_copy}): dispatch must be invariant to build order"
            );
            // Both orders must observe BOTH borders as `MultiBorderAlongLength` -> `MultiBorderComposite`
            // (or identical `Undecided` if spline bounds cannot resolve, never flipping between S3 and S5!).
            if !spline_copy {
                assert!(
                    facts_cw.edges[0]
                        .feet
                        .contains(&FootFact::MultiBorderAlongLength),
                    "{label}: expected MultiBorderAlongLength on front top edge, got {:?}",
                    facts_cw.edges[0].feet
                );
                assert_eq!(
                    plan_cw.edge_decisions[0].pair_rule,
                    StripPairRule::OneSideEvent(StripFootRule::MultiBorderComposite),
                    "{label}: expected OneSideEvent(MultiBorderComposite)"
                );
            }
        };

        check_frame("square", &Frame::WORLD, false);
        check_frame("turned", &turned, false);
        check_frame("square_spline", &Frame::WORLD, true);
    }

    #[test]
    fn pass2_body2_pick_order_invariance_post_near_front_edge_never_tags_back_edge() {
        // PR #4510 Pass-2 Body 2: 60×40×10 plate + 4×5 post 3 mm behind front edge (y in [3, 7]),
        // front top edge (y = 0) & back top edge (y = 40) both rounded with r = 4.
        // In BOTH pick orders ([front, back] and [back, front]):
        //   - front edge MUST carry `ObstacleFact::Boss` -> `S8KeepFeature`
        //   - back edge (33 mm away!) MUST stay `ObstacleFact::Clear` (NEVER gets `Boss`!).
        fn by_edge(facts: &PartFacts, eid: EdgeId) -> &EdgeFacts {
            facts.edges.iter().find(|e| e.edge == eid).unwrap()
        }

        let body = run_cx(|cx| {
            let plate = block(
                &Frame::WORLD,
                [
                    Length::from_mm(60.0),
                    Length::from_mm(40.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let post_frame =
                Frame::from_axes(Point3::new(28.0, 3.0, 10.0), Vec3::X, Vec3::Z).unwrap();
            let post = block(
                &post_frame,
                [
                    Length::from_mm(4.0),
                    Length::from_mm(4.0),
                    Length::from_mm(5.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
        });

        let front_edge = body
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| m.y.abs() < 1.0e-3 && (m.z - 10.0).abs() < 1.0e-3)
            })
            .unwrap()
            .id();
        let back_edge = body
            .edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m.y - 40.0).abs() < 1.0e-3 && (m.z - 10.0).abs() < 1.0e-3)
            })
            .unwrap()
            .id();

        let run_order = |edges: Vec<EdgeId>| {
            run_cx(|cx| {
                plan_blend_rules(
                    &body,
                    &[BlendAsk {
                        edges,
                        size: Size::Radius(Length::from_mm(4.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            })
        };

        let (f_fb, p_fb) = run_order(vec![front_edge, back_edge]);
        let (f_bf, p_bf) = run_order(vec![back_edge, front_edge]);

        let front_fb = by_edge(&f_fb, front_edge);
        let back_fb = by_edge(&f_fb, back_edge);
        let front_bf = by_edge(&f_bf, front_edge);
        let back_bf = by_edge(&f_bf, back_edge);

        assert!(
            front_fb.obstacles.contains(&ObstacleFact::Boss),
            "[front, back]: front edge must carry Boss, got {:?}",
            front_fb.obstacles
        );
        assert_eq!(
            back_fb.obstacles,
            [ObstacleFact::Clear, ObstacleFact::Clear],
            "[front, back]: back edge 33 mm away must stay Clear"
        );
        assert!(
            front_bf.obstacles.contains(&ObstacleFact::Boss),
            "[back, front]: front edge must still carry Boss, got {:?}",
            front_bf.obstacles
        );
        assert_eq!(
            back_bf.obstacles,
            [ObstacleFact::Clear, ObstacleFact::Clear],
            "[back, front]: back edge 33 mm away must NEVER get Boss!"
        );
        assert_eq!(front_fb.obstacles, front_bf.obstacles);
        assert_eq!(p_fb.stages, p_bf.stages);
        assert_eq!(p_fb.dispatch, p_bf.dispatch);
    }

    #[test]
    fn pass2_body3_subsurface_hollow_and_pocket_wholly_inside_strip_square_and_rotated() {
        // PR #4510 Pass-2 Body 3 (square + rotated):
        //   (3a) Blind shaft from bottom ending 1 mm under top beneath an r = 6 convex round:
        //        must classify as `ObstacleFact::SubsurfaceHollowBrokenOpen` -> `S8BreakIntoHollow`
        //        (NOT `Wall`!).
        //   (3b) 4×2 recessed pocket wholly inside the r = 6 strip on the top face:
        //        must classify as `ObstacleFact::VoidWholeInsideStrip` -> `S8KeepHoleWhole`
        //        (NEVER `Boss`!).
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();

        for (label, frame) in [("square", Frame::WORLD), ("turned", turned)] {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
                Frame::from_axes(to_world(lx, ly, lz), frame.x().as_vec(), frame.z().as_vec())
                    .unwrap()
            };

            // (3a) Blind shaft ending 1 mm under top (z = 19 on a 20-tall block) at y in [1.5, 4.5].
            let hollow_body = run_cx(|cx| {
                let plate = block(
                    &frame,
                    [
                        Length::from_mm(60.0),
                        Length::from_mm(40.0),
                        Length::from_mm(20.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let shaft = cylinder(
                    &local_frame(30.0, 3.0, -1.0),
                    Length::from_mm(1.5),
                    Length::from_mm(20.0),
                    cx,
                )
                .unwrap()
                .body;
                boolean(&plate, &shaft, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let front_mid_h = to_world(30.0, 0.0, 20.0);
            let front_edge_h = hollow_body
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - front_mid_h).length() < 0.2))
                .unwrap()
                .id();
            let (facts_h, plan_h) = run_cx(|cx| {
                plan_blend_rules(
                    &hollow_body,
                    &[BlendAsk {
                        edges: vec![front_edge_h],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            assert!(
                facts_h.edges[0]
                    .obstacles
                    .contains(&ObstacleFact::SubsurfaceHollowBrokenOpen),
                "{label} (3a): blind shaft 1 mm under top must classify as SubsurfaceHollowBrokenOpen, got {:?}",
                facts_h.edges[0].obstacles
            );
            assert!(
                plan_h.edge_decisions[0]
                    .feet
                    .iter()
                    .any(|fd| fd.obstacle == ObstacleRule::S8BreakIntoHollow),
                "{label} (3a): expected S8BreakIntoHollow rule, got {:?}",
                plan_h.edge_decisions[0].feet
            );

            // (3b) 4×2 recessed pocket wholly inside the r = 6 strip on the top face (y in [1.5, 3.5], depth 2).
            let pocket_body = run_cx(|cx| {
                let plate = block(
                    &frame,
                    [
                        Length::from_mm(60.0),
                        Length::from_mm(40.0),
                        Length::from_mm(20.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let pocket = block(
                    &local_frame(28.0, 1.5, 18.0),
                    [
                        Length::from_mm(4.0),
                        Length::from_mm(2.0),
                        Length::from_mm(3.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                boolean(&plate, &pocket, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let front_edge_p = pocket_body
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - front_mid_h).length() < 0.2))
                .unwrap()
                .id();
            let (facts_p, plan_p) = run_cx(|cx| {
                plan_blend_rules(
                    &pocket_body,
                    &[BlendAsk {
                        edges: vec![front_edge_p],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            assert!(
                facts_p.edges[0]
                    .obstacles
                    .contains(&ObstacleFact::VoidWholeInsideStrip),
                "{label} (3b): 4×2 pocket wholly inside r=6 strip must classify as VoidWholeInsideStrip (NEVER Boss!), got {:?}",
                facts_p.edges[0].obstacles
            );
            assert!(
                !facts_p.edges[0].obstacles.contains(&ObstacleFact::Boss),
                "{label} (3b): recessed pocket must NEVER classify as Boss!"
            );
            assert!(
                plan_p.edge_decisions[0]
                    .feet
                    .iter()
                    .any(|fd| fd.obstacle == ObstacleRule::S8KeepHoleWhole),
                "{label} (3b): expected S8KeepHoleWhole rule, got {:?}",
                plan_p.edge_decisions[0].feet
            );
        }
    }

    #[test]
    fn pass2_body4_undecided_never_claims_s1_plain_zero_body_and_rounded_corner_plate() {
        // 1. Zero-body invariant: ANY `FootFact::Undecided`, `ObstacleFact::Undecided`, or
        //    `PlanVerdict::Undecided` MUST surface `PlanStage::UndecidedNoPath` and
        //    `PlanDispatch::UndecidedNoPath` — NEVER `S1Plain` or `S1CoreDraft`!
        let facts_foot_u = PartFacts {
            edges: vec![mk_edge(
                1,
                [FootFact::Undecided, FootFact::OnOwnFace],
                [ObstacleFact::Clear, ObstacleFact::Clear],
            )],
            fits: vec![NetworkFitFact {
                fact: FitFact::BandsApart,
                edges: vec![EdgeId::from_raw(1)],
                face: None,
            }],
            gear1_clear: false,
            refined: RefinedPlan {
                verdict: PlanVerdict::Undecided,
                ..RefinedPlan::default()
            },
            ..PartFacts::default()
        };
        let plan_fu = plan_execution(&facts_foot_u, &BlendOptions::default());
        assert_eq!(plan_fu.dispatch, PlanDispatch::UndecidedNoPath);
        assert_eq!(plan_fu.stages, vec![PlanStage::UndecidedNoPath]);
        assert_eq!(
            plan_fu.edge_decisions[0].pair_rule,
            StripPairRule::NoPathUndecided
        );

        let facts_obs_u = PartFacts {
            edges: vec![mk_edge(
                2,
                [FootFact::OnOwnFace, FootFact::OnOwnFace],
                [ObstacleFact::Undecided, ObstacleFact::Clear],
            )],
            fits: vec![NetworkFitFact {
                fact: FitFact::BandsApart,
                edges: vec![EdgeId::from_raw(2)],
                face: None,
            }],
            gear1_clear: false,
            refined: RefinedPlan {
                verdict: PlanVerdict::Undecided,
                ..RefinedPlan::default()
            },
            ..PartFacts::default()
        };
        let plan_ou = plan_execution(&facts_obs_u, &BlendOptions::default());
        assert_eq!(plan_ou.dispatch, PlanDispatch::UndecidedNoPath);
        assert_eq!(plan_ou.stages, vec![PlanStage::UndecidedNoPath]);
        assert_eq!(
            plan_ou.edge_decisions[0].feet[0].obstacle,
            ObstacleRule::NoPathUndecided
        );

        // 2. 3D Body 4: R = 10 rounded-corner plate (60×40×10) with r = 3 on one straight top edge,
        //    tested in square & rotated frames: whenever `refined.verdict == PlanVerdict::Undecided`,
        //    MUST NEVER claim `S1Plain` / `S1CoreDraft` (must report `UndecidedNoPath`); and if
        //    decided, both square & rotated frames must agree on the named path!
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();
        let mut frame_results = Vec::new();
        for (label, frame) in [("square", Frame::WORLD), ("turned", turned)] {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let plate = run_cx(|cx| {
                let b = block(
                    &frame,
                    [
                        Length::from_mm(60.0),
                        Length::from_mm(40.0),
                        Length::from_mm(10.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                // Round all 4 vertical corner edges with R = 10.
                let verts: Vec<EdgeId> = b
                    .edges()
                    .filter(|e| {
                        let p0 = e.start().point();
                        let p1 = e.end().point();
                        let d = (p1 - p0)
                            .normalized()
                            .map_or(Vec3::Z, scx_num::vector3d::UnitVec3::as_vec);
                        d.dot(frame.z().as_vec()).abs() > 0.99
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                assert_eq!(verts.len(), 4);
                blend_with(
                    &b,
                    &[BlendAsk {
                        edges: verts,
                        size: Size::Radius(Length::from_mm(10.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    cx,
                )
                .unwrap()
                .done
                .body
            });
            let straight_mid = to_world(30.0, 0.0, 10.0);
            let straight_edge = plate
                .edges()
                .find(|e| {
                    e.middle()
                        .is_some_and(|m| (m - straight_mid).length() < 0.2)
                })
                .unwrap()
                .id();
            let (facts, plan) = run_cx(|cx| {
                plan_blend_rules(
                    &plate,
                    &[BlendAsk {
                        edges: vec![straight_edge],
                        size: Size::Radius(Length::from_mm(3.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            if !facts.gear1_clear && facts.refined.verdict == PlanVerdict::Undecided {
                assert_eq!(
                    plan.dispatch,
                    PlanDispatch::UndecidedNoPath,
                    "{label}: Undecided verdict must dispatch as UndecidedNoPath, never CoreBlendWithWhole"
                );
                assert!(
                    !plan.stages.contains(&PlanStage::S1CoreDraft),
                    "{label}: Undecided verdict must NEVER claim S1CoreDraft"
                );
                assert!(
                    !facts.edges[0].undecided_reasons.is_empty(),
                    "{label}: Undecided verdict must record exact undecided_reasons"
                );
            }
            frame_results.push((plan.edge_decisions[0].pair_rule, plan.stages, plan.dispatch));
        }
        assert_eq!(
            frame_results[0], frame_results[1],
            "Body 4 rounded-corner plate must classify identically in square vs. turned frames"
        );
    }

    #[test]
    fn pass2_multiple_obstacles_under_one_foot_are_preserved_not_dropped() {
        // Zero-body check: `ObstacleFact::MultipleObstacles` maps to `S8CompositeObstacles`
        // under both `WallFoot::Stop` and `WallFoot::CutUnder` and both `BendSense` variants.
        let facts = PartFacts {
            edges: vec![mk_edge(
                1,
                [FootFact::OnOwnFace, FootFact::OnOwnFace],
                [ObstacleFact::MultipleObstacles, ObstacleFact::Clear],
            )],
            fits: vec![NetworkFitFact {
                fact: FitFact::BandsApart,
                edges: vec![EdgeId::from_raw(1)],
                face: None,
            }],
            refined: RefinedPlan {
                verdict: PlanVerdict::EventsFound,
                foreign_obstructions: vec![ForeignObstructionEvent {
                    blend_edge: EdgeId::from_raw(1),
                    obstacle_face: FaceId::from_raw(99),
                    clearance: 1.0,
                }],
                ..RefinedPlan::default()
            },
            all_edges_have_foreign: true,
            ..PartFacts::default()
        };
        let plan = plan_execution(&facts, &BlendOptions::default());
        assert_eq!(
            plan.edge_decisions[0].feet[0].obstacle,
            ObstacleRule::S8CompositeObstacles
        );
        assert!(plan.stages.contains(&PlanStage::S8ForeignWall {
            covers_all_edges: true
        }));
    }

    #[test]
    fn pass3_point3_state_machine_emits_undecided_even_when_verdict_is_events_found() {
        // Zero-body check: even when `refined.verdict == PlanVerdict::EventsFound`, any edge
        // carrying `FootFact::Undecided`, `ObstacleFact::Undecided`, or a non-empty
        // `undecided_reasons` MUST emit `PlanStage::UndecidedNoPath` and
        // `PlanDispatch::UndecidedNoPath`!
        let mut ef = mk_edge(
            1,
            [FootFact::PastSharpOutHoldableConstantR, FootFact::OnOwnFace],
            [ObstacleFact::Undecided, ObstacleFact::Clear],
        );
        ef.undecided_reasons = vec![crate::reader::EdgeUndecidedCause::UnverifiedObstacleBounds];
        let facts = PartFacts {
            edges: vec![ef],
            fits: vec![NetworkFitFact {
                fact: FitFact::BandsApart,
                edges: vec![EdgeId::from_raw(1)],
                face: None,
            }],
            refined: RefinedPlan {
                verdict: PlanVerdict::EventsFound,
                ..RefinedPlan::default()
            },
            ..PartFacts::default()
        };
        let plan = plan_execution(&facts, &BlendOptions::default());
        assert_eq!(plan.dispatch, PlanDispatch::UndecidedNoPath);
        assert!(plan.stages.contains(&PlanStage::UndecidedNoPath));
        assert!(!plan.stages.contains(&PlanStage::S1CoreDraft));
    }

    #[test]
    fn pass3_point1_split_sharp_and_smooth_border_square_and_turned() {
        // PR #4510 Pass-3 Point 1:
        // Block 100×40×30, top 4 wide (`y in [0, 4]`). Behind it (`y > 4`):
        // - left half `x in [0, 50]` cut straight down to `z = 10` (sharp border at `y = 4, z = 30`)
        // - right half `x in [50, 100]` rolls over smoothly with `r = 10` into the `z = 10` drop
        // Front top edge (`y = 0, z = 30`) rounded with `r = 6`, in BOTH square and turned frames.
        // Expected:
        // - Top side emits BOTH smooth (`PastSmoothBorder`) and sharp (`PastSharpOutHoldableConstantR`)
        //   stretches -> `FootFact::MultiBorderAlongLength` (`StripFootRule::MultiBorderComposite`)!
        // - Front wall side MUST NOT falsely emit `SubsurfaceHollowBrokenOpen`!
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();

        let mut summary_by_frame = Vec::new();
        for (label, frame) in [("square", Frame::WORLD), ("turned", turned)] {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
                Frame::from_axes(to_world(lx, ly, lz), frame.x().as_vec(), frame.z().as_vec())
                    .unwrap()
            };

            // Build right half: 100×40×30 block cut down to z = 10 behind y = 14 on x in [50, 100],
            // then round the sharp edge at `(x in [50, 100], y = 14, z = 30)` with r = 10 so the
            // round starts smoothly at `y = 4, z = 30` and drops to `z = 20` at `y = 14` (and down
            // to `z = 10`); and cut left half `x in [0, 50], y >= 4` straight down to `z = 10`.
            let body = run_cx(|cx| {
                let base = block(
                    &frame,
                    [
                        Length::from_mm(100.0),
                        Length::from_mm(40.0),
                        Length::from_mm(30.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                // Cut behind `y = 14` across the full width down to `z = 10`.
                let back_cut = block(
                    &local_frame(-1.0, 14.0, 10.0),
                    [
                        Length::from_mm(102.0),
                        Length::from_mm(27.0),
                        Length::from_mm(21.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let stepped = boolean(&base, &back_cut, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
                // Round the step edge at `(y = 14, z = 30)` with `r = 10` so top ends smoothly at `y = 4`.
                let step_mid = to_world(50.0, 14.0, 30.0);
                let step_edge = stepped
                    .edges()
                    .find(|e| e.middle().is_some_and(|m| (m - step_mid).length() < 0.2))
                    .unwrap()
                    .id();
                let rounded = blend_with(
                    &stepped,
                    &[BlendAsk {
                        edges: vec![step_edge],
                        size: Size::Radius(Length::from_mm(10.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    cx,
                )
                .unwrap()
                .done
                .body;
                // Cut left half `x in [0, 50], y >= 4` straight down to `z = 10`.
                let left_cut = block(
                    &local_frame(-1.0, 4.0, 10.0),
                    [
                        Length::from_mm(51.0),
                        Length::from_mm(37.0),
                        Length::from_mm(21.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                boolean(&rounded, &left_cut, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });

            let front_mid = to_world(50.0, 0.0, 30.0);
            let front_edge = body
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - front_mid).length() < 0.2))
                .unwrap()
                .id();
            let (facts, plan) = run_cx(|cx| {
                plan_blend_rules(
                    &body,
                    &[BlendAsk {
                        edges: vec![front_edge],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });

            let ef = &facts.edges[0];
            let ed = &plan.edge_decisions[0];
            assert!(
                !facts.refined.cliff_hold_lines.is_empty(),
                "{label}: sharp half MUST emit cliff_hold_lines (smooth_slivers={}, undecided={:?})",
                facts.refined.smooth_slivers.len(),
                ef.undecided_reasons
            );
            assert!(
                !facts.refined.smooth_slivers.is_empty(),
                "{label}: smooth half MUST emit smooth_slivers"
            );
            assert!(
                ef.feet.contains(&FootFact::MultiBorderAlongLength),
                "{label}: split sharp+smooth top MUST reduce to MultiBorderAlongLength, got feet={:?} stretches={:?}",
                ef.feet,
                ef.foot_stretches
            );
            assert!(
                !ef.obstacles
                    .contains(&ObstacleFact::SubsurfaceHollowBrokenOpen),
                "{label}: body has NO hollow — must NEVER emit SubsurfaceHollowBrokenOpen! got obstacles={:?}",
                ef.obstacles
            );
            assert_eq!(
                ed.pair_rule,
                StripPairRule::OneSideEvent(StripFootRule::MultiBorderComposite),
                "{label}: expected OneSideEvent(MultiBorderComposite), got {:?}",
                ed.pair_rule
            );
            let mut sorted_feet = ed.feet;
            sorted_feet.sort();
            summary_by_frame.push((sorted_feet, ed.pair_rule, plan.dispatch.clone()));
        }
        assert_eq!(
            summary_by_frame[0], summary_by_frame[1],
            "Pass-3 Point 1 split sharp+smooth must classify identically in square vs. turned frames"
        );
    }

    #[test]
    fn pass3_point4_rotation_invariance_shaft_4x4_hole_and_4x2_pocket() {
        // PR #4510 Pass-3 Point 4:
        // Exact square vs. turned (origin `(3, 7, 11)`) path equality on all 3 bodies:
        //   (4.1) Blind circular shaft from below ending 1 mm under top (`r = 6`)
        //         -> `SubsurfaceHollowBrokenOpen` on ONE side ONLY (identical square & turned!)
        //   (4.2) 4×4 through-hole from `y = 4` to `y = 8` behind edge (`r = 6`)
        //         -> `S1Plain + S8TrimHoleMouth` in BOTH square and turned!
        //   (4.3) 4×2 pocket, `1` deep, `y in [1.5, 3.5]` behind edge (`r = 6`)
        //         -> `S1Plain + S8KeepHoleWhole` in BOTH square and turned!
        let turned = Frame::from_axes(
            Point3::new(3.0, 7.0, 11.0),
            Vec3::new(0.8, 0.6, 0.0),
            Vec3::new(0.48, -0.64, 0.6),
        )
        .unwrap();

        let run_case = |label: &str, frame: Frame, kind: u8| {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
                Frame::from_axes(to_world(lx, ly, lz), frame.x().as_vec(), frame.z().as_vec())
                    .unwrap()
            };
            let body = run_cx(|cx| {
                let plate = block(
                    &frame,
                    [
                        Length::from_mm(60.0),
                        Length::from_mm(40.0),
                        Length::from_mm(20.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let tool = match kind {
                    0 => {
                        cylinder(
                            &local_frame(30.0, 3.0, -1.0),
                            Length::from_mm(1.5),
                            Length::from_mm(20.0),
                            cx,
                        )
                        .unwrap()
                        .body
                    }
                    1 => {
                        block(
                            &local_frame(28.0, 4.0, -1.0),
                            [
                                Length::from_mm(4.0),
                                Length::from_mm(4.0),
                                Length::from_mm(22.0),
                            ],
                            cx,
                        )
                        .unwrap()
                        .body
                    }
                    _ => {
                        block(
                            &local_frame(28.0, 1.5, 19.0),
                            [
                                Length::from_mm(4.0),
                                Length::from_mm(2.0),
                                Length::from_mm(2.0),
                            ],
                            cx,
                        )
                        .unwrap()
                        .body
                    }
                };
                boolean(&plate, &tool, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let front_mid = to_world(30.0, 0.0, 20.0);
            let front_edge = body
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - front_mid).length() < 0.2))
                .unwrap()
                .id();
            let (facts, plan) = run_cx(|cx| {
                plan_blend_rules(
                    &body,
                    &[BlendAsk {
                        edges: vec![front_edge],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            let mut sorted_feet = plan.edge_decisions[0].feet;
            sorted_feet.sort();
            (
                label.to_string(),
                sorted_feet,
                plan.edge_decisions[0].pair_rule,
                plan.dispatch,
                facts.edges[0].undecided_reasons.clone(),
                facts.refined.undecided.clone(),
            )
        };

        // 4.1 Blind shaft ending 1 mm under top.
        let s1 = run_case("shaft_square", Frame::WORLD, 0);
        let t1 = run_case("shaft_turned", turned, 0);
        assert_eq!(
            (s1.1, s1.2, s1.3.clone()),
            (t1.1, t1.2, t1.3.clone()),
            "4.1 blind shaft square vs turned mismatch!\nsquare={s1:?}\nturned={t1:?}"
        );
        let hollow_sides =
            s1.1.iter()
                .filter(|fd| fd.obstacle == ObstacleRule::S8BreakIntoHollow)
                .count();
        assert_eq!(
            hollow_sides, 1,
            "4.1 blind shaft must mark S8BreakIntoHollow on exactly 1 side, got {:?}",
            s1.1
        );

        // 4.2 4×4 hole from y = 4 to y = 8 behind edge.
        let s2 = run_case("hole4x4_square", Frame::WORLD, 1);
        let t2 = run_case("hole4x4_turned", turned, 1);
        assert_eq!(
            (s2.1, s2.2, s2.3.clone()),
            (t2.1, t2.2, t2.3.clone()),
            "4.2 4x4 hole square vs turned mismatch!\nsquare={s2:?}\nturned={t2:?}"
        );
        assert!(
            s2.1.iter().all(|fd| fd.foot == StripFootRule::S1Plain)
                && s2
                    .1
                    .iter()
                    .any(|fd| fd.obstacle == ObstacleRule::S8TrimHoleMouth),
            "4.2 4x4 hole expected S1Plain + S8TrimHoleMouth, got {s2:?}"
        );

        // 4.3 4×2 pocket, 1 deep, y in [1.5, 3.5] behind edge.
        let s3 = run_case("pocket4x2_square", Frame::WORLD, 2);
        let t3 = run_case("pocket4x2_turned", turned, 2);
        assert_eq!(
            (s3.1, s3.2, s3.3.clone()),
            (t3.1, t3.2, t3.3.clone()),
            "4.3 4x2 pocket square vs turned mismatch!\nsquare={s3:?}\nturned={t3:?}"
        );
        assert!(
            s3.1.iter().all(|fd| fd.foot == StripFootRule::S1Plain)
                && s3
                    .1
                    .iter()
                    .any(|fd| fd.obstacle == ObstacleRule::S8KeepHoleWhole),
            "4.3 4x2 pocket expected S1Plain + S8KeepHoleWhole, got {s3:?}"
        );

        // Also test 100×40×10 plate (exact + nurbs_twin) for 4×4 hole (4..8) & 4×2 1-deep pocket (1.5..3.5).
        let run_plate10 = |label: &str, frame: Frame, is_hole: bool, as_nurbs: bool| {
            let to_world = |lx: f64, ly: f64, lz: f64| -> Point3 {
                frame.origin()
                    + frame.x().as_vec() * lx
                    + frame.y().as_vec() * ly
                    + frame.z().as_vec() * lz
            };
            let local_frame = |lx: f64, ly: f64, lz: f64| -> Frame {
                Frame::from_axes(to_world(lx, ly, lz), frame.x().as_vec(), frame.z().as_vec())
                    .unwrap()
            };
            let exact = run_cx(|cx| {
                let plate = block(
                    &frame,
                    [
                        Length::from_mm(100.0),
                        Length::from_mm(40.0),
                        Length::from_mm(10.0),
                    ],
                    cx,
                )
                .unwrap()
                .body;
                let tool = if is_hole {
                    block(
                        &local_frame(48.0, 4.0, -1.0),
                        [
                            Length::from_mm(4.0),
                            Length::from_mm(4.0),
                            Length::from_mm(12.0),
                        ],
                        cx,
                    )
                    .unwrap()
                    .body
                } else {
                    block(
                        &local_frame(48.0, 1.5, 9.0),
                        [
                            Length::from_mm(4.0),
                            Length::from_mm(2.0),
                            Length::from_mm(2.0),
                        ],
                        cx,
                    )
                    .unwrap()
                    .body
                };
                boolean(&plate, &tool, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let body = if as_nurbs {
                scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body
            } else {
                exact
            };
            let front_mid = to_world(50.0, 0.0, 10.0);
            let front_edge = body
                .edges()
                .find(|e| e.middle().is_some_and(|m| (m - front_mid).length() < 0.2))
                .unwrap()
                .id();
            let (facts, plan) = run_cx(|cx| {
                plan_blend_rules(
                    &body,
                    &[BlendAsk {
                        edges: vec![front_edge],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                    &BlendOptions::default(),
                    &CpuSpatialOracle,
                    cx,
                )
                .unwrap()
            });
            let mut sorted_feet = plan.edge_decisions[0].feet;
            sorted_feet.sort();
            (
                label.to_string(),
                sorted_feet,
                plan.edge_decisions[0].pair_rule,
                plan.dispatch,
                facts.edges[0].undecided_reasons.clone(),
                facts.refined.undecided.clone(),
            )
        };

        for (is_hole, name, expected_obs) in [
            (true, "hole4x4_p10", ObstacleRule::S8TrimHoleMouth),
            (false, "pocket4x2_p10", ObstacleRule::S8KeepHoleWhole),
        ] {
            for as_nurbs in [false, true] {
                let tag = if as_nurbs { "nurbs" } else { "exact" };
                let sq = run_plate10(&format!("{name}_{tag}_sq"), Frame::WORLD, is_hole, as_nurbs);
                let tr = run_plate10(&format!("{name}_{tag}_tr"), turned, is_hole, as_nurbs);
                assert_eq!(
                    (sq.1, sq.2, sq.3.clone()),
                    (tr.1, tr.2, tr.3.clone()),
                    "{name}_{tag} square vs turned mismatch!\nsquare={sq:?}\nturned={tr:?}"
                );
                assert!(
                    sq.1.iter().all(|fd| fd.foot == StripFootRule::S1Plain)
                        && sq.1.iter().any(|fd| fd.obstacle == expected_obs),
                    "{name}_{tag} expected S1Plain + {expected_obs:?} (not NoPathUndecided), got sq={sq:?}"
                );
            }
        }
    }
}
