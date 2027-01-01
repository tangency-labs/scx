// Written for solidcorex. Apache-2.0.
//! Read-only Tier-3 spatial search and overflow diagnosis for `scx-blend`.
//!
//! Runs the deterministic, device-independent spatial discovery pipeline without mutating
//! the body or changing default [`crate::blend_with`] routing:
//!
//! 1. **Gear 1 ([`gear1`]):** Microsecond `BoxTree` + boundary-margin + curvature pre-check.
//!    Clean mechanical edges answer [`Gear1Verdict::Clear`] immediately.
//! 2. **Flat `SoA` Snapshot ([`snapshot`]):** Builds a narrow-band `#[repr(C)]`
//!    [`scx_algo::spatial::SpatialBandSnapshot`] with mathematically certified NURBS Bézier
//!    control-net convex-hull bounds and per-loop budget/cancellation checks.
//! 3. **Spatial Site Oracle (`scx_algo::spatial::SpatialSiteOracle`):** Queries candidate
//!    `(edge, face)` and `(edge, edge)` pairs via any CPU, caller-supplied `Executor`, or opt-in
//!    GPU (`scx-spatial-gpu`) backend, followed by [`canonicalize_candidates`] for bit-for-bit
//!    backend-independent determinism.
//! 4. **Exact Refinement ([`refine`]):** Classifies canonical candidates into exact
//!    [`RefinedPlan`] events (`smooth_slivers`, `cliff_hold_lines`, `swallowtails`,
//!    `foreign_obstructions`, `colliding_ribs`, `low_step_pairs`, `collapsed_faces`).

pub mod footprint;
pub mod gear1;
pub mod refine;
pub mod snapshot;

use scx_algo::spatial::{
    CandidateSitePair, CpuSpatialOracle, OracleQuery, SpatialError, SpatialSiteOracle,
    canonicalize_candidates,
};
use scx_brep::Brep;
use scx_brep::op::Cx;

use crate::{BlendAsk, BlendOptions, Blended, InsertError, blend_with};

pub use footprint::FootprintRange;
pub use gear1::{
    EdgeEndExtension, Gear1Flag, Gear1Verdict, SelectedEdgeInfo, SingleEndExtension, UnreadReason,
    check_gear1,
};
pub use refine::{
    CliffHoldLineEvent, CollapsedFaceEvent, CollidingRibEvent, ForeignObstructionEvent,
    FullRoundTouchEvent, HoldLineStation, LowStepPairEvent, PlanVerdict, RefinedPlan,
    SmoothSliverEvent, SwallowtailEvent, UndecidedEvent, UndecidedReason, UnreadFact,
    UnsolvedCliffEvent, UnsolvedCliffReason, refine_candidates,
};
pub use snapshot::{SmoothStep, Tier3Scene, build_tier3_scene};

/// Policy controlling whether a blend uses the rule-based spatial planner or the legacy core path.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SpatialPolicy {
    /// Run the single-pass rule-based planner (`NormalForm -> Reader -> Rules -> StateMachine`).
    #[default]
    RuleBased,
    /// Skip spatial diagnosis and route directly to [`blend_with`].
    LegacyOnly,
}

/// Full diagnostic trace of one read-only Tier-3 spatial search pass.
#[derive(Debug, Clone)]
pub struct Tier3Diagnosis {
    /// Gear-1 fast-path verdict (`Clear` skips snapshot + oracle).
    pub gear1: Gear1Verdict,
    /// Built `SoA` scene snapshot (`None` when Gear 1 cleared the model).
    pub scene: Option<Tier3Scene>,
    /// Canonicalized broadphase candidate site pairs returned by the oracle.
    pub candidates: Vec<CandidateSitePair>,
    /// Exact refined overflow/interference plan.
    pub refined: RefinedPlan,
}

/// Run the read-only Tier-3 spatial search and diagnosis pipeline
/// (Gear 1 -> Certified `SoA` Snapshot -> Oracle -> Canonical Sort Barrier -> Exact Refinement)
/// without modifying `body`.
///
/// A [`PlanVerdict::ProvedClear`] (or [`Gear1Verdict::Clear`]) outcome certifies only that the
/// edge-band spatial neighborhood is free of foreign obstacles, colliding strips, curvature folds,
/// and support overflows. It does not certify whether shared corner construction succeeds (e.g.
/// high-valence `blend_corner` or variable-radius `blend_via_setback`), nor does it check
/// minimum radius or model-resolution thresholds (`trace_size` / `blend_too_small`).
///
/// # Errors
///
/// Returns [`InsertError::OtherDocument`] if `body` and `cx.doc` resolutions differ,
/// [`InsertError::ExecutorIncomplete`] if a caller-supplied executor skipped wavefront items,
/// [`InsertError::InvalidSpatialSnapshot`] if snapshot validation failed, or
/// [`InsertError::Exhausted`] / [`InsertError::Stopped`] if budget runs out or cancellation is
/// requested.
pub fn diagnose_tier3(
    body: &Brep,
    asks: &[BlendAsk],
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<Tier3Diagnosis, InsertError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(InsertError::OtherDocument);
    }
    let mut budget = cx.budget();
    let res = (|| {
        let gear1 = check_gear1(body, asks, &mut budget, cx.stop)?;
        let (edges, flags) = match &gear1 {
            Gear1Verdict::Clear => {
                return Ok(Tier3Diagnosis {
                    gear1,
                    scene: None,
                    candidates: Vec::new(),
                    refined: RefinedPlan::default(),
                });
            }
            Gear1Verdict::Escalate { edges, flags } => (edges.clone(), flags.clone()),
        };

        let scene = build_tier3_scene(body, &edges, &mut budget, cx.stop)?;
        let mut candidates = run_oracle_candidates(&scene, oracle, &mut budget, cx.stop)?;
        canonicalize_candidates(&mut candidates);
        let refined = refine_candidates(
            body,
            asks,
            &scene,
            &flags,
            &candidates,
            &mut budget,
            cx.stop,
        )?;

        Ok(Tier3Diagnosis {
            gear1,
            scene: Some(scene),
            candidates,
            refined,
        })
    })();
    cx.scratch.note_charged(budget.used());
    res
}

/// Blend `asks` on `body` using the default CPU spatial oracle under `policy`.
///
/// # Errors
///
/// Returns any [`InsertError`] reported by normalization, the read-only fact reader, the
/// rule-based planner, or the selected builder.
pub fn blend_tier3(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    policy: SpatialPolicy,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    match policy {
        SpatialPolicy::LegacyOnly => blend_with(body, asks, opts, cx),
        SpatialPolicy::RuleBased => {
            blend_with_options_and_oracle(body, asks, opts, &CpuSpatialOracle, cx)
        }
    }
}

/// Blend `asks` on `body` with default [`BlendOptions`] through the rule-based planner using
/// a caller-supplied [`SpatialSiteOracle`].
///
/// # Errors
///
/// Returns any [`InsertError`] reported by normalization, the read-only fact reader, the
/// rule-based planner, or the selected builder.
pub fn blend_with_oracle(
    body: &Brep,
    asks: &[BlendAsk],
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    blend_with_options_and_oracle(body, asks, &BlendOptions::default(), oracle, cx)
}

/// Blend `asks` on `body` with explicit [`BlendOptions`] through the single-pass rule-based
/// planner (`NormalForm -> Reader -> Rules -> StateMachine`) using a caller-supplied
/// [`SpatialSiteOracle`].
///
/// Uses [`crate::balance::route`] so normalization, fact reading, planning, and execution share
/// one budget and record total work once in both `report.work` and `cx.scratch` (including on
/// refusal). While [`blend_with`] owns non-refused execution, any [`crate::reader::ReaderError::Unread`]
/// passes through to [`blend_with`] rather than failing a request that [`blend_with`] may build
/// (callers inspecting facts via [`crate::read_blend_facts`] or [`crate::plan_blend_rules`]
/// still receive `Err(ReaderError::Unread(...))` directly).
///
/// # Errors
///
/// Returns any [`InsertError`] reported by normalization, the rule-based planner, or
/// [`blend_with`].
pub fn blend_with_options_and_oracle(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(InsertError::OtherDocument);
    }
    crate::balance::route(cx, |budget, cx| {
        let norm = crate::normal_form::normalize_on_budget(body, asks, opts, budget, cx)?;
        match crate::reader::read_facts_on_budget(&norm, oracle, budget, cx) {
            Ok(facts) => {
                let plan = crate::state_machine::plan_execution(&facts, norm.opts());
                crate::state_machine::execute_plan(norm, &plan, opts, budget, cx)
            }
            Err(crate::reader::ReaderError::Unread(_)) => {
                // Polish #1: while `blend_with` executes every non-refused request, pass unread
                // facts through so we never refuse a request that `blend_with` builds.
                let made = crate::balance::nested_blend(budget, cx, |cx| {
                    blend_with(norm.body(), norm.asks(), norm.opts(), cx)
                })?;
                norm.finish(made, opts, budget, cx)
            }
            Err(crate::reader::ReaderError::Insert(e)) => Err(*e),
        }
    })
}

pub(crate) fn run_oracle_candidates(
    scene: &Tier3Scene,
    oracle: &dyn SpatialSiteOracle,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Vec<CandidateSitePair>, InsertError> {
    let min_cell = (scene.snapshot.max_r_eff * 0.25).clamp(1.0e-2, 2.0);
    let query = OracleQuery {
        max_depth: 4,
        min_cell_size: min_cell,
        active_band_margin: scene.snapshot.max_r_eff * 0.5,
        max_frontier_cells: 32_768,
    };
    oracle
        .query_candidates(&scene.snapshot, &query, budget, stop)
        .map_err(|e| match e {
            SpatialError::Exhausted(ex) => InsertError::Exhausted(ex),
            SpatialError::FrontierLimit { .. } => {
                InsertError::Exhausted(scx_num::budget::Exhausted {
                    limit: budget.limit(),
                })
            }
            SpatialError::Stopped(_) => InsertError::Stopped,
            SpatialError::ExecutorIncomplete => InsertError::ExecutorIncomplete,
            SpatialError::InvalidSnapshot | _ => InsertError::InvalidSpatialSnapshot,
        })
}
