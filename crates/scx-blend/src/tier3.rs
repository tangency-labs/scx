// Written for solidcorex. Apache-2.0.
//! Tier-3 Spatial & Offset-Medial Overflow Planner for `scx-blend` (Milestones 1–3).
//!
//! Operates in a two-gear flow (`D2`) alongside `trace.rs`, `room.rs`, and `insert.rs`:
//! - **Gear 1 (Fast Path):** Lightweight `BoxTree` + boundary-margin + curvature pre-check
//!   ([`check_gear1`]). When clean (`Gear1Verdict::Clear`), Tier 3 is skipped completely,
//!   leaving standard mechanical fast paths untouched.
//! - **Gear 2 (Tier-3 Spatial Overflow Planner):** Builds a flat `#[repr(C)]`
//!   [`scx_algo::spatial::SpatialBandSnapshot`] within `~2.5 * max(R_eff)`, dispatches to
//!   any pluggable [`SpatialSiteOracle`] (default: [`CpuSpatialOracle`]; future:
//!   `GpuConservativeOracle` in `scx-blend-gpu`), passes results through the canonical
//!   `(site_a, site_b, morton)` sort barrier ([`canonicalize_candidates`]), refines exact
//!   `f64` contact events on true `scx_surface::Surface` geometry, and executes:
//!   1. Smooth ($G^1$) multi-sliver absorption (`WarningKind::SmoothSliverConsumed`)
//!   2. D190 (`< Document::resolution()`) zero-width face collapse
//!      (`WarningKind::FaceCollapsedToBoundary`)
//!   3. Mode B sharp cliff-edge hold-lines (`WarningKind::ClampedAtCliffEdge`; see
//!      [`hold_line`] for the Q5 Option B pre-merge promotion note)
//!   4. Swallowtail curvature-fold pruning
//!   5. Head-on colliding selected blends across narrow ribs via `scx-ssi` / `scx-boolean`
//!      (`WarningKind::CollidingBlendsMergedAtRidge`)
//!
//! Standard [`crate::blend`] and [`crate::blend_with`] remain pure deterministic functions
//! with zero ambient state. Callers opting into a custom oracle or explicit Tier-3 mode use
//! [`blend_with_oracle`] or [`blend_with_options_and_oracle`] (`D10`).

pub mod footprint;
pub mod foreign;
pub mod gear1;
pub mod hold_line;
pub mod refine;
pub mod rib_ridge;
pub mod sliver;
pub mod snapshot;
pub mod swallowtail;

pub use footprint::{FootprintRange, evaluate_edge_law, section_flare_factor, setback_for_radius};
pub use gear1::{
    Gear1Flag, Gear1Verdict, SMOOTH_G1_ANGLE_RAD, SelectedEdgeInfo, check_gear1,
    collect_selected_edges,
};
pub use refine::{
    CliffHoldLineEvent, CollapsedFaceEvent, CollidingRibEvent, ForeignObstructionEvent,
    HoldLineStation, RefinedPlan, SmoothSliverEvent, SwallowtailEvent, refine_candidates,
};
pub use snapshot::{SiteEntity, SmoothGroup, Tier3Scene, build_tier3_scene};
pub use swallowtail::{
    EnvelopeStation, FoldInterval, detect_envelope_folds, prune_folded_stations,
};

use scx_algo::spatial::{
    CandidateSitePair, CpuSpatialOracle, OracleQuery, SpatialError, SpatialSiteOracle,
    canonicalize_candidates,
};
use scx_brep::{Brep, op::Cx};

use crate::{BlendAsk, BlendOptions, Blended, InsertError, blend_with};

/// Execution policy selecting how the Tier-3 spatial planner interacts with the core
/// `scx-blend` pipeline (`D2`, Q4 comparison mode).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum SpatialPolicy {
    /// Two-gear execution (`D2`): run Gear 1; skip Tier 3 when `Gear1Verdict::Clear`;
    /// escalate to Tier 3 on flagged neighborhoods and fall back to the core blend pipeline
    /// for standard corners/runs.
    #[default]
    AutoTwoGear,
    /// Run the Tier-3 spatial planner rules directly on flagged neighborhoods (prioritizing
    /// Tier-3 Mode B hold-lines, `scx-ssi` colliding-rib ridge merges, multi-sliver
    /// absorption, and swallowtail pruning over legacy planar special cases) so differences
    /// between the new planner and legacy routes can be measured directly (Q4).
    Tier3First,
    /// Bypass Tier 3 completely (pure legacy `blend_with` baseline for A/B comparison).
    LegacyOnly,
}

/// Read-only diagnostic report returned by [`diagnose_tier3`].
#[derive(Debug, Clone)]
pub struct Tier3Diagnosis {
    /// Outcome of the lightweight Gear-1 fast-path pre-check.
    pub gear1: Gear1Verdict,
    /// Narrow-band flat `SoA` scene snapshot built when Gear 1 escalates (or when forced).
    pub scene: Option<Tier3Scene>,
    /// Canonicalized candidate pairs returned by the [`SpatialSiteOracle`].
    pub candidates: Vec<CandidateSitePair>,
    /// Refined exact `f64` overflow/collision events.
    pub refined: RefinedPlan,
}

/// Blend `asks` on `body` using a caller-supplied [`SpatialSiteOracle`] and default
/// [`BlendOptions`] under [`SpatialPolicy::AutoTwoGear`] (`D10`).
///
/// # Errors
///
/// Returns [`InsertError`] on invalid input, unrecoverable geometry, exhausted budget,
/// or cancellation.
pub fn blend_with_oracle(
    body: &Brep,
    asks: &[BlendAsk],
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    blend_with_options_and_oracle(
        body,
        asks,
        &BlendOptions::default(),
        SpatialPolicy::AutoTwoGear,
        oracle,
        cx,
    )
}

/// Blend `asks` on `body` with explicit [`BlendOptions`], [`SpatialPolicy`], and a
/// pluggable [`SpatialSiteOracle`] (`D2`, `D10`).
///
/// # Errors
///
/// Returns [`InsertError`] on invalid input, unrecoverable geometry, exhausted budget,
/// or cancellation.
pub fn blend_with_options_and_oracle(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    policy: SpatialPolicy,
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(InsertError::OtherDocument);
    }
    if matches!(policy, SpatialPolicy::LegacyOnly) || asks.is_empty() {
        return blend_with(body, asks, opts, cx);
    }

    // Gear 1: microsecond BoxTree + boundary-margin + curvature pre-check.
    let gear1 = check_gear1(body, asks, cx.stop)?;
    let (edges, flags) = match gear1 {
        Gear1Verdict::Clear => {
            // Clean mechanical edges skip Tier 3 completely (D2).
            return blend_with(body, asks, opts, cx);
        }
        Gear1Verdict::Escalate { edges, flags } => (edges, flags),
    };

    // Gear 2: build flat #[repr(C)] SoA snapshot -> oracle -> canonical sort barrier -> exact refinement.
    let scene = build_tier3_scene(body, &edges, cx.stop)?;
    let mut budget = cx.budget();
    let mut candidates = run_oracle(&scene, oracle, &mut budget, cx.stop)?;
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
    let spent = budget.used();
    let res = body.resolution().zone().mm();

    match policy {
        SpatialPolicy::Tier3First => {
            execute_tier3_events(body, asks, opts, &refined, res, true, cx)
        }
        SpatialPolicy::AutoTwoGear => {
            // Under AutoTwoGear, execute Tier-3 directly for events where Tier-3 provides
            // explicit new rules (smooth multi-slivers, colliding ribs, Mode B hold-lines,
            // swallowtail pruning) or when the core fast path refuses; always annotate
            // D190 collapsed faces.
            if let Some(mut made) =
                try_execute_tier3_handlers(body, asks, opts, &refined, res, false, cx)?
            {
                made.done.report.work = made.done.report.work.saturating_add(spent);
                return Ok(made);
            }
            let mut base = blend_with(body, asks, opts, cx)?;
            sliver::annotate_collapsed_faces(&mut base, &refined.collapsed_faces, res);
            base.done.report.work = base.done.report.work.saturating_add(spent);
            Ok(base)
        }
        SpatialPolicy::LegacyOnly => blend_with(body, asks, opts, cx),
    }
}

/// Run the read-only Tier-3 diagnostic pipeline (Gear 1 -> Snapshot -> Oracle -> Exact
/// Refinement) without modifying the body.
///
/// Useful for inspecting broadphase pruning, testing oracle determinism, and comparing
/// Tier-3 classification against legacy routes.
///
/// # Errors
///
/// Returns [`InsertError::Exhausted`] or [`InsertError::Stopped`] if the budget runs out
/// or cancellation is requested.
pub fn diagnose_tier3(
    body: &Brep,
    asks: &[BlendAsk],
    oracle: &dyn SpatialSiteOracle,
    cx: &mut Cx<'_>,
) -> Result<Tier3Diagnosis, InsertError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(InsertError::OtherDocument);
    }
    let gear1 = check_gear1(body, asks, cx.stop)?;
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

    let scene = build_tier3_scene(body, &edges, cx.stop)?;
    let mut budget = cx.budget();
    let mut candidates = run_oracle(&scene, oracle, &mut budget, cx.stop)?;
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
}

/// Convenience helper invoking [`blend_with_oracle`] with the default [`CpuSpatialOracle`].
///
/// # Errors
///
/// As [`blend_with_oracle`].
pub fn blend_tier3(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    policy: SpatialPolicy,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    blend_with_options_and_oracle(body, asks, opts, policy, &CpuSpatialOracle, cx)
}

fn run_oracle(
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
            SpatialError::InvalidSnapshot | _ => InsertError::OtherDocument,
        })
}

fn execute_tier3_events(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    refined: &RefinedPlan,
    res: f64,
    prefer_tier3_foreign: bool,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if let Some(made) =
        try_execute_tier3_handlers(body, asks, opts, refined, res, prefer_tier3_foreign, cx)?
    {
        return Ok(made);
    }
    let mut base = blend_with(body, asks, opts, cx)?;
    sliver::annotate_collapsed_faces(&mut base, &refined.collapsed_faces, res);
    Ok(base)
}

fn try_execute_tier3_handlers(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    refined: &RefinedPlan,
    res: f64,
    prefer_tier3_foreign: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    // 1. Multi-face Smooth G1 sliver absorption (Milestone 1, D4 Option A1).
    if !refined.smooth_slivers.is_empty()
        && let Some(mut made) =
            sliver::absorb_smooth_slivers(body, asks, opts, &refined.smooth_slivers, cx)?
    {
        sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
        return Ok(Some(made));
    }

    // 2. Head-on colliding selected blends across narrow ribs (Milestone 3, D6).
    if let Some(rib) = refined.colliding_ribs.first()
        && let Some(mut made) = rib_ridge::build_colliding_rib_ridge(body, asks, opts, rib, cx)?
    {
        sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
        return Ok(Some(made));
    }

    // 3. Mode B sharp cliff-edge hold-line procedural blends (Milestone 2, D4):
    // handles open single edges, closed periodic curved rings, and multi-edge cliff corners
    // whenever EdgeOverflow::KeepEdges is active and every asked edge has a confirmed cliff event.
    // Concave cliff edges (such as a rising step wall foot) only clamp under WallFoot::Stop;
    // under WallFoot::CutUnder the blend cuts underneath the riser instead.
    let active_cliffs: Vec<CliffHoldLineEvent> = refined
        .cliff_hold_lines
        .iter()
        .filter(|c| c.cliff_edge_is_convex || matches!(opts.wall_foot, crate::WallFoot::Stop))
        .cloned()
        .collect();
    if matches!(opts.edge_overflow, crate::EdgeOverflow::KeepEdges)
        && !active_cliffs.is_empty()
        && all_asked_edges_have_cliffs(asks, &active_cliffs)
        && let Some(made) = hold_line::build_cliff_hold_line_blends(body, asks, &active_cliffs, cx)?
    {
        return Ok(Some(made));
    }

    // 4. Non-local foreign wall/boss obstruction stop & cut-under handler (Tier3First).
    if prefer_tier3_foreign
        && !refined.foreign_obstructions.is_empty()
        && let Some(mut made) = foreign::build_foreign_obstruction_blend(
            body,
            asks,
            opts,
            &refined.foreign_obstructions,
            cx,
        )?
    {
        sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
        return Ok(Some(made));
    }

    // 5. Swallowtail curvature-fold pruning (Milestone 2).
    if !refined.swallowtails.is_empty()
        && let Some(mut made) =
            swallowtail::build_swallowtail_pruned(body, asks, opts, &refined.swallowtails, cx)?
    {
        sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
        return Ok(Some(made));
    }

    Ok(None)
}

fn all_asked_edges_have_cliffs(asks: &[BlendAsk], cliffs: &[CliffHoldLineEvent]) -> bool {
    let mut any = false;
    for ask in asks {
        if matches!(ask.size, crate::Size::Chamfer(_)) {
            return false;
        }
        for &eid in &ask.edges {
            any = true;
            if !cliffs.iter().any(|c| c.blend_edge == eid) {
                return false;
            }
        }
    }
    any
}
