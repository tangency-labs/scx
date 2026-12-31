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

pub mod boolean_fast;
pub mod concave_revolve;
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
    HoldLineStation, LowStepPairEvent, RefinedPlan, SmoothSliverEvent, SwallowtailEvent,
    refine_candidates,
};
pub use snapshot::{SiteEntity, SmoothGroup, Tier3Scene, build_tier3_scene};
pub use swallowtail::{
    EnvelopeStation, FoldInterval, detect_envelope_folds, prune_folded_stations,
};

use std::collections::BTreeSet;

use scx_algo::spatial::{
    CandidateSitePair, CpuSpatialOracle, OracleQuery, SpatialError, SpatialSiteOracle,
    canonicalize_candidates,
};
use scx_brep::{Brep, EdgeId, VertexId, op::Cx};

use crate::{BlendAsk, BlendOptions, Blended, InsertError, MadeFace, blend_with};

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
    /// absorption, foreign-wall stop/cut-under, concave boss/slot builders, and swallowtail
    /// pruning over legacy planar special cases) so differences between the new planner and
    /// legacy routes can be measured directly (Q4).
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

    crate::insert::with_normalized_request(body, asks, opts, cx, |body, asks, opts, cx| {
        // Explicit EndStyle::Square / EndStyle::RunOn / end_at requests have dedicated
        // end-placement semantics handled by `step_within`.
        if opts.ends.stops() || !opts.end_at.is_empty() {
            return Ok((blend_with(body, asks, opts, cx)?, true));
        }

        // Gear 1: microsecond BoxTree + boundary-margin + curvature pre-check (with Scratch::memo).
        let (gear1, aabb_isolated) = gear1::check_gear1_cached(body, asks, cx)?;
        let (edges, flags) = match gear1 {
            Gear1Verdict::Clear => {
                // Clean mechanical edges skip Tier 3 AND legacy speculative overflow/boss probes (D2).
                return crate::insert::blend_with_gear1_clear(body, asks, opts, aabb_isolated, cx);
            }
            Gear1Verdict::Escalate { edges, flags } => (edges, flags),
        };

        // Fast analytic concave paths (axisymmetric boss feet over split lines/overhanging edges,
        // collinear slot/pocket bridges, and floor hole/bored-pin blends) run directly before
        // building a full Gear-2 BVH snapshot.
        if matches!(
            policy,
            SpatialPolicy::Tier3First | SpatialPolicy::AutoTwoGear
        ) {
            if let Some(made) = concave_revolve::try_build_concave_boss_revolve(body, asks, cx)? {
                return Ok((made, false));
            }
            if let Some(made) = concave_revolve::try_build_collinear_slot_bridge(body, asks, cx)? {
                return Ok((made, false));
            }
        }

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
                let (mut made, already_reported) =
                    execute_tier3_events(body, asks, opts, &refined, res, true, cx)?;
                made.done.report.work = made.done.report.work.saturating_add(spent);
                Ok((made, already_reported))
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
                    return Ok((made, false));
                }
                let mut base = blend_with(body, asks, opts, cx)?;
                sliver::annotate_collapsed_faces(&mut base, &refined.collapsed_faces, res);
                base.done.report.work = base.done.report.work.saturating_add(spent);
                Ok((base, true))
            }
            SpatialPolicy::LegacyOnly => Ok((blend_with(body, asks, opts, cx)?, true)),
        }
    })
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
) -> Result<(Blended, bool), InsertError> {
    if let Some(made) =
        try_execute_tier3_handlers(body, asks, opts, refined, res, prefer_tier3_foreign, cx)?
    {
        return Ok((made, false));
    }
    let mut base = blend_with(body, asks, opts, cx)?;
    sliver::annotate_collapsed_faces(&mut base, &refined.collapsed_faces, res);
    Ok((base, true))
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

    // 2. Head-on colliding selected blends across narrow ribs and multi-rib networks (Milestone 3 / Wave 2, D6).
    if !refined.colliding_ribs.is_empty()
        && let Some(mut made) =
            rib_ridge::build_colliding_rib_network(body, asks, opts, &refined.colliding_ribs, cx)?
    {
        sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
        return Ok(Some(made));
    }

    // 2b. Opposite-convexity colliding low-step pairs (convex top + concave foot S-curve join).
    if !refined.low_step_pairs.is_empty()
        && let Some(mut made) =
            rib_ridge::build_low_step_pairs(body, asks, opts, &refined.low_step_pairs, cx)?
    {
        sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
        return Ok(Some(made));
    }

    // 3. Mode B sharp cliff-edge hold-line, RollPast, and WallFoot::CutUnder procedural blends:
    // handles open edges, closed periodic rings, multi-edge cliff corners, chamfers, and
    // disjoint/vertex-sharing mixed requests.
    let active_cliffs: Vec<CliffHoldLineEvent> = refined.cliff_hold_lines.clone();
    let roll_past_ok = !matches!(opts.edge_overflow, crate::EdgeOverflow::RollPast)
        || !cliff_events_share_vertex(body, &active_cliffs);
    if matches!(
        opts.edge_overflow,
        crate::EdgeOverflow::KeepEdges | crate::EdgeOverflow::RollPast
    ) && !active_cliffs.is_empty()
        && roll_past_ok
    {
        if all_asked_edges_have_cliffs(asks, &active_cliffs) {
            if let Some(made) = hold_line::build_cliff_hold_line_blends_with_options(
                body,
                asks,
                opts,
                &active_cliffs,
                cx,
            )? {
                return Ok(Some(made));
            }
        } else if let Some(made) = try_mixed_disjoint_cliffs(body, asks, opts, &active_cliffs, cx)?
        {
            return Ok(Some(made));
        }
    }

    // 4. Non-local foreign wall/boss obstruction stop & cut-under handler (Tier3First),
    // including disjoint mixed requests (foreign-obstructed edges + clean edges).
    if prefer_tier3_foreign && !refined.foreign_obstructions.is_empty() {
        if let Some(mut made) = foreign::build_foreign_obstruction_blend(
            body,
            asks,
            opts,
            &refined.foreign_obstructions,
            cx,
        )? {
            sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
            return Ok(Some(made));
        }
        if let Some(mut made) =
            try_mixed_disjoint_foreign(body, asks, opts, &refined.foreign_obstructions, cx)?
        {
            sliver::annotate_collapsed_faces(&mut made, &refined.collapsed_faces, res);
            return Ok(Some(made));
        }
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
        for &eid in &ask.edges {
            any = true;
            if !cliffs.iter().any(|c| c.blend_edge == eid) {
                return false;
            }
        }
    }
    any
}

/// Partition `asks` into cliff-handled edges and remaining edges (both vertex-disjoint cases like
/// `low_step_edges` and vertex-sharing mixed corners under `EdgeOverflow::KeepEdges`), run Tier-3
/// on the cliff subset first, remap surviving remaining edges (and any chamfer reference faces),
/// then run the remaining edges on the updated body and compose `Changes`, `Report`, and
/// `MadeFace`.
fn try_mixed_disjoint_cliffs(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cliffs: &[CliffHoldLineEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let cliff_edges: BTreeSet<EdgeId> = cliffs.iter().map(|c| c.blend_edge).collect();
    let (tier3_asks, rem_asks, rem_orig_idx) = split_asks_by_edge_set(asks, &cliff_edges);
    if tier3_asks.is_empty() || rem_asks.is_empty() {
        return Ok(None);
    }
    let rem_edges: BTreeSet<EdgeId> = rem_asks
        .iter()
        .flat_map(|a| a.edges.iter().copied())
        .collect();
    let shares_vertex = edge_sets_share_vertex(body, &cliff_edges, &rem_edges);
    // Under RollPast, simultaneous 3-way vertex corners stay on the native corner engine.
    // Under KeepEdges (Mode B cliff hold-lines), sequential cliff-first then remaining-edges
    // rolls the remaining edges cleanly onto the newly created cliff blend face.
    if shares_vertex && !matches!(opts.edge_overflow, crate::EdgeOverflow::KeepEdges) {
        return Ok(None);
    }
    // Remap each cliff event's `ask_index` to match `tier3_asks`.
    let mut mapped_cliffs = Vec::with_capacity(cliffs.len());
    for c in cliffs {
        if let Some((new_idx, _)) = tier3_asks
            .iter()
            .enumerate()
            .find(|(_, a)| a.edges.contains(&c.blend_edge))
        {
            let mut copy = c.clone();
            copy.ask_index = new_idx;
            mapped_cliffs.push(copy);
        }
    }
    let Some(step1) = hold_line::build_cliff_hold_line_blends_with_options(
        body,
        &tier3_asks,
        opts,
        &mapped_cliffs,
        cx,
    )?
    else {
        return Ok(None);
    };
    compose_with_remaining_asks(
        step1,
        asks,
        &rem_asks,
        &rem_orig_idx,
        opts,
        shares_vertex,
        cx,
    )
}

/// Partition `asks` into foreign-obstructed edges and remaining edges (both vertex-disjoint and
/// vertex-sharing mixed corners with safe fallback), run Tier-3 foreign handler on the obstructed
/// subset first, then run remaining edges and compose.
fn try_mixed_disjoint_foreign(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    events: &[ForeignObstructionEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let obs_edges: BTreeSet<EdgeId> = events.iter().map(|e| e.blend_edge).collect();
    let (tier3_asks, rem_asks, rem_orig_idx) = split_asks_by_edge_set(asks, &obs_edges);
    if tier3_asks.is_empty() || rem_asks.is_empty() {
        return Ok(None);
    }
    let rem_edges: BTreeSet<EdgeId> = rem_asks
        .iter()
        .flat_map(|a| a.edges.iter().copied())
        .collect();
    let shares_vertex = edge_sets_share_vertex(body, &obs_edges, &rem_edges);
    let Some(step1) =
        foreign::build_foreign_obstruction_blend(body, &tier3_asks, opts, events, cx)?
    else {
        return Ok(None);
    };
    compose_with_remaining_asks(
        step1,
        asks,
        &rem_asks,
        &rem_orig_idx,
        opts,
        shares_vertex,
        cx,
    )
}

fn split_asks_by_edge_set(
    asks: &[BlendAsk],
    selected: &BTreeSet<EdgeId>,
) -> (Vec<BlendAsk>, Vec<BlendAsk>, Vec<usize>) {
    let mut in_set = Vec::new();
    let mut out_set = Vec::new();
    let mut out_orig = Vec::new();
    for (idx, ask) in asks.iter().enumerate() {
        let mut a_in = Vec::new();
        let mut a_out = Vec::new();
        for &e in &ask.edges {
            if selected.contains(&e) {
                a_in.push(e);
            } else {
                a_out.push(e);
            }
        }
        if !a_in.is_empty() {
            in_set.push(BlendAsk {
                edges: a_in,
                size: ask.size.clone(),
                section: ask.section,
            });
        }
        if !a_out.is_empty() {
            out_set.push(BlendAsk {
                edges: a_out,
                size: ask.size.clone(),
                section: ask.section,
            });
            out_orig.push(idx);
        }
    }
    (in_set, out_set, out_orig)
}

fn cliff_events_share_vertex(body: &Brep, cliffs: &[CliffHoldLineEvent]) -> bool {
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    for c in cliffs {
        if let Some(ev) = body.edge(c.blend_edge) {
            for v in ev.ends() {
                if !seen.insert(v) {
                    return true;
                }
            }
        }
    }
    false
}

fn edge_sets_share_vertex(body: &Brep, set_a: &BTreeSet<EdgeId>, set_b: &BTreeSet<EdgeId>) -> bool {
    let mut verts_a: BTreeSet<VertexId> = BTreeSet::new();
    for &e in set_a {
        if let Some(ev) = body.edge(e) {
            for v in ev.ends() {
                verts_a.insert(v);
            }
        }
    }
    for &e in set_b {
        if let Some(ev) = body.edge(e)
            && ev.ends().into_iter().any(|v| verts_a.contains(&v))
        {
            return true;
        }
    }
    false
}

fn remap_size_faces(size: &crate::Size, step1: &Blended) -> Option<crate::Size> {
    let map_face = |fid| {
        step1
            .done
            .changes
            .faces
            .kept(fid)
            .into_iter()
            .find(|&f| step1.done.body.face(f).is_some())
    };
    match size {
        crate::Size::Chamfer(crate::Chamfer::Distances {
            first,
            second,
            along,
        }) => Some(crate::Size::Chamfer(crate::Chamfer::Distances {
            first: *first,
            second: *second,
            along: map_face(*along)?,
        })),
        crate::Size::Chamfer(crate::Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) => Some(crate::Size::Chamfer(crate::Chamfer::DistanceAngle {
            distance: *distance,
            angle: *angle,
            along: map_face(*along)?,
        })),
        other => Some(other.clone()),
    }
}

fn compose_with_remaining_asks(
    step1: Blended,
    orig_asks: &[BlendAsk],
    rem_asks: &[BlendAsk],
    rem_orig_idx: &[usize],
    opts: &BlendOptions,
    allow_fallback_on_step2_err: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mut remapped = Vec::with_capacity(rem_asks.len());
    for ask in rem_asks {
        let mut new_edges = Vec::with_capacity(ask.edges.len());
        for &old_e in &ask.edges {
            let kept = step1.done.changes.edges.kept(old_e);
            let live: Vec<EdgeId> = kept
                .into_iter()
                .filter(|&eid| step1.done.body.edge(eid).is_some())
                .collect();
            if live.is_empty() {
                return Ok(None);
            }
            new_edges.extend(live);
        }
        let Some(mapped_size) = remap_size_faces(&ask.size, &step1) else {
            return Ok(None);
        };
        remapped.push(BlendAsk {
            edges: new_edges,
            size: mapped_size,
            section: ask.section,
        });
    }

    let step2 =
        match crate::insert::blend_with_gear1_clear(&step1.done.body, &remapped, opts, false, cx) {
            Ok((b, _)) => b,
            Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
            Err(_) if allow_fallback_on_step2_err => return Ok(None),
            Err(e) => return Err(e),
        };
    let changes = step1
        .done
        .changes
        .then(step2.done.changes.clone(), &step2.done.body, |o| o);
    let mut report = step1.done.report.then(step2.done.report);
    sliver::canonicalize_warnings(&mut report.warnings);

    // Remap step1 made faces onto step2's final body and restore original ask indices.
    let mut made: Vec<MadeFace> = Vec::new();
    for m in step1.made {
        let orig_ask = orig_asks
            .iter()
            .position(|a| a.edges.contains(&m.edge))
            .unwrap_or(m.ask);
        for new_f in step2.done.changes.faces.kept(m.face) {
            if step2.done.body.face(new_f).is_some() {
                made.push(MadeFace {
                    face: new_f,
                    edge: m.edge,
                    chain: m.chain,
                    ask: orig_ask,
                    blend: m.blend.clone(),
                });
            }
        }
    }
    for mut m in step2.made {
        if let Some(&orig_idx) = rem_orig_idx.get(m.ask) {
            m.ask = orig_idx;
        }
        made.push(m);
    }

    let done = scx_brep::op::Done::new(step2.done.body, changes, report);
    Ok(Some(Blended::new(done, made, step2.corners)))
}

/// Incrementally verify a Tier-3 blended body `out` against its input `base` via
/// [`scx_check::contract_since`].
///
/// When `base` already carries a contract proof under `contacts` ([`Brep::contract_proof`]),
/// only faces, edges, and shell volume deltas touched by the blend are re-verified; otherwise
/// falls back transparently to a full [`scx_check::contract`] proof.
///
/// # Errors
///
/// Returns [`scx_check::ContractError`] if any contract check fails or the budget runs out.
pub fn verify_tier3_incremental(
    base: &Brep,
    out: &Brep,
    contacts: scx_check::Contacts,
    cx: &mut Cx<'_>,
) -> Result<scx_check::Proved, scx_check::ContractError> {
    scx_check::contract_since(out, base, cx, contacts)
}
