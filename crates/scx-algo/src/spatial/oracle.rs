// Written for solidcorex. Apache-2.0.
//! Pluggable spatial site oracle trait, canonical post-oracle sort barrier, and the
//! default deterministic pure-CPU level-order narrow-band octree oracle.

use core::fmt;
use core::sync::atomic::{AtomicU64, Ordering};
use scx_base::error::ErrorKind;
use scx_num::{
    budget::{Budget, Exhausted, Stop, Stopped},
    extent3d::Extent3d,
    interval::Ivl,
};

use super::{
    bvh::{
        accumulate_proxy_bvh_distances_capped, cell_overlaps_inflated_box,
        cell_to_analytic_distance,
    },
    types::{
        CandidateSitePair, OctreeCellKey, SiteMeta, SiteRole, SpatialBandSnapshot, f64_to_f32_down,
        f64_to_f32_up,
    },
};
use crate::executor::{Executor, Serial, map};

/// Parameters controlling narrow-band octree subdivision in a [`SpatialSiteOracle`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OracleQuery {
    /// Maximum octree subdivision depth (`0` = root only; capped at 16).
    pub max_depth: u32,
    /// Stop subdividing a cell once its edge length drops to or below `min_cell_size`.
    pub min_cell_size: f64,
    /// Extra world-space margin added around [`SpatialBandSnapshot::active_band_boxes`].
    pub active_band_margin: f64,
    /// Maximum number of active cells allowed in any single frontier level (prevents runaway memory).
    pub max_frontier_cells: usize,
}

impl Default for OracleQuery {
    fn default() -> Self {
        Self {
            max_depth: 5,
            min_cell_size: 1.0e-2,
            active_band_margin: 0.0,
            max_frontier_cells: 65_536,
        }
    }
}

/// Errors returned by a [`SpatialSiteOracle`] query.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SpatialError {
    /// The caller's work budget was exhausted before broadphase pruning finished.
    Exhausted(Exhausted),
    /// The caller's cancellation token was triggered.
    Stopped(Stopped),
    /// The supplied [`SpatialBandSnapshot`] had non-finite bounds or out-of-range indices.
    InvalidSnapshot,
    /// The active octree frontier exceeded [`OracleQuery::max_frontier_cells`].
    FrontierLimit {
        /// The level at which the frontier limit was reached.
        level: u32,
        /// The frontier limit configured in the query.
        limit: usize,
    },
    /// The caller-supplied [`Executor`] did not run every item in a wavefront level.
    ExecutorIncomplete,
}

impl SpatialError {
    /// Classify this error into `scx`'s five-kind error taxonomy.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(_) | Self::FrontierLimit { .. } => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
            Self::InvalidSnapshot => ErrorKind::Refused,
            Self::ExecutorIncomplete => ErrorKind::Defect,
        }
    }

    /// Stable machine-readable error name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Exhausted(_) => "spatial_exhausted",
            Self::Stopped(_) => "spatial_stopped",
            Self::InvalidSnapshot => "spatial_invalid_snapshot",
            Self::FrontierLimit { .. } => "spatial_frontier_limit",
            Self::ExecutorIncomplete => "spatial_executor_incomplete",
        }
    }
}

impl fmt::Display for SpatialError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exhausted(_) => f.write_str("spatial broadphase budget exhausted"),
            Self::Stopped(_) => f.write_str("spatial broadphase cancelled"),
            Self::InvalidSnapshot => f.write_str("invalid spatial band snapshot"),
            Self::FrontierLimit { level, limit } => {
                write!(
                    f,
                    "spatial octree frontier exceeded limit {limit} at level {level}"
                )
            }
            Self::ExecutorIncomplete => {
                f.write_str("spatial executor did not run every wavefront cell")
            }
        }
    }
}

impl std::error::Error for SpatialError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Exhausted(e) => Some(e),
            Self::Stopped(s) => Some(s),
            Self::InvalidSnapshot | Self::FrontierLimit { .. } | Self::ExecutorIncomplete => None,
        }
    }
}

impl From<Exhausted> for SpatialError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for SpatialError {
    fn from(s: Stopped) -> Self {
        Self::Stopped(s)
    }
}

/// Pluggable conservative broadphase oracle for Tier-3 spatial blend planning (`D10`).
///
/// The default pure-CPU implementation is [`CpuSpatialOracle`]. A future optional GPU
/// crate (`scx-blend-gpu`) can implement this trait over `#[repr(C)]` storage buffers
/// returning a conservative superset of candidate pairs in arbitrary GPU warp order;
/// callers pass every oracle result through [`canonicalize_candidates`] before running
/// exact `f64` Newton refinement so downstream geometry remains bit-identical.
pub trait SpatialSiteOracle: Sync {
    /// Query conservative candidate `(site_a, site_b, seed_box)` pairs from `snapshot`.
    ///
    /// # Errors
    ///
    /// Returns [`SpatialError::InvalidSnapshot`] if `snapshot` fails validation,
    /// [`SpatialError::Exhausted`] when `budget` runs out, or [`SpatialError::Stopped`]
    /// when `stop` is triggered.
    fn query_candidates(
        &self,
        snapshot: &SpatialBandSnapshot,
        query: &OracleQuery,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CandidateSitePair>, SpatialError>;
}

/// Canonical post-oracle sort and deduplication barrier (`§5.3` rule 4).
///
/// Normalizes every pair so `site_a <= site_b`, sorts strictly by
/// `(site_a, site_b, morton, box_center, half_extent)` using `f32::total_cmp`, and
/// deduplicates identical `(site_a, site_b, morton)` entries. This guarantees that
/// regardless of CPU thread count or future GPU warp scheduling order, downstream
/// exact `f64` refinement executes the exact same floating-point sequence.
pub fn canonicalize_candidates(candidates: &mut Vec<CandidateSitePair>) {
    for pair in candidates.iter_mut() {
        if pair.site_a > pair.site_b {
            core::mem::swap(&mut pair.site_a, &mut pair.site_b);
        }
    }
    candidates.sort_by(|a, b| {
        a.site_a
            .cmp(&b.site_a)
            .then_with(|| a.site_b.cmp(&b.site_b))
            .then_with(|| a.morton().cmp(&b.morton()))
            .then_with(|| a.half_extent.total_cmp(&b.half_extent))
            .then_with(|| a.box_center[0].total_cmp(&b.box_center[0]))
            .then_with(|| a.box_center[1].total_cmp(&b.box_center[1]))
            .then_with(|| a.box_center[2].total_cmp(&b.box_center[2]))
    });
    candidates
        .dedup_by(|a, b| a.site_a == b.site_a && a.site_b == b.site_b && a.morton() == b.morton());
}

/// Default deterministic pure-CPU broadphase oracle using level-order (breadth-first)
/// narrow-band octree refinement over flat analytic primitives and flat-BVH proxy triangles.
#[derive(Debug, Clone, Copy, Default)]
pub struct CpuSpatialOracle;

impl CpuSpatialOracle {
    /// Run the level-order narrow-band octree query using a caller-supplied [`Executor`].
    ///
    /// Results are bit-identical across [`Serial`] and any parallel [`Executor`].
    ///
    /// # Errors
    ///
    /// Returns [`SpatialError`] if `snapshot` is malformed, `budget` is exhausted,
    /// `stop` is triggered, or the frontier limit is exceeded.
    pub fn query_with_executor(
        &self,
        snapshot: &SpatialBandSnapshot,
        query: &OracleQuery,
        executor: &dyn Executor,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CandidateSitePair>, SpatialError> {
        if !snapshot.is_well_formed() {
            return Err(SpatialError::InvalidSnapshot);
        }
        stop.check()?;
        if snapshot.sites.len() < 2 {
            return Ok(Vec::new());
        }

        let max_depth = query.max_depth.min(16);
        let min_cell = query.min_cell_size.max(0.0);
        let band_margin = query.active_band_margin.max(0.0);

        let mut current_level: Vec<OctreeCellKey> = vec![OctreeCellKey::new(0, 0)];
        let mut emitted: Vec<CandidateSitePair> = Vec::new();

        for level in 0..=max_depth {
            stop.check()?;
            if current_level.is_empty() {
                break;
            }
            if current_level.len() > query.max_frontier_cells {
                return Err(SpatialError::FrontierLimit {
                    level,
                    limit: query.max_frontier_cells,
                });
            }

            let cell_count = u64::try_from(current_level.len()).unwrap_or(u64::MAX);
            // Check cell floor immediately, then enforce an incremental atomic cap across all
            // primitives, BVH nodes, triangles, and site pairs in this level so small budgets
            // terminate mid-level instead of completing the entire wavefront before failing.
            let remaining_before = budget.remaining();
            if cell_count > remaining_before {
                budget.charge(cell_count)?;
            }
            let level_spent = AtomicU64::new(0);

            let cell_size = snapshot.root_size / f64::from(1u32 << level.min(20));
            let is_leaf_level = level == max_depth || cell_size <= min_cell;

            let Some(outcomes) = map(executor, current_level.len(), |idx| {
                if stop.is_set() {
                    return (CellOutcome::Pruned, 0_u64);
                }
                if level_spent.load(Ordering::Relaxed) >= remaining_before {
                    return (CellOutcome::BudgetHit, 0_u64);
                }
                let Some(&key) = current_level.get(idx) else {
                    return (CellOutcome::Pruned, 0_u64);
                };
                evaluate_cell(
                    snapshot,
                    key,
                    band_margin,
                    is_leaf_level,
                    stop,
                    &level_spent,
                    remaining_before,
                )
            }) else {
                let partial = level_spent.load(Ordering::Relaxed);
                if partial > 0 && budget.charge(partial.min(remaining_before)).is_err() {
                    // Partial work settled; preserve primary cancellation / executor error below.
                }
                stop.check()?;
                return Err(SpatialError::ExecutorIncomplete);
            };

            if let Err(stopped) = stop.check() {
                let partial = level_spent.load(Ordering::Relaxed);
                if partial > 0 && budget.charge(partial.min(remaining_before)).is_err() {
                    // Partial work settled; preserve primary Stopped error below.
                }
                return Err(SpatialError::Stopped(stopped));
            }

            let mut level_work: u64 = 0;
            let mut hit_budget = false;
            let mut next_level: Vec<OctreeCellKey> = Vec::new();
            for (key, (outcome, cell_work)) in current_level.into_iter().zip(outcomes) {
                level_work = level_work.saturating_add(cell_work);
                match outcome {
                    CellOutcome::Pruned => {}
                    CellOutcome::BudgetHit => {
                        hit_budget = true;
                    }
                    CellOutcome::Split => {
                        next_level.extend_from_slice(&key.children());
                    }
                    CellOutcome::Emit(pairs) => {
                        emitted.extend(pairs);
                    }
                }
            }
            if hit_budget || level_work > remaining_before {
                budget.charge(remaining_before.saturating_add(1))?;
            }
            if level_work > 0 {
                budget.charge(level_work)?;
            }
            current_level = next_level;
        }

        canonicalize_candidates(&mut emitted);
        Ok(emitted)
    }
}

impl SpatialSiteOracle for CpuSpatialOracle {
    fn query_candidates(
        &self,
        snapshot: &SpatialBandSnapshot,
        query: &OracleQuery,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CandidateSitePair>, SpatialError> {
        self.query_with_executor(snapshot, query, &Serial, budget, stop)
    }
}

/// Caller-driven [`SpatialSiteOracle`] backed by any [`Executor`].
///
/// Runs the level-order wavefront through the caller's own [`Executor`] (zero library-owned
/// threads) and passes the combined candidates through [`canonicalize_candidates`], guaranteeing
/// bit-identical results with [`CpuSpatialOracle`] across [`Serial`] and any parallel executor.
#[derive(Clone, Copy)]
pub struct ExecutorSpatialOracle<'a> {
    executor: &'a dyn Executor,
}

impl<'a> ExecutorSpatialOracle<'a> {
    /// Wrap a caller-supplied [`Executor`] as a [`SpatialSiteOracle`].
    #[must_use]
    pub const fn new(executor: &'a dyn Executor) -> Self {
        Self { executor }
    }
}

impl SpatialSiteOracle for ExecutorSpatialOracle<'_> {
    fn query_candidates(
        &self,
        snapshot: &SpatialBandSnapshot,
        query: &OracleQuery,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CandidateSitePair>, SpatialError> {
        CpuSpatialOracle.query_with_executor(snapshot, query, self.executor, budget, stop)
    }
}

enum CellOutcome {
    Pruned,
    BudgetHit,
    Split,
    Emit(Vec<CandidateSitePair>),
}

#[inline]
fn record_work(work: &mut u64, pending: &mut u64, spent: &AtomicU64, limit: u64) -> bool {
    *work = work.saturating_add(1);
    *pending = pending.saturating_add(1);
    if *pending >= 8 {
        let batch = *pending;
        let prev = spent.fetch_add(batch, Ordering::Relaxed);
        *pending = 0;
        return prev.saturating_add(batch) > limit;
    }
    false
}

#[inline]
fn flush_work(pending: &mut u64, spent: &AtomicU64, limit: u64) -> bool {
    if *pending > 0 {
        let batch = *pending;
        let prev = spent.fetch_add(batch, Ordering::Relaxed);
        *pending = 0;
        return prev.saturating_add(batch) > limit;
    }
    spent.load(Ordering::Relaxed) > limit
}

fn evaluate_cell(
    snapshot: &SpatialBandSnapshot,
    key: OctreeCellKey,
    band_margin: f64,
    is_leaf_level: bool,
    stop: &Stop,
    spent: &AtomicU64,
    limit: u64,
) -> (CellOutcome, u64) {
    let mut work: u64 = 1;
    let mut pending: u64 = 0;
    if spent.fetch_add(1, Ordering::Relaxed) >= limit {
        return (CellOutcome::BudgetHit, work);
    }

    let Some(cell) = key.bounds(snapshot.root_min, snapshot.root_size) else {
        return (CellOutcome::Pruned, work);
    };

    // 1. Narrow-band check against flagged chain AABBs (if any are provided).
    if !snapshot.active_band_boxes.is_empty() {
        let mut in_band = false;
        for &b in &snapshot.active_band_boxes {
            if record_work(&mut work, &mut pending, spent, limit) {
                return (CellOutcome::BudgetHit, work);
            }
            if cell_overlaps_inflated_box(&cell, b, band_margin) {
                in_band = true;
                break;
            }
        }
        if !in_band {
            if flush_work(&mut pending, spent, limit) {
                return (CellOutcome::BudgetHit, work);
            }
            return (CellOutcome::Pruned, work);
        }
    }

    let n_sites = snapshot.sites.len();
    let mut site_bounds: Vec<Option<Ivl>> = vec![None; n_sites];

    // 2. Analytic primitives + 1D hold-line edges.
    for (i, prim) in snapshot.primitives.iter().enumerate() {
        if i.trailing_zeros() >= 5 && stop.is_set() {
            return (CellOutcome::Pruned, work);
        }
        if record_work(&mut work, &mut pending, spent, limit) {
            return (CellOutcome::BudgetHit, work);
        }
        let d = cell_to_analytic_distance(&cell, prim);
        if let Ok(sid) = usize::try_from(prim.site_id)
            && let Some(slot) = site_bounds.get_mut(sid)
        {
            *slot = Some(match *slot {
                Some(prev) => Ivl::new(prev.lo.min(d.lo), prev.hi.min(d.hi)),
                None => d,
            });
        }
    }
    if flush_work(&mut pending, spent, limit) {
        return (CellOutcome::BudgetHit, work);
    }

    // 3. Flat-BVH chord-inflated proxy triangles for NURBS/procedural sites.
    if !snapshot.nodes.is_empty() && !snapshot.tris.is_empty() {
        let max_reach = snapshot.max_r_eff + band_margin + cell_half_diagonal(&cell) + 1.0e-3;
        match accumulate_proxy_bvh_distances_capped(
            &cell,
            &snapshot.nodes,
            &snapshot.tris,
            max_reach,
            &mut site_bounds,
            stop,
            Some((spent, limit)),
        ) {
            Ok(bvh_work) => {
                work = work.saturating_add(bvh_work);
            }
            Err(SpatialError::Exhausted(_)) => {
                return (CellOutcome::BudgetHit, work);
            }
            Err(_) => {
                return (CellOutcome::Pruned, work);
            }
        }
    }

    // 4. Filter sites whose effective offset interval can cross zero inside this cell.
    let mut active_sites: Vec<u32> = Vec::new();
    for (meta, dist_opt) in snapshot.sites.iter().zip(site_bounds.iter()) {
        let Some(dist) = dist_opt else {
            continue;
        };
        if is_site_active_in_cell(meta, *dist, snapshot.max_r_eff) {
            active_sites.push(meta.site_id);
        }
    }

    if active_sites.len() < 2 {
        return (CellOutcome::Pruned, work);
    }

    // 5. Check whether any valid interacting site pair exists in this cell.
    let mut pairs: Vec<CandidateSitePair> = Vec::new();
    let lo = cell.min();
    let hi = cell.max();
    let cx = f64_to_f32_down(0.5 * (lo.x + hi.x));
    let cy = f64_to_f32_down(0.5 * (lo.y + hi.y));
    let cz = f64_to_f32_down(0.5 * (lo.z + hi.z));
    let center = [cx, cy, cz];
    let dx = (hi.x - f64::from(cx))
        .abs()
        .max((f64::from(cx) - lo.x).abs());
    let dy = (hi.y - f64::from(cy))
        .abs()
        .max((f64::from(cy) - lo.y).abs());
    let dz = (hi.z - f64::from(cz))
        .abs()
        .max((f64::from(cz) - lo.z).abs());
    let half_ext = f64_to_f32_up(dx.max(dy).max(dz));

    for (i_idx, &sa) in active_sites.iter().enumerate() {
        let Some(ma) = snapshot.sites.get(usize::try_from(sa).unwrap_or(n_sites)) else {
            continue;
        };
        let Some(tail) = active_sites.get(i_idx + 1..) else {
            continue;
        };
        for &sb in tail {
            if record_work(&mut work, &mut pending, spent, limit) {
                return (CellOutcome::BudgetHit, work);
            }
            let Some(mb) = snapshot.sites.get(usize::try_from(sb).unwrap_or(n_sites)) else {
                continue;
            };
            if sites_may_interact(ma, mb) {
                if !is_leaf_level {
                    if flush_work(&mut pending, spent, limit) {
                        return (CellOutcome::BudgetHit, work);
                    }
                    return (CellOutcome::Split, work);
                }
                pairs.push(CandidateSitePair {
                    site_a: sa.min(sb),
                    site_b: sa.max(sb),
                    morton_lo: key.morton_lo,
                    morton_hi: key.morton_hi,
                    box_center: center,
                    half_extent: half_ext,
                });
            }
        }
    }
    if flush_work(&mut pending, spent, limit) {
        return (CellOutcome::BudgetHit, work);
    }

    if pairs.is_empty() {
        (CellOutcome::Pruned, work)
    } else {
        (CellOutcome::Emit(pairs), work)
    }
}

fn is_site_active_in_cell(meta: &SiteMeta, dist: Ivl, max_r_eff: f64) -> bool {
    let Some(role) = meta.site_role() else {
        return false;
    };
    let margin = f64::from(meta.chord_margin.max(0.0));
    match role {
        SiteRole::ExemptEndFace => false,
        SiteRole::PrimarySupport | SiteRole::SmoothContinuation | SiteRole::HoldLineEdge => {
            let r_lo = (f64::from(meta.r_eff_min.max(0.0)) - margin).max(0.0);
            let r_hi = f64::from(meta.r_eff_max.max(0.0)) + margin;
            dist.lo <= r_hi && dist.hi >= r_lo
        }
        SiteRole::ForeignObstacle => {
            // An obstacle interferes if any ball center of radius <= max_r_eff could touch or
            // penetrate it (`d(c, obstacle) <= max_r_eff`).
            dist.lo <= max_r_eff + margin
        }
    }
}

fn sites_may_interact(a: &SiteMeta, b: &SiteMeta) -> bool {
    let (Some(ra), Some(rb)) = (a.site_role(), b.site_role()) else {
        return false;
    };
    if matches!(ra, SiteRole::ExemptEndFace) || matches!(rb, SiteRole::ExemptEndFace) {
        return false;
    }
    let a_support = matches!(ra, SiteRole::PrimarySupport | SiteRole::SmoothContinuation);
    let b_support = matches!(rb, SiteRole::PrimarySupport | SiteRole::SmoothContinuation);
    if !a_support && !b_support {
        // Two obstacles or two hold-line edges without a support face do not form a blend pair.
        return false;
    }
    if a_support && b_support && a.group_id != u32::MAX && a.group_id == b.group_id {
        // Two faces on the same smooth support side do not form an opposing support pair.
        return false;
    }
    true
}

fn cell_half_diagonal(cell: &Extent3d) -> f64 {
    let lo = cell.min();
    let hi = cell.max();
    let hx = 0.5 * (hi.x - lo.x).abs();
    let hy = 0.5 * (hi.y - lo.y).abs();
    let hz = 0.5 * (hi.z - lo.z).abs();
    (hx * hx + hy * hy + hz * hz).sqrt()
}
