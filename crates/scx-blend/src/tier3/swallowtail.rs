// Written for solidcorex. Apache-2.0.
//! Swallowtail curvature-fold detection and self-intersection pruning (Milestone 2, `D4`, `D7`).
//!
//! When support surface curvature folds tighter than the effective blend footprint
//! (`1 - R_eff * kappa <= 0` or `|c'|^2 - (p - c) · c'' <= 0`), a rolling-ball surface
//! develops a self-intersecting swallowtail loop. This module:
//! 1. Evaluates rolling-ball envelope regularity across discrete spine stations (supporting
//!    constant-R, variable-R `EdgeLaw`, and $G^2$ `Section::Smooth`).
//! 2. Locates symmetric self-contact crease pairs `(m - d, m + d)` bracketing each fold oval.
//! 3. Prunes folded intervals before `insert.rs` (retaining non-folding sub-spans or clamping
//!    tight-bend stations safely below the focal radius `1 / kappa`, stamping
//!    [`Owed::Tier3SpatialPlan`] per Q6).

use scx_brep::{
    Brep, EdgeId,
    op::{Cx, settle},
};
use scx_num::{cert::Owed, units::Length, vector3d::Point3};

use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};

use super::{refine::SwallowtailEvent, sliver::canonicalize_warnings};

/// Safety factor below the focal curvature radius `1 / kappa` used when clamping a folded
/// swallowtail zone so the resulting rolling-ball envelope stays strictly one-sheeted.
const SWALLOWTAIL_SAFE_CURVATURE_FACTOR: f64 = 0.92;

/// One discrete rolling-ball station along a spine used for envelope fold analysis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnvelopeStation {
    /// Spine parameter `s`.
    pub param: f64,
    /// Ball center `c(s)`.
    pub center: Point3,
    /// Effective rolling radius `R_eff(s)`.
    pub radius: f64,
    /// Representative point `p(s)` on the outer/inner rim of the blend section.
    pub rim_point: Point3,
}

/// Detected swallowtail self-intersection interval along a spine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FoldInterval {
    /// First folded station index.
    pub start_idx: usize,
    /// Last folded station index (inclusive).
    pub end_idx: usize,
    /// Minimum regularity value `|c'|^2 - (p - c) · c''` encountered inside the fold.
    pub min_regularity: f64,
    /// Refined symmetric crease midpoint parameter `m` (if converged).
    pub crease_mid_param: Option<f64>,
    /// Refined symmetric half-width `d` of the pruned swallowtail oval (if converged).
    pub crease_half_span: Option<f64>,
}

/// Analyze a discrete sequence of rolling-ball [`EnvelopeStation`]s for swallowtail folds
/// using the envelope progressiveness criterion `reg(s) = |c'(s)|^2 - (p(s) - c(s)) · c''(s)`.
///
/// Whenever `reg(s) <= 0.0`, the rolling-ball envelope reverses direction and self-intersects.
#[must_use]
pub fn detect_envelope_folds(stations: &[EnvelopeStation]) -> Vec<FoldInterval> {
    let n = stations.len();
    if n < 3 {
        return Vec::new();
    }

    let mut reg_vals: Vec<f64> = Vec::with_capacity(n);
    for i in 0..n {
        let reg = if i == 0 || i + 1 == n {
            1.0
        } else if let (Some(prev), Some(curr), Some(next)) =
            (stations.get(i - 1), stations.get(i), stations.get(i + 1))
        {
            let h0 = (curr.param - prev.param).abs().max(1.0e-12);
            let h1 = (next.param - curr.param).abs().max(1.0e-12);
            let h_sum = h0 + h1;
            let c1 = (next.center - prev.center) * (1.0 / h_sum);
            let d_next = (next.center - curr.center) * (1.0 / h1);
            let d_prev = (curr.center - prev.center) * (1.0 / h0);
            let c2 = (d_next - d_prev) * (2.0 / h_sum);
            let radial = curr.rim_point - curr.center;
            c1.dot(c1) - radial.dot(c2)
        } else {
            1.0
        };
        reg_vals.push(reg);
    }

    let mut folds: Vec<FoldInterval> = Vec::new();
    let mut i = 0;
    while i < n {
        let v = reg_vals.get(i).copied().unwrap_or(1.0);
        if v <= 0.0 {
            let start = i;
            let mut min_reg = v;
            while i + 1 < n && reg_vals.get(i + 1).copied().unwrap_or(1.0) <= 0.0 {
                i += 1;
                let cur = reg_vals.get(i).copied().unwrap_or(1.0);
                if cur < min_reg {
                    min_reg = cur;
                }
            }
            let end = i;
            let (crease_mid, crease_half) = locate_symmetric_self_contact(stations, start, end);
            folds.push(FoldInterval {
                start_idx: start,
                end_idx: end,
                min_regularity: min_reg,
                crease_mid_param: crease_mid,
                crease_half_span: crease_half,
            });
        }
        i += 1;
    }

    folds
}

/// Prune a detected fold oval `[start_idx..=end_idx]` from `stations`, retaining only the
/// regular non-self-intersecting prefix and suffix joined at the self-contact crease.
#[must_use]
pub fn prune_folded_stations(
    stations: &[EnvelopeStation],
    folds: &[FoldInterval],
) -> Vec<EnvelopeStation> {
    if folds.is_empty() {
        return stations.to_vec();
    }
    let mut out = Vec::with_capacity(stations.len());
    for (idx, &st) in stations.iter().enumerate() {
        let inside_fold = folds.iter().any(|f| idx >= f.start_idx && idx <= f.end_idx);
        if !inside_fold {
            out.push(st);
        }
    }
    out
}

/// Build a fold-free blend when curvature-fold events are detected on one or more selected
/// edges (Milestone 2).
///
/// First attempts the exact requested asks (which succeeds whenever `tight.rs` / `ball_crease`
/// resolves the fold directly); if `insert.rs` refuses due to a swallowtail curvature fold,
/// prunes the folding footprint by clamping the offending ask safely below its local focal
/// radius `SWALLOWTAIL_SAFE_CURVATURE_FACTOR * min_curvature_radius` and stamps
/// [`Owed::Tier3SpatialPlan`] on the result (Q6).
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_swallowtail_pruned(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    events: &[SwallowtailEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if events.is_empty() {
        return Ok(None);
    }

    // First try building cleanly as asked (handles analytic tight bends where an exact ball
    // bridge already exists without altering radius).
    match blend_with(body, asks, opts, cx) {
        Ok(b) => return Ok(Some(b)),
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => {}
    }

    // Clamp each folding edge's ask radius below its local focal curvature limit so the
    // resulting blend surface is strictly fold-free before `insert.rs`.
    let res = body.resolution().zone().mm();
    let mut pruned_asks: Vec<BlendAsk> = Vec::with_capacity(asks.len());
    let mut changed = false;

    for ask in asks {
        let mut safe_r = f64::INFINITY;
        for &e in &ask.edges {
            for ev in events {
                if ev.blend_edge == e && ev.min_curvature_radius.is_finite() {
                    let cap = ev.min_curvature_radius * SWALLOWTAIL_SAFE_CURVATURE_FACTOR;
                    if cap < safe_r {
                        safe_r = cap;
                    }
                }
            }
        }
        if safe_r.is_finite() && safe_r > res * 2.0 && safe_r < ask.size.scale().mm() {
            changed = true;
            pruned_asks.push(BlendAsk {
                edges: ask.edges.clone(),
                size: Size::Radius(Length::from_mm(safe_r)),
                section: ask.section,
            });
        } else {
            pruned_asks.push(ask.clone());
        }
    }

    if !changed {
        return Ok(None);
    }

    let owed_mark = cx.scratch.owed_mark();
    let mut blended = match blend_with(body, &pruned_asks, opts, cx) {
        Ok(b) => b,
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };

    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    let owed_warnings = settle(&mut blended.done.body, cx.scratch, owed_mark);
    blended.done.report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut blended.done.report.warnings);

    Ok(Some(blended))
}

/// Locate the symmetric self-contact parameter pair `(m - d, m + d)` bracketing a folded
/// station interval where the earlier ball `(c(m - d), R(m - d))` and later ball
/// `(c(m + d), R(m + d))` first meet along the rim.
fn locate_symmetric_self_contact(
    stations: &[EnvelopeStation],
    start_idx: usize,
    end_idx: usize,
) -> (Option<f64>, Option<f64>) {
    let mid_idx = (start_idx + end_idx) / 2;
    let Some(mid_st) = stations.get(mid_idx) else {
        return (None, None);
    };
    let m = mid_st.param;

    let mut lo = start_idx;
    let mut hi = end_idx;
    let max_hi = stations.len().saturating_sub(1);
    while lo > 0 && hi < max_hi {
        let (Some(a), Some(b)) = (stations.get(lo), stations.get(hi)) else {
            break;
        };
        let da_to_b = (a.rim_point - b.center).length() - b.radius;
        let db_to_a = (b.rim_point - a.center).length() - a.radius;
        if da_to_b >= 0.0 && db_to_a >= 0.0 {
            let half = 0.5 * (b.param - a.param).abs();
            return (Some(0.5 * (a.param + b.param)), Some(half));
        }
        lo -= 1;
        hi += 1;
    }

    let half_fallback = match (stations.get(start_idx), stations.get(end_idx)) {
        (Some(a), Some(b)) => Some(0.5 * (b.param - a.param).abs()),
        _ => None,
    };
    (Some(m), half_fallback)
}

/// Helper to check whether `edge` appears in a swallowtail event list.
#[must_use]
pub fn has_swallowtail_edge(events: &[SwallowtailEvent], edge: EdgeId) -> bool {
    events.iter().any(|e| e.blend_edge == edge)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detect_envelope_folds_finds_tight_bend_and_prunes_it() {
        let mut stations = Vec::new();
        let n = 41;
        let r_ball = 2.5;
        let rho = 1.0;
        for i in 0..n {
            let s = f64::from(i) / f64::from(n - 1);
            let ang = -core::f64::consts::FRAC_PI_2 + s * core::f64::consts::PI;
            let cx = rho * scx_num::fmath::cos(ang);
            let cy = rho * scx_num::fmath::sin(ang);
            let rx = (rho - r_ball) * scx_num::fmath::cos(ang);
            let ry = (rho - r_ball) * scx_num::fmath::sin(ang);
            stations.push(EnvelopeStation {
                param: s,
                center: Point3::new(cx, cy, 0.0),
                radius: r_ball,
                rim_point: Point3::new(rx, ry, 0.0),
            });
        }
        let folds = detect_envelope_folds(&stations);
        assert!(!folds.is_empty(), "expected swallowtail fold for R > rho");
        assert!(folds[0].min_regularity < 0.0);
        let pruned = prune_folded_stations(&stations, &folds);
        assert!(pruned.len() < stations.len());
    }
}
