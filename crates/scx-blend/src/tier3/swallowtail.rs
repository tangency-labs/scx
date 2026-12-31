// Written for solidcorex. Apache-2.0.
//! Swallowtail curvature-fold detection, self-intersection loop excision (Wave 2), and
//! focal-curvature pruning (Milestone 2, `D4`, `D7`).
//!
//! When support surface curvature folds tighter than the effective blend footprint
//! (`1 - R_eff * kappa <= 0` or `|c'|^2 - (p - c) · c'' <= 0`), a rolling-ball surface
//! develops a self-intersecting swallowtail loop. This module:
//! 1. Evaluates rolling-ball envelope regularity across discrete spine stations (supporting
//!    constant-R, variable-R `EdgeLaw`, and $G^2$ `Section::Smooth`).
//! 2. Locates symmetric self-contact crease pairs `(m - d, m + d)` bracketing each fold oval.
//! 3. Attempts direct fold-interval excision & fold-free tool solid lofting (preserving the
//!    user's full requested radius on regular non-folding sub-spans!), and falls back cleanly
//!    to focal-radius clamping (`0.92 * min_curvature_radius`) when excision cannot loft cleanly,
//!    stamping [`Owed::Tier3SpatialPlan`] per Q6.

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId,
    op::{Cx, Done, Report, settle},
};
use scx_num::{cert::Owed, units::Length, vector3d::Point3};

use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};

use super::{
    footprint::FootprintRange,
    gear1::{SelectedEdgeInfo, edge_dihedral_and_convexity},
    refine::{HoldLineStation, SwallowtailEvent},
    sliver::canonicalize_warnings,
};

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

/// Excise folded station intervals from full rolling-ball [`HoldLineStation`]s, replacing each
/// fold oval with its pruned non-self-intersecting prefix & suffix joined across the symmetric
/// self-contact crease.
#[must_use]
pub fn excise_folded_hold_stations(
    stations: &[HoldLineStation],
    folds: &[FoldInterval],
) -> Vec<HoldLineStation> {
    if folds.is_empty() {
        return stations.to_vec();
    }
    let mut out = Vec::with_capacity(stations.len());
    for (idx, &st) in stations.iter().enumerate() {
        let inside = folds.iter().any(|f| idx >= f.start_idx && idx <= f.end_idx);
        if !inside {
            out.push(st);
        }
    }
    out
}

/// Build a fold-free blend when curvature-fold events are detected on one or more selected
/// edges (Milestone 2 & Wave 2).
///
/// Order of resolution:
/// 1. Try building cleanly as asked (succeeds when `tight.rs` / `ball_crease` resolves an
///    analytic tight bend natively).
/// 2. Try direct swallowtail loop excision (`try_excise_and_loft_swallowtail`): samples
///    rolling-ball stations, excises folded `[start_idx..=end_idx]` intervals while preserving
///    the full requested radius on regular sub-spans, and booleans the fold-free tool solid.
/// 3. Fallback: clamp the offending ask safely below its local focal radius
///    `SWALLOWTAIL_SAFE_CURVATURE_FACTOR * min_curvature_radius` and stamp
///    [`Owed::Tier3SpatialPlan`] (Q6).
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

    // 1. Try building cleanly as asked first.
    match blend_with(body, asks, opts, cx) {
        Ok(b) => return Ok(Some(b)),
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => {}
    }

    // 2. Wave 2: Direct swallowtail loop excision preserving the requested radius on non-folded
    //    regions whenever regular prefix & suffix sub-spans exist around the fold oval.
    if let Some(excised) = try_excise_and_loft_swallowtail(body, asks, events, cx)? {
        return Ok(Some(excised));
    }

    // 3. Fallback: clamp each folding edge's ask radius below its local focal curvature limit.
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

/// Excise folded station ovals along a single folding edge and boolean the resulting non-folding
/// lofted rolling-ball tool directly onto `body`.
fn try_excise_and_loft_swallowtail(
    body: &Brep,
    asks: &[BlendAsk],
    events: &[SwallowtailEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if asks.len() != 1 || events.len() != 1 {
        return Ok(None);
    }
    let (Some(ask), Some(ev)) = (asks.first(), events.first()) else {
        return Ok(None);
    };
    if ask.edges.len() != 1 || ask.edges.first().copied() != Some(ev.blend_edge) {
        return Ok(None);
    }
    let Some(pair) = body.edge_face_pair(ev.blend_edge) else {
        return Ok(None);
    };
    let faces = if pair[0] <= pair[1] {
        pair
    } else {
        [pair[1], pair[0]]
    };
    let (dihedral, is_convex) = edge_dihedral_and_convexity(body, ev.blend_edge, faces);
    let info = SelectedEdgeInfo {
        edge: ev.blend_edge,
        ask_index: 0,
        faces,
        is_convex,
        dihedral_rad: dihedral,
        footprint: FootprintRange::from_ask(ask, dihedral),
    };
    let stations = super::foreign::build_rolling_ball_stations(body, ask, info);
    if stations.len() < 5 {
        return Ok(None);
    }

    let env_stations: Vec<EnvelopeStation> = stations
        .iter()
        .map(|s| EnvelopeStation {
            param: s.cliff_param,
            center: s.center,
            radius: s.effective_r,
            rim_point: s.kept_point,
        })
        .collect();
    let folds = detect_envelope_folds(&env_stations);
    if folds.is_empty() {
        return Ok(None);
    }

    let excised = excise_folded_hold_stations(&stations, &folds);
    if excised.len() < 3 || excised.len() == stations.len() {
        return Ok(None);
    }

    let owed_mark = cx.scratch.owed_mark();
    let Some((tool, _)) =
        super::hold_line::loft_station_arc(body.resolution(), &excised, is_convex, true, cx)?
    else {
        return Ok(None);
    };
    let op = if is_convex {
        BooleanOp::Subtract
    } else {
        BooleanOp::Union
    };
    let Some(done_bool) = super::boolean_fast::boolean_with_facts(body, &tool, op, &faces, cx)?
    else {
        return Ok(None);
    };

    let mut out_body = done_bool.body;
    let mut report = done_bool.report;
    let made = super::foreign::collect_rolled_made_faces(
        body,
        &out_body,
        &done_bool.changes,
        info,
        &excised,
        ask,
    );

    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    let owed_warnings = settle(&mut out_body, cx.scratch, owed_mark);
    report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut report.warnings);

    let done = Done::new(
        out_body,
        done_bool.changes,
        Report {
            warnings: report.warnings,
            skipped: Vec::new(),
            raised: report.raised,
            work: report.work,
            closed: report.closed,
        },
    );
    Ok(Some(Blended::new(done, made, Vec::new())))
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
