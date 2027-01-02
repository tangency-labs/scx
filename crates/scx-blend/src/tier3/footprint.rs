// Written for solidcorex. Apache-2.0.
//! Effective footprint law `R_eff(tau, theta)` for Tier-3 spatial queries (`D8`).
//!
//! Unifies constant radii, chord widths, chamfers, variable-radius [`EdgeLaw`] curves,
//! and $G^2$/$G^3$/$G^4$ [`Section::Smooth`] dihedral flare scaling into a single
//! footprint query consumed by Gear-1 checks, narrow-band snapshot construction, and
//! exact Tier-3 refinement.

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::fmath;
use scx_surface::blend::{ArcLengthMap, Fullness, Measure, Section};

use crate::{BlendAsk, Chamfer, EdgeLaw, Size};

/// Read-only per-edge parameter mapping for [`Size::Law`] matching [`EdgeLaw::on`] placement,
/// arc-length map, and unplaced multi-edge chain conservatism.
pub(crate) struct EdgeLawMapping {
    /// `Some(([tf, to], map))` when this edge has an exact resolved law placement;
    /// `None` for non-law asks or unresolved unplaced multi-edge chains (falls back conservatively
    /// to the full law's maximum radius).
    resolved: Option<([f64; 2], Option<Arc<ArcLengthMap>>)>,
}

impl EdgeLawMapping {
    /// Resolve the law parameter mapping on `edge` for `ask`.
    #[must_use]
    pub(crate) fn resolve(body: &Brep, ask: &BlendAsk, edge: EdgeId) -> Self {
        let Size::Law(law) = &ask.size else {
            return Self { resolved: None };
        };
        let Some(ev) = body.edge(edge) else {
            return Self { resolved: None };
        };
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            return Self { resolved: None };
        };
        let resolved = law.map_for_edge(
            edge,
            curve,
            [interval.min(), interval.max()],
            ev.ends(),
            ask.edges.len(),
        );
        Self { resolved }
    }

    /// Map an edge curve parameter `edge_t` into the normalized law fraction in `[0, 1]`.
    #[must_use]
    fn fraction_at(&self, edge_t: f64) -> Option<f64> {
        let ([tf, to], map) = self.resolved.as_ref()?;
        let u = map.as_ref().map_or(edge_t, |m| m.map(edge_t));
        let len = to - tf;
        if !u.is_finite() || !len.is_finite() || len.abs() <= 1.0e-15 {
            return None;
        }
        Some(((u - tf) / len).clamp(0.0, 1.0))
    }

    /// Evaluate the local effective radius `R_eff(t, dihedral_rad)` at edge curve parameter
    /// `edge_t`. Falls back conservatively to the full law's maximum radius when the edge belongs
    /// to an unplaced multi-edge chain whose share cannot be resolved locally.
    #[must_use]
    pub(crate) fn eval_radius_at(&self, ask: &BlendAsk, edge_t: f64, dihedral_rad: f64) -> f64 {
        if let Size::Law(_) = &ask.size {
            if let Some(frac) = self.fraction_at(edge_t) {
                FootprintRange::evaluate_at(ask, frac, dihedral_rad)
            } else {
                FootprintRange::from_ask(ask, dihedral_rad).r_eff_max
            }
        } else {
            FootprintRange::evaluate_at(ask, 0.5, dihedral_rad)
        }
    }

    /// Proved upper bound on `R_eff(t, dihedral_rad)` over edge parameter sub-interval
    /// `[t_lo, t_hi]` via exact de Casteljau Bernstein subdivision on the mapped law fraction
    /// interval. Falls back conservatively to the full law's maximum radius when unresolved.
    #[must_use]
    pub(crate) fn max_radius_over(
        &self,
        ask: &BlendAsk,
        t_lo: f64,
        t_hi: f64,
        dihedral_rad: f64,
    ) -> f64 {
        if let Size::Law(_) = &ask.size {
            if let (Some(fa), Some(fb)) = (self.fraction_at(t_lo), self.fraction_at(t_hi)) {
                FootprintRange::evaluate_max_over(ask, fa.min(fb), fa.max(fb), dihedral_rad)
            } else {
                FootprintRange::from_ask(ask, dihedral_rad).r_eff_max
            }
        } else {
            FootprintRange::from_ask(ask, dihedral_rad).r_eff_max
        }
    }
}

/// Conservative footprint envelope for one asked edge or chain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FootprintRange {
    /// Minimum base rolling radius (or chamfer setback) along the edge.
    pub base_min: f64,
    /// Maximum base rolling radius (or chamfer setback) along the edge.
    pub base_max: f64,
    /// Section rail reach multiplier (`1.0` for rolling-sphere sections and `Size::Radius`;
    /// `1.0 + 0.91 * L` for `Size::Touches` with `Fullness::LeadIn(L)`).
    pub flare_factor: f64,
    /// Minimum effective footprint radius `base_min * flare_factor`.
    pub r_eff_min: f64,
    /// Maximum effective footprint radius `base_max * flare_factor`.
    pub r_eff_max: f64,
    /// Maximum surface contact setback from the sharp edge at the local dihedral angle.
    pub setback_reach: f64,
    /// Per-face contact setbacks `[s0, s1]` aligned with canonical support order `[faces[0], faces[1]]`.
    pub face_setbacks: [f64; 2],
}

impl FootprintRange {
    /// Compute the effective footprint range for `ask` at a local dihedral angle `dihedral_rad`
    /// (interior solid angle between the two incident support faces, in `(0, PI)`).
    #[must_use]
    pub fn from_ask(ask: &BlendAsk, dihedral_rad: f64) -> Self {
        let (base_min, base_max) = base_radius_range(&ask.size, dihedral_rad);
        let flare_factor = section_flare_factor_for(&ask.size, ask.section, dihedral_rad);
        let r_eff_min = (base_min * flare_factor).max(0.0);
        let r_eff_max = (base_max * flare_factor).max(r_eff_min);
        let setback_reach = if let Size::Chamfer(ch) = ask.size {
            chamfer_max_setback(ch, dihedral_rad).unwrap_or(r_eff_max)
        } else {
            setback_for_radius(r_eff_max, dihedral_rad)
        };
        Self {
            base_min,
            base_max,
            flare_factor,
            r_eff_min,
            r_eff_max,
            setback_reach,
            face_setbacks: [setback_reach, setback_reach],
        }
    }

    /// Compute the effective footprint range for `ask` on canonical support pair `faces`
    /// (`faces[0] <= faces[1]`), preserving exact face-specific chamfer setbacks (`Equal`,
    /// `Distances`, `Offsets`, `DistanceAngle`) without dividing by `tan(dihedral / 2)`.
    #[must_use]
    pub fn from_ask_for_faces(ask: &BlendAsk, faces: [FaceId; 2], dihedral_rad: f64) -> Self {
        Self::from_ask_for_dihedral_range(ask, faces, dihedral_rad, dihedral_rad)
    }

    /// Compute a conservative footprint envelope over a whole-edge dihedral interval
    /// `[dihedral_min, dihedral_max]` (using `dihedral_min` for worst-case wedge setback
    /// `r / tan(theta / 2)` and `dihedral_max` for worst-case `ChordWidth` radius
    /// `w / (2 cos(theta / 2))`).
    #[must_use]
    pub(crate) fn from_ask_for_dihedral_range(
        ask: &BlendAsk,
        faces: [FaceId; 2],
        dihedral_min: f64,
        dihedral_max: f64,
    ) -> Self {
        let lo_th = dihedral_min.min(dihedral_max);
        let hi_th = dihedral_min.max(dihedral_max);
        let (bmin_lo, bmax_lo) = base_radius_range(&ask.size, lo_th);
        let (bmin_hi, bmax_hi) = base_radius_range(&ask.size, hi_th);
        let base_min = bmin_lo.min(bmin_hi);
        let base_max = bmax_lo.max(bmax_hi);
        let flare_factor = section_flare_factor_for(&ask.size, ask.section, lo_th);
        let r_eff_min = (base_min * flare_factor).max(0.0);
        let r_eff_max = (base_max * flare_factor).max(r_eff_min);
        let setback_reach = if let Size::Chamfer(ch) = ask.size {
            let s_lo = chamfer_max_setback(ch, lo_th);
            let s_hi = chamfer_max_setback(ch, hi_th);
            match (s_lo, s_hi) {
                (Some(a), Some(b)) => a.max(b),
                (Some(a), None) | (None, Some(a)) => a,
                (None, None) => r_eff_max,
            }
        } else {
            setback_for_radius(r_eff_max, lo_th)
        };
        let mut range = Self {
            base_min,
            base_max,
            flare_factor,
            r_eff_min,
            r_eff_max,
            setback_reach,
            face_setbacks: [setback_reach, setback_reach],
        };
        if let Size::Chamfer(_) = ask.size {
            let c_lo = chamfer_setbacks(&ask.size, faces, lo_th);
            let c_hi = chamfer_setbacks(&ask.size, faces, hi_th);
            if let (Some([a0, a1]), Some([b0, b1])) = (c_lo, c_hi) {
                let d0 = a0.max(b0);
                let d1 = a1.max(b1);
                let lo = a0.min(a1).min(b0.min(b1));
                let hi = d0.max(d1);
                range.base_min = lo;
                range.base_max = hi;
                range.r_eff_min = lo;
                range.r_eff_max = hi;
                range.setback_reach = hi;
                range.face_setbacks = [d0, d1];
            }
        }
        range
    }

    /// Contact setback distance along `face_id` given canonical support pair `faces`.
    #[must_use]
    pub fn setback_for_face(&self, face_id: FaceId, faces: [FaceId; 2]) -> f64 {
        if face_id == faces[0] {
            self.face_setbacks[0]
        } else if face_id == faces[1] {
            self.face_setbacks[1]
        } else {
            self.setback_reach
        }
    }

    /// Evaluate the effective radius `R_eff(tau, theta)` at normalized chain parameter
    /// `tau` in `[0, 1]` and local dihedral angle `dihedral_rad`.
    #[must_use]
    pub fn evaluate_at(ask: &BlendAsk, tau: f64, dihedral_rad: f64) -> f64 {
        let t = tau.clamp(0.0, 1.0);
        let base = base_radius_at(&ask.size, t, dihedral_rad);
        let flare = section_flare_factor_for(&ask.size, ask.section, dihedral_rad);
        (base * flare).max(0.0)
    }

    /// Proved upper bound on `R_eff(tau, dihedral_rad)` over the sub-interval `[tau_lo, tau_hi]`
    /// in `[0, 1]`, using exact de Casteljau Bernstein subdivision for [`Size::Law`].
    #[must_use]
    pub(crate) fn evaluate_max_over(
        ask: &BlendAsk,
        tau_lo: f64,
        tau_hi: f64,
        dihedral_rad: f64,
    ) -> f64 {
        let a = tau_lo.min(tau_hi).clamp(0.0, 1.0);
        let b = tau_lo.max(tau_hi).clamp(0.0, 1.0);
        let flare = section_flare_factor_for(&ask.size, ask.section, dihedral_rad);
        let base_max = match &ask.size {
            Size::Law(law) => law_max_over(law, a, b, dihedral_rad),
            other => base_radius_range(other, dihedral_rad).1,
        };
        (base_max * flare).max(0.0)
    }

    /// Whether this footprint comes from a non-constant variable-radius law.
    #[must_use]
    pub(crate) fn is_variable(&self) -> bool {
        (self.r_eff_max - self.r_eff_min).abs() > 1.0e-9 * self.r_eff_max.max(1.0)
    }
}

/// Exact SCX rail-reach multiplier for [`Size`] and [`Section`] (`D8`).
///
/// Matches [`crate::Size::at_wedge`]: [`Fullness::LeadIn`] flares the ball radius via
/// `LeadIn::ball` (`1.0 + 0.91 * L`) only when the ask is [`Size::Touches`]; [`Size::Radius`]
/// already names the ball directly (`1.0x`), as do [`Fullness::EqualArea`], [`Fullness::Unimodal`],
/// [`Fullness::MiddleRadius`], and [`Fullness::Saved`].
#[must_use]
pub fn section_flare_factor_for(size: &Size, section: Section, _dihedral_rad: f64) -> f64 {
    if !matches!(size, Size::Touches(_)) {
        return 1.0;
    }
    match section {
        Section::Smooth {
            fullness: Fullness::LeadIn(lead_in),
            ..
        } => 1.0 + 0.91 * lead_in.get(),
        Section::Smooth { .. } | Section::Circle | Section::Chord | Section::Conic(_) | _ => 1.0,
    }
}

/// Convert a rolling-ball radius `r` and interior dihedral angle `dihedral_rad` into the
/// exact wedge setback distance along each support face from the sharp edge:
/// `s = r / tan(theta / 2)`.
#[must_use]
pub fn setback_for_radius(r: f64, dihedral_rad: f64) -> f64 {
    let r_pos = r.max(0.0);
    if (dihedral_rad - 0.5 * PI).abs() <= 1.0e-12 {
        return r_pos;
    }
    let half = (0.5 * dihedral_rad).clamp(1.0e-6, 0.5 * PI - 1.0e-9);
    let t = fmath::tan(half).abs().max(1.0e-9);
    r_pos / t
}

/// Base radius range `(min, max)` (before `Size::Touches` `LeadIn` flare) for `size`.
#[must_use]
pub fn base_radius_range(size: &Size, dihedral_rad: f64) -> (f64, f64) {
    match size {
        Size::Radius(r) | Size::Touches(r) => {
            let v = r.mm().max(0.0);
            (v, v)
        }
        Size::ChordWidth(w) => {
            let r = chord_width_to_radius(w.mm().max(0.0), dihedral_rad);
            (r, r)
        }
        Size::Chamfer(_) => {
            let d = size.scale().mm().max(0.0);
            (d, d)
        }
        Size::Law(law) => law_radius_range(law, dihedral_rad),
    }
}

/// Base radius at normalized parameter `tau` in `[0, 1]`.
#[must_use]
pub fn base_radius_at(size: &Size, tau: f64, dihedral_rad: f64) -> f64 {
    match size {
        Size::Radius(r) | Size::Touches(r) => r.mm().max(0.0),
        Size::ChordWidth(w) => chord_width_to_radius(w.mm().max(0.0), dihedral_rad),
        Size::Chamfer(_) => size.scale().mm().max(0.0),
        Size::Law(law) => {
            let v = evaluate_edge_law(law, tau);
            match law.measure() {
                Measure::Radius => v,
                Measure::ChordWidth => chord_width_to_radius(v, dihedral_rad),
            }
        }
    }
}

fn chord_width_to_radius(width: f64, dihedral_rad: f64) -> f64 {
    let half = (0.5 * dihedral_rad).clamp(1.0e-6, 0.5 * PI - 1.0e-6);
    let c = fmath::cos(half).abs().max(1.0e-9);
    0.5 * width / c
}

fn law_radius_range(law: &EdgeLaw, dihedral_rad: f64) -> (f64, f64) {
    let convert = |v: f64| match law.measure() {
        Measure::Radius => v.max(0.0),
        Measure::ChordWidth => chord_width_to_radius(v.max(0.0), dihedral_rad),
    };
    if let Some(c) = law.constant() {
        let v = convert(c);
        return (v, v);
    }
    let mut lo = f64::INFINITY;
    let mut hi = 0.0_f64;
    let pieces = law.pieces();
    for j in 0..pieces {
        for &v in law.values(j) {
            if v.is_finite() {
                let r = convert(v);
                lo = lo.min(r);
                hi = hi.max(r);
            }
        }
    }
    if !lo.is_finite() {
        let fallback = convert(law.largest());
        return (fallback, fallback);
    }
    (lo, hi.max(lo))
}

/// Evaluate a piecewise Bernstein [`EdgeLaw`] at normalized parameter `tau` in `[0, 1]`.
#[must_use]
pub fn evaluate_edge_law(law: &EdgeLaw, tau: f64) -> f64 {
    if let Some(c) = law.constant() {
        return c.max(0.0);
    }
    let t = tau.clamp(0.0, 1.0);
    let pieces = law.pieces();
    if pieces == 0 {
        return law.largest().max(0.0);
    }
    let breaks = law.breaks();
    let mut piece = pieces.saturating_sub(1);
    for j in 0..pieces {
        let b_hi = breaks.get(j + 1).copied().unwrap_or(1.0);
        if t <= b_hi {
            piece = j;
            break;
        }
    }
    let b0 = breaks.get(piece).copied().unwrap_or(0.0);
    let b1 = breaks.get(piece + 1).copied().unwrap_or(1.0);
    let span = (b1 - b0).abs();
    let local = if span > 1.0e-12 {
        ((t - b0) / span).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let vals = law.values(piece);
    eval_bernstein(vals, local).max(0.0)
}

fn eval_bernstein(vals: &[f64], u: f64) -> f64 {
    let mut buf = [0.0_f64; 4];
    let n = vals.len().min(4);
    if n == 0 {
        return 0.0;
    }
    for (dst, &src) in buf.iter_mut().take(n).zip(vals.iter().take(n)) {
        *dst = src;
    }
    let om = 1.0 - u;
    for deg in (1..n).rev() {
        for i in 0..deg {
            let a = buf.get(i).copied().unwrap_or(0.0);
            let b = buf.get(i + 1).copied().unwrap_or(0.0);
            if let Some(dst) = buf.get_mut(i) {
                *dst = om * a + u * b;
            }
        }
    }
    buf.first().copied().unwrap_or(0.0)
}

fn law_max_over(law: &EdgeLaw, tau_lo: f64, tau_hi: f64, dihedral_rad: f64) -> f64 {
    let convert = |v: f64| match law.measure() {
        Measure::Radius => v.max(0.0),
        Measure::ChordWidth => chord_width_to_radius(v.max(0.0), dihedral_rad),
    };
    if let Some(c) = law.constant() {
        return convert(c);
    }
    let pieces = law.pieces();
    if pieces == 0 {
        return convert(law.largest());
    }
    let breaks = law.breaks();
    let mut hi = 0.0_f64;
    let mut hit_any = false;
    for j in 0..pieces {
        let b0 = breaks.get(j).copied().unwrap_or(0.0);
        let b1 = breaks.get(j + 1).copied().unwrap_or(1.0);
        if b1 < tau_lo - 1.0e-12 || b0 > tau_hi + 1.0e-12 {
            continue;
        }
        let span = b1 - b0;
        let (u0, u1) = if span > 1.0e-12 {
            (
                ((tau_lo - b0) / span).clamp(0.0, 1.0),
                ((tau_hi - b0) / span).clamp(0.0, 1.0),
            )
        } else {
            (0.0, 1.0)
        };
        let sub_max = bernstein_subinterval_max(law.values(j), u0.min(u1), u0.max(u1));
        if sub_max.is_finite() {
            hi = hi.max(convert(sub_max));
            hit_any = true;
        }
    }
    if hit_any { hi } else { convert(law.largest()) }
}

/// Proved convex-hull upper bound on a Bernstein polynomial `vals` over `[u0, u1] ⊆ [0, 1]`
/// via exact de Casteljau subdivision.
fn bernstein_subinterval_max(vals: &[f64], u0: f64, u1: f64) -> f64 {
    let n = vals.len();
    if n == 0 {
        return 0.0;
    }
    if n > 4 {
        return vals
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .fold(0.0_f64, f64::max);
    }
    let mut coeffs = [0.0_f64; 4];
    for (dst, &src) in coeffs.iter_mut().take(n).zip(vals.iter().take(n)) {
        *dst = src;
    }
    // Split off [u0, 1] first, then keep [0, (u1 - u0) / (1 - u0)] of the right half.
    if u0 > 1.0e-12 {
        let (_, right) = de_casteljau_split(&coeffs, n, u0);
        coeffs = right;
        let rem = 1.0 - u0;
        let rel_u1 = if rem > 1.0e-12 {
            ((u1 - u0) / rem).clamp(0.0, 1.0)
        } else {
            0.0
        };
        if rel_u1 < 1.0 - 1.0e-12 {
            let (left, _) = de_casteljau_split(&coeffs, n, rel_u1);
            coeffs = left;
        }
    } else if u1 < 1.0 - 1.0e-12 {
        let (left, _) = de_casteljau_split(&coeffs, n, u1);
        coeffs = left;
    }
    coeffs
        .iter()
        .take(n)
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0_f64, f64::max)
}

fn de_casteljau_split(coeffs: &[f64; 4], n: usize, t: f64) -> ([f64; 4], [f64; 4]) {
    let mut work = *coeffs;
    let mut left = [0.0_f64; 4];
    let mut right = [0.0_f64; 4];
    if let (Some(dst), Some(v)) = (left.first_mut(), work.first().copied()) {
        *dst = v;
    }
    if n > 0
        && let (Some(dst), Some(v)) = (right.get_mut(n - 1), work.get(n - 1).copied())
    {
        *dst = v;
    }
    let om = 1.0 - t;
    for r in 1..n {
        for i in 0..(n - r) {
            let a = work.get(i).copied().unwrap_or(0.0);
            let b = work.get(i + 1).copied().unwrap_or(0.0);
            if let Some(dst) = work.get_mut(i) {
                *dst = om * a + t * b;
            }
        }
        if let (Some(dst), Some(v)) = (left.get_mut(r), work.first().copied()) {
            *dst = v;
        }
        if let (Some(dst), Some(v)) = (right.get_mut(n - 1 - r), work.get(n - 1 - r).copied()) {
            *dst = v;
        }
    }
    (left, right)
}

/// Compute the maximum face setback of a [`Chamfer`] without requiring face ordering.
fn chamfer_max_setback(ch: Chamfer, dihedral_rad: f64) -> Option<f64> {
    let [a, b] = chamfer_pair_in_ask_order(ch, dihedral_rad)?;
    Some(a.max(b))
}

fn chamfer_pair_in_ask_order(ch: Chamfer, dihedral_rad: f64) -> Option<[f64; 2]> {
    match ch {
        Chamfer::Equal(d) => {
            let v = d.mm();
            (v.is_finite() && v > 1.0e-7).then_some([v, v])
        }
        Chamfer::Distances { first, second, .. } => {
            let (a, b) = (first.mm(), second.mm());
            if !a.is_finite() || !b.is_finite() || a <= 1.0e-7 || b <= 1.0e-7 {
                return None;
            }
            Some([a, b])
        }
        Chamfer::Offsets { first, second, .. } => {
            let (r0, r1) = (first.mm(), second.mm());
            let s = fmath::sin(dihedral_rad);
            let c = fmath::cos(dihedral_rad);
            if !r0.is_finite() || !r1.is_finite() || r0 <= 1.0e-7 || r1 <= 1.0e-7 || s <= 1.0e-6 {
                return None;
            }
            let d0 = (r1 + r0 * c) / s;
            let d1 = (r0 + r1 * c) / s;
            if !d0.is_finite() || !d1.is_finite() || d0 <= 1.0e-7 || d1 <= 1.0e-7 {
                return None;
            }
            Some([d0, d1])
        }
        Chamfer::DistanceAngle {
            distance, angle, ..
        } => {
            let d = distance.mm();
            let opp = PI - dihedral_rad - angle;
            if !d.is_finite() || d <= 1.0e-7 || !opp.is_finite() || opp <= 0.0 || angle <= 0.0 {
                return None;
            }
            let sin_opp = fmath::sin(opp);
            if !sin_opp.is_finite() || sin_opp <= 0.0 {
                return None;
            }
            let other = d * fmath::sin(angle) / sin_opp;
            if !other.is_finite() || other <= 1.0e-7 {
                return None;
            }
            Some([d, other])
        }
    }
}

/// Resolve per-face chamfer setbacks `[d0, d1]` aligned with `faces = [f0, f1]`.
pub(crate) fn chamfer_setbacks(
    size: &Size,
    faces: [FaceId; 2],
    dihedral_rad: f64,
) -> Option<[f64; 2]> {
    let Size::Chamfer(ch) = *size else {
        return None;
    };
    let [a, b] = chamfer_pair_in_ask_order(ch, dihedral_rad)?;
    match ch {
        Chamfer::Equal(_) => Some([a, b]),
        Chamfer::Distances { along, .. }
        | Chamfer::Offsets { along, .. }
        | Chamfer::DistanceAngle { along, .. } => {
            if along == faces[0] {
                Some([a, b])
            } else if along == faces[1] {
                Some([b, a])
            } else {
                None
            }
        }
    }
}
