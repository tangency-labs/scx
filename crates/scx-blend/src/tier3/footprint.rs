// Written for solidcorex. Apache-2.0.
//! Effective footprint law `R_eff(tau, theta)` for Tier-3 spatial queries (`D8`).
//!
//! Unifies constant radii, chord widths, chamfers, variable-radius [`EdgeLaw`] curves,
//! and $G^2$/$G^3$/$G^4$ [`Section::Smooth`] dihedral flare scaling into a single
//! footprint query consumed by Gear-1 checks, narrow-band snapshot construction, and
//! exact Tier-3 refinement.

use core::f64::consts::PI;

use scx_brep::FaceId;
use scx_num::fmath;
use scx_surface::blend::{Fullness, Section};

use crate::{BlendAsk, Chamfer, EdgeLaw, Size};

/// Conservative footprint envelope for one asked edge or chain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FootprintRange {
    /// Minimum base rolling radius (or chamfer setback) along the edge.
    pub base_min: f64,
    /// Maximum base rolling radius (or chamfer setback) along the edge.
    pub base_max: f64,
    /// Section rail reach multiplier (`1.0` for rolling-sphere sections including circular,
    /// `EqualArea`, `Unimodal`, and `MiddleRadius`; `1.0 + 0.91 * L` for `Fullness::LeadIn(L)`).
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
        let flare_factor = section_flare_factor(ask.section, dihedral_rad);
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
        let mut range = Self::from_ask(ask, dihedral_rad);
        if let Some([d0, d1]) = chamfer_setbacks(&ask.size, faces, dihedral_rad) {
            let lo = d0.min(d1);
            let hi = d0.max(d1);
            range.base_min = lo;
            range.base_max = hi;
            range.r_eff_min = lo;
            range.r_eff_max = hi;
            range.setback_reach = hi;
            range.face_setbacks = [d0, d1];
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
        let flare = section_flare_factor(ask.section, dihedral_rad);
        (base * flare).max(0.0)
    }
}

/// Exact SCX rail-reach multiplier for [`Section`] (`D8`).
///
/// In `scx_surface::blend::section`, [`Fullness::EqualArea`], [`Fullness::Unimodal`],
/// [`Fullness::MiddleRadius`], and [`Fullness::Saved`] lie on the rolling sphere of radius `r`
/// (`1.0x` rail footprint), whereas [`Fullness::LeadIn`] flares both rails outward by the exact
/// closed-form factor `1.0 + 0.91 * L` (matching `scx_surface::blend::section::lead_in::reach`,
/// e.g. `1.91x` at `LeadIn::USUAL`).
#[must_use]
pub fn section_flare_factor(section: Section, _dihedral_rad: f64) -> f64 {
    match section {
        Section::Smooth {
            fullness: Fullness::LeadIn(lead_in),
            ..
        } => 1.0 + 0.91 * lead_in.get(),
        Section::Smooth { .. } | Section::Circle | Section::Chord | Section::Conic(_) | _ => 1.0,
    }
}

/// Convert a rolling-ball radius `r` and interior dihedral angle `dihedral_rad` into the
/// approximate setback distance along each support face from the sharp edge:
/// `s = r / tan(theta / 2)`.
#[must_use]
pub fn setback_for_radius(r: f64, dihedral_rad: f64) -> f64 {
    let r_pos = r.max(0.0);
    if (dihedral_rad - 0.5 * PI).abs() <= 1.0e-12 {
        return r_pos;
    }
    let half = (0.5 * dihedral_rad).clamp(0.05, 0.5 * PI - 0.05);
    let t = fmath::tan(half).abs().max(0.05);
    (r_pos / t).min(r_pos * 20.0)
}

/// Base radius range `(min, max)` (before `Section::Smooth` flare) for `size`.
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
        Size::Law(law) => evaluate_edge_law(law, tau),
    }
}

fn chord_width_to_radius(width: f64, dihedral_rad: f64) -> f64 {
    let half = (0.5 * dihedral_rad).clamp(0.05, 0.5 * PI - 0.05);
    let c = fmath::cos(half).abs().max(0.05);
    0.5 * width / c
}

fn law_radius_range(law: &EdgeLaw, _dihedral_rad: f64) -> (f64, f64) {
    if let Some(c) = law.constant() {
        let v = c.max(0.0);
        return (v, v);
    }
    let mut lo = f64::INFINITY;
    let mut hi = 0.0_f64;
    let pieces = law.pieces();
    for j in 0..pieces {
        for &v in law.values(j) {
            if v.is_finite() {
                lo = lo.min(v.max(0.0));
                hi = hi.max(v.max(0.0));
            }
        }
    }
    if !lo.is_finite() {
        let fallback = law.largest().max(0.0);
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
            if !d.is_finite() || d <= 1.0e-7 || opp <= 1.0e-4 || angle <= 1.0e-4 {
                return None;
            }
            let other = d * fmath::sin(angle) / fmath::sin(opp);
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
