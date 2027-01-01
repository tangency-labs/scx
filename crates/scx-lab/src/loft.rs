// Written for solidcorex. Apache-2.0.
//! Lofts in the case lab (PF6126): the solid loft from one planar profile to another, each in
//! its own frame's `x, y` plane, leaving the first and arriving at the last at an angle, as
//! SolidCraft's Loft feature builds it with its end angles and strengths.
//!
//! A script writes `loft(frame_a, profile_a, frame_b, profile_b)` (a free loft) or
//! `loft(frame_a, profile_a, frame_b, profile_b, #{ leave: [a0, a1], strength: [s0, s1],
//! limit_swell: true, hold: "points" })`:
//! `a0` / `a1` the angle (degrees) the loft leaves the first section and arrives at the last,
//! turned from the free loft's way towards the section's outward normal (positive) or in over
//! it, `()` for no condition at that end (angle 0); `s0` / `s1` each end's strength (default
//! 1); `limit_swell` whether the walls are kept near the free loft (PF6128: scx's
//! [`scx_make::loft::Swell::Limited`], for a section with a very narrow corner) or swell as far
//! as those angles carry them (`false`, the default); `hold` where the angles are held, all along
//! each end (`"all"`, the default) or at the control points only, as before PF8131 (`"points"`,
//! [`scx_make::loft::LeaveRule::ControlPoints`], and with it the sections as they are drawn, without
//! [`scx_make::loft::LoftRules::whole_curves`]). The pin has neither option: it holds the angles at the
//! control points and swells as far as they carry it. `through: [[frame, profile], ...]` are sections
//! between the two, in order, and `rules` which rules scx makes the loft by: a new loft's (`"new"`, the
//! default, [`scx_make::loft::LoftRules::for_new_loft`]) or those of one saved before
//! they came (`"saved"`, [`scx_make::loft::LoftRules::as_saved`]). The pin has the first alone. Each kernel refuses an angle past 85 degrees or a strength not above 0
//! and below 3. The profiles are the tapered extrusion's ([`crate::taper::Profile`]: `disc`, `polygon`, `arcs`,
//! ...), the same pieces on both kernels.
//!
//! `loft_seams(shape)` picks the edges the loft made between two walls at a corner of its first
//! section: the edges of `shape`'s descendants of a loft with one end on a corner of that
//! loft's first profile (two pieces meeting there with different tangents) and the other off
//! the first section's plane ([`Loft::is_seam`]), so the smooth seam at a split arc's middle
//! and the caps' edges are never taken.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `loft(...)` | `scx_make::loft::loft` of one [`scx_make::loft::Section`] per profile in its frame, [`scx_make::loft::LoftEnd::Leave`] at both ends unless both are free, [`scx_make::loft::Loft::with_limited_swell`] and [`scx_make::loft::Loft::with_leave_rule`] where asked | `solidcore_ops::sweep::loft_leaving` of the profiles' curves placed by their frames, degree 1 (two sections), capped, unless both ends are free: `solidcore_ops::sweep::loft` |
//!
//! Both kernels match the two sections themselves (the pin in its skin, scx in its pairing);
//! SolidCraft's own matching in the app (its pin route re-splits the sections before the
//! kernel) is not repeated here.

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::loft::{Leave, LeaveRule, Loft as How, LoftEnd, LoftRules, Section};
use scx_num::vector3d::Point3;

use crate::case::Place;
use crate::run::{NotMade, frame};
use crate::taper::Profile;

/// How close (mm, over the larger of 1 and the point's distance from the origin) a vertex lies
/// to a corner of the first section, or to its plane, to be on it: both kernels put a loft's
/// vertices on the section's points within a few roundings, and a seam's other end lies a
/// section's spacing away, so any gap far above the roundings and far below a modelled length
/// does.
pub const SEAM_AT: f64 = 1e-6;

/// Two pieces meet at a corner where the sine of the angle between their tangents there
/// exceeds this, or they turn back: a profile's pieces that run on smoothly (a split arc's
/// two halves) meet at one angle, computed once, so a corner turns by far more.
const SMOOTH: f64 = 1e-9;

/// A loft between two profiles, a primitive of the recipe ([module](self)).
#[derive(Debug, Clone, PartialEq)]
pub struct Loft {
    /// Each section's frame: its profile in the frame's `x, y` plane.
    pub at: [Place; 2],
    /// The two profiles, first and last.
    pub profiles: [Profile; 2],
    /// The sections between those two, in order.
    pub through: Vec<(Place, Profile)>,
    /// Whether scx makes it by the rules of a loft saved before the new ones came ([module](self)).
    pub saved: bool,
    /// The angle at each end, degrees (0: no condition).
    pub leave: [f64; 2],
    /// The strength at each end (1: no condition).
    pub strength: [f64; 2],
    /// Whether scx keeps the walls near the free loft ([module](self)).
    pub limited: bool,
    /// Whether scx holds the angles at the sections' control points only, as lofts were made before
    /// `PF8131` ([module](self)).
    pub at_points: bool,
}

impl Loft {
    /// The sections in order, the first and the last among them.
    pub fn sections(&self) -> impl Iterator<Item = (&Place, &Profile)> {
        let ([a, b], [p, q]) = (&self.at, &self.profiles);
        let between = self.through.iter().map(|(at, profile)| (at, profile));
        core::iter::once((a, p))
            .chain(between)
            .chain(core::iter::once((b, q)))
    }

    /// Whether neither end asks anything of the loft: angle 0 and strength 1 at both.
    #[must_use]
    pub fn is_free(&self) -> bool {
        self.leave == [0.0; 2] && self.strength == [1.0; 2]
    }

    /// The corners of the first profile, where two of its pieces meet with different tangents,
    /// in world coordinates; empty where its frame is degenerate or it makes no region.
    #[must_use]
    pub fn corners(&self) -> Vec<[f64; 3]> {
        let [at, _] = &self.at;
        let [profile, _] = &self.profiles;
        let (Some(f), Some(pieces)) = (frame(at), profile.pieces()) else {
            return Vec::new();
        };
        let n = pieces.len();
        (0..n)
            .filter_map(|i| {
                let (a, b) = (pieces.get(i)?, pieces.get((i + 1) % n)?);
                let ([_, ta], [tb, _]) = (a.tangents()?, b.tangents()?);
                let sin = ta[0] * tb[1] - ta[1] * tb[0];
                let dot = ta[0] * tb[0] + ta[1] * tb[1];
                let corner = sin.abs() > SMOOTH || dot < 0.0;
                let p = match *a {
                    crate::taper::Piece::Line { end, .. }
                    | crate::taper::Piece::Arc { end, .. }
                    | crate::taper::Piece::Cubic { end, .. }
                    | crate::taper::Piece::Conic { end, .. } => end,
                    crate::taper::Piece::Circle { .. } => return None,
                };
                corner.then(|| f.to_world(Point3::new(p[0], p[1], 0.0)).to_array())
            })
            .collect()
    }

    /// Whether an edge with ends `ends` is a corner seam ([module](self)): one end on a corner
    /// of the first section (`corners`, [`Loft::corners`]), the other off its plane, each within
    /// [`SEAM_AT`].
    #[must_use]
    pub fn is_seam(&self, corners: &[[f64; 3]], ends: [[f64; 3]; 2]) -> bool {
        let Some(f) = frame(&self.at[0]) else {
            return false;
        };
        let scale = |p: [f64; 3]| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt().max(1.0);
        let on_corner = |p: [f64; 3]| {
            corners.iter().any(|c| {
                let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
                (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() <= SEAM_AT * scale(p)
            })
        };
        let off_plane = |p: [f64; 3]| {
            let local = f.to_local(Point3::new(p[0], p[1], p[2])).to_array();
            local[2].abs() > SEAM_AT * scale(p)
        };
        let [a, b] = ends;
        (on_corner(a) && off_plane(b)) || (on_corner(b) && off_plane(a))
    }
}

/// `l` built on scx: one section per profile in its frame, both ends left as `l` says. A
/// failure is node `node`'s, by the kernel's name: `lab_frame_degenerate`,
/// `lab_profile_degenerate` or the loft's [`scx_make::MakeError`].
///
/// # Errors
///
/// As above.
pub fn build(l: &Loft, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let mut sections = Vec::with_capacity(2 + l.through.len());
    for (at, profile) in l.sections() {
        let f = frame(at).ok_or_else(|| named("refused", "lab_frame_degenerate"))?;
        let segments = profile
            .segments()
            .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
        sections.push(Section::new(f, segments));
    }
    let mut how = How::new(if l.saved {
        LoftRules::as_saved()
    } else {
        LoftRules::for_new_loft()
    });
    if !l.is_free() {
        let [a, b] = [0, 1].map(|k| {
            LoftEnd::Leave(Leave {
                angle: l.leave.get(k).copied().unwrap_or(0.0).to_radians(),
                strength: l.strength.get(k).copied().unwrap_or(1.0),
            })
        });
        how = how.with_ends(a, b);
    }
    if l.limited {
        how = how.with_limited_swell();
    }
    if l.at_points {
        let drawn = how.rules.with_whole_curves(false);
        how = how
            .with_leave_rule(LeaveRule::ControlPoints)
            .with_rules(drawn);
    }
    scx_make::loft::loft(&sections, &how, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}
