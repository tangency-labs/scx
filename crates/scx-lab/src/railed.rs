// Written for solidcorex. Apache-2.0.
//! Lofts held to guide rails in the case lab (PF7396): the solid loft through two or more planar
//! profiles, each in its own frame's `x, y` plane, along 1 to 16 rails, as SolidCraft's Loft
//! feature builds it with guide curves.
//!
//! A script writes `rail_loft([frames], [profiles], [rails])`, each rail the points of a
//! polyline through every section, or with a last `#{ fit: "stretch", wires: "nurbs" }`: `fit`
//! how one or two rails size a station (`"scale"`, the default, or `"stretch"`), `wires` how a
//! section is drawn (`"pieces"`, the default: its lines and arcs; `"nurbs"`: one NURBS curve of
//! degree 1 round it, for profiles of straight pieces only).
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `wires: "pieces"` | `scx_make::loft::loft_rails` of one `Section` per profile | `solidcore_ops::sweep::railed::loft_rails` of the profiles' pieces placed by their frames |
//! | `wires: "nurbs"` | `scx_make::loft::loft_rails_space`, capped, of one planar curve per profile | the same `loft_rails` of one curve per profile |
//!
//! Both hold the guided edges to SolidCraft's tolerance, `1e-4` of the loft's size: scx's is the
//! diagonal of the box round the rails' points ([`Railed::tolerance`]), the pin's its own
//! relative one. The pin pairs the sections' pieces in order, so the profiles have as many
//! pieces each; SolidCraft's matching before the kernel is not repeated here.

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::RailFit;
use scx_make::loft::{
    CurveSection, Loft as How, LoftRules, Section, SpaceEnds, loft_rails, loft_rails_space,
};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::case::Place;
use crate::run::{NotMade, frame};
use crate::taper::{Piece, Profile};

/// A loft held to rails, a primitive of the recipe ([module](self)).
#[derive(Debug, Clone, PartialEq)]
pub struct Railed {
    /// The sections, first to last: each its frame and its profile in the frame's plane.
    pub sections: Vec<(Place, Profile)>,
    /// The rails, each a polyline's points in world coordinates.
    pub rails: Vec<Vec<[f64; 3]>>,
    /// Whether one or two rails stretch a station toward them only, not both ways.
    pub stretch: bool,
    /// Whether each section is one NURBS curve.
    pub nurbs: bool,
}

impl Railed {
    /// Section `k`'s corners in world coordinates, closed back to the first; `None` for a
    /// degenerate frame, a profile that makes no region or one with a piece not straight.
    #[must_use]
    pub fn outline(&self, k: usize) -> Option<Vec<[f64; 3]>> {
        let (at, profile) = self.sections.get(k)?;
        let f = frame(at)?;
        let pieces = profile.pieces()?;
        let world = |p: [f64; 2]| f.to_world(Point3::new(p[0], p[1], 0.0)).to_array();
        let mut out = Vec::with_capacity(pieces.len() + 1);
        for piece in &pieces {
            let Piece::Line { start, .. } = piece else {
                return None;
            };
            out.push(world(*start));
        }
        let first = *out.first()?;
        out.push(first);
        Some(out)
    }

    /// How far (mm) a guided edge may stray from its rail: `1e-4` of the diagonal of the box
    /// round the rails' points, at least 1e-6 (SolidCraft's rule; the rails pass through every
    /// section).
    #[must_use]
    pub fn tolerance(&self) -> f64 {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in self.rails.iter().flatten() {
            for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
        let [x, y, z] = [0, 1, 2].map(|i| match (lo.get(i), hi.get(i)) {
            (Some(l), Some(h)) if h >= l => h - l,
            _ => 0.0,
        });
        (1e-4 * fmath::hypot(fmath::hypot(x, y), z)).max(1e-6)
    }
}

/// The polyline through `points` as a clamped NURBS curve of degree 1 on the integers; `None`
/// for fewer than two points or a value not finite.
fn polyline(points: &[[f64; 3]]) -> Option<NurbsCurve<3>> {
    let last = points.len().checked_sub(1).filter(|&n| n > 0)?;
    #[allow(clippy::cast_precision_loss)] // a script's points, far under 2^53
    let at = |i: usize| i as f64;
    let knots: Vec<f64> = core::iter::once(0.0)
        .chain((0..=last).map(at))
        .chain(core::iter::once(at(last)))
        .collect();
    NurbsCurve::new(KnotVector::new(1, knots).ok()?, points.to_vec(), None).ok()
}

/// `l` built on scx. A failure is node `node`'s, by the kernel's name: `lab_frame_degenerate`,
/// `lab_profile_degenerate`, `lab_rail_degenerate` or the loft's [`scx_make::MakeError`].
///
/// # Errors
///
/// As above.
pub fn build(l: &Railed, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let rails: Vec<NurbsCurve<3>> = l
        .rails
        .iter()
        .map(|r| polyline(r))
        .collect::<Option<_>>()
        .ok_or_else(|| named("refused", "lab_rail_degenerate"))?;
    let tolerance = Accuracy::new(Length::from_mm(l.tolerance()))
        .ok_or_else(|| named("refused", "lab_rail_degenerate"))?;
    let fit = if l.stretch {
        RailFit::Stretch
    } else {
        RailFit::Scale
    };
    let made = if l.nurbs {
        let mut sections = Vec::with_capacity(l.sections.len());
        for (k, (at, _)) in l.sections.iter().enumerate() {
            let f = frame(at).ok_or_else(|| named("refused", "lab_frame_degenerate"))?;
            let curve = l
                .outline(k)
                .and_then(|p| polyline(&p))
                .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
            sections.push(CurveSection {
                curve,
                plane: Some((f.origin(), f.z())),
            });
        }
        loft_rails_space(&sections, &rails, fit, tolerance, SpaceEnds::Capped, cx).map(|m| m.body)
    } else {
        let mut sections = Vec::with_capacity(l.sections.len());
        for (at, profile) in &l.sections {
            let f = frame(at).ok_or_else(|| named("refused", "lab_frame_degenerate"))?;
            let segments = profile
                .segments()
                .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
            sections.push(Section::new(f, segments));
        }
        loft_rails(
            &sections,
            &How::new(LoftRules::as_saved()),
            &rails,
            fit,
            tolerance,
            cx,
        )
        .map(|m| m.body)
    };
    made.map_err(|e| named(e.kind().name(), e.name()))
}
