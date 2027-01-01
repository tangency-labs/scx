// Written for solidcorex. Apache-2.0.
//! Path B — the general hole fill (Várady–Rockwood–Salvi 2011 / Charrot–Gregory `N`-sided
//! corner interpolant, milestones `H1` and `H2`).
//!
//! This module takes a closed loop of `N \ge 3` hole sides — each with its boundary curve,
//! parameter interval, adjacent neighbour surface, outward normal orientation, and desired
//! continuity order (`G0`, `G1`, or `G2`) — together with a viewing axis, and:
//!
//! - evaluates the smooth `N`-sided Gregory corner-interpolant surface `P(p)` and its exact
//!   analytic partial derivatives `(P_x, P_y)` over the regular `N`-gon `\Omega_N` ([`eval`]);
//! - certifies that the surface does not fold (`\mathbf{a} \cdot (P_x \times P_y) > 0`) over
//!   all of `\Omega_N` using rounded interval arithmetic ([`certify`], milestone `H1`);
//! - constructs a watertight `N`-sector degree-`(5, 5)` rational NURBS sheet matching the
//!   outer boundaries exactly (`C^0`), tangent to all outer neighbours (`G^1`), and smooth
//!   across internal spokes and the centre ([`sheet`], milestone `H2`).
//!
//! By design this module reads no [`crate::Plan`], no [`crate::BlendAsk`], and no rules:
//! [`GeneralHoleInput::from_setback_hole`] adapts a [`SetbackHole`] directly into plain
//! boundary geometry.

use core::fmt;

use scx_base::error::ErrorKind;
use scx_brep::{Brep, FaceSide};
use scx_curve::Curve;
use scx_make::PatchError;
use scx_num::budget::{Exhausted, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs_surface::NurbsSurfaceError;
use scx_surface::{Cylinder, Plane, Surface};

use crate::fill::spring_outward;
use crate::setback::{SectionForm, SetbackHole, SpringForm};

pub mod certify;
pub mod eval;
pub mod sheet;

#[cfg(test)]
mod tests;

/// Continuity order requested across a side of a general hole.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SideOrder {
    /// Position continuity only (e.g. a kept sharp edge).
    G0,
    /// Tangent-plane continuity across the boundary.
    G1,
    /// Curvature continuity across the boundary (requires `N \ge 4` sides).
    G2,
}

/// One side of a general hole boundary loop.
#[derive(Debug, Clone)]
pub struct HoleSide {
    /// The boundary curve, traversing from the corner with side `i - 1` at `over.min()` to
    /// the corner with side `i + 1` at `over.max()`.
    pub curve: Curve,
    /// Parameter interval of [`Self::curve`] in loop order.
    pub over: Extent1d,
    /// The adjacent surface that meets the fill along this side.
    pub neighbour: Surface,
    /// Whether [`Self::neighbour`]'s natural normal points opposite to the solid's outward
    /// normal (`true` negates the natural normal to obtain the outward solid normal).
    pub outward_flip: bool,
    /// Requested smoothness order across this side.
    pub order: SideOrder,
}

/// Self-contained geometric input for the general hole fill.
#[derive(Debug, Clone)]
pub struct GeneralHoleInput {
    /// The `N \ge 3` sides of the closed hole boundary, in loop order.
    pub sides: Vec<HoleSide>,
    /// Unit axis along which the unfolded surface orientation `\mathbf{a} \cdot (P_x \times P_y)`
    /// must remain strictly positive over the regular `N`-gon domain `\Omega_N`.
    pub axis: UnitVec3,
}

/// Result of the interval-arithmetic no-fold certificate ([`certify::certify_no_fold`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoFoldCert {
    /// `true` if `\mathbf{a} \cdot (P_x \times P_y) > 0` was certified over the entire domain;
    /// `false` if a fold or degeneracy was found (or the box shrank below the subdivision floor).
    pub proved: bool,
    /// Total number of box evaluations / subdivisions performed.
    pub steps: u64,
    /// Minimum certified lower bound on `\mathbf{a} \cdot (P_x \times P_y)` across all proved
    /// leaf boxes (or the refuting/failing value when `proved == false`).
    pub min_dot_lo: f64,
}

/// Why a general hole input, certificate, or sheet could not be built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GeneralHoleError {
    /// Fewer than 3 sides were provided.
    TooFewSides {
        /// Number of sides given.
        count: usize,
    },
    /// At least one side asked for [`SideOrder::G2`] on a hole with fewer than 4 sides.
    G2NeedsFourSides {
        /// Number of sides given.
        count: usize,
    },
    /// Adjacent sides do not meet continuously at their shared corner.
    DiscontinuousCorner {
        /// Index of the side whose end fails to meet the next side's start.
        side: usize,
        /// Euclidean gap between the two endpoints, in mm.
        gap: f64,
    },
    /// A side has a zero-length parameter interval or degenerate tangent.
    DegenerateBoundary {
        /// Index of the degenerate side.
        side: usize,
    },
    /// No consistent viewing axis could be determined from the hole boundary and neighbours.
    NoCommonAxis,
    /// A side's section, spring, or neighbour surface form is not yet supported.
    UnsupportedSide {
        /// Index of the unsupported side.
        side: usize,
    },
    /// The no-fold certificate did not prove the surface fold-free.
    NotProved {
        /// Steps spent before refusal.
        steps: u64,
        /// Minimum certified lower bound (or refuting midpoint value).
        min_dot_lo: f64,
    },
    /// Failed to construct one of the sector NURBS surfaces.
    Surface(Box<NurbsSurfaceError>),
    /// Failed to assemble the topological sheet B-rep.
    Sheet(Box<PatchError>),
    /// The caller's work budget was exhausted.
    Exhausted(Exhausted),
    /// The caller cancelled the operation.
    Stopped,
}

impl GeneralHoleError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooFewSides { .. }
            | Self::DiscontinuousCorner { .. }
            | Self::DegenerateBoundary { .. }
            | Self::NoCommonAxis
            | Self::NotProved { .. } => ErrorKind::Refused,
            Self::G2NeedsFourSides { .. } | Self::UnsupportedSide { .. } => ErrorKind::Unsupported,
            Self::Surface(_) | Self::Sheet(_) => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// Stable machine-readable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFewSides { .. } => "general_hole_too_few_sides",
            Self::G2NeedsFourSides { .. } => "general_hole_g2_needs_four_sides",
            Self::DiscontinuousCorner { .. } => "general_hole_discontinuous_corner",
            Self::DegenerateBoundary { .. } => "general_hole_degenerate_boundary",
            Self::NoCommonAxis => "general_hole_no_common_axis",
            Self::UnsupportedSide { .. } => "general_hole_unsupported_side",
            Self::NotProved { .. } => "general_hole_not_proved",
            Self::Surface(_) => "general_hole_surface",
            Self::Sheet(_) => "general_hole_sheet",
            Self::Exhausted(_) => "general_hole_exhausted",
            Self::Stopped => "general_hole_stopped",
        }
    }
}

impl fmt::Display for GeneralHoleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewSides { count } => {
                write!(f, "general hole: expected at least 3 sides, got {count}")
            }
            Self::G2NeedsFourSides { count } => {
                write!(
                    f,
                    "general hole: G2 continuity requires at least 4 sides, got {count}"
                )
            }
            Self::DiscontinuousCorner { side, gap } => {
                write!(
                    f,
                    "general hole: corner after side {side} has gap {gap:.3e} mm"
                )
            }
            Self::DegenerateBoundary { side } => {
                write!(f, "general hole: side {side} has a degenerate boundary")
            }
            Self::NoCommonAxis => {
                write!(f, "general hole: could not determine a viewing axis")
            }
            Self::UnsupportedSide { side } => {
                write!(f, "general hole: side {side} uses an unsupported form")
            }
            Self::NotProved { steps, min_dot_lo } => {
                write!(
                    f,
                    "general hole: no-fold proof failed after {steps} steps (min_dot_lo = {min_dot_lo:.3e})"
                )
            }
            Self::Surface(e) => write!(f, "general hole: sector surface: {e}"),
            Self::Sheet(e) => write!(f, "general hole: sheet build: {e}"),
            Self::Exhausted(e) => write!(f, "general hole: {e}"),
            Self::Stopped => write!(f, "general hole: stopped"),
        }
    }
}

impl std::error::Error for GeneralHoleError {}

impl scx_brep::Located for GeneralHoleError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Sheet(e) => e.loci(),
            _ => Vec::new(),
        }
    }
}

impl From<Exhausted> for GeneralHoleError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for GeneralHoleError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl From<NurbsSurfaceError> for GeneralHoleError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(Box::new(e))
    }
}

impl From<PatchError> for GeneralHoleError {
    fn from(e: PatchError) -> Self {
        Self::Sheet(Box::new(e))
    }
}

impl GeneralHoleInput {
    /// Builds a [`GeneralHoleInput`] from a [`SetbackHole`] on `body`.
    ///
    /// Reads the `2n` alternating round end sections (circular arcs with their round cylinders,
    /// or chamfer chords with their planes) and face springs (parabolas with their face planes)
    /// directly from `hole` and `body`, reading no [`crate::Plan`], no [`crate::BlendAsk`], and
    /// no blend rules.
    pub fn from_setback_hole(body: &Brep, hole: &SetbackHole) -> Result<Self, GeneralHoleError> {
        let m = hole.sections.len();
        if m == 0 || m != hole.springs.len() {
            return Err(GeneralHoleError::TooFewSides {
                count: hole.sections.len() + hole.springs.len(),
            });
        }
        let n = 2 * m;
        if n < 3 {
            return Err(GeneralHoleError::TooFewSides { count: n });
        }

        let mut sides = Vec::with_capacity(n);
        let mut outward_sum = Vec3::ZERO;
        let mut corners = Vec::with_capacity(n);

        for k in 0..m {
            let section = hole
                .sections
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let spring = hole
                .springs
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;
            let prev_spring = hole
                .springs
                .get((k + m - 1) % m)
                .ok_or(GeneralHoleError::TooFewSides { count: n })?;

            // --- Side 2k: round end section ---
            let side_idx = 2 * k;
            let (sec_surface, sec_flip, sec_order) = match section.form {
                SectionForm::Arc { centre, radius } => {
                    let z = section
                        .along
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let radial = section.ends[0] - centre;
                    let x = (radial - z.as_vec() * radial.dot(z.as_vec()))
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let frame = Frame::new(centre, z.as_vec(), x.as_vec())
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let cyl = Cylinder::new(frame, radius, Sense::Forward)
                        .map_err(|_| GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let face_out = spring_outward(body, section.faces[0], prev_spring.normals[1])
                        .ok_or(GeneralHoleError::UnsupportedSide { side: side_idx })?;
                    let flip = x.as_vec().dot(face_out) < 0.0;
                    // Outward normal at arc midpoint contributes to viewing axis.
                    let mid_pt = section.curve.point(section.over.mid());
                    let mid_rad = mid_pt - centre;
                    let mid_proj = mid_rad - z.as_vec() * mid_rad.dot(z.as_vec());
                    if let Some(mid_n) = mid_proj.normalized() {
                        outward_sum += if flip {
                            -mid_n.as_vec()
                        } else {
                            mid_n.as_vec()
                        };
                    }
                    (Surface::Cylinder(cyl), flip, SideOrder::G1)
                }
                SectionForm::Chord { normal } => {
                    let z = normal
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let x = (section.ends[1] - section.ends[0])
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let frame = Frame::new(section.ends[0], z.as_vec(), x.as_vec())
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let plane = Plane::new(frame);
                    outward_sum += z.as_vec();
                    (Surface::Plane(plane), false, SideOrder::G0)
                }
                _ => return Err(GeneralHoleError::UnsupportedSide { side: side_idx }),
            };

            sides.push(HoleSide {
                curve: section.curve.clone(),
                over: section.over,
                neighbour: sec_surface,
                outward_flip: sec_flip,
                order: sec_order,
            });
            corners.push(section.ends[1]);

            // --- Side 2k + 1: spring curve on adjacent face ---
            let sp_idx = 2 * k + 1;
            match spring.form {
                SpringForm::Parabola { .. } | SpringForm::Cubic { .. } | SpringForm::Arc { .. } => {
                }
                _ => return Err(GeneralHoleError::UnsupportedSide { side: sp_idx }),
            }
            let face_id = spring.faces[0];
            let face = body
                .face(face_id)
                .ok_or(GeneralHoleError::UnsupportedSide { side: sp_idx })?;
            let face_surface = face.surface().clone();
            let face_out = spring_outward(body, face_id, spring.normals[0])
                .ok_or(GeneralHoleError::UnsupportedSide { side: sp_idx })?;
            let sp_flip = match &face_surface {
                Surface::Plane(p) => p.frame().z().as_vec().dot(face_out) < 0.0,
                _ => face.shell(FaceSide::Front).region().is_solid(),
            };
            outward_sum += face_out;

            sides.push(HoleSide {
                curve: spring.curve.clone(),
                over: spring.over,
                neighbour: face_surface,
                outward_flip: sp_flip,
                order: SideOrder::G1,
            });
            corners.push(spring.ends[1]);
        }

        let outward_axis = outward_sum
            .normalized()
            .ok_or(GeneralHoleError::NoCommonAxis)?;

        // Determine loop winding relative to `outward_axis` using the polygon signed-area
        // vector so that `axis . (P_x x P_y) > 0` matches the domain's CCW parameterization.
        let centroid = corners
            .iter()
            .fold(Vec3::ZERO, |acc, &pt| acc + pt.to_vec())
            * (1.0 / (n as f64));
        let mut area_vec = Vec3::ZERO;
        for i in 0..n {
            let a = corners
                .get(i)
                .ok_or(GeneralHoleError::NoCommonAxis)?
                .to_vec()
                - centroid;
            let b = corners
                .get((i + 1) % n)
                .ok_or(GeneralHoleError::NoCommonAxis)?
                .to_vec()
                - centroid;
            area_vec += a.cross(b);
        }
        let axis_vec = if area_vec.dot(outward_axis.as_vec()) >= 0.0 {
            outward_axis.as_vec()
        } else {
            -outward_axis.as_vec()
        };
        let axis = axis_vec
            .normalized()
            .ok_or(GeneralHoleError::NoCommonAxis)?;

        Ok(Self { sides, axis })
    }
}
