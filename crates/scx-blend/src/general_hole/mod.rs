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
use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_brep::{Brep, Entity, FaceId, FaceSide, Located, Locus, VertexId};
use scx_curve::Curve;
use scx_make::PatchError;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurfaceError;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, SurfaceError};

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
    /// Optional body face associated with [`Self::neighbour`], used for error locations.
    pub face: Option<FaceId>,
    /// Optional certified constant natural surface normal (aligned with `S_u x S_v`) along this
    /// side when [`Self::neighbour`] is a [`Surface::Nurbs`] already proved constant-normal over
    /// the side (e.g. by [`crate::setback::flat_on::flat_on`]).
    pub proved_normal: Option<Vec3>,
}

/// Default maximum allowed hollow depth below the convex hull on a same-sign corner, in mm
/// (`1e-5 mm`; a certified depth equal to `1e-5 mm` is accepted, strictly greater is refused).
pub const BULGE_HOLLOW_LIMIT: f64 = 1.0e-5;

/// Self-contained geometric input for the general hole fill.
#[derive(Debug, Clone)]
pub struct GeneralHoleInput {
    /// The `N \ge 3` sides of the closed hole boundary, in loop order.
    pub sides: Vec<HoleSide>,
    /// Unit axis along which the unfolded surface orientation `\mathbf{a} \cdot (P_x \times P_y)`
    /// must remain strictly positive over the regular `N`-gon domain `\Omega_N`.
    pub axis: UnitVec3,
    /// Corner continuity tolerance for side-to-side gaps (typically `Document::resolution().approx()`).
    pub tolerance: Length,
    /// Maximum allowed hollow depth on a same-sign corner (defaults to [`BULGE_HOLLOW_LIMIT`],
    /// `1e-5 mm`; depths up to and including this limit are accepted).
    pub hollow_limit: Length,
    /// Optional same-sign convexity target (`None` on mixed-sign or flat holes).
    ///
    /// Points into the material at an all-convex corner and out of it at an all-concave corner
    /// (matching [`crate::planar_fill::certify`]): the built sheet must bend away from this axis
    /// with no hollow deeper than [`Self::hollow_limit`].
    pub bulge_away_from: Option<UnitVec3>,
    /// Optional corner vertex (from [`SetbackHole::vertex`]) carried for refusal locations.
    pub vertex: Option<VertexId>,
    /// Round radii meeting at the corner (from [`SetbackHole::sections`]) carried for refusals.
    pub radii: Vec<Length>,
}

/// Result of an interval-arithmetic no-fold certificate
/// ([`certify::certify_no_fold`] or [`certify::certify_sheet_no_fold`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoFoldCert {
    /// `true` if `\mathbf{a} \cdot (S_u \times S_v) > 0` was certified over the entire domain;
    /// `false` if a fold or degeneracy was found (or the box shrank below the subdivision floor).
    pub proved: bool,
    /// Total number of box evaluations / subdivisions performed.
    pub steps: u64,
    /// Minimum certified lower bound on `\mathbf{a} \cdot (S_u \times S_v)` across all proved
    /// leaf boxes (or the refuting/failing value when `proved == false`).
    pub min_dot_lo: f64,
}

/// Outcome of a continuous same-sign bulge / convexity check ([`certify::certify_sheet_bulge`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BulgeOutcome {
    /// Certified continuously across every sector: either Pass 1 proved the homogeneous curvature
    /// forms nonnegative down to the `-1e-12 * max_abs_coeff` floating-point slack, or Pass 2
    /// proved every point of every sector lies within `hollow_limit` of its own convex hull.
    Proved,
    /// Certified a surface point strictly inside a tetrahedron of actual surface points by more
    /// than `hollow_limit` (measured hollow depth in [`BulgeCert::max_hollow_depth`]).
    Hollow,
    /// Subdivision reached its floor without proving the upper bound or certifying a hollow
    /// witness deeper than `hollow_limit`.
    Undecided,
}

/// Result of a continuous same-sign bulge / convexity certificate on the built rational NURBS nets
/// ([`certify::certify_sheet_bulge`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulgeCert {
    /// `true` iff [`Self::outcome`] is [`BulgeOutcome::Proved`].
    pub proved: bool,
    /// Three-way outcome separating proved convexity, certified hollows, and undecided bounds.
    pub outcome: BulgeOutcome,
    /// Total number of metered Bernstein / supporting-plane subdivision steps performed.
    pub steps: u64,
    /// Certified upper bound on hollow depth when `outcome == Proved` (`0.0` indicates Pass 1
    /// certified the homogeneous curvature forms nonnegative within the `1e-12` relative
    /// coefficient slack), certified tetrahedron depth (`> limit`) when `outcome == Hollow`, or
    /// `0.0` when `outcome == Undecided`.
    pub max_hollow_depth: f64,
    /// Model-space location of the worst hollow (when `Hollow`) or undecided sub-patch (when
    /// `Undecided`).
    pub worst_at: Point3,
}

/// Which half of an outer side `k` (split at its midpoint `M_k`) an outer-seam certificate
/// refers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SideHalf {
    /// First half `[t_0, t_m]`, running from corner `V_{k-1}` (meeting side `k - 1`) to midpoint
    /// `M_k`, carried on sector `k - 1`.
    Left,
    /// Second half `[t_m, t_1]`, running from midpoint `M_k` to corner `V_k` (meeting side
    /// `k + 1`), carried on sector `k`.
    Right,
}

/// Result of post-build continuous outer seam certification ([`certify::certify_outer_seams`]).
#[derive(Debug, Clone, PartialEq)]
pub struct OuterSeamCert {
    /// `true` iff every side requested `G1`, no half-side was skipped, and every side was
    /// certified tangent to its neighbour within [`scx_make::G1_ANGLE`] continuously along both
    /// halves.
    pub all_g1: bool,
    /// Largest certified upper bound on the `G1` normal angle across all checked `G1` half-sides
    /// (radians; `0.0` if no half-side was checked for `G1`).
    pub max_g1_angle: f64,
    /// Largest certified upper bound on the `C0` boundary gap across all approximated
    /// (`!exact_c0`) sides (mm; `0.0` if every outer boundary curve was exact rational
    /// degree `<= 5`).
    pub max_c0_gap: f64,
    /// `G1` half-sides `(side, half)` skipped from the continuous `G1` tangency check because
    /// they terminate at a `G0` chamfer/sharp side where two faces meet at a non-tangent angle.
    /// Empty whenever all sides are `G1`.
    pub skipped_g1_halves: Vec<(usize, SideHalf)>,
    /// Total number of metered outer-seam certification steps performed.
    pub steps: u64,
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
    /// A side asked for [`SideOrder::G2`] curvature continuity, whose sheet construction and seam
    /// certification are not yet implemented.
    G2Unsupported {
        /// Index of the side asking for `G2`.
        side: usize,
        /// Body face of the neighbour, when built from a `Brep`.
        face: Option<FaceId>,
        /// Midpoint of the side in model space.
        at: Point3,
    },
    /// Adjacent sides do not meet continuously within the hole's tolerance at their shared corner.
    DiscontinuousCorner {
        /// Index of the side whose end fails to meet the next side's start.
        side: usize,
        /// Euclidean gap between the two endpoints, in mm.
        gap: f64,
        /// Continuity tolerance that was exceeded, in mm.
        tolerance: f64,
        /// Midpoint of the gap in model space.
        at: Point3,
    },
    /// A side has a zero-length parameter interval or degenerate tangent.
    DegenerateBoundary {
        /// Index of the degenerate side.
        side: usize,
    },
    /// No consistent viewing axis could be determined from the hole boundary and neighbours.
    NoCommonAxis,
    /// A side's section or spring form is not yet supported.
    UnsupportedSide {
        /// Index of the unsupported side.
        side: usize,
    },
    /// A [`SectionForm::Ball`] section has a moving ball centre (its 4 Bezier control points do
    /// not coincide within tolerance), so a single fixed sphere neighbour does not represent it.
    MovingBallSection {
        /// Index of the moving-ball side.
        side: usize,
        /// Maximum distance between the ball's first centre control point and the remaining three,
        /// in mm.
        travel: f64,
        /// Midpoint of the section curve in model space.
        at: Point3,
    },
    /// A side asked for `G1` or `G2` continuity against a neighbour surface whose tangent
    /// constraint is not yet held by the sheet builder.
    UnsupportedSideSurface {
        /// Index of the side whose neighbour surface is not yet held.
        side: usize,
        /// Body face of the neighbour, when built from a `Brep`.
        face: Option<FaceId>,
        /// Midpoint of the side in model space.
        at: Point3,
    },
    /// The no-fold certificate did not prove the surface fold-free.
    NotProved {
        /// Steps spent before refusal.
        steps: u64,
        /// Minimum certified lower bound (or refuting midpoint value).
        min_dot_lo: f64,
    },
    /// A same-sign corner's built sheet was certified hollow (dips strictly below its own convex
    /// hull by more than the hollow limit).
    HollowCorner {
        /// Corner vertex when built from a [`SetbackHole`].
        vertex: Option<VertexId>,
        /// Round radii meeting at the corner, in loop order.
        radii: Vec<Length>,
        /// Certified hollow depth, in mm (strictly greater than `tolerance`).
        depth: f64,
        /// Hollow-depth limit that was exceeded, in mm.
        tolerance: f64,
        /// Location on the sheet where the certified hollow witness was found.
        at: Point3,
    },
    /// The same-sign bulge bound could neither prove convexity within the hollow limit nor certify
    /// a hollow witness before reaching its subdivision floor.
    BulgeUndecided {
        /// Corner vertex when built from a [`SetbackHole`].
        vertex: Option<VertexId>,
        /// Round radii meeting at the corner, in loop order.
        radii: Vec<Length>,
        /// Number of metered bound steps performed before stopping.
        steps: u64,
        /// Hollow-depth limit tested against, in mm.
        limit: f64,
        /// Model-space location of the undecided sub-patch.
        at: Point3,
    },
    /// Post-build continuous `G1` verification along an outer side failed to certify the built
    /// sheet tangent to its neighbour surface within [`scx_make::G1_ANGLE`].
    OuterTangencyExceeded {
        /// Index of the side whose outer tangency exceeded or failed to certify within the limit.
        side: usize,
        /// Body face of the neighbour, when built from a `Brep`.
        face: Option<FaceId>,
        /// Measured normal angle at the worst point, in radians.
        angle_rad: f64,
        /// Maximum allowed tangency angle, in radians ([`scx_make::G1_ANGLE`]).
        limit_rad: f64,
        /// Model-space location of the worst tangency discrepancy.
        at: Point3,
    },
    /// Post-build continuous `C0` verification along a fitted (non-exact) outer boundary side
    /// failed to prove the built edge within the hole's continuity tolerance of the input curve.
    OuterBoundaryGapExceeded {
        /// Index of the side whose fitted outer edge exceeded tolerance.
        side: usize,
        /// Body face of the neighbour, when built from a `Brep`.
        face: Option<FaceId>,
        /// Measured or bounded boundary gap, in mm.
        gap: f64,
        /// Continuity tolerance that was exceeded, in mm.
        limit: f64,
        /// Model-space location on the side.
        at: Point3,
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
            | Self::NotProved { .. }
            | Self::HollowCorner { .. }
            | Self::BulgeUndecided { .. }
            | Self::OuterTangencyExceeded { .. }
            | Self::OuterBoundaryGapExceeded { .. } => ErrorKind::Refused,
            Self::G2NeedsFourSides { .. }
            | Self::G2Unsupported { .. }
            | Self::UnsupportedSide { .. }
            | Self::MovingBallSection { .. }
            | Self::UnsupportedSideSurface { .. } => ErrorKind::Unsupported,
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
            Self::G2Unsupported { .. } => "general_hole_g2_unsupported",
            Self::DiscontinuousCorner { .. } => "general_hole_discontinuous_corner",
            Self::DegenerateBoundary { .. } => "general_hole_degenerate_boundary",
            Self::NoCommonAxis => "general_hole_no_common_axis",
            Self::UnsupportedSide { .. } => "general_hole_unsupported_side",
            Self::MovingBallSection { .. } => "general_hole_moving_ball_section",
            Self::UnsupportedSideSurface { .. } => "general_hole_unsupported_side_surface",
            Self::NotProved { .. } => "general_hole_not_proved",
            Self::HollowCorner { .. } => "general_hole_hollow_corner",
            Self::BulgeUndecided { .. } => "general_hole_bulge_undecided",
            Self::OuterTangencyExceeded { .. } => "general_hole_outer_tangency_exceeded",
            Self::OuterBoundaryGapExceeded { .. } => "general_hole_outer_boundary_gap_exceeded",
            Self::Surface(_) => "general_hole_surface",
            Self::Sheet(_) => "general_hole_sheet",
            Self::Exhausted(_) => "general_hole_exhausted",
            Self::Stopped => "general_hole_stopped",
        }
    }
}

fn fmt_radii_clause(f: &mut fmt::Formatter<'_>, radii: &[Length]) -> fmt::Result {
    if !radii.is_empty() {
        write!(f, " (radii ")?;
        for (i, r) in radii.iter().enumerate() {
            if i > 0 {
                write!(f, ", ")?;
            }
            write!(f, "{}", r.mm())?;
        }
        write!(f, " mm)")?;
    }
    Ok(())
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
            Self::G2Unsupported { side, .. } => {
                write!(
                    f,
                    "general hole: side {side} asks for G2 continuity, which is not yet supported"
                )
            }
            Self::DiscontinuousCorner {
                side,
                gap,
                tolerance,
                ..
            } => {
                write!(
                    f,
                    "general hole: corner after side {side} has gap {gap:.3e} mm (tolerance {tolerance:.3e} mm)"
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
            Self::MovingBallSection { side, travel, .. } => {
                write!(
                    f,
                    "general hole: side {side} has a moving-centre ball section (travel {travel:.3e} mm), which is not yet supported"
                )
            }
            Self::UnsupportedSideSurface { side, .. } => {
                write!(
                    f,
                    "general hole: side {side} asks for G1/G2 on an unsupported neighbour surface"
                )
            }
            Self::NotProved { steps, min_dot_lo } => {
                write!(
                    f,
                    "general hole: no-fold proof failed after {steps} steps (min_dot_lo = {min_dot_lo:.3e})"
                )
            }
            Self::HollowCorner {
                radii,
                depth,
                tolerance,
                ..
            } => {
                write!(f, "general hole: same-sign corner")?;
                fmt_radii_clause(f, radii)?;
                write!(f, " is hollow by {depth:.3e} mm (limit {tolerance:.3e} mm)")
            }
            Self::BulgeUndecided {
                radii,
                steps,
                limit,
                ..
            } => {
                write!(f, "general hole: same-sign corner")?;
                fmt_radii_clause(f, radii)?;
                write!(
                    f,
                    " bulge bound undecided after {steps} steps (limit {limit:.3e} mm)"
                )
            }
            Self::OuterTangencyExceeded {
                side,
                angle_rad,
                limit_rad,
                ..
            } => {
                let deg = angle_rad.to_degrees();
                let lim_deg = limit_rad.to_degrees();
                if *angle_rad > *limit_rad {
                    write!(
                        f,
                        "general hole: side {side} outer tangency {deg:.3} deg exceeds limit {lim_deg:.3} deg"
                    )
                } else {
                    write!(
                        f,
                        "general hole: side {side} outer tangency could not be certified within {lim_deg:.3} deg (measured {deg:.3} deg)"
                    )
                }
            }
            Self::OuterBoundaryGapExceeded {
                side, gap, limit, ..
            } => {
                write!(
                    f,
                    "general hole: side {side} outer boundary gap {gap:.3e} mm exceeds tolerance {limit:.3e} mm"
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

impl Located for GeneralHoleError {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::DiscontinuousCorner { at, .. } | Self::MovingBallSection { at, .. } => {
                vec![Locus::Point(*at)]
            }
            Self::G2Unsupported { face, at, .. }
            | Self::UnsupportedSideSurface { face, at, .. }
            | Self::OuterTangencyExceeded { face, at, .. }
            | Self::OuterBoundaryGapExceeded { face, at, .. } => match face {
                Some(id) => vec![Locus::Entity(Entity::Face(*id)), Locus::Point(*at)],
                None => vec![Locus::Point(*at)],
            },
            Self::HollowCorner { vertex, at, .. } | Self::BulgeUndecided { vertex, at, .. } => {
                match vertex {
                    Some(id) => vec![Locus::Entity(Entity::Vertex(*id)), Locus::Point(*at)],
                    None => vec![Locus::Point(*at)],
                }
            }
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

/// Reads the unit outward solid normal of `face_id` at 3D point `at` for any [`Surface`] variant
/// (analytic or NURBS, flat or curved), reusing `proved_normal` if already certified along the side
/// and charging `budget` / polling `stop` when inverting `at` onto a general surface.
fn face_outward_at(
    body: &Brep,
    face_id: FaceId,
    at: Point3,
    proved_normal: Option<Vec3>,
    side_idx: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, GeneralHoleError> {
    let face = body
        .face(face_id)
        .ok_or(GeneralHoleError::UnsupportedSide { side: side_idx })?;
    let flip = face.shell(FaceSide::Front).region().is_solid();
    let n_nat = if let Some(n) = proved_normal {
        n.normalized()
            .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?
            .as_vec()
    } else if let Surface::Plane(pl) = face.surface() {
        pl.frame().z().as_vec()
    } else {
        let inv = face
            .surface()
            .invert(at, None, None, budget, stop)
            .map_err(|e| match e {
                SurfaceError::Exhausted(x) => GeneralHoleError::Exhausted(x),
                SurfaceError::Stopped => GeneralHoleError::Stopped,
                _ => GeneralHoleError::UnsupportedSideSurface {
                    side: side_idx,
                    face: Some(face_id),
                    at,
                },
            })?;
        face.surface()
            .normal(inv.foot().at, [Approach::Above; 2])
            .ok_or(GeneralHoleError::UnsupportedSideSurface {
                side: side_idx,
                face: Some(face_id),
                at,
            })?
            .as_vec()
    };
    Ok(if flip { -n_nat } else { n_nat })
}

impl GeneralHoleInput {
    /// Builds a [`GeneralHoleInput`] from a [`SetbackHole`] on `body`.
    ///
    /// Reads the `2n` alternating round end sections (circular arcs, cones, balls/ribs, or chamfer
    /// chords) and face springs (parabolas, cubics, arcs, or curved springs on arbitrary analytic
    /// or NURBS faces) directly from `hole` and `body`, reading no [`crate::Plan`], no
    /// [`crate::BlendAsk`], and no blend rules.
    pub fn from_setback_hole(
        body: &Brep,
        hole: &SetbackHole,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, GeneralHoleError> {
        let m = hole.sections.len();
        if m == 0 || m != hole.springs.len() {
            return Err(GeneralHoleError::TooFewSides {
                count: hole.sections.len() + hole.springs.len(),
            });
        }
        let mut sides = Vec::with_capacity(2 * m);
        let mut outward_sum = Vec3::ZERO;
        let mut corners = Vec::with_capacity(2 * m);
        let mut radii = Vec::with_capacity(m);
        let mut has_convex = false;
        let mut has_concave = false;
        let mut has_chord = false;
        let mut has_inflected_cubic = false;
        let mut crease_checks: Vec<(Vec3, Vec3)> = Vec::new();

        for k in 0..m {
            stop.check()?;
            budget.charge(1)?;
            let section = hole
                .sections
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: sides.len() })?;
            let spring = hole
                .springs
                .get(k)
                .ok_or(GeneralHoleError::TooFewSides { count: sides.len() })?;
            let prev_spring = hole
                .springs
                .get((k + m - 1) % m)
                .ok_or(GeneralHoleError::TooFewSides { count: sides.len() })?;

            // --- Round end section ---
            let side_idx = sides.len();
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
                    let face_out = face_outward_at(
                        body,
                        section.faces[0],
                        section.ends[0],
                        prev_spring.normals[1],
                        side_idx,
                        budget,
                        stop,
                    )?;
                    let flip = x.as_vec().dot(face_out) < 0.0;
                    radii.push(radius);
                    if flip {
                        has_concave = true;
                    } else {
                        has_convex = true;
                    }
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
                SectionForm::Cone {
                    origin,
                    axis,
                    radius,
                    slope,
                } => {
                    let z = axis
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let radial = section.ends[0] - origin;
                    let x = (radial - z.as_vec() * radial.dot(z.as_vec()))
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let frame = Frame::new(origin, z.as_vec(), x.as_vec())
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let cone = Cone::new(
                        frame,
                        Length::from_mm(radius),
                        fmath::atan(slope),
                        Sense::Forward,
                    )
                    .map_err(|_| GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let face_out = face_outward_at(
                        body,
                        section.faces[0],
                        section.ends[0],
                        prev_spring.normals[1],
                        side_idx,
                        budget,
                        stop,
                    )?;
                    let flip = x.as_vec().dot(face_out) < 0.0;
                    radii.push(Length::from_mm(radius));
                    if flip {
                        has_concave = true;
                    } else {
                        has_convex = true;
                    }
                    let mid_pt = section.curve.point(section.over.mid());
                    let mid_rad = mid_pt - origin;
                    let mid_proj = mid_rad - z.as_vec() * mid_rad.dot(z.as_vec());
                    if let Some(mid_n) = mid_proj.normalized() {
                        outward_sum += if flip {
                            -mid_n.as_vec()
                        } else {
                            mid_n.as_vec()
                        };
                    }
                    (Surface::Cone(cone), flip, SideOrder::G1)
                }
                SectionForm::Rib {
                    origin,
                    axis,
                    radius,
                } => {
                    let z = axis
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let radial = section.ends[0] - origin;
                    let x = (radial - z.as_vec() * radial.dot(z.as_vec()))
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let frame = Frame::new(origin, z.as_vec(), x.as_vec())
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let cyl = Cylinder::new(frame, radius, Sense::Forward)
                        .map_err(|_| GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let face_out = face_outward_at(
                        body,
                        section.faces[0],
                        section.ends[0],
                        prev_spring.normals[1],
                        side_idx,
                        budget,
                        stop,
                    )?;
                    let flip = x.as_vec().dot(face_out) < 0.0;
                    radii.push(radius);
                    if flip {
                        has_concave = true;
                    } else {
                        has_convex = true;
                    }
                    let mid_pt = section.curve.point(section.over.mid());
                    let mid_rad = mid_pt - origin;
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
                SectionForm::Ball { centre, radius } => {
                    let c0 = centre[0];
                    let tol = body.resolution().approx().mm();
                    let max_move = centre[1..]
                        .iter()
                        .map(|&c| (c - c0).length())
                        .fold(0.0_f64, f64::max);
                    if !max_move.is_finite() || max_move > tol {
                        return Err(GeneralHoleError::MovingBallSection {
                            side: side_idx,
                            travel: max_move,
                            at: section.curve.point(section.over.mid()),
                        });
                    }
                    let radial = (section.ends[0] - c0)
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let ref_axis = if radial.as_vec().z.abs() < 0.9 {
                        Vec3::new(0.0, 0.0, 1.0)
                    } else {
                        Vec3::new(1.0, 0.0, 0.0)
                    };
                    let z = radial
                        .as_vec()
                        .cross(ref_axis)
                        .normalized()
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let frame = Frame::new(c0, z.as_vec(), radial.as_vec())
                        .ok_or(GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let sph = Sphere::new(frame, radius, Sense::Forward)
                        .map_err(|_| GeneralHoleError::DegenerateBoundary { side: side_idx })?;
                    let face_out = face_outward_at(
                        body,
                        section.faces[0],
                        section.ends[0],
                        prev_spring.normals[1],
                        side_idx,
                        budget,
                        stop,
                    )?;
                    let flip = radial.as_vec().dot(face_out) < 0.0;
                    radii.push(radius);
                    if flip {
                        has_concave = true;
                    } else {
                        has_convex = true;
                    }
                    let c_mid = Point3::ORIGIN
                        + (centre[0].to_vec()
                            + centre[1].to_vec() * 3.0
                            + centre[2].to_vec() * 3.0
                            + centre[3].to_vec())
                            * 0.125;
                    let mid_pt = section.curve.point(section.over.mid());
                    if let Some(mid_n) = (mid_pt - c_mid).normalized() {
                        outward_sum += if flip {
                            -mid_n.as_vec()
                        } else {
                            mid_n.as_vec()
                        };
                    }
                    (Surface::Sphere(sph), flip, SideOrder::G1)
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
                    has_chord = true;
                    outward_sum += z.as_vec();
                    (Surface::Plane(plane), false, SideOrder::G0)
                }
            };

            sides.push(HoleSide {
                curve: section.curve.clone(),
                over: section.over,
                neighbour: sec_surface,
                outward_flip: sec_flip,
                order: sec_order,
                face: None,
                proved_normal: None,
            });
            corners.push(section.ends[1]);

            // --- Spring curve(s) on adjacent face(s) ---
            match spring.form {
                SpringForm::Point => {
                    // No spring side: the two adjacent sections meet directly at `section.ends[1]`.
                }
                SpringForm::Crease {
                    inner: [a, b], at, ..
                } => {
                    // Two quadratic Bézier half-springs meeting at the sharp edge cut `at`
                    // (`PF5177`): `[p, a, at]` on `spring.faces[0]` and `[at, b, q]` on
                    // `spring.faces[1]`, each G^1 to its own face up to `at`.
                    let [p, q] = spring.ends;
                    let half_specs = [
                        ([p, a, at], spring.faces[0], spring.normals[0], at),
                        ([at, b, q], spring.faces[1], spring.normals[1], q),
                    ];
                    let mut face0_out_vec = None;
                    for (h_idx, (controls, face_id, proved_n, end_pt)) in
                        half_specs.into_iter().enumerate()
                    {
                        let sp_idx = sides.len();
                        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
                            .map_err(|_| GeneralHoleError::DegenerateBoundary { side: sp_idx })?;
                        let crv = NurbsCurve::new(
                            kv,
                            controls.iter().map(|pt| pt.to_array()).collect(),
                            None,
                        )
                        .map_err(|_| GeneralHoleError::DegenerateBoundary { side: sp_idx })?;
                        let over = Extent1d::new(0.0, 1.0)
                            .ok_or(GeneralHoleError::DegenerateBoundary { side: sp_idx })?;
                        let face = body
                            .face(face_id)
                            .ok_or(GeneralHoleError::UnsupportedSide { side: sp_idx })?;
                        let face_surface = face.surface().clone();
                        let mid_pt = Point3::ORIGIN
                            + (controls[0].to_vec()
                                + controls[1].to_vec() * 2.0
                                + controls[2].to_vec())
                                * 0.25;
                        let face_out =
                            face_outward_at(body, face_id, mid_pt, proved_n, sp_idx, budget, stop)?;
                        if h_idx == 0 {
                            face0_out_vec = Some(face_out);
                        }
                        let sp_flip = face.shell(FaceSide::Front).region().is_solid();
                        outward_sum += face_out;
                        sides.push(HoleSide {
                            curve: Curve::Nurbs(Arc::new(crv)),
                            over,
                            neighbour: face_surface,
                            outward_flip: sp_flip,
                            order: SideOrder::G1,
                            face: Some(face_id),
                            proved_normal: proved_n,
                        });
                        corners.push(end_pt);
                    }
                    if let Some(n0) = face0_out_vec {
                        crease_checks.push((q - at, n0));
                    }
                }
                SpringForm::Parabola { .. }
                | SpringForm::Cubic { .. }
                | SpringForm::Arc { .. }
                | SpringForm::Curved { .. } => {
                    let sp_idx = sides.len();
                    let face_id = spring.faces[0];
                    let face = body
                        .face(face_id)
                        .ok_or(GeneralHoleError::UnsupportedSide { side: sp_idx })?;
                    let face_surface = face.surface().clone();
                    let sp_mid = spring.curve.point(spring.over.mid());
                    let face_out = face_outward_at(
                        body,
                        face_id,
                        sp_mid,
                        spring.normals[0],
                        sp_idx,
                        budget,
                        stop,
                    )?;
                    let sp_flip = face.shell(FaceSide::Front).region().is_solid();
                    outward_sum += face_out;
                    if let SpringForm::Cubic { inner: [a, b] } = spring.form {
                        // An S-shaped planar cubic join between unequal collinear rounds
                        // (`join_setback`) has opposite-sign control-polygon turns, so no
                        // G^1 surface can have one-signed Gaussian curvature everywhere.
                        let [p, q] = spring.ends;
                        let s0 = (a - p).cross(b - a).dot(face_out);
                        let s1 = (b - a).cross(q - b).dot(face_out);
                        if s0 * s1 < 0.0 {
                            has_inflected_cubic = true;
                        }
                    }

                    sides.push(HoleSide {
                        curve: spring.curve.clone(),
                        over: spring.over,
                        neighbour: face_surface,
                        outward_flip: sp_flip,
                        order: SideOrder::G1,
                        face: Some(face_id),
                        proved_normal: spring.normals[0],
                    });
                    corners.push(spring.ends[1]);
                }
            }
        }

        let n = sides.len();
        if n < 3 {
            return Err(GeneralHoleError::TooFewSides { count: n });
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

        // Same-sign curved corners must bend away from `bulge_away_from` (into material at an
        // all-convex corner, out of material at an all-concave corner); mixed-sign corners,
        // chamfers, S-curve joins, saddle creases, and corners meeting a hollow/opposite-curving
        // neighbour face (where no G^1 surface can bend one way everywhere) leave
        // `bulge_away_from = None` (no-fold + outer G^1/C^0 checks still apply).
        let mut bulge_away_from =
            if has_convex && !has_concave && !has_chord && !has_inflected_cubic {
                (-outward_axis.as_vec()).normalized()
            } else if has_concave && !has_convex && !has_chord && !has_inflected_cubic {
                Some(outward_axis)
            } else {
                None
            };
        if bulge_away_from.is_some() {
            let all_convex = has_convex && !has_concave;
            for (dq, n0) in crease_checks {
                // At a convex corner, face 1's end `q` lies inside face 0's outward half-space
                // (`(q - at) . n0 < 0`); the opposite sign is a saddle where no surface bulges.
                let side_dot = dq.dot(n0);
                if (all_convex && side_dot >= 0.0) || (!all_convex && side_dot <= 0.0) {
                    bulge_away_from = None;
                    break;
                }
            }
        }
        if bulge_away_from.is_some() {
            let all_convex = has_convex && !has_concave;
            for side in &sides {
                if side.order != SideOrder::G0
                    && side_bends_against_corner(side, all_convex, budget, stop)?
                {
                    bulge_away_from = None;
                    break;
                }
            }
        }

        Ok(Self {
            sides,
            axis,
            tolerance: body.resolution().approx(),
            hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
            bulge_away_from,
            vertex: Some(hole.vertex),
            radii,
        })
    }
}

/// Checks natively via [`Surface::invert`] and [`Surface::jet`] (order 2) whether `side.neighbour`
/// curves opposite to the corner's edge sign along `side.curve` (e.g. a hollow/concave wall beside
/// a convex corner, or a convex wall beside a concave pocket). Works uniformly across all
/// [`Surface`] variants (`Cylinder`, `Cone`, `Sphere`, `Torus`, `Nurbs`, `Procedural`) without
/// analytic type matching.
fn side_bends_against_corner(
    side: &HoleSide,
    all_convex: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeneralHoleError> {
    // Threshold for opposite normal curvature (radius < 1e6 mm).
    const OPPOSITE_KAPPA_TOL: f64 = 1.0e-6;
    if matches!(side.neighbour, Surface::Plane(_)) || side.proved_normal.is_some() {
        return Ok(false);
    }
    let t0 = side.over.min();
    let t1 = side.over.max();
    let mut near = None;
    for frac in [0.25_f64, 0.5, 0.75] {
        stop.check()?;
        budget.charge(1)?;
        let t = t0 + frac * (t1 - t0);
        let pt = side.curve.point(t);
        let inv = match side.neighbour.invert(pt, near, None, budget, stop) {
            Ok(inv) => inv,
            Err(SurfaceError::Exhausted(x)) => return Err(GeneralHoleError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(GeneralHoleError::Stopped),
            Err(_) => continue,
        };
        let uv = inv.foot().at;
        near = Some(uv);
        let jet = side.neighbour.jet::<2>(uv, [Approach::Above; 2]);
        let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
            jet.get(1, 0),
            jet.get(0, 1),
            jet.get(2, 0),
            jet.get(1, 1),
            jet.get(0, 2),
        ) else {
            continue;
        };
        let Some(n_nat) = su.cross(sv).normalized() else {
            continue;
        };
        let n_out = if side.outward_flip {
            -n_nat.as_vec()
        } else {
            n_nat.as_vec()
        };
        let e1 = su.dot(su);
        let f1 = su.dot(sv);
        let g1 = sv.dot(sv);
        let det1 = e1 * g1 - f1 * f1;
        if det1.is_finite() && det1 > 1.0e-20 {
            let l2 = suu.dot(n_out);
            let m2 = suv.dot(n_out);
            let n2 = svv.dot(n_out);
            let tr = (e1 * n2 - 2.0 * f1 * m2 + g1 * l2) / det1;
            let det = (l2 * n2 - m2 * m2) / det1;
            let disc = (tr * tr - 4.0 * det).max(0.0);
            let root = scx_num::vector3d::sqrt(disc);
            let k_max = 0.5 * (tr + root);
            let k_min = 0.5 * (tr - root);
            if all_convex && k_max > OPPOSITE_KAPPA_TOL {
                return Ok(true);
            }
            if !all_convex && k_min < -OPPOSITE_KAPPA_TOL {
                return Ok(true);
            }
        }
        // Also check the boundary curve's own normal curvature directly against `n_out`.
        let cj = side.curve.jet::<2>(t, Approach::Above);
        let speed_sq = cj.d[0].dot(cj.d[0]);
        if speed_sq.is_finite() && speed_sq > 1.0e-20 {
            let k_curve = cj.d[1].dot(n_out) / speed_sq;
            if all_convex && k_curve > OPPOSITE_KAPPA_TOL {
                return Ok(true);
            }
            if !all_convex && k_curve < -OPPOSITE_KAPPA_TOL {
                return Ok(true);
            }
        }
    }
    Ok(false)
}
