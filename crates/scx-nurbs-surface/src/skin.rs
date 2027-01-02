// Written for solidcorex. Apache-2.0.
//! Skinning (CN4; 77 §4.3): the surface exactly through compatible section curves at given
//! parameters, with a certified bound of how far it misses them.
//!
//! [`skin`] takes the sections as [`CompatibleCurves`] (CN1 makes them so, exactly), one
//! parameter per section along `v`, the degree along `v`, and how the skin ends ([`Skin`]):
//!
//! * [`Skin::Open`]: CN3's [`interpolate_rows`] with an [`Edge`] at each end (the row only, or
//!   held boundary derivatives up to the third, polynomial or rational);
//! * [`Skin::Closed`]: the sections are a ring whose last is the first again; the caller says
//!   so (R5), and the skin measures it: the certified same-parameter distance of the first
//!   and last section ([`scx_nurbs::deviation::distance`]) above `coincidence` is
//!   [`SkinError::NotClosed`] with the gap, never a silent open skin. Within it, the last
//!   section is replaced by the first, so the seam's rows are equal bit for bit, and the
//!   surface is `C^(q-1)` across the seam (as it is across every simple knot) by exact
//!   linear conditions, not estimated derivatives.
//!
//! [`Skinned::through`] bounds `|S(u, v_k) - C_k(u)|` for every section `C_k` and every `u`,
//! every rounding of the solve included: the surface is `sum_i N_i(u) X_i(v)` with `X_i`
//! the curve of control column `i`, and the section is `sum_i N_i(u) P_ki`, so the distance
//! is at most the largest `|X_i(v_k) - P_ki|` (the basis is non-negative and sums to one),
//! which FT1's [`scx_nurbs::deviation::interpolation_bound`] certifies per column. Rational
//! skins bound the homogeneous columns and the weights the same way and divide (below). A
//! closed skin adds the closure gap. The surface between the sections is the definition (a
//! skin's shape there is a choice, not an approximation of something), so nothing else is
//! bounded.
//!
//! | solidcore at the pin (`nurbs::srf_adv`) | here |
//! |---|---|
//! | `create_skin_srf(cur: &mut [Curve], cmp, cld, deg, dir, knot_tol)` | [`skin`]: borrowed sections already compatible (CN1, no knot snapping), parameters given, no `dir` (the sections are the `u` rows; [`NurbsSurface::swapped`] turns it) |
//! | closure by `curves_are_coincident(.., MODEL_TOL)` and the `cld` flag | [`Skin::Closed`] with the caller's coincidence; refused with the gap if apart |
//! | closed: C1 with the seam tangent estimated from a shifted interpolation | `C^(q-1)` by exact seam conditions |
//! | `create_skin_srf_boundary_derivs`, `_continuity` (homogeneous derivative strips) | [`Skin::Open`] with [`Edge::Held`] (derivative polygons, on the row's weights when rational) or [`Edge::Homogeneous`] (the pin's homogeneous meaning) |
//! | `create_skin_spine` with derivatives at every section (`knots_derivs`, `interp_first_derivs_and_knots` per column) | [`skin_tangents`] |
//! | weights clamped to `[1e-3, 100]` | a weight not positive is refused (`NurbsSurface` checks) |
//! | `create_skin_srf_boundary_continuity` with derivative surfaces (`der`, `bnd`, `cnt`) | [`skin_strips`] (its docs) |
//!
//! # Closed skins
//!
//! With `m + 1` sections (the last the first), degree `q` and `r = q - 1`, each control
//! column `y_0..y_m` (`y_m = y_0`) is interpolated on the knots by averaging with
//! `a = ceil(r / 2)` derivatives held at the start and `b = floor(r / 2)` at the end: the
//! seam's derivatives `d_1..d_a` are unknown, held at the start, and `d_1..d_b` held at the
//! end too; the `a` conditions `X^(k)(v_m) = X^(k)(v_0)`, `k = b + 1..=r`, fix them. The fit
//! is linear in `d`, and the `a x a` system's matrix depends on the knots and parameters
//! only, so it is formed once from `a` one-dimensional responses and each column costs one
//! banded solve and one `a x a` back substitution: the work of an open skin.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_nurbs::deviation::{self, DeviationError};
use scx_nurbs::fit::{self, End, FitError, MAX_END_ORDER};
use scx_nurbs::{Approach, BasisDerivs, CompatibleCurves, KnotVector, NurbsCurve, NurbsError};

use crate::fit::{
    Edge, SurfaceFitError, interpolate_rows, interpolate_rows_on, interpolate_rows_tangents,
};
use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

mod rails;
mod strips;

pub use strips::{
    Continuity, DPER, LPER, Strip, StripSkin, StripSkinned, skin_strips, skin_strips_mapped,
};

/// The highest degree along `v` a [`Skin::Closed`] takes: its seam holds `ceil((q - 1) / 2)`
/// derivatives at the start, at most [`MAX_END_ORDER`].
pub const MAX_CLOSED_DEGREE: usize = 2 * MAX_END_ORDER + 1;

/// Rows of basis derivatives at a seam end: up to the sixth (`r` for the highest closed
/// degree), plus the values.
const SEAM_ROWS: usize = MAX_CLOSED_DEGREE + 1;

/// How a skin ends along `v`.
#[derive(Debug, Clone, PartialEq)]
pub enum Skin<const D: usize> {
    /// The first and last sections are the surface's boundaries, with the conditions given
    /// at each ([`Edge`]).
    Open {
        /// At the first section.
        start: Edge<D>,
        /// At the last section.
        end: Edge<D>,
    },
    /// The sections are a ring, the last the first again: the surface is closed along `v`
    /// and as smooth across the seam as at its simple knots. The first and last section must
    /// be within `coincidence` of each other at every parameter (certified); the last is then
    /// taken as the first.
    Closed {
        /// The distance within which the first and last section count as one (the caller's
        /// coincidence, at least 0).
        coincidence: f64,
    },
}

/// A skin and how far it misses its sections.
#[derive(Debug, Clone, PartialEq)]
pub struct Skinned<const D: usize> {
    /// The surface: the sections are its `u` rows at the parameters given (`v`).
    pub surface: NurbsSurface<D>,
    /// A certified bound of `|S(u, v_k) - C_k(u)|` over every section `C_k` and every `u`,
    /// the rounding of the solve included; for a closed skin plus the closure gap.
    pub through: f64,
}

/// Why a skin cannot be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SkinError {
    /// The fit across the sections failed. A context frame over the fit's error.
    Fit(SurfaceFitError),
    /// A [`Skin::Closed`] whose first and last sections are farther apart than the
    /// coincidence: `gap` is the certified distance bound that exceeded it.
    NotClosed {
        /// The certified bound of the distance of the first and last section.
        gap: f64,
        /// The coincidence given.
        coincidence: f64,
    },
    /// The coincidence of a [`Skin::Closed`] is negative or not finite.
    Coincidence {
        /// The value given.
        value: f64,
    },
    /// Too few sections: a closed skin needs two distinct sections and the first again.
    TooFewSections {
        /// The sections given.
        count: usize,
        /// The least number.
        needed: usize,
    },
    /// A [`Skin::Closed`] of a degree above [`MAX_CLOSED_DEGREE`].
    ClosedDegree {
        /// The degree asked for.
        degree: usize,
        /// The highest closed degree.
        most: usize,
    },
    /// The seam conditions of a closed skin have no unique solution for these parameters.
    Seam,
    /// The closure gap could not be bounded. A context frame over the deviation error.
    Gap(DeviationError),
    /// The bound of how far the skin misses its sections could not be formed. A context frame
    /// over the deviation error.
    Through(DeviationError),
    /// A rational skin's weights are within the bound's rounding of zero, so no bound holds.
    WeightsLost,
    /// The sections and the strips' derivative curves of [`skin_strips`] cannot be made one
    /// knot vector. A context frame over the curves' error.
    Compatible(NurbsError),
    /// A G1 [`Strip`] of [`skin_strips`] whose derivative across its side is zero at an end of
    /// the section: no direction to keep.
    FlatStrip {
        /// The section (the first or the last).
        section: usize,
    },
    /// The knot removal of [`skin_strips`] could not be made (a tolerance that is negative or
    /// not finite). A context frame over the surface's error.
    Removal(NurbsSurfaceError),
    /// [`StripSkin::rails`] without [`StripSkin::params`]: where the sections meet the rails
    /// is not known (the pin's `ts`, required with rails).
    RailsNeedParams,
    /// The rails of [`skin_strips`] do not fit the skin's knots across.
    RailKnots(RailMismatch),
    /// A rational skin's section whose end is not on its rail within the pin's model
    /// tolerance (`MODEL_TOL`).
    SectionOffRail {
        /// The section.
        section: usize,
        /// The rail (0 at the sections' starts, 1 at their ends).
        rail: usize,
        /// The distance of the section's end from the rail at its parameter.
        distance: f64,
    },
    /// A rational skin's section whose end weights cannot be made its rails' by a
    /// reparametrisation (the pin's `reparam_end_weights`: a degenerate map).
    EndWeights {
        /// The section.
        section: usize,
    },
    /// A strip that is not tangent to a rail at the section's end (rational skins with
    /// rails, as the pin checks: colinear in homogeneous space for two rails, in space for
    /// one).
    StripNotTangent {
        /// The section (the first or the last).
        section: usize,
    },
    /// A strip whose line at a rail cannot be made G1 with it in homogeneous space (the
    /// pin's `adjust_weight_scale`: parallel lines).
    WeightScale {
        /// The section (the first or the last).
        section: usize,
    },
    /// A C1 strip whose derivative at a rail differs from the rail's own by more than the
    /// pin's model tolerance.
    StripRailC1 {
        /// The section (the first or the last).
        section: usize,
        /// The rail.
        rail: usize,
    },
    /// A rail could not be read or refined. A context frame over the curve's error.
    Rail(NurbsError),
    /// A step failed through the module's own fault. A bug.
    Defect {
        /// The step.
        why: &'static str,
    },
}

impl SkinError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Fit(e) => e.kind(),
            Self::Gap(e) | Self::Through(e) => e.kind(),
            Self::Compatible(e) | Self::Rail(e) => e.kind(),
            Self::Removal(e) => e.kind(),
            Self::RailsNeedParams
            | Self::RailKnots(_)
            | Self::SectionOffRail { .. }
            | Self::EndWeights { .. }
            | Self::StripNotTangent { .. }
            | Self::WeightScale { .. }
            | Self::StripRailC1 { .. }
            | Self::NotClosed { .. }
            | Self::Coincidence { .. }
            | Self::TooFewSections { .. }
            | Self::Seam
            | Self::FlatStrip { .. }
            | Self::WeightsLost => ErrorKind::Refused,
            Self::ClosedDegree { .. } => ErrorKind::Unsupported,
            Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Fit(_) => "skin_fit",
            Self::NotClosed { .. } => "skin_not_closed",
            Self::Coincidence { .. } => "skin_coincidence",
            Self::TooFewSections { .. } => "skin_too_few_sections",
            Self::ClosedDegree { .. } => "skin_closed_degree",
            Self::Seam => "skin_seam",
            Self::Gap(_) => "skin_gap",
            Self::Through(_) => "skin_through",
            Self::WeightsLost => "skin_weights_lost",
            Self::Compatible(_) => "skin_compatible",
            Self::FlatStrip { .. } => "skin_flat_strip",
            Self::Removal(_) => "skin_removal",
            Self::RailsNeedParams => "skin_rails_need_params",
            Self::RailKnots(_) => "skin_rail_knots",
            Self::SectionOffRail { .. } => "skin_section_off_rail",
            Self::EndWeights { .. } => "skin_end_weights",
            Self::StripNotTangent { .. } => "skin_strip_not_tangent",
            Self::WeightScale { .. } => "skin_weight_scale",
            Self::StripRailC1 { .. } => "skin_strip_rail_c1",
            Self::Rail(_) => "skin_rail",
            Self::Defect { .. } => "skin_defect",
        }
    }
}

impl fmt::Display for SkinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Fit(_) => f.write_str("the fit across the sections failed"),
            Self::NotClosed { gap, coincidence } => write!(
                f,
                "the first and last sections are up to {gap} apart, above the coincidence {coincidence}"
            ),
            Self::Coincidence { value } => write!(f, "the coincidence {value} is not usable"),
            Self::TooFewSections { count, needed } => {
                write!(f, "{count} sections, at least {needed} needed")
            }
            Self::ClosedDegree { degree, most } => {
                write!(f, "a closed skin of degree {degree}, at most {most}")
            }
            Self::Seam => f.write_str("the seam conditions have no unique solution"),
            Self::Gap(_) => f.write_str("the closure gap could not be bounded"),
            Self::Through(_) => f.write_str("the bound through the sections could not be formed"),
            Self::WeightsLost => f.write_str("a weight is within the bound's rounding of zero"),
            Self::Compatible(_) => {
                f.write_str("the sections and strips cannot share one knot vector")
            }
            Self::FlatStrip { section } => {
                write!(
                    f,
                    "a G1 strip has no derivative at an end of section {section}"
                )
            }
            Self::Removal(_) => f.write_str("the knot removal could not be made"),
            Self::RailsNeedParams => f.write_str("rails need the sections' parameters"),
            Self::RailKnots(m) => write!(f, "the rails do not fit the skin's knots: {m}"),
            Self::SectionOffRail {
                section,
                rail,
                distance,
            } => write!(
                f,
                "section {section} ends {distance} from rail {rail}, above the model tolerance"
            ),
            Self::EndWeights { section } => {
                write!(f, "section {section}'s end weights cannot be the rails'")
            }
            Self::StripNotTangent { section } => {
                write!(
                    f,
                    "the strip at section {section} is not tangent to its rails"
                )
            }
            Self::WeightScale { section } => write!(
                f,
                "the strip at section {section} cannot be made G1 with its rail"
            ),
            Self::StripRailC1 { section, rail } => write!(
                f,
                "the C1 strip at section {section} differs from rail {rail}'s derivative"
            ),
            Self::Rail(_) => f.write_str("a rail could not be read or refined"),
            Self::Defect { why } => write!(f, "internal defect: {why}"),
        }
    }
}

impl std::error::Error for SkinError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Fit(e) => Some(e),
            Self::Gap(e) | Self::Through(e) => Some(e),
            Self::Compatible(e) | Self::Rail(e) => Some(e),
            Self::Removal(e) => Some(e),
            _ => None,
        }
    }
}

/// How the rails of [`skin_strips`] do not fit the skin's knots across.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RailMismatch {
    /// The two rails are not on one knot vector.
    Rails,
    /// A rail's domain does not end where the knots across do (within the pin's `PTOL`).
    Ends,
    /// The knots across given are not of the rails' degree.
    Degree,
}

impl fmt::Display for RailMismatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Rails => "the two rails are on different knots",
            Self::Ends => "a rail's domain ends elsewhere",
            Self::Degree => "the knots given are not of the rails' degree",
        })
    }
}

type Result<T> = core::result::Result<T, SkinError>;

const fn defect(why: &'static str) -> SkinError {
    SkinError::Defect { why }
}

/// The surface of degree `degree` along `v` through `sections` at the parameters `params`
/// (one per section, increasing): `S(u, params[k])` is section `k` to within
/// [`Skinned::through`], and the surface has the sections' knots and degree along `u`.
/// Rational sections give a rational surface.
///
/// The work is one banded solve per control column (twice for rational sections), plus one
/// [`scx_nurbs::deviation::interpolation_bound`] per column, and for a closed skin one
/// certified distance of two sections and `ceil((degree - 1) / 2)` one-dimensional solves.
///
/// # Errors
///
/// [`SkinError::Fit`] with the fit's cause (too few sections for the degree, parameters that
/// do not increase or do not match the count, bad [`Edge`]s, a fitted weight that is not
/// positive); for [`Skin::Closed`]: [`SkinError::Coincidence`],
/// [`SkinError::TooFewSections`], [`SkinError::ClosedDegree`], [`SkinError::NotClosed`]
/// with the gap, [`SkinError::Seam`]; [`SkinError::Gap`], [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when a bound cannot be formed.
pub fn skin<const D: usize>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    degree: usize,
    how: &Skin<D>,
) -> Result<Skinned<D>> {
    match how {
        Skin::Open { start, end } => {
            let surface =
                interpolate_rows(sections, params, degree, start, end).map_err(SkinError::Fit)?;
            let through = through(&surface, sections, params)?;
            Ok(Skinned { surface, through })
        }
        Skin::Closed { coincidence } => closed(sections, params, degree, *coincidence),
    }
}

/// [`skin`]'s open surface through `sections` at `params` on the knots across them given
/// (`knots`, which must give `sections.count() + start order + end order` control columns and be
/// clamped on `params`' ends), with `start` and `end` held, and its bound as [`skin`] gives it.
/// The loft's square ends past the tangent take their knots this way
/// ([`fit::averaging_repeated`], the pin's `skin_through_hermite`).
///
/// # Errors
///
/// [`SkinError::Fit`] with the fit's cause; [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when the bound cannot be formed.
pub fn skin_open_on<const D: usize>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    knots: &KnotVector,
    start: &Edge<D>,
    end: &Edge<D>,
) -> Result<Skinned<D>> {
    let surface =
        interpolate_rows_on(sections, knots, params, start, end).map_err(SkinError::Fit)?;
    let through = through(&surface, sections, params)?;
    Ok(Skinned { surface, through })
}

/// The open surface through `sections` at `params` that turns a corner at each of the sections
/// `corners` (inner ones, increasing): the [`skin`] of each piece between corners on its own, of
/// degree `degree` or, through too few sections, of the highest they give, raised to `degree`; a
/// corner's parameter is a knot of multiplicity `degree`. The ends are free.
///
/// # Errors
///
/// [`skin`]'s of a piece; [`SkinError::Defect`] for a corner that is no inner section or not past
/// the one before; [`SkinError::Through`] and [`SkinError::WeightsLost`] when the bound cannot be
/// formed.
pub fn skin_cornered<const D: usize>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    degree: usize,
    corners: &[usize],
) -> Result<Skinned<D>> {
    let joints: Vec<_> = corners.iter().map(|&k| (k, true)).collect();
    pieces(sections, params, degree, &joints, |_, _| Ok(Edge::Point))
}

/// The open surface through `sections` at `params` that turns only part of a corner at each of the
/// sections `corners` (inner ones, increasing), each with its share `s` in `[0, 1]`: 1 turns it as
/// [`skin_cornered`] does, 0 runs through it as the smooth [`skin`] does, and between them the
/// surface comes in and leaves by the derivatives `s` of the way from the smooth one's to the
/// cornered one's, each control column by itself. The ends are free.
///
/// # Errors
///
/// [`skin_cornered`]'s, and [`SkinError::Defect`] for a share outside `[0, 1]`, whatever the other
/// shares are; and what `pay` gives.
///
/// `pay` is asked before the control rows on one side of a corner are read, with how many there are,
/// so a caller can charge them and stop between them.
// perf: up to three skins for one: the smooth and the cornered one say how the pieces end; and
// `degree + 1` control points of both for each control row on either side of each corner.
pub fn skin_turned<const D: usize, E: From<SkinError>>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    degree: usize,
    corners: &[(usize, f64)],
    mut pay: impl FnMut(u64) -> core::result::Result<(), E>,
) -> core::result::Result<Skinned<D>, E> {
    if corners.iter().any(|(_, s)| !(0.0..=1.0).contains(s)) {
        return Err(defect("a corner's share is no share").into());
    }
    let last = sections.count().saturating_sub(1);
    let mut from = 0;
    for &(k, _) in corners {
        if k <= from || last <= k {
            return Err(defect("a skin's corner is no inner section").into());
        }
        from = k;
    }
    let at: Vec<usize> = corners.iter().map(|&(k, _)| k).collect();
    if corners.iter().all(|&(_, s)| s == 1.0) {
        return Ok(skin_cornered(sections, params, degree, &at)?);
    }
    let free = Skin::Open {
        start: Edge::Point,
        end: Edge::Point,
    };
    let own = degree.min(sections.count().saturating_sub(1));
    let smooth = skin(sections, params, own, &free)?;
    if corners.iter().all(|&(_, s)| s == 0.0) {
        return Ok(smooth);
    }
    let sharp = skin_cornered(sections, params, degree, &at)?;
    let rows = sections.knot_vector().point_count() as u64;
    let joints: Vec<_> = at.iter().map(|&k| (k, true)).collect();
    pieces(sections, params, degree, &joints, |k, approach| {
        let share = corners.binary_search_by_key(&k, |&(c, _)| c);
        let share = share.ok().and_then(|i| corners.get(i));
        let (Some(&(_, s)), Some(&v)) = (share, params.get(k)) else {
            return Ok(Edge::Point);
        };
        // Points, and weights where there are any, of two skins.
        pay(if smooth.surface.weights().is_some() {
            4
        } else {
            2
        } * rows)?;
        let [run, turn] = [&smooth.surface, &sharp.surface].map(|x| across(x, v, approach));
        let ((p, w), (q, x)) = (run?, turn?);
        let part = |a: f64, b: f64| a + s * (b - a);
        let points = p.iter().zip(&q).map(|(a, b)| End::Tangent {
            d1: core::array::from_fn(|i| {
                part(
                    a.get(i).copied().unwrap_or_default(),
                    b.get(i).copied().unwrap_or_default(),
                )
            }),
        });
        let points: Vec<End<D>> = points.collect();
        Ok(match w.zip(x) {
            Some((w, x)) => Edge::Homogeneous {
                points,
                weights: w
                    .iter()
                    .zip(&x)
                    .map(|(&a, &b)| End::Tangent { d1: [part(a, b)] })
                    .collect(),
            },
            None => Edge::Held(points),
        })
    })
}

/// How two pieces of a [`skin_joined`] meet at a section.
#[derive(Debug, Clone, PartialEq)]
pub enum Joint<const D: usize> {
    /// A corner. The piece before it comes in, and the one after it leaves, with this derivative of the
    /// section's control points across the surface; free where it is `None`.
    Corner([Option<Across<D>>; 2]),
    /// Both with this derivative of the section's control points across the surface.
    Tangent(Across<D>),
}

/// The open surface through `sections` at `params` in pieces that meet at the sections `joints` (inner
/// ones, increasing) as each says, every piece the [`skin`] of its own sections as in
/// [`skin_cornered`]. At a [`Joint::Tangent`] the parameter is a knot of multiplicity `degree - 1`.
/// The surface starts and ends with the derivatives `ends`, free where one is `None`.
///
/// # Errors
///
/// [`skin_cornered`]'s; the fit's for derivatives that are not one for each control point.
pub fn skin_joined<const D: usize>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    degree: usize,
    joints: &[(usize, Joint<D>)],
    ends: &[Option<Across<D>>; 2],
) -> Result<Skinned<D>> {
    let at: Vec<_> = joints
        .iter()
        .map(|(k, j)| (*k, matches!(j, Joint::Corner(_))))
        .collect();
    let last = sections.count().saturating_sub(1);
    let [start, end] = ends;
    pieces(sections, params, degree, &at, |k, approach| {
        let here = joints.binary_search_by_key(&k, |(j, _)| *j).ok();
        let held = match here.and_then(|i| joints.get(i)) {
            Some((_, Joint::Tangent(way))) => Some(way),
            Some((_, Joint::Corner([into, on]))) => match approach {
                Approach::Below => into.as_ref(),
                Approach::Above => on.as_ref(),
            },
            None if k == 0 => start.as_ref(),
            None if k == last => end.as_ref(),
            None => None,
        };
        Ok(held.map_or(Edge::Point, |(points, weights)| {
            tangent(points, weights.as_deref())
        }))
    })
}

/// The edge with the derivatives `points`, and `weights`, across it.
fn tangent<const D: usize>(points: &[[f64; D]], weights: Option<&[f64]>) -> Edge<D> {
    let points = points.iter().map(|&d1| End::Tangent { d1 }).collect();
    match weights {
        Some(w) => Edge::Homogeneous {
            points,
            weights: w.iter().map(|&d| End::Tangent { d1: [d] }).collect(),
        },
        None => Edge::Held(points),
    }
}

/// The open surface through `sections` at `params` that is a cubic from each to the next, with the
/// derivatives `slopes` of the control points across it: as it comes into each section, and as it
/// leaves it. A section's parameter is a knot of multiplicity 2 where the two are one, 3 where the
/// surface turns there.
///
/// # Errors
///
/// [`SkinError::Defect`] for fewer than two sections, or slopes or parameters that do not match them;
/// the surface's for a weight that is not positive; [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when the bound cannot be formed.
pub fn skin_hermite<const D: usize>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    slopes: &[[Across<D>; 2]],
) -> Result<Skinned<D>> {
    let bad = || defect("a skin's slopes do not match its sections");
    let width = sections.knot_vector().point_count();
    let count = sections.count();
    if count < 2 || params.len() != count || slopes.len() != count {
        return Err(bad());
    }
    let turns: Vec<bool> = slopes.iter().map(|[into, on]| into != on).collect();
    let mut knots = Vec::with_capacity(3 * count + 2);
    for (k, &v) in params.iter().enumerate() {
        let times = if k == 0 || k + 1 == count {
            4
        } else if turns.get(k) == Some(&true) {
            3
        } else {
            2
        };
        knots.extend(core::iter::repeat_n(v, times));
    }
    let given = sections
        .weighted_points()
        .unwrap_or_else(|| sections.points());
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for i in 0..width {
        let at = |k: usize| given.get(k * width + i).copied();
        let slope = |k: usize, side: usize| slopes.get(k)?.get(side)?.0.get(i).copied();
        points.extend(cubic(at, slope, params, &turns).ok_or_else(bad)?);
        if let Some(w) = sections.weights() {
            let at = |k: usize| w.get(k * width + i).map(|&w| [w]);
            let slope = |k: usize, side: usize| {
                let w = slopes.get(k)?.get(side)?.1.as_ref()?;
                w.get(i).map(|&d| [d])
            };
            let row = cubic(at, slope, params, &turns).ok_or_else(bad)?;
            weights.extend(row.into_iter().flatten());
        }
    }
    let columns = points.len() / width;
    let rational = !weights.is_empty();
    if rational {
        for (p, w) in points.iter_mut().zip(&weights) {
            for x in p {
                *x /= w;
            }
        }
    }
    let failed = |_: NurbsSurfaceError| defect("a skin's cubics make no surface");
    let surface = NurbsSurface::new(
        sections.knot_vector().clone(),
        KnotVector::new(3, knots).map_err(|_| bad())?,
        Net::new(width, columns, points).map_err(failed)?,
        if rational {
            Some(Net::new(width, columns, weights).map_err(failed)?)
        } else {
            None
        },
    )
    .map_err(failed)?;
    let through = through(&surface, sections, params)?;
    Ok(Skinned { surface, through })
}

/// The control points of the cubics from section to section through one control point `at` each, with its
/// derivative `slope(k, side)` as they come into section `k` (0) and leave it (1); a section at which they
/// do not turn (`turns`) has none of its own.
fn cubic<const E: usize>(
    at: impl Fn(usize) -> Option<[f64; E]>,
    slope: impl Fn(usize, usize) -> Option<[f64; E]>,
    params: &[f64],
    turns: &[bool],
) -> Option<Vec<[f64; E]>> {
    let mut out = vec![at(0)?];
    for (k, w) in params.windows(2).enumerate() {
        let third = (w.get(1)? - w.first()?) / 3.0;
        let (p, q) = (at(k)?, at(k + 1)?);
        let (from, to) = (slope(k, 1)?, slope(k + 1, 0)?);
        let on = |p: [f64; E], d: [f64; E], s: f64| {
            let mut p = p;
            for (x, d) in p.iter_mut().zip(d) {
                *x += d * s;
            }
            p
        };
        out.extend([on(p, from, third), on(q, to, -third)]);
        if k + 2 == params.len() || *turns.get(k + 1)? {
            out.push(q);
        }
    }
    Some(out)
}

/// The derivatives of a surface's control columns across it: the points', weighted where it is
/// rational, and the weights'.
pub type Across<const D: usize> = (Vec<[f64; D]>, Option<Vec<f64>>);

/// The derivatives along `v` at `v` of `surface`'s control columns across it, from the side
/// `approach`.
fn across<const D: usize>(
    surface: &NurbsSurface<D>,
    v: f64,
    approach: Approach,
) -> Result<Across<D>> {
    fn slope<const E: usize>(row: &[[f64; E]], first: usize, slopes: &[f64]) -> [f64; E] {
        let near = row.get(first..).unwrap_or_default();
        core::array::from_fn(|i| {
            let terms = near.iter().zip(slopes);
            terms
                .map(|(p, s)| s * p.get(i).copied().unwrap_or_default())
                .sum()
        })
    }
    let failed = || defect("a skin's control column has no derivative");
    let basis = surface
        .knot_vector(ParamAxis::V)
        .basis_derivs::<2>(v, approach)
        .map_err(|_| failed())?;
    let (first, slopes) = (basis.first(), basis.row(1).ok_or_else(failed)?);
    let net = surface
        .weighted_points()
        .unwrap_or_else(|| surface.points());
    let points = net.rows().map(|row| slope(row, first, slopes)).collect();
    let weights = surface.weights().map(|w| {
        let of = |row: &[f64]| {
            let near = row.get(first..).unwrap_or_default();
            near.iter().zip(slopes).map(|(w, s)| s * w).sum()
        };
        w.rows().map(of).collect()
    });
    Ok((points, weights))
}

/// The open surface through `sections` at `params` in pieces that meet at the sections `corners`
/// (inner ones, increasing), each made on its own ([`skin_cornered`]): it ends at a corner `k` as
/// `edge(k, approach)` says, from below for the piece before it, and so at its first and last section. Where a corner is given with `false`
/// the pieces have one tangent there, and its parameter is a knot of multiplicity `degree - 1`.
fn pieces<const D: usize, E: From<SkinError>>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    degree: usize,
    corners: &[(usize, bool)],
    mut edge: impl FnMut(usize, Approach) -> core::result::Result<Edge<D>, E>,
) -> core::result::Result<Skinned<D>, E> {
    let failed = |_| defect("the pieces of a skin with corners do not join");
    let last = sections.count().saturating_sub(1);
    let mut knots: Vec<f64> = Vec::with_capacity(params.len() + 2 * degree);
    // By row of the net, a control point of the sections: its points, and weights, across them.
    let width = sections.knot_vector().point_count();
    let mut points: Vec<Vec<[f64; D]>> = vec![Vec::new(); width];
    let mut weights: Vec<Vec<f64>> = vec![Vec::new(); width];
    let mut along = None;
    let mut from = 0;
    for &(to, turns) in corners.iter().chain(core::iter::once(&(last, true))) {
        let (true, Some(at)) = (from < to && to <= last, params.get(from..=to)) else {
            return Err(defect("a skin's corner is no inner section").into());
        };
        let curves = (from..=to)
            .map(|k| sections.curve(k))
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| defect("a skin's corner is no inner section"))?;
        let piece = CompatibleCurves::from_curves(&curves)
            .map_err(|_| defect("the pieces of a skin with corners do not join"))?;
        let start = edge(from, Approach::Above)?;
        let end = edge(to, Approach::Below)?;
        let held = [&start, &end]
            .iter()
            .filter(|e| !matches!(e, Edge::Point))
            .count();
        let own = degree.min(to - from + held);
        let made = skin(&piece, at, own, &Skin::Open { start, end })?.surface;
        let made = made.elevate(ParamAxis::V, degree - own).map_err(failed)?;
        // The first piece whole but its last knot; each later one past its first `degree + 1`,
        // and past its first column, which is the last of the piece before.
        let k = made.knots(ParamAxis::V);
        let start = if from == 0 { 0 } else { degree + 1 };
        let keep = if to == last { k.len() } else { k.len() - 1 };
        knots.extend(k.get(start..keep).unwrap_or_default());
        let skip = usize::from(from > 0);
        for (out, row) in points.iter_mut().zip(made.points().rows()) {
            out.extend(row.iter().skip(skip));
        }
        if let Some(w) = made.weights() {
            for (out, row) in weights.iter_mut().zip(w.rows()) {
                out.extend(row.iter().skip(skip));
            }
        }
        along.get_or_insert_with(|| made.knot_vector(ParamAxis::U).clone());
        if !turns {
            // The row at the joint is between the two beside it, by the spans' widths.
            knots.pop();
            for row in &mut points {
                row.pop();
            }
            if made.weights().is_some() {
                for row in &mut weights {
                    row.pop();
                }
            }
        }
        from = to;
    }
    let net = |e| {
        let _: NurbsSurfaceError = e;
        defect("the pieces of a skin with corners do not join")
    };
    let columns = points.first().map_or(0, Vec::len);
    let weights = weights.concat();
    let surface = NurbsSurface::new(
        along.ok_or_else(|| defect("a skin with corners has no piece"))?,
        KnotVector::new(degree, knots)
            .map_err(|_| defect("the pieces of a skin with corners do not join"))?,
        Net::new(width, columns, points.concat()).map_err(net)?,
        if weights.is_empty() {
            None
        } else {
            Some(Net::new(width, columns, weights).map_err(net)?)
        },
    )
    .map_err(failed)?;
    let through = through(&surface, sections, params)?;
    Ok(Skinned { surface, through })
}

/// The surface of degree 2 or 3 along `v` through `sections` at `params` with the derivative
/// along `v` of every section's control points held at its parameter (the pin's
/// `create_skin_spine` with derivatives at every section;
/// [`crate::fit::interpolate_rows_tangents`], whose layout `tangents` and `weight_tangents`
/// follow), and the certified bound of how far it misses the sections, as [`skin`].
///
/// # Errors
///
/// [`SkinError::Fit`] with the fit's cause; [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when the bound cannot be formed.
pub fn skin_tangents<const D: usize>(
    sections: &CompatibleCurves<D>,
    params: &[f64],
    degree: usize,
    tangents: &[[f64; D]],
    weight_tangents: Option<&[f64]>,
) -> Result<Skinned<D>> {
    let surface = interpolate_rows_tangents(sections, params, degree, tangents, weight_tangents)
        .map_err(SkinError::Fit)?;
    let through = through(&surface, sections, params)?;
    Ok(Skinned { surface, through })
}

fn closed<const D: usize>(
    sections: &CompatibleCurves<D>,
    v: &[f64],
    q: usize,
    coincidence: f64,
) -> Result<Skinned<D>> {
    if !(coincidence.is_finite() && coincidence >= 0.0) {
        return Err(SkinError::Coincidence { value: coincidence });
    }
    let count = sections.count();
    if count < 3 {
        return Err(SkinError::TooFewSections { count, needed: 3 });
    }
    if q > MAX_CLOSED_DEGREE {
        return Err(SkinError::ClosedDegree {
            degree: q,
            most: MAX_CLOSED_DEGREE,
        });
    }
    let first = sections.curve(0).ok_or(defect("the first section"))?;
    let last = sections
        .curve(count - 1)
        .ok_or(defect("the last section"))?;
    // Equal sections are 0 apart; the certified distance of others carries its rounding.
    let gap = if first == last {
        0.0
    } else {
        deviation::distance(&first, &last).map_err(SkinError::Gap)?
    };
    if gap > coincidence {
        return Err(SkinError::NotClosed { gap, coincidence });
    }
    let rows = ring(sections)?;
    let fit_err = |cause| {
        SkinError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::V,
            cause,
        })
    };
    let r = q.saturating_sub(1);
    let (a, b) = (r.div_ceil(2), r / 2);
    let kv = fit::averaging(v, q, a, b).map_err(fit_err)?;
    let seam = Seam::new(&kv, v, a, b).map_err(|e| match e {
        Closure::Fit(cause) => fit_err(cause),
        Closure::Skin(e) => e,
    })?;
    let n = rows.knot_vector().point_count();
    let cols = kv.point_count();
    let columns = |data: &[[f64; D]]| -> Result<Vec<[f64; D]>> {
        let mut out = Vec::with_capacity(n * cols);
        for i in 0..n {
            out.extend(seam.column(&column(data, n, i)).map_err(|e| match e {
                Closure::Fit(cause) => fit_err(cause),
                Closure::Skin(e) => e,
            })?);
        }
        Ok(out)
    };
    let net_err = |e| SkinError::Fit(SurfaceFitError::Surface(e));
    let ku = rows.knot_vector().clone();
    let surface = if let (Some(wp), Some(w)) = (rows.weighted_points(), rows.weights()) {
        let weighted = Net::new(n, cols, columns(wp)?).map_err(net_err)?;
        let w1: Vec<[f64; 1]> = w.iter().map(|&x| [x]).collect();
        let mut ws = Vec::with_capacity(n * cols);
        for i in 0..n {
            let col = seam.column(&column(&w1, n, i)).map_err(|e| match e {
                Closure::Fit(cause) => fit_err(cause),
                Closure::Skin(e) => e,
            })?;
            ws.extend(col.iter().map(|x| x[0]));
        }
        let weights = Net::new(n, cols, ws).map_err(net_err)?;
        NurbsSurface::from_homogeneous(ku, kv, weighted, weights).map_err(net_err)?
    } else {
        let points = Net::new(n, cols, columns(rows.points())?).map_err(net_err)?;
        NurbsSurface::new(ku, kv, points, None).map_err(net_err)?
    };
    let bound = through(&surface, &rows, v)?;
    let through = (bound + gap) * (1.0 + gamma(1));
    Ok(Skinned { surface, through })
}

/// `sections` with the last section replaced by the first, bit for bit.
fn ring<const D: usize>(sections: &CompatibleCurves<D>) -> Result<CompatibleCurves<D>> {
    let n = sections.knot_vector().point_count();
    let count = sections.count();
    let closed_copy = |data: &[[f64; D]]| -> Vec<[f64; D]> {
        let mut out = data.to_vec();
        let head: Vec<[f64; D]> = data.iter().take(n).copied().collect();
        if let Some(tail) = out.get_mut(n * (count - 1)..) {
            tail.copy_from_slice(&head);
        }
        out
    };
    let knots = sections.knot_vector().clone();
    let made = match (sections.weighted_points(), sections.weights()) {
        (Some(wp), Some(w)) => {
            let mut weights = w.to_vec();
            let head: Vec<f64> = w.iter().take(n).copied().collect();
            if let Some(tail) = weights.get_mut(n * (count - 1)..) {
                tail.copy_from_slice(&head);
            }
            CompatibleCurves::from_homogeneous(knots, count, closed_copy(wp), weights)
        }
        _ => CompatibleCurves::new(knots, count, closed_copy(sections.points()), None),
    };
    made.map_err(|e| SkinError::Fit(SurfaceFitError::Curves(e)))
}

/// Control point `i` of each row of `data` (rows of `n`).
fn column<const N: usize>(data: &[[f64; N]], n: usize, i: usize) -> Vec<[f64; N]> {
    data.chunks_exact(n)
        .filter_map(|r| r.get(i).copied())
        .collect()
}

/// Why a seam solve failed.
enum Closure {
    Fit(FitError),
    Skin(SkinError),
}

impl From<FitError> for Closure {
    fn from(e: FitError) -> Self {
        Self::Fit(e)
    }
}

/// The seam conditions of a closed column fit, formed once for its knots and parameters.
struct Seam<'a> {
    kv: &'a KnotVector,
    v: &'a [f64],
    a: usize,
    b: usize,
    start: BasisDerivs<SEAM_ROWS>,
    end: BasisDerivs<SEAM_ROWS>,
    /// The control values of the fit of zero data with seam derivative `j` one, `j < a`.
    responses: Vec<Vec<f64>>,
    /// The inverse of the `a x a` matrix of the residuals of `responses`.
    inverse: [[f64; MAX_END_ORDER]; MAX_END_ORDER],
}

impl<'a> Seam<'a> {
    fn new(
        kv: &'a KnotVector,
        v: &'a [f64],
        a: usize,
        b: usize,
    ) -> core::result::Result<Self, Closure> {
        let (Some(&v0), Some(&vm)) = (v.first(), v.last()) else {
            return Err(Closure::Fit(FitError::TooFewPoints {
                count: 0,
                needed: 2,
            }));
        };
        let start = kv
            .basis_derivs::<SEAM_ROWS>(v0, Approach::Above)
            .map_err(|_| Closure::Skin(defect("seam basis at the start")))?;
        let end = kv
            .basis_derivs::<SEAM_ROWS>(vm, Approach::Below)
            .map_err(|_| Closure::Skin(defect("seam basis at the end")))?;
        let mut seam = Self {
            kv,
            v,
            a,
            b,
            start,
            end,
            responses: Vec::with_capacity(a),
            inverse: [[0.0; MAX_END_ORDER]; MAX_END_ORDER],
        };
        let zeros = vec![[0.0]; v.len()];
        let mut m = [[0.0; MAX_END_ORDER]; MAX_END_ORDER];
        for j in 0..a {
            let mut d = [[0.0]; MAX_END_ORDER];
            if let Some(x) = d.get_mut(j) {
                *x = [1.0];
            }
            let mut e = [[0.0]; MAX_END_ORDER];
            if j < b {
                e = d;
            }
            let g = fit::interpolate_on(kv, &zeros, v, &held(a, d), &held(b, e))?;
            let g: Vec<f64> = g.points().iter().map(|x| x[0]).collect();
            let g1: Vec<[f64; 1]> = g.iter().map(|&x| [x]).collect();
            for (row, k) in m.iter_mut().zip(b + 1..=a + b) {
                if let Some(cell) = row.get_mut(j) {
                    *cell = seam.residual(&g1, k)?[0];
                }
            }
            seam.responses.push(g);
        }
        seam.inverse = invert(&m, a).ok_or(Closure::Skin(SkinError::Seam))?;
        Ok(seam)
    }

    /// `X^(k)(v_m) - X^(k)(v_0)` of the control values `x`.
    fn residual<const N: usize>(
        &self,
        x: &[[f64; N]],
        k: usize,
    ) -> core::result::Result<[f64; N], Closure> {
        let at = |b: &BasisDerivs<SEAM_ROWS>| -> core::result::Result<[f64; N], Closure> {
            let row = b
                .row(k)
                .ok_or(Closure::Skin(defect("a seam basis row is missing")))?;
            let mut out = [0.0; N];
            for (c, p) in row.iter().zip(x.iter().skip(b.first())) {
                for (o, y) in out.iter_mut().zip(p) {
                    *o += c * y;
                }
            }
            Ok(out)
        };
        let (s, mut e) = (at(&self.start)?, at(&self.end)?);
        for (x, y) in e.iter_mut().zip(s) {
            *x -= y;
        }
        Ok(e)
    }

    /// The control values of the closed fit of the column `data` (`data[m] == data[0]`):
    /// interpolation with the seam's derivatives, the last control value the first's.
    fn column<const N: usize>(
        &self,
        data: &[[f64; N]],
    ) -> core::result::Result<Vec<[f64; N]>, Closure> {
        let zero = [[0.0; N]; MAX_END_ORDER];
        let base = fit::interpolate_on(
            self.kv,
            data,
            self.v,
            &held(self.a, zero),
            &held(self.b, zero),
        )?;
        let mut x = base.points().to_vec();
        let mut residuals = [[0.0; N]; MAX_END_ORDER];
        for (r, k) in residuals.iter_mut().zip(self.b + 1..=self.a + self.b) {
            *r = self.residual(&x, k)?;
        }
        for (j, g) in self.responses.iter().enumerate() {
            let row = self
                .inverse
                .get(j)
                .ok_or(Closure::Skin(defect("seam row")))?;
            let mut d = [0.0; N];
            for (m, r) in row.iter().zip(&residuals).take(self.a) {
                for (x, y) in d.iter_mut().zip(r) {
                    *x -= m * y;
                }
            }
            for (p, gl) in x.iter_mut().zip(g) {
                for (y, dc) in p.iter_mut().zip(d) {
                    *y += gl * dc;
                }
            }
        }
        if let Some(&p0) = x.first()
            && let Some(last) = x.last_mut()
        {
            *last = p0;
        }
        Ok(x)
    }
}

/// The end condition holding the first `order` of `d`.
fn held<const N: usize>(order: usize, d: [[f64; N]; MAX_END_ORDER]) -> End<N> {
    let [d1, d2, d3] = d;
    match order {
        0 => End::Point,
        1 => End::Tangent { d1 },
        2 => End::Curvature { d1, d2 },
        _ => End::Hermite { d1, d2, d3 },
    }
}

/// The inverse of the leading `a x a` block of `m` by Gauss-Jordan elimination with partial
/// pivoting; `None` when a pivot is below `a * EPSILON` times the largest entry.
fn invert(
    m: &[[f64; MAX_END_ORDER]; MAX_END_ORDER],
    a: usize,
) -> Option<[[f64; MAX_END_ORDER]; MAX_END_ORDER]> {
    let mut l = *m;
    let mut inv = [[0.0; MAX_END_ORDER]; MAX_END_ORDER];
    for (i, row) in inv.iter_mut().enumerate().take(a) {
        *row.get_mut(i)? = 1.0;
    }
    let largest = l
        .iter()
        .take(a)
        .flat_map(|r| r.iter().take(a))
        .fold(0.0_f64, |s, x| s.max(x.abs()));
    #[allow(clippy::cast_precision_loss)]
    let floor = a as f64 * f64::EPSILON * largest;
    let size = |l: &[[f64; MAX_END_ORDER]; MAX_END_ORDER], r: usize, c: usize| {
        l.get(r).and_then(|row| row.get(c)).map_or(0.0, |x| x.abs())
    };
    for c in 0..a {
        let p = (c..a).max_by(|&x, &y| size(&l, x, c).total_cmp(&size(&l, y, c)))?;
        let pivot = *l.get(p)?.get(c)?;
        if pivot.is_nan() || pivot.abs() <= floor {
            return None;
        }
        l.swap(c, p);
        inv.swap(c, p);
        let lc = l.get(c)?.map(|x| x / pivot);
        let ic = inv.get(c)?.map(|x| x / pivot);
        for (r, (lr, ir)) in l.iter_mut().zip(inv.iter_mut()).enumerate().take(a) {
            if r == c {
                *lr = lc;
                *ir = ic;
                continue;
            }
            let f = *lr.get(c)?;
            for (x, y) in lr.iter_mut().zip(lc) {
                *x -= f * y;
            }
            for (x, y) in ir.iter_mut().zip(ic) {
                *x -= f * y;
            }
        }
    }
    Some(inv)
}

/// `surface` as the skin through `sections` at `params`, however it was made: with the bound of how
/// far it is from them there, and no promise of how small that is.
///
/// The two are compared control point by control point. So the surface must be written along `u` on the
/// sections' own knots, and only weights alike give a small bound: a surface or sections without weights
/// count as of weight one, and weights with another common factor give a large bound, or none.
///
/// # Errors
///
/// [`SkinError::Defect`] where the surface's knots along `u` are not the sections' (the degree and every
/// knot), or there are not as many parameters as sections; [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when the bound cannot be formed.
pub fn measured<const D: usize>(
    surface: NurbsSurface<D>,
    sections: &CompatibleCurves<D>,
    params: &[f64],
) -> Result<Skinned<D>> {
    if params.len() != sections.count() {
        return Err(defect("a skin is measured at one parameter per section"));
    }
    let through = through(&surface, sections, params)?;
    Ok(Skinned { surface, through })
}

/// A certified bound of `|S(u, v_k) - C_k(u)|` over the rows `C_k` of `rows` at `v` (module
/// docs): FT1's interpolation bound per control column, divided through the weights where either has
/// any. Columns bound the surface only on the basis of the rows, so another one is a defect.
fn through<const D: usize>(
    s: &NurbsSurface<D>,
    rows: &CompatibleCurves<D>,
    v: &[f64],
) -> Result<f64> {
    if s.knot_vector(ParamAxis::U) != rows.knot_vector() {
        return Err(defect("a skin is not on the knots of its sections"));
    }
    let kv = s.knot_vector(ParamAxis::V);
    let n = rows.knot_vector().point_count();
    let bound = SkinError::Through;
    let curve_err = |e| SkinError::Through(DeviationError::Curve(e));
    let columns = |net: &Net<[f64; D]>, data: &[[f64; D]]| -> Result<f64> {
        let mut most = 0.0_f64;
        for i in 0..n {
            let row = net.row(i).ok_or(defect("a net row is missing"))?;
            let c = NurbsCurve::new(kv.clone(), row.to_vec(), None).map_err(curve_err)?;
            most = most
                .max(deviation::interpolation_bound(&c, v, &column(data, n, i)).map_err(bound)?);
        }
        Ok(most)
    };
    // The bound below from its parts. Both errors are divided by the lower weight before the weight
    // error is multiplied by the reach, since a product of two small numbers can vanish where its
    // quotient by a third doesn't; a quotient that vanishes still is less than the least number,
    // added back.
    let of = |d_a: f64, d_w: f64, lo: f64| -> Result<f64> {
        let overflows = SkinError::Through(DeviationError::BoundOverflows);
        let mut reach = 0.0_f64;
        for p in rows.points() {
            reach = reach.max(deviation::norm_up(p).ok_or(overflows)?);
        }
        let out = (d_a / lo + reach * (d_w / lo)) * (1.0 + gamma(6)) + 4.0 * f64::from_bits(1);
        if out.is_finite() {
            Ok(out)
        } else {
            Err(overflows)
        }
    };
    let (Some(swp), Some(sw)) = (s.weighted_points(), s.weights()) else {
        let (Some(wp), Some(w)) = (rows.weighted_points(), rows.weights()) else {
            return columns(s.points(), rows.points());
        };
        // The bound below with W' = 1 everywhere.
        let d_w = w.iter().fold(0.0_f64, |m, x| m.max((1.0 - x).abs())) * (1.0 + gamma(1));
        return of(columns(s.points(), wp)?, d_w, 1.0);
    };
    let unit: Vec<f64>;
    let (wp, w) = if let (Some(wp), Some(w)) = (rows.weighted_points(), rows.weights()) {
        (wp, w)
    } else {
        unit = vec![1.0; rows.points().len()];
        (rows.points(), unit.as_slice())
    };
    // |A' / W' - A / W| = |(A' - A) - X (W' - W)| / W' <= (dA + R dW) / (W_min - dW), with
    // X = A / W in the hull of the section's points (|X| <= R) and W at least the least
    // weight (a convex combination of the weights).
    let d_a = columns(swp, wp)?;
    let w1: Vec<[f64; 1]> = w.iter().map(|&x| [x]).collect();
    let mut d_w = 0.0_f64;
    for i in 0..n {
        let row = sw.row(i).ok_or(defect("a weight row is missing"))?;
        let c = NurbsCurve::new(kv.clone(), row.iter().map(|&x| [x]).collect(), None)
            .map_err(curve_err)?;
        d_w = d_w.max(deviation::interpolation_bound(&c, v, &column(&w1, n, i)).map_err(bound)?);
    }
    let least = w.iter().copied().fold(f64::INFINITY, f64::min);
    let lo = least * (1.0 - gamma(1)) - d_w;
    if lo.is_nan() || lo <= 0.0 {
        return Err(SkinError::WeightsLost);
    }
    of(d_a, d_w, lo)
}
