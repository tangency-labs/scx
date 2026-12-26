// Written for solidcorex. Apache-2.0.
//! Why a fit cannot be made.
//!
//! One error type for the module, a typed cause per variant (01 §5.1). Every cause is the
//! caller's data or request, except [`FitError::Defect`]; none is a retry or a looser answer
//! (R2), and the pin's `NL_*_ERR` numbers have no counterpart.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `InvalidInput` for no or one point, a degree too high for the points | [`FitError::TooFewPoints`], [`FitError::TooFewControlPoints`] |
//! | interior parameters left `0.0` when the chord total is at most `PTOL` (`bug:spline-fit-short-chord`) | [`FitError::ZeroLength`] |
//! | a decomposition failing on a pivot below `LU_TOL` | [`FitError::Singular`] |
//! | parameters or knots out of order, caught (or not) by the decomposition | [`FitError::ParametersNotIncreasing`], [`FitError::EndsNotOnDomain`] |
//! | `fill_end_derivs` estimating a missing end derivative from the data | none: every end condition is stated by the caller |
//! | `refit_within`'s `InvalidInput` texts (a tolerance, a degree, a direction, a domain) | [`FitError::Aim`], [`FitError::Degree`], [`FitError::Directions`], [`FitError::Direction`], [`FitError::StartAgainst`], [`FitError::EndAgainst`], [`FitError::Domain`] |
//! | `approx_end_directions`' `NurbsFailure::Input` for a singular reach system | [`FitError::Reaches`] |
//! | a solve that overflows on finite data, returned with infinite or NaN control points | [`FitError::Overflow`] (04 11-30, TP-nurbs-a B2) |

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::cert::{MarkSampled, Site};
use scx_num::error::ErrorKind;

use crate::NurbsError;
use crate::deviation::DeviationError;

/// Why a fit cannot be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitError {
    /// Fewer data points than the request needs.
    TooFewPoints {
        /// The points given.
        count: usize,
        /// The fewest allowed.
        needed: usize,
    },
    /// A data point, an end derivative or a weight is infinite or NaN.
    NotFinite {
        /// Which datum: the point's index, or `usize::MAX` for an end derivative.
        index: usize,
    },
    /// The data are finite but a solved control point is not: the solve overflowed (data
    /// near `f64::MAX`, or a fit whose control points overshoot past it). The fit is not
    /// representable in `f64`; [`FitError::NotFinite`] names a datum that was not finite.
    Overflow {
        /// The first control point with a coordinate that is infinite or NaN.
        index: usize,
    },
    /// The chord (or centripetal) parameterisation of points that all coincide.
    ZeroLength,
    /// The number of parameters differs from the number of points.
    ParameterCount {
        /// The parameters given.
        count: usize,
        /// The points given.
        points: usize,
    },
    /// The number of weights differs from the number of points.
    WeightCount {
        /// The weights given.
        count: usize,
        /// The points given.
        points: usize,
    },
    /// A weight is not positive and finite.
    Weight {
        /// The point it belongs to.
        index: usize,
        /// Its value.
        weight: f64,
    },
    /// The parameters do not increase strictly from `index - 1` to `index`.
    ParametersNotIncreasing {
        /// The index of the later parameter.
        index: usize,
    },
    /// The first and last parameter are not the two ends of the knot vector's domain.
    EndsNotOnDomain,
    /// The knots are not clamped, so the curve does not start and end at its end control points.
    Unclamped,
    /// An end condition of derivative order `order` needs a degree above it (knot vectors by
    /// averaging) or at least equal to it (given knots).
    DegreeTooLow {
        /// The degree.
        degree: usize,
        /// The highest derivative order asked at one end.
        order: usize,
    },
    /// The number of knots does not give the number of control points the data and the end
    /// conditions determine.
    KnotCount {
        /// The control points the knots give.
        points: usize,
        /// The control points the data determine.
        expected: usize,
    },
    /// The end conditions fix more control points than the knots give.
    TooFewControlPoints {
        /// The control points the knots give.
        count: usize,
        /// The fewest that hold both ends' conditions and one more.
        needed: usize,
    },
    /// The system has no unique solution: column `column` has no pivot above rounding. The
    /// parameters and knots break the Schoenberg-Whitney condition (a span without data, or
    /// fewer data than control points), or a derivative the degree cannot express.
    Singular {
        /// The unknown with no pivot.
        column: usize,
    },
    /// A knot vector, basis or curve step failed.
    Nurbs(NurbsError),
    /// The distance a fit is within ([`FitAim::within`](super::FitAim::within)) is not finite
    /// and positive.
    Aim {
        /// The distance given.
        within: f64,
    },
    /// A degree of 0 or above [`MAX_DEGREE`](crate::MAX_DEGREE).
    Degree {
        /// The degree asked for.
        degree: usize,
    },
    /// An end direction on a degree below 2: a curve of degree 1 has no leg to hold apart from
    /// its end points.
    Directions {
        /// The degree asked for.
        degree: usize,
    },
    /// An end direction that is not finite or has no length.
    Direction,
    /// The start direction is against the source's own tangent there: the fit could leave the
    /// start along it only by turning back.
    StartAgainst,
    /// The end direction is against the source's own tangent there.
    EndAgainst,
    /// The source's domain is not finite, has no length, or is too short in floating point to
    /// sample.
    Domain {
        /// Its low end.
        lo: f64,
        /// Its high end.
        hi: f64,
    },
    /// The source is not finite at a parameter of its domain.
    SourceNotFinite {
        /// The parameter.
        t: f64,
    },
    /// A joint of the source ([`CurveFn::joints`](super::CurveFn::joints)) that is not finite,
    /// not above the one before it, or asks for its knot no times or more than `degree - 1`
    /// times (once on degree 1).
    Joint {
        /// The joint's index.
        index: usize,
    },
    /// The two reaches of the end directions have no unique least-squares value (the fit's two
    /// end legs are not independent of the other control points).
    Reaches,
    /// A degree other than 2 or 3 for an interpolation with a first derivative at every point
    /// ([`interpolate_tangents`](super::interpolate_tangents)).
    HermiteDegree {
        /// The degree asked for.
        degree: usize,
    },
    /// A degree below 2 for an interpolation on knots near a given knot vector
    /// ([`interpolate_near_knots`](super::interpolate_near_knots)), whose windows need the
    /// ideal knots of the degree below.
    NearDegree {
        /// The degree asked for.
        degree: usize,
    },
    /// A window outside `[0, 1]` for [`interpolate_near_knots`](super::interpolate_near_knots).
    Window {
        /// The window given.
        window: f64,
    },
    /// No curves to fit together ([`fit_shared_knots`](super::fit_shared_knots)).
    NoCurves,
    /// The budgets are not one per curve, each finite and positive
    /// ([`fit_shared_knots`](super::fit_shared_knots)).
    Budgets,
    /// Curves to fit together of different degrees or knot vectors
    /// ([`fit_shared_knots`](super::fit_shared_knots)).
    Members {
        /// The first curve that differs from the first.
        index: usize,
    },
    /// Curves of a dimension other than 2 or 3 ([`fit_shared_knots`](super::fit_shared_knots)).
    Dimension {
        /// The dimension.
        dimension: usize,
    },
    /// An end knot held more than `degree + 1` times or an inner knot more than `degree`: not
    /// one clamped piece ([`fit_shared_knots`](super::fit_shared_knots)).
    Multiplicity,
    /// A held knot that is not one of the source's inner knots, or held fewer than once or
    /// more times than the source holds it ([`fit_shared_knots`](super::fit_shared_knots)).
    HeldKnot {
        /// The knot.
        at: f64,
        /// The multiplicity asked.
        multiplicity: usize,
    },
    /// An even degree for a periodic interpolation
    /// ([`interpolate_periodic`](super::interpolate_periodic)): on evenly spaced parameters its
    /// system is singular for an even count of points.
    EvenDegree {
        /// The degree asked for.
        degree: usize,
    },
    /// More points than a fit's dense solve takes
    /// ([`MAX_PERIODIC_POINTS`](super::MAX_PERIODIC_POINTS)).
    TooManyPoints {
        /// The points given.
        count: usize,
        /// The most allowed.
        most: usize,
    },
    /// A confluent condition whose parameter is not finite or lies outside the domain
    /// ([`Confluent`](super::Confluent)).
    Condition {
        /// The condition's index.
        index: usize,
    },
    /// Two averaged knots of [`Confluent::lowest`](super::Confluent::lowest) coincide, or one
    /// falls on an end of the domain: four or more conditions at one parameter.
    Crowded {
        /// The knot.
        at: f64,
    },
    /// The certificate of a fit to a B-spline source failed.
    Deviation(DeviationError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the fit.
    Stopped(Stopped),
    /// A step failed through the module's own fault: an index its invariants rule out was
    /// missing. A bug.
    Defect {
        /// The step that failed.
        why: &'static str,
    },
}

impl FitError {
    /// What the caller can do about the error (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Nurbs(e) => e.kind(),
            Self::Deviation(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
            Self::TooFewPoints { .. }
            | Self::NotFinite { .. }
            | Self::Overflow { .. }
            | Self::ZeroLength
            | Self::ParameterCount { .. }
            | Self::WeightCount { .. }
            | Self::Weight { .. }
            | Self::ParametersNotIncreasing { .. }
            | Self::EndsNotOnDomain
            | Self::Unclamped
            | Self::DegreeTooLow { .. }
            | Self::KnotCount { .. }
            | Self::TooFewControlPoints { .. }
            | Self::Singular { .. }
            | Self::Aim { .. }
            | Self::Degree { .. }
            | Self::Directions { .. }
            | Self::Direction
            | Self::StartAgainst
            | Self::EndAgainst
            | Self::Domain { .. }
            | Self::SourceNotFinite { .. }
            | Self::Joint { .. }
            | Self::Reaches
            | Self::HermiteDegree { .. }
            | Self::NearDegree { .. }
            | Self::Window { .. }
            | Self::NoCurves
            | Self::Budgets
            | Self::Members { .. }
            | Self::Dimension { .. }
            | Self::Multiplicity
            | Self::HeldKnot { .. }
            | Self::EvenDegree { .. }
            | Self::TooManyPoints { .. }
            | Self::Condition { .. }
            | Self::Crowded { .. } => ErrorKind::Refused,
        }
    }

    /// The cause's stable name, unique in the module (research 62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFewPoints { .. } => "too_few_points",
            Self::NotFinite { .. } => "not_finite",
            Self::Overflow { .. } => "overflow",
            Self::ZeroLength => "zero_length",
            Self::ParameterCount { .. } => "parameter_count",
            Self::WeightCount { .. } => "weight_count",
            Self::Weight { .. } => "weight",
            Self::ParametersNotIncreasing { .. } => "parameters_not_increasing",
            Self::EndsNotOnDomain => "ends_not_on_domain",
            Self::Unclamped => "unclamped",
            Self::DegreeTooLow { .. } => "degree_too_low",
            Self::KnotCount { .. } => "knot_count",
            Self::TooFewControlPoints { .. } => "too_few_control_points",
            Self::Singular { .. } => "singular",
            Self::Nurbs(_) => "nurbs",
            Self::Aim { .. } => "aim",
            Self::Degree { .. } => "degree",
            Self::Directions { .. } => "directions",
            Self::Direction => "direction",
            Self::StartAgainst => "start_against",
            Self::EndAgainst => "end_against",
            Self::Domain { .. } => "domain",
            Self::SourceNotFinite { .. } => "source_not_finite",
            Self::Joint { .. } => "joint",
            Self::Reaches => "reaches",
            Self::HermiteDegree { .. } => "hermite_degree",
            Self::NearDegree { .. } => "near_degree",
            Self::Window { .. } => "window",
            Self::NoCurves => "no_curves",
            Self::Budgets => "budgets",
            Self::Members { .. } => "members",
            Self::Dimension { .. } => "dimension",
            Self::Multiplicity => "multiplicity",
            Self::HeldKnot { .. } => "held_knot",
            Self::EvenDegree { .. } => "even_degree",
            Self::TooManyPoints { .. } => "too_many_points",
            Self::Condition { .. } => "condition",
            Self::Crowded { .. } => "crowded",
            Self::Deviation(_) => "deviation",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
            Self::Defect { .. } => "defect",
        }
    }
}

/// A fit refuses alike under either arm of its one site, [`BoundSite::FitWithin`]
/// (`fit_within_under`): the sampled arm runs the same search, its halvings and its stop by
/// the same rule, with each span's certificate replaced by its estimate, so its refusals are
/// the Prove arm's causes (research 99 §3; a bound site decides nothing, research 105 §1). A
/// refusal ends the fit with nothing built, so no result is left to carry a mark; the
/// refusal is returned as it is. A decision site's error type wraps instead (R3).
///
/// [`BoundSite::FitWithin`]: scx_num::cert::BoundSite::FitWithin
impl MarkSampled for FitError {
    fn sampled(_: Site, inner: Self) -> Self {
        inner
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        Err(self)
    }
}

impl From<NurbsError> for FitError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

impl From<DeviationError> for FitError {
    fn from(e: DeviationError) -> Self {
        Self::Deviation(e)
    }
}

impl From<Exhausted> for FitError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for FitError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::TooFewPoints { count, needed } => {
                write!(f, "{count} data points, at least {needed} needed")
            }
            Self::NotFinite { index } => write!(f, "datum {index} is not finite"),
            Self::Overflow { index } => {
                write!(f, "control point {index} of the solved fit is not finite")
            }
            Self::Joint { index } => write!(
                f,
                "joint {index} of the source is not finite, not above the one before it, or \
                 repeats its knot a number of times the degree does not allow"
            ),
            Self::ZeroLength => f.write_str("the data points all coincide"),
            Self::ParameterCount { count, points } => {
                write!(f, "{count} parameters for {points} points")
            }
            Self::WeightCount { count, points } => write!(f, "{count} weights for {points} points"),
            Self::Weight { index, weight } => {
                write!(f, "weight {index} is {weight}, not positive and finite")
            }
            Self::ParametersNotIncreasing { index } => {
                write!(f, "parameter {index} is not above the one before it")
            }
            Self::EndsNotOnDomain => {
                f.write_str("the first and last parameter are not the ends of the domain")
            }
            Self::Unclamped => f.write_str("the end knots are not of multiplicity degree + 1"),
            Self::DegreeTooLow { degree, order } => {
                write!(
                    f,
                    "degree {degree} cannot take a derivative of order {order} at an end"
                )
            }
            Self::KnotCount { points, expected } => {
                write!(
                    f,
                    "the knots give {points} control points, the data determine {expected}"
                )
            }
            Self::TooFewControlPoints { count, needed } => {
                write!(
                    f,
                    "{count} control points, the end conditions need {needed}"
                )
            }
            Self::Singular { column } => {
                write!(
                    f,
                    "no unique fit: the system has no pivot for unknown {column}"
                )
            }
            Self::Nurbs(e) => write!(f, "{e}"),
            Self::Aim { within } => write!(f, "the aim {within} is not finite and positive"),
            Self::Degree { degree } => write!(f, "degree {degree} is 0 or above the most"),
            Self::Directions { degree } => {
                write!(f, "an end direction on degree {degree}, below 2")
            }
            Self::Direction => f.write_str("an end direction is not finite or has no length"),
            Self::StartAgainst => {
                f.write_str("the start direction is against the source's own tangent")
            }
            Self::EndAgainst => {
                f.write_str("the end direction is against the source's own tangent")
            }
            Self::Domain { lo, hi } => {
                write!(
                    f,
                    "the domain [{lo}, {hi}] is not finite or too short to sample"
                )
            }
            Self::SourceNotFinite { t } => write!(f, "the source is not finite at {t}"),
            Self::Reaches => f.write_str("the end directions' reaches have no unique fit"),
            Self::NearDegree { degree } => {
                write!(
                    f,
                    "degree {degree}: knots near a given vector need degree 2 or more"
                )
            }
            Self::Window { window } => write!(f, "the window {window} is not in [0, 1]"),
            Self::HermiteDegree { degree } => {
                write!(
                    f,
                    "degree {degree}: a derivative at every point takes 2 or 3"
                )
            }
            Self::NoCurves => f.write_str("no curves to fit together"),
            Self::Budgets => f.write_str("the budgets are not one per curve, finite and positive"),
            Self::Members { index } => {
                write!(f, "curve {index} differs from the first in degree or knots")
            }
            Self::Dimension { dimension } => {
                write!(f, "curves of dimension {dimension}, not 2 or 3")
            }
            Self::Multiplicity => f.write_str(
                "an end knot held more than the degree plus one times, or an inner knot more \
                 than the degree",
            ),
            Self::HeldKnot { at, multiplicity } => write!(
                f,
                "held knot {at} ({multiplicity} times) is not an inner knot of the source held \
                 that often"
            ),
            Self::EvenDegree { degree } => {
                write!(
                    f,
                    "degree {degree}: a periodic interpolation takes an odd degree"
                )
            }
            Self::TooManyPoints { count, most } => {
                write!(f, "{count} data points, at most {most} taken")
            }
            Self::Condition { index } => write!(
                f,
                "condition {index}: its parameter is not finite or lies outside the domain"
            ),
            Self::Crowded { at } => write!(
                f,
                "averaged knots meet at {at}: four or more conditions at one parameter"
            ),
            Self::Deviation(e) => write!(f, "{e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped(e) => write!(f, "{e}"),
            Self::Defect { why } => f.write_str(why),
        }
    }
}

impl std::error::Error for FitError {}
