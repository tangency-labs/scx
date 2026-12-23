// Written for solidcorex. Apache-2.0.
//! Why a control net or a NURBS surface cannot be built or evaluated, or an edit cannot be
//! made.
//!
//! Errors follow research 62 §10: every cause has a kind computed from it ([`kind`]), a
//! stable [`name`], and a Display of one frame. The construction causes are the caller's
//! data, kind `Refused` (63 X13); [`NurbsSurfaceError::BadKnots`], [`NurbsSurfaceError::Basis`]
//! and [`NurbsSurfaceError::Edit`] are context frames over the `scx-nurbs` error and inherit
//! its kind (62 D11). An edit whose exact answer has no double form is `Unsupported`
//! ([`NurbsSurfaceError::Overflow`]). The pin's
//! `InvalidInput` is [`ErrorKind`]'s `Refused`.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Surface::new`: `InvalidInput` (empty net, empty row, ragged rows, empty knots) | [`NetCause::Size`]; a ragged net cannot be built |
//! | `Surface::new`: `InvalidInput` (`MIXED_RATIONALITY`) | none: rationality is the type (`Option` of weights) |
//! | `counts_are_valid`: `SurfaceDefinition` (`n + p + 1 != r`, `m + q + 1 != s`) | [`NetCause::Count`] |
//! | `counts_are_valid`: `DegreeTooHigh` (above 17) | `scx_nurbs::NurbsError::Degree` (above 31) when the knot vector is built |
//! | `weights_are_valid`: `Weight` (outside `[1e-3, 100]`) | [`WeightCause::NotPositive`] (not positive and finite; any positive scale is a surface) |
//! | none: a weight zero by the domain fails late, in the enclosures | [`NurbsSurfaceError::WeightZero`] where [`NurbsSurface::check_weight_zeros`](crate::NurbsSurface::check_weight_zeros) proves one within a double's step of a patch corner along a side (PF1810) |
//! | `KnotVector::validate`: `Knots`, `KnotsDecrease` | `scx_nurbs::NurbsError` when the knot vector is built; [`NurbsSurfaceError::BadKnots`] for a break |
//! | none: non-finite points and weights pass | [`NetCause::NotFinite`], [`NetCause::WeightedNotFinite`], [`WeightCause::NotPositive`] |
//! | `Surface::eval`, `Surface::derivs`: the errors of `KnotVector::basis_eval` (a parameter outside the domain, a knot difference below `1e-24`) | [`NurbsSurfaceError::Basis`] over `NurbsError::ParameterNotFinite`, `Degenerate` or `DerivativeOrder`; outside the domain the end pieces continue |
//! | none: a non-finite point is returned | [`NurbsSurfaceError::Degenerate`] |
//! | `nurbs_partials_over_box`: `Unsupported` (a box past the knots, a crossed knot below the continuity) | [`NurbsSurfaceError::Enclosure`] over [`EnclosureCause::BoxOutside`], [`EnclosureCause::BelowContinuity`]: `Refused` |
//! | `nurbs_partials_over_piece`: `SectionNotProved(FaceWeightPositive)` | [`EnclosureCause::WeightsNotPositive`]: `Unsupported` |
//! | none: a span index and a box are trusted | [`EnclosureCause::NotAPiece`], [`EnclosureCause::BoxNotFinite`] |
//!
//! [`kind`]: NurbsSurfaceError::kind
//! [`name`]: NurbsSurfaceError::name

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_nurbs::NurbsError;
use scx_nurbs::deviation::DeviationError;

use crate::{Boundary, ParamAxis};

/// Why a control net or a NURBS surface cannot be built or evaluated, or an edit cannot be
/// made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NurbsSurfaceError {
    /// The control net does not fit the knots, or a point is not finite.
    BadNet(NetCause),
    /// The knots of one direction cannot carry a surface. A context frame: the cause is the
    /// `scx-nurbs` error, through [`std::error::Error::source`]. In this version it is
    /// [`NurbsError::Multiplicity`], an interior knot repeated `p + 1` times
    /// ([`KnotVector::check_continuous`](scx_nurbs::KnotVector::check_continuous)).
    BadKnots {
        /// The direction.
        axis: ParamAxis,
        /// Why.
        cause: NurbsError,
    },
    /// The weights do not fit the net, or one is not positive and finite.
    BadWeights(WeightCause),
    /// A knot insertion, degree elevation or split along `axis` failed on the curves of the
    /// net's lines along it. A context frame: the cause is the `scx-nurbs` curve edit's
    /// error, through [`std::error::Error::source`], and the kind is its kind (a parameter
    /// outside the domain is `Refused`, a degree above the cap `Exhausted`, an elevation that
    /// lost the surface `Unsupported`).
    Edit {
        /// The direction edited.
        axis: ParamAxis,
        /// Why.
        cause: NurbsError,
    },
    /// The basis of one direction cannot be evaluated at the parameter given. A context frame
    /// over the `scx-nurbs` error: `NurbsError::ParameterNotFinite`, `Degenerate` (a parameter
    /// so far outside the domain that a knot difference rounds away) or `DerivativeOrder`.
    Basis {
        /// The direction.
        axis: ParamAxis,
        /// Why.
        cause: NurbsError,
    },
    /// A zero of the weights is proved within one step of doubles of the domain along
    /// `axis` ([`NurbsSurface::check_weight_zeros`](crate::NurbsSurface::check_weight_zeros),
    /// PF1810): no certified enclosure of the surface can settle there. A context frame
    /// over [`NurbsError::WeightZeroNearDomain`] (the parameter along `axis`), whose kind
    /// (`Unsupported`) it takes.
    WeightZero {
        /// The direction.
        axis: ParamAxis,
        /// The zero.
        cause: NurbsError,
    },
    /// The evaluation at `uv` is not finite: a value overflowed (far outside the domain, or
    /// control points near the largest double).
    Degenerate {
        /// The parameters `[u, v]`.
        uv: [f64; 2],
    },
    /// The surface is not proved closed across the ends of `axis`
    /// ([`NurbsSurface::with_period`](crate::NurbsSurface::with_period)): the knots are not
    /// clamped there, the domain's length is not exact, the end rows' weights differ, or a
    /// pair of their points lies farther apart than the rounding scale.
    NotClosed {
        /// The direction.
        axis: ParamAxis,
    },
    /// The surface is closed across the ends of `axis` but not smooth there: the partial
    /// along `axis` on one side is not the other's times one positive factor at every
    /// parameter across ([`NurbsSurface::seam_moved`](crate::NurbsSurface::seam_moved)). Its
    /// seam is a crease, part of the shape, and is not moved.
    SeamCrease {
        /// The direction.
        axis: ParamAxis,
    },
    /// A tolerance is negative, infinite or NaN
    /// ([`NurbsSurface::remove_knot`](crate::NurbsSurface::remove_knot) and its siblings).
    Tolerance {
        /// The tolerance given.
        value: f64,
    },
    /// Two surfaces' lines along `axis` do not pair up: their knot vectors across it differ
    /// ([`NurbsSurface::distance_along`](crate::NurbsSurface::distance_along)).
    LinesUnpaired {
        /// The direction of the lines.
        axis: ParamAxis,
    },
    /// A certified distance between two surfaces' lines along `axis` cannot be given. A
    /// context frame over the `scx-nurbs` deviation error, whose kind it takes.
    Deviation {
        /// The direction of the lines.
        axis: ParamAxis,
        /// Why.
        cause: DeviationError,
    },
    /// A side cannot be extended
    /// ([`NurbsSurface::extended_side`](crate::NurbsSurface::extended_side)).
    Extension {
        /// The side.
        side: Boundary,
        /// Why.
        cause: ExtendCause,
    },
    /// The transform's matrix has a coefficient that is infinite or NaN.
    AffineNotFinite,
    /// A transformed control point, or its homogeneous point, overflowed to infinity.
    Overflow(NetCause),
    /// An enclosure over a box of parameters cannot be taken
    /// ([`NurbsSurface::partials_over`](crate::NurbsSurface::partials_over)).
    Enclosure(EnclosureCause),
    /// A box cannot restrict the surface ([`NurbsSurface::restrict`](crate::NurbsSurface::restrict)).
    Restrict(RestrictCause),
    /// A collapse or a pole normal cannot be decided
    /// ([`NurbsSurface::collapse`](crate::NurbsSurface::collapse),
    /// [`NurbsSurface::pole_normal`](crate::NurbsSurface::pole_normal)).
    Collapse(CollapseCause),
    /// [`CompatibleSurfaces::from_surfaces`](crate::CompatibleSurfaces::from_surfaces) was
    /// given no surfaces.
    NoSurfaces,
    /// The caller's stop was set while a long search ran
    /// ([`NurbsSurface::certify_regular`](crate::NurbsSurface::certify_regular)).
    Stopped(Stopped),
    /// The caller's budget ran out while a long search ran
    /// ([`NurbsSurface::planar_fold`](crate::NurbsSurface::planar_fold)).
    Exhausted(Exhausted),
    /// A step failed through the crate's own fault: values that the edited surface's
    /// invariants guarantee were refused or missing. A bug.
    Defect {
        /// The step that failed.
        why: &'static str,
    },
}

/// Why a control net does not fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NetCause {
    /// `len` values do not fill `rows` rows of `cols` (or a side is zero).
    Size {
        /// The values given.
        len: usize,
        /// The rows asked for.
        rows: usize,
        /// The columns asked for.
        cols: usize,
    },
    /// The net has `count` points along `axis` (rows for u, columns for v); the knots of
    /// that direction need `expected`.
    Count {
        /// The direction.
        axis: ParamAxis,
        /// The points the net has along it.
        count: usize,
        /// The points the knots need (`m - p`).
        expected: usize,
    },
    /// A coordinate of the control point `P[row][col]` is infinite or NaN (for a surface from
    /// homogeneous points: of `w P / w`).
    NotFinite {
        /// The row (u index).
        row: usize,
        /// The column (v index).
        col: usize,
    },
    /// A coordinate of the homogeneous point `w P` at `[row][col]` is infinite or NaN.
    WeightedNotFinite {
        /// The row (u index).
        row: usize,
        /// The column (v index).
        col: usize,
    },
}

/// Why a box cannot restrict a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RestrictCause {
    /// The `axis` range of the box is not inside the domain of that direction (a surface
    /// restricted past its domain would need values it does not have).
    Outside {
        /// The direction.
        axis: ParamAxis,
        /// The range `[lo, hi]` given.
        range: [f64; 2],
        /// The domain of that direction.
        domain: [f64; 2],
    },
    /// The `axis` range of the box is a single parameter: the piece would have no area.
    /// Take an iso-curve ([`NurbsSurface::iso`](crate::NurbsSurface::iso)) instead.
    Empty {
        /// The direction.
        axis: ParamAxis,
        /// The parameter.
        at: f64,
    },
    /// A knot of the surface lies strictly inside the box along `axis`, so the box is not
    /// one polynomial piece ([`NurbsSurface::bernstein_over`](crate::NurbsSurface::bernstein_over)).
    Interior {
        /// The direction.
        axis: ParamAxis,
        /// The knot.
        knot: f64,
    },
}

impl RestrictCause {
    /// The cause's kind: always [`ErrorKind::Refused`], the box is the caller's.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Outside { .. } => "restrict_box_outside_domain",
            Self::Empty { .. } => "restrict_box_empty",
            Self::Interior { .. } => "restrict_box_interior_knot",
        }
    }
}

impl fmt::Display for RestrictCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Outside {
                axis,
                range: [lo, hi],
                domain: [a, b],
            } => write!(
                f,
                "the {axis} range [{lo}, {hi}] is not inside the domain [{a}, {b}]"
            ),
            Self::Empty { axis, at } => write!(f, "the {axis} range is the single value {at}"),
            Self::Interior { axis, knot } => {
                write!(
                    f,
                    "the {axis} knot {knot} is inside the box: not one polynomial piece"
                )
            }
        }
    }
}

/// Why a collapse ([`NurbsSurface::collapsed`](crate::NurbsSurface::collapsed)) or a pole
/// normal ([`NurbsSurface::pole_normal`](crate::NurbsSurface::pole_normal)) cannot be decided.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CollapseCause {
    /// The reach is not finite or is negative.
    Reach {
        /// The reach given.
        reach: f64,
    },
    /// The `axis` parameter is not finite.
    ParameterNotFinite {
        /// The direction.
        axis: ParamAxis,
    },
    /// The `axis` parameter, which an iso-line across it holds, is off its domain.
    ParameterOutside {
        /// The direction.
        axis: ParamAxis,
        /// The parameter.
        at: f64,
        /// The domain of that direction.
        domain: [f64; 2],
    },
    /// The range along `axis` is not finite, or misses the domain.
    Range {
        /// The direction.
        axis: ParamAxis,
        /// The range given.
        range: [f64; 2],
    },
    /// Whether the iso-line along `axis` through `uv` is within the reach of one point is not
    /// proved either way: a point of it has no bounded rounding (it overflows), or a procedural
    /// surface's net, known to a bound or an estimate, does not settle it.
    NotCertified {
        /// The direction.
        axis: ParamAxis,
        /// The parameters.
        uv: [f64; 2],
    },
    /// The direction of approach is zero or not finite.
    Direction {
        /// The direction given.
        dir: [f64; 2],
    },
    /// Every term of the normal's expansion to order 3 may vanish: a pole of higher order,
    /// or one the enclosure cannot separate from zero.
    HighOrderPole {
        /// The parameters.
        uv: [f64; 2],
        /// The direction of approach.
        dir: [f64; 2],
    },
    /// The 3-D direction a pole's iso-line should leave along is zero or not finite
    /// ([`NurbsSurface::pole_param_toward`](crate::NurbsSurface::pole_param_toward)).
    Toward {
        /// The direction given.
        dir: [f64; 3],
    },
    /// The side is not one point within the reach.
    NotAPole {
        /// The side.
        side: Boundary,
    },
    /// No iso-line leaves the pole with a positive alignment to the direction (every
    /// leaving tangent points away from it, or vanishes).
    NoTangentToward {
        /// The side.
        side: Boundary,
    },
    /// The stationary points of a span's alignment could not be isolated.
    PoleSearch {
        /// The side.
        side: Boundary,
    },
    /// The parameters are off the knot range, and moving them onto it shifts the surface by
    /// up to `shift`, not under the reach (the pin's `OffRangeBeyondReach`).
    OffRange {
        /// The parameters.
        uv: [f64; 2],
        /// The bound on twice the shift.
        shift: f64,
        /// The reach.
        reach: f64,
    },
    /// A rational net past both of its knot ranges: its continuation across is not bounded.
    RationalPastBoth,
    /// A strip, a move or a centre that is not finite, empty or negative.
    Strip,
    /// A partial bound asked of a net with more than one weight.
    RationalNet,
    /// A weight of a rational net, continued over `piece` along `axis`, is not certified
    /// positive.
    ContinuedWeight {
        /// The direction.
        axis: ParamAxis,
        /// The piece of the strip along it.
        piece: [f64; 2],
    },
    /// The weights' products on a rational net leave the normal range (underflow).
    WeightProducts,
    /// A bound that is not finite (overflow) or, positive, not normal.
    BoundNotFinite,
    /// The tolerance is not finite or is negative.
    Tolerance {
        /// The tolerance given.
        tolerance: f64,
    },
    /// Moving a pcurve onto the knot range shifts the surface by more than the tolerance.
    Displacement {
        /// The bound on the shift.
        displacement: f64,
        /// The tolerance.
        tolerance: f64,
    },
    /// The surface is periodic along `axis`: its parameter wraps, so a pcurve is not moved
    /// onto the range.
    Periodic {
        /// The direction.
        axis: ParamAxis,
    },
}

/// Why a side cannot be extended ([`NurbsSurfaceError::Extension`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ExtendCause {
    /// `to` is not past the side: inside the domain, on the side, or not finite.
    NotPast {
        /// The parameter asked for.
        to: f64,
    },
    /// A line's first leg at the side has no length, so its reflection plane has no normal
    /// (G1, G2; SMLib's geometry error).
    FlatLeg {
        /// The line (its index across the side).
        line: usize,
    },
    /// The rational G2 correction's least squares system has dependent columns.
    Correction,
    /// The long extension's two-step split went past
    /// [`MAX_EXTEND_DEPTH`](crate::MAX_EXTEND_DEPTH), or a mirror extension needs more steps
    /// than [`MAX_MIRROR_STEPS`](crate::MAX_MIRROR_STEPS).
    TooDeep,
    /// The net is of degree 0 along the extended direction, or its rows have no more points
    /// than the degree ([`SideRows::of`](crate::SideRows::of)).
    NetTooSmall,
    /// The side's end knot is not `p + 1` times.
    NotClamped,
    /// The step past the side is not finite and positive.
    NotPositive {
        /// The step asked for.
        step: f64,
    },
    /// The step is shorter than the side's end knot can carry
    /// ([`SideRows::least_step`](crate::SideRows::least_step)).
    BelowLeastStep {
        /// The step asked for.
        step: f64,
        /// The least step.
        least: f64,
    },
    /// A mirror step would leave a remainder shorter than a least step, and the ask cannot
    /// be split around it.
    Sliver {
        /// The step reached before it, which can be asked for.
        reached: f64,
    },
    /// The Ruled product form needs knots clamped across the side.
    AcrossNotClamped,
}

impl ExtendCause {
    /// The cause's kind: [`ErrorKind::Refused`] for the caller's data,
    /// [`ErrorKind::Unsupported`] where the construction cannot be made.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotPast { .. }
            | Self::FlatLeg { .. }
            | Self::NetTooSmall
            | Self::NotClamped
            | Self::NotPositive { .. }
            | Self::BelowLeastStep { .. }
            | Self::Sliver { .. }
            | Self::AcrossNotClamped => ErrorKind::Refused,
            Self::Correction | Self::TooDeep => ErrorKind::Unsupported,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotPast { .. } => "extension_not_past_side",
            Self::FlatLeg { .. } => "extension_flat_leg",
            Self::Correction => "extension_correction_unsolved",
            Self::TooDeep => "extension_too_deep",
            Self::NetTooSmall => "extension_net_too_small",
            Self::NotClamped => "extension_side_not_clamped",
            Self::NotPositive { .. } => "extension_step_not_positive",
            Self::BelowLeastStep { .. } => "extension_below_least_step",
            Self::Sliver { .. } => "extension_sliver",
            Self::AcrossNotClamped => "extension_across_not_clamped",
        }
    }
}

impl fmt::Display for ExtendCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPast { to } => write!(f, "{to} is not past the side"),
            Self::FlatLeg { line } => write!(f, "line {line} has a first leg of no length"),
            Self::Correction => f.write_str("the rational G2 correction cannot be solved"),
            Self::TooDeep => f.write_str("the extension needs too many steps"),
            Self::NetTooSmall => f.write_str("the net is too small to extend"),
            Self::NotClamped => f.write_str("the side's end knot is not clamped"),
            Self::NotPositive { step } => write!(f, "the step {step} is not finite and positive"),
            Self::BelowLeastStep { step, least } => {
                write!(
                    f,
                    "the step {step} is shorter than the side's least step {least}"
                )
            }
            Self::Sliver { reached } => write!(
                f,
                "the extension would end in a sliver span; a step of {reached} is reached"
            ),
            Self::AcrossNotClamped => f.write_str("the knots across the side are not clamped"),
        }
    }
}

impl CollapseCause {
    /// The cause's kind: [`ErrorKind::Refused`] for the caller's data,
    /// [`ErrorKind::Unsupported`] where the arithmetic cannot decide.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotCertified { .. }
            | Self::HighOrderPole { .. }
            | Self::PoleSearch { .. }
            | Self::RationalPastBoth
            | Self::ContinuedWeight { .. }
            | Self::WeightProducts
            | Self::BoundNotFinite => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Reach { .. } => "collapse_reach_invalid",
            Self::ParameterNotFinite { .. } => "collapse_parameter_not_finite",
            Self::ParameterOutside { .. } => "collapse_parameter_outside",
            Self::Range { .. } => "collapse_range_invalid",
            Self::NotCertified { .. } => "collapse_not_certified",
            Self::Direction { .. } => "pole_direction_invalid",
            Self::HighOrderPole { .. } => "pole_order_too_high",
            Self::Toward { .. } => "pole_toward_invalid",
            Self::NotAPole { .. } => "pole_side_not_a_pole",
            Self::NoTangentToward { .. } => "pole_no_tangent_toward",
            Self::PoleSearch { .. } => "pole_search_undecided",
            Self::OffRange { .. } => "collapse_off_range_beyond_reach",
            Self::RationalPastBoth => "off_range_rational_past_both",
            Self::Strip => "off_range_strip_invalid",
            Self::RationalNet => "partial_bound_rational_net",
            Self::ContinuedWeight { .. } => "off_range_weight_not_positive",
            Self::WeightProducts => "off_range_weight_products_underflow",
            Self::BoundNotFinite => "off_range_bound_not_finite",
            Self::Tolerance { .. } => "onto_knots_tolerance_invalid",
            Self::Displacement { .. } => "onto_knots_past_tolerance",
            Self::Periodic { .. } => "onto_knots_periodic",
        }
    }
}

impl fmt::Display for CollapseCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Reach { reach } => write!(f, "the reach {reach} is not finite and not negative"),
            Self::ParameterNotFinite { axis } => write!(f, "the {axis} parameter is not finite"),
            Self::ParameterOutside {
                axis,
                at,
                domain: [a, b],
            } => write!(f, "the {axis} parameter {at} is off the domain [{a}, {b}]"),
            Self::Range {
                axis,
                range: [a, b],
            } => write!(
                f,
                "the {axis} range [{a}, {b}] is not finite or misses the domain"
            ),
            Self::NotCertified { axis, uv: [u, v] } => write!(
                f,
                "the iso-line along {axis} through ({u}, {v}) has a point whose rounding is not bounded"
            ),
            Self::Direction { dir: [a, b] } => {
                write!(f, "({a}, {b}) is not a direction of approach")
            }
            Self::HighOrderPole {
                uv: [u, v],
                dir: [a, b],
            } => write!(
                f,
                "no normal at ({u}, {v}) along ({a}, {b}): every term to order 3 may vanish"
            ),
            Self::Toward { dir: [a, b, c] } => {
                write!(
                    f,
                    "({a}, {b}, {c}) is not a direction to leave a pole along"
                )
            }
            Self::NotAPole { side } => write!(f, "the {side} side is not one point"),
            Self::NoTangentToward { side } => write!(
                f,
                "no iso-line leaves the pole at the {side} side toward the direction"
            ),
            Self::PoleSearch { side } => write!(
                f,
                "the most aligned iso-line at the {side} side could not be isolated"
            ),
            Self::OffRange {
                uv: [u, v],
                shift,
                reach,
            } => write!(
                f,
                "({u}, {v}) is off the knot range; moving it onto the range shifts the surface by up to {shift}, not under the reach {reach}"
            ),
            Self::RationalPastBoth => {
                f.write_str("a rational net past both of its knot ranges is not bounded there")
            }
            Self::Strip => {
                f.write_str("a strip, a move or a centre that is not finite or is empty")
            }
            Self::RationalNet => f.write_str("a partial bound of a net with more than one weight"),
            Self::ContinuedWeight {
                axis,
                piece: [a, b],
            } => write!(
                f,
                "a weight continued over [{a}, {b}] along {axis} is not certified positive"
            ),
            Self::WeightProducts => {
                f.write_str("the weights' products of a rational net underflow")
            }
            Self::BoundNotFinite => f.write_str("a shift bound that is not finite"),
            Self::Tolerance { tolerance } => {
                write!(
                    f,
                    "the tolerance {tolerance} is not finite and not negative"
                )
            }
            Self::Displacement {
                displacement,
                tolerance,
            } => write!(
                f,
                "moving the pcurve onto the knot range shifts the surface by up to {displacement}, past the tolerance {tolerance}"
            ),
            Self::Periodic { axis } => write!(
                f,
                "the surface is periodic along {axis}; a pcurve is not moved onto its range"
            ),
        }
    }
}

/// Why the weights of a rational surface do not fit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum WeightCause {
    /// The weight net is `rows × cols`; the control net is `net_rows × net_cols`.
    Shape {
        /// The weight net's rows.
        rows: usize,
        /// The weight net's columns.
        cols: usize,
        /// The control net's rows.
        net_rows: usize,
        /// The control net's columns.
        net_cols: usize,
    },
    /// The weight at `[row][col]` is zero, negative, infinite or NaN.
    NotPositive {
        /// The row (u index).
        row: usize,
        /// The column (v index).
        col: usize,
        /// The weight.
        weight: f64,
    },
}

/// Why an enclosure over a box cannot be taken.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EnclosureCause {
    /// `span` is not a non-empty span of the `axis` knots (`p <= span < count`, `U[span] <
    /// U[span + 1]`).
    NotAPiece {
        /// The direction.
        axis: ParamAxis,
        /// The span index given.
        span: usize,
    },
    /// The `axis` range of the box has an end that is infinite or NaN, or its ends are out
    /// of order.
    BoxNotFinite {
        /// The direction.
        axis: ParamAxis,
        /// The range `[lo, hi]` given.
        range: [f64; 2],
    },
    /// The `axis` range of the box is not inside the domain (where the surface is not
    /// defined, no piece is the surface).
    BoxOutside {
        /// The direction.
        axis: ParamAxis,
        /// The range `[lo, hi]` given.
        range: [f64; 2],
        /// The domain of that direction.
        domain: [f64; 2],
    },
    /// The box crosses the `axis` knot line at `knot`, where the surface is continuous to
    /// order `continuity` (the degree minus the knot's multiplicity), below the `needed`
    /// asked for. Cut the box there.
    BelowContinuity {
        /// The direction.
        axis: ParamAxis,
        /// The knot crossed.
        knot: f64,
        /// The surface's continuity there.
        continuity: usize,
        /// The continuity asked for.
        needed: usize,
    },
    /// The weight function's enclosure over the box, `weight`, is not positive: the box is
    /// too wide for the form to prove the weights positive, and a smaller one may.
    WeightsNotPositive {
        /// The enclosure of the weight function.
        weight: Ivl,
    },
    /// The `axis` range of the box is not the point `at` of an expansion taken one point
    /// wide in that direction, which holds only the orders a point needs there.
    OffExpansion {
        /// The direction.
        axis: ParamAxis,
        /// The range `[lo, hi]` given.
        range: [f64; 2],
        /// The expansion's point in that direction.
        at: f64,
    },
}

impl EnclosureCause {
    /// The cause's kind: [`ErrorKind::Refused`] for the caller's spans and boxes,
    /// [`ErrorKind::Unsupported`] for weights the form cannot prove positive.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::WeightsNotPositive { .. } => ErrorKind::Unsupported,
            Self::NotAPiece { .. }
            | Self::BoxNotFinite { .. }
            | Self::BoxOutside { .. }
            | Self::BelowContinuity { .. }
            | Self::OffExpansion { .. } => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotAPiece { .. } => "span_not_a_piece",
            Self::BoxNotFinite { .. } => "box_not_finite",
            Self::BoxOutside { .. } => "box_outside_domain",
            Self::BelowContinuity { .. } => "box_crosses_rough_knot",
            Self::WeightsNotPositive { .. } => "weights_not_proved_positive",
            Self::OffExpansion { .. } => "box_off_expansion",
        }
    }
}

impl fmt::Display for EnclosureCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NotAPiece { axis, span } => {
                write!(f, "{span} is not a span of the {axis} knots")
            }
            Self::BoxNotFinite {
                axis,
                range: [lo, hi],
            } => write!(
                f,
                "the {axis} range [{lo}, {hi}] is not finite and in order"
            ),
            Self::BoxOutside {
                axis,
                range: [lo, hi],
                domain: [a, b],
            } => write!(
                f,
                "the {axis} range [{lo}, {hi}] is not inside the domain [{a}, {b}]"
            ),
            Self::BelowContinuity {
                axis,
                knot,
                continuity,
                needed,
            } => write!(
                f,
                "the box crosses the {axis} knot {knot}, of continuity {continuity}, below {needed}"
            ),
            Self::WeightsNotPositive { weight } => write!(
                f,
                "the weights are not proved positive over the box: [{}, {}]",
                weight.lo, weight.hi
            ),
            Self::OffExpansion {
                axis,
                range: [lo, hi],
                at,
            } => write!(
                f,
                "the {axis} range [{lo}, {hi}] is not the point {at} the expansion is taken at"
            ),
        }
    }
}

impl NurbsSurfaceError {
    /// The error's kind: [`ErrorKind::Refused`] (the net, weights, matrix and parameters are
    /// the caller's), the `scx-nurbs` cause's under [`Self::BadKnots`], [`Self::Basis`] and
    /// [`Self::Edit`] (62 D11), [`ErrorKind::Unsupported`] for a result with no double form, and
    /// [`ErrorKind::Defect`]; an enclosure's cause's ([`EnclosureCause::kind`]).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::BadKnots { cause, .. }
            | Self::Basis { cause, .. }
            | Self::Edit { cause, .. }
            | Self::WeightZero { cause, .. } => cause.kind(),
            Self::BadNet(_)
            | Self::BadWeights(_)
            | Self::Degenerate { .. }
            | Self::NotClosed { .. }
            | Self::SeamCrease { .. }
            | Self::NoSurfaces
            | Self::AffineNotFinite
            | Self::Tolerance { .. }
            | Self::LinesUnpaired { .. } => ErrorKind::Refused,
            Self::Deviation { cause, .. } => cause.kind(),
            Self::Extension { cause, .. } => cause.kind(),
            Self::Restrict(c) => c.kind(),
            Self::Collapse(c) => c.kind(),
            Self::Overflow(_) => ErrorKind::Unsupported,
            Self::Enclosure(c) => c.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
            Self::Stopped(s) => s.kind(),
            Self::Exhausted(e) => e.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::BadNet(c) => c.name(),
            Self::BadKnots { .. } => "knots_break_surface",
            Self::BadWeights(c) => c.name(),
            Self::Basis { .. } => "basis_unevaluable",
            Self::WeightZero { .. } => "weight_zero_near_domain",
            Self::Degenerate { .. } => "evaluation_not_finite",
            Self::NotClosed { .. } => "not_closed",
            Self::SeamCrease { .. } => "seam_crease",
            Self::Edit { .. } => "line_edit_failed",
            Self::AffineNotFinite => "affine_not_finite",
            Self::Tolerance { .. } => "tolerance",
            Self::LinesUnpaired { .. } => "lines_unpaired",
            Self::Deviation { .. } => "deviation",
            Self::Extension { cause, .. } => cause.name(),
            Self::Overflow(_) => "transform_overflow",
            Self::Enclosure(c) => c.name(),
            Self::Restrict(c) => c.name(),
            Self::Collapse(c) => c.name(),
            Self::NoSurfaces => "no_surfaces",
            Self::Defect { .. } => "defect",
            Self::Stopped(s) => s.name(),
            Self::Exhausted(e) => e.name(),
        }
    }
}

impl NetCause {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Size { .. } => "net_size",
            Self::Count { .. } => "net_count",
            Self::NotFinite { .. } => "point_not_finite",
            Self::WeightedNotFinite { .. } => "weighted_point_not_finite",
        }
    }
}

impl WeightCause {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Shape { .. } => "weights_shape",
            Self::NotPositive { .. } => "weight_not_positive",
        }
    }
}

impl fmt::Display for NurbsSurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BadNet(c) => c.fmt(f),
            Self::BadKnots { axis, .. } => write!(f, "the {axis} knots cannot carry a surface"),
            Self::BadWeights(c) => c.fmt(f),
            Self::Basis { axis, .. } => write!(f, "the {axis} basis cannot be evaluated"),
            Self::WeightZero { axis, .. } => {
                write!(
                    f,
                    "a zero of the weights lies too close to the {axis} domain"
                )
            }
            Self::Degenerate { uv: [u, v] } => {
                write!(f, "the surface is not finite at ({u}, {v})")
            }
            Self::Edit { axis, .. } => write!(f, "the edit along {axis} failed"),
            Self::NotClosed { axis } => {
                write!(f, "the surface is not proved closed across its {axis} ends")
            }
            Self::SeamCrease { axis } => {
                write!(f, "the surface's {axis} seam is a crease, not smooth")
            }
            Self::AffineNotFinite => f.write_str("the transform is not finite"),
            Self::Tolerance { value } => {
                write!(f, "the tolerance {value} is not finite and non-negative")
            }
            Self::LinesUnpaired { axis } => {
                write!(f, "the surfaces' lines along {axis} do not pair up")
            }
            Self::Deviation { axis, .. } => {
                write!(
                    f,
                    "the distance between the lines along {axis} cannot be bounded"
                )
            }
            Self::Extension { side, cause } => {
                write!(f, "the side {side} cannot be extended: {cause}")
            }
            Self::Overflow(c) => write!(f, "the transform overflows: {c}"),
            Self::Enclosure(c) => c.fmt(f),
            Self::Restrict(c) => c.fmt(f),
            Self::Collapse(c) => c.fmt(f),
            Self::NoSurfaces => f.write_str("no surfaces to make compatible"),
            Self::Defect { why } => write!(f, "internal defect: {why}"),
            Self::Stopped(s) => s.fmt(f),
            Self::Exhausted(e) => e.fmt(f),
        }
    }
}

impl fmt::Display for NetCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Size { len, rows, cols } if rows == 0 || cols == 0 => {
                write!(f, "a net of {rows} × {cols} is empty ({len} values)")
            }
            Self::Size { len, rows, cols } => {
                write!(f, "{len} values do not fill a net of {rows} × {cols}")
            }
            Self::Count {
                axis,
                count,
                expected,
            } => write!(
                f,
                "the net has {count} control points along {axis}, the knots need {expected}"
            ),
            Self::NotFinite { row, col } => {
                write!(f, "control point [{row}][{col}] is not finite")
            }
            Self::WeightedNotFinite { row, col } => {
                write!(f, "homogeneous control point [{row}][{col}] is not finite")
            }
        }
    }
}

impl fmt::Display for WeightCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Shape {
                rows,
                cols,
                net_rows,
                net_cols,
            } => write!(
                f,
                "{rows} × {cols} weights for a net of {net_rows} × {net_cols}"
            ),
            Self::NotPositive { row, col, weight } => {
                write!(
                    f,
                    "weight [{row}][{col}] = {weight} is not positive and finite"
                )
            }
        }
    }
}

impl std::error::Error for NurbsSurfaceError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::BadKnots { cause, .. }
            | Self::Basis { cause, .. }
            | Self::Edit { cause, .. }
            | Self::WeightZero { cause, .. } => Some(cause),
            Self::Deviation { cause, .. } => Some(cause),
            Self::BadNet(_)
            | Self::Tolerance { .. }
            | Self::LinesUnpaired { .. }
            | Self::Extension { .. }
            | Self::BadWeights(_)
            | Self::Degenerate { .. }
            | Self::AffineNotFinite
            | Self::Overflow(_)
            | Self::Enclosure(_)
            | Self::Restrict(_)
            | Self::Collapse(_)
            | Self::NoSurfaces
            | Self::Stopped(_)
            | Self::Exhausted(_)
            | Self::Defect { .. }
            | Self::NotClosed { .. }
            | Self::SeamCrease { .. } => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use std::error::Error as _;

    fn all() -> Vec<NurbsSurfaceError> {
        let at = (1, 2);
        vec![
            NurbsSurfaceError::BadNet(NetCause::Size {
                len: 5,
                rows: 2,
                cols: 3,
            }),
            NurbsSurfaceError::BadNet(NetCause::Count {
                axis: ParamAxis::V,
                count: 3,
                expected: 4,
            }),
            NurbsSurfaceError::BadNet(NetCause::NotFinite {
                row: at.0,
                col: at.1,
            }),
            NurbsSurfaceError::BadNet(NetCause::WeightedNotFinite {
                row: at.0,
                col: at.1,
            }),
            NurbsSurfaceError::BadKnots {
                axis: ParamAxis::U,
                cause: NurbsError::Multiplicity {
                    knot: 0.5,
                    multiplicity: 3,
                    max: 2,
                },
            },
            NurbsSurfaceError::BadWeights(WeightCause::Shape {
                rows: 2,
                cols: 2,
                net_rows: 2,
                net_cols: 3,
            }),
            NurbsSurfaceError::BadWeights(WeightCause::NotPositive {
                row: at.0,
                col: at.1,
                weight: -1.0,
            }),
            NurbsSurfaceError::Basis {
                axis: ParamAxis::V,
                cause: NurbsError::ParameterNotFinite {
                    parameter: f64::NAN,
                },
            },
            NurbsSurfaceError::WeightZero {
                axis: ParamAxis::U,
                cause: NurbsError::WeightZeroNearDomain {
                    at: 20.0,
                    distance: 1e-15,
                    step: 3.6e-15,
                },
            },
            NurbsSurfaceError::Degenerate { uv: [0.5, 1e300] },
            NurbsSurfaceError::Edit {
                axis: ParamAxis::U,
                cause: NurbsError::ParameterOutside {
                    parameter: 2.0,
                    domain: [0.0, 1.0],
                },
            },
            NurbsSurfaceError::AffineNotFinite,
            NurbsSurfaceError::Overflow(NetCause::NotFinite {
                row: at.0,
                col: at.1,
            }),
            NurbsSurfaceError::Enclosure(EnclosureCause::NotAPiece {
                axis: ParamAxis::U,
                span: 1,
            }),
            NurbsSurfaceError::Enclosure(EnclosureCause::BoxNotFinite {
                axis: ParamAxis::V,
                range: [0.5, f64::NAN],
            }),
            NurbsSurfaceError::Enclosure(EnclosureCause::BoxOutside {
                axis: ParamAxis::U,
                range: [-1.0, 0.5],
                domain: [0.0, 1.0],
            }),
            NurbsSurfaceError::Enclosure(EnclosureCause::BelowContinuity {
                axis: ParamAxis::V,
                knot: 0.5,
                continuity: 0,
                needed: 1,
            }),
            NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive {
                weight: Ivl::new(-1.0, 2.0),
            }),
            NurbsSurfaceError::Restrict(RestrictCause::Outside {
                axis: ParamAxis::U,
                range: [-1.0, 0.5],
                domain: [0.0, 1.0],
            }),
            NurbsSurfaceError::Restrict(RestrictCause::Empty {
                axis: ParamAxis::V,
                at: 0.5,
            }),
            NurbsSurfaceError::Restrict(RestrictCause::Interior {
                axis: ParamAxis::U,
                knot: 0.5,
            }),
            NurbsSurfaceError::Collapse(CollapseCause::Reach { reach: -1.0 }),
            NurbsSurfaceError::Collapse(CollapseCause::ParameterNotFinite { axis: ParamAxis::U }),
            NurbsSurfaceError::Collapse(CollapseCause::ParameterOutside {
                axis: ParamAxis::V,
                at: 2.0,
                domain: [0.0, 1.0],
            }),
            NurbsSurfaceError::Collapse(CollapseCause::Range {
                axis: ParamAxis::U,
                range: [2.0, 3.0],
            }),
            NurbsSurfaceError::Collapse(CollapseCause::NotCertified {
                axis: ParamAxis::V,
                uv: [0.5, 0.5],
            }),
            NurbsSurfaceError::Collapse(CollapseCause::Direction { dir: [0.0, 0.0] }),
            NurbsSurfaceError::Collapse(CollapseCause::HighOrderPole {
                uv: [0.0, 0.5],
                dir: [1.0, 0.0],
            }),
            NurbsSurfaceError::Collapse(CollapseCause::Toward {
                dir: [0.0, 0.0, 0.0],
            }),
            NurbsSurfaceError::Collapse(CollapseCause::NotAPole {
                side: Boundary::UMin,
            }),
            NurbsSurfaceError::Collapse(CollapseCause::NoTangentToward {
                side: Boundary::VMax,
            }),
            NurbsSurfaceError::Collapse(CollapseCause::PoleSearch {
                side: Boundary::VMin,
            }),
            NurbsSurfaceError::Collapse(CollapseCause::OffRange {
                uv: [1.1, 0.5],
                shift: 0.2,
                reach: 0.1,
            }),
            NurbsSurfaceError::Collapse(CollapseCause::RationalPastBoth),
            NurbsSurfaceError::Collapse(CollapseCause::Strip),
            NurbsSurfaceError::Collapse(CollapseCause::RationalNet),
            NurbsSurfaceError::Collapse(CollapseCause::ContinuedWeight {
                axis: ParamAxis::V,
                piece: [-0.1, 0.0],
            }),
            NurbsSurfaceError::Collapse(CollapseCause::WeightProducts),
            NurbsSurfaceError::Collapse(CollapseCause::BoundNotFinite),
            NurbsSurfaceError::Collapse(CollapseCause::Tolerance { tolerance: -1.0 }),
            NurbsSurfaceError::Collapse(CollapseCause::Displacement {
                displacement: 0.1,
                tolerance: 0.01,
            }),
            NurbsSurfaceError::Collapse(CollapseCause::Periodic { axis: ParamAxis::U }),
            NurbsSurfaceError::NoSurfaces,
            NurbsSurfaceError::Stopped(Stopped),
            NurbsSurfaceError::Defect { why: "a test" },
            NurbsSurfaceError::NotClosed { axis: ParamAxis::U },
            NurbsSurfaceError::SeamCrease { axis: ParamAxis::V },
            NurbsSurfaceError::Tolerance { value: -1.0 },
            NurbsSurfaceError::LinesUnpaired { axis: ParamAxis::U },
            NurbsSurfaceError::Deviation {
                axis: ParamAxis::V,
                cause: DeviationError::BoundOverflows,
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::NotPast { to: 0.5 },
            },
            NurbsSurfaceError::Extension {
                side: Boundary::VMin,
                cause: ExtendCause::FlatLeg { line: 2 },
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMin,
                cause: ExtendCause::Correction,
            },
            NurbsSurfaceError::Extension {
                side: Boundary::VMax,
                cause: ExtendCause::TooDeep,
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::NetTooSmall,
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::NotClamped,
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::NotPositive { step: -1.0 },
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::BelowLeastStep {
                    step: 1e-12,
                    least: 1e-11,
                },
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::Sliver { reached: 0.5 },
            },
            NurbsSurfaceError::Extension {
                side: Boundary::UMax,
                cause: ExtendCause::AcrossNotClamped,
            },
        ]
    }

    #[test]
    fn names_are_unique_and_snake_case() {
        let names: Vec<&str> = all().iter().map(NurbsSurfaceError::name).collect();
        assert_eq!(names.iter().collect::<HashSet<_>>().len(), names.len());
        for n in names {
            assert!(
                n.bytes().all(|b| b.is_ascii_lowercase() || b == b'_'),
                "{n}"
            );
        }
    }

    /// One frame per Display: the context frames print only their own text and hand the
    /// `scx-nurbs` error on as the source; the others have none.
    #[test]
    fn display_is_one_frame() {
        for e in all() {
            let text = e.to_string();
            assert!(!text.is_empty() && !text.contains('\n'), "{text}");
            let expected = match e {
                NurbsSurfaceError::BadKnots { .. } | NurbsSurfaceError::Edit { .. } => {
                    ErrorKind::Refused
                }
                NurbsSurfaceError::Overflow(_)
                | NurbsSurfaceError::Deviation { .. }
                | NurbsSurfaceError::WeightZero { .. }
                | NurbsSurfaceError::Extension {
                    cause: ExtendCause::Correction | ExtendCause::TooDeep,
                    ..
                }
                | NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. })
                | NurbsSurfaceError::Collapse(
                    CollapseCause::NotCertified { .. }
                    | CollapseCause::HighOrderPole { .. }
                    | CollapseCause::PoleSearch { .. }
                    | CollapseCause::RationalPastBoth
                    | CollapseCause::ContinuedWeight { .. }
                    | CollapseCause::WeightProducts
                    | CollapseCause::BoundNotFinite,
                ) => ErrorKind::Unsupported,
                NurbsSurfaceError::Defect { .. } => ErrorKind::Defect,
                NurbsSurfaceError::Stopped(_) => ErrorKind::Cancelled,
                _ => ErrorKind::Refused,
            };
            assert_eq!(e.kind(), expected, "{e:?}");
            match e {
                NurbsSurfaceError::BadKnots { cause, .. }
                | NurbsSurfaceError::Edit { cause, .. }
                | NurbsSurfaceError::WeightZero { cause, .. } => {
                    assert!(!text.contains(&cause.to_string()));
                    assert_eq!(e.source().map(ToString::to_string), Some(cause.to_string()));
                }
                NurbsSurfaceError::Basis { cause, .. } => {
                    assert_eq!(text, "the v basis cannot be evaluated");
                    assert_eq!(e.source().map(ToString::to_string), Some(cause.to_string()));
                }
                NurbsSurfaceError::Deviation { cause, .. } => {
                    assert!(!text.contains(&cause.to_string()));
                    assert_eq!(e.source().map(ToString::to_string), Some(cause.to_string()));
                }
                _ => assert!(e.source().is_none()),
            }
        }
        assert_eq!(all()[4].to_string(), "the u knots cannot carry a surface");
    }
}
