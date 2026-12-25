// Written for solidcorex. Apache-2.0.
//! Curve fitting at given parameters: parameterisations, knot vectors, interpolation with end
//! conditions, and least squares, on banded solves (FT2; 77 §2); and the certified refit of a
//! curve to a distance (FT3, [`fit_within`]).
//!
//! | solidcore at the pin (`nurbs::crv_fit`) | here |
//! |---|---|
//! | `ParamMethod`, `param_values` | [`Param`], [`parameters`] |
//! | `interp_knot_vector`, `knot_vector_end_derivs`, `knot_vector_deriv`, `knots_end_derivs`, `knots_derivs`, `knots_high_end_derivs` | [`averaging`] with the two ends' orders |
//! | `knot_vector_approx`, `approx_knots`' knots | [`approximation`] |
//! | `interp_given_params`, `interp`, `interp_knots_and_derivs`, `interp_knots_and_deriv`, `interp_end_derivs`, `interp_high_derivs`, `cubic_spline_interp` | [`interpolate`], [`interpolate_on`] |
//! | `interp_first_derivs_and_knots`, `interp_first_derivs`, `knots_derivs` (degree 2 and 3) | [`interpolate_tangents`], [`hermite_knots`] |
//! | `approx_knots`, `approx_lst_sq`, `approx_end_derivs`, `weighted_lst_sq_knots` | [`least_squares`], [`weighted_least_squares`] |
//! | `NL_START`/`NL_END`, `DerivEnd::flag`, the `i32` option flags | [`End`] (a variant per condition), no flags |
//! | `RealMatrix` LU (dense), normal equations | one banded rotation solver (`band`, private) |
//! | `FitPoint` over `Vec3` and `CPoint` | `[f64; N]` for any `N`, homogeneous points included |
//! | `approx_end_directions`, `EndDirectionFit` (`end_directions`) | [`least_squares_along`], [`Directed`] |
//! | `refit_within`, `WithinFit` (`within`) | [`fit_within`] on any [`CurveFn`], [`Fitted`] with a [`SpanBound`] per span |
//! | `interp_knots_and_tangents` with a knot vector, its parameters on the knots' domain | [`interpolate_near_knots`] ([`NearKnots`]), [`parameters_on`] |
//! | `approx_closed_conditions` | [`interpolate_closed`] |
//! | `cad_nurbs::spline_space::Interpolant` (`new`, `lowest`, `fit`), `Cond` | [`Confluent`], [`Cond`] |
//! | `cad_nurbs::interpolation::closed_curve` (#3184; the kernel's `geom::spline_interpolation::closed_curve`), its dense pivoted solve | [`interpolate_periodic`] (`periodic`, its own dense solve: the end rows couple both ends) |
//! | the tangent magnitudes of `interp_first_derivs` and `interp_knots_and_tangents` | [`polygon_length`], [`scaled_tangent`] |
//! | `calc_matrix`, `cpts_with_matrix`, `cpts_from_srf_data` (one LU kept for many solves) | [`interpolate_on`] per solve: a banded factor is not kept between solves, a surface fit pushes its rows again |
//!
//! Not ported here: `square_to_plane` (MK12's) and `interp_end_directions`. The fits at given
//! parameters do not certify; [`fit_within`] certifies every span of its fit (FT1's bound, or
//! SU6's branch and bound).

mod along;
mod band;
mod conditions;
mod confluent;
mod ends;
mod error;
mod interp;
mod knots;
mod lsq;
mod param;
mod periodic;
mod shared;
mod spline_bounds;
mod within;

pub use along::{Directed, least_squares_along};
pub use conditions::{
    NearKnots, interpolate_closed, interpolate_near_knots, parameters_on, polygon_length,
    scaled_tangent,
};
pub use confluent::{Cond, Confluent};
pub use ends::{End, MAX_END_ORDER, Spline};
pub use error::FitError;
pub use interp::{hermite_knots, interpolate, interpolate_on, interpolate_tangents};
pub use knots::{approximation, averaging, averaging_repeated};
pub use lsq::{least_squares, weighted_least_squares};
pub use param::{Param, parameters};
pub use periodic::{MAX_PERIODIC_POINTS, interpolate_periodic};
pub use shared::{HeldKnot, SharedFit, fit_shared_knots, fit_shared_knots_spaced};
pub use spline_bounds::{FitSplineBounds, FitSplineError, fit_spline_bounds};
pub use within::{
    CLOSE, Certified, CurveFn, Ended, FLOOR_UNITS, FitAim, Fitted, Held, Joined, Joint,
    MAX_CONTROL_POINTS, MAX_PIECES, SpanBound, SpanCertificate, WEIGHT_RATIO, fit_within,
    fit_within_by, fit_within_most, fit_within_most_by, fit_within_under,
};

#[cfg(test)]
mod tests;
#[cfg(test)]
mod within_tests;
