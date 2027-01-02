// Written for solidcorex. Apache-2.0.
//! solidcorex layer 1: NURBS as plain data over `scx-num`.
//!
//! - [`KnotVector`]: a validated, non-decreasing knot vector of a degree, with multiplicity,
//!   span finding ([`Approach`]), knot insertion and removal at the knot level;
//! - [`Basis`], [`BasisDerivs`], [`BasisJet`]: the non-vanishing B-spline basis functions at a parameter and
//!   their derivatives;
//! - [`bezier_chain`]: loose Bézier pieces sorted into the chains that run on smoothly;
//! - [`bezier`]: binomials, Bernstein polynomials, Bezier degree elevation, reduction and
//!   subdivision;
//! - [`NurbsCurve`]: a validated curve in `D` dimensions, polynomial or rational, with
//!   evaluation, derivatives, knot insertion, splitting, reversal, degree elevation and
//!   continuation past its domain by its end pieces ([`NurbsCurve::extended`]);
//! - curve edits that return new curves: a trim to a range ([`NurbsCurve::trimmed`]),
//!   clamping, splits at C0 knots and corners, a join of two curves end to end within a
//!   gap ([`NurbsCurve::joined`]), knot removal within a certified bound
//!   ([`NurbsCurve::remove_knot`], [`NurbsCurve::remove_knots`], [`KnotRemoval`]), degree
//!   reduction within a certified bound ([`NurbsCurve::reduce_degree`], [`DegreeReduction`]),
//!   degenerate runs found and removed ([`NurbsCurve::degenerate_runs`], [`NurbsCurve::without_runs`]), shape tests
//!   ([`NurbsCurve::is_line`], [`NurbsCurve::planarity`], [`NurbsCurve::shape`],
//!   [`NurbsCurve::linear_runs`]), a linear extension past an end
//!   ([`NurbsCurve::extended_linearly`]) and extensions to a parameter or by a length,
//!   tangent, mirrored or polynomial ([`extend_by`]);
//! - lines and segments in space: where two lines meet, a point's distance from a segment and
//!   the pin's collinearity tests ([`lines`]);
//! - products of a scalar function ([`NurbsCurve<1>`]) and a curve, and derivative curves
//!   ([`NurbsCurve::times`], [`NurbsCurve::reweighted`], [`NurbsCurve::derivative_curve`]);
//! - a curve's direction where it has no speed at an end, `D = C' / |t - t0|`, read from the
//!   end span's control points with no cancellation ([`NurbsCurve::lead`]), and whether its
//!   curvature there is finite ([`NurbsCurve::end_turn`]);
//! - a curve run by the square of its parameter from an end, as the curve of half the degree it
//!   runs along ([`NurbsCurve::run_by_square`]);
//! - [`CompatibleCurves`]: curves of one knot vector (a surface's net lines, skinning
//!   sections), with the curve edits applied to all of them at once, bit for bit.
//!
//! - [`span_tree`]: a curve's knot spans in a hierarchy of control-point boxes, built once
//!   per curve ([`NurbsCurve::span_tree`]), for searches that reach only the spans they need;
//! - [`step`]: whether a derivative steps at a knot, or only the representation has one there
//!   ([`NurbsCurve::steps`]);
//! - [`zone_trim`]: the pin's edge trim, ends snapped to the domain and to knots and short
//!   end spans cleaned with the zone tolerance ([`NurbsCurve::<3>::zone_trimmed`]);
//! - [`fit`]: parameterisations, knot vectors, interpolation with end conditions and
//!   least squares, on banded solves (FT2).
//!
//! A value that exists is valid: every check runs once, where it is built, so evaluation
//! fails only for a parameter or arithmetic that cannot go on ([`NurbsError`]).
//!
//! The algorithms are those of solidcore at the pin (Piegl and Tiller's A2.1-A2.3, A3.2,
//! A5.1, A5.9, de Casteljau's, and the pin's rational basis derivatives), with the pin's
//! arithmetic order, so results agree bit for bit where the inputs are the same. What differs is exactness at the edges: spans are found
//! without the pin's absolute `1e-12` knot tolerance, a knot difference fails only when it is
//! exactly zero (not below `1e-24`), and the ends of the domain evaluate.
//!
//! Fit certificates, deviation, enclosures and IGES 126 build on these types later (01
//! §10.2 step 5); nothing here is a long-lived object with setters.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod arc_length;
mod basis;
pub mod bezier;
pub mod bezier_chain;
pub mod bezier_net;
pub mod circle_deviation;
mod coarse;
mod compatible;
pub mod conic;
mod curve;
mod curves;
pub mod deviation;
mod embed;
mod error;
mod eval_over;
mod extend;
pub mod extend_by;
pub mod fit;
mod homogeneous;
mod knots;
mod lead;
pub mod length;
pub mod lines;
pub mod piece_bounds;
mod point;
mod product;
pub mod proportion;
pub mod radial;
mod reduce;
mod reduce_points;
mod removal;
mod reverse;
mod run_tree;
mod runs;
mod shape;
pub mod short_runs;
pub mod span_tree;
mod squared;
pub mod step;
mod trim;
pub mod weight_zeros;
pub mod whole_pieces;
pub mod zone_trim;

pub use basis::{Basis, BasisDerivs, BasisJet};
pub use coarse::{Coarse, Moved};
pub use compatible::{mapped_parameter, one_knot_for_one_place};
pub use conic::{CircularArc, ConicDegree, ConicError, EllipseAngle, EllipticalArc};
pub use curve::{NurbsCurve, less_point, weights_near_one};
pub use curves::{CompatibleCurves, Homogeneous};
pub use error::NurbsError;
pub use eval_over::numerator_off;
pub use homogeneous::{homogeneous_near_one, one_weight_gap};
pub use knots::{Approach, KnotVector};
pub use reduce::DegreeReduction;
pub use reduce_points::PointReduction;
pub use removal::KnotRemoval;
pub use shape::{CurveShape, LinearRun, Planarity};

/// The highest degree supported, of a basis, a curve or a Bezier piece.
///
/// It bounds the scratch arrays the evaluation keeps on the stack, and keeps every binomial
/// coefficient that degree elevation and rational derivatives use exact in `f64`.
pub const MAX_DEGREE: usize = 31;

/// The highest derivative order supported. Derivatives above the degree of a polynomial
/// curve vanish; the bound keeps the binomial coefficients of rational derivatives exact.
pub const MAX_ORDER: usize = MAX_DEGREE;

/// `Result` with [`NurbsError`].
pub type Result<T> = core::result::Result<T, NurbsError>;

// Every public type is shareable across threads (57 §5.2).
const _: () = {
    const fn ok<T: Send + Sync>() {}
    ok::<KnotVector>();
    ok::<Approach>();
    ok::<Basis>();
    ok::<BasisDerivs<3>>();
    ok::<BasisJet<2>>();
    ok::<NurbsCurve<3>>();
    ok::<CompatibleCurves<3>>();
    ok::<Coarse<NurbsCurve<3>>>();
    ok::<Homogeneous<3>>();
    ok::<NurbsError>();
    ok::<zone_trim::ZoneTrimError>();
    ok::<zone_trim::ZoneTrimmed<3>>();
    ok::<KnotRemoval<3>>();
};
