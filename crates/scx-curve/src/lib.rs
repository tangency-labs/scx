// Written for solidcorex. Apache-2.0.
//! solidcorex layer 2: the analytic curves as plain data (research 63 §3).
//!
//! - [`Line`] and [`Line2`]: `origin + t direction`, over every `t`;
//! - [`Circle`] and [`Circle2`]: `centre + r (cos t x + sin t y)`, `t` in radians from the
//!   frame's x axis, period `2 pi`;
//! - [`Ellipse`] and [`Ellipse2`]: `centre + a cos t x + b sin t y`, likewise;
//! - [`Parabola`] and [`Parabola2`]: `vertex + F t^2 x + 2 F t y`, over every `t`;
//! - [`Hyperbola`] and [`Hyperbola2`]: the branch `centre + a cosh t x + b sinh t y`, over
//!   every `t`;
//! - [`AngleLine2`]: a line in angle and height in the NURBS-compatible uv, one coordinate
//!   the [`arcs::Arcs`] parameter of the angle (a circle's pcurve on a surface of revolution,
//!   63 §4.11);
//! - [`AngleWave2`]: the same angle coordinate with a sinusoid in the other, a plane's
//!   oblique section of a cylinder in that uv (63 §4.14);
//! - [`BoostLine2`]: the same with a hyperbola spline's parameter map ([`Boosts`]) in place of
//!   the arcs', a hyperbola's seam on its revolved spline;
//! - [`OnChart`]: an exact 3-D curve through an analytic surface's closed-form [`Chart`]
//!   inverse at its own parameter, the exact pcurve of any exact curve on that surface
//!   (research 73 SM1);
//! - [`AxialRange`]: how far curves reach along an axis (a cylinder face's boundary,
//!   PF4754);
//! - [`arcs`]: that uv's angle directions, shared with the surfaces (63 D13);
//! - [`Curve`] and [`Curve2`]: any of these or a NURBS curve, dispatched by `match`, with the batched
//!   [`Curve::eval_many`];
//! - [`Line::closest`], [`Circle::closest`], [`Ellipse::closest`], [`Parabola::closest`],
//!   [`Hyperbola::closest`] and their `invert` against a domain: the nearest points as values ([`Foot`], [`Closest`], [`Inversion`]);
//! - [`Curve::tangent_dir`] and [`Curve2::tangent_dir`]: the direction of travel, defined
//!   where the first derivative vanishes;
//! - edits by value: [`Curve::restrict`], [`Curve::reversed`] and [`Curve::transformed`]
//!   (with the parameter's [`ParamShift`]), and `restrict` and `reversed` on [`Curve2`];
//! - [`certificate`]: proofs that a NURBS curve lies on a circle, turns one way about an axis
//!   and sweeps an angle there;
//! - [`CurveError`]: why one cannot be built, restricted or transformed, or a query not
//!   answered.
//!
//! Every kind is validated once, when built, and is then plain data (`Clone`, `Send`,
//! `Sync`, `PartialEq`; 63 X3) with no cache (X4). Each has one evaluator (X12), generic
//! over the scalar ([`scx_num::ring::Ring`] for lines, [`scx_num::trig::Trig`] for conics):
//! `point_over` and `jet_over` in `f64` give values and in [`scx_num::interval::Ivl`]
//! enclosures; `point` and `jet` are their `f64` forms. A jet is fixed-order
//! ([`scx_num::jet::CurveJet`], X10) and takes the [`Approach`](scx_nurbs::Approach) side every
//! curve kind shares; an analytic kind is smooth, so the side changes nothing. Parameters
//! are the pin's (63 D13), angles in radians (X11). A conic's orientation is a
//! [`Sense`](scx_num::frame::Sense): reversed runs it clockwise about its frame's z (D14).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod angle_line;
pub mod arc_def;
pub mod arcs;
mod area;
mod as_arc;
mod axial;
mod blend;
pub mod boost_line;
pub mod certificate;
mod chart;
pub mod chart_invert;
pub mod circle_gap;
mod close_gap;
pub mod coincide;
mod conic;
mod conic_length;
pub mod cubic;
mod curve;
pub mod datum;
mod deform;
mod edit;
mod ellipse_length;
mod error;
mod extent;
mod heights;
pub mod helix;
mod hull;
mod invert;
mod line;
mod meetings;
pub mod nurbs_form;
mod nurbs_invert;
mod offset;
mod open_conic;
mod pair;
mod places;
pub mod planar_closest;
pub mod plane_of;
mod point_solve;
mod pole_spans;
mod projected;
mod property;
pub mod proximity;
mod runs;
mod sampled_gap;
mod shape_check;
mod sharp_ends;
mod span;
mod straight_stop;
mod tangent;
pub mod touch;
mod turns;

pub use angle_line::{AngleAxis, AngleLine2, AngleWave2, RationalSpan};
pub use area::AreaPart;
pub use axial::{AxialExtent, AxialRange};
pub use blend::{BlendEnd, BlendError, Contact, End, HermiteScales, Side, fair_hermite};
pub use boost_line::{BoostLine2, Boosts};
pub use chart::{Chart, ChartKind, OnChart};
pub use close_gap::{GapClosed, GapFix, close_gap};
pub use conic::{Circle, Circle2, Ellipse, Ellipse2};
pub use cubic::{
    CubicCheck, CubicError, CubicPiece, CubicStanding, CubicTest, Undecided, check_cubic,
    cubic_chord_bound, cubic_pieces, cubic_standing,
};
pub use curve::{Curve, Curve2, exact_zero_leg};
pub use deform::{DeformError, Deformed, EndTangent, EndTarget};
pub use edit::{ParamShift, length_shift, shifted_nurbs};
pub use error::{CurveError, Degenerate, Part, SemiAxis, Unsupported};
pub use heights::HeightReach;
pub use hull::{apart_at_most, bezier_controls};
pub use invert::{Closest, Foot, Inversion, POLISH_STEPS};
pub use line::{Line, Line2};
pub use meetings::{Meeting, Meetings};
pub use offset::{
    OffsetError, OffsetMethod, PlanarOffset, hermite as offset_hermite,
    moved_end as offset_moved_end, plane_axes,
};
pub use open_conic::{Hyperbola, Hyperbola2, Parabola, Parabola2};
pub use pair::{
    PairAnswer, PairEquations, PairExtreme, PairGoal, PairLeast, PairValue, PairZero, RayNearest,
    Seen,
};
pub use places::Place;
pub use point_solve::{DropTo, Dropped, Pick, PointAnswer, PointQuery};
pub use pole_spans::collapse_pole_spans;
pub use projected::{ProjectedCurve, Projection, ProjectionError};
pub use property::{Extreme, Measure, Property, PropertyError, Zero, enclosure_units};
pub use sampled_gap::{CurveGapSamples, sampled_curve_curve_gap};
pub use shape_check::{
    AskPass, BOUNDED_SCALE_PARTS, COSINE_TOL, EndSupport, INNER_POLE_ZONE, Pass, ShapeCheck,
    ShapeTest, ShapeVerdict, bounded_radius_tol, curve_radius_tol, unsmooth_corners,
    zero_speed_stretch,
};
pub use sharp_ends::{
    BendPiece, SHARP_END_CUTS, bend_pieces, sharp_end_cut, split_sharp_ends, turn_near_end_cut,
    turns_sharp,
};
pub use span::ExactSpan;
pub use turns::turns_round;

/// `Result` with [`CurveError`].
pub type Result<T> = core::result::Result<T, CurveError>;

// Every public type is shareable across threads (57 §5.2).
const _: () = {
    const fn ok<T: Send + Sync>() {}
    ok::<Line>();
    ok::<Line2>();
    ok::<Circle>();
    ok::<Circle2>();
    ok::<Ellipse>();
    ok::<Ellipse2>();
    ok::<Parabola>();
    ok::<Parabola2>();
    ok::<Hyperbola>();
    ok::<Hyperbola2>();
    ok::<Curve>();
    ok::<Curve2>();
    ok::<AngleLine2>();
    ok::<AngleWave2>();
    ok::<BoostLine2>();
    ok::<Chart>();
    ok::<OnChart>();
    ok::<arcs::Arcs>();
    ok::<CurveError>();
    ok::<Foot>();
    ok::<Inversion>();
    ok::<Closest>();
    ok::<ParamShift>();
};

#[cfg(test)]
mod truth;
