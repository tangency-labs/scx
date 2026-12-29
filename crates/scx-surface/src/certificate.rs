// Written for solidcorex. Apache-2.0.
//! Certificates: proofs that a NURBS curve or surface is within a bound of an exact form
//! (research 75 §4, MK10's certificate module, ported from solidcore's
//! `nurbs/certificate.rs`). Every bound is a Bernstein convex-hull bound on homogeneous
//! forms with a running error bound ([`scx_algo::bernstein::Bounded`]); samples only refute.
//!
//! - [`on_analytic`]: a NURBS surface and a plane, cylinder, cone, sphere or torus
//!   ([`Analytic`]). SU7's recognition certificate, shared: [`crate::recognize`] proves its
//!   candidates with it.
//! - [`offset_excess`]: how much farther the offset of a surface may lie from the offset of the
//!   analytic one than the surface does (row `PF6442`).
//! - [`on_circle`]: a NURBS curve and a [`Circle`](scx_curve::Circle).
//! - [`turn_about_axis`]: whether a NURBS curve turns one way about an axis throughout.
//! - [`arc_sweep`]: the angle a NURBS curve that turns one way sweeps about an axis.
//! - [`span_bound`]: the distance between a surface and a rail between two nodes, the loft's
//!   certificate (research 75 §4.3).
//!
//! The curve certificates (the circle, the turn and the sweep) are
//! [`scx_curve::certificate`]'s, given here with a [`SurfaceError`](crate::SurfaceError).
//!
//! The verdicts are typed ([`Proof`]): proved with its bound, refuted with a witness and a
//! proved lower bound of its distance, or undecided with the bound reached. Each piece a
//! certificate bounds is one unit of the budget and polls the stop; each has a fixed limit of
//! pieces and halvings (research 75 R6), past which it is undecided, never a refusal. Reading
//! the spans or patches off comes before the pieces and is not charged.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod circle;
mod kind;
mod span;
#[cfg(test)]
mod tests;
mod tilt;

pub use circle::{arc_sweep, on_circle, turn_about_axis};
pub use kind::{Analytic, on_analytic};
pub(crate) use kind::{Local, Placed, prove};
pub use scx_curve::certificate::{Proof, Turn};
pub use span::{Node, SpanBound, SpanCertificate, line_bound, span_bound};
pub(crate) use tilt::{most_tilt, offset_excess};

// The forms the curve certificates bound, the surface ones' too.
use scx_curve::certificate::forms::{defect, forms, local_net, restricted, sq, widen};

const EPS: f64 = f64::EPSILON;
pub(crate) use scx_curve::certificate::forms::{
    curve_spans, curve_spans_at, curve_spans_sharp, level, local_point, max_ratio, ordinary,
};
