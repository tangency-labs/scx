// Written for solidcorex. Apache-2.0.
//! Certificates of a NURBS curve: proofs that it is within a bound of an exact form (research
//! 75 §4, MK10's certificate module, ported from solidcore's `nurbs/certificate.rs`). Every
//! bound is a Bernstein convex-hull bound on homogeneous forms with a running error bound
//! ([`scx_algo::bernstein::Bounded`]); samples only refute.
//!
//! - [`on_circle`]: a NURBS curve and a [`Circle`](crate::Circle).
//! - [`turn_about_axis`]: whether a NURBS curve turns one way about an axis throughout.
//! - [`arc_sweep`]: the angle a NURBS curve that turns one way sweeps about an axis.
//! - [`forms`]: the homogeneous forms they bound, shared with the surface certificates
//!   (`scx_surface::certificate`, which gives these under its own path too).
//!
//! The verdicts are typed ([`Proof`]): proved with its bound, refuted with a witness and a
//! proved lower bound of its distance, or undecided with the bound reached. Each piece a
//! certificate bounds is one unit of the budget and polls the stop; each has a fixed limit of
//! pieces and halvings (research 75 R6), past which it is undecided, never a refusal. Reading
//! the curve's spans off, and [`turn_about_axis`]'s one pass over them, come before the pieces
//! and are not charged: their work grows with the curve.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod circle;
pub mod forms;
#[cfg(test)]
mod tests;

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::units::Length;

pub use circle::{Turn, arc_sweep, on_circle, turn_about_axis};

/// What a certificate proves of a form and its exact counterpart, with `P` the parameter of
/// a witness (`f64` on a curve, `Point2` on a surface).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Proof<P> {
    /// Every point of the form is within `bound` of the exact one, and `bound` is within the
    /// tolerance.
    Proved {
        /// The proved bound of the distance.
        bound: Length,
    },
    /// The form's point at `at` is farther than the tolerance from the exact one: `by` is a
    /// proved lower bound of its distance, above the tolerance.
    Refuted {
        /// The witness's parameter.
        at: P,
        /// A proved lower bound of the witness's distance.
        by: Length,
    },
    /// Neither, within the certificate's fixed limits: the form comes to the tolerance's
    /// edge, or its bound does not tighten. `bound` is the bound reached where every piece
    /// has one (above the tolerance), `None` where a piece has none.
    Undecided {
        /// The bound reached, if one holds over the whole form.
        bound: Option<Length>,
    },
}

/// Why a certificate gives no verdict.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CertificateError {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
    /// The certificate went wrong inside.
    Defect {
        /// What went wrong.
        reason: &'static str,
    },
}

impl CertificateError {
    /// Its kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// Its stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Exhausted(e) => e.name(),
            Self::Stopped => Stopped.name(),
            Self::Defect { .. } => "certificate_defect",
        }
    }
}

impl fmt::Display for CertificateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "{Stopped}"),
            Self::Defect { reason } => write!(f, "the certificate failed inside: {reason}"),
        }
    }
}

impl std::error::Error for CertificateError {}
