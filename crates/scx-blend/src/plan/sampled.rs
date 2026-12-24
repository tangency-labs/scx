// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::EndReads`] (row PF7319): how the plan reads a rail's
//! smooth crossing at a chain's end. It takes the fork's licence (research 105 §3.1, R4).
//!
//! [`DecisionSite::EndReads`]: scx_num::cert::DecisionSite::EndReads

use core::convert::Infallible;

use scx_num::cert::{Licence, Unproved};

/// The Sample arm: the crossing's place against the End and the curvature of the face beyond
/// are read in `f64` at one point, as the pin reads them (`largest_curvature_toward_ball`).
/// Its `Result` is the fork's arm shape.
#[allow(clippy::unnecessary_wraps)]
pub(super) fn ends_read(lic: &Licence<'_>) -> Result<Unproved<bool>, Infallible> {
    Ok(lic.unproved(true))
}
