// Written for solidcorex. Apache-2.0.
//! Surfacing features: fair, fill and bridge (research 88 PT31, PT32 and PT37; research 89).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18):
//! [`fair::fair_faces`] fairs NURBS faces under their edges; [`fill::patch_edges`] patches
//! the hole bounded by the edges picked; [`bridge`] joins boundary curves with a surface.
//!
//! - [`Finished`] is what a fair or fill returns: a solid as [`Featured`], or a sheet, which
//!   has no contract, as the edit's [`scx_brep::op::Done`].
//! - [`Featured`] is the body as [`scx_check::Proved`], what changed, and the report. It is built only through [`exit_since`], which runs the
//!   contract on what the edit touched, so a `Featured` is always a proved body.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//!
//! The crate depends on core crates only, never on another feature crate (research 89).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod bridge;
mod drawn_past;
mod error;
mod exit;
pub mod fair;
pub mod fill;
pub mod law;
pub mod patches;
pub mod ruled;

pub use error::{Caused, Feature, FeatureError, Stage, StepName};
pub use exit::{Featured, Finished, exit_since};
