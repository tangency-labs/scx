// Written for solidcorex. Apache-2.0.
//! Gear features: toothed bodies and splines made from `scx-teeth` outlines (research 86 §3,
//! tasks `FE4` and `FE6c`; research 89).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18):
//! [`gear`] extrudes a wheel's outline; [`spline_body`] makes a splined shaft or hub from
//! nothing; [`shaft_spline`] cuts a spline into a part's round face in one subtraction.
//! [`pin_record`] reads a spline the pin wrote.
//!
//! - [`Featured`] is what a gear feature returns: the body as [`scx_check::Proved`], what
//!   changed, and the report. It is built only through [`exit`] or [`exit_since`], which run
//!   the contract, so a `Featured` is always a proved body.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//! - [`Params`] is a gear feature's parameters as a canonical record (R24): [`Canonical::of`]
//!   writes them behind this crate's own [`MAGIC`] (`SCXG`) and the [`Feature`] tag.
//!
//! The crate depends on core crates only, never on another feature crate (research 89).

mod error;
mod exit;
mod params;
mod round_end;
mod shaft_spline;
mod spline_record;
mod toothed;

pub use error::{Caused, FeatureError, Stage, StepName};
pub use exit::{Featured, exit, exit_since};
pub use params::{Canonical, Feature, MAGIC, ParamError, Params};
pub use shaft_spline::{
    Fit, Place, Seat, SplineBody, SplineCause, Unbuilt, shaft_spline, spline_body,
};
pub use spline_record::{PIN_DEDENDUM, Spline, pin_record};
pub use toothed::{Fill, Gear, Measure, Teeth, ToothedBody, ToothedCause, gear};
