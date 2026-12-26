// Written for solidcorex. Apache-2.0.
//! IGES 5.3 import and export of solids and sheets (research 88 PT20 and PT24, ported from the
//! pin's `iges_out.rs` and `iges_in.rs`).
//!
//! - **Export** ([`write_bodies`]): each body's solids as manifold solid B-reps (186, with their
//!   voids), its sheets as open shells (514 form 2) and its closed surfaces as closed shells
//!   (514 form 1), with face (510), loop (508), edge list
//!   (504) and vertex list (502) entities, on analytic surfaces (190 to 198) and rational
//!   B-splines (126, 128). The geometry is the STEP writer's, exact
//!   ([`scx_step::write::geometry`]), so both formats share one mapping.
//! - **Import** ([`read`], [`to_step`], [`import`]): the file is parsed into its directory and
//!   parameter data ([`File`]), restated as an equivalent STEP exchange, and read by
//!   [`scx_step::import`], so both formats share one geometry and topology path. B-rep solids
//!   (186/514) and shells no solid holds (514: a sheet, or where it closes what
//!   [`scx_step::ClosedModels`] says) keep their topology;
//!   trimmed surfaces (144, 143, bare 128) are sewn into shells.
//!
//! [`read`] keeps the units flag and name. If [`to_step`] cannot resolve them, retry with
//! [`to_step_with_scale`] and a known number of millimetres per unit.
//!
//! A malformed input gives a typed [`IgesError`] naming the fields, directory entry or line
//! at fault. Nothing panics on bad input, and the output depends on nothing but the input.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod error;
mod file;
mod text;
mod to_step;
mod write;

pub use error::{IgesError, Malformed};
pub use file::{Entity, File, Global, MAX_IGES_BYTES, UnitNote, read};
pub use to_step::{MAX_TRIM_GAP, Translated, import, to_step, to_step_with_scale};
pub use write::{Body, WriteOptions, Written, write_bodies};
