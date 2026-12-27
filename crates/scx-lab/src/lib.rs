// Written for solidcorex. Apache-2.0.
//! The case lab (PF5698): parametric test cases written as Rhai scripts, built at given
//! parameter values under Prove and Sample, swept over grids and reported as stable JSON;
//! points a person approved in the viewer pinned, and rebuilds compared with the pinned body.
//!
//! - [`script`] runs a case script at a point and returns the [`Case`] it declares: its
//!   parameters, a recipe of shapes, expectations, sweeps and gate points. No kernel work.
//! - [`run`] builds a case's recipe under a proof mode, checks, measures and counts the
//!   shown shape, judges the expectations and ranks the outcome.
//! - [`pin`] records an approved body (scx-record's text record) and compares a rebuild
//!   with it, edge by edge, within the two bodies' resolutions.
//! - [`points`] reads a case's committed test points (`cases/NAME.points`: whole points of its
//!   parameter space, each with the pin's recorded answer and what scx is expected to do:
//!   match the pin, be ahead of it, build a derived truth the pin misses, or a known failure)
//!   and judges scx at each (PF5896, truths PF6093).
//! - [`sweep`] runs a declared grid, records pins and rebuilds them.
//! - [`nurbs`] reports the NURBS switch's conversions (PF5895).
//! - [`law`] holds a variable round's radius law and the closed-form gate on its rails
//!   (PF6354).
//! - [`push`] moves faces along their normals (PF7643).
//! - [`sheet`] makes open sheets and trims and splits by them (PF6665).
//! - [`hollow`] shells and drafts bodies, their faces and a blend's edges picked by points
//!   (PF7686).
//! - [`moved`] mirrors, moves and scales copies, sweeps a thread and shows several bodies as
//!   one result (PF9590).
//! - [`apart`] says how two shapes stand: clear by a distance, or overlapping (PF9590).
//! - [`json`] writes the results: keys sorted, floats shortest, no clock.
//!
//! Nothing in the kernel depends on this crate (layers.txt `[lab]`); it is its own workspace.
//! It has no clock or threads of its own, so the library also builds for the browser (where
//! the pin files are read by the page, not the library).

pub mod apart;
pub mod case;
pub mod deviation;
pub mod edges;
pub mod extruded;
pub mod gap;
pub mod hollow;
pub mod json;
pub mod law;
pub mod loft;
pub mod moved;
pub mod notes;
pub mod nurbs;
pub mod own;
pub mod pin;
pub mod points;
pub mod push;
pub mod railed;
pub mod revolved;
pub mod run;
pub mod script;
pub mod sheet;
pub mod split;
pub mod sweep;
pub mod swept;
pub mod taper;

pub use case::{Case, Point, Value};
pub use run::{Mode, PointReport};
pub use script::{ScriptError, load};
