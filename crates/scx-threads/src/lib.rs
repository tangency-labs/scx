// Written for solidcorex. Apache-2.0.
//! Screw threads: the standards' numbers for a thread, as data (row `PF97`, research 88).
//!
//! A thread family turns a size into its basic dimensions and a size and class into its
//! limits of size, from the rule its standard states and the tables it prints:
//!
//! - [`metric`]: ISO metric (ISO 261, ISO 724, ISO 965-1/-2/-3) and MJ (ISO 5855,
//!   FED-STD-H28/21B), with the ISO 965-1 tolerance rule and tables in [`metric::iso965`].
//! - [`unified`], [`unj`], [`sti`]: the inch families: the unified threads UNC, UNF, UNEF, the
//!   constant-pitch series and the special threads (the federal handbook H28), the UNJ threads
//!   with a controlled root radius (MIL-S-8879C), and the tapped holes for helical coil inserts
//!   (MS33537E).
//! - [`whitworth`]: British Standard Whitworth (BSW), Fine (BSF) and British Association (BA).
//! - [`hose`]: the American National hose coupling threads NPSH and NH, nipple and coupling (handbook H28, section X).
//! - [`tap_drills`]: the tap drills of ISO 2306 for ISO metric, UNC, UNF, G and Rp threads, and the inch drills of
//!   the federal handbook H28 (1969) appendix A3 for the unified threads in classes 1B, 2B and 3B.
//! - [`pipe`]: the ISO pipe threads G, R, Rc and Rp and the American NPT, NPTF, NPSM, NPSL, NPSC, NPSF and NPSI.
//! - [`pg`], [`square`], [`knuckle`]: the Pg conduit thread (DIN 40430), the square thread and the knuckle thread
//!   (DIN 405), sizes and basic dimensions from publishers' tables, with no classes.
//! - [`camera_filter`]: the screw-in photographic filter threads of ISO 1948 and JIS B 7111 (28 sizes), on the ISO
//!   metric profile.
//! - [`custom`]: a thread no standard lists, a standard's profile at the diameter and pitch its designation gives.
//! - [`catalogue`]: one door to every family: the 2,176 threads of the database's catalogue in 29 items, and the
//!   camera filter's 28, found by designation or by numbers, each with the same view (dimensions, form, classes and limits, tap drills,
//!   basic grooves).
//! - [`types`]: what every family shares: [`Limits`], [`Side`], where a value comes from
//!   ([`Provenance`]), the typed units [`Inches`] and [`Microns`].
//! - [`ThreadError`]: every refusal as data, never text.
//!
//! The crate computes numbers only; it builds no geometry. It depends on core crates only,
//! never on another feature family (research 89), and on `scx-num` alone: a program that
//! wants a thread's numbers takes no geometry with them. A thread spec's record header `SCXT` is
//! reserved; its record is not declared here (open in research 88, LP2-A6).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod acme;
pub mod buttress;
pub mod camera_filter;
pub mod catalogue;
pub mod custom;
mod error;
pub mod hose;
pub mod knuckle;
pub mod metric;
pub(crate) mod num;
pub mod pg;
pub mod pipe;
pub(crate) mod ratio;
pub mod square;
pub mod sti;
pub mod tap_drills;
mod text;
pub mod trapezoidal;
pub mod types;
pub mod unified;
pub mod unj;
pub mod whitworth;

#[cfg(test)]
mod oracle;
#[cfg(test)]
mod tests;

pub use error::{Broken, Quantity, Result, Sought, ThreadError};
pub use types::{Diameter, Inches, Limits, Microns, Provenance, RestsOn, Side};
