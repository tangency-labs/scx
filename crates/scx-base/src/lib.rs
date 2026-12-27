// Written for solidcorex. Apache-2.0.
//! solidcorex base layer: shared non-numeric helpers used across the workspace: the one fixed
//! hash and seeded random generator ([`hash`]), and disjoint sets of indices ([`union_find`]).
//!
//! Depends on nothing in the workspace and nothing outside the standard library.
//!
//! # What goes in
//!
//! - No geometry, tolerances or numerics.
//! - Depends on nothing else in the workspace.
//! - Needed by several unrelated crates.
//! - Settled behaviour, documented, with its own thorough tests.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod hash;
pub mod union_find;

pub use hash::{Rng, mix};
