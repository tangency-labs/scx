// Written for solidcorex (docs/research/58-p21.md).
//! solidcorex layer 1: STEP's exchange structure (ISO 10303-21, "Part 21") read and
//! written, the geometry entities of ISO 10303-42 as plain data, units (ISO 10303-41) and
//! product structure.
//!
//! Nothing here builds a body: mapping STEP to solids and sheets is `scx-step`'s. This crate
//! holds no state between calls; every read takes its [`Limits`] and [`Progress`] as
//! arguments.
//!
//! - [`parse`] reads text into an [`Exchange`]; [`write`] writes one back, so that
//!   `parse(write(x)) == x` for every exchange `write` accepts (but for
//!   [`Exchange::ends_early`], which is no part of a file).
//! - [`parse_as`] with [`ParseOptions::taking_cut_off`] reads the whole records of a text that
//!   ends early, and says so ([`Exchange::ends_early`]).
//! - [`Writer`] builds a DATA section instance by instance, sharing identical ones.
//! - [`units::context`] reads a representation context's units.
//!
//! Clause numbers (§) are those of ISO 10303-21:2016 (edition 3) unless another part is named.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod error;
pub mod exchange;
pub mod parse;
pub mod part42;
pub mod product;
pub mod protocol;
pub mod sections;
mod short_names;
mod text;
pub mod units;
pub mod write;

pub use error::{Limit, P21Error, Refusal, Syntax, Warning};
pub use exchange::{
    DataSection, EndsEarly, Exchange, FileDescription, FileName, Header, InIdOrder, Instance,
    Lookup, Param, Record,
};
pub use parse::{
    Limits, ParseOptions, Parsed, Progress, Unwatched, check_memory, parse, parse_as, parse_with,
};
pub use sections::Sections;
pub use write::{Writer, write, write_into};
