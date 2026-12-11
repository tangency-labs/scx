// Written for solidcorex. Apache-2.0.
//! The tests of the screw threads: every family against the oracle data (the locked
//! database's csv files in `tests/data/threads`), properties over every thread and class, and
//! hostile numbers. In the crate, so the families' rule and table helpers stay crate-private.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

mod acme;
mod buttress;
mod camera_filter;
mod catalogue;
mod catalogue_groove;
mod catalogue_read;
mod catalogue_rows;
mod catalogue_rows2;
mod common;
mod custom;
mod harness;
mod hose;
mod knuckle;
mod metric;
mod pg;
mod pipe;
mod properties;
mod square;
mod sti;
mod tap_drills;
mod trapezoidal;
mod unified;
mod unj;
mod whitworth;
