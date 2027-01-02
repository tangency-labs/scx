// Written for solidcorex. Apache-2.0.
//! Composite parts: the laminate tables, plies, cores and fibre directions of files written here
//! from the figures of the CAx-IF recommended practice "Composite Materials" 4.4. No file of
//! another program was at hand: these show that the reader follows the practice's text and
//! figures, not that it reads what others write.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

#[path = "x/unit_lengths.rs"]
mod unit_lengths;

mod composite {
    mod file;
    mod findings;
    mod instructions;
    mod land;
    mod mesh;
    mod no_splice;
    mod numbers;
    mod read;
    mod review;
    mod touching;
    mod validation;
    mod write;
    mod write_instructions;
    mod write_land;
    mod write_no_splice;
    mod write_no_splice_again;
    mod write_units;
}
