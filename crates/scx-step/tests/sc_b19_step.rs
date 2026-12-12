// Written for solidcorex. Apache-2.0.
//! SolidCraft's STEP-import tests (`crates/kernel-solidcore/src/step_in/tests.rs` at
//! 3ca17ff6e4, PF3018 batch B19), restated over scx's reader and builder: files written entity
//! by entity (spline-topped blocks, tubes and tori, sheets, tessellated parts) read to their
//! closed forms, with the full check clean. See the module docs of each file under `sc_b19/`.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::type_complexity
)]

mod sc_b19;
