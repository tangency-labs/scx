// Written for solidcorex. Apache-2.0.
//! Fuzz targets for scx's file readers (issue #436, decision 7).
//!
//! A run changes copies of the repository's own test files ([`seeds`], [`mutate`]) and gives each
//! to one [`Target`](target::Target). The binary (`src/main.rs`) runs them in a process of its
//! own, under a limit on the size, the time and the memory of each input, and keeps every input
//! that panics, aborts, does not come back or breaks a rule the target checks. `README.md` says
//! how to start it and how to turn a finding into a test.
//!
//! The harness is written here, on the standard library, and takes no crate from outside. It
//! does not measure which code an input reaches: it keeps an input to change further when the
//! reader's answer (its errors, warnings, skips and notes) holds something no earlier answer held.

pub mod mutate;
pub mod seeds;
pub mod target;
