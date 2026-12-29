// Written for solidcorex. Apache-2.0.
//! The work budget and the stop flag of an iterating routine, moved to [`scx_base::budget`]
//! (issue #874) and re-exported here while crates migrate off `scx_num::budget`. New code
//! should import from `scx_base::budget` directly.

pub use scx_base::budget::{Budget, Exhausted, Stop, Stopped};
