// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod bodies;
mod brep_pin;
mod content;
mod finish;
mod finish_side;
mod finish_within;
mod heal;
mod loop_area_crescent;
mod loop_area_sign;
mod loops_tp;
mod meeting;
mod need;
mod nested_notes;
mod pcurve;
mod radial;
mod sample_sites;
mod sampled;
mod seam;
mod thin;
mod touched;
mod transform;
mod transform_pin;
mod wraps;
