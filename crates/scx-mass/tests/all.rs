// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod affine_tp;
mod bands;
mod base;
mod behaviour;
mod chart_trims;
mod closure;
mod coil_wire;
mod collapsed_ends;
mod enclosure;
mod faces;
mod faceted;
mod far;
mod hidden_lines;
mod knot_spans;
mod length_tp;
mod long_turns;
mod memo;
mod moved;
mod offset_slivers;
mod passed_lines;
mod pin_railed_shell;
mod placed;
mod rounding;
mod short_spans;
mod short_walls;
mod short_wires;
mod spans;
mod strip_lines;
mod thin;
mod tp_kernel_d;
mod truth;
mod truth_tv14;
mod turned;
mod turned_back;
