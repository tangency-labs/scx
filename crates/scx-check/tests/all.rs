// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod boss_pin_tangent;
mod clearance;
mod contract;
mod curve_shape;
mod edge_twins;
mod faces_cross;
mod faces_cross_far_end;
mod faces_cross_folded_net;
mod faces_cross_nurbs;
mod faces_cross_shared;
mod faces_cross_stalled_knot;
mod faces_cross_turned_wall;
mod gaps;
mod gaps_deferred;
mod gaps_since;
mod horn;
mod largest_gap;
mod loft_tip;
mod loops_cross;
mod nest;
mod nest_loops;
mod never_writes;
mod pin_validation;
mod radial_order;
mod radial_order_kinked;
mod shells_touch;
mod since;
mod structure;
mod surface_health;
mod tp_kernel_placement;
mod trim_shape;
mod tube;
