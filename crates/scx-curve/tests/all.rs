// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod arcs_tp;
mod as_arc_truth;
mod blend_deform;
mod circle_band;
mod close_gap;
mod closest_tp;
mod conic_length;
mod cubic_standing;
mod datum_beside;
mod foot_tp;
mod interval_foot;
mod kinds_tp;
mod linear_foot;
mod meetings;
mod moved_end;
mod nurbs_form;
mod one_run_truth;
mod pair_extremes_truth;
mod pair_least_truth;
mod pair_truth;
mod pair_zeros_truth;
mod places;
mod planar_closest;
mod planar_offset;
mod point_solve_truth;
mod probe3_c_large_ellipse_stations;
mod projected;
mod property_truth;
mod pt43_truth;
mod ray_nearest;
mod repin_c39;
mod sc_d6b_meetings;
mod sc_d8_ellipse_closest;
mod sc_delta_line_within;
mod sc_repin_c10_arc_box;
mod sc_repin_c15_deform;
mod shape_check;
mod stays_within;
mod stored_boxes;
mod touch;
mod tp_src_d;
mod truth_ops_a;
mod truth_tv14;
