// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod blend;
mod common;
mod defeature;
mod delete;
mod delete_gaps;
mod delete_hole_by_rim;
mod delete_reach;
mod dome;
mod draft;
mod draft_roof;
mod edge_edit;
mod extend;
mod fans;
mod junction;
mod mate;
mod move_faces;
mod net_edit;
mod net_edit_plane;
mod outcome;
mod project_trim;
mod remove;
mod removed_carried;
mod replace;
mod round_on_curved;
mod round_walls;
mod sc_b11_matched_face;
mod sc_b21_delete;
mod sc_b22_delete;
mod sc_b23_extend;
mod sc_b23_trim;
mod sc_b23_untrim;
mod sc_b28_trim;
mod seam_step;
mod src_c_local;
mod subdivide;
mod tp_kernel_untrim;
mod untrim;
