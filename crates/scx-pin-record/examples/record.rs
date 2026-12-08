// Written for solidcorex. Apache-2.0.
//! Records the pin's answers for `scx-difftest` (80 QK10; see the crate docs):
//! `cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example record -- [--all] [name ...]`.

#![allow(
    dead_code,
    unused_imports,
    unused_macros,
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::unwrap_used
)]

/// The whole difftest, as its test binary builds it, with the pin side on
/// (`cfg(scx_pin_recorder)`): a recorded `diff!` module's recorder is its `record()`.
#[path = "../../scx-difftest/tests/diff/main.rs"]
mod diff;
pub use diff::*;

const RECORDERS: &[(&str, fn())] = &[
    ("bodies", t_bodies::record),
    ("line_family", t_line_family::record),
    ("booleans", t_booleans::record),
    // The pin's own Boolean tests' calls, captured (`scx-pin-record/capture`).
    ("booleans_pin_tests", t_booleans::record_pin_tests),
    ("fillets", t_fillets::record),
    // The pin's own blend tests' calls, captured (`scx-pin-record/capture`).
    ("fillets_pin_tests", t_fillets::record_pin_tests),
    // blend-track's issue stand-ins (`pin-cases/blend_track`).
    ("fillets_bt", t_fillets::record_bt),
    ("gsolve", t_gsolve::record),
    ("local", t_local::record),
    ("mass", t_mass::record),
    ("offset", t_offset_replay::record),
    ("p21", t_p21::record),
    ("seam", t_seam::record),
    ("slice", t_slice::record),
    ("spline_fit", t_spline_fit::record),
    ("slice7", t_slice7::record),
    ("ssi", t_ssi::record),
    ("taper", t_taper::record),
    // Recorded `diff!` tests (80 QK11), one record per module (`<module>_pin.txt`).
    ("controls", controls::record),
    ("t_extent", t_extent::record),
    ("t_vector", t_vector::record),
    ("t_interval", t_interval::record),
    ("t_tol", t_tol::record),
    ("t_pbox", t_pbox::record),
    ("t_ssi_coaxial", t_ssi_coaxial::record),
    // 80 QK12b.
    ("math", t_math::record),
    ("rest", t_rest::record),
    ("curve", t_curve::record),
    ("gutil", t_gutil::record),
    ("bern", t_bern::record),
    ("nurbs", t_nurbs::record),
    ("kraw", t_kraw::record),
    ("solve", t_solve::record),
    ("open_conic", t_open_conic::record),
    ("nurbs_surface_edit", t_nurbs_surface_edit::record),
    ("nurbs_surface_eval", t_nurbs_surface_eval::record),
    ("nurbs_surface_match", t_nurbs_surface_match::record),
    ("nurbs_surface_seam", t_nurbs_surface_seam::record),
    ("curve_query", t_curve_query::record),
    ("pset", t_pset::record),
    ("ode", t_ode::record),
    ("nurbs_surface_enclose", t_nurbs_surface_enclose::record),
    ("nurbs_surface", t_nurbs_surface::record),
    ("hash", t_hash::record),
    ("nurbs_surface_iges", t_nurbs_surface_iges::record),
];

fn main() {
    let mut names = Vec::new();
    for a in std::env::args().skip(1) {
        if a == "--all" {
            pin_cache::set_all();
        } else if RECORDERS.iter().any(|(n, _)| *n == a) {
            names.push(a);
        } else {
            let known: Vec<_> = RECORDERS.iter().map(|(n, _)| *n).collect();
            eprintln!("record: unknown recorder `{a}`; known: {}", known.join(" "));
            std::process::exit(2);
        }
    }
    // The difftest's pin-free error encoding is the pin's, on every cause (QK14).
    facade::check_err_encoding();
    for (name, run) in RECORDERS {
        if names.is_empty() || names.iter().any(|n| n == name) {
            // Only reported, never part of a record.
            #[allow(clippy::disallowed_types)]
            let t = std::time::Instant::now();
            run();
            println!("record {name}: {:.1} s", t.elapsed().as_secs_f64());
        }
    }
}
