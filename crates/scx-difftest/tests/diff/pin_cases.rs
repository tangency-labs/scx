// Written for solidcorex. Apache-2.0.
//! Where the test inputs copied from the pinned solidcore live: `tests/data/pin-cases/` in
//! this crate (its `NOTICE` names the source and the licence). The difftest reads them from
//! there, and so does the recorder package (`scx-pin-record`) that builds these sources, so
//! the records it writes always match the inputs the tests read. Nothing reads a solidcore
//! checkout at run time. `cargo xtask sync-pin-cases` refreshes the directory on a pin move.

use std::path::PathBuf;

/// The corpus directory, from this crate's tests or from the recorder's.
pub fn dir() -> PathBuf {
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let here = manifest.join("tests/data/pin-cases");
    if here.is_dir() {
        here
    } else {
        manifest.join("../scx-difftest/tests/data/pin-cases")
    }
}

/// The rig's kernel cases: `<area>/<case>.json` and the `.bodies.json.gz` each names.
pub fn kernel_cases() -> PathBuf {
    dir().join("kernel_cases")
}

/// The pin's own tests' op calls, captured as the tests ran (`scx-pin-record/capture`):
/// `<area>/pt-<hash>.json` in the rig's case format, each naming its tests in `from_pin_test`,
/// and the input records they share under `<area>/bodies/`. Not copied from the pin, so
/// `cargo xtask sync-pin-cases` leaves the directory alone.
pub fn pin_tests() -> PathBuf {
    dir().join("pin_tests")
}

/// Stand-in cases from blend-track (`blend_track/NOTICE` names the source and the licence):
/// `<area>/<case>.json` in the rig's case format and the `.bodies.json.gz` each names. Not
/// copied from the pin, so `cargo xtask sync-pin-cases` leaves the directory alone; the pin's
/// answers to them are recorded like the rig's cases' (`t_fillets`).
pub fn blend_track() -> PathBuf {
    dir().join("blend_track")
}

/// The STEP fixtures `t_p21` reads.
pub fn step_fixtures() -> PathBuf {
    dir().join("step-fixtures")
}

/// The pin's `solidcore-ops` data files the recorder's `t_slice7` call and `t_booleans`'
/// wedge-over-groove test read.
pub fn ops_data() -> PathBuf {
    dir().join("ops-data")
}

/// The capture crate names the pin in every case it writes, by hand: a repin moves it too.
#[cfg(not(scx_pin_recorder))]
#[test]
fn captured_cases_name_the_current_pin() {
    let crate_text = include_str!("../../../scx-pin-record/capture/src/lib.rs");
    let source = format!("\"solidcore pin {} tests\"", &crate::pin_cache::PIN[..10]);
    assert!(crate_text.contains(&source), "SOURCE is not {source}");
}
