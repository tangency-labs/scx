// Written for solidcorex. Apache-2.0.
//! The proofs the corpus drivers run their operations under (row PF2484, fast mode's dual-mode
//! gate, research 99). `SCX_DIFFTEST_PROOFS=defer` runs every progress test's operations under
//! [`Proofs::Defer`]; unset (or `prove`) they run under [`Proofs::Prove`], as an app's default
//! call does. The progress tests compare against the same count files either way, so a run
//! under `defer` that passes has the same outcome, topology, verdicts and refusals as under
//! Prove, each value within its closed form's tolerance: refinement-only proofs, never a
//! decision. CI's `fast` job runs them so. The check is the caller's and is not touched: a Full
//! check proves a deferred use itself.

use scx_brep::op::{Proofs, Settings};

/// The variable that picks the proofs.
pub const VAR: &str = "SCX_DIFFTEST_PROOFS";

/// The proofs the drivers' operations run under ([`VAR`]).
///
/// # Panics
///
/// For a value other than `prove` or `defer`, so a misspelt CI step cannot pass as Prove.
#[must_use]
pub fn proofs() -> Proofs {
    let v = std::env::var_os(VAR);
    let v = v.as_ref().map(|v| v.to_str());
    assert!(
        matches!(v, None | Some(Some("prove" | "defer"))),
        "{VAR} must be `prove` or `defer`, not {v:?}"
    );
    if v == Some(Some("defer")) {
        Proofs::Defer
    } else {
        Proofs::Prove
    }
}

/// The cases that land worse under [`Proofs::Defer`] than their count file records under
/// Prove, each with its open row: `(side, case, row)`. The dual-mode gate lets these through
/// under Defer only, and fails on one that no longer lands worse, so a fix shows (the KNOWN
/// lists' rule). Under Prove the list is not read.
pub const DEFER_KNOWN: &[(&str, &str, &str)] = &[
    // built (sampled SideFaceTurn) -> refused blend_mitre
    (
        "fillets_bt",
        "20980-fillet-four-rim-edges-of-a-sphere-dimple-across-a-flat-and-cone-crease-r2#8",
        "PF2539",
    ),
    // built truth -> worse
    (
        "fillets_bt",
        "20516-fillet-slot-floor-under-a-rim-round-r2-5#10",
        "PF2539",
    ),
    // built (sampled RibTrace) -> refused blend_corner_solve
    ("fillets_pin_tests", "pt-0157961e8bbe9232#0", "PF2539"),
    ("fillets_pin_tests", "pt-62d2bfdbe5ba0d1b#0", "PF2539"),
    // built -> built owing RibTrace
    ("fillets_pin_tests", "pt-062092aada2c187e#0", "PF2539"),
    ("fillets_pin_tests", "pt-bac8e6ead49a6121#0", "PF2539"),
];

/// The open row of a case in [`DEFER_KNOWN`], under [`Proofs::Defer`] only.
#[must_use]
pub fn known_worse(case: &str) -> Option<&'static str> {
    if proofs() != Proofs::Defer {
        return None;
    }
    DEFER_KNOWN
        .iter()
        .find(|(_, c, _)| *c == case)
        .map(|&(_, _, row)| row)
}

/// A driver's settings: a budget of `limit` units, under [`proofs`].
#[must_use]
pub fn settings(limit: u64) -> Settings {
    Settings::new().with_budget(limit).with_proofs(proofs())
}

/// The drivers' settings carry the budget asked and the proofs [`VAR`] picks, and nothing
/// else differs from an app's default call.
#[test]
fn a_drivers_settings_are_the_default_but_budget_and_proofs() {
    let got = settings(1 << 20);
    let want = Settings::new().with_budget(1 << 20).with_proofs(proofs());
    assert_eq!(got.budget, want.budget);
    assert_eq!(got.seed, want.seed);
    assert_eq!(got.proofs, want.proofs);
}

/// Each listed case is named once and cites a row.
#[test]
fn the_defer_known_list_names_each_case_once_with_its_row() {
    for (i, (_, case, row)) in DEFER_KNOWN.iter().enumerate() {
        assert!(row.starts_with("PF"), "{case}: {row}");
        assert!(
            DEFER_KNOWN[i + 1..].iter().all(|(_, c, _)| c != case),
            "{case} listed twice"
        );
    }
}
