// Written for solidcorex. Apache-2.0.
//! The proofs the corpus drivers run their operations under (row PF2484, fast mode's dual-mode
//! gate, research 99). `SCX_DIFFTEST_PROOFS=defer` runs every progress test's operations under
//! [`Proofs::Defer`]; unset (or `prove`) they run under [`Proofs::Prove`], as an app's default
//! call does. The progress tests compare against the same count files either way, so a run
//! under `defer` that passes has the same outcome, topology, verdicts and refusals as under
//! Prove, each value within its closed form's tolerance: refinement-only proofs, never a
//! decision. CI's `fast` job runs them so. The checks the drivers judge a result by run under Prove
//! whatever the operation's proofs (`checks::checked`, t_fillets' `keeps_contract`): a check in
//! a Defer cx takes a use recorded `Basis::Deferred` as stated and lists it in
//! `Findings::unchecked` (row PF3242), so it would not prove what the Defer build skipped.

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_import_sc::{Opened, Value};
use scx_num::budget::Stop;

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
    // a value within its deferred bound: the same topology and decisions as under Prove, the
    // volume off the truth (rel 1e-9) by the deferred net's sampled fit (rel 1.4e-9); a
    // check of Defer values against the body's Deferred estimate is row PF2545
    (
        "fillets_bt",
        "20516-fillet-slot-floor-under-a-rim-round-r2-5#10",
        "PF2539",
    ),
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

/// A traced record (scx-import-sc's value tree) opened as `scx_rig` opens it, under [`proofs`]
/// (row PF2828): an app opening its document under Defer has its kept trims' gaps stated, as
/// an operation's are, so the dual-mode gate opens the corpora's operands so too.
///
/// # Errors
///
/// The rig's reason where the record does not open.
pub fn open_record(tree: &Value, doc: &Document) -> Result<Opened, String> {
    let (settings, stop) = (Settings::new().with_proofs(proofs()), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_rig::record::open(tree, &mut cx).map_err(|l| l.why().to_owned())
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
