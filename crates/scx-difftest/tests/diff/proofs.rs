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
