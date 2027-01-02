// Written for solidcorex. Apache-2.0.
//! SolidCraft's check after each feature (row PF3765, ruled 12-13): `check_feature` asks the
//! whole body at `Scope::Full` under Prove; under Defer and Sample it asks `check_since` at
//! `Scope::Feature`, the face pairs with a face the feature made or changed, and lists every
//! face of a pair of two untouched faces as owed (`Owed::CrossPairs`), never as checked. Any
//! `Scope::Feature` check in a cx that does not prove owes the pairs it leaves unasked. The
//! body is the poking cavity of `faces_cross` (the void turned and pushed through the outer
//! wall), read as an edit of the cavity it was made from: the void's six faces moved.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{FeatureScope, Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_testkit::bodies::{Kind, generate};

use crate::faces_cross::{ACC, poking};

fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn cavity() -> Brep {
    finish(generate(Kind::Cavity, 0, 1).unwrap().draft)
}

fn with_cx<T>(b: &Brep, proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn feature(b: &Brep, base: &Brep, proofs: Proofs) -> (Findings, FeatureScope) {
    with_cx(b, proofs, |cx| {
        let scope = FeatureScope::of(cx);
        (scx_check::check_feature(b, base, &[], cx).unwrap(), scope)
    })
}

fn crosses(f: &Findings) -> Vec<&Finding> {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::FacesCross { .. }))
        .collect()
}

/// The faces listed as owing [`Owed::CrossPairs`].
fn owed(f: &Findings) -> BTreeSet<FaceId> {
    f.unchecked
        .iter()
        .filter_map(|&(e, o)| match e {
            Entity::Face(x) if o == Owed::CrossPairs => Some(x),
            _ => None,
        })
        .collect()
}

/// The faces of `pairs`.
fn faces_of(pairs: &[(FaceId, FaceId)]) -> BTreeSet<FaceId> {
    pairs.iter().flat_map(|&(a, b)| [a, b]).collect()
}

fn all_faces(b: &Brep) -> BTreeSet<FaceId> {
    b.faces().map(|f| f.id()).collect()
}

/// Under Prove the whole body is asked: the four crossings of `Scope::Full`, nothing owed.
/// Under Defer and Sample the same four are found (each has a moved void face), and the
/// outer box's six faces, whose pairs among themselves are untouched, are owed, so the body
/// is not proved though nothing was found outside the crossings.
#[test]
fn a_deferred_feature_check_owes_the_untouched_pairs() {
    let base = cavity();
    let (b, _, _) = poking(10.0 * ACC);
    let full = with_cx(&b, Proofs::Prove, |cx| {
        scx_check::check(&b, cx, Scope::Full).unwrap()
    });
    assert_eq!(crosses(&full).len(), 4, "{:?}", full.list);

    let (prove, scope) = feature(&b, &base, Proofs::Prove);
    assert_eq!(scope, FeatureScope::Full);
    assert_eq!(prove.list, full.list);
    assert!(owed(&prove).is_empty(), "{:?}", prove.unchecked);

    let moved: BTreeSet<FaceId> = b.changed_since(&base).unwrap().faces.into_iter().collect();
    assert_eq!(moved.len(), 6);
    let outer: BTreeSet<FaceId> = all_faces(&b).difference(&moved).copied().collect();
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let (found, scope) = feature(&b, &base, proofs);
        assert_eq!(scope, FeatureScope::FullExceptOwedPairs);
        assert_eq!(crosses(&found), crosses(&full));
        assert_eq!(owed(&found), outer, "{proofs:?}");
        assert!(!found.is_proved());
        // never a moved face: every pair with one is asked
        assert!(owed(&found).is_disjoint(&moved));
    }
}

/// The unpoked cavity as an edit of itself: no face moved, so under Defer no pair is asked
/// and every face of a pair is owed; under Prove `Scope::Full` asks them all and is proved.
#[test]
fn an_untouched_body_owes_every_pair_under_defer() {
    let b = cavity();
    let (prove, _) = feature(&b, &b, Proofs::Prove);
    assert!(prove.is_proved(), "{prove:?}");
    let (defer, _) = feature(&b, &b, Proofs::Defer);
    assert!(defer.is_clean() && !defer.is_proved());
    let every = scx_check::pairs_since(&b, &finish(scx_brep::Draft::new()));
    assert_eq!(owed(&defer), faces_of(&every));
    assert_eq!(owed(&defer), all_faces(&b));
    assert!(defer.spent.work < prove.spent.work);
}

/// A plain `check` or `check_edit` at `Scope::Feature` asks no pair: under Defer it owes
/// every face of a pair, under Prove it lists none (a caller that must know asks Full).
/// Other scopes owe nothing.
#[test]
fn a_feature_check_with_no_pairs_owes_them_all_under_defer() {
    let base = cavity();
    let (b, _, _) = poking(10.0 * ACC);
    let plain = with_cx(&b, Proofs::Defer, |cx| {
        scx_check::check(&b, cx, Scope::Feature).unwrap()
    });
    let edit = with_cx(&b, Proofs::Defer, |cx| {
        scx_check::check_edit(&b, &base, None, cx, Scope::Feature).unwrap()
    });
    assert!(crosses(&plain).is_empty() && crosses(&edit).is_empty());
    assert_eq!(owed(&plain), all_faces(&b));
    assert_eq!(owed(&edit), all_faces(&b));
    let prove = with_cx(&b, Proofs::Prove, |cx| {
        scx_check::check(&b, cx, Scope::Feature).unwrap()
    });
    assert!(owed(&prove).is_empty());
    for scope in [Scope::Full, Scope::Import] {
        let other = with_cx(&b, Proofs::Defer, |cx| {
            scx_check::check(&b, cx, scope).unwrap()
        });
        assert!(owed(&other).is_empty(), "{scope:?}");
    }
}

/// Row PF4322 (Brett 12-15): under Sample a pair the crossing test asked and could not settle
/// is owed, not undecided (the crevice in scx-boolean's `interference` tests); the pairs it
/// settles are unchanged. A pair settled clean owes nothing: the unpoked cavity's `Scope::Full`
/// under Sample is proved, as under Prove. A proved crossing stays a finding: the poking
/// cavity's four crossings are found under Sample as under Prove, and nothing is owed for them.
#[test]
fn a_sampled_full_check_keeps_settled_pairs_and_proved_crossings() {
    let full = |b: &Brep, proofs| {
        with_cx(b, proofs, |cx| {
            scx_check::check(b, cx, Scope::Full).unwrap()
        })
    };
    let clean = cavity();
    let sample = full(&clean, Proofs::Sample);
    assert!(sample.is_proved(), "{sample:?}");
    assert_eq!(sample, full(&clean, Proofs::Prove));

    let (b, _, _) = poking(10.0 * ACC);
    let prove = full(&b, Proofs::Prove);
    let sample = full(&b, Proofs::Sample);
    assert_eq!(crosses(&prove).len(), 4, "{:?}", prove.list);
    assert_eq!(sample.list, prove.list);
    assert_eq!(sample.undecided, prove.undecided);
    assert!(owed(&sample).is_empty(), "{:?}", sample.unchecked);
}

/// The bound site `RadialOrderAtPoint` (row PF4440, as `CrossPairs`): a `Scope::Feature` check
/// under Defer or Sample reads each edge's radial order at the pin's one point and lists every
/// edge so read as owed; Prove, handed what the check of the base found, and Sample at `Scope::Full`, certify it along
/// each edge they ask and owe nothing of it. The findings are the same in every mode.
#[test]
fn the_radial_order_is_read_at_one_point_in_a_feature_check_that_defers() {
    let base = cavity();
    let (b, _, _) = poking(10.0 * ACC);
    let radial = |f: &Findings| -> BTreeSet<Entity> {
        f.unchecked
            .iter()
            .filter(|(_, o)| *o == Owed::RadialOrderAtPoint)
            .map(|&(e, _)| e)
            .collect()
    };
    let edit = |proofs: Proofs, scope: Scope| {
        with_cx(&b, proofs, |cx| {
            let earlier = scx_check::check(&base, cx, scope).unwrap();
            scx_check::check_edit(&b, &base, Some(&earlier), cx, scope).unwrap()
        })
    };
    let read = b.edges().filter(|e| e.fins().len() >= 2).count();
    let sample = edit(Proofs::Sample, Scope::Feature);
    assert_eq!(radial(&sample).len(), read, "{:?}", sample.unchecked);
    let defer = edit(Proofs::Defer, Scope::Feature);
    assert_eq!(radial(&defer).len(), read, "{:?}", defer.unchecked);
    assert_eq!(defer.list, sample.list);
    for (proofs, scope) in [
        (Proofs::Prove, Scope::Feature),
        (Proofs::Sample, Scope::Full),
    ] {
        let other = edit(proofs, scope);
        assert!(radial(&other).is_empty(), "{proofs:?} {scope:?}");
        if scope == Scope::Feature {
            assert_eq!(other.list, sample.list, "{proofs:?}");
        }
    }
}

#[test]
fn featured_prove_and_prove_since_carry_changes_report_and_refuse_broken_bodies() {
    use scx_brep::op::{Done, Report};
    use scx_brep::{Changes, Draft};
    use scx_check::{Breach, Contacts, ContractError, Featured};

    let solid = cavity();
    let changes = Changes::made(&solid);
    let done: Done<()> = Done::new(solid.clone(), changes.clone(), Report::empty(42));
    let proved = with_cx(&solid, Proofs::Prove, |cx| {
        Featured::prove(done, cx, Contacts::Refused).unwrap()
    });
    assert_eq!(proved.body.body().faces().len(), solid.faces().len());
    assert_eq!(proved.changes, changes);
    assert_eq!(proved.report.work, 42);

    // `prove_since` against the previously proved base preserves changes and report too.
    let done_edit: Done<()> = Done::new(solid.clone(), changes.clone(), Report::empty(7));
    let edited = with_cx(&solid, Proofs::Prove, |cx| {
        Featured::prove_since(proved.body.body(), done_edit, cx, Contacts::Refused).unwrap()
    });
    assert_eq!(edited.body.body().faces().len(), solid.faces().len());
    assert_eq!(edited.changes, changes);
    assert_eq!(edited.report.work, 7);

    // Both refuse a broken (empty) body with the contract's own error.
    let empty = finish(Draft::new());
    let bad_prove = with_cx(&empty, Proofs::Prove, |cx| {
        let done: Done<()> = Done::new(empty.clone(), Changes::made(&empty), Report::empty(0));
        Featured::prove(done, cx, Contacts::Refused)
    });
    assert!(matches!(
        bad_prove,
        Err(ContractError::Broken(Breach::Empty))
    ));

    let bad_since = with_cx(&empty, Proofs::Prove, |cx| {
        let done: Done<()> = Done::new(empty.clone(), Changes::made(&empty), Report::empty(0));
        Featured::prove_since(&solid, done, cx, Contacts::Refused)
    });
    assert!(matches!(
        bad_since,
        Err(ContractError::Broken(Breach::Empty))
    ));
}
