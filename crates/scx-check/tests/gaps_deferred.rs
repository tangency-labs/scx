// Written for solidcorex. Apache-2.0.
//! A check under `Proofs::Defer` (row `PF3242`, fast-check-1 D1): a check of an operation's
//! own result in a cx that defers takes a use recorded `Basis::Deferred` within `min(rb, re)`
//! as stated and lists it in `Findings::unchecked` (never proved, so `is_proved` is false),
//! once a screen sees its image no farther than the record states. A use the screen sees past
//! its record, a record wider than its edge's reach, any other scope and every check under
//! `Proofs::Prove` are proved as before: the same findings in both modes. The bodies are the
//! NURBS cavity of `gaps_since`, so every use is searched on a NURBS face.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, Entity, FaceId};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::units::{Accuracy, Length};

use crate::gaps_since::{bump_use, finish, nurbs_cavity};

fn checked(b: &Brep, proofs: Proofs, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

fn edited(b: &Brep, base: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check_edit(b, base, &mut cx, Scope::Feature).unwrap()
}

fn deferred(acc: f64, owed: Owed) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
        basis: Basis::Deferred { owed },
    }))
}

fn first_face(d: &Draft) -> FaceId {
    d.faces().next().unwrap().id()
}

/// The cavity with its first face's first use recorded `Deferred { PcurveEdgeGap }` at
/// `acc`, its pcurve bumped `off` first where `off` is not zero; the use's edge.
fn with_deferred_use(acc: f64, off: f64) -> (Brep, EdgeId) {
    let mut d = nurbs_cavity().into_draft();
    let f = first_face(&d);
    let e = if off > 0.0 {
        bump_use(&mut d, f, off)
    } else {
        d.face_mut(f).unwrap().loops[0].uses[0].edge
    };
    d.face_mut(f).unwrap().loops[0].uses[0].bound = deferred(acc, Owed::PcurveEdgeGap);
    (finish(d), e)
}

fn zone(b: &Brep) -> f64 {
    b.resolution().zone().mm()
}

fn off_edge(f: &Findings, e: EdgeId) -> bool {
    f.list
        .iter()
        .any(|x| matches!(x, Finding::PcurveOffEdge { edge, .. } if *edge == e))
}

/// Both modes give the same findings and undecided.
fn same_verdicts(a: &Findings, b: &Findings) {
    assert_eq!(a.list, b.list);
    assert_eq!(a.undecided, b.undecided);
}

#[test]
fn a_deferred_use_within_reach_is_taken_as_stated_and_unchecked() {
    let z = zone(&nurbs_cavity());
    let (b, e) = with_deferred_use(z / 4.0, 0.0);
    let want = vec![(Entity::Edge(e), Owed::PcurveEdgeGap)];
    for scope in [Scope::Feature, Scope::Full] {
        let (prove, defer) = (
            checked(&b, Proofs::Prove, scope),
            checked(&b, Proofs::Defer, scope),
        );
        assert!(prove.is_proved() && prove.unchecked.is_empty(), "{prove:?}");
        same_verdicts(&prove, &defer);
        assert!(defer.is_clean() && !defer.is_proved());
        assert_eq!(defer.unchecked, want);
        // The skipped proof is the use's search on its NURBS face.
        assert!(
            defer.spent.work < prove.spent.work,
            "{} vs {}",
            defer.spent.work,
            prove.spent.work
        );
    }
    // SolidCraft's per-feature validation: `check_edit` of the edit in the op's cx.
    let base = nurbs_cavity();
    let (prove, defer) = (
        edited(&b, &base, Proofs::Prove),
        edited(&b, &base, Proofs::Defer),
    );
    same_verdicts(&prove, &defer);
    assert!(prove.unchecked.is_empty());
    assert_eq!(defer.unchecked, want);
    // A body that is not the operation's own result proves every record.
    let import = checked(&b, Proofs::Defer, Scope::Import);
    assert!(import.unchecked.is_empty(), "{import:?}");
    same_verdicts(&import, &checked(&b, Proofs::Prove, Scope::Import));
}

#[test]
fn a_deferred_use_seen_past_its_record_is_proved_and_found() {
    let z = zone(&nurbs_cavity());
    // The record states a quarter of the zone; the pcurve stands ten zones off at a knot.
    let (b, e) = with_deferred_use(z / 4.0, 10.0 * z);
    for scope in [Scope::Feature, Scope::Full] {
        let (prove, defer) = (
            checked(&b, Proofs::Prove, scope),
            checked(&b, Proofs::Defer, scope),
        );
        assert!(off_edge(&prove, e), "{:?}", prove.list);
        same_verdicts(&prove, &defer);
        assert!(defer.unchecked.is_empty(), "{:?}", defer.unchecked);
    }
}

#[test]
fn a_deferred_use_wider_than_its_edge_reach_is_proved() {
    // Past `re` (the edge has no record: the zone) the stated bound would leave the face's
    // question open: the use is proved, and the face with it.
    let z = zone(&nurbs_cavity());
    let (b, _) = with_deferred_use(3.0 * z, 0.0);
    let (prove, defer) = (
        checked(&b, Proofs::Prove, Scope::Feature),
        checked(&b, Proofs::Defer, Scope::Feature),
    );
    same_verdicts(&prove, &defer);
    assert!(defer.is_proved(), "{:?}", defer.unchecked);
    assert_eq!(defer.spent.work, prove.spent.work);
}

#[test]
fn a_deferred_edge_record_settles_a_face_its_use_leaves_open() {
    // The use states five zones (`Stated`) and its pcurve stands two zones off at a knot: the
    // use is clean, but its lift leaves the face's question open past the edge's reach. The
    // edge's own record, `Deferred` at a quarter of the zone, settles it under Defer; under
    // Prove the curve's gap from the face is searched.
    let base = nurbs_cavity();
    let z = zone(&base);
    let mut d = base.into_draft();
    let f = first_face(&d);
    let e = bump_use(&mut d, f, 2.0 * z);
    d.face_mut(f).unwrap().loops[0].uses[0].bound = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(5.0 * z)).unwrap(),
        basis: Basis::Stated,
    }));
    d.edge_mut(e).unwrap().accuracy = deferred(z / 4.0, Owed::PcurveEdgeGap);
    let b = finish(d);
    let (prove, defer) = (
        checked(&b, Proofs::Prove, Scope::Feature),
        checked(&b, Proofs::Defer, Scope::Feature),
    );
    assert!(prove.is_proved(), "{prove:?}");
    same_verdicts(&prove, &defer);
    assert_eq!(
        defer.unchecked,
        vec![(Entity::Edge(e), Owed::PcurveEdgeGap)]
    );
    assert!(
        defer.spent.work < prove.spent.work,
        "{} vs {}",
        defer.spent.work,
        prove.spent.work
    );
    // An edge record with every face settled through its uses is not listed.
    let base = nurbs_cavity();
    let mut d = base.into_draft();
    let e = d.edges().next().unwrap().id();
    d.edge_mut(e).unwrap().accuracy = deferred(z / 4.0, Owed::PcurveEdgeGap);
    let b = finish(d);
    let defer = checked(&b, Proofs::Defer, Scope::Feature);
    same_verdicts(&checked(&b, Proofs::Prove, Scope::Feature), &defer);
    assert!(defer.is_proved(), "{:?}", defer.unchecked);
}
