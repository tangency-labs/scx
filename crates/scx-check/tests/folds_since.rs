// Written for solidcorex. Apache-2.0.
//! The folds of an edit, scoped: `check_edit` and `check_since` under `Scope::Feature` ask a face
//! whether it folds only where the edit changed the face or a record round it. Each body is a
//! cavity on NURBS faces, one of them pulled over itself.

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
use scx_brep::{Brep, Document, Draft, FaceId};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_nurbs_surface::Net;
use scx_surface::Surface;

use crate::gaps_since::{bump_use, finish, nurbs_cavity};

fn with_cx<T>(b: &Brep, proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn whole(b: &Brep) -> Findings {
    with_cx(b, Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Feature).unwrap()
    })
}

fn edit(b: &Brep, base: &Brep) -> Findings {
    with_cx(b, Proofs::Prove, |cx| {
        scx_check::check_edit(b, base, None, cx, Scope::Feature).unwrap()
    })
}

fn since(b: &Brep, base: &Brep) -> Findings {
    with_cx(b, Proofs::Prove, |cx| {
        scx_check::check_since(b, base, None, &[], cx, Scope::Feature).unwrap()
    })
}

fn folded(f: &Findings) -> Vec<FaceId> {
    let of = |x: &Finding| match x {
        Finding::FaceFolds { face, .. } => Some(*face),
        _ => None,
    };
    f.list.iter().filter_map(of).collect()
}

/// `f`'s flat net with its middle point moved two sides along the plane: past the far side and
/// back, its boundary where it was.
fn pull_over(d: &mut Draft, f: FaceId) {
    let rec = d.face_mut(f).unwrap();
    let Surface::Nurbs(n) = &rec.surface else {
        panic!("a NURBS face")
    };
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    assert_eq!((rows, cols), (3, 3));
    let mut points = n.points().points().to_vec();
    for k in 0..3 {
        points[4][k] += 2.0 * (points[6][k] - points[0][k]);
    }
    let moved = n.with_points(Net::new(rows, cols, points).unwrap());
    rec.surface = Surface::Nurbs(Arc::new(moved.unwrap()));
}

/// The cavity, and it with its first face pulled over itself.
fn pulled() -> (Brep, Brep, FaceId) {
    let clean = nurbs_cavity();
    let f = clean.faces().next().unwrap().id();
    let mut d = clean.clone().into_draft();
    pull_over(&mut d, f);
    (clean, finish(d), f)
}

/// `b` with a wider accuracy at one vertex away from `f`.
fn edited_elsewhere(b: &Brep, f: FaceId) -> Brep {
    let away = |v: &scx_brep::Vertex<'_>| v.edges().all(|e| e.fins().all(|fin| fin.face != f));
    let v = b.vertices().find(away).unwrap().id();
    let mut d = b.clone().into_draft();
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(3.0 * b.resolution().zone().mm())).unwrap(),
        basis: Basis::Measured,
    }));
    finish(d)
}

/// The edit that makes the fold finds it, by either check.
#[test]
fn a_face_the_edit_folds_is_found() {
    let (clean, b, f) = pulled();
    assert!(folded(&whole(&clean)).is_empty());
    assert_eq!(folded(&whole(&b)), [f]);
    assert_eq!(folded(&edit(&b, &clean)), [f]);
    assert_eq!(folded(&since(&b, &clean)), [f]);
}

/// A folded face the edit left as it was is the base's to report, and is not searched again.
#[test]
fn a_fold_the_edit_left_as_it_was_is_not_asked_again() {
    let (_, base, f) = pulled();
    let b = edited_elsewhere(&base, f);
    let plain = whole(&b);
    assert_eq!(folded(&plain), [f]);
    let (edited, paired) = (edit(&b, &base), since(&b, &base));
    assert!(folded(&edited).is_empty() && folded(&paired).is_empty());
    assert!(
        edited.spent.work < plain.spent.work,
        "{} vs {}",
        edited.spent.work,
        plain.spent.work
    );
    // against a body with none of its records it is the plain check
    let nothing = finish(Draft::new());
    assert_eq!(folded(&edit(&b, &nothing)), [f]);
}

/// A fold counts inside the trims alone, so a changed trim asks its face again.
#[test]
fn a_changed_trim_asks_its_face_again() {
    let (_, base, f) = pulled();
    let mut d = base.clone().into_draft();
    bump_use(&mut d, f, 50.0 * base.resolution().zone().mm());
    let b = finish(d);
    assert_eq!(folded(&edit(&b, &base)), [f]);
}

/// The owed list of `check_feature` is the whole body's, so it asks every face.
#[test]
fn a_feature_check_asks_every_face() {
    let (_, base, f) = pulled();
    let b = edited_elsewhere(&base, f);
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let found = with_cx(&b, proofs, |cx| {
            scx_check::check_feature(&b, &base, &[], cx).unwrap()
        });
        assert_eq!(folded(&found), [f], "{proofs:?}");
    }
}
