// Written for solidcorex. Apache-2.0.
//! A check under `Proofs::Defer` (row `PF3242`, fast-check-1 D1): a check of an operation's
//! own result in a cx that defers takes a use recorded `Basis::Deferred` within `min(rb, re)`
//! as stated and lists it in `Findings::unchecked` (never proved, so `is_proved` is false),
//! once a screen sees its image no farther than the record states. A use the screen sees past
//! its record, a record wider than its edge's reach, any other scope and every check under
//! `Proofs::Prove` are proved as before: the same findings in both modes. A deferral on an
//! edge's own record (a face's, `Brep::owe`) is listed too, never taken for the edge's gaps. The bodies are the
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
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::gaps_since::{bump_use, finish, nurbs_cavity};

fn checked(b: &Brep, proofs: Proofs, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// `b` checked as an edit of `base`, handed what the check of `base` found.
fn edited(b: &Brep, base: &Brep, proofs: Proofs) -> Findings {
    let earlier = checked(base, proofs, Scope::Feature);
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check_edit(b, base, Some(&earlier), &mut cx, Scope::Feature).unwrap()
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

/// The unchecked list less the face pairs a `Scope::Feature` check owes under Defer
/// (`Owed::CrossPairs`, row PF3765, tested in `check_feature`): what the gaps left unproved.
fn gaps_owed(f: &Findings) -> Vec<(Entity, Owed)> {
    f.unchecked
        .iter()
        .copied()
        .filter(|&(_, o)| o != Owed::CrossPairs && o != Owed::RadialOrderAtPoint)
        .collect()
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
        assert_eq!(gaps_owed(&defer), want);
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
    assert_eq!(gaps_owed(&defer), want);
    // An import's check takes it as stated too (row PF2830: such a record is the importer's
    // fitting writer's own); a stitched body's proves every record.
    let import = checked(&b, Proofs::Defer, Scope::Import);
    assert_eq!(gaps_owed(&import), want);
    same_verdicts(&import, &checked(&b, Proofs::Prove, Scope::Import));
    let stitched = checked(&b, Proofs::Defer, Scope::Stitched);
    assert!(stitched.unchecked.is_empty(), "{stitched:?}");
    same_verdicts(&stitched, &checked(&b, Proofs::Prove, Scope::Stitched));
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
        assert!(gaps_owed(&defer).is_empty(), "{:?}", defer.unchecked);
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
    assert!(
        defer.is_clean() && gaps_owed(&defer).is_empty(),
        "{:?}",
        defer.unchecked
    );
    // At `Scope::Feature` Defer reads each edge's radial order at one point (row PF4440,
    // `Owed::RadialOrderAtPoint`), so it spends no more than Prove; the gaps are the same.
    assert!(defer.spent.work <= prove.spent.work);
}

/// The face's surface moved `off` along its normal: every edge of the face stands `off` from
/// it, and every use's image `off` from its edge.
fn shift_face(d: &mut Draft, f: FaceId, off: f64) {
    let rec = d.face_mut(f).unwrap();
    let Surface::Nurbs(n) = &rec.surface else {
        panic!("a NURBS face")
    };
    let net = n.points();
    let cols = net.rows().next().unwrap().len();
    let rows = net.points().len() / cols;
    let p = |i: usize, j: usize| {
        let q = net.points()[i * cols + j];
        Vec3::new(q[0], q[1], q[2])
    };
    let normal = (p(0, cols - 1) - p(0, 0)).cross(p(rows - 1, 0) - p(0, 0));
    let s = normal * (off / normal.length());
    let pts = net
        .points()
        .iter()
        .map(|m| [m[0] + s.x, m[1] + s.y, m[2] + s.z])
        .collect();
    let moved = n
        .with_points(scx_nurbs_surface::Net::new(rows, cols, pts).unwrap())
        .unwrap();
    rec.surface = Surface::Nurbs(Arc::new(moved));
}

#[test]
fn a_deferred_edge_record_never_settles_a_face() {
    // defer-review-1: the edge stands three zones off its face. Its use states five zones
    // (`Stated`, as every use of the moved face does) and is clean within them, so its lift leaves the face's question open past
    // the edge's reach. The edge's own record is `Deferred { OffsetFit }` at zero, as
    // `Brep::owe` places a face-level deferral on a free edge: it says nothing of the edge's
    // distance from its faces, so the face is searched in both modes and the fault found.
    let base = nurbs_cavity();
    let z = zone(&base);
    let mut d = base.into_draft();
    let f = first_face(&d);
    shift_face(&mut d, f, 3.0 * z);
    // Every use of the moved face states five zones, so the body finishes.
    let rec = d.face_mut(f).unwrap();
    let e = rec.loops[0].uses[0].edge;
    for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
        u.bound = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(5.0 * z)).unwrap(),
            basis: Basis::Stated,
        }));
    }
    d.edge_mut(e).unwrap().accuracy = deferred(0.0, Owed::OffsetFit);
    let b = finish(d);
    let off_face = |x: &Findings| {
        x.list.iter().any(
            |y| matches!(y, Finding::EdgeOffFace { edge, face, .. } if *edge == e && *face == f),
        )
    };
    for scope in [Scope::Feature, Scope::Full] {
        let (prove, defer) = (
            checked(&b, Proofs::Prove, scope),
            checked(&b, Proofs::Defer, scope),
        );
        assert!(off_face(&prove), "{:?}", prove.list);
        same_verdicts(&prove, &defer);
        assert!(off_face(&defer) && !defer.is_clean());
        // The face-level deferral is listed, not proved (row `PF3341`): no question of the
        // check proves a face's fit.
        assert_eq!(gaps_owed(&defer), vec![(Entity::Edge(e), Owed::OffsetFit)]);
        // the same gap work; at `Scope::Feature` Defer reads the radial order at one point
        // (row PF4440), so it spends no more than Prove there
        if scope == Scope::Full {
            assert_eq!(defer.spent.work, prove.spent.work);
        } else {
            assert!(defer.spent.work <= prove.spent.work);
        }
    }
}

/// SolidCraft's per-feature check (`check_feature`, row PF3765, review F2) of a body the
/// feature left as it was: no edge changed, so `check_since` asks no gap, but the deferral the
/// body carries on its untouched edge is still listed, as `Scope::Full` lists it. The owed list
/// of a per-feature verdict is the body's whole owed list. Under Sample the full check also
/// reads every use of the NURBS cavity by the pin's trim samples first (row PF4440), each
/// owing `PcurveTrimSampled`, so its owed list is every edge's beside the deferral.
#[test]
fn a_feature_check_relists_the_deferrals_on_untouched_edges() {
    let z = zone(&nurbs_cavity());
    let (b, e) = with_deferred_use(z / 4.0, 0.0);
    let want = vec![(Entity::Edge(e), Owed::PcurveEdgeGap)];
    let mut every: Vec<(Entity, Owed)> = b
        .edges()
        .map(|x| (Entity::Edge(x.id()), Owed::PcurveTrimSampled))
        .chain(want.iter().copied())
        .collect();
    every.sort_unstable();
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let full = checked(&b, proofs, Scope::Full);
        let full_want = if proofs == Proofs::Sample {
            &every
        } else {
            &want
        };
        let mut got = gaps_owed(&full);
        got.sort_unstable();
        assert_eq!(&got, full_want, "{proofs:?}");
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let feature = scx_check::check_feature(&b, &b, &[], &mut cx).unwrap();
        assert_eq!(gaps_owed(&feature), want, "{proofs:?}");
        assert!(!feature.is_proved());
    }
    // Prove: `Scope::Full`, every record proved, nothing listed.
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let prove = scx_check::check_feature(&b, &b, &[], &mut cx).unwrap();
    assert!(prove.is_proved() && prove.unchecked.is_empty(), "{prove:?}");
}
