// Written for solidcorex. Apache-2.0.
//! The Sampled tier's plumbing in the body layer (04 §1, 12-01; research 80 `UK1`): a
//! Sampled record is warned of by entity with its owed proof, is part of a face's content
//! (so a memo keyed by content replays it and never mixes it with a bound), and is carried
//! through a transform as Sampled, never turned into a bound. The producer here is test-only:
//! no code in the tree builds a Sampled record yet.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn built() -> Brep {
    generate(Kind::Cylinder, 3, 3)
        .unwrap()
        .draft
        .finish(&doc())
        .unwrap()
        .0
}

fn rec(basis: Basis) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(2.0e-6)).unwrap(),
        basis,
    })
}

/// The test-only producer: the first face's use bounds recorded with `basis`, as a ported
/// method building that face would record them, and the first edge's accuracy too.
fn produced(b: &Brep, basis: Basis) -> (Brep, EdgeId) {
    let f = b.faces().next().unwrap().id();
    let e = b.edges().next().unwrap().id();
    let mut d = b.edit();
    for u in d
        .face_mut(f)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        u.bound = Some(rec(basis));
    }
    d.edge_mut(e).unwrap().accuracy = Some(rec(basis));
    (d.finish(&doc()).unwrap().0, e)
}

const RIB: Basis = Basis::Sampled {
    owed: Owed::RibTrace,
};

#[test]
fn a_sampled_result_warns_by_entity_naming_its_owed_proof() {
    let b = built();
    assert!(sampled_warnings(&b).is_empty());
    let (s, e) = produced(&b, RIB);
    let w = sampled_warnings(&s);
    assert!(!w.is_empty());
    assert!(w.iter().all(|w| w.kind
        == WarningKind::Sampled {
            owed: Owed::RibTrace
        }));
    assert!(w.iter().any(|w| w.entity == Entity::Edge(e)));
    assert!(w.windows(2).all(|p| p[0] < p[1]), "entity order, once each");
    // A Measured record is not warned of.
    assert!(sampled_warnings(&produced(&b, Basis::Measured).0).is_empty());
}

#[test]
fn a_sampled_record_is_part_of_the_content_a_cache_keys_on() {
    let b = built();
    let hash = |basis| {
        let (s, _) = produced(&b, basis);
        s.faces().next().unwrap().content_hash()
    };
    let rib = hash(RIB);
    assert_eq!(rib, hash(RIB), "the same Sampled record, the same key");
    assert_ne!(rib, hash(Basis::Measured));
    assert_ne!(
        rib,
        hash(Basis::Sampled {
            owed: Owed::RailsCross
        })
    );
}

#[test]
fn a_transform_carries_sampled_never_a_bound() {
    let (s, e) = produced(&built(), RIB);
    for a in [
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.2, 0.3, 1.0), 0.7).unwrap(),
        Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap(),
    ] {
        let mut d = s.edit();
        d.transform(&a, &doc()).unwrap();
        let t = d.finish(&doc()).unwrap().0;
        let r = t.edge(e).unwrap().accuracy().unwrap();
        assert_eq!(r.basis, RIB);
        assert!(
            sampled_warnings(&t)
                .iter()
                .any(|w| w.entity == Entity::Edge(e))
        );
    }
}

/// The retry sink (`Scratch::owe`, `settle`; RA2-1): a note on an edge, vertex or face of the
/// result records it Sampled owing the retry's proof, an entity owing another proof keeps it,
/// a note naming no entity is the whole body's, and an operation inside another settles only
/// its own notes.
#[test]
fn a_retry_noted_in_the_scratch_is_settled_on_the_result() {
    use scx_brep::op::{Scratch, Warning, settle};
    let b = built();
    let mut scratch = Scratch::new();
    // nothing noted: the body is untouched and warns of nothing
    let mut same = b.clone();
    let mark = scratch.owed_mark();
    assert!(settle(&mut same, &mut scratch, mark).is_empty());

    let (sampled, rib) = produced(&b, RIB);
    let e = sampled
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| e != rib)
        .unwrap();
    let v = sampled.vertices().next().unwrap().id();
    let f = sampled.faces().last().unwrap().id();
    let mut body = sampled.clone();
    let outer = scratch.owed_mark();
    scratch.owe(Owed::PinRetry, Some(Entity::Edge(e)));
    scratch.owe(Owed::PinRetry, Some(Entity::Edge(rib)));
    // an operation inside: it settles its own note only, on its own result
    let inner = scratch.owed_mark();
    scratch.owe(Owed::ScxRetry, None);
    let mut inner_body = b.clone();
    let w = settle(&mut inner_body, &mut scratch, inner);
    assert_eq!(w.len(), 1, "{w:?}");
    assert!(
        matches!(
            w[0],
            Warning {
                entity: Entity::Edge(_),
                kind: WarningKind::Sampled {
                    owed: Owed::ScxRetry
                }
            }
        ),
        "a note naming no entity is the whole body's, on its first edge: {w:?}"
    );
    scratch.owe(Owed::ScxRetry, Some(Entity::Vertex(v)));
    scratch.owe(Owed::ScxRetry, Some(Entity::Face(f)));
    let w = settle(&mut body, &mut scratch, outer);
    let owed = |at: Entity| {
        w.iter()
            .filter(|w| w.entity == at)
            .map(|w| w.kind)
            .collect::<Vec<_>>()
    };
    let as_kind = |owed| vec![WarningKind::Sampled { owed }];
    assert_eq!(owed(Entity::Edge(e)), as_kind(Owed::PinRetry));
    assert_eq!(
        owed(Entity::Edge(rib)),
        as_kind(Owed::RibTrace),
        "an edge owing a proof keeps it"
    );
    assert_eq!(owed(Entity::Vertex(v)), as_kind(Owed::ScxRetry));
    let face_edges: Vec<EdgeId> = body
        .face(f)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    assert!(
        face_edges.iter().any(|&fe| body
            .edge(fe)
            .unwrap()
            .accuracy()
            .and_then(|r| r.basis.owed())
            == Some(Owed::ScxRetry)),
        "a face's note is recorded on one of its edges"
    );
    // the record is the body's own: what the warnings say is what a count file reads
    assert_eq!(
        body.edge(e).unwrap().accuracy().unwrap().basis,
        Basis::Sampled {
            owed: Owed::PinRetry
        }
    );
    assert!(
        sampled.edge(e).unwrap().accuracy().is_none(),
        "the input is untouched"
    );
    let again = scratch.owed_mark();
    assert!(scratch.take_owed(again).is_empty(), "every note was taken");
}

const DEFERRED: Basis = Basis::Deferred {
    owed: Owed::RibTrace,
};

/// Research 99 §5 (fast mode, F1): a Deferred record is listed by `op::deferred` by entity with
/// its skipped proof, is not a Sampled warning, keys its own content, is carried through a
/// transform as Deferred, and a retry's Sampled note never erases it (row PF4462): the edge
/// keeps its skipped proof and the retry is kept at body level, warned of by the settle.
#[test]
fn a_deferred_record_is_listed_apart_from_sampled_and_keeps_its_mark() {
    use scx_brep::op::{Scratch, deferred, settle};
    let b = built();
    assert!(deferred(&b).is_empty());
    let (s, e) = produced(&b, DEFERRED);
    let d = deferred(&s);
    assert!(d.iter().all(|&(_, o)| o == Owed::RibTrace));
    assert!(d.contains(&(Entity::Edge(e), Owed::RibTrace)));
    assert!(d.windows(2).all(|p| p[0] < p[1]), "entity order, once each");
    assert!(
        sampled_warnings(&s).is_empty(),
        "deferred is no parity debt"
    );
    assert!(deferred(&produced(&b, RIB).0).is_empty());
    let hash = |basis| produced(&b, basis).0.faces().next().unwrap().content_hash();
    assert_ne!(
        hash(DEFERRED),
        hash(RIB),
        "a deferred body keys its own content"
    );
    assert_ne!(hash(DEFERRED), hash(Basis::Measured));
    let a = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap();
    let mut t = s.edit();
    t.transform(&a, &doc()).unwrap();
    let t = t.finish(&doc()).unwrap().0;
    assert_eq!(t.edge(e).unwrap().accuracy().unwrap().basis, DEFERRED);
    // A retry noted on the deferred edge leaves it Deferred; the retry is the body's.
    let mut scratch = Scratch::new();
    let mark = scratch.owed_mark();
    scratch.owe(Owed::PinRetry, Some(Entity::Edge(e)));
    let mut r = s.clone();
    let w = settle(&mut r, &mut scratch, mark);
    assert_eq!(r.edge(e).unwrap().accuracy().unwrap().basis, DEFERRED);
    let retry = Basis::Sampled {
        owed: Owed::PinRetry,
    };
    assert!(r.noted().contains(&retry), "kept at body level");
    assert!(
        w.iter().any(|w| w.kind
            == WarningKind::Sampled {
                owed: Owed::PinRetry
            }),
        "and warned of: {w:?}"
    );
    // its uses' bounds are still Deferred, so it is still listed by them
    assert!(deferred(&r).contains(&(Entity::Edge(e), Owed::RibTrace)));
}

/// Row PF2826 (fast mode): a proof deferred where no record of the result carries its bound
/// (`Cx::defer_at`, a revolution's meridian fit) is settled on the face named, on its first
/// edge that owes no proof, as `Basis::Deferred`; `op::deferred` lists it, it warns of no
/// parity debt, and the deferral counts for the memo like `Cx::defer`.
#[test]
fn a_deferral_noted_on_a_face_is_settled_on_its_edge_as_deferred() {
    use scx_brep::op::{PlainCx, deferred, settle};
    let d = doc();
    let b = built();
    let f = b.faces().last().unwrap().id();
    let face_edges: Vec<EdgeId> = b
        .face(f)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&d);
    let mark = cx.scratch.owed_mark();
    let basis = cx.defer_at(Owed::FitWithin, Some(Entity::Face(f)));
    assert_eq!(
        basis,
        Basis::Deferred {
            owed: Owed::FitWithin
        }
    );
    let mut body = b.clone();
    let w = settle(&mut body, cx.scratch, mark);
    assert!(w.is_empty(), "a deferral is no Sampled warning: {w:?}");
    let listed = deferred(&body);
    assert_eq!(listed.len(), 1, "{listed:?}");
    let (Entity::Edge(e), Owed::FitWithin) = listed[0] else {
        panic!("{listed:?}");
    };
    assert!(face_edges.contains(&e), "on one of the face's edges");
    assert!(sampled_warnings(&body).is_empty());
    assert!(deferred(&b).is_empty(), "the input is untouched");
    // A body with no edge cannot hold it: it is warned of as deferred, not as Sampled.
    let mut cx = plain.cx(&d);
    let mark = cx.scratch.owed_mark();
    let _ = cx.defer_at(Owed::FitWithin, None);
    let mut empty = scx_brep::Draft::new().finish(&d).unwrap().0;
    let w = settle(&mut empty, cx.scratch, mark);
    assert_eq!(
        w.iter().map(|w| w.kind).collect::<Vec<_>>(),
        vec![WarningKind::Deferred {
            owed: Owed::FitWithin
        }]
    );
}

/// Row PF2852 (fast mode): `op::deferred` lists one skipped proof per entity, so a deferral
/// noted on a face whose edges are listed already (here every use bound of the face owes a
/// deferred proof, as a face on deferred pcurves does) goes on an end of its edges, where it
/// is listed; once every edge and end of the face owes one it is not dropped but warned of.
#[test]
fn a_face_deferral_goes_where_op_deferred_lists_it() {
    use scx_brep::op::{PlainCx, deferred, settle};
    let d = doc();
    let (b, _) = produced(&built(), DEFERRED);
    let f = b.faces().next().unwrap().id();
    let note = |body: &mut Brep| {
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&d);
        let mark = cx.scratch.owed_mark();
        let _ = cx.defer_at(Owed::OffsetFit, Some(Entity::Face(f)));
        settle(body, cx.scratch, mark)
    };
    let mut body = b.clone();
    let w = note(&mut body);
    assert!(w.is_empty(), "{w:?}");
    let fit: Vec<Entity> = deferred(&body)
        .into_iter()
        .filter(|&(_, o)| o == Owed::OffsetFit)
        .map(|(e, _)| e)
        .collect();
    assert!(matches!(fit[..], [Entity::Vertex(_)]), "{fit:?}");
    // Note it again until the face's edges and ends are all taken: each note is listed
    // once, and the next one is warned of.
    let ends = b.vertices().count();
    let mut warned = Vec::new();
    for _ in 0..ends {
        warned = note(&mut body);
        if !warned.is_empty() {
            break;
        }
    }
    assert_eq!(
        warned.iter().map(|w| w.kind).collect::<Vec<_>>(),
        vec![WarningKind::Deferred {
            owed: Owed::OffsetFit
        }]
    );
}

/// Row PF3740 (the owner, 12-12: a sampled result is indicated, never rejected): a finished
/// operation's report names every Sampled record its body holds, built or carried, though the
/// operation reported none; a Sampled warning on an edge the body does not record Sampled (a
/// step's before the last, its ids renumbered) is dropped; other warnings are kept; and a retry
/// settled on a finished result (`Done::settle`) is warned of on the edge that records it.
#[test]
fn a_finished_operation_warns_of_every_sampled_record_its_body_holds() {
    use scx_brep::op::{Done, Report, Scratch, Warning};
    let b = built();
    let (s, rib) = produced(&b, RIB);
    let other = s
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| e != rib)
        .unwrap();
    let face = s.faces().next().unwrap().id();
    let stale = Warning {
        entity: Entity::Edge(other),
        kind: WarningKind::Sampled {
            owed: Owed::RailsCross,
        },
    };
    let kept = Warning {
        entity: Entity::Face(face),
        kind: WarningKind::CavityGone,
    };
    let report = Report::<()>::new(vec![stale, kept], Vec::new(), Vec::new(), 0);
    let changes = b.edit().finish(&doc()).unwrap().1;
    let done = Done::new(s.clone(), changes.clone(), report);
    let mut want = sampled_warnings(&s);
    want.push(kept);
    want.sort();
    assert_eq!(done.report.warnings, want);
    assert!(
        done.report
            .warnings
            .iter()
            .any(|w| w.entity == Entity::Edge(rib)),
        "{:?}",
        done.report.warnings
    );
    assert!(!done.report.warnings.contains(&stale));
    // a body with nothing Sampled: an empty report stays empty
    let clean = Done::new(b.clone(), changes.clone(), Report::<()>::empty(0));
    assert!(clean.report.is_clean());
    // a retry recorded on the finished result is warned of where it is recorded
    let mut done = clean;
    let mut scratch = Scratch::new();
    let mark = scratch.owed_mark();
    scratch.owe(Owed::PinRetry, None);
    done.settle(&mut scratch, mark);
    assert_eq!(done.report.warnings, sampled_warnings(&done.body));
    assert_eq!(
        done.report
            .warnings
            .iter()
            .map(|w| w.kind)
            .collect::<Vec<_>>(),
        vec![WarningKind::Sampled {
            owed: Owed::PinRetry
        }]
    );
}

const DECIDED: Basis = Basis::Decided {
    owed: Owed::MarchCert,
};

/// Row PF3475: a sampled decision's mark (`Basis::Decided`) on an edge and its face's uses is
/// never erased by a later note on them (`Brep::owe`, `owes()` counting Decided): a retry's
/// Sampled note joins under it, a deferral noted on the edge or its face goes elsewhere or is
/// warned of, and the body still lists the decision. A transform keeps it as well.
#[test]
fn a_decided_mark_is_kept_by_later_notes() {
    use scx_brep::op::{PlainCx, Scratch, decided, settle};
    let d = doc();
    let (s, e) = produced(&built(), DECIDED);
    let f = s.faces().next().unwrap().id();
    assert!(decided(&s).contains(&(Entity::Edge(e), Owed::MarchCert)));
    // a retry noted on the decided edge
    let mut scratch = Scratch::new();
    let mark = scratch.owed_mark();
    scratch.owe(Owed::PinRetry, Some(Entity::Edge(e)));
    let mut r = s.clone();
    let _ = settle(&mut r, &mut scratch, mark);
    assert_eq!(r.edge(e).unwrap().accuracy().unwrap().basis, DECIDED);
    // a deferral noted on the edge, and one on its face
    for at in [Entity::Edge(e), Entity::Face(f)] {
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&d);
        let mark = cx.scratch.owed_mark();
        let _ = cx.defer_at(Owed::FitWithin, Some(at));
        let mut body = s.clone();
        let _ = settle(&mut body, cx.scratch, mark);
        assert_eq!(
            body.edge(e).unwrap().accuracy().unwrap().basis,
            DECIDED,
            "{at:?}"
        );
        assert_eq!(decided(&body), decided(&s), "{at:?}");
    }
    let a = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap();
    let mut t = s.edit();
    t.transform(&a, &d).unwrap();
    let t = t.finish(&d).unwrap().0;
    assert_eq!(t.edge(e).unwrap().accuracy().unwrap().basis, DECIDED);
}

/// Row PF3475: `op::rewrite` writes a new record over a kept entity's without erasing a mark:
/// the new accuracy with the bases joined (Decided over Sampled over Deferred), the old record
/// kept where the new one is `None`, and the new one as it is where the old owes nothing.
#[test]
fn a_rewritten_record_keeps_its_mark() {
    use scx_brep::op::rewrite;
    let measured = |mm: f64| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    };
    for mark in [DECIDED, DEFERRED, RIB] {
        let mut slot = Some(rec(mark));
        rewrite(&mut slot, Some(measured(5.0e-6)));
        let r = slot.unwrap();
        assert_eq!((r.acc.length().mm(), r.basis), (5.0e-6, mark), "{mark:?}");
        let mut slot = Some(rec(mark));
        rewrite(&mut slot, None);
        assert_eq!(slot.map(|r| r.basis), Some(mark), "{mark:?}");
    }
    // a Sampled note over a decision keeps both; over a deferral of its own proof it is Sampled
    let rib = Some(rec(RIB));
    for (old, want) in [(DECIDED, DECIDED.join(RIB)), (DEFERRED, RIB)] {
        let mut slot = Some(rec(old));
        rewrite(&mut slot, rib.clone());
        assert_eq!(slot.map(|r| r.basis), Some(want));
    }
    for old in [None, Some(measured(1.0e-6))] {
        let mut slot = old;
        rewrite(&mut slot, Some(measured(5.0e-6)));
        assert_eq!(
            slot.as_deref().map(|r| (r.acc.length().mm(), r.basis)),
            Some((5.0e-6, Basis::Measured))
        );
        rewrite(&mut slot, None);
        assert!(slot.is_none(), "an unmarked record is cleared");
    }
}

/// Row PF3475: a merge carries the absorbed entity's mark onto the survivor
/// (`Draft::merge_vertex`, `Draft::merge_edge`), joined into its record, so a stitch, a delete
/// or a blend that merges two vertices or edges never erases one.
#[test]
fn a_merge_keeps_the_absorbed_mark() {
    use scx_brep::op::owing;
    let b = built();
    let mut vs = b.vertices().map(scx_brep::Vertex::id);
    let (v0, v1) = (vs.next().unwrap(), vs.next().unwrap());
    let mut es = b.edges().map(scx_brep::Edge::id);
    let (e0, e1) = (es.next().unwrap(), es.next().unwrap());
    let mut d = b.edit();
    let r = d.vertex_mut(v0).unwrap();
    r.accuracy = Some(owing(DECIDED, r.accuracy.as_deref()));
    let g = d.edge_mut(e0).unwrap();
    g.accuracy = Some(owing(DECIDED, g.accuracy.as_deref()));
    let g = d.edge_mut(e1).unwrap();
    g.accuracy = Some(rec(RIB));
    d.merge_vertex(v0, v1).unwrap();
    d.merge_edge(e0, e1).unwrap();
    let basis = |r: Option<&Recorded>| r.map(|r| r.basis);
    assert_eq!(basis(d.vertex(v1).unwrap().accuracy()), Some(DECIDED));
    // the survivor's own debt beside the absorbed one's (row PF7569)
    let e = d.edge(e1).unwrap().accuracy().unwrap().basis;
    assert!(e.debts().iter().eq([DECIDED, RIB]), "{e:?}");
}

/// Row PF7569: a record that owes several proofs states each: two Sampled ones and a decision
/// on an edge, a deferral on its use, each a warning or a deferral of the body on that edge; and
/// the readers of one owed proof are told the leading one, as before.
#[test]
fn every_debt_of_a_record_is_stated() {
    use scx_brep::op::{decided, decided_warnings, deferred, marked};
    let seam = Basis::Sampled {
        owed: Owed::TraceAtSeam,
    };
    let net = Basis::Deferred {
        owed: Owed::BlendNet,
    };
    let several = seam.join(net).join(DECIDED).join(RIB);
    assert_eq!(several.owes(), Some(Owed::MarchCert));
    assert_eq!((several.owed(), several.deferred()), (None, None));
    let (body, e) = produced(&built(), several);
    let on = |w: &scx_brep::op::Warning| (w.entity == Entity::Edge(e)).then_some(w.kind);
    let sampled = [Owed::RibTrace, Owed::TraceAtSeam].map(|owed| WarningKind::Sampled { owed });
    let decision = WarningKind::Decided {
        owed: Owed::MarchCert,
    };
    let got: Vec<_> = sampled_warnings(&body).iter().filter_map(on).collect();
    assert_eq!(got, sampled);
    let got: Vec<_> = decided_warnings(&body).iter().filter_map(on).collect();
    assert_eq!(got, [decision]);
    assert!(decided(&body).contains(&(Entity::Edge(e), Owed::MarchCert)));
    assert!(deferred(&body).contains(&(Entity::Edge(e), Owed::BlendNet)));
    let all: Vec<_> = marked(Vec::new(), &body).iter().filter_map(on).collect();
    for kind in sampled.into_iter().chain([decision]) {
        assert!(all.contains(&kind), "{kind:?}: {all:?}");
    }
    let hash = |basis| {
        produced(&built(), basis)
            .0
            .faces()
            .next()
            .unwrap()
            .content_hash()
    };
    assert_ne!(hash(several), hash(DECIDED), "a cache keys on every debt");
}

/// Row `PF4342`: a warning a step notes for its operation's report is taken by the operation
/// from its mark, in order, once; a refused route's warnings go with its other notes.
#[test]
fn a_noted_warning_is_taken_once_and_a_refused_route_drops_it() {
    use scx_brep::FaceId;
    use scx_brep::op::{Removal, Scratch, Warning};
    let gone = |f: u32| Warning {
        entity: Entity::Face(FaceId::from_raw(f)),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Collapsed,
        },
    };
    let mut scratch = Scratch::new();
    let op = scratch.owed_mark();
    scratch.note_warning(gone(1));
    // a route tried and refused: its warning goes with it
    let route = scratch.owed_mark();
    scratch.note_warning(gone(2));
    drop(scratch.take_owed(route));
    scratch.note_warning(gone(3));
    assert_eq!(scratch.take_warnings(op), vec![gone(1), gone(3)]);
    assert!(scratch.take_warnings(op).is_empty(), "taken once");
}

/// Reading records face by face must keep the same marks as following
/// each edge's fins, including a face with inner loops and four fins on an edge.
#[test]
fn the_body_lists_agree_with_the_individual_edges() {
    use scx_brep::op::{Marks, Warning, decided, deferred};

    for kind in [Kind::Holed, Kind::Checker, Kind::Cylinder] {
        let b = generate(kind, 3, 3)
            .unwrap()
            .draft
            .finish(&doc())
            .unwrap()
            .0;
        let mut d = b.edit();
        let other = Basis::Sampled {
            owed: Owed::PinRetry,
        };
        let mut marks = [DEFERRED, RIB, DECIDED, other, Basis::Measured]
            .into_iter()
            .cycle();
        for f in b.faces() {
            for u in d
                .face_mut(f.id())
                .unwrap()
                .loops
                .iter_mut()
                .flat_map(|l| &mut l.uses)
            {
                u.bound = marks.next().map(rec);
            }
        }
        for e in b.edges().step_by(2) {
            d.edge_mut(e.id()).unwrap().accuracy = Some(rec(RIB));
        }
        let body = d.finish(&doc()).unwrap().0;
        let mut samples = Vec::new();
        let mut decisions = Vec::new();
        let mut deferrals = Vec::new();
        for edge in body.edges() {
            let Marks(owes) = Marks::of_edge(edge);
            let entity = Entity::Edge(edge.id());
            samples.extend(owes.sampled().map(|owed| Warning {
                entity,
                kind: WarningKind::Sampled { owed },
            }));
            deferrals.extend(owes.deferred().map(|owed| (entity, owed)));
            decisions.extend(owes.decided().map(|owed| (entity, owed)));
        }
        assert_eq!(sampled_warnings(&body), samples);
        assert_eq!(deferred(&body), deferrals);
        assert_eq!(decided(&body), decisions);
    }
}

/// The entities a note on face `f` of `b` may be settled on: its edges and their ends.
fn holders(b: &Brep, f: scx_brep::FaceId) -> Vec<Entity> {
    let mut on = Vec::new();
    for l in b.face(f).unwrap().loops() {
        for u in l.uses() {
            let e = u.edge();
            on.extend([
                Entity::Edge(e.id()),
                Entity::Vertex(e.start().id()),
                Entity::Vertex(e.end().id()),
            ]);
        }
    }
    on.sort();
    on.dedup();
    on
}

/// Row PF4462 (t2's settlement probes): a retry's Sampled note never erases a skipped proof.
/// (a) Two faces share an edge, the first of one's loops: a deferral settled on that edge for
/// the other face, then on the first face a retry and a deferral of its own. (b) On one face a
/// deferred sweep, a retry, a deferred fit, then a whole-body sampled note. Each obligation is
/// settled on an entity of its own, among its face's edges and their ends, and listed: the
/// deferrals by `op::deferred`, the Sampled notes by the warnings or the body's notes.
#[test]
fn a_retry_never_erases_a_skipped_proof() {
    use scx_brep::op::{PlainCx, deferred, settle};
    let d = doc();
    let b = built();
    let listed = |body: &Brep, owed: Owed| -> Vec<Entity> {
        deferred(body)
            .into_iter()
            .chain(
                sampled_warnings(body)
                    .into_iter()
                    .filter_map(|w| match w.kind {
                        WarningKind::Sampled { owed } => Some((w.entity, owed)),
                        _ => None,
                    }),
            )
            .filter(|&(_, o)| o == owed)
            .map(|(e, _)| e)
            .collect()
    };
    // (a) the first face whose first loop starts on an edge shared with another face
    let (g, s, f) = b
        .faces()
        .find_map(|g| {
            let s = g.loops().next()?.uses().next()?.edge();
            let f = s.fins().find(|fin| fin.face != g.id())?.face;
            Some((g.id(), s.id(), f))
        })
        .unwrap();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&d);
    let mark = cx.scratch.owed_mark();
    let _ = cx.defer_at(Owed::OffsetFit, Some(Entity::Edge(s)));
    cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(g)));
    let _ = cx.defer_at(Owed::OffsetFit, Some(Entity::Face(g)));
    let mut body = b.clone();
    let _ = settle(&mut body, cx.scratch, mark);
    let fits = listed(&body, Owed::OffsetFit);
    assert_eq!(fits.len(), 2, "both fits owed: {fits:?}");
    assert!(
        fits.contains(&Entity::Edge(s)),
        "f's on the shared edge: {fits:?}"
    );
    assert!(holders(&body, f).contains(&Entity::Edge(s)));
    let retry = listed(&body, Owed::PinRetry);
    assert_eq!(retry.len(), 1, "{retry:?}");
    assert!(
        !fits.contains(&retry[0]),
        "the retry on an entity of its own"
    );
    let on_g = holders(&body, g);
    assert!(fits.iter().chain(&retry).all(|e| on_g.contains(e)));
    // (b) a sweep, a retry, a fit, then the whole body's note
    let mut cx = plain.cx(&d);
    let mark = cx.scratch.owed_mark();
    let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Face(g)));
    cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(g)));
    let _ = cx.defer_at(Owed::OffsetFit, Some(Entity::Face(g)));
    cx.scratch.owe(Owed::CreaseStations, None);
    let mut body = b.clone();
    let w = settle(&mut body, cx.scratch, mark);
    let sweep = listed(&body, Owed::ThickenSweep);
    let fit = listed(&body, Owed::OffsetFit);
    let retry = listed(&body, Owed::PinRetry);
    assert_eq!((sweep.len(), fit.len(), retry.len()), (1, 1, 1), "{w:?}");
    let on_g = holders(&body, g);
    for e in [sweep[0], fit[0], retry[0]] {
        assert!(on_g.contains(&e), "{e:?} on the face");
    }
    assert!(sweep[0] != fit[0] && sweep[0] != retry[0] && fit[0] != retry[0]);
    // the whole body's note is shown on a record or warned of, and kept at body level
    assert!(
        !listed(&body, Owed::CreaseStations).is_empty()
            || w.iter().any(|w| w.kind
                == WarningKind::Sampled {
                    owed: Owed::CreaseStations
                }),
        "{w:?}"
    );
    assert!(
        body.noted()
            .iter()
            .any(|n| n.owes() == Some(Owed::CreaseStations))
    );
}
