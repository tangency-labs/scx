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
/// transform as Deferred, and a retry's Sampled note on it wins (Sampled over Deferred).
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
    // A retry noted on the deferred edge records it Sampled.
    let mut scratch = Scratch::new();
    let mark = scratch.owed_mark();
    scratch.owe(Owed::PinRetry, Some(Entity::Edge(e)));
    let mut r = s.clone();
    let _ = settle(&mut r, &mut scratch, mark);
    assert_eq!(
        r.edge(e).unwrap().accuracy().unwrap().basis,
        Basis::Sampled {
            owed: Owed::PinRetry
        }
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
