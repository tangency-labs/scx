// Written for solidcorex. Apache-2.0.
//! Notes of an operation run inside another (row PF3476, research 105 R8): the sampled
//! decisions and retries an inner operation settled on its own result reach the outer
//! operation's result exactly once, whatever the outer one did with the inner result: kept it
//! (the note stays on its entity), rebuilt the entity, built afresh or set the inner result
//! aside (the note is the body's, [`Brep::noted`], warned of on the outside region). A body's
//! notes go on with every draft of it and with [`Draft::carry`]; a route dropped with
//! [`Scratch::take_owed`] takes its nested notes with it, and one operation's notes never
//! reach the next one's result through the scratch.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{
    Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind, decided, marked, note_owed,
    settle,
};
use scx_brep::{Brep, Document, Draft, Entity, RegionId};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, DecisionSite, Owed};
use scx_testkit::bodies::{Kind, generate};

const DECIDED: Basis = Basis::Decided {
    owed: Owed::MarchCert,
};
const RETRY: Basis = Basis::Sampled {
    owed: Owed::PinRetry,
};
const OUTSIDE: Entity = Entity::Region(RegionId::OUTSIDE);

fn body(kind: Kind) -> Brep {
    generate(kind, 3, 3)
        .unwrap()
        .draft
        .finish(&Document::default())
        .unwrap()
        .0
}

/// An inner operation on `b`: a decision site whose sampled arm runs under Sample, settled on
/// its result's first edge, and a pin retry on its second, as an operation settles its notes.
fn inner(b: &Brep, cx: &mut Cx<'_>) -> Brep {
    inner_at(b, cx, 1)
}

/// [`inner`] with the retry on the edge `retry_at` (0: the decision's).
fn inner_at(b: &Brep, cx: &mut Cx<'_>, retry_at: usize) -> Brep {
    let mark = cx.scratch.owed_mark();
    let edge = |i: usize| Entity::Edge(b.edges().nth(i).unwrap().id());
    let e = edge(0);
    let d = cx
        .fork_decision(
            DecisionSite::MarchCert,
            (),
            |_, ()| Ok::<_, ()>(()),
            |_, l, ()| Ok(l.unproved(())),
        )
        .unwrap();
    cx.settle(d, Some(e));
    cx.scratch.owe(Owed::PinRetry, Some(edge(retry_at)));
    let mut out = b.clone();
    let _ = settle(&mut out, cx.scratch, mark);
    out
}

/// Runs `outer` under Sample as the outermost operation, settling its notes on what it
/// returns, and gives the result with its warnings as an operation's report gives them.
fn run(outer: impl FnOnce(&mut Cx<'_>) -> Brep) -> (Brep, Vec<Warning>) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let stop = Stop::default();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    let mut out = outer(&mut cx);
    let warnings = settle(&mut out, cx.scratch, mark);
    (out, warnings)
}

/// The Sampled and Decided warnings of `w`, with their entities.
fn marks(w: &[Warning]) -> Vec<(Entity, WarningKind)> {
    w.iter()
        .filter(|w| {
            matches!(
                w.kind,
                WarningKind::Sampled { .. } | WarningKind::Decided { .. }
            )
        })
        .map(|w| (w.entity, w.kind))
        .collect()
}

fn kinds(w: &[Warning]) -> Vec<WarningKind> {
    let mut k: Vec<_> = marks(w).into_iter().map(|(_, k)| k).collect();
    k.sort();
    k
}

const BOTH: [WarningKind; 2] = [
    WarningKind::Sampled {
        owed: Owed::PinRetry,
    },
    WarningKind::Decided {
        owed: Owed::MarchCert,
    },
];

fn both() -> Vec<WarningKind> {
    let mut k = BOTH.to_vec();
    k.sort();
    k
}

/// The outer operation keeps the inner result as it is: each note stays on its edge and is
/// warned of there, once, and not again at body level.
#[test]
fn a_kept_entity_carries_its_notes_once() {
    let (out, w) = run(|cx| {
        let b = inner(&body(Kind::Cylinder), cx);
        b.edit().finish(cx.doc).unwrap().0
    });
    assert_eq!(out.noted(), [DECIDED, RETRY]);
    assert_eq!(kinds(&w), both());
    assert!(marks(&w).iter().all(|(e, _)| matches!(e, Entity::Edge(_))));
    assert_eq!(decided(&out).len(), 1);
}

/// A retry noted on an edge that records a decision already: the edge keeps one owed proof
/// (the decision), and the retry, which no record could take, is the body's and warned of
/// on the outside region. Before row PF3476 it was dropped.
#[test]
fn a_retry_no_record_can_take_is_the_body_s() {
    let (out, w) = run(|cx| inner_at(&body(Kind::Cylinder), cx, 0));
    assert_eq!(out.noted(), [DECIDED, RETRY]);
    let e = Entity::Edge(out.edges().next().unwrap().id());
    assert_eq!(marks(&w), [(OUTSIDE, BOTH[0]), (e, BOTH[1])]);
}

/// The outer operation rebuilds the marked edge (its record written afresh, as a rebuild
/// writes it): the notes are the body's still and warned of once each on the outside
/// region. Before row PF3476 the result carried neither.
#[test]
fn a_rebuilt_entity_leaves_its_notes_on_the_body() {
    let (out, w) = run(|cx| {
        let b = inner(&body(Kind::Cylinder), cx);
        let mut d = b.edit();
        for e in b.edges().take(2).map(scx_brep::Edge::id) {
            d.edge_mut(e).unwrap().accuracy = None;
        }
        d.finish(cx.doc).unwrap().0
    });
    assert!(decided(&out).is_empty(), "no entity shows the decision");
    assert_eq!(out.noted(), [DECIDED, RETRY]);
    assert_eq!(
        marks(&w),
        BOTH.iter().map(|&k| (OUTSIDE, k)).collect::<Vec<_>>()
    );
    // the result's warnings are read off the body: reading them again changes nothing
    assert_eq!(marked(w.clone(), &out), w);
}

/// Row PF1992: a pass notes debts on a face, and a later pass takes the face away before the
/// notes are settled. They are the body's, warned of once each on the outside region: no edge
/// left has to do with them. Before, each went on the first edge that owed nothing. A deferral,
/// which the body's own notes do not hold, is warned of there too.
#[test]
fn a_note_on_a_face_a_later_pass_took_is_on_no_edge() {
    let deferred = Owed::RibTrace;
    let (out, w) = run(|cx| {
        let first = body(Kind::Block);
        let taken = first.faces().last().unwrap().id();
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(taken)));
        cx.defer_at(deferred, Some(Entity::Face(taken)));
        let later = body(Kind::Cylinder);
        assert!(later.face(taken).is_none());
        later
    });
    assert!(out.edges().all(|e| e.accuracy().is_none()));
    assert!(out.vertices().all(|v| v.accuracy().is_none()));
    assert_eq!(out.noted(), [RETRY]);
    assert_eq!(marks(&w), [(OUTSIDE, BOTH[0])]);
    assert!(
        w.contains(&Warning {
            entity: OUTSIDE,
            kind: WarningKind::Deferred { owed: deferred }
        }),
        "{w:?}"
    );
}

/// The outer operation builds its result afresh from another body, or sets the inner
/// result aside: its own settle adds the notes the inner one settled since its mark.
#[test]
fn a_result_built_afresh_keeps_the_inner_notes() {
    let (out, w) = run(|cx| {
        let _set_aside = inner(&body(Kind::Cylinder), cx);
        body(Kind::Block)
    });
    assert_eq!(out.noted(), [DECIDED, RETRY]);
    assert_eq!(kinds(&w), both());
    assert!(marks(&w).iter().all(|&(e, _)| e == OUTSIDE));
}

/// A result built afresh that carries the inner body ([`Draft::carry`], as a Boolean carries
/// its tool) holds its notes too, each once, with the removed features.
#[test]
fn carry_takes_a_body_s_notes_once() {
    let (inner_body, _) = run(|cx| inner(&body(Kind::Cylinder), cx));
    let mut d = Draft::new();
    d.carry(&inner_body);
    d.carry(&inner_body);
    assert_eq!(d.noted(), [DECIDED, RETRY]);
    // only Sampled and Decided are body-level notes
    d.note(Basis::Deferred {
        owed: Owed::MarchCert,
    });
    d.note(Basis::Measured);
    assert_eq!(d.noted(), [DECIDED, RETRY]);
}

/// Two inner operations noting the same site and retry: the outer result notes each once and
/// warns of each once.
#[test]
fn the_same_note_twice_is_one_note() {
    let (out, w) = run(|cx| {
        let a = inner(&body(Kind::Cylinder), cx);
        let _b = inner(&a, cx);
        body(Kind::Block)
    });
    assert_eq!(out.noted(), [DECIDED, RETRY]);
    assert_eq!(kinds(&w), both());
}

/// A route dropped with its notes ([`Scratch::take_owed`]) drops what nested operations
/// settled inside it too; and an operation's notes never reach the next operation's result
/// through the scratch they share.
#[test]
fn a_dropped_route_and_the_next_operation_take_no_notes() {
    let (out, w) = run(|cx| {
        let mark = cx.scratch.owed_mark();
        let _refused = inner(&body(Kind::Cylinder), cx);
        drop(cx.scratch.take_owed(mark));
        body(Kind::Block)
    });
    assert!(out.noted().is_empty() && marks(&w).is_empty());
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let stop = Stop::default();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let first = inner(&body(Kind::Cylinder), &mut cx);
    assert_eq!(first.noted(), [DECIDED, RETRY]);
    let mark = cx.scratch.owed_mark();
    let mut next = body(Kind::Block);
    assert!(settle(&mut next, cx.scratch, mark).is_empty());
    assert!(next.noted().is_empty());
}

/// Under Prove the inner decision takes its Prove arm and only the retry is noted.
#[test]
fn under_prove_only_the_retry_is_noted() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::default();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    let _set_aside = inner(&body(Kind::Cylinder), &mut cx);
    let mut out = body(Kind::Block);
    let w = settle(&mut out, cx.scratch, mark);
    assert_eq!(out.noted(), [RETRY]);
    assert_eq!(
        marks(&w),
        [(
            OUTSIDE,
            WarningKind::Sampled {
                owed: Owed::PinRetry
            }
        )]
    );
}

/// Bodies joined into one ([`scx_brep::compound`], as a sheet-metal fold or a weld joins its
/// pieces): the notes of every body are the compound's, the first's and the later ones'.
#[test]
fn a_compound_keeps_every_body_s_notes() {
    let (noted, _) = run(|cx| inner(&body(Kind::Cylinder), cx));
    let plain = body(Kind::Block);
    let mut d = plain.edit();
    let away = scx_num::math::Affine::translation(scx_num::vector3d::Vec3::new(100.0, 0.0, 0.0));
    d.transform(&away, &Document::default()).unwrap();
    let far = d.finish(&Document::default()).unwrap().0;
    let (joined, _) = scx_brep::compound(&[&far, &noted], &Document::default()).unwrap();
    assert_eq!(joined.noted(), [DECIDED, RETRY]);
    assert_eq!(kinds(&marked(Vec::new(), &joined)), both());
}

/// An operation whose result reads a body it neither builds on nor takes as an operand (the
/// body its tools were placed from) takes that body's notes ([`scx_brep::op::Done::note_all`])
/// and warns of them once, at body level; a second time adds nothing.
#[test]
fn a_body_read_for_the_tools_gives_its_notes() {
    let (read, _) = run(|cx| inner(&body(Kind::Cylinder), cx));
    let b = body(Kind::Block);
    let mut done = scx_brep::op::Done::new(
        b.clone(),
        scx_brep::Changes::made(&b),
        scx_brep::op::Report::<()>::empty(0),
    );
    done.note_all(&read);
    done.note_all(&read);
    assert_eq!(done.body.noted(), [DECIDED, RETRY]);
    let w = marks(&done.report.warnings);
    assert_eq!(w, [(OUTSIDE, BOTH[0]), (OUTSIDE, BOTH[1])]);
}

/// Row PF5491: a maker's notes of the whole body ([`note_owed`]) are kept at body level and
/// recorded on no edge, so the operations run on the body after read every edge as before (a
/// fitted edge is one recording an accuracy); they are warned of on the outside region, and an
/// operation run on the result notes them once more. A note on an edge is recorded there as
/// [`settle`] records it.
#[test]
fn a_makers_whole_body_note_is_on_no_edge() {
    let b = body(Kind::Block);
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let records = |b: &Brep| -> Vec<_> { b.edges().map(|e| e.accuracy().copied()).collect() };
    let before = records(&b);
    let mark = cx.scratch.owed_mark();
    cx.scratch.owe(Owed::PinRetry, None);
    let mut made = b.clone();
    let left = note_owed(&mut made, cx.scratch, mark).unwrap();
    assert!(left.is_empty(), "{left:?}");
    assert_eq!(made.noted(), [RETRY]);
    assert_eq!(
        records(&made),
        before,
        "no edge records the whole body's note"
    );
    let warned = marked(Vec::new(), &made);
    assert_eq!(
        warned,
        [Warning {
            entity: OUTSIDE,
            kind: WarningKind::Sampled {
                owed: Owed::PinRetry
            },
        }]
    );
    // a note on an edge is that edge's
    let e = made.edges().next().unwrap().id();
    let mark = cx.scratch.owed_mark();
    cx.scratch.owe(Owed::PinRetry, Some(Entity::Edge(e)));
    let _ = note_owed(&mut made, cx.scratch, mark).unwrap();
    assert_eq!(
        made.edge(e).unwrap().accuracy().map(|r| r.basis),
        Some(RETRY)
    );
}
