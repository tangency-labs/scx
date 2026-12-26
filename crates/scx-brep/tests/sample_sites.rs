// Written for solidcorex. Apache-2.0.
//! The sample-site plumbing in the body layer (research 105 rev 2, row PF3301): a constructed
//! decision site of [`DecisionSite::MarchCert`] (its real march fork is PF3302's) whose sampled
//! arm, under `Proofs::Sample` only, leaves a `Basis::Decided` mark on the operation's result
//! whatever its value, side effects or refusal then do (note on run, R1): leaked through a
//! `map` capture (H1), written into the context and dropped (H2), refused and caught (H3).
//! A Cx-less fork's refusal is wrapped and noted by `settle_err` (R3); a memo entry filled in
//! a sampled arm is read only under Sample and marks the reader's result; a transform keeps the
//! mark (R6). Under Prove and Defer nothing is noted. A decision joined over a deferred proof
//! never erases it (row PF4462).

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::ignored_unit_patterns
)]

use scx_brep::op::{
    Cx, Memo, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind, decided, decided_warnings,
    deferred, settle,
};
use scx_brep::{Brep, Document, Entity, RegionId};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, DecisionSite, MarkSampled, Owed, Recorded, Site};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};
use std::sync::Arc;

const SITE: DecisionSite = DecisionSite::MarchCert;
const DECIDED: Basis = Basis::Decided {
    owed: Owed::MarchCert,
};

fn built() -> Brep {
    generate(Kind::Cylinder, 3, 3)
        .unwrap()
        .draft
        .finish(&Document::default())
        .unwrap()
        .0
}

/// Runs `op` as an operation under `proofs` and settles its notes on a copy of `body`: the
/// body as the operation returns it.
fn run(body: &Brep, proofs: Proofs, op: impl FnOnce(&mut Cx<'_>)) -> Brep {
    run_warned(body, proofs, op).0
}

/// [`run`], with the warnings the settling gives.
fn run_warned(body: &Brep, proofs: Proofs, op: impl FnOnce(&mut Cx<'_>)) -> (Brep, Vec<Warning>) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let stop = Stop::default();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    op(&mut cx);
    let mut out = body.clone();
    let warned = settle(&mut out, cx.scratch, mark);
    (out, warned)
}

/// The site's twin (research 105 §6.1, named in `Owed::MarchCert`'s doc): the Prove arm under
/// Prove and Defer, unmarked; the sampled arm under Sample only, its mark on the entity it was
/// settled at, listed by `op::decided` and warned of.
#[test]
fn a_decision_fork_marks_its_result() {
    let b = built();
    let e = b.edges().next().unwrap().id();
    for (proofs, sampled) in [
        (Proofs::Prove, false),
        (Proofs::Defer, false),
        (Proofs::Sample, true),
    ] {
        let mut took = None;
        let out = run(&b, proofs, |cx| {
            let d = cx
                .fork_decision(
                    SITE,
                    3_u32,
                    |_, n| Ok::<_, ()>(n),
                    |_, lic, n| Ok(lic.unproved(n + 1)),
                )
                .unwrap();
            assert_eq!(d.is_sampled(), sampled, "{proofs:?}");
            took = Some(cx.settle(d, Some(Entity::Edge(e))));
        });
        assert_eq!(took, Some(if sampled { 4 } else { 3 }));
        let want = if sampled {
            vec![(Entity::Edge(e), Owed::MarchCert)]
        } else {
            Vec::new()
        };
        assert_eq!(decided(&out), want, "{proofs:?}");
        assert_eq!(
            decided_warnings(&out)
                .iter()
                .map(|w| w.kind)
                .collect::<Vec<_>>(),
            if sampled {
                vec![WarningKind::Decided {
                    owed: Owed::MarchCert,
                }]
            } else {
                Vec::new()
            }
        );
        if sampled {
            assert_eq!(out.edge(e).unwrap().accuracy().unwrap().basis, DECIDED);
        } else {
            assert!(
                out.edge(e).unwrap().accuracy().is_none(),
                "Prove writes nothing"
            );
        }
    }
}

/// R1, review H1-H3: a sampled arm whose value leaks through a `map` capture and is dropped,
/// that writes into the context and is dropped, or that refuses and is caught, still leaves
/// its mark on the result, at body level; a pending decision placed on two entities marks
/// both.
#[test]
#[allow(clippy::let_underscore_must_use)]
fn a_sampled_arm_marks_the_result_whatever_its_value_does() {
    let b = built();
    let marked = |out: &Brep| decided(out).iter().any(|&(_, o)| o == Owed::MarchCert);
    // H1: the value leaks through a map capture, the decision is dropped unsettled
    let out = run(&b, Proofs::Sample, |cx| {
        let mut leaked = 0;
        let d = cx
            .fork_decision(
                SITE,
                5_u32,
                |_, n| Ok::<_, ()>(n),
                |_, l, n| Ok(l.unproved(n)),
            )
            .unwrap();
        let _ = d.map(|n| leaked = n);
        assert_eq!(leaked, 5);
    });
    assert!(marked(&out), "H1");
    // H2: the arm writes into the context; its value is thrown away
    let out = run(&b, Proofs::Sample, |cx| {
        let _ = cx.fork_decision(
            SITE,
            (),
            |_, ()| Ok::<_, ()>(()),
            |cx, l, ()| {
                cx.scratch.note_charged(9);
                Ok(l.unproved(()))
            },
        );
        assert_eq!(cx.scratch.charged(), 9);
    });
    assert!(marked(&out), "H2");
    // H3: the arm refuses, the caller catches it and takes another route
    let out = run(&b, Proofs::Sample, |cx| {
        let r = cx.fork_decision(SITE, (), |_, ()| Ok(1), |_, _, ()| Err("no"));
        assert!(r.is_err());
    });
    assert!(marked(&out), "H3");
    // the same three under Prove leave nothing
    let out = run(&b, Proofs::Prove, |cx| {
        let _ = cx.fork_decision(
            SITE,
            (),
            |_, ()| Ok::<_, ()>(()),
            |_, l, ()| Ok(l.unproved(())),
        );
        let _ = cx.fork_decision(SITE, (), |_, ()| Ok(1), |_, _, ()| Err("no"));
    });
    assert!(decided(&out).is_empty());
    // a pending decision placed on each entity it made
    let mut edges = b.edges().map(scx_brep::Edge::id);
    let (e1, e2) = (edges.next().unwrap(), edges.next().unwrap());
    let out = run(&b, Proofs::Sample, |cx| {
        let d = cx
            .fork_decision(
                SITE,
                (),
                |_, ()| Ok::<_, ()>(()),
                |_, l, ()| Ok(l.unproved(())),
            )
            .unwrap();
        let ((), pending) = cx.settle_pending(d);
        assert!(pending.is_sampled());
        cx.place(&pending, Entity::Edge(e1));
        cx.place(&pending, Entity::Edge(e2));
    });
    for e in [e1, e2] {
        assert_eq!(out.edge(e).unwrap().accuracy().unwrap().basis, DECIDED);
    }
}

#[derive(Debug, PartialEq)]
enum LayerError {
    Unresolved,
    Sampled { site: Site, inner: Box<Self> },
}

impl MarkSampled for LayerError {
    fn sampled(site: Site, inner: Self) -> Self {
        Self::Sampled {
            site,
            inner: Box::new(inner),
        }
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        match self {
            Self::Sampled { site, inner } => Ok((site, *inner)),
            e @ Self::Unresolved => Err(e),
        }
    }
}

/// R2/R3: a Cx-less layer forks at its entry; a sampled refusal comes out wrapped, so a catch
/// of `Unresolved` in the layer does not take it, and the first context holder's `settle_err`
/// notes the mark at body level and goes on with the inner refusal. A Cx-less sampled value
/// is noted where it is settled.
#[test]
fn a_cx_less_sampled_refusal_is_noted_where_it_reaches_a_context() {
    let b = built();
    let layer = |proofs: Proofs| {
        proofs.fork_decision(
            SITE,
            &mut (),
            (),
            |_, ()| Err::<u8, _>(LayerError::Unresolved),
            |_, _, ()| Err(LayerError::Unresolved),
        )
    };
    let out = run(&b, Proofs::Sample, |cx| {
        let e = layer(cx.settings.proofs).unwrap_err();
        assert!(
            !matches!(e, LayerError::Unresolved),
            "not taken for a Prove refusal"
        );
        assert_eq!(cx.settle_err(e), LayerError::Unresolved);
    });
    assert_eq!(decided(&out).len(), 1);
    let out = run(&b, Proofs::Prove, |cx| {
        let e = layer(cx.settings.proofs).unwrap_err();
        assert_eq!(cx.settle_err(e), LayerError::Unresolved);
    });
    assert!(decided(&out).is_empty());
    let v = b.vertices().next().unwrap().id();
    let out = run(&b, Proofs::Sample, |cx| {
        let d = Proofs::Sample
            .fork_decision(
                SITE,
                &mut (),
                (),
                |_, ()| Ok::<_, LayerError>(0),
                |_, l, ()| Ok(l.unproved(1)),
            )
            .unwrap();
        assert_eq!(cx.settle(d, Some(Entity::Vertex(v))), 1);
    });
    assert_eq!(decided(&out), [(Entity::Vertex(v), Owed::MarchCert)]);
}

/// Research 105 §5.0: an entry filled while a sampled arm ran is tagged decided; a Prove or
/// Defer lookup never reads it, a Sample lookup does, and its reader's result is marked.
#[test]
fn a_decided_memo_entry_is_read_only_under_sample_and_marks_its_reader() {
    let b = built();
    let doc = Document::default();
    let sample = Settings::new().with_proofs(Proofs::Sample);
    let stop = Stop::default();
    let mut scratch = Scratch::new();
    {
        let mut cx = Cx::new(&doc, &sample, &mut scratch, &stop, &NoTrace);
        let Memo::Miss(m) = cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Sample) else {
            panic!("an empty scratch misses");
        };
        let d = cx
            .fork_decision(
                SITE,
                (),
                |_, ()| Ok::<_, ()>(7),
                |_, l, ()| Ok(l.unproved(8)),
            )
            .unwrap();
        let v = cx.settle(d, None);
        m.keep(cx.scratch, v, 1);
    }
    for proofs in [Proofs::Prove, Proofs::Defer] {
        assert!(matches!(
            scratch.memo_under::<u8, u64>(1, 1, proofs),
            Memo::Miss(_)
        ));
    }
    let mark = scratch.owed_mark();
    let Memo::Hit(h) = scratch.memo_under::<u8, u64>(1, 1, Proofs::Sample) else {
        panic!("a Sample lookup reads it");
    };
    assert_eq!(h.charge(|_| Ok::<_, ()>(())), Ok(8));
    let mut out = b.clone();
    let _ = settle(&mut out, &mut scratch, mark);
    assert_eq!(decided(&out).len(), 1, "the reader's result is marked");
}

/// Row PF3782: an operation resting on evidence a layer without a context decided
/// ([`Cx::rest_pending`]) keeps a memo entry filled after it as decided, and its mark goes on
/// the entity made later and no other. A kind that is no decision site's is the body's debt.
#[test]
fn a_pending_rest_marks_the_memo_and_the_entity_made_later() {
    let b = built();
    let e = b.edges().nth(1).unwrap().id();
    let out = run(&b, Proofs::Sample, |cx| {
        let Memo::Miss(m) = cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Sample) else {
            panic!("an empty scratch misses");
        };
        let pending = cx.rest_pending(DECIDED.owes().unwrap());
        assert!(pending.is_sampled());
        m.keep(cx.scratch, 7, 1);
        assert!(matches!(
            cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Defer),
            Memo::Miss(_)
        ));
        cx.place(&pending, Entity::Edge(e));
    });
    let site = DECIDED.owes().unwrap();
    assert_eq!(decided(&out), [(Entity::Edge(e), site)]);
    let out = run(&b, Proofs::Sample, |cx| {
        assert!(!cx.rest_pending(Owed::PinRetry).is_sampled());
    });
    assert!(decided(&out).is_empty());
    assert!(out.noted().contains(&Basis::Sampled {
        owed: Owed::PinRetry
    }));
}

/// R6: a transform keeps a Decided record (`owes()` counts it).
#[test]
fn a_transform_keeps_the_mark() {
    let b = built();
    let e = b.edges().next().unwrap().id();
    let out = run(&b, Proofs::Sample, |cx| {
        let d = cx
            .fork_decision(
                SITE,
                (),
                |_, ()| Ok::<_, ()>(()),
                |_, l, ()| Ok(l.unproved(())),
            )
            .unwrap();
        cx.settle(d, Some(Entity::Edge(e)));
    });
    for a in [
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.2, 0.3, 1.0), 0.7).unwrap(),
        Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap(),
    ] {
        let mut d = out.edit();
        d.transform(&a, &Document::default()).unwrap();
        let t = d.finish(&Document::default()).unwrap().0;
        assert_eq!(t.edge(e).unwrap().accuracy().unwrap().basis, DECIDED);
    }
}

/// Row PF5119: a decision settled at body level goes on an edge owing nothing whose record is
/// not an importer's statement, before the first such edge whose record is: joined over a
/// `Stated` record the mark would erase it, and the check's `LooseEdge` test would read an
/// imported edge's own record (its curve ending off its vertex within it) as a raise of the
/// construction's (`pin_tests` #17595, an imported edge off its face, intersected under Sample).
/// Where every edge owing nothing is stated, the decision still goes on the first of them.
#[test]
fn a_body_level_decision_leaves_an_imported_record_stated() {
    use std::sync::Arc;

    use scx_num::cert::Recorded;
    use scx_num::units::{Accuracy, Length};
    let stated = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(4e-4)).unwrap(),
        basis: Basis::Stated,
    });
    let finish = |all: bool| {
        let mut d = generate(Kind::Cylinder, 3, 3).unwrap().draft;
        let ids: Vec<_> = d.edges().map(scx_brep::Edge::id).collect();
        let n = if all { ids.len() } else { 1 };
        for &e in ids.iter().take(n) {
            d.edge_mut(e).unwrap().accuracy = Some(Arc::clone(&stated));
        }
        (d.finish(&Document::default()).unwrap().0, ids)
    };
    let decide = |cx: &mut Cx<'_>| {
        let d = cx
            .fork_decision(
                SITE,
                (),
                |_, ()| Ok::<_, ()>(()),
                |_, l, ()| Ok(l.unproved(())),
            )
            .unwrap();
        cx.settle(d, None);
    };
    let (b, ids) = finish(false);
    let out = run(&b, Proofs::Sample, decide);
    let first = out.edge(ids[0]).unwrap().accuracy().unwrap();
    assert_eq!(
        first.basis,
        Basis::Stated,
        "the imported record stays stated"
    );
    assert_eq!(decided(&out).len(), 1);
    assert_ne!(decided(&out)[0].0, Entity::Edge(ids[0]));
    let (b, ids) = finish(true);
    let out = run(&b, Proofs::Sample, decide);
    assert_eq!(decided(&out), vec![(Entity::Edge(ids[0]), Owed::MarchCert)]);
}

/// The site's sampled decision, settled at `at`.
fn decide(cx: &mut Cx<'_>, at: Entity) {
    let d = cx
        .fork_decision(
            SITE,
            3_u32,
            |_, n| Ok::<_, ()>(n),
            |_, lic, n| Ok(lic.unproved(n + 1)),
        )
        .unwrap();
    assert_eq!(cx.settle(d, Some(at)), 4);
}

/// Row PF4462 (t2's settlement probes on this cylinder): a sampled decision goes on its entity
/// whatever that owes, and a deferred proof it is joined over is placed again (on a free end
/// of the edge, or on an edge meeting the vertex), never erased. The decided entity itself owes
/// the skipped proof too (row PF7569), so it is stated there and again where it was placed,
/// until row PF7749 takes the second out; where every slot is taken it is stated there alone. A
/// deferral settled on a vertex that owes a retry goes on an edge meeting it, or is warned of.
#[test]
fn a_decision_never_erases_a_deferred_proof() {
    let b = built();
    let edge = b.edges().find(|e| e.start().id() != e.end().id()).unwrap();
    let (e, v, w) = (edge.id(), edge.start().id(), edge.end().id());
    let meeting: Vec<Entity> = b
        .edges()
        .filter(|x| x.start().id() == v || x.end().id() == v)
        .map(|x| Entity::Edge(x.id()))
        .collect();
    let sweep = |at: Entity| vec![(at, Owed::ThickenSweep)];
    let lost = Warning {
        entity: Entity::Region(RegionId::OUTSIDE),
        kind: WarningKind::Deferred {
            owed: Owed::ThickenSweep,
        },
    };
    let decision = |at: Entity| vec![(at, Owed::MarchCert)];
    // every entity of the body but `v` owes a retry
    let fill = |cx: &mut Cx<'_>| {
        for x in b.edges() {
            cx.scratch.owe(Owed::PinRetry, Some(Entity::Edge(x.id())));
        }
        for x in b.vertices().filter(|x| x.id() != v) {
            cx.scratch.owe(Owed::PinRetry, Some(Entity::Vertex(x.id())));
        }
    };
    // an edge with a free end: the proof moves to the end, the decision stays on the edge
    let (out, warned) = run_warned(&b, Proofs::Sample, |cx| {
        let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Edge(e)));
        decide(cx, Entity::Edge(e));
    });
    assert_eq!(decided(&out), decision(Entity::Edge(e)));
    let twice = [sweep(Entity::Edge(e)), sweep(Entity::Vertex(v))].concat();
    assert_eq!(deferred(&out), twice);
    assert!(!warned.contains(&lost), "{warned:?}");
    // both ends owe a retry: the decision stays, and so does the proof beside it
    let (out, warned) = run_warned(&b, Proofs::Sample, |cx| {
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Vertex(v)));
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Vertex(w)));
        let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Edge(e)));
        decide(cx, Entity::Edge(e));
    });
    assert_eq!(decided(&out), decision(Entity::Edge(e)));
    assert_eq!(deferred(&out), sweep(Entity::Edge(e)));
    assert!(!warned.contains(&lost), "{warned:?}");
    // the deferral and the decision both on a vertex: the proof goes on an edge meeting it
    let (out, warned) = run_warned(&b, Proofs::Sample, |cx| {
        let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Vertex(v)));
        decide(cx, Entity::Vertex(v));
    });
    assert_eq!(decided(&out), decision(Entity::Vertex(v)));
    let (kept, moved): (Vec<_>, Vec<_>) =
        (deferred(&out).into_iter()).partition(|x| x.0 == Entity::Vertex(v));
    assert_eq!(kept, sweep(Entity::Vertex(v)));
    assert_eq!(moved.len(), 1, "{moved:?}");
    assert!(meeting.contains(&moved[0].0), "{moved:?}");
    assert_eq!(moved[0].1, Owed::ThickenSweep);
    assert!(!warned.contains(&lost), "{warned:?}");
    // ... and with every other slot taken, it stays on the vertex alone
    let (out, warned) = run_warned(&b, Proofs::Sample, |cx| {
        fill(cx);
        let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Vertex(v)));
        decide(cx, Entity::Vertex(v));
    });
    assert_eq!(decided(&out), decision(Entity::Vertex(v)));
    assert_eq!(deferred(&out), sweep(Entity::Vertex(v)));
    assert!(!warned.contains(&lost), "{warned:?}");
    // a retry on a vertex, then a deferral there: the proof goes on an edge meeting it
    let (out, warned) = run_warned(&b, Proofs::Sample, |cx| {
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Vertex(v)));
        let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Vertex(v)));
    });
    let moved = deferred(&out);
    assert_eq!(moved.len(), 1, "{moved:?}");
    assert!(meeting.contains(&moved[0].0), "{moved:?}");
    assert_eq!(moved[0].1, Owed::ThickenSweep);
    assert!(!warned.contains(&lost), "{warned:?}");
    // ... and with every slot taken, it is warned of
    let (out, warned) = run_warned(&b, Proofs::Sample, |cx| {
        fill(cx);
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Vertex(v)));
        let _ = cx.defer_at(Owed::ThickenSweep, Some(Entity::Vertex(v)));
    });
    assert!(deferred(&out).is_empty());
    assert_eq!(
        warned.iter().filter(|&&x| x == lost).count(),
        1,
        "{warned:?}"
    );
}

/// Row PF7569: a decision joined over a vertex's deferrals loses only one of its own kind, which
/// the join raises to the decision. With every other slot taken, the two kinds the vertex still
/// states are warned of there and nowhere else, never as a Sampled proof (the body has none of
/// that kind); its own kind is warned of on the outside, by its name. With a slot free all are
/// placed again, and the outside is told of none.
#[test]
fn a_decision_over_several_deferrals_warns_of_the_lost_one_alone() {
    let b = built();
    let edge = b.edges().find(|e| e.start().id() != e.end().id()).unwrap();
    let v = edge.start().id();
    let skipped = |owed| Basis::Deferred { owed };
    let two = skipped(Owed::ThickenSweep).join(skipped(Owed::BlendNet));
    let own = skipped(Owed::MarchCert);
    for (held, loses) in [(two, false), (two.join(own), true), (own, true)] {
        let mut d = b.edit();
        d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-6)).unwrap(),
            basis: held,
        }));
        let body = d.finish(&Document::default()).unwrap().0;
        let kept: Vec<_> = (held.debts().deferred())
            .filter(|&o| o != Owed::MarchCert)
            .map(|o| (Entity::Vertex(v), o))
            .collect();
        for full in [true, false] {
            let (out, warned) = run_warned(&body, Proofs::Sample, |cx| {
                if full {
                    for x in body.edges() {
                        cx.scratch.owe(Owed::PinRetry, Some(Entity::Edge(x.id())));
                    }
                    for x in body.vertices().filter(|x| x.id() != v) {
                        cx.scratch.owe(Owed::PinRetry, Some(Entity::Vertex(x.id())));
                    }
                }
                decide(cx, Entity::Vertex(v));
            });
            let at = format!("{held:?}, full {full}: {warned:?}");
            assert_eq!(
                decided(&out),
                [(Entity::Vertex(v), Owed::MarchCert)],
                "{at}"
            );
            let (here, moved): (Vec<_>, Vec<_>) =
                (deferred(&out).into_iter()).partition(|x| x.0 == Entity::Vertex(v));
            assert_eq!(here, kept, "{at}");
            let again = if full {
                0
            } else {
                held.debts().deferred().count()
            };
            assert_eq!(moved.len(), again, "{at}");
            let sampled = WarningKind::Sampled {
                owed: Owed::MarchCert,
            };
            assert!(warned.iter().all(|w| w.kind != sampled), "{at}");
            let outside: Vec<_> = (warned.iter())
                .filter(|w| w.entity == Entity::Region(RegionId::OUTSIDE))
                .filter(|w| matches!(w.kind, WarningKind::Deferred { .. }))
                .map(|w| w.kind)
                .collect();
            let lost = WarningKind::Deferred {
                owed: Owed::MarchCert,
            };
            let want: &[WarningKind] = if full && loses { &[lost] } else { &[] };
            assert_eq!(outside, want, "{at}");
        }
    }
}
