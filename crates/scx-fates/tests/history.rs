// Written for solidcorex. Apache-2.0.
//! `History` over a chain of real edits of one block: a slot cut through its top (a split),
//! the slot filled again (the top's pieces merged), a heal that finds nothing, and a slot
//! across the merged top (the survivor of the merge split). Every expectation is a law of
//! the walks (each entity accounted for once, forward then back gives the start, a fold
//! agrees with the walk), read from the edits' own `Changes`; no number is taken from the
//! pin. The walk and the fold answer alike (86 §2.4's chain truth), so the laws across
//! several steps are checked through both.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::needless_range_loop // bodies and steps are numbered alike
)]

use scx_brep::op::PlainCx;
use std::collections::BTreeSet;
use std::fmt::Debug;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, EdgeId, Entity, FaceId, Operand, Tracked, VertexId};
use scx_fates::{Conflict, Fate, FateError, History, Source, Step};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::Limits;

fn blk(o: [f64; 3], s: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &f,
        s.map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> (Brep, Changes) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let d = boolean(a, b, o, &mut cx).unwrap();
    (d.body, d.changes)
}

/// The bodies `0..=4` and the four edits between them.
fn chain() -> (Vec<Brep>, Vec<Changes>) {
    let a = blk([0.0; 3], [10.0; 3]);
    let (b1, c1) = op(
        &a,
        &blk([3.0, -1.0, 8.0], [2.0, 12.0, 3.0]),
        BooleanOp::Subtract,
    );
    let (b2, c2) = op(
        &b1,
        &blk([3.0, 0.0, 8.0], [2.0, 10.0, 2.0]),
        BooleanOp::Union,
    );
    let mut d = b2.edit();
    d.merge_faces(&BTreeSet::new(), &Document::default())
        .unwrap();
    let (b3, c3) = d.finish(&Document::default()).unwrap();
    let (b4, c4) = op(
        &b3,
        &blk([-1.0, 4.0, 8.0], [12.0, 2.0, 3.0]),
        BooleanOp::Subtract,
    );
    (vec![a, b1, b2, b3, b4], vec![c1, c2, c3, c4])
}

fn history(bodies: &[Brep], changes: &[Changes]) -> History {
    let mut h = History::new(&bodies[0]);
    for (i, c) in changes.iter().enumerate() {
        h.push(Step::new(c.clone())).unwrap();
        h.check_head(&bodies[i + 1]).unwrap();
    }
    h
}

/// How a question across several steps is answered: by walking the history step by step,
/// or by reading the fold of those steps by `Changes::then`.
#[derive(Debug, Clone, Copy)]
enum By {
    Walk,
    Fold,
}

const BOTH: [By; 2] = [By::Walk, By::Fold];

/// A fold's numbering of step `i`'s operand `k`.
fn operand(i: usize, k: Operand) -> Operand {
    Operand::from_raw(k.raw() + u32::try_from(i).unwrap() * 10)
}

/// Steps `i..j` folded, as a one-step history.
fn fold(h: &History, bodies: &[Brep], i: usize, j: usize) -> History {
    let results: Vec<&Brep> = bodies[i + 1..=j].iter().collect();
    let fold = h.fold(i, &results, operand).unwrap();
    assert_eq!(fold.len(), 1);
    fold.check_head(&bodies[j]).unwrap();
    fold
}

/// `h.follow(x, i, j)`, answered `by` the walk or the fold.
fn follow<I: Tracked>(h: &History, bodies: &[Brep], by: By, x: I, i: usize, j: usize) -> Vec<I> {
    match by {
        By::Walk => h.follow(x, i, j).unwrap(),
        By::Fold => fold(h, bodies, i, j).follow(x, 0, 1).unwrap(),
    }
}

/// `h.origins(y, j, i)`, answered `by` the walk or the fold.
fn origins<I: Tracked>(
    h: &History,
    bodies: &[Brep],
    by: By,
    y: I,
    j: usize,
    i: usize,
) -> Vec<Source> {
    match by {
        By::Walk => h.origins(y, j, i).unwrap(),
        By::Fold => fold(h, bodies, i, j).origins(y, 1, 0).unwrap(),
    }
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

fn edges(b: &Brep) -> Vec<EdgeId> {
    b.edges().map(scx_brep::Edge::id).collect()
}

fn vertices(b: &Brep) -> Vec<VertexId> {
    b.vertices().map(scx_brep::Vertex::id).collect()
}

#[test]
fn a_matching_head_cannot_identify_the_body_or_detect_an_omitted_move() {
    let short = blk([0.0; 3], [20.0, 10.0, 5.0]);
    let tall = blk([0.0; 3], [20.0, 10.0, 8.0]);
    let top = |b: &Brep| b.vertices().map(|v| v.point().z).reduce(f64::max).unwrap();
    assert_eq!((top(&short), top(&tall)), (5.0, 8.0));
    assert_eq!(faces(&short), faces(&tall));
    assert_eq!(edges(&short), edges(&tall));
    assert_eq!(vertices(&short), vertices(&tall));

    let h = History::new(&short);
    let mut d = short.edit();
    d.transform(
        &Affine::translation(Vec3::new(0.0, 0.0, 1.0)),
        &Document::default(),
    )
    .unwrap();
    let (moved, _) = d.finish(&Document::default()).unwrap();
    assert_eq!(top(&moved), 6.0);

    // A through hole changes the live set, unlike the move we did not push.
    let tool = blk([8.0, 3.0, -1.0], [4.0, 4.0, 7.0]);
    let (drilled, _) = op(&short, &tool, BooleanOp::Subtract);
    assert_ne!(faces(&short), faces(&drilled));
    let bytes = h.to_bytes().unwrap();
    let text = h.to_text().unwrap();
    for history in [
        h,
        History::from_bytes(&bytes, Limits::DEFAULT).unwrap(),
        History::from_text(&text, Limits::DEFAULT).unwrap(),
    ] {
        history.check_head(&short).unwrap();
        history.check_head(&tall).unwrap();
        history.check_head(&moved).unwrap();
        assert!(matches!(
            history.check_head(&drilled),
            Err(FateError::Head { .. })
        ));
    }
}

/// Each step accounts for every entity of kind `I` once: its fate agrees with where
/// `follow` takes it, everything followed to is in the next body, and every entity of the
/// next body is followed to or made by the step.
fn partition<I: Tracked + Debug>(h: &History, bodies: &[Brep], ids: impl Fn(&Brep) -> Vec<I>) {
    for i in 0..h.len() {
        let before = ids(&bodies[i]);
        let after: BTreeSet<I> = ids(&bodies[i + 1]).into_iter().collect();
        let fates = h.fates::<I>(i).unwrap();
        assert_eq!(fates.iter().map(|(x, _)| *x).collect::<Vec<_>>(), before);
        let mut reached = BTreeSet::new();
        for (x, fate) in fates {
            assert_eq!(h.fate(x, i).unwrap(), fate);
            let to = h.follow(x, i, i + 1).unwrap();
            assert!(
                to.iter().all(|y| after.contains(y)),
                "{x:?} at {i} -> {to:?}"
            );
            match &fate {
                Fate::Kept | Fate::Modified(_) => assert_eq!(to, vec![x]),
                Fate::Split(p) => {
                    let mut p = p.clone();
                    p.sort_unstable();
                    assert_eq!(to, p);
                }
                Fate::Merged { into } => assert_eq!(to, vec![*into]),
                Fate::Deleted => assert!(to.is_empty()),
            }
            reached.extend(to);
        }
        for y in &after {
            assert!(
                reached.contains(y) || !h.holds(*y, i).unwrap(),
                "{y:?} after {i} neither followed to nor new"
            );
            assert!(h.holds(*y, i + 1).unwrap());
        }
    }
}

/// Following forward and back gives the start again: every entity `x` is followed to
/// names `x` among its origins.
fn inverse<I: Tracked + Debug>(
    h: &History,
    bodies: &[Brep],
    by: By,
    ids: impl Fn(&Brep) -> Vec<I>,
) {
    for i in 0..=h.len() {
        for j in i..=h.len() {
            for x in ids(&bodies[i]) {
                let me = Source::of(x.into()).unwrap();
                for y in follow(h, bodies, by, x, i, j) {
                    let back = origins(h, bodies, by, y, j, i);
                    assert!(
                        back.contains(&me),
                        "{by:?} {x:?}@{i} -> {y:?}@{j} back {back:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn every_entity_is_accounted_for_once_a_step() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    partition(&h, &bodies, faces);
    partition(&h, &bodies, edges);
    partition(&h, &bodies, vertices);
}

#[test]
fn forward_then_back_gives_the_start() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    for by in BOTH {
        inverse(&h, &bodies, by, faces);
        inverse(&h, &bodies, by, edges);
        inverse(&h, &bodies, by, vertices);
    }
}

/// The chain's case: a face cut off the top by the first slot, merged back into the top by
/// the fill, and the top then split by the second slot. The walk takes the cut-off face to
/// every piece of the top, and so does the fold of the steps between.
#[test]
fn a_merged_face_follows_its_survivor_into_a_later_split() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let top = changes[0].faces.split[0].from;
    let cut = *changes[0].faces.split[0]
        .pieces
        .iter()
        .find(|&&p| p != top)
        .unwrap();
    assert_eq!(h.fate(cut, 1).unwrap(), Fate::Merged { into: top });
    let Fate::Split(pieces) = h.fate(top, 3).unwrap() else {
        panic!("the second slot splits the top");
    };
    let mut pieces = pieces;
    pieces.sort_unstable();
    for by in BOTH {
        assert_eq!(follow(&h, &bodies, by, cut, 1, 4), pieces, "{by:?}");
        assert_eq!(follow(&h, &bodies, by, top, 0, 4), pieces, "{by:?}");
        for &p in &pieces {
            let back = origins(&h, &bodies, by, p, 4, 1);
            assert!(back.contains(&Source::Face(cut)), "{by:?} {p:?} {back:?}");
        }
    }
}

/// A fold of steps by `Changes::then` agrees with the walk through them on every run of
/// steps, for every kind, forward and back (86 §2.4's chain truth). This includes the runs
/// holding both the fill's merge and the second slot's split of its survivor, where the
/// fold once lost the face the merge absorbed (86 §13.2).
#[test]
fn a_fold_agrees_with_the_walk() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    agree(&h, &bodies, faces);
    agree(&h, &bodies, edges);
    agree(&h, &bodies, vertices);
}

/// The body entities among `s`.
fn in_body(s: Vec<Source>) -> Vec<Entity> {
    s.into_iter().filter_map(Source::entity).collect()
}

/// Over every run of steps, the fold and the walk follow each entity of kind `I` to the
/// same entities, and trace each back to the same body entities.
fn agree<I: Tracked + Debug>(h: &History, bodies: &[Brep], ids: impl Fn(&Brep) -> Vec<I>) {
    for from in 0..h.len() {
        for to in from + 1..=h.len() {
            for x in ids(&bodies[from]) {
                assert_eq!(
                    follow(h, bodies, By::Fold, x, from, to),
                    follow(h, bodies, By::Walk, x, from, to),
                    "follow {x:?} {from}..{to}"
                );
            }
            for y in ids(&bodies[to]) {
                assert_eq!(
                    in_body(origins(h, bodies, By::Fold, y, to, from)),
                    in_body(origins(h, bodies, By::Walk, y, to, from)),
                    "origins {y:?} {to}..{from}"
                );
            }
        }
    }
}

#[test]
fn a_one_step_fold_is_the_step() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    for i in 0..h.len() {
        let fold = h.fold(i, &[&bodies[i + 1]], |_, k| k).unwrap();
        assert_eq!(fold.steps()[0].changes(), &changes[i], "step {i}");
    }
}

#[test]
fn the_pieces_of_a_split_are_a_shared_split() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let s = &changes[0].faces.split[0];
    let mut pieces = s.pieces.clone();
    pieces.sort_unstable();
    for &p in &pieces {
        assert_eq!(h.shared_split(p, 1, 0).unwrap(), Some(pieces.clone()));
    }
    for f in faces(&bodies[1]) {
        if !pieces.contains(&f) && h.holds(f, 0).unwrap() {
            assert_eq!(h.shared_split(f, 1, 0).unwrap(), None, "{f:?}");
        }
    }
    // A step that keeps a piece does not make it less a piece: the heal keeps everything.
    let s4 = &changes[3].faces.split[0];
    for &p in &s4.pieces {
        assert!(
            h.shared_split(p, 4, 2)
                .unwrap()
                .is_some_and(|v| v.contains(&p))
        );
    }
}

#[test]
fn stale_unknown_and_out_of_range_names_are_refused() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let top = changes[0].faces.split[0].from;
    let cut = *changes[0].faces.split[0]
        .pieces
        .iter()
        .find(|&&p| p != top)
        .unwrap();
    let gone = FateError::UnknownEntity {
        entity: cut.into(),
        at: 2,
    };
    assert_eq!(h.follow(cut, 2, 4), Err(gone));
    assert_eq!(h.fate(cut, 2), Err(gone));
    assert_eq!(
        h.follow(cut, 0, 1),
        Err(FateError::UnknownEntity {
            entity: cut.into(),
            at: 0
        })
    );
    assert!(!h.holds(FaceId::from_raw(9999), 4).unwrap());
    assert_eq!(
        h.fate(top, 4),
        Err(FateError::StepOutOfRange { step: 4, len: 4 })
    );
    assert_eq!(
        h.follow(top, 0, 5),
        Err(FateError::StepOutOfRange { step: 5, len: 4 })
    );
    assert_eq!(
        h.follow(top, 3, 1),
        Err(FateError::Reversed { from: 3, to: 1 })
    );
    assert_eq!(
        h.origins(top, 1, 3),
        Err(FateError::Reversed { from: 3, to: 1 })
    );
    assert!(matches!(
        h.fold(3, &[&bodies[4], &bodies[4]], |_, k| k),
        Err(FateError::StepOutOfRange { .. })
    ));
    let e = h.follow(cut, 2, 4).unwrap_err();
    assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, "unknown_entity"));
    assert!(!e.to_string().is_empty());
}

#[test]
fn a_step_that_does_not_fit_is_refused_and_changes_nothing() {
    let (bodies, changes) = chain();
    let mut h = History::new(&bodies[0]);
    h.push(Step::new(changes[0].clone())).unwrap();
    let before = h.clone();
    // The first slot again: the face it cut off is made under an id already held.
    let again = h.push(Step::new(changes[0].clone())).unwrap_err();
    let FateError::Conflict { step: 1, cause, .. } = again else {
        panic!("{again:?}");
    };
    assert_eq!(cause, Conflict::Reused);
    assert_eq!(h, before);
    // The fill's merge onto the start body: it names faces the start does not hold.
    let mut fresh = History::new(&bodies[0]);
    let e = fresh.push(Step::new(changes[1].clone())).unwrap_err();
    assert!(matches!(
        e,
        FateError::Conflict {
            step: 0,
            cause: Conflict::NotAlive,
            ..
        }
    ));
    assert_eq!(fresh, History::new(&bodies[0]));
    assert_eq!(e.name(), "conflict");
    // A body that is not the head.
    assert!(matches!(
        h.check_head(&bodies[0]),
        Err(FateError::Head { .. })
    ));
    h.check_head(&bodies[1]).unwrap();
}

#[test]
fn the_same_edits_give_the_same_history() {
    let (b1, c1) = chain();
    let (b2, c2) = chain();
    assert_eq!(history(&b1, &c1), history(&b2, &c2));
    let e: Entity = FaceId::from_raw(0).into();
    assert_eq!(Source::of(e).and_then(Source::entity), Some(e));
}
