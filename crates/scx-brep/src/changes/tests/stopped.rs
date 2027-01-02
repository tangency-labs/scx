// Written for solidcorex. Apache-2.0.
//! A finish ended by its stop at every place it looks at one, and how often that is.

use scx_num::budget::{Budget, Stop};

use super::super::Log;
use super::{edit_of, strip};
use crate::content::BLOCK;
use crate::paying::Purse;
use crate::tables::Tables;
use crate::*;

/// How often a finish of `d` looks at its stop: ended at each of them in turn it gives the draft back,
/// and that finishes as it would have.
fn looks(d: &Draft, label: &str) -> usize {
    let doc = Document::default();
    let (body, changes) = d.clone().finish(&doc).unwrap();
    for n in 0.. {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let purse = &mut Purse::new(&mut budget, &stop).stopped_after(n);
        match d.clone().finish_paid(doc, purse) {
            Ok((b, c)) => {
                assert!(b.same_content(&body) && c == changes, "{label}");
                assert_eq!(purse.looks_left(), Some(0), "{label}");
                return n;
            }
            Err(e) => {
                let cause = &e.cause;
                assert!(
                    matches!(cause, FinishCause::Stopped(_)),
                    "{label} {n}: {cause:?}"
                );
                let (b, c) = e.draft.finish(&doc).unwrap();
                assert!(b.same_content(&body) && c == changes, "{label} {n}");
            }
        }
    }
    unreachable!("some number of looks is enough")
}

#[test]
fn a_stop_is_heard_wherever_it_is_set() {
    let new = |n| looks(&strip(n).draft, "new");
    let (few, many) = (new(3), new(9));
    // Each face more has three edges and two vertices more, and each record is one look at the least.
    assert!(many - few >= 6 * 6, "{few} {many}");

    let written = |n: usize| {
        let (mut s, _) = edit_of(n);
        for &f in &s.faces {
            let _ = s.draft.face_mut(f).unwrap();
        }
        // An edge taken out and made again: the shells are then read whole.
        s.draft.remove_face(s.faces[0]).unwrap();
        for e in [s.rungs[0], s.bottom[0], s.top[0]] {
            s.draft.remove_edge(e).unwrap();
        }
        for v in s.verts[0] {
            s.draft.remove_vertex(v).unwrap();
        }
        looks(&s.draft, "written")
    };
    let (few, many) = (written(3), written(9));
    assert!(many - few >= 6 * 4, "{few} {many}");
}

#[test]
fn a_stop_is_heard_among_deleted_slots() {
    let of = |skipped: u32| {
        let mut d = strip(2).draft;
        for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
            d.skip(kind, skipped).unwrap();
        }
        looks(&d, "skipped")
    };
    let (none, some) = (of(0), of(2 * 1024));
    // Faces, edges, fins and vertices, each gone through at least once.
    assert!(some - none >= 4 * 2, "{none} {some}");
}

/// The history of an edit that merges `n` vertices into one, and the body after it.
fn merged(n: usize) -> (Log, Tables, Vec<VertexId>) {
    let mut t = Tables::empty();
    let all: Vec<VertexId> = (0..=n)
        .map(|i| {
            let at = scx_num::vector3d::Point3::new(i as f64, 0.0, 0.0);
            t.vertices.push(VertexRecord::new(at)).unwrap()
        })
        .collect();
    let mut log = Log::new(&t);
    for &v in &all[1..] {
        log.absorbed(v.into(), all[0].into());
        t.vertices.remove(v);
    }
    (log, t, all)
}

/// A survivor of many merges looks each origin it holds up among the entities it absorbed: a stop is
/// heard within that walk, between any two blocks of it, and no more is read after it.
#[test]
fn a_stop_is_heard_within_what_a_survivor_holds() {
    let asks = |n: usize, end: Option<usize>| {
        let (log, t, all) = merged(n);
        let mut asked: Vec<usize> = Vec::new();
        let got = log.changes(&t, &mut |read| {
            asked.push(read);
            if end == Some(asked.len()) {
                Err(())
            } else {
                Ok(())
            }
        });
        if let Ok(c) = &got {
            let [m] = c.vertices.merged.as_slice() else {
                panic!("one survivor");
            };
            assert_eq!((m.survivor, m.absorbed.as_slice()), (all[0], &all[1..]));
            assert!(m.taken.is_empty());
        }
        (got.is_ok(), asked)
    };
    let blocks = 4;
    let (ok, asked) = asks(blocks * BLOCK, None);
    assert!(ok);
    assert!(asked.iter().all(|&read| read <= BLOCK));
    let walk: Vec<usize> = (1..=asked.len())
        .filter(|k| asked[k - 1] == BLOCK)
        .collect();
    assert_eq!(walk.len(), blocks);
    for k in walk {
        let (ok, asked) = asks(blocks * BLOCK, Some(k));
        assert!(!ok && asked.len() == k, "{k}");
    }
    // What is paid for grows with the merges, not with their square.
    let paid = |n: usize| asks(n, None).1.iter().sum::<usize>();
    assert!(paid(4 * BLOCK) <= 4 * paid(BLOCK) + BLOCK);
}
