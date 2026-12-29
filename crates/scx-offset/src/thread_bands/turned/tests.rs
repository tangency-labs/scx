// Written for solidcorex. Apache-2.0.
//! What is read of a cut that took a thread off, on changes written by hand: many faces gone, many left.
#![allow(clippy::unwrap_used)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};

use super::*;

const PIECES: u32 = 400;
const OTHERS: u32 = 600;

fn ids(of: core::ops::Range<u32>) -> BTreeSet<FaceId> {
    of.map(FaceId::from_raw).collect()
}

/// A cut that took the pieces `0..PIECES` and `also`.
fn cut(also: Option<u32>) -> EntityChanges<FaceId> {
    let mut changes = EntityChanges::default();
    changes.removed = ids(0..PIECES).into_iter().collect();
    changes.removed.extend(also.map(FaceId::from_raw));
    changes
}

/// A unit a face and a record, not one a face for each record; the last face alone missing is found, and
/// every shorter grant and a stop at any face end the walk.
#[test]
fn a_cut_of_many_faces_is_read_once() {
    let thread = ids(0..PIECES);
    let opened = ids(PIECES..PIECES + 10);
    let all = PIECES + OTHERS;
    let read = |changes: &EntityChanges<FaceId>, grant: Option<u64>, stop_at: Option<u32>| {
        let mut budget = grant.map_or_else(Budget::unlimited, Budget::new);
        let stop = Stop::new();
        let faces = (0..all).map(|k| {
            if Some(k) == stop_at {
                stop.set();
            }
            FaceId::from_raw(k)
        });
        let work = &mut Work {
            budget: &mut budget,
            stop: &stop,
        };
        let left = left_open(faces, changes, &thread, &opened, work);
        (left, budget.used())
    };
    let whole = cut(None);
    let (left, took) = read(&whole, None, None);
    assert_eq!(
        left.unwrap().unwrap(),
        opened.iter().copied().collect::<Vec<_>>()
    );
    assert_eq!(took, u64::from(PIECES + all + 10));
    for grant in [0, 1, u64::from(PIECES), u64::from(PIECES) + 1, took - 1] {
        let (short, _) = read(&whole, Some(grant), None);
        assert!(matches!(short, Err(Halted::Exhausted(_))), "{grant}");
    }
    assert!(read(&whole, Some(took), None).0.unwrap().is_some());
    for at in [0, PIECES, all - 1] {
        let (stopped, _) = read(&whole, None, Some(at));
        assert!(matches!(stopped, Err(Halted::Stopped)), "{at}");
    }
    // a face that is not the thread's gone: the last, and an opening
    for also in [all - 1, PIECES] {
        assert!(read(&cut(Some(also)), None, None).0.unwrap().is_none());
    }
    // and none of the thread's
    assert!(
        read(&EntityChanges::default(), None, None)
            .0
            .unwrap()
            .is_none()
    );
}

/// Where the grant ends after the two Booleans, what they took is told once.
#[test]
fn a_halt_after_the_cut_tells_what_the_cut_took() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let rod = super::super::meeting::tests::threaded(cx);
    let wall = Length::from_mm(-1.1);
    let off = |grant: Option<u64>, cx: &mut Cx<'_>| {
        let mut budget = grant.map_or_else(Budget::unlimited, Budget::new);
        let stop = Stop::new();
        let work = &mut Work {
            budget: &mut budget,
            stop: &stop,
        };
        let before = cx.scratch.unreported();
        let made = turned_off(&rod, &BTreeSet::new(), wall, work, cx);
        (made, budget.used(), cx.scratch.unreported() - before)
    };
    let (made, took, alone) = off(None, cx);
    let cut = made.unwrap().unwrap().done.report;
    assert!(cut.work > 0);
    let (short, _, told) = off(Some(took - 1), cx);
    assert!(matches!(short, Err(OffsetError::Exhausted)));
    assert_eq!(told, alone + cut.work);
}
