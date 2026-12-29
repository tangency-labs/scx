// Written for solidcorex. Apache-2.0.
//! Split lists and coincidences supplied through the API and in records.
#![allow(clippy::unwrap_used)]

use scx_brep::{Coincidence, EdgeId, Merge, Origins, Split, VertexId};
use scx_record::Limits;

use super::*;
use crate::LoadError;

/// Write an inconsistent step directly so both readers see the same input as push.
fn refused(h: &History, step: Step, entity: Entity, cause: Conflict) {
    let error = FateError::Conflict {
        step: h.len(),
        entity,
        cause,
    };
    let mut attempt = h.clone();
    assert_eq!(attempt.push(step.clone()), Err(error));
    assert_eq!(&attempt, h);

    attempt.steps.push(step);
    let bytes = attempt.to_bytes().unwrap();
    let text = attempt.to_text().unwrap();
    assert_eq!(
        History::from_bytes(&bytes, Limits::DEFAULT),
        Err(LoadError::Fit(error))
    );
    assert_eq!(
        History::from_text(&text, Limits::DEFAULT),
        Err(LoadError::Fit(error))
    );
}

fn splits<I: Tracked>(id: fn(u32) -> I, kind: fn(&mut Changes) -> &mut EntityChanges<I>) {
    let from = id(0);
    let mut first = Changes::default();
    kind(&mut first)
        .created
        .push((from, Origins::new(vec![Origin::Free])));
    let mut h = History::default();
    h.push(Step::new(first)).unwrap();

    let edit = |pieces: &[u32], count: u32, remove: bool| {
        let mut c = Changes::default();
        let k = kind(&mut c);
        k.created = (1..=count)
            .map(|n| (id(n), Origins::new(vec![from.origin()])))
            .collect();
        if remove {
            k.removed.push(from);
        }
        k.split.push(Split {
            from,
            pieces: pieces.iter().copied().map(id).collect(),
        });
        Step::new(c)
    };
    let mut kept = h.clone();
    kept.push(edit(&[1, 0], 1, false)).unwrap();
    assert_eq!(kept.fate(from, 1).unwrap(), Fate::Split(vec![id(1), from]));
    assert_eq!(kept.follow(from, 1, 2).unwrap(), [from, id(1)]);
    assert!(kept.holds(from, 2).unwrap() && kept.holds(id(1), 2).unwrap());

    refused(
        &h,
        edit(&[99, 0], 1, false),
        id(99).into(),
        Conflict::NotAlive,
    );
    let malformed: [&[u32]; 4] = [&[], &[0], &[1, 0, 1], &[1, 2]];
    for pieces in malformed {
        refused(
            &h,
            edit(pieces, 2, false),
            from.into(),
            Conflict::InvalidSplit,
        );
    }
    // A source removed by this step must be absent, even though it was live before it.
    refused(&h, edit(&[1, 0], 2, true), from.into(), Conflict::NotAlive);
    h.push(edit(&[2, 1], 2, true)).unwrap();
    assert_eq!(h.fate(from, 1).unwrap(), Fate::Split(vec![id(2), id(1)]));
}

#[test]
fn split_pieces_must_fit_the_result_in_each_kind() {
    assert_eq!(Conflict::InvalidSplit.name(), "invalid_split");
    splits(FaceId::from_raw, |c| &mut c.faces);
    splits(EdgeId::from_raw, |c| &mut c.edges);
    splits(VertexId::from_raw, |c| &mut c.vertices);
}

#[test]
fn a_piece_can_belong_to_two_splits_but_only_once_to_each() {
    let f = FaceId::from_raw;
    let mut h = History::default();
    let mut first = Changes::default();
    first.faces.created = (0..2)
        .map(|n| (f(n), Origins::new(vec![Origin::Free])))
        .collect();
    h.push(Step::new(first)).unwrap();

    let mut c = Changes::default();
    let both = Origins::new(vec![Origin::Face(f(0)), Origin::Face(f(1))]);
    c.faces.created = (2..4098).map(|n| (f(n), both.clone())).collect();
    for from in [f(0), f(1)] {
        let pieces = (2..4098).rev().map(f).chain([from]).collect();
        c.faces.split.push(Split { from, pieces });
    }
    let mut repeated = c.clone();
    repeated
        .faces
        .split
        .last_mut()
        .unwrap()
        .pieces
        .push(f(4097));
    refused(
        &h,
        Step::new(repeated),
        Entity::Face(f(1)),
        Conflict::InvalidSplit,
    );
    h.push(Step::new(c)).unwrap();
}

fn coincidences<I: Tracked>(id: fn(u32) -> I, kind: fn(&mut Changes) -> &mut EntityChanges<I>) {
    let mut first = Changes::default();
    kind(&mut first).created = (0..2)
        .map(|n| (id(n), Origins::new(vec![Origin::Free])))
        .collect();
    let mut h = History::default();
    h.push(Step::new(first)).unwrap();

    let edit = |onto| {
        let mut c = Changes::default();
        let k = kind(&mut c);
        k.created.push((id(2), Origins::new(vec![Origin::Free])));
        k.coincident.push(Coincidence {
            operand: Operand::from_raw(1),
            entity: id(70), // The operand has its own ids.
            onto,
        });
        c
    };
    refused(
        &h,
        Step::new(edit(id(99))),
        id(99).into(),
        Conflict::NotAlive,
    );
    let mut removed = edit(id(0));
    kind(&mut removed).removed.push(id(0));
    refused(&h, Step::new(removed), id(0).into(), Conflict::NotAlive);
    let mut merged = edit(id(0));
    kind(&mut merged).merged.push(Merge {
        survivor: id(1),
        absorbed: vec![id(0)],
        taken: Vec::new(),
    });
    refused(
        &h,
        Step::new(merged.clone()),
        id(0).into(),
        Conflict::NotAlive,
    );
    kind(&mut merged).coincident.first_mut().unwrap().onto = id(1);
    h.clone().push(Step::new(merged)).unwrap();
    h.push(Step::new(edit(id(2)))).unwrap();
}

#[test]
fn coincidence_targets_must_fit_the_result_in_each_kind() {
    coincidences(FaceId::from_raw, |c| &mut c.faces);
    coincidences(EdgeId::from_raw, |c| &mut c.edges);
    coincidences(VertexId::from_raw, |c| &mut c.vertices);
}
