// Written for solidcorex. Apache-2.0.
//! What an edit made or changed in the body it started from, face by face and loop by loop: what the tests
//! of a face's own loops ([`crate::loops`], [`crate::nest_loops`]) ask again after an edit (issue #2468).
//!
//! A loop is as it was where the body before has the face on the same surface with a loop of the same uses
//! in the same order, and none of its edges differs ([`Brep::edges_since`]): bit for bit, the pcurves, the
//! curves, the ends and what each records are those the base was asked with. A question about two such
//! loops of one face, or about one alone, has the base's answer.

use std::cell::OnceCell;
use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeUse, FaceId, FaceRecord, LoopRecord};

/// What an edit made or changed (module docs).
pub(crate) struct Edited<'a> {
    /// The body asked about.
    pub(crate) now: &'a Brep,
    /// The body before.
    base: &'a Brep,
    /// The faces the edit could have moved ([`crate::touched_faces`]), in id order.
    faces: &'a [FaceId],
    /// Of those, which loops it made or changed, by index. None for a face the base lacks.
    loops: BTreeMap<FaceId, Vec<bool>>,
}

/// What an edit changed of one face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Changed<'e> {
    /// Nothing.
    No,
    /// The loops marked, by index; a loop that is gone marks none.
    Loops(&'e [bool]),
    /// The face is new.
    Face,
}

impl<'a> Edited<'a> {
    /// The edit from `base` to `now`, given what differs: `faces` as [`crate::touched_faces`] lists them and
    /// `edges` as [`Brep::edges_since`] does.
    pub(crate) fn new(
        now: &'a Brep,
        base: &'a Brep,
        faces: &'a [FaceId],
        edges: &[EdgeId],
    ) -> Self {
        let loops = (faces.iter())
            .filter_map(|&f| {
                let (now, was) = (now.face(f)?.record(), base.face(f)?.record());
                Some((f, changed(now, was, edges)))
            })
            .collect();
        Self {
            now,
            base,
            faces,
            loops,
        }
    }

    /// The faces the edit could have moved, in id order.
    pub(crate) const fn faces(&self) -> &'a [FaceId] {
        self.faces
    }

    /// What it changed of `face`.
    pub(crate) fn of(&self, face: FaceId) -> Changed<'_> {
        if self.faces.binary_search(&face).is_err() {
            return Changed::No;
        }
        self.loops
            .get(&face)
            .map_or(Changed::Face, |l| Changed::Loops(l))
    }

    /// Where the loops of `face` stand that are as they were, by their place in the body before. `None` for a face
    /// one of the two bodies lacks.
    pub(crate) fn places(&self, face: FaceId) -> Option<BTreeMap<usize, usize>> {
        let (now, was) = (
            self.now.face(face)?.record(),
            self.base.face(face)?.record(),
        );
        let fresh = match self.of(face) {
            Changed::No => return Some((0..now.loops.len()).map(|k| (k, k)).collect()),
            Changed::Face => return None,
            Changed::Loops(l) => l,
        };
        let first = |l: &LoopRecord| l.uses.first().map(|u| u.edge);
        let old: BTreeMap<EdgeId, usize> = (was.loops.iter().enumerate())
            .filter_map(|(k, l)| Some((first(l)?, k)))
            .collect();
        let as_it_was = (now.loops.iter().enumerate()).zip(fresh);
        Some(
            as_it_was
                .filter(|(_, fresh)| !**fresh)
                .filter_map(|((k, l), _)| {
                    let at = *old.get(&first(l)?)?;
                    same_run(l, was.loops.get(at)?).then_some((at, k))
                })
                .collect(),
        )
    }
}

/// Which loops of `now` are not as in `was`, the same face before, where `edges` differ. The first loop is the
/// outline where a face has one: where another stands first now, both count as changed, as what is asked of
/// each depends on it.
fn changed(now: &FaceRecord, was: &FaceRecord, edges: &[EdgeId]) -> Vec<bool> {
    let first = |l: &LoopRecord| l.uses.first().map(|u| u.edge);
    // The loops before by their first edge, for one that is not at its old place. Of two that start on one
    // edge the last is kept, and the other counts as changed.
    let by_first = OnceCell::new();
    let old = |k: usize, l: &LoopRecord| {
        was.loops
            .get(k)
            .filter(|w| first(w) == first(l))
            .or_else(|| {
                let map: &BTreeMap<EdgeId, &LoopRecord> = by_first.get_or_init(|| {
                    was.loops
                        .iter()
                        .filter_map(|w| Some((first(w)?, w)))
                        .collect()
                });
                map.get(&first(l)?).copied()
            })
    };
    let outline = |l: &LoopRecord| was.loops.first().is_some_and(|w| same_run(l, w));
    let moved = !now.loops.first().is_some_and(outline);
    let differs = |u: &EdgeUse| edges.binary_search(&u.edge).is_ok();
    (now.loops.iter().enumerate())
        .map(|(k, l)| {
            !old(k, l).is_some_and(|w| same_run(l, w))
                || l.uses.iter().any(differs)
                || (moved && (k == 0 || outline(l)))
        })
        .collect()
}

/// Whether two loops run through the same edges the same way, in the same order from the same first one.
fn same_run(a: &LoopRecord, b: &LoopRecord) -> bool {
    a.uses.len() == b.uses.len()
        && (a.uses.iter().zip(&b.uses)).all(|(x, y)| x.edge == y.edge && x.sense == y.sense)
}
