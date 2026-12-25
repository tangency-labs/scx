// Written for solidcorex. Apache-2.0.
//! [`Changes::then`]: two edits in turn as one.

use std::collections::{BTreeMap, BTreeSet};

use super::{
    Changes, Coincidence, EntityChanges, Merge, Operand, Origin, Origins, PieceKey, Split, Touch,
    Tracked, edge_key, face_key,
};
use crate::brep::Brep;
use crate::id::{Entity, FaceId};
use crate::table::Id;

impl Changes {
    /// This edit and then `next`, an edit of this one's result, as one edit of the body this
    /// one started from; `body` is `next`'s result. An operand `next` names is renumbered
    /// by `operand` (a fold's step takes its tool as its operand 1, the fold's operand
    /// `k`); this edit's operands keep their numbers.
    ///
    /// What one edit makes and the next removes is in neither; an origin `next` declares
    /// that names an entity this edit made stands for that entity's origins, and one naming
    /// the survivor of this edit's merge for it and all it took in (the entities it
    /// absorbed and what the new ones it took in came from), as within one edit; so a
    /// piece cut from a survivor comes from what it absorbed too, as a step-by-step walk
    /// finds. A
    /// coincidence onto an entity this edit made names no entity of the first body and is
    /// dropped. Splits follow from the composed origins, ordered as within one edit.
    #[must_use]
    pub fn then(self, next: Self, body: &Brep, operand: impl Fn(Operand) -> Operand) -> Self {
        self.then_shared(next, body, &operand)
    }

    // Share the composition across callers with different renumbering closures.
    fn then_shared(self, next: Self, body: &Brep, operand: &dyn Fn(Operand) -> Operand) -> Self {
        let first = First::of(&self);
        self.composed(next, body, &|o| first.resolve(o, operand), operand)
    }

    /// This edit and then `next`, whose origins `resolve` gives in the first body's terms.
    pub(super) fn composed(
        self,
        next: Self,
        body: &Brep,
        resolve: &dyn Fn(Origin) -> Vec<Origin>,
        operand: &dyn Fn(Operand) -> Operand,
    ) -> Self {
        let mut faces = compose(self.faces, next.faces, &resolve, operand);
        let mut edges = compose(self.edges, next.edges, &resolve, operand);
        let mut vertices = compose(self.vertices, next.vertices, &resolve, operand);
        let t = body.tables();
        let vertex_start = start(&vertices);
        vertices.split = splits(
            &vertices,
            |v| t.vertices.get(v).is_some(),
            |v| PieceKey {
                bound: Vec::new(),
                at: t
                    .vertices
                    .get(v)
                    .map_or_else(Vec::new, |r| vec![r.point.x, r.point.y, r.point.z]),
                sides: Vec::new(),
            },
        );
        let face = |f: FaceId| face_lineage(&faces, f);
        edges.split = splits(
            &edges,
            |e| t.edges.get(e).is_some(),
            |e| edge_key(t, vertex_start, &vertices, &face, e),
        );
        let edge_start = start(&edges);
        faces.split = splits(
            &faces,
            |f| t.faces.get(f).is_some(),
            |f| face_key(t, edge_start, &edges, f),
        );
        Self {
            faces,
            edges,
            vertices,
        }
    }
}

/// What the first edit made and merged, across the kinds, for resolving the next's origins.
pub(super) struct First {
    made: BTreeMap<Entity, Vec<Origin>>,
    /// Each survivor's holdings beyond itself: the entities it absorbed, then what the new
    /// entities it took in came from (`Log`'s `held` as the edit finished).
    taken: BTreeMap<Entity, Vec<Origin>>,
}

impl First {
    pub(super) fn of(c: &Changes) -> Self {
        fn kind<I: Tracked>(
            k: &EntityChanges<I>,
            made: &mut BTreeMap<Entity, Vec<Origin>>,
            taken: &mut BTreeMap<Entity, Vec<Origin>>,
        ) {
            for (id, o) in &k.created {
                made.insert((*id).into(), o.as_slice().to_vec());
            }
            for m in &k.merged {
                let held = m.absorbed.iter().map(|&a| a.origin());
                taken.insert(
                    m.survivor.into(),
                    held.chain(m.taken.iter().copied()).collect(),
                );
            }
        }
        let mut made = BTreeMap::new();
        let mut taken = BTreeMap::new();
        kind(&c.faces, &mut made, &mut taken);
        kind(&c.edges, &mut made, &mut taken);
        kind(&c.vertices, &mut made, &mut taken);
        Self { made, taken }
    }

    /// An entity of the first edit's result, in the first body's terms: a new one its
    /// origins; a kept one itself and all it took in, the entities it absorbed among them,
    /// as `Log::resolve` reads it within one edit.
    pub(super) fn own(&self, e: Entity) -> Vec<Origin> {
        if let Some(o) = self.made.get(&e) {
            o.clone()
        } else {
            let mut own = vec![Origin::of(e).unwrap_or(Origin::Free)];
            own.extend(self.taken.get(&e).into_iter().flatten());
            own
        }
    }

    /// The next edit's `origin`, in the first body's terms.
    pub(super) fn resolve(
        &self,
        origin: Origin,
        operand: &dyn Fn(Operand) -> Operand,
    ) -> Vec<Origin> {
        match origin {
            Origin::Offset(e) => self
                .own(e)
                .into_iter()
                .map(|o| match o {
                    o @ (Origin::Face(_) | Origin::Edge(_) | Origin::Vertex(_)) => {
                        o.part_of().map_or(Origin::Free, Origin::Offset)
                    }
                    other => other,
                })
                .collect(),
            Origin::Operand(k, e) => vec![Origin::Operand(operand(k), e)],
            Origin::Free => vec![Origin::Free],
            o => o.part_of().map_or_else(|| vec![o], |e| self.own(e)),
        }
    }
}

/// Where an entity went in one edit: `None` gone, else its heir (itself if it stayed).
pub(super) fn fate<I: Tracked>(c: &EntityChanges<I>) -> BTreeMap<I, Option<I>> {
    let mut to: BTreeMap<I, Option<I>> = c.removed.iter().map(|&r| (r, None)).collect();
    for m in &c.merged {
        for &a in &m.absorbed {
            to.insert(a, Some(m.survivor));
        }
    }
    to
}

/// One kind's lists composed, all but the splits.
fn compose<I: Tracked>(
    c1: EntityChanges<I>,
    c2: EntityChanges<I>,
    resolve: &impl Fn(Origin) -> Vec<Origin>,
    operand: &dyn Fn(Operand) -> Operand,
) -> EntityChanges<I> {
    let (f1, f2) = (fate(&c1), fate(&c2));
    let made1: BTreeMap<I, Origins> = c1.created.into_iter().collect();
    let made2: BTreeSet<I> = c2.created.iter().map(|(id, _)| *id).collect();
    let at2 = |x: I| f2.get(&x).copied().unwrap_or(Some(x));
    let at = |x: I| f1.get(&x).copied().unwrap_or(Some(x)).and_then(at2);
    let new = |y: I| made1.contains_key(&y) || made2.contains(&y);
    // What each entity of the result takes in beyond its own origins.
    let mut extra: BTreeMap<I, Vec<Origin>> = BTreeMap::new();
    let mut absorbed: BTreeMap<I, Vec<I>> = BTreeMap::new();
    let mut removed: Vec<I> = Vec::new();
    // The first body's entities the edits named, and where each ended.
    let named: BTreeSet<I> = f1
        .keys()
        .chain(f2.keys().filter(|x| !made1.contains_key(x)))
        .copied()
        .collect();
    for x in named {
        match at(x) {
            None => removed.push(x),
            Some(y) if y == x => {}
            Some(y) if new(y) => {
                removed.push(x);
                extra.entry(y).or_default().push(x.origin());
            }
            Some(y) => absorbed.entry(y).or_default().push(x),
        }
    }
    // The first edit's new entities merged away by the next hand on their origins.
    for (&y, o) in &made1 {
        if let Some(Some(z)) = f2.get(&y) {
            extra.entry(*z).or_default().extend(o.iter().copied());
        }
    }
    for m in &c1.merged {
        if let Some(z) = at2(m.survivor) {
            extra.entry(z).or_default().extend(m.taken.iter().copied());
        }
    }
    for m in &c2.merged {
        extra
            .entry(m.survivor)
            .or_default()
            .extend(m.taken.iter().flat_map(|&o| resolve(o)));
    }
    let mut created: Vec<(I, Vec<Origin>)> = Vec::new();
    for (&y, o) in &made1 {
        if at2(y) == Some(y) {
            created.push((y, o.iter().copied().collect()));
        }
    }
    for (y, o) in c2.created {
        created.push((y, o.iter().flat_map(|&o| resolve(o)).collect()));
    }
    let created: Vec<(I, Origins)> = {
        let mut c: Vec<(I, Origins)> = created
            .into_iter()
            .map(|(y, mut o)| {
                o.extend(extra.remove(&y).into_iter().flatten());
                (y, Origins::normal(o))
            })
            .collect();
        c.sort_by_key(|a| a.0);
        c
    };
    // A kept survivor's merge: the first body's entities it absorbed, and what the new
    // ones it took in came from.
    let mut survivors: BTreeSet<I> = absorbed.keys().copied().collect();
    survivors.extend(
        extra
            .keys()
            .copied()
            .filter(|&y| !new(y) && at(y) == Some(y)),
    );
    let merged: Vec<Merge<I>> = survivors
        .into_iter()
        .filter_map(|s| {
            let mut absorbed = absorbed.remove(&s).unwrap_or_default();
            absorbed.sort_unstable();
            absorbed.dedup();
            let mut taken: Vec<Origin> = extra
                .remove(&s)
                .unwrap_or_default()
                .into_iter()
                .filter(|&o| {
                    o != Origin::Free
                        && o != s.origin()
                        && !absorbed.iter().any(|a| a.origin() == o)
                })
                .collect();
            taken.sort_unstable();
            taken.dedup();
            (!absorbed.is_empty() || !taken.is_empty()).then_some(Merge {
                survivor: s,
                absorbed,
                taken,
            })
        })
        .collect();
    let mut touched: BTreeMap<I, Touch> = BTreeMap::new();
    for (x, t) in c1.replaced.into_iter().chain(
        c2.replaced
            .into_iter()
            .filter(|(x, _)| !made1.contains_key(x)),
    ) {
        if at(x) == Some(x) {
            let was = touched.entry(x).or_insert(t);
            *was = (*was).max(t);
        }
    }
    let mut coincident: Vec<Coincidence<I>> = c1
        .coincident
        .into_iter()
        .filter_map(|c| {
            let onto = at2(c.onto).filter(|&y| !new(y))?;
            Some(Coincidence { onto, ..c })
        })
        .chain(
            c2.coincident
                .into_iter()
                .filter(|c| !new(c.onto))
                .map(|c| Coincidence {
                    operand: operand(c.operand),
                    ..c
                }),
        )
        .collect();
    coincident.sort_unstable();
    coincident.dedup();
    removed.sort_unstable();
    removed.dedup();
    EntityChanges {
        replaced: touched.into_iter().collect(),
        created,
        merged,
        coincident,
        removed,
        split: Vec::new(),
    }
}

/// The least slot of a new entity: every entity the first body had is below it.
fn start<I: Tracked + Id>(k: &EntityChanges<I>) -> usize {
    k.created
        .iter()
        .map(|(id, _)| id.slot())
        .min()
        .unwrap_or(usize::MAX)
}

/// A face's lineage as composed: itself if the first body had it, else its origins.
fn face_lineage(faces: &EntityChanges<FaceId>, f: FaceId) -> Vec<Origin> {
    faces
        .origins(f)
        .map_or_else(|| vec![Origin::Face(f)], |o| o.as_slice().to_vec())
}

/// The splits the composed origins make, as [`Log::lineage`](super::Log) finds them.
fn splits<I: Tracked>(
    k: &EntityChanges<I>,
    live: impl Fn(I) -> bool,
    key: impl Fn(I) -> PieceKey,
) -> Vec<Split<I>> {
    let mut pieces: BTreeMap<I, Vec<I>> = BTreeMap::new();
    let named = k
        .created
        .iter()
        .map(|(id, o)| (*id, o.as_slice()))
        .chain(k.merged.iter().map(|m| (m.survivor, m.taken.as_slice())));
    for (id, o) in named {
        for f in o.iter().filter_map(|o| I::of(o.part_of()?)) {
            if f != id {
                pieces.entry(f).or_default().push(id);
            }
        }
    }
    pieces
        .into_iter()
        .filter_map(|(from, mut pieces)| {
            if live(from) {
                pieces.push(from);
            }
            pieces.sort_unstable();
            pieces.dedup();
            (pieces.len() > 1).then(|| {
                let mut keyed: Vec<(PieceKey, I)> =
                    pieces.into_iter().map(|p| (key(p), p)).collect();
                keyed.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
                Split {
                    from,
                    pieces: keyed.into_iter().map(|(_, p)| p).collect(),
                }
            })
        })
        .collect()
}
