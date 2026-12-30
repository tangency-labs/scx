// Written for solidcorex. Apache-2.0.
//! [`Changes::then`]: two edits in turn as one.

use core::convert::Infallible;
use std::collections::{BTreeMap, BTreeSet};

use super::{
    Changes, Coincidence, EntityChanges, Merge, Operand, Origin, Origins, PieceKey, Split, Touch,
    Tracked, edge_key, face_key, named_by,
};
use crate::brep::Brep;
use crate::content::{Pay, in_blocks};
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
    /// finds. A new face read through an edge or a vertex names no face. A
    /// coincidence onto an entity this edit made names no entity of the first body and is
    /// dropped. Splits follow from the composed origins, ordered as within one edit.
    #[must_use]
    pub fn then(self, next: Self, body: &Brep, operand: impl Fn(Operand) -> Operand) -> Self {
        unpaid(self.then_shared(next, body, &operand, &mut free))
    }

    /// [`Changes::then`] for a caller with a budget and a stop: `pay` is told of each piece of the work before
    /// it is done, and between any two of them, so that it can end the work there. A unit is an entry or an
    /// origin read, copied or sorted, each origin of a list as often as the list is named; or a use, an end or a
    /// fin of a piece that is put in order by what bounds it, whether or not an edit names that.
    ///
    /// # Errors
    ///
    /// The one `pay` gives; both histories are used up then.
    pub fn then_by<E>(
        self,
        next: Self,
        body: &Brep,
        operand: impl Fn(Operand) -> Operand,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        self.then_shared(next, body, &operand, &mut pay)
    }

    // Share the composition across callers with different renumbering closures.
    fn then_shared<E>(
        self,
        next: Self,
        body: &Brep,
        operand: &dyn Fn(Operand) -> Operand,
        pay: &mut Pay<'_, E>,
    ) -> Result<Self, E> {
        let first = First::of_by(&self, pay)?;
        self.composed(
            next,
            body,
            &|o, pay| first.resolve(o, operand, pay),
            operand,
            pay,
        )
    }

    /// This edit and then `next`, whose origins `resolve` gives in the first body's terms, paying for them.
    pub(super) fn composed<E>(
        self,
        next: Self,
        body: &Brep,
        resolve: &Resolve<'_, E>,
        operand: &dyn Fn(Operand) -> Operand,
        pay: &mut Pay<'_, E>,
    ) -> Result<Self, E> {
        let mut faces = compose(self.faces, next.faces, resolve, operand, pay)?;
        let mut edges = compose(self.edges, next.edges, resolve, operand, pay)?;
        let mut vertices = compose(self.vertices, next.vertices, resolve, operand, pay)?;
        let t = body.tables();
        let vertex_start = start(&vertices, pay)?;
        vertices.split = splits(
            &vertices,
            |v| t.vertices.get(v).is_some(),
            |v, _| {
                Ok(PieceKey {
                    bound: Vec::new(),
                    at: t
                        .vertices
                        .get(v)
                        .map_or_else(Vec::new, |r| vec![r.point.x, r.point.y, r.point.z]),
                    sides: Vec::new(),
                })
            },
            pay,
        )?;
        let face = |f: FaceId, pay: &mut Pay<'_, E>| face_lineage(&faces, f, pay);
        edges.split = splits(
            &edges,
            |e| t.edges.get(e).is_some(),
            |e, pay| edge_key(t, vertex_start, &vertices, &face, e, pay),
            pay,
        )?;
        let edge_start = start(&edges, pay)?;
        faces.split = splits(
            &faces,
            |f| t.faces.get(f).is_some(),
            |f, pay| face_key(t, edge_start, &edges, f, pay),
            pay,
        )?;
        Ok(Self {
            faces,
            edges,
            vertices,
        })
    }
}

/// What reads an origin of the next edit in the first body's terms, paying for each it gives before that is
/// copied.
pub(super) type Resolve<'a, E> = dyn Fn(Origin, &mut Pay<'_, E>) -> Result<Vec<Origin>, E> + 'a;

/// The payment of a caller with nothing to pay from.
#[allow(clippy::unnecessary_wraps)] // it stands in for a payment that can fail
pub(super) const fn free(_: usize) -> Result<(), Infallible> {
    Ok(())
}

/// What a work with [`free`] payment gives.
pub(super) fn unpaid<T>(done: Result<T, Infallible>) -> T {
    match done {
        Ok(done) => done,
        Err(never) => match never {},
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
        unpaid(Self::of_by(c, &mut free))
    }

    /// [`First::of`], each entry paid for with all it names before that is copied.
    pub(super) fn of_by<E>(c: &Changes, pay: &mut Pay<'_, E>) -> Result<Self, E> {
        fn kind<I: Tracked, E>(
            k: &EntityChanges<I>,
            made: &mut BTreeMap<Entity, Vec<Origin>>,
            taken: &mut BTreeMap<Entity, Vec<Origin>>,
            pay: &mut Pay<'_, E>,
        ) -> Result<(), E> {
            for (id, o) in &k.created {
                in_blocks(1 + o.as_slice().len(), pay)?;
                made.insert((*id).into(), o.as_slice().to_vec());
            }
            for m in &k.merged {
                in_blocks(1 + m.absorbed.len() + m.taken.len(), pay)?;
                let held = m.absorbed.iter().map(|&a| a.origin());
                taken.insert(
                    m.survivor.into(),
                    held.chain(m.taken.iter().copied()).collect(),
                );
            }
            Ok(())
        }
        let mut made = BTreeMap::new();
        let mut taken = BTreeMap::new();
        kind(&c.faces, &mut made, &mut taken, pay)?;
        kind(&c.edges, &mut made, &mut taken, pay)?;
        kind(&c.vertices, &mut made, &mut taken, pay)?;
        Ok(Self { made, taken })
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

    /// [`First::own`], paid for before it is copied.
    fn own_by<E>(&self, e: Entity, pay: &mut Pay<'_, E>) -> Result<Vec<Origin>, E> {
        let len = match self.made.get(&e) {
            Some(o) => o.len(),
            None => 1 + self.taken.get(&e).map_or(0, Vec::len),
        };
        in_blocks(len, pay)?;
        Ok(self.own(e))
    }

    /// The next edit's `origin`, in the first body's terms, paid for by what it stands for.
    pub(super) fn resolve<E>(
        &self,
        origin: Origin,
        operand: &dyn Fn(Operand) -> Operand,
        pay: &mut Pay<'_, E>,
    ) -> Result<Vec<Origin>, E> {
        Ok(match origin {
            Origin::Offset(e) => self
                .own_by(e, pay)?
                .into_iter()
                .map(|o| match o {
                    o @ (Origin::Face(_) | Origin::Edge(_) | Origin::Vertex(_)) => {
                        o.part_of().map_or(Origin::Free, Origin::Offset)
                    }
                    other => other,
                })
                .collect(),
            Origin::Operand(k, e) => {
                pay(1)?;
                vec![Origin::Operand(operand(k), e)]
            }
            o => {
                if let Some(e) = o.part_of() {
                    self.own_by(e, pay)?
                } else {
                    pay(1)?;
                    vec![o]
                }
            }
        })
    }
}

/// Where an entity went in one edit: `None` gone, else its heir (itself if it stayed).
pub(super) fn fate<I: Tracked>(c: &EntityChanges<I>) -> BTreeMap<I, Option<I>> {
    unpaid(fate_by(c, &mut free))
}

/// [`fate`], each entity paid for before it is read.
fn fate_by<I: Tracked, E>(
    c: &EntityChanges<I>,
    pay: &mut Pay<'_, E>,
) -> Result<BTreeMap<I, Option<I>>, E> {
    let mut to = BTreeMap::new();
    for &r in &c.removed {
        pay(1)?;
        to.insert(r, None);
    }
    for m in &c.merged {
        pay(1)?;
        for &a in &m.absorbed {
            pay(1)?;
            to.insert(a, Some(m.survivor));
        }
    }
    Ok(to)
}

/// One kind's lists composed, all but the splits, each entry and each origin paid for before it is read, and
/// each list once more before it is sorted.
fn compose<I: Tracked, E>(
    c1: EntityChanges<I>,
    c2: EntityChanges<I>,
    resolve: &Resolve<'_, E>,
    operand: &dyn Fn(Operand) -> Operand,
    pay: &mut Pay<'_, E>,
) -> Result<EntityChanges<I>, E> {
    let (f1, f2) = (fate_by(&c1, pay)?, fate_by(&c2, pay)?);
    in_blocks(c1.created.len() + c2.created.len(), pay)?;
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
    in_blocks(f1.len() + f2.len(), pay)?;
    let named: BTreeSet<I> = f1
        .keys()
        .chain(f2.keys().filter(|x| !made1.contains_key(x)))
        .copied()
        .collect();
    for x in named {
        pay(1)?;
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
    let mut created: Vec<(I, Vec<Origin>)> = Vec::new();
    for (&y, o) in &made1 {
        pay(1)?;
        match f2.get(&y) {
            Some(Some(z)) => {
                in_blocks(o.as_slice().len(), pay)?;
                extra.entry(*z).or_default().extend(o.iter().copied());
            }
            Some(None) => {}
            None => {
                in_blocks(o.as_slice().len(), pay)?;
                created.push((y, o.iter().copied().collect()));
            }
        }
    }
    for m in &c1.merged {
        pay(1)?;
        if let Some(z) = at2(m.survivor) {
            in_blocks(m.taken.len(), pay)?;
            extra.entry(z).or_default().extend(m.taken.iter().copied());
        }
    }
    for m in &c2.merged {
        pay(1)?;
        let to = extra.entry(m.survivor).or_default();
        for &o in &m.taken {
            to.extend(named_by(m.survivor.into(), o, resolve(o, pay)?));
        }
    }
    for (y, o) in c2.created {
        let mut from = Vec::new();
        for &o in &o {
            from.extend(named_by(y.into(), o, resolve(o, pay)?));
        }
        created.push((y, from));
    }
    let created: Vec<(I, Origins)> = {
        let mut c: Vec<(I, Origins)> = Vec::with_capacity(created.len());
        for (y, mut o) in created {
            o.extend(extra.remove(&y).into_iter().flatten());
            in_blocks(o.len(), pay)?;
            c.push((y, Origins::normal(o)));
        }
        c.sort_by_key(|a| a.0);
        c
    };
    // A kept survivor's merge: the first body's entities it absorbed, and what the new
    // ones it took in came from.
    in_blocks(absorbed.len() + extra.len(), pay)?;
    let mut survivors: BTreeSet<I> = absorbed.keys().copied().collect();
    survivors.extend(
        extra
            .keys()
            .copied()
            .filter(|&y| !new(y) && at(y) == Some(y)),
    );
    let mut merged: Vec<Merge<I>> = Vec::with_capacity(survivors.len());
    for s in survivors {
        let mut absorbed = absorbed.remove(&s).unwrap_or_default();
        let mut taken = extra.remove(&s).unwrap_or_default();
        in_blocks(absorbed.len() + taken.len(), pay)?;
        absorbed.sort_unstable();
        absorbed.dedup();
        taken.retain(|&o| {
            let own = o.part_of().and_then(I::of);
            o != Origin::Free && own.is_none_or(|x| x != s && absorbed.binary_search(&x).is_err())
        });
        taken.sort_unstable();
        taken.dedup();
        if !absorbed.is_empty() || !taken.is_empty() {
            merged.push(Merge {
                survivor: s,
                absorbed,
                taken,
            });
        }
    }
    let mut touched: BTreeMap<I, Touch> = BTreeMap::new();
    let both = (c1.replaced.into_iter().map(|r| (r, false)))
        .chain(c2.replaced.into_iter().map(|r| (r, true)));
    for ((x, t), second) in both {
        pay(1)?;
        // the first edit's own creations are replaced within them
        if second && made1.contains_key(&x) {
            continue;
        }
        if at(x) == Some(x) {
            let was = touched.entry(x).or_insert(t);
            *was = (*was).max(t);
        }
    }
    let mut coincident: Vec<Coincidence<I>> = Vec::new();
    for c in c1.coincident {
        pay(1)?;
        if let Some(onto) = at2(c.onto).filter(|&y| !new(y)) {
            coincident.push(Coincidence { onto, ..c });
        }
    }
    for c in c2.coincident {
        pay(1)?;
        if !new(c.onto) {
            let operand = operand(c.operand);
            coincident.push(Coincidence { operand, ..c });
        }
    }
    in_blocks(coincident.len() + removed.len(), pay)?;
    coincident.sort_unstable();
    coincident.dedup();
    removed.sort_unstable();
    removed.dedup();
    Ok(EntityChanges {
        replaced: touched.into_iter().collect(),
        created,
        merged,
        coincident,
        removed,
        split: Vec::new(),
    })
}

/// The least slot of a new entity: every entity the first body had is below it.
fn start<I: Tracked + Id, E>(k: &EntityChanges<I>, pay: &mut Pay<'_, E>) -> Result<usize, E> {
    in_blocks(k.created.len(), pay)?;
    Ok(k.created
        .iter()
        .map(|(id, _)| id.slot())
        .min()
        .unwrap_or(usize::MAX))
}

/// A face's lineage as composed: itself if the first body had it, else its origins.
fn face_lineage<E>(
    faces: &EntityChanges<FaceId>,
    f: FaceId,
    pay: &mut Pay<'_, E>,
) -> Result<Vec<Origin>, E> {
    let from = faces.origins(f).map(Origins::as_slice);
    in_blocks(from.map_or(1, <[Origin]>::len), pay)?;
    Ok(from.map_or_else(|| vec![Origin::Face(f)], <[Origin]>::to_vec))
}

/// The splits the composed origins make, as [`Log::lineage`](super::Log) finds them, each origin and piece paid
/// for before it is read; `key` pays for what it reads.
fn splits<I: Tracked, E>(
    k: &EntityChanges<I>,
    live: impl Fn(I) -> bool,
    key: impl Fn(I, &mut Pay<'_, E>) -> Result<PieceKey, E>,
    pay: &mut Pay<'_, E>,
) -> Result<Vec<Split<I>>, E> {
    let mut pieces: BTreeMap<I, Vec<I>> = BTreeMap::new();
    let named = k
        .created
        .iter()
        .map(|(id, o)| (*id, o.as_slice()))
        .chain(k.merged.iter().map(|m| (m.survivor, m.taken.as_slice())));
    for (id, o) in named {
        pay(1)?;
        for f in o {
            pay(1)?;
            if let Some(f) = f.part_of().and_then(I::of)
                && f != id
            {
                pieces.entry(f).or_default().push(id);
            }
        }
    }
    let mut out = Vec::new();
    for (from, mut pieces) in pieces {
        if live(from) {
            pieces.push(from);
        }
        in_blocks(pieces.len(), pay)?;
        pieces.sort_unstable();
        pieces.dedup();
        if pieces.len() < 2 {
            continue;
        }
        let mut keyed: Vec<(PieceKey, I)> = Vec::with_capacity(pieces.len());
        for p in pieces {
            keyed.push((key(p, pay)?, p));
        }
        keyed.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        out.push(Split {
            from,
            pieces: keyed.into_iter().map(|(_, p)| p).collect(),
        });
    }
    Ok(out)
}
