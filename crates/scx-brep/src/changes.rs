// Written for solidcorex. Apache-2.0.
//! What an edit changed (01 §2.6), returned by [`Draft::finish`](crate::Draft::finish), and
//! [`carry`], which takes an application's data across it.
//!
//! The draft records as it edits; nothing is reconstructed afterwards (01 §2.3):
//!
//! - **Created** entities are found from the ids: ids are dense and never reused, so an
//!   entity live at `finish` whose id is past the draft's first slot count is new. Adding
//!   records nothing.
//! - **Replaced** records are found by comparison: the first write through a `*_mut` call to
//!   an entity the draft started with keeps its record as it was, and `finish` compares.
//!   A write that changes nothing reports nothing, and an edge whose curve is attached anew
//!   is a [`Touch::Geometry`].
//! - **Removed** entities are listed as they are removed.
//! - **Lineage** is declared by the operation: [`Draft::derive`](crate::Draft::derive) names
//!   where a new entity came from, `merge_*` names a survivor, and
//!   [`Draft::coincident`](crate::Draft::coincident) an operand's entity landing on one of
//!   this body's. Splits follow from the origins: the pieces of `f` are `f`, if it is still
//!   there, and the new entities of `f`'s kind whose origins name it, or that a kept
//!   survivor took in ([`Merge::taken`]). A merge keeps lineage whichever entity survives:
//!   a new entity absorbed into a kept one hands it its origins, a kept one absorbed into a
//!   new one becomes an origin of it (and is listed removed).
//! - **Within one edit**, `carry` applies splits before merges; an edit whose result
//!   depends on the order (a quantity a split shares out) is two edits, carried in turn.
//!
//! The pin's notify events and its attribute store (`geom/attribute.rs`,
//! `solidcore-ops/src/provenance.rs`, READ) have no counterpart; [`Carry`] is the
//! application's rule in place of the provenance hook.
//!
//! Regions and shells are not reported: no consumer reads them yet, and [`Changes`] is
//! `#[non_exhaustive]`.

use core::cmp::Ordering;
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::error::ErrorKind;

use crate::content::{BLOCK, Pay, in_blocks};
use crate::id::{EdgeId, Entity, FaceId, IdMap, VertexId};
use crate::record::{EdgeGeom, EdgeShape, FaceRecord, UseGeom, VertexRecord};
use crate::table::{Id, Table};
use crate::tables::Tables;

mod join;
impl crate::Located for LineageError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::NotCreated { entity } => entity.loci(),
            Self::UnknownOrigin { origin } => origin.loci(),
        }
    }
}

impl crate::Located for Origin {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Face(c0) => c0.loci(),
            Self::Edge(c0) => c0.loci(),
            Self::Vertex(c0) => c0.loci(),
            Self::Offset(c0) => c0.loci(),
            Self::Operand(_, c1) => c1.loci(),
            Self::Free => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests;
mod then;

/// How a kept entity's record changed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Touch {
    /// Its boundary: a face's loops or sides, an edge's end vertices.
    Boundary,
    /// Its geometry or recorded accuracy: a face's surface, an edge's shape, a vertex's
    /// point. A record whose geometry and boundary both changed is `Geometry`.
    Geometry,
}

/// One of the operation's operands, by its place in the operation's own list of them. A
/// boolean's tool is commonly `Operand::from_raw(1)`, the body edited being operand 0.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Operand(u32);

impl Operand {
    /// The operand numbered `raw`.
    #[must_use]
    pub const fn from_raw(raw: u32) -> Self {
        Self(raw)
    }

    /// Its number.
    #[must_use]
    pub const fn raw(self) -> u32 {
        self.0
    }

    /// Its number as an index into the operation's list.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

impl fmt::Display for Operand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "operand {}", self.0)
    }
}

/// Where a new entity came from. The ids are the edited body's as it was before the edit,
/// except in `Operand`, which names an entity of another body the operation took.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Origin {
    /// Part of this face: a piece of it when its kind is a face.
    Face(FaceId),
    /// Part of this edge, or made along it (a blend face, a wall). For a new edge it always
    /// means a piece: an edge made along `e` but not lying on it (a blend's rail) names the
    /// faces it lies on, or nothing.
    Edge(EdgeId),
    /// Part of this vertex, or made at it. For a new vertex it always means a piece.
    Vertex(VertexId),
    /// An offset of this entity: a shell's inner wall, a thickened sheet's other side. Not a
    /// piece of it, so never a split.
    Offset(Entity),
    /// This entity of an operand.
    Operand(Operand, Entity),
    /// Nothing the edit started with: an intersection edge, a primitive's faces.
    Free,
}

impl Origin {
    /// The edited body's entity this origin names as a part of it: `Face`, `Edge` and
    /// `Vertex`.
    #[must_use]
    pub const fn part_of(self) -> Option<Entity> {
        match self {
            Self::Face(f) => Some(Entity::Face(f)),
            Self::Edge(e) => Some(Entity::Edge(e)),
            Self::Vertex(v) => Some(Entity::Vertex(v)),
            Self::Offset(_) | Self::Operand(..) | Self::Free => None,
        }
    }

    /// `entity` of the edited body as an origin.
    #[must_use]
    pub const fn of(entity: Entity) -> Option<Self> {
        match entity {
            Entity::Face(f) => Some(Self::Face(f)),
            Entity::Edge(e) => Some(Self::Edge(e)),
            Entity::Vertex(v) => Some(Self::Vertex(v)),
            Entity::Region(_) | Entity::Shell(_) => None,
        }
    }
}

/// A new entity's origins: sorted, without repeats, never empty. `[Free]` when nothing was
/// declared; `Free` never stands beside another origin.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Origins(Vec<Origin>);

impl fmt::Debug for Origins {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Origins").field(&self.as_slice()).finish()
    }
}

impl PartialOrd for Origins {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Origins {
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_slice().cmp(other.as_slice())
    }
}

impl Origins {
    /// From `list` in any order: sorted, deduplicated, `Free` dropped beside others. A record
    /// reader checks that `as_slice` gives back what it read, to refuse a non-canonical list.
    #[must_use]
    pub fn new(list: Vec<Origin>) -> Self {
        Self::normal(list)
    }

    /// [`Origins::new`].
    fn normal(mut list: Vec<Origin>) -> Self {
        list.sort_unstable();
        list.dedup();
        // Held empty for `[Free]`, so a free entity costs no allocation.
        list.retain(|o| *o != Origin::Free);
        Self(list)
    }

    /// `[Free]`.
    const FREE: Self = Self(Vec::new());

    /// The origins in order.
    #[must_use]
    pub fn as_slice(&self) -> &[Origin] {
        if self.0.is_empty() {
            &[Origin::Free]
        } else {
            &self.0
        }
    }

    /// The origins in order.
    pub fn iter(&self) -> core::slice::Iter<'_, Origin> {
        self.as_slice().iter()
    }

    /// Whether `origin` is one of them.
    #[must_use]
    pub fn contains(&self, origin: Origin) -> bool {
        self.as_slice().binary_search(&origin).is_ok()
    }
}

impl<'a> IntoIterator for &'a Origins {
    type Item = &'a Origin;
    type IntoIter = core::slice::Iter<'a, Origin>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Entities merged into one that keeps its id (57 §5.1).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Merge<I> {
    /// The entity that stays.
    pub survivor: I,
    /// The entities it took in, ascending. They are gone, and are not listed as removed.
    pub absorbed: Vec<I>,
    /// What the entities this edit made and then merged into it came from, sorted: such an
    /// entity has no id before or after the edit, so its lineage is handed on here. A
    /// survivor that took in only new entities has `absorbed` empty.
    pub taken: Vec<Origin>,
}

/// An operand's entity found lying on one of the body's, which takes its place (57 §5.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Coincidence<I> {
    /// The operand it belongs to.
    pub operand: Operand,
    /// Its id in the operand.
    pub entity: I,
    /// The body's entity it lies on.
    pub onto: I,
}

/// An entity cut into pieces.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Split<I> {
    /// The entity cut.
    pub from: I,
    /// Two or more pieces, `from` among them if it kept its id, in the order of 01 §2.6
    /// (research 60 P1): by the edited body's entities that bound each piece, then by where
    /// it lies.
    pub pieces: Vec<I>,
}

/// What an edit did to the entities of one kind. Every list is sorted by id.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct EntityChanges<I> {
    /// Entities that kept their id and had their record changed.
    pub replaced: Vec<(I, Touch)>,
    /// New entities, with where each came from.
    pub created: Vec<(I, Origins)>,
    /// Merges, by survivor.
    pub merged: Vec<Merge<I>>,
    /// Coincidences, by operand then operand entity.
    pub coincident: Vec<Coincidence<I>>,
    /// Entities the edit started with that are gone, other than those a kept survivor
    /// absorbed (`merged`); one merged into a new entity is here, and an origin of it.
    pub removed: Vec<I>,
    /// Splits, by the entity cut.
    pub split: Vec<Split<I>>,
}

impl<I> Default for EntityChanges<I> {
    fn default() -> Self {
        Self {
            replaced: Vec::new(),
            created: Vec::new(),
            merged: Vec::new(),
            coincident: Vec::new(),
            removed: Vec::new(),
            split: Vec::new(),
        }
    }
}

impl<I: Tracked> EntityChanges<I> {
    /// Whether nothing of this kind changed.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.replaced.is_empty()
            && self.created.is_empty()
            && self.merged.is_empty()
            && self.coincident.is_empty()
            && self.removed.is_empty()
            && self.split.is_empty()
    }

    /// The origins of the new entity `id`.
    #[must_use]
    pub fn origins(&self, id: I) -> Option<&Origins> {
        let at = self.created.binary_search_by(|(c, _)| c.cmp(&id)).ok()?;
        self.created.get(at).map(|(_, o)| o)
    }

    /// How the kept entity `id` was touched.
    #[must_use]
    pub fn touch(&self, id: I) -> Option<Touch> {
        let at = self.replaced.binary_search_by(|(r, _)| r.cmp(&id)).ok()?;
        self.replaced.get(at).map(|&(_, t)| t)
    }

    /// Every entity of the edited body's kind that `id`, an entity of the body the edit was
    /// given, went to, each once: `id` while it is live (neither removed nor absorbed; a split
    /// keeps `id` on one piece), the entity it merged into, each piece of its split, each new
    /// entity that names it as an origin, and each survivor that took in a piece of it
    /// ([`Merge::taken`]: where such a piece is all that is left, `id` is removed and no split
    /// lists it). `id` is the edited body's: an operand's entity of the same number, named by
    /// [`Origin::Operand`], is another. Empty when it is gone with nothing taking its place.
    #[must_use]
    pub fn kept(&self, id: I) -> Vec<I> {
        let absorbed = self.merged.iter().any(|m| m.absorbed.contains(&id));
        let live = (!absorbed && !self.removed.contains(&id)).then_some(id);
        let mut out: Vec<I> = Vec::new();
        let made = live
            .into_iter()
            .chain(
                self.merged
                    .iter()
                    .filter(|m| m.absorbed.contains(&id))
                    .map(|m| m.survivor),
            )
            .chain(
                self.split_of(id)
                    .into_iter()
                    .flat_map(|s| s.pieces.iter().copied()),
            )
            .chain(
                self.created
                    .iter()
                    .filter(|(_, os)| os.contains(id.origin()))
                    .map(|(c, _)| *c),
            )
            .chain(
                self.merged
                    .iter()
                    .filter(|m| m.taken.contains(&id.origin()))
                    .map(|m| m.survivor),
            );
        for g in made {
            if !out.contains(&g) {
                out.push(g);
            }
        }
        out
    }

    /// Every entity of the result that `id`, an entity of the operand `operand`, went to, each once:
    /// each new entity that names it as an origin, then each survivor that took in a piece of it
    /// ([`Merge::taken`]), both in the order of their ids. Empty when the edit left nothing of it,
    /// and when it was only found lying on an entity of the body ([`Coincidence`]). The entities of
    /// the body the edit was given are named by their own ids: ask [`EntityChanges::kept`] for those.
    pub fn from_operand(&self, operand: Operand, id: I) -> impl Iterator<Item = I> + '_ {
        let origin = Origin::Operand(operand, id.into());
        let created = self.created.iter();
        let made = created.filter_map(move |(c, os)| os.contains(origin).then_some(*c));
        let merged = self.merged.iter();
        made.chain(merged.filter_map(move |m| m.taken.contains(&origin).then_some(m.survivor)))
    }

    /// What a search through the new, the merged and the coincident entities goes through.
    pub(crate) fn searched(&self) -> usize {
        let new = self.created.iter().map(|(_, o)| 1 + o.as_slice().len());
        let merged = self.merged.iter();
        let merged = merged.map(|m| 1 + m.taken.len() + m.absorbed.len());
        new.chain(merged).sum::<usize>() + self.coincident.len()
    }

    /// [`EntityChanges::kept`] for many entities: the records read once, where `kept` searches them
    /// all for each. `charge` is asked for a unit before each entry is read, so that the caller's
    /// budget and stop end it between any two.
    ///
    /// # Errors
    ///
    /// The first `charge` gives.
    pub fn kept_index<E>(
        &self,
        mut charge: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<KeptIndex<I>, E> {
        let mut index = KeptIndex {
            gone: BTreeSet::new(),
            to: BTreeMap::new(),
        };
        let mut seen: BTreeSet<(Origin, I)> = BTreeSet::new();
        // In the order `kept` lists them.
        let mut goes = |from: Origin, to: I| {
            if seen.insert((from, to)) {
                index.to.entry(from).or_default().push(to);
            }
        };
        for &id in &self.removed {
            charge(1)?;
            index.gone.insert(id);
        }
        for m in &self.merged {
            charge(1)?;
            for &id in &m.absorbed {
                charge(1)?;
                index.gone.insert(id);
                goes(id.origin(), m.survivor);
            }
        }
        for s in &self.split {
            charge(1)?;
            for &piece in &s.pieces {
                charge(1)?;
                goes(s.from.origin(), piece);
            }
        }
        for (made, origins) in &self.created {
            for &from in origins {
                charge(1)?;
                goes(from, *made);
            }
        }
        for m in &self.merged {
            for &from in &m.taken {
                charge(1)?;
                goes(from, m.survivor);
            }
        }
        Ok(index)
    }

    /// The split of `from`.
    #[must_use]
    pub fn split_of(&self, from: I) -> Option<&Split<I>> {
        let at = self.split.binary_search_by(|s| s.from.cmp(&from)).ok()?;
        self.split.get(at)
    }

    /// Replace every origin in `created` and `merged` ([`Merge::taken`]) with what `map`
    /// returns, maintaining canonical ordering and [`Merge::taken`] invariants, and clear
    /// `coincident`. `replaced`, `removed` and `split` are left unchanged.
    pub fn map_origins(&mut self, mut map: impl FnMut(Origin) -> Vec<Origin>) {
        then::unpaid(self.map_origins_by(&mut |o, _| Ok(map(o)), &mut then::free));
    }

    /// [`EntityChanges::map_origins`], each entry paid for before it is read and `map` paying for what it
    /// gives. Where that ends it, the lists are part mapped.
    fn map_origins_by<E>(
        &mut self,
        map: &mut Mapping<'_, E>,
        pay: &mut Pay<'_, E>,
    ) -> Result<(), E> {
        for (_, origins) in &mut self.created {
            pay(1)?;
            let mut mapped = Vec::new();
            for &o in origins.iter() {
                pay(1)?;
                mapped.extend(map(o, pay)?);
            }
            *origins = Origins::normal(mapped);
        }
        for m in &mut self.merged {
            in_blocks(1 + m.absorbed.len(), pay)?;
            let mut taken = Vec::new();
            for &o in &m.taken {
                pay(1)?;
                taken.extend(map(o, pay)?);
            }
            taken.retain(|&o| o != Origin::Free && o != m.survivor.origin());
            taken.sort_unstable();
            taken.dedup();
            leave_out(&mut taken, m.absorbed.iter().map(|a| a.origin()));
            m.taken = taken;
        }
        self.merged
            .retain(|m| !m.absorbed.is_empty() || !m.taken.is_empty());
        self.coincident.clear();
        Ok(())
    }
}

/// What an origin is replaced by, paid for before it is given ([`EntityChanges::map_origins`]).
type Mapping<'m, E> = dyn FnMut(Origin, &mut Pay<'_, E>) -> Result<Vec<Origin>, E> + 'm;

/// Take the values of `out` from `list`, both ascending: one pass over the two.
fn leave_out<T: Ord>(list: &mut Vec<T>, out: impl IntoIterator<Item = T>) {
    let mut out = out.into_iter().peekable();
    list.retain(|x| {
        loop {
            match out.peek().map(|o| o.cmp(x)) {
                Some(Ordering::Less) => out.next(),
                Some(Ordering::Equal) => return false,
                Some(Ordering::Greater) | None => return true,
            };
        }
    });
}

/// Where the entities of one kind went in an edit ([`EntityChanges::kept_index`]).
#[derive(Debug, Clone)]
pub struct KeptIndex<I> {
    /// Removed or absorbed.
    gone: BTreeSet<I>,
    /// What came of each origin, each once.
    to: BTreeMap<Origin, Vec<I>>,
}

impl<I: Tracked> KeptIndex<I> {
    /// What [`EntityChanges::kept`] gives for `id`, in its order.
    pub fn of(&self, id: I) -> impl Iterator<Item = I> + '_ {
        let live = (!self.gone.contains(&id)).then_some(id);
        let to = self.to.get(&id.origin()).map_or(&[][..], Vec::as_slice);
        let others = to.iter().copied().filter(move |&g| Some(g) != live);
        live.into_iter().chain(others)
    }

    /// What [`EntityChanges::from_operand`] gives for `id` of the operand `operand`, each once.
    pub fn of_operand(&self, operand: Operand, id: I) -> impl Iterator<Item = I> + '_ {
        let to = self.to.get(&Origin::Operand(operand, id.into()));
        to.map_or(&[][..], Vec::as_slice).iter().copied()
    }
}

/// What an edit changed, by kind.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Changes {
    /// The faces.
    pub faces: EntityChanges<FaceId>,
    /// The edges.
    pub edges: EntityChanges<EdgeId>,
    /// The vertices.
    pub vertices: EntityChanges<VertexId>,
}

impl Changes {
    /// What building `body` from nothing changed: every live face, edge and vertex created,
    /// with no origin (a maker's or a loader's first edit of the empty body).
    #[must_use]
    pub fn made(body: &crate::Brep) -> Self {
        fn free<I: Tracked>(ids: impl Iterator<Item = I>) -> EntityChanges<I> {
            EntityChanges {
                created: ids.map(|id| (id, Origins::FREE)).collect(),
                ..EntityChanges::default()
            }
        }
        Self {
            faces: free(body.faces().map(crate::Face::id)),
            edges: free(body.edges().map(crate::Edge::id)),
            vertices: free(body.vertices().map(crate::Vertex::id)),
        }
    }

    /// Whether the edit changed nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.faces.is_empty() && self.edges.is_empty() && self.vertices.is_empty()
    }

    /// Replace every origin in `created` and `merged` ([`Merge::taken`]) across faces, edges
    /// and vertices with what `map` returns, and clear `coincident`.
    pub fn map_origins(&mut self, mut map: impl FnMut(Origin) -> Vec<Origin>) {
        self.faces.map_origins(&mut map);
        self.edges.map_origins(&mut map);
        self.vertices.map_origins(&mut map);
    }

    /// Replace every [`Origin::Operand`] in `created` and `merged` ([`Merge::taken`]) across
    /// faces, edges and vertices with what `map` says that operand entity stands for in the
    /// edited body, and clear `coincident`. An empty return means the entity is new (`Free`).
    pub fn map_operand_origins(&mut self, mut map: impl FnMut(Operand, Entity) -> Vec<Origin>) {
        self.map_origins(|origin| match origin {
            Origin::Operand(op, entity) => map(op, entity),
            other => vec![other],
        });
    }

    /// [`Changes::map_operand_origins`] for a caller with a budget and a stop: `pay` is told of each entry
    /// before it is read, and `map` tells the one it is given of the origins it is about to give.
    ///
    /// # Errors
    ///
    /// The first that `pay` or `map` gives; the changes are used up then.
    pub fn map_operand_origins_by<E>(
        mut self,
        mut map: impl FnMut(
            Operand,
            Entity,
            &mut dyn FnMut(usize) -> Result<(), E>,
        ) -> Result<Vec<Origin>, E>,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut map = |origin: Origin, pay: &mut Pay<'_, E>| match origin {
            Origin::Operand(op, entity) => map(op, entity, pay),
            other => Ok(vec![other]),
        };
        self.faces.map_origins_by(&mut map, &mut pay)?;
        self.edges.map_origins_by(&mut map, &mut pay)?;
        self.vertices.map_origins_by(&mut map, &mut pay)?;
        Ok(self)
    }
}

mod sealed {
    pub trait Sealed {}
    impl Sealed for crate::id::FaceId {}
    impl Sealed for crate::id::EdgeId {}
    impl Sealed for crate::id::VertexId {}
}

/// The id of a kind [`Changes`] reports: [`FaceId`], [`EdgeId`] or [`VertexId`].
pub trait Tracked:
    Copy + Ord + fmt::Debug + Send + Sync + Into<Entity> + sealed::Sealed + 'static
{
    /// `entity` if it is of this kind.
    fn of(entity: Entity) -> Option<Self>;

    /// The id as an origin of a new entity.
    fn origin(self) -> Origin;

    /// The id after `map`'s renumbering: `None` for one it dropped.
    fn renumbered(self, map: &IdMap) -> Option<Self>;
}

macro_rules! tracked {
    ($id:ident, $kind:ident, $map:ident) => {
        impl Tracked for $id {
            fn of(entity: Entity) -> Option<Self> {
                match entity {
                    Entity::$kind(id) => Some(id),
                    _ => None,
                }
            }

            fn origin(self) -> Origin {
                Origin::$kind(self)
            }

            fn renumbered(self, map: &IdMap) -> Option<Self> {
                map.$map(self)
            }
        }
    };
}

tracked!(FaceId, Face, face);
tracked!(EdgeId, Edge, edge);
tracked!(VertexId, Vertex, vertex);

impl IdMap {
    /// An application table keyed by old ids, keyed by the new: what lineage across
    /// [`Brep::compact`](crate::Brep::compact) needs, after [`carry`] across the edit.
    #[must_use]
    pub fn renumber<I: Tracked, T>(&self, table: BTreeMap<I, T>) -> BTreeMap<I, T> {
        table
            .into_iter()
            .filter_map(|(id, v)| Some((id.renumbered(self)?, v)))
            .collect()
    }
}

/// An application's rule for its data at each change: what the entity named ends up
/// holding, `None` for nothing.
pub trait Carry<T> {
    /// What a piece of an entity holding `from` holds. Every piece of a split gets it, the
    /// piece that kept the id too.
    fn split(&self, from: &T) -> Option<T>;

    /// What a merge of entities holding `values` holds: the survivor's first when it held
    /// one, then the absorbed entities' in id order. Also what a new entity with several
    /// origins holds. Never called with fewer than two.
    fn merge(&self, values: &[&T]) -> Option<T>;

    /// What `onto`, holding `onto` (if anything), holds after an operand's entity holding
    /// `from` is found lying on it.
    fn coincident(&self, onto: Option<&T>, from: &T) -> Option<T>;

    /// What an offset of an entity holding `from` holds: a copy beside it, not a piece of it
    /// (a temporary mark is not copied, a shared reference is).
    fn offset(&self, from: &T) -> Option<T>;
}

/// `own`, an application table over the edited body's entities of one kind, carried across
/// `changes` by `rule`. `operands` are the tables over the operands' entities, by
/// [`Operand`] index.
///
/// - A removed or absorbed entity's value goes; a kept one's stays, replaced or not.
/// - Each piece of a split gets `rule.split` of what was cut.
/// - A new entity takes the values of its origins of its own kind: a piece's through
///   `rule.split` if that origin was split, an offset's through `rule.offset`, an operand
///   entity's as it is. One value is taken as it is, several are merged. Origins of another
///   kind carry nothing.
/// - A survivor takes `rule.merge` of its own value, the absorbed entities', and those of
///   [`Merge::taken`] (handed on as a new entity's would be).
/// - Coincidences come last.
#[must_use]
pub fn carry<I: Tracked, T: Clone>(
    changes: &EntityChanges<I>,
    own: &BTreeMap<I, T>,
    operands: &[&BTreeMap<I, T>],
    rule: &impl Carry<T>,
) -> BTreeMap<I, T> {
    let absorbed: BTreeSet<I> = changes
        .merged
        .iter()
        .flat_map(|m| m.absorbed.iter().copied())
        .collect();
    let gone = |id: &I| changes.removed.binary_search(id).is_ok() || absorbed.contains(id);
    let split = |id: I| changes.split_of(id).is_some();
    // What an origin of the edited body hands on.
    let from_own = |id: I| -> Option<T> {
        let v = own.get(&id)?;
        if split(id) {
            rule.split(v)
        } else {
            Some(v.clone())
        }
    };
    // What an origin hands on: a part's value, an offset's, an operand entity's.
    let from = |o: Origin| -> Option<T> {
        match o {
            Origin::Offset(e) => rule.offset(&from_own(I::of(e)?)?),
            Origin::Operand(k, e) => operands.get(k.index())?.get(&I::of(e)?).cloned(),
            o => from_own(I::of(o.part_of()?)?),
        }
    };
    let mut out: BTreeMap<I, T> = own
        .iter()
        .filter(|(id, _)| !gone(id))
        .filter_map(|(&id, v)| {
            let v = if split(id) { rule.split(v)? } else { v.clone() };
            Some((id, v))
        })
        .collect();
    for (id, origins) in &changes.created {
        let values: Vec<T> = origins.into_iter().filter_map(|&o| from(o)).collect();
        let value = match values.as_slice() {
            [] => None,
            [one] => Some(one.clone()),
            many => rule.merge(&many.iter().collect::<Vec<_>>()),
        };
        if let Some(v) = value {
            out.insert(*id, v);
        }
    }
    for m in &changes.merged {
        let taken: Vec<T> = m.taken.iter().filter_map(|&o| from(o)).collect();
        let mut values: Vec<&T> = out.get(&m.survivor).into_iter().collect();
        let had_own = !values.is_empty();
        values.extend(m.absorbed.iter().filter_map(|a| own.get(a)));
        values.extend(&taken);
        if values.len() < 2 && had_own {
            continue;
        }
        let merged = match values.as_slice() {
            [] => None,
            [one] => Some((*one).clone()),
            many => rule.merge(many),
        };
        match merged {
            Some(v) => out.insert(m.survivor, v),
            None => out.remove(&m.survivor),
        };
    }
    for c in &changes.coincident {
        let Some(from) = operands
            .get(c.operand.index())
            .and_then(|t| t.get(&c.entity))
        else {
            continue;
        };
        match rule.coincident(out.get(&c.onto), from) {
            Some(v) => out.insert(c.onto, v),
            None => out.remove(&c.onto),
        };
    }
    out
}

/// Why [`Draft::derive`](crate::Draft::derive) refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LineageError {
    /// The entity given an origin is not one the draft made and still holds: the lineage of
    /// an entity the edit started with is its own id.
    NotCreated {
        /// The entity.
        entity: Entity,
    },
    /// The origin names an entity of this body the draft neither started with nor made and
    /// still holds, or a region or shell.
    UnknownOrigin {
        /// The origin.
        origin: Origin,
    },
}

impl LineageError {
    /// [`ErrorKind::Refused`]: the operation named the wrong entity.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotCreated { .. } => "not_created",
            Self::UnknownOrigin { .. } => "unknown_origin",
        }
    }
}

impl fmt::Display for LineageError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotCreated { .. } => {
                write!(f, "the entity is not one this draft made and holds")
            }
            Self::UnknownOrigin { .. } => {
                write!(f, "the origin names no entity of the edit")
            }
        }
    }
}

impl core::error::Error for LineageError {}

/// The slot counts a draft started with: an id at or past its kind's count is new.
#[derive(Debug, Clone, Copy)]
struct Start {
    faces: usize,
    edges: usize,
    vertices: usize,
}

/// The records, as they were, of the entities written so far: a bit per slot the draft
/// started with, and the records in the order first written.
#[derive(Debug, Clone)]
struct Snaps<I, S> {
    seen: Vec<u64>,
    list: Vec<(I, S)>,
}

impl<I, S> Default for Snaps<I, S> {
    fn default() -> Self {
        Self {
            seen: Vec::new(),
            list: Vec::new(),
        }
    }
}

impl<I: Id + Ord, S> Snaps<I, S> {
    /// Keeps `was()` for `id` (below `start`) unless it was kept already.
    fn keep(&mut self, id: I, start: usize, was: impl FnOnce() -> S) {
        if self.seen.is_empty() {
            self.seen = vec![0; start.div_ceil(64)];
        }
        let slot = id.slot();
        let Some(word) = self.seen.get_mut(slot / 64) else {
            return;
        };
        let bit = 1u64 << (slot % 64);
        if *word & bit == 0 {
            *word |= bit;
            self.list.push((id, was()));
        }
    }
}

/// The entities gone through between two looks at a stop, where each is but a few words.
const HEARD: usize = 64;

/// Counts one more look in `looks`, and asks `charge` for nothing before each that follows [`HEARD`]
/// others: a stop is heard there, where the work is paid for already.
pub(crate) fn heard<E>(
    looks: &mut usize,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<(), E> {
    if *looks == HEARD {
        *looks = 0;
        charge(0)?;
    }
    *looks += 1;
    Ok(())
}

/// What a draft records as it edits, for [`Changes`].
#[derive(Debug, Clone)]
pub(crate) struct Log {
    start: Start,
    /// The records, as they were, of the kept entities written so far.
    faces: Snaps<FaceId, Arc<FaceRecord>>,
    edges: Snaps<EdgeId, EdgeGeom>,
    vertices: Snaps<VertexId, VertexRecord>,
    /// Entities the draft started with, removed (not absorbed), in the order removed.
    removed: Vec<Entity>,
    /// Declared origins of new entities, already resolved to the edit's own.
    origins: BTreeMap<Entity, Vec<Origin>>,
    /// Absorbed entity to survivor.
    heirs: BTreeMap<Entity, Entity>,
    /// What each entity the draft started with has taken in by merges so far, as origins:
    /// the entities it absorbed and the origins of new entities it absorbed.
    held: BTreeMap<Entity, Vec<Origin>>,
    coincident: Vec<(Operand, Entity, Entity)>,
}

impl Log {
    pub(crate) fn new(t: &Tables) -> Self {
        Self {
            start: Start {
                faces: t.faces.slots(),
                edges: t.edges.slots(),
                vertices: t.vertices.slots(),
            },
            faces: Snaps::default(),
            edges: Snaps::default(),
            vertices: Snaps::default(),
            removed: Vec::new(),
            origins: BTreeMap::new(),
            heirs: BTreeMap::new(),
            held: BTreeMap::new(),
            coincident: Vec::new(),
        }
    }

    /// Whether the draft started with this slot of `entity`'s kind (it may since be gone).
    /// Regions and shells are not tracked: never.
    pub(crate) const fn started_with(&self, entity: Entity) -> bool {
        match entity {
            Entity::Face(f) => f.index() < self.start.faces,
            Entity::Edge(e) => e.index() < self.start.edges,
            Entity::Vertex(v) => v.index() < self.start.vertices,
            Entity::Region(_) | Entity::Shell(_) => false,
        }
    }

    /// The records, as they were, of the faces the draft started with that it wrote.
    pub(crate) fn faces_were(&self) -> &[(FaceId, Arc<FaceRecord>)] {
        &self.faces.list
    }

    /// The edge as the draft started with it, where it was written since.
    pub(crate) fn edge_was(&self, id: EdgeId) -> Option<&EdgeGeom> {
        self.edges.list.iter().find(|x| x.0 == id).map(|x| &x.1)
    }

    /// Whether `entity` took another in by a merge.
    pub(crate) fn took_in(&self, entity: Entity) -> bool {
        self.heirs.values().any(|&x| x == entity)
    }

    /// Before the first write to a face the draft started with: keeps the record.
    pub(crate) fn face_written(&mut self, id: FaceId, face: &Arc<FaceRecord>) {
        if id.index() < self.start.faces {
            self.faces.keep(id, self.start.faces, || Arc::clone(face));
        }
    }

    /// The faces the draft started with that were written, in the order first written, and then a
    /// slot for each face added since, of the draft's `slots`: one removed is still named.
    pub(crate) fn faces_written(&self, slots: usize) -> impl Iterator<Item = FaceId> + '_ {
        let new = (self.start.faces..slots).filter_map(|s| u32::try_from(s).ok());
        (self.faces.list.iter().map(|(id, _)| *id)).chain(new.map(FaceId::from_slot))
    }

    /// Before the first write to an edge's geometry part: keeps it, without its cells.
    pub(crate) fn edge_written(&mut self, id: EdgeId, geom: &EdgeGeom) {
        if id.index() < self.start.edges {
            self.edges.keep(id, self.start.edges, || EdgeGeom {
                shape: geom.shape.clone(),
                ends: geom.ends,
                accuracy: geom.accuracy.clone(),
                cells: crate::cells::EdgeCells::default(),
            });
        }
    }

    /// Before the first write to a vertex.
    pub(crate) fn vertex_written(&mut self, id: VertexId, vertex: &VertexRecord) {
        if id.index() < self.start.vertices {
            self.vertices
                .keep(id, self.start.vertices, || vertex.clone());
        }
    }

    /// `entity` was removed.
    pub(crate) fn removed(&mut self, entity: Entity) {
        if self.started_with(entity) {
            self.removed.push(entity);
        }
    }

    /// `absorbed` was merged into `survivor`, which takes what it held: a new entity's
    /// origins, or an old one and what it took in.
    pub(crate) fn absorbed(&mut self, absorbed: Entity, survivor: Entity) {
        let what = if self.started_with(absorbed) {
            let mut what: Vec<Origin> = Origin::of(absorbed).into_iter().collect();
            what.extend(self.held.remove(&absorbed).unwrap_or_default());
            what
        } else {
            self.origins.remove(&absorbed).unwrap_or_default()
        };
        let into = if self.started_with(survivor) {
            &mut self.held
        } else {
            &mut self.origins
        };
        into.entry(survivor).or_default().extend(what);
        self.heirs.insert(absorbed, survivor);
    }

    /// `origin`, resolved: an origin naming a new entity stands for that entity's origins
    /// as they are now, and one naming a survivor of a merge for it and what it took in.
    pub(crate) fn resolve(&self, origin: Origin) -> Vec<Origin> {
        let own = |e: Entity| {
            if self.started_with(e) {
                let mut own = vec![Origin::of(e).unwrap_or(Origin::Free)];
                own.extend(self.held.get(&e).into_iter().flatten());
                own
            } else {
                self.origins
                    .get(&e)
                    .cloned()
                    .unwrap_or_else(|| vec![Origin::Free])
            }
        };
        match origin {
            Origin::Offset(e) => own(e)
                .into_iter()
                .map(|o| match o {
                    o @ (Origin::Face(_) | Origin::Edge(_) | Origin::Vertex(_)) => {
                        o.part_of().map_or(Origin::Free, Origin::Offset)
                    }
                    other => other,
                })
                .collect(),
            o => match o.part_of() {
                Some(e) => own(e),
                None => vec![o],
            },
        }
    }

    /// Gives the new `entity` the resolved `origins`.
    pub(crate) fn derive(&mut self, entity: Entity, origins: Vec<Origin>) {
        self.origins.entry(entity).or_default().extend(origins);
    }

    /// `made` are parts taken off `from`: each origin `from` stands for ([`Log::resolve`]) goes to the
    /// parts that `holds` it. It stays with `from` where that does too, or where none of them does. What an
    /// old entity absorbed before is found by its merge, straight or through another: that leads to `from`
    /// where it stays there, else to the first part that holds it.
    ///
    /// Where each old entity went is read before any is sent elsewhere, and each that had come to `from` is
    /// sent by itself: what came through one that goes to a part does not go along.
    ///
    /// `charge` comes before the origins are read, each with every part, and before each merge followed,
    /// which is once. It is asked for nothing after each [`HEARD`] looks at an origin and a part, and once
    /// more before anything is recorded.
    ///
    /// # Errors
    ///
    /// What `charge` answers; nothing is recorded then.
    pub(crate) fn parted<E>(
        &mut self,
        from: Entity,
        made: &[Entity],
        mut holds: impl FnMut(Origin, Entity) -> bool,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<(), E> {
        let own = self.started_with(from);
        let lists = if own { &self.held } else { &self.origins };
        let asked = (lists.get(&from).map_or(0, Vec::len) + 1).saturating_mul(made.len() + 1);
        charge(u64::try_from(asked).unwrap_or(u64::MAX))?;
        let all = Origin::of(from).map_or_default(|o| self.resolve(o));
        let mut given: Vec<(Entity, Vec<Origin>)> = made.iter().map(|&p| (p, Vec::new())).collect();
        let mut stays: Vec<Origin> = Vec::new();
        let mut sent: Vec<(Entity, Entity)> = Vec::new();
        // whether an old entity had come to `from`
        let mut came: BTreeMap<Entity, bool> = BTreeMap::new();
        let mut looks = 0;
        for (i, &o) in all.iter().enumerate() {
            let mut first = None;
            for (part, list) in &mut given {
                heard(&mut looks, &mut charge)?;
                if holds(o, *part) {
                    list.push(o);
                    first = first.or(Some(*part));
                }
            }
            heard(&mut looks, &mut charge)?;
            let to = first.filter(|_| !holds(o, from)).unwrap_or(from);
            // the first of an old entity's is its own id, which it did not take in
            if to == from && !(own && i == 0) {
                stays.push(o);
            }
            let Some(e) = o.part_of() else {
                continue;
            };
            let (mut at, mut passed) = (e, Vec::new());
            let here = loop {
                if at == from {
                    break !passed.is_empty();
                }
                if let Some(&known) = came.get(&at) {
                    break known;
                }
                let Some(&next) = self.heirs.get(&at) else {
                    break false;
                };
                charge(1)?;
                passed.push(at);
                at = next;
            };
            came.extend(passed.into_iter().map(|x| (x, here)));
            if here {
                sent.push((e, to));
            }
        }
        charge(0)?;
        for (part, list) in given {
            self.derive(part, list);
        }
        let lists = if own {
            &mut self.held
        } else {
            &mut self.origins
        };
        if let Some(list) = lists.get_mut(&from) {
            *list = stays;
        }
        self.heirs.extend(sent);
        Ok(())
    }

    /// An operand's `entity` lies on `onto`.
    pub(crate) fn coincident(&mut self, operand: Operand, entity: Entity, onto: Entity) {
        self.coincident.push((operand, entity, onto));
    }

    /// The records kept and the entities named, without going through them.
    pub(crate) fn records(&self) -> usize {
        self.faces.list.len()
            + self.edges.list.len()
            + self.vertices.list.len()
            + self.removed.len()
            + self.heirs.len()
            + self.coincident.len()
            + self.origins.len()
            + self.held.len()
    }

    /// What one pass over the history goes through: the records kept, and the entities and origins named.
    pub(crate) fn entries(&self) -> usize {
        let named = |m: &BTreeMap<Entity, Vec<Origin>>| m.values().map(Vec::len).sum::<usize>();
        self.records() + named(&self.origins) + named(&self.held)
    }

    /// The edges the draft started with that it wrote, as they were.
    pub(crate) fn edges_were(&self) -> &[(EdgeId, EdgeGeom)] {
        &self.edges.list
    }

    /// How many merges took an entity in.
    pub(crate) fn merges(&self) -> usize {
        self.heirs.len()
    }

    /// The changes from the draft's start to `t`. `pay` is told of the entries read on top of a few
    /// passes over the tables and [`Log::entries`]: the steps from merge to merge, and what the order
    /// of the pieces is read from; and of none, to hear a stop, in the course of those passes.
    ///
    /// # Errors
    ///
    /// Of `pay` alone.
    pub(crate) fn changes<E>(&self, t: &Tables, pay: &mut Pay<'_, E>) -> Result<Changes, E> {
        let vertex = |v: VertexId, _: &mut Pay<'_, E>| {
            Ok(PieceKey {
                bound: Vec::new(),
                at: t
                    .vertices
                    .get(v)
                    .map_or_default(|r| vec![r.point.x, r.point.y, r.point.z]),
                sides: Vec::new(),
            })
        };
        let vertices = self.lineage(&t.vertices, self.start.vertices, vertex, pay)?;
        let vertices = with_touches(vertices, &self.vertices, &t.vertices, vertex_touch, pay)?;
        // A face's lineage as declared: the faces' own lineage is found after the edges'.
        let face = |f: FaceId, pay: &mut Pay<'_, E>| {
            if f.index() < self.start.faces {
                return Ok(vec![Origin::Face(f)]);
            }
            let Some(from) = self.origins.get(&f.into()) else {
                return Ok(vec![Origin::Free]);
            };
            in_blocks(from.len(), pay)?;
            Ok(from.clone())
        };
        let edge = |e: EdgeId, pay: &mut Pay<'_, E>| {
            edge_key(t, self.start.vertices, &vertices, &face, e, pay)
        };
        let edges = self.lineage(&t.edges, self.start.edges, edge, pay)?;
        let edges = with_touches(edges, &self.edges, &t.edges, edge_touch, pay)?;
        let key = |f: FaceId, pay: &mut Pay<'_, E>| face_key(t, self.start.edges, &edges, f, pay);
        let faces = self.lineage(&t.faces, self.start.faces, key, pay)?;
        let faces = with_touches(faces, &self.faces, &t.faces, face_touch, pay)?;
        Ok(Changes {
            faces,
            edges,
            vertices,
        })
    }

    /// Everything but the touches, for one kind.
    fn lineage<I: Tracked + Id, R, E>(
        &self,
        table: &Table<I, R>,
        start: usize,
        key: impl Fn(I, &mut Pay<'_, E>) -> Result<PieceKey, E>,
        pay: &mut Pay<'_, E>,
    ) -> Result<EntityChanges<I>, E> {
        let live = |id: I| table.get(id).is_some();
        let before = |id: I| id.slot() < start;
        let mut origins: BTreeMap<I, Vec<Origin>> = BTreeMap::new();
        for (n, (&e, o)) in self.origins.iter().enumerate() {
            if n % HEARD == 0 {
                pay(0)?;
            }
            if let Some(id) = I::of(e) {
                origins.insert(id, o.clone());
            }
        }
        let heir = |mut id: I, pay: &mut Pay<'_, E>| {
            while let Some(next) = self.heirs.get(&id.into()).and_then(|&e| I::of(e)) {
                pay(1)?;
                id = next;
            }
            Ok(id)
        };
        let mut removed: Vec<I> = self.removed.iter().filter_map(|&e| I::of(e)).collect();
        let mut merged: BTreeMap<I, Vec<I>> = BTreeMap::new();
        for &a in self.heirs.keys() {
            pay(0)?;
            let Some(a) = I::of(a).filter(|&a| before(a)) else {
                continue;
            };
            let t = heir(a, pay)?;
            if !live(t) {
                removed.push(a);
            } else if before(t) {
                merged.entry(t).or_default().push(a);
            } else {
                // Gone into a new entity, which names it as an origin: no merge lists it.
                removed.push(a);
                origins.entry(t).or_default().push(a.origin());
            }
        }
        removed.sort_unstable();
        let mut created: Vec<(I, Origins)> =
            Vec::with_capacity(table.slots().saturating_sub(start));
        for slot in start..table.slots() {
            if slot % HEARD == 0 {
                pay(0)?;
            }
            let Some((id, _)) = table.at(slot) else {
                continue;
            };
            let o = if origins.is_empty() {
                Origins::FREE
            } else {
                origins.remove(&id).map_or(Origins::FREE, Origins::normal)
            };
            created.push((id, o));
        }
        // Each list in order, so that whether it holds an entity is found without going through it.
        for absorbed in merged.values_mut() {
            pay(0)?;
            absorbed.sort_unstable();
        }
        // What new entities merged into a kept survivor came from: its holdings less the
        // old entities it absorbed, which `absorbed` lists.
        let mut taken: BTreeMap<I, Vec<Origin>> = BTreeMap::new();
        for (&s, held) in &self.held {
            pay(0)?;
            let Some(s) = I::of(s).filter(|&s| live(s) && !self.heirs.contains_key(&s.into()))
            else {
                continue;
            };
            let absorbed = merged.get(&s).map_or(&[][..], Vec::as_slice);
            let mut new: Vec<Origin> = Vec::new();
            // Each origin is looked for among the absorbed ones, and a stop heard between blocks.
            for some in held.chunks(BLOCK) {
                pay(some.len())?;
                new.extend(some.iter().copied().filter(|&o| {
                    let old = || {
                        o.part_of()
                            .and_then(I::of)
                            .is_some_and(|o| absorbed.binary_search(&o).is_ok())
                    };
                    o != Origin::Free && o != s.origin() && !old()
                }));
            }
            new.sort_unstable();
            new.dedup();
            if !new.is_empty() {
                merged.entry(s).or_default();
                taken.insert(s, new);
            }
        }
        let merged: Vec<Merge<I>> = merged
            .into_iter()
            .map(|(survivor, absorbed)| Merge {
                survivor,
                absorbed,
                taken: taken.remove(&survivor).unwrap_or_default(),
            })
            .collect();
        let mut coincident: Vec<Coincidence<I>> = Vec::new();
        for &(operand, entity, onto) in &self.coincident {
            pay(0)?;
            let (Some(entity), Some(onto)) = (I::of(entity), I::of(onto)) else {
                continue;
            };
            let onto = heir(onto, pay)?;
            if live(onto) {
                coincident.push(Coincidence {
                    operand,
                    entity,
                    onto,
                });
            }
        }
        coincident.sort_unstable();
        coincident.dedup();
        // The pieces of each entity cut: created entities naming it as a part, and kept
        // survivors that took in a new entity naming it.
        let mut pieces: BTreeMap<I, Vec<I>> = BTreeMap::new();
        let named = created
            .iter()
            .map(|(id, o)| (*id, o.as_slice()))
            .chain(merged.iter().map(|m| (m.survivor, m.taken.as_slice())));
        for (n, (id, o)) in named.enumerate() {
            if n % HEARD == 0 {
                pay(0)?;
            }
            for (n, o) in o.iter().enumerate() {
                if n % HEARD == HEARD - 1 {
                    pay(0)?;
                }
                if let Some(f) = o.part_of().and_then(I::of).filter(|&f| f != id) {
                    pieces.entry(f).or_default().push(id);
                }
            }
        }
        let mut split: Vec<Split<I>> = Vec::new();
        for (from, mut pieces) in pieces {
            if live(from) {
                pieces.push(from);
            }
            if pieces.len() < 2 {
                continue;
            }
            let mut keyed: Vec<(PieceKey, I)> = Vec::with_capacity(pieces.len());
            for p in pieces {
                keyed.push((key(p, pay)?, p));
            }
            keyed.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            split.push(Split {
                from,
                pieces: keyed.into_iter().map(|(_, p)| p).collect(),
            });
        }
        Ok(EntityChanges {
            replaced: Vec::new(),
            created,
            merged,
            coincident,
            removed,
            split,
        })
    }
}

/// `changes` with the touches of the kept entities written, from their records as they were.
fn with_touches<I: Tracked + Id, R, S, E>(
    mut changes: EntityChanges<I>,
    before: &Snaps<I, S>,
    table: &Table<I, R>,
    touch: impl Fn(&S, &R) -> Option<Touch>,
    pay: &mut Pay<'_, E>,
) -> Result<EntityChanges<I>, E> {
    changes.replaced = Vec::new();
    for (id, was) in &before.list {
        pay(0)?;
        if let Some(how) = table.get(*id).and_then(|now| touch(was, now)) {
            changes.replaced.push((*id, how));
        }
    }
    // In id order: each entity was kept once, in the order first written.
    changes.replaced.sort_unstable_by_key(|&(id, _)| id);
    Ok(changes)
}

fn face_touch(was: &Arc<FaceRecord>, now: &Arc<FaceRecord>) -> Option<Touch> {
    if was.surface != now.surface {
        Some(Touch::Geometry)
    } else if was.loops != now.loops || was.sides != now.sides {
        Some(Touch::Boundary)
    } else {
        None
    }
}

fn edge_touch(was: &EdgeGeom, now: &EdgeGeom) -> Option<Touch> {
    if was.shape != now.shape || was.accuracy != now.accuracy {
        Some(Touch::Geometry)
    } else if was.ends != now.ends {
        Some(Touch::Boundary)
    } else {
        None
    }
}

fn vertex_touch(was: &VertexRecord, now: &VertexRecord) -> Option<Touch> {
    (was != now).then_some(Touch::Geometry)
}

/// A piece's place among its split's pieces (01 §2.6, research 60 P1): the edited body's
/// entities that bound it, then where it lies, compared exactly, then (for an edge) the
/// lineage of the faces using it, which tells apart pieces of a non-manifold edge with the
/// same ends and interval.
#[derive(Debug, Default)]
struct PieceKey {
    bound: Vec<Origin>,
    at: Vec<f64>,
    sides: Vec<Origin>,
}

impl PartialEq for PieceKey {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for PieceKey {}

impl PartialOrd for PieceKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for PieceKey {
    fn cmp(&self, other: &Self) -> Ordering {
        self.bound
            .cmp(&other.bound)
            .then_with(|| {
                let pairs = self.at.iter().zip(&other.at);
                pairs
                    .map(|(a, b)| a.total_cmp(b))
                    .find(|o| o.is_ne())
                    .unwrap_or_else(|| self.at.len().cmp(&other.at.len()))
            })
            .then_with(|| self.sides.cmp(&other.sides))
    }
}

/// What `id` stands for in a piece key: itself if the edit started with it, else its
/// origins; a unit of `pay` for each, before it is copied.
fn bounding<I: Tracked, E>(
    id: I,
    start: usize,
    slot: usize,
    kind: &EntityChanges<I>,
    pay: &mut Pay<'_, E>,
) -> Result<Vec<Origin>, E> {
    if slot < start {
        pay(1)?;
        return Ok(vec![id.origin()]);
    }
    let from = kind.origins(id).map_or(&[][..], Origins::as_slice);
    in_blocks(from.len(), pay)?;
    Ok(from.to_vec())
}

/// A face piece's key: the lineage of its edges, then its uses' uv midpoints, sorted. Every use of the
/// boundary is read, and paid for before it is.
fn face_key<E>(
    t: &Tables,
    edge_start: usize,
    edges: &EntityChanges<EdgeId>,
    f: FaceId,
    pay: &mut Pay<'_, E>,
) -> Result<PieceKey, E> {
    let Some(face) = t.faces.get(f) else {
        return Ok(PieceKey::default());
    };
    let mut bound: Vec<Origin> = Vec::new();
    let mut points: Vec<[f64; 2]> = Vec::new();
    for u in face.loops.iter().flat_map(|l| &l.uses) {
        pay(1)?;
        bound.extend(bounding(u.edge, edge_start, u.edge.index(), edges, pay)?);
        let p = match &u.geom {
            UseGeom::Pcurve { curve, interval } => curve.point(interval.mid()),
            UseGeom::Point(p) => *p,
        };
        points.push([p.x, p.y]);
    }
    bound.sort_unstable();
    bound.dedup();
    points.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    Ok(PieceKey {
        bound,
        at: points.into_iter().flatten().collect(),
        sides: Vec::new(),
    })
}

/// An edge piece's key: the lineage of its ends, then its interval, then the lineage of
/// its fins' faces, which `face` gives and pays for. Each end and fin is paid for before it is read.
fn edge_key<E>(
    t: &Tables,
    vertex_start: usize,
    vertices: &EntityChanges<VertexId>,
    face: &impl Fn(FaceId, &mut Pay<'_, E>) -> Result<Vec<Origin>, E>,
    e: EdgeId,
    pay: &mut Pay<'_, E>,
) -> Result<PieceKey, E> {
    let Some(geom) = t.edges.get(e) else {
        return Ok(PieceKey::default());
    };
    let mut bound: Vec<Origin> = Vec::new();
    for &v in &geom.ends {
        pay(1)?;
        bound.extend(bounding(v, vertex_start, v.index(), vertices, pay)?);
    }
    bound.sort_unstable();
    bound.dedup();
    let at = match &geom.shape {
        EdgeShape::Curve { interval, .. } => vec![interval.min(), interval.max()],
        EdgeShape::Collapsed => Vec::new(),
    };
    let mut sides: Vec<Origin> = Vec::new();
    for fin in t.adjacency.get(e).into_iter().flat_map(|a| &a.fins) {
        pay(1)?;
        sides.extend(face(fin.face, pay)?);
    }
    sides.sort_unstable();
    sides.dedup();
    Ok(PieceKey { bound, at, sides })
}
