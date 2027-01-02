// Written for solidcorex. Apache-2.0.
//! The persistent identifiers a caller hands in ([`WriteOptions::ids`](super::WriteOptions::ids)),
//! written after everything else of the file, which keeps its numbers (but where the seam of a
//! sphere, whole or with holes across it, carries one: it is written then, as for PMI), as `V4_UUID_ATTRIBUTE`, `V5_UUID_ATTRIBUTE` and
//! `UUID_RELATIONSHIP` (AP242 edition 4; [`crate::ids`] reads them back and names the practice
//! they follow).
//!
//! The caller says which UUID stands on what; the kernel makes none and hashes nothing. What an
//! identifier stands on is said in the caller's terms ([`Target`]), and it goes where the
//! practice wants it: a product on its `PRODUCT_DEFINITION_SHAPE`, a version on its
//! `PRODUCT_DEFINITION` (§4.3.1), a use of a part on its `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, a body
//! on its solids and surface model, a face or an edge on its `ADVANCED_FACE` or `EDGE_CURVE`, a
//! datum on its `DATUM_FEATURE` and not its `DATUM` (§4.3.2). A vertex takes none (§4.3.3).
//!
//! **Which.** Decided before the file is begun, as for the PMI records ([`super::pmi`]): what
//! does not write in any edition is out first and asks for none, the rest need edition 4, and in
//! a lower one that is named all of them are out. Each is listed with its cause
//! ([`Written::omitted`](super::Written::omitted)) or refuses the file. What stays means
//! what it meant: an identifier goes whole, never with fewer items than it was given, and of two
//! of the same UUID neither is written.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, VertexId};
use scx_p21::Writer;
use scx_p21::exchange::{Instance, Param};
use scx_p21::protocol::Ap242Edition;

use super::edition::{Element, Needs, Taken};
use super::error::{IdCause, IdPlace};
use super::topology::{Named, writable};
use super::{Part, WriteError, pmi, refs, s};
use crate::ids::{Relationship, Version, is_uuid, key};
use crate::pmi::{Item, On, Record};

/// The first edition with the entities written here.
const NEEDS: Ap242Edition = Ap242Edition::Fourth;

/// The line of `FILE_DESCRIPTION` that says which practice a file with identifiers follows
/// (§3: it shall be there).
pub const PRACTICE: &str = "CAx-IF Rec.Pracs.---Persistent IDs---1.8---2026-03-13";

/// The identifiers of a file and what it says of them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Ids {
    /// The identifiers, written in this order.
    pub identifiers: Vec<Identifier>,
    /// How UUIDs stand to one another, written in this order. Neither UUID of a relationship has
    /// to be among `identifiers`: what a face was split from is in an earlier file.
    pub relationships: Vec<Relationship>,
}

/// A UUID and what it stands on.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Identifier {
    /// The UUID's 36 characters, written as they are.
    pub uuid: String,
    /// Which entity holds it. A UUID another system made keeps the kind its file gave it, also
    /// where the version digit in the text says otherwise.
    pub version: Version,
    /// What it stands on: one item, or the several that are one thing to the designer (the two
    /// halves of a hole's cylinder). They have no order.
    pub on: Vec<Target>,
}

/// What an identifier is handed in for.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Target {
    /// The product a part is.
    Product {
        /// The index of the part in the list of parts.
        part: usize,
    },
    /// The version of the product that the file holds.
    Version {
        /// The index of the part.
        part: usize,
    },
    /// A use of a part in another: a placed child.
    Occurrence {
        /// The index of the part that has the child.
        part: usize,
        /// The index of the child in its children.
        child: usize,
    },
    /// A whole body: its solids and its surface model, which are one thing to the designer.
    Body {
        /// The index of the part.
        part: usize,
        /// The index of the body in the part's bodies.
        body: usize,
    },
    /// A face or an edge of a body of a part.
    Item {
        /// The index of the part.
        part: usize,
        /// The item, its body the index in the part's bodies.
        on: On,
    },
    /// A record of a part's PMI. A composite tolerance's identifier stands on its top frame.
    Record {
        /// The index of the part.
        part: usize,
        /// The record in the part's PMI.
        record: Record,
    },
}

impl Target {
    const fn part(&self) -> usize {
        match *self {
            Self::Product { part }
            | Self::Version { part }
            | Self::Occurrence { part, .. }
            | Self::Body { part, .. }
            | Self::Item { part, .. }
            | Self::Record { part, .. } => part,
        }
    }

    /// The same of the part `to`.
    pub(super) fn of_part(mut self, to: usize) -> Self {
        match &mut self {
            Self::Product { part }
            | Self::Version { part }
            | Self::Occurrence { part, .. }
            | Self::Body { part, .. }
            | Self::Item { part, .. }
            | Self::Record { part, .. } => *part = to,
        }
        self
    }
}

impl Ids {
    /// The part of the first item that what is at `at` stands on.
    pub(super) fn part(&self, at: IdPlace) -> Option<usize> {
        match at {
            IdPlace::Identifier(k) => Some(self.identifiers.get(k)?.on.first()?.part()),
            IdPlace::Relationship(_) => None,
        }
    }

    /// How many identifiers and relationships there are.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.identifiers.len() + self.relationships.len()
    }

    /// Whether there is nothing to write.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// The identifiers of one of several files ([`write_files`](super::write_files)), and the place
/// of each among all that were handed in.
#[derive(Default)]
pub(super) struct Share {
    pub ids: Ids,
    /// By the index in `ids.identifiers`. The relationships are all in one file, in their places.
    places: Vec<usize>,
}

impl Share {
    fn push(&mut self, at: usize, identifier: Identifier) {
        self.places.push(at);
        self.ids.identifiers.push(identifier);
    }

    /// The place among all of what is at `at` in this file.
    pub fn place(&self, at: IdPlace) -> IdPlace {
        match at {
            IdPlace::Identifier(k) => IdPlace::Identifier(self.places.get(k).copied().unwrap_or(k)),
            IdPlace::Relationship(_) => at,
        }
    }
}

/// `ids` over the files of an assembly: the structure file's, and those of each part of `own`,
/// which has a file of its own and is part 0 there.
///
/// An identifier goes whole into each file that has everything it stands on. That is one file,
/// but for a product or a version, which both the part's file and the structure file hold. All
/// others go to the structure file, which lists them: those on items of several files, those on
/// nothing, and those of a UUID given twice, which no file alone would find out. So do all
/// relationships, as they stand on no part and a circle shows only where all are together.
pub(super) fn share(ids: &Ids, own: &BTreeSet<usize>) -> (Share, BTreeMap<usize, Share>) {
    let mut structure = Share::default();
    structure.ids.relationships.clone_from(&ids.relationships);
    let mut files: BTreeMap<usize, Share> = BTreeMap::new();
    let given = times_given(ids);
    for (k, id) in ids.identifiers.iter().enumerate() {
        let part = id.on.first().map(Target::part);
        let part = part.filter(|p| {
            own.contains(p)
                && given.get(&key(&id.uuid)).is_none_or(|n| *n < 2)
                && id
                    .on
                    .iter()
                    .all(|t| t.part() == *p && !matches!(t, Target::Occurrence { .. }))
        });
        if let Some(part) = part {
            let on = id.on.iter().map(|t| t.clone().of_part(0)).collect();
            files
                .entry(part)
                .or_default()
                .push(k, Identifier { on, ..id.clone() });
        }
        let in_structure =
            |t: &Target| matches!(t, Target::Product { .. } | Target::Version { .. });
        if part.is_none() || id.on.iter().all(in_structure) {
            structure.push(k, id.clone());
        }
    }
    (structure, files)
}

/// How often each UUID is handed in as one's own, whatever its case.
fn times_given(ids: &Ids) -> BTreeMap<String, usize> {
    let mut given = BTreeMap::new();
    let own = ids.identifiers.iter().map(|i| &i.uuid);
    for uuid in own.chain(ids.relationships.iter().map(|r| &r.uuid)) {
        *given.entry(key(uuid)).or_default() += 1;
    }
    given
}

/// The identifiers and relationships that go into the file, each with its index in its list, and
/// why the others do not.
pub(super) struct Held<'a> {
    identifiers: Vec<(usize, &'a Identifier)>,
    relationships: Vec<(usize, &'a Relationship)>,
    /// The edges the identifiers stand on, by part and body.
    edges: BTreeMap<(usize, usize), Vec<EdgeId>>,
    /// In the order they were handed in.
    pub left: Vec<(IdPlace, IdCause)>,
}

impl<'a> Held<'a> {
    /// Those of `ids` that write on what is written of `parts`: of the parts in `records`, their
    /// bodies and the records there.
    pub fn check(
        ids: &'a Ids,
        parts: &[Part<'_>],
        records: &BTreeMap<usize, pmi::Held<'_>>,
    ) -> Self {
        let mut out = Self {
            identifiers: Vec::new(),
            relationships: Vec::new(),
            edges: BTreeMap::new(),
            left: Vec::new(),
        };
        if ids.is_empty() {
            return out;
        }
        let given = times_given(ids);
        let once = |uuid: &str| {
            if !is_uuid(uuid) {
                Err(IdCause::NotAUuid {
                    text: uuid.to_owned(),
                })
            } else if given.get(&key(uuid)).is_some_and(|n| *n > 1) {
                Err(IdCause::Repeated {
                    uuid: uuid.to_owned(),
                })
            } else {
                Ok(())
            }
        };
        let mut there = There::new(parts, records);
        for (k, id) in ids.identifiers.iter().enumerate() {
            let mut stands = || {
                if id.on.is_empty() {
                    return Err(IdCause::NoItems);
                }
                id.on.iter().try_for_each(|t| there.has(t))
            };
            match once(&id.uuid).and_then(|()| stands()) {
                Ok(()) => out.identifiers.push((k, id)),
                Err(cause) => out.left.push((IdPlace::Identifier(k), cause)),
            }
        }
        for t in out.identifiers.iter().flat_map(|(_, i)| &i.on) {
            if let Target::Item { part, on } = t
                && let Item::Edge(e) = on.item
            {
                out.edges.entry((*part, on.body)).or_default().push(e);
            }
        }
        for (k, rel) in ids.relationships.iter().enumerate() {
            match once(&rel.uuid).and_then(|()| related(rel)) {
                Ok(()) => out.relationships.push((k, rel)),
                Err(cause) => out.left.push((IdPlace::Relationship(k), cause)),
            }
        }
        let around = circular(&out.relationships);
        let mut at = around.iter();
        out.relationships.retain(|(k, _)| {
            let circular = at.next().copied().unwrap_or(false);
            if circular {
                let place = IdPlace::Relationship(*k);
                out.left.push((place, IdCause::Circular));
            }
            !circular
        });
        out.left.sort_by_key(|(at, _)| *at);
        out
    }

    /// Whether none is written.
    pub const fn is_empty(&self) -> bool {
        self.identifiers.is_empty() && self.relationships.is_empty()
    }

    fn places(&self) -> impl Iterator<Item = IdPlace> + '_ {
        let identifiers = self.identifiers.iter().map(|x| IdPlace::Identifier(x.0));
        identifiers.chain(
            self.relationships
                .iter()
                .map(|x| IdPlace::Relationship(x.0)),
        )
    }

    /// Reports each with the edition it needs.
    pub fn needs(&self, needs: &mut Needs) {
        for at in self.places() {
            needs.add(Element::Id { at }, NEEDS);
        }
    }

    /// Those that a file in the edition `taken` holds: all or none. Where it holds them it is the
    /// last edition, so none of the records they stand on is left out for its sake.
    pub fn within(mut self, taken: &Taken) -> Self {
        if !taken.holds(NEEDS) {
            let all: Vec<_> = self.places().collect();
            let cause = IdCause::Edition { first: NEEDS };
            self.left
                .extend(all.into_iter().map(|at| (at, cause.clone())));
            self.left.sort_by_key(|(at, _)| *at);
            self.identifiers.clear();
            self.relationships.clear();
            self.edges.clear();
        }
        self
    }

    /// Adds to `named` the edges of body `body` of part `part` that carry an identifier, so that
    /// each is given an entity (a sphere's seam from pole to pole has none otherwise).
    pub fn name_edges(&self, part: usize, body: usize, named: &mut Named) {
        let edges = self.edges.get(&(part, body));
        named.edges.extend(edges.into_iter().flatten());
    }

    /// Writes them on what the file has of `entities`.
    pub fn write(&self, w: &mut Writer, entities: &Entities) -> Result<(), WriteError> {
        for (k, id) in &self.identifiers {
            let mut on = Vec::with_capacity(id.on.len());
            let mut seen = BTreeSet::new();
            for t in &id.on {
                let found = entities.get(t);
                if found.is_empty() {
                    // `check` found it there; better no file than one that lost it in silence.
                    return Err(WriteError::Id {
                        at: IdPlace::Identifier(*k),
                        cause: IdCause::NotWritten { target: t.clone() },
                    });
                }
                on.extend(found.into_iter().filter(|e| seen.insert(*e)));
            }
            w.add_distinct(Instance::simple(
                id.version.entity(),
                vec![s(&id.uuid), Param::typed("UUID_SET_ITEM", refs(&on))],
            ))?;
        }
        for (_, rel) in &self.relationships {
            w.add_distinct(Instance::simple(
                "UUID_RELATIONSHIP",
                vec![
                    s(&rel.uuid),
                    s(&rel.uuid_1),
                    s(&rel.uuid_2),
                    Param::Enum(rel.role.word().to_owned()),
                ],
            ))?;
        }
        Ok(())
    }
}

/// What the file will have for an identifier to stand on.
pub(super) struct There<'a, 'p> {
    parts: &'a [Part<'p>],
    records: &'a BTreeMap<usize, pmi::Held<'a>>,
    /// The PMI records written, by part.
    written: BTreeSet<(usize, RecordKey)>,
    /// What can have an entity, of each body that has been asked for an edge or a vertex.
    edges: BTreeMap<(usize, usize), Named>,
}

impl<'a, 'p> There<'a, 'p> {
    pub fn new(parts: &'a [Part<'p>], records: &'a BTreeMap<usize, pmi::Held<'a>>) -> Self {
        let written = records
            .iter()
            .flat_map(|(part, held)| held.records.all().map(|r| (*part, record_key(r))))
            .collect();
        Self {
            parts,
            records,
            written,
            edges: BTreeMap::new(),
        }
    }

    /// The part `part`, if the root reaches it.
    pub fn part(&self, part: usize) -> Option<&'a Part<'p>> {
        self.parts
            .get(part)
            .filter(|_| self.records.contains_key(&part))
    }

    /// The edges and vertices of body `body` of part `part` that can have an entity.
    fn drawn(&mut self, part: usize, body: usize) -> Option<&Named> {
        let b = self.part(part)?.bodies.get(body)?.body;
        let known = self.edges.entry((part, body));
        Some(known.or_insert_with(|| writable(b)))
    }

    /// Whether the vertex `v` of body `body` of part `part` can have an entity.
    pub fn vertex(&mut self, part: usize, body: usize, v: VertexId) -> bool {
        let drawn = self.drawn(part, body);
        drawn.is_some_and(|d| d.vertices.contains(&v))
    }

    pub fn has(&mut self, target: &Target) -> Result<(), IdCause> {
        let there = match *target {
            Target::Product { part } | Target::Version { part } => self.part(part).is_some(),
            Target::Occurrence { part, child } => {
                self.part(part).is_some_and(|p| child < p.children.len())
            }
            // One without a face has nothing in the file.
            Target::Body { part, body } => {
                let body = self.part(part).and_then(|p| p.bodies.get(body));
                body.is_some_and(|b| b.body.faces().len() > 0)
            }
            Target::Item { part, ref on } => {
                let body = self.part(part).and_then(|p| p.bodies.get(on.body));
                match (&on.item, body) {
                    (Item::Vertex(_), _) => {
                        return Err(IdCause::Vertex {
                            part,
                            on: on.clone(),
                        });
                    }
                    (Item::Centre(_) | Item::CentreOf(_), _) => {
                        return Err(IdCause::Centre {
                            part,
                            on: on.clone(),
                        });
                    }
                    (Item::Construction(_) | Item::Curves(_) | Item::Curve { .. }, _) => {
                        return Err(IdCause::Geometry {
                            part,
                            on: on.clone(),
                        });
                    }
                    (_, None) => false,
                    (Item::Face(f), Some(b)) => b.body.face(*f).is_some(),
                    (Item::Edge(e), Some(_)) => {
                        let drawn = self.drawn(part, on.body);
                        drawn.is_some_and(|d| d.edges.contains(e))
                    }
                }
            }
            Target::Record { part, record } => {
                let given = |p: &Part<'_>| match record {
                    Record::Datum(k) => k < p.pmi.datums.len(),
                    Record::Dimension(k) => k < p.pmi.dimensions.len(),
                    Record::Tolerance(k) => k < p.pmi.tolerances.len(),
                    Record::Target(k) => k < p.pmi.targets.len(),
                    Record::Note(k) => k < p.pmi.notes.len(),
                    Record::General(k) => k < p.pmi.general.len(),
                    Record::Overall(k) => k < p.pmi.overall.len(),
                    Record::Unspecified(k) => k < p.pmi.unspecified.len(),
                    Record::Surface(k) => k < p.pmi.surfaces.len(),
                };
                let written = self.written.contains(&(part, record_key(record)));
                if !written && self.part(part).is_some_and(given) {
                    return Err(IdCause::RecordLeftOut { part, record });
                }
                written
            }
        };
        if there {
            Ok(())
        } else {
            Err(IdCause::NotWritten {
                target: target.clone(),
            })
        }
    }
}

/// That the two UUIDs of `rel` are UUIDs, and neither its own (`uuid_relationship` WR2, WR3).
fn related(rel: &Relationship) -> Result<(), IdCause> {
    for uuid in [&rel.uuid_1, &rel.uuid_2] {
        if !is_uuid(uuid) {
            return Err(IdCause::NotAUuid { text: uuid.clone() });
        }
        if key(uuid) == key(&rel.uuid) {
            return Err(IdCause::Repeated { uuid: uuid.clone() });
        }
    }
    Ok(())
}

/// Whether each of `all` is part of a chain that comes back to where it starts
/// (`uuid_relationship` WR1 and WR4): whether its two UUIDs lead to each other. One that only
/// leads to such a chain, or away from it, is not.
fn circular(all: &[(usize, &Relationship)]) -> Vec<bool> {
    let mut nodes: BTreeMap<String, usize> = BTreeMap::new();
    let mut node = |uuid: &str| {
        let next = nodes.len();
        *nodes.entry(key(uuid)).or_insert(next)
    };
    let edges: Vec<(usize, usize)> = all
        .iter()
        .map(|(_, r)| (node(&r.uuid_1), node(&r.uuid_2)))
        .collect();
    let n = nodes.len();
    let (mut onward, mut back) = (vec![Vec::new(); n], vec![Vec::new(); n]);
    for &(a, b) in &edges {
        if let (Some(x), Some(y)) = (onward.get_mut(a), back.get_mut(b)) {
            x.push(b);
            y.push(a);
        }
    }
    // Kosaraju: the nodes by when a walk along the edges is done with them, then, last first,
    // walks against the edges: each reaches what leads to and from its start.
    let mut done = Vec::with_capacity(n);
    let mut seen = vec![false; n];
    for start in 0..n {
        walk(&onward, start, &mut seen, |u| done.push(u));
    }
    let mut group = vec![0; n];
    let mut seen = vec![false; n];
    for &start in done.iter().rev() {
        walk(&back, start, &mut seen, |u| {
            if let Some(g) = group.get_mut(u) {
                *g = start;
            }
        });
    }
    edges
        .iter()
        .map(|&(a, b)| group.get(a) == group.get(b))
        .collect()
}

/// Walks from `start` along `to`, but not where `seen`, and hands each node to `leave` once
/// everything beyond it is walked. On a stack of its own, as a chain may be long.
fn walk(to: &[Vec<usize>], start: usize, seen: &mut [bool], mut leave: impl FnMut(usize)) {
    let mut enter = |u: usize| match seen.get_mut(u) {
        Some(s) if !*s => {
            *s = true;
            true
        }
        _ => false,
    };
    let mut path = Vec::new();
    if enter(start) {
        path.push((start, 0));
    }
    while let Some((u, k)) = path.last_mut() {
        if let Some(&v) = to.get(*u).and_then(|v| v.get(*k)) {
            *k += 1;
            if enter(v) {
                path.push((v, 0));
            }
        } else {
            leave(*u);
            path.pop();
        }
    }
}

/// A record as a key: its list and its index in it.
pub(super) type RecordKey = (u8, usize);

pub(super) const fn record_key(record: Record) -> RecordKey {
    match record {
        Record::Datum(k) => (0, k),
        Record::Dimension(k) => (1, k),
        Record::Tolerance(k) => (2, k),
        Record::Target(k) => (3, k),
        Record::Note(k) => (4, k),
        Record::General(k) => (5, k),
        Record::Overall(k) => (6, k),
        Record::Unspecified(k) => (7, k),
        Record::Surface(k) => (8, k),
    }
}

/// The entities of the file an identifier can stand on.
#[derive(Default)]
pub(super) struct Entities {
    products: BTreeMap<usize, u64>,
    versions: BTreeMap<usize, u64>,
    /// By part and child.
    occurrences: BTreeMap<(usize, usize), u64>,
    /// By part and body: its solids and surface model.
    bodies: BTreeMap<(usize, usize), Vec<u64>>,
    /// By part, body and item: a face between two solids has one entity in each.
    items: BTreeMap<(usize, On), Vec<u64>>,
    records: BTreeMap<(usize, RecordKey), u64>,
}

impl Entities {
    pub(super) fn part(&mut self, part: usize, definition: u64, shape: u64) {
        self.versions.insert(part, definition);
        self.products.insert(part, shape);
    }

    pub(super) fn items(
        &mut self,
        part: usize,
        body: usize,
        of: impl Iterator<Item = (Item, u64)>,
    ) {
        for (item, id) in of {
            let v = self.items.entry((part, On { body, item })).or_default();
            if !v.contains(&id) {
                v.push(id);
            }
        }
    }

    pub(super) fn occurrence(&mut self, part: usize, child: usize, id: u64) {
        self.occurrences.insert((part, child), id);
    }

    pub(super) fn body(&mut self, part: usize, body: usize, items: &[u64]) {
        self.bodies.insert((part, body), items.to_vec());
    }

    pub(super) fn records(&mut self, part: usize, of: impl IntoIterator<Item = (Record, u64)>) {
        self.records
            .extend(of.into_iter().map(|(r, id)| ((part, record_key(r)), id)));
    }

    pub(super) fn get(&self, t: &Target) -> Vec<u64> {
        match *t {
            Target::Product { part } => self.products.get(&part).copied().into_iter().collect(),
            Target::Version { part } => self.versions.get(&part).copied().into_iter().collect(),
            Target::Occurrence { part, child } => {
                let id = self.occurrences.get(&(part, child));
                id.copied().into_iter().collect()
            }
            Target::Body { part, body } => {
                self.bodies.get(&(part, body)).cloned().unwrap_or_default()
            }
            Target::Item { part, ref on } => {
                let items = self.items.get(&(part, on.clone()));
                items.cloned().unwrap_or_default()
            }
            Target::Record { part, record } => self
                .records
                .get(&(part, record_key(record)))
                .copied()
                .into_iter()
                .collect(),
        }
    }
}
