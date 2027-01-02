// Written for solidcorex (scx#561). Apache-2.0.
//! The unused records of files that were read ([`crate::nets`]), written back with the parts
//! ([`WriteOptions::nets`](super::WriteOptions::nets)).
//!
//! The caller hands in the nets and says what each of their anchors is now ([`KeptNets`],
//! [`NewItem`]): the face a requirement was on is this face of that body. The records are written
//! as they were read, under new entity ids and with the references to the anchors led to the
//! entities the new items have. **Nothing here interprets or checks them**: whether a requirement
//! still holds for a part that has changed is for the caller to say, by handing its net in or not.
//! Nor does it see that two anchors have become one item, as two faces that were merged: both
//! requirements are written on it.
//!
//! **Which.** A net is written whole or not at all. One is left out where an anchor has no new
//! item, or more than one, as a face that was split, or its item is not in the file; where a record
//! is missing or has a value that cannot be written; and where the edition of the file does not
//! have the entity types of all its records. That is decided before the file is begun, and each is listed with its cause ([`Written::omitted`](super::Written::omitted)) or
//! refuses the file. A record that several nets of one [`KeptNets`] have is written once.
//!
//! **Where a reference leads.** An anchor becomes the entity of the same kind: a `DATUM` that of
//! the new datum, a `PRODUCT_DEFINITION_SHAPE` that of the new part. Of an item with several
//! entities, as a face between two solids or a body of several, it is the first: a whole one each
//! time, as a face or an edge that is an anchor is never written in pieces
//! ([`Uncut::Retained`](super::Uncut::Retained)). A representation
//! of a part becomes the one that has the item which the same record names, as the usage of a face
//! does; where it names none, the one with the part's solids, else that with its sheets or its
//! meshes, and for a part with children the one that places them. The usage of a free curve names
//! the representation the curve is in now, of which the next paragraph has more. The
//! file has no construction geometry and no free curves of its own, so a net on one of these is left
//! out.
//!
//! **The lists.** What named a record of a net from outside is written again where it is a list: a
//! layer, what is hidden, the styled items, and a representation of a part with free curves, which
//! is related to the part's. Each has the records that are written and nothing else, beside the
//! file's own lists. Such a representation is there once for each net. It keeps its context, and so
//! do the records of a net: the units their numbers are in. Who reads the file finds the curve in a
//! net with that relationship. Where the curve is not the root of its own net, that can be one net
//! more, which has the curve too. What else named one, as the tolerance that was on a shape aspect,
//! has entities of its own in the file and does not name it any more: each is listed
//! ([`Omitted::Unnamed`](super::Omitted::Unnamed)) or refuses the file.
//!
//! They come after everything else in the file, which keeps its entity ids but where the seam of a
//! whole sphere is an anchor ([`WriteOptions::ids`](super::WriteOptions::ids) says why).

use core::fmt;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_p21::Writer;
use scx_p21::exchange::{Instance, Param, Record as P21Record};
use scx_p21::protocol::Ap242Edition;

use super::edition::{Element, Needs, Taken};
use super::error::NetCause;
use super::ids::{self, Target, There};
use super::topology::Named;
use super::{Part, WriteError, pmi, r, refs, s};
use crate::nets::{Anchor, Net, Nets, PartRecord, PmiEntity, UseRecord};
use crate::pmi::{Filtration, Item, On, Record, Tolerance};
use crate::unused::editions::Editions as Known;
use crate::unused::refs as named_in;

/// The nets of one file that was read, and what their anchors are now. The nets can be those that
/// a caller saved ([`Nets::to_text`]).
#[derive(Clone, Debug, PartialEq)]
pub struct KeptNets {
    nets: Arc<Nets>,
    /// The new items of each anchor, by its entity id where it was read.
    items: BTreeMap<u64, Vec<NewItem>>,
    /// The nets that are not to be written, by index.
    dropped: BTreeSet<usize>,
}

impl KeptNets {
    /// `nets` as [`crate::nets::read`] gave them, with what `now` says of each anchor: the item it
    /// is, or none where that is no longer there, and the nets that need it are left out. Of an
    /// item that is several now, as a face that was split, it gives them all, and never one that it
    /// picked: a net on it is left out with that cause ([`NetCause::Split`]).
    ///
    /// The entity ids in an anchor are of the file of `nets` ([`Nets::file`]) and mean something
    /// else in another. `now` is asked once for each entity, so for a part once for each of its
    /// records that are anchors, and not for those that have no new item: an [`Anchor::List`], an
    /// [`Anchor::File`], [`Anchor::Construction`] and [`Anchor::Curves`].
    #[must_use]
    pub fn new<Now: IntoIterator<Item = NewItem>>(
        nets: impl Into<Arc<Nets>>,
        mut now: impl FnMut(Anchor) -> Now,
    ) -> Self {
        let nets = nets.into();
        let none = |anchor| {
            matches!(
                anchor,
                Anchor::List | Anchor::File(_) | Anchor::Construction(_) | Anchor::Curves(_)
            )
        };
        let items = nets
            .anchors()
            .filter(|(_, anchor)| !none(*anchor))
            .map(|(id, anchor)| (id, now(anchor).into_iter().collect()))
            .collect();
        Self {
            nets,
            items,
            dropped: BTreeSet::new(),
        }
    }

    /// These without the nets that `keep` is false for: an approval that no longer holds, say.
    /// Nothing is said of them when the file is written. The others keep their index.
    #[must_use]
    pub fn only(mut self, mut keep: impl FnMut(&Net) -> bool) -> Self {
        let nets = self.nets.iter().enumerate();
        let dropped = nets.filter(|(_, net)| !keep(net)).map(|(n, _)| n);
        self.dropped.extend(dropped);
        self
    }

    // What the write asks of the nets, all of it.

    /// The nets to write, by index.
    fn to_write(&self) -> impl Iterator<Item = usize> {
        (0..self.nets.len()).filter(|net| !self.dropped.contains(net))
    }

    fn net(&self, net: usize) -> Option<&Net> {
        self.nets.given.get(net)
    }

    fn root_of(&self, net: usize) -> Option<u64> {
        self.net(net).map(Net::root)
    }

    fn records_of(&self, net: usize) -> &[u64] {
        self.net(net).map_or(&[], Net::records)
    }

    fn anchors_of(&self, net: usize) -> &[u64] {
        self.net(net).map_or(&[], Net::anchors)
    }

    /// The record `id` of a net. An anchor is none, also where the nets say both of it.
    fn record(&self, id: u64) -> Option<&Instance> {
        let records = self.nets.low_level();
        records.get(id).filter(|_| self.anchor(id).is_none())
    }

    /// The list `id` without what it lists, or a record of the context of one.
    fn list(&self, id: u64) -> Option<&Instance> {
        self.nets.lists.get(id)
    }

    fn anchor(&self, id: u64) -> Option<Anchor> {
        self.nets.anchor(id)
    }

    /// The new items of the anchor `id`.
    fn items(&self, id: u64) -> &[NewItem] {
        self.items.get(&id).map_or(&[], Vec::as_slice)
    }

    /// The item that a reference to the anchor `id` leads to, or why there is none.
    ///
    /// This is the one place that says what becomes of a net on an item that was split: whether
    /// the requirement holds for each piece, for one or for all together is not in its records, so
    /// it is written on none.
    fn settled(&self, id: u64) -> Result<NewItem, NetCause> {
        match self.items(id) {
            [] => Err(NetCause::NoItem { anchor: id }),
            [item, others @ ..] if others.iter().all(|other| other == item) => Ok(*item),
            items => Err(NetCause::Split {
                anchor: id,
                items: items.len(),
            }),
        }
    }

    fn item(&self, id: u64) -> Option<NewItem> {
        self.settled(id).ok()
    }

    /// A specification on a tolerance frame, resolved through the caller's mapping.
    /// A filter of a feature or property is independent of the tolerance.
    fn filter_frame(&self, e: &Instance, here: &Here) -> Option<(Frame, u64)> {
        let params = e.record("GPS_FILTRATION_SPECIFICATION")?;
        let source = params.first()?.as_ref_id()?;
        let Anchor::Pmi { entity, .. } = self.anchor(source)? else {
            return None;
        };
        let NewItem::Record { part, record } = here.item(self.item(source)?)? else {
            return None;
        };
        Some(((part, record, entity), source))
    }

    /// Each record of a net that anchors name, with these.
    fn named(&self) -> impl Iterator<Item = (u64, &[u64])> {
        let named = self.nets.named.iter();
        named.map(|(record, by)| (*record, by.as_slice()))
    }

    /// The anchors that name the record `id`.
    fn named_by(&self, id: u64) -> &[u64] {
        self.nets.named_by(id)
    }

    /// Whether the anchor `id` is of a part or a use of one: what it lists has to do with it, so a
    /// net needs it as it needs its own anchors.
    fn is_of_part(&self, id: u64) -> bool {
        let anchor = self.anchor(id);
        matches!(
            anchor,
            Some(Anchor::Part { .. } | Anchor::Occurrence { .. })
        )
    }
}

/// What an [`Anchor`] is in what is written. It has to be the same kind of thing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NewItem {
    /// A part, by its index in the list of parts, for any record of one ([`Anchor::Part`]).
    Part(usize),
    /// A use of a part in another, for any record of one ([`Anchor::Occurrence`]).
    Occurrence {
        /// The index of the part that has the child.
        part: usize,
        /// The index of the child in its children.
        child: usize,
    },
    /// A body ([`Anchor::Body`]).
    Body {
        /// The index of the part.
        part: usize,
        /// The index of the body in the part's bodies.
        body: usize,
    },
    /// A mesh, by its index in [`WriteOptions::meshes`](super::WriteOptions::meshes)
    /// ([`Anchor::Mesh`]).
    Mesh(usize),
    /// A face ([`Anchor::Face`]).
    Face {
        /// The index of the part.
        part: usize,
        /// The index of the body in the part's bodies.
        body: usize,
        /// The face of that body.
        face: FaceId,
    },
    /// An edge ([`Anchor::Edge`]).
    Edge {
        /// The index of the part.
        part: usize,
        /// The index of the body in the part's bodies.
        body: usize,
        /// The edge of that body.
        edge: EdgeId,
    },
    /// A vertex ([`Anchor::Vertex`]).
    Vertex {
        /// The index of the part.
        part: usize,
        /// The index of the body in the part's bodies.
        body: usize,
        /// The vertex of that body.
        vertex: VertexId,
    },
    /// A record of the PMI ([`Anchor::Pmi`]).
    Record {
        /// The index of the part.
        part: usize,
        /// The record in the part's PMI.
        record: Record,
    },
}

impl NewItem {
    /// The part it is of; none for a mesh, which has it itself.
    pub(super) const fn part(self) -> Option<usize> {
        match self {
            Self::Part(part)
            | Self::Occurrence { part, .. }
            | Self::Body { part, .. }
            | Self::Face { part, .. }
            | Self::Edge { part, .. }
            | Self::Vertex { part, .. }
            | Self::Record { part, .. } => Some(part),
            Self::Mesh(_) => None,
        }
    }

    /// The same in the file of its part alone, where that is part 0.
    const fn alone(mut self) -> Self {
        match &mut self {
            Self::Part(part)
            | Self::Occurrence { part, .. }
            | Self::Body { part, .. }
            | Self::Face { part, .. }
            | Self::Edge { part, .. }
            | Self::Vertex { part, .. }
            | Self::Record { part, .. } => *part = 0,
            Self::Mesh(_) => {}
        }
        self
    }

    /// The part and the item of a body that it is, if it is one.
    pub(super) fn on(self) -> Option<(usize, On)> {
        let (part, body, item) = match self {
            Self::Face { part, body, face } => (part, body, Item::Face(face)),
            Self::Edge { part, body, edge } => (part, body, Item::Edge(edge)),
            Self::Vertex { part, body, vertex } => (part, body, Item::Vertex(vertex)),
            _ => return None,
        };
        Some((part, On { body, item }))
    }
}

/// A net among those handed in with a write.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct NetPlace {
    /// The index of its [`KeptNets`] in [`WriteOptions::nets`](super::WriteOptions::nets).
    pub kept: usize,
    /// Its index among the nets there ([`Nets::iter`]).
    pub net: usize,
}

impl fmt::Display for NetPlace {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "net {} of the kept nets {}", self.net, self.kept)
    }
}

/// What of the nets is in the file ([`Written::nets`](super::Written::nets)).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct WrittenNets {
    /// The nets written, in the order they were handed in.
    pub nets: Vec<WrittenNet>,
    /// The records of these nets, each once.
    pub records: usize,
}

/// A net that is in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct WrittenNet {
    /// Which.
    pub at: NetPlace,
    /// The record that was its root ([`Net::root`]), by its entity id in the file written.
    pub root: u64,
}

/// A record written that something named where it was read, and does not here: that has entities of
/// its own in the file, as a tolerance has a shape aspect of its own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Unnamed {
    /// The index of the [`KeptNets`] in [`WriteOptions::nets`](super::WriteOptions::nets).
    pub kept: usize,
    /// The record, by its entity id where it was read.
    pub record: u64,
    /// What named it, by its entity id there ([`Nets::named_by`]).
    pub by: u64,
}

impl fmt::Display for Unnamed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "#{} of the kept nets {} is written, but what #{} was does not name it any more",
            self.record, self.kept, self.by
        )
    }
}

impl fmt::Display for WrittenNets {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} net(s) of unused records, {} record(s), written as they were read: neither \
             interpreted nor checked",
            self.nets.len(),
            self.records
        )
    }
}

/// The nets handed in that one file is to have.
#[derive(Default)]
pub(super) struct Given<'a> {
    /// The index of each [`KeptNets`], and which of its nets.
    sets: Vec<(usize, &'a KeptNets, Vec<usize>)>,
    here: Here,
}

/// What a file has of the parts and meshes handed in, where it does not have all.
#[derive(Clone, Default)]
struct Here {
    /// The part that is alone in the file, as part 0.
    alone: Option<usize>,
    /// The meshes of the file by their places among all, ascending: it counts these alone.
    meshes: Option<Vec<usize>>,
}

impl Here {
    /// `item` as the file has it: none if it is of another part or a mesh of another file.
    fn item(&self, item: NewItem) -> Option<NewItem> {
        match (item, self.alone, &self.meshes) {
            (NewItem::Mesh(mesh), _, Some(own)) => own.binary_search(&mesh).ok().map(NewItem::Mesh),
            (NewItem::Mesh(_), _, None) | (_, None, _) => Some(item),
            (_, Some(alone), _) => (item.part() == Some(alone)).then(|| item.alone()),
        }
    }
}

impl<'a> Given<'a> {
    /// All nets of `kept`.
    pub fn all(kept: &'a [KeptNets]) -> Self {
        let sets = kept.iter().enumerate();
        let sets = sets.map(|(k, kept)| (k, kept, kept.to_write().collect()));
        Self {
            sets: sets.collect(),
            here: Here::default(),
        }
    }

    fn push(&mut self, k: usize, kept: &'a KeptNets, net: usize) {
        match self.sets.last_mut() {
            Some((last, _, nets)) if *last == k => nets.push(net),
            _ => self.sets.push((k, kept, vec![net])),
        }
    }
}

/// What a net, or a record of one, is about.
#[derive(Clone, Copy, PartialEq)]
enum About {
    Nothing,
    /// Things of this part alone.
    Part(usize),
    /// Things of several parts, or the use of one in another.
    Structure,
}

impl About {
    fn and(self, other: Self) -> Self {
        match (self, other) {
            (Self::Nothing, about) | (about, Self::Nothing) => about,
            (a, b) if a == b => a,
            _ => Self::Structure,
        }
    }
}

/// The nets of `kept` over the files of an assembly: the structure file's, and those of each part
/// of `meshes`, which has a file of its own and is part 0 there. `meshes` has the meshes of each
/// file, ascending, and at `None` those of the structure file. `part_of` says of which part a mesh is.
///
/// A net goes whole into one file: that of the part all its anchors are of, and else the structure
/// file, which has the products and their uses. One on a body of a part with a file and on
/// something elsewhere is in none, and the structure file lists it.
pub(super) fn share<'a>(
    kept: &'a [KeptNets],
    own: &BTreeSet<usize>,
    meshes: &BTreeMap<Option<usize>, Vec<usize>>,
    part_of: impl Fn(usize) -> Option<usize>,
) -> (Given<'a>, BTreeMap<usize, Given<'a>>) {
    let here = |alone: Option<usize>| Here {
        alone,
        meshes: Some(meshes.get(&alone).cloned().unwrap_or_default()),
    };
    let mut structure = Given {
        sets: Vec::new(),
        here: here(None),
    };
    let mut files: BTreeMap<usize, Given<'a>> = BTreeMap::new();
    for (k, set) in kept.iter().enumerate() {
        let of = |item: &NewItem| match *item {
            NewItem::Occurrence { .. } => About::Structure,
            NewItem::Mesh(mesh) => part_of(mesh).map_or(About::Nothing, About::Part),
            item => item.part().map_or(About::Nothing, About::Part),
        };
        // Of an item that was split too, so that the file of its part lists the net.
        let about = |anchor: &u64| {
            let items = set.items(*anchor).iter();
            items.map(of).fold(About::Nothing, About::and)
        };
        // What a record is about by the part that lists it: once, as many nets may have it.
        let listed = set.named().map(|(record, by)| {
            let by = by.iter().filter(|a| set.is_of_part(**a));
            (record, by.map(about).fold(About::Nothing, About::and))
        });
        let listed: BTreeMap<u64, About> = listed.collect();
        for n in set.to_write() {
            let records = set.records_of(n).iter();
            let named = records.filter_map(|id| listed.get(id).copied());
            let all = set.anchors_of(n).iter().map(about).chain(named);
            match all.fold(About::Nothing, About::and) {
                About::Part(part) if own.contains(&part) => {
                    let file = files.entry(part).or_insert_with(|| Given {
                        sets: Vec::new(),
                        here: here(Some(part)),
                    });
                    file.push(k, set, n);
                }
                _ => structure.push(k, set, n),
            }
        }
    }
    (structure, files)
}

pub(super) type Frame = (usize, Record, PmiEntity);

/// The first and the last edition that has something.
type Editions = (Ap242Edition, Ap242Edition);

/// The nets that go into the file, and why the others do not.
#[derive(Default)]
pub(super) struct Held<'a> {
    sets: Vec<Set<'a>>,
    /// In the order they were handed in.
    pub left: Vec<(NetPlace, NetCause)>,
    /// Frames handed in with a source specification, before checking the edition.
    pub offered_filters: BTreeSet<Frame>,
    here: Here,
    /// The edges and vertices that are anchors, by part and body.
    named: BTreeMap<(usize, usize), Named>,
}

/// Those of one [`KeptNets`], and what is written of it.
struct Set<'a> {
    at: usize,
    kept: &'a KeptNets,
    /// By their index, with the editions that have them.
    nets: Vec<(usize, Editions)>,
    /// The records, by their ids there: those of the nets, and the contexts of the lists.
    records: Vec<(u64, &'a Instance)>,
    /// How many of them are of nets.
    of_nets: usize,
    /// The lists, each with the records it has. That of a part is there for each net with some of
    /// them, by the index of the net: together they would be one net to who reads the file.
    lists: BTreeMap<(u64, Option<usize>), Vec<u64>>,
    unnamed: Vec<Unnamed>,
}

impl<'a> Held<'a> {
    /// Those of `given` whose records are all there and whose anchors are in the file: things of
    /// `parts`, the PMI among `records` and the `meshes` written.
    pub fn check(
        given: &Given<'a>,
        parts: &[Part<'_>],
        records: &BTreeMap<usize, pmi::Held<'_>>,
        meshes: &[usize],
    ) -> Self {
        let mut out = Self {
            here: given.here.clone(),
            ..Self::default()
        };
        if given.sets.iter().all(|(.., nets)| nets.is_empty()) {
            return out;
        }
        let names = Known::new();
        let mut there = Anchors {
            parts,
            there: There::new(parts, records),
            meshes,
            frames: BTreeMap::new(),
            here: &given.here,
        };
        let mut filters = BTreeMap::new();
        for (&part, held) in records {
            for (record, entity, t) in held.records.filtrations() {
                filters.insert((part, record, entity), &t.filtration);
            }
        }
        // The specifications that a net before has for its frame: one record is written once.
        let mut had = BTreeSet::new();
        for (at, kept, nets) in &given.sets {
            let offered = &mut out.offered_filters;
            let looked = look(kept, nets, &names, &mut there, &filters, &had, offered);
            let mut whole = Vec::new();
            for net in nets {
                match editions_of(kept, *net, &looked) {
                    Ok(editions) => whole.push((*net, editions)),
                    // A typed replacement supersedes the specification itself. Any
                    // other net relying on the obsolete record is a real loss.
                    Err(NetCause::ReplacedFilter { specification })
                        if kept.root_of(*net) == Some(specification) => {}
                    Err(cause) => {
                        let at = NetPlace {
                            kept: *at,
                            net: *net,
                        };
                        out.left.push((at, cause));
                    }
                }
            }
            if looked.iter().any(|l| l.filter_of.is_some()) {
                for id in whole.iter().flat_map(|(net, _)| kept.records_of(*net)) {
                    let at = looked.binary_search_by_key(id, |l| l.id).ok();
                    let of = at.and_then(|at| looked.get(at)?.filter_of);
                    had.extend(of.map(|frame| (frame, *id)));
                }
            }
            out.sets.push(Set {
                at: *at,
                kept,
                nets: whole,
                records: Vec::new(),
                of_nets: 0,
                lists: BTreeMap::new(),
                unnamed: Vec::new(),
            });
        }
        out
    }

    /// Whether none is written.
    pub fn is_empty(&self) -> bool {
        self.sets.iter().all(|s| s.nets.is_empty())
    }

    /// Whether the net `at` is written.
    pub fn holds(&self, at: NetPlace) -> bool {
        let set = self.sets.binary_search_by_key(&at.kept, |s| s.at);
        let set = set.ok().and_then(|k| self.sets.get(k));
        set.is_some_and(|s| s.nets.binary_search_by_key(&at.net, |n| n.0).is_ok())
    }

    /// The part of the first anchor of the net `at` that has a new item, by its index in this
    /// file.
    pub fn part(&self, at: NetPlace) -> Option<usize> {
        let set = self.sets.binary_search_by_key(&at.kept, |s| s.at);
        let kept = self.sets.get(set.ok()?)?.kept;
        let mut anchors = kept.anchors_of(at.net).iter();
        anchors.find_map(|a| self.here.item(*kept.items(*a).first()?)?.part())
    }

    /// What does not name the records written any more, though it did.
    pub fn unnamed(&self) -> impl Iterator<Item = Unnamed> {
        self.sets.iter().flat_map(|s| &s.unnamed).copied()
    }

    /// Reports each with the edition it needs.
    pub fn needs(&self, needs: &mut Needs) {
        for set in &self.sets {
            for &(net, (first, _)) in &set.nets {
                let at = NetPlace { kept: set.at, net };
                needs.add(Element::Net { at }, first);
            }
        }
    }

    /// Those that a file in the edition `taken` holds, and what is written of them.
    pub fn within(mut self, taken: &Taken) -> Self {
        if self.is_empty() {
            return self;
        }
        let names = Known::new();
        let has = |(first, last): Editions| first <= taken.edition && taken.edition <= last;
        for set in &mut self.sets {
            let kept = set.at;
            set.nets.retain(|&(net, editions)| {
                if !has(editions) {
                    let (first, last) = editions;
                    let cause = NetCause::Edition { first, last };
                    self.left.push((NetPlace { kept, net }, cause));
                }
                has(editions)
            });
            set.settle(|e| names.all(e).is_some_and(has) && has_form(e));
            for id in set.records.iter().flat_map(|(_, e)| refs_of(e)) {
                let item = set.kept.item(id).and_then(|item| self.here.item(item));
                if let Some((part, on)) = item.and_then(NewItem::on) {
                    let named = self.named.entry((part, on.body)).or_default();
                    match on.item {
                        Item::Edge(e) => named.edges.insert(e) | named.single_edges.insert(e),
                        Item::Vertex(v) => named.vertices.insert(v),
                        Item::Face(f) => named.single_faces.insert(f),
                        Item::Centre(_)
                        | Item::CentreOf(_)
                        | Item::Construction(_)
                        | Item::Curves(_)
                        | Item::Curve { .. } => false,
                    };
                }
            }
        }
        self.left.sort_by_key(|(at, _)| *at);
        self
    }

    /// The original specifications that survived both the anchor and edition checks.
    pub fn filters(&self) -> BTreeSet<(Frame, u64)> {
        let mut preserved = BTreeSet::new();
        for set in &self.sets {
            for &(id, e) in &set.records {
                if let Some((frame, _)) = set.kept.filter_frame(e, &self.here) {
                    preserved.insert((frame, id));
                }
            }
        }
        preserved
    }

    /// Adds to `named` the edges and vertices of body `body` of part `part` that are anchors, so
    /// that each is given an entity (a whole sphere's seam has none otherwise), and the faces and
    /// edges, so that each is given only one: a face that winds round its surface is not cut then.
    pub fn name_items(&self, part: usize, body: usize, named: &mut Named) {
        if let Some(own) = self.named.get(&(part, body)) {
            named.edges.extend(&own.edges);
            named.vertices.extend(&own.vertices);
            named.single_faces.extend(&own.single_faces);
            named.single_edges.extend(&own.single_edges);
        }
    }

    /// Writes them with their references to the anchors led to `made`, and `ids` for what an
    /// identifier can stand on too.
    pub fn write(
        &self,
        w: &mut Writer,
        ids: &ids::Entities,
        made: &Entities,
    ) -> Result<WrittenNets, WriteError> {
        let mut out = WrittenNets::default();
        for set in self.sets.iter().filter(|s| !s.nets.is_empty()) {
            let to = Leads {
                kept: set.kept,
                here: &self.here,
                ids,
                made,
            };
            set.write(w, &to, &mut out)?;
        }
        Ok(out)
    }
}

impl<'a> Set<'a> {
    /// Finds what is written for [`Self::nets`]: their records, and the lists
    /// that named one, with their contexts. `has` says whether the file can have a record.
    fn settle(&mut self, has: impl Fn(&Instance) -> bool) {
        let kept = self.kept;
        // A net lists all that its records name, so nothing comes in that `check` has not seen.
        let of = |net: &(usize, Editions)| kept.records_of(net.0);
        let ids = self.nets.iter().flat_map(of);
        let records = ids.filter_map(|id| Some((*id, kept.record(*id)?)));
        let mut records: BTreeMap<u64, &'a Instance> = records.collect();
        self.of_nets = records.len();
        let mut contexts = Contexts {
            kept,
            more: BTreeMap::new(),
            looked: BTreeMap::new(),
        };
        // The first net that has a record.
        let mut first: BTreeMap<u64, usize> = BTreeMap::new();
        for &(net, _) in &self.nets {
            for id in kept.records_of(net) {
                first.entry(*id).or_insert(net);
            }
        }
        let mut known: BTreeMap<u64, bool> = BTreeMap::new();
        for id in records.keys() {
            for by in kept.named_by(*id) {
                let again = *known.entry(*by).or_insert_with(|| {
                    let list = kept.list(*by);
                    let list = list.filter(|e| has(e) && is_empty_list(e));
                    let fits = match kept.anchor(*by) {
                        Some(Anchor::List) => true,
                        Some(Anchor::Part {
                            record: PartRecord::Representation,
                            ..
                        }) => list.is_some_and(|e| shape(e).is_some()),
                        _ => false,
                    };
                    let list = list.filter(|_| fits);
                    list.is_some_and(|e| refs_of(e).all(|c| contexts.find(c, &records, &has)))
                });
                if again {
                    let net = first.get(id).copied().filter(|_| kept.is_of_part(*by));
                    self.lists.entry((*by, net)).or_default().push(*id);
                } else {
                    self.unnamed.push(Unnamed {
                        kept: self.at,
                        record: *id,
                        by: *by,
                    });
                }
            }
        }
        records.extend(contexts.more);
        self.records = records.into_iter().collect();
    }

    fn write(
        &self,
        w: &mut Writer,
        to: &Leads<'_>,
        out: &mut WrittenNets,
    ) -> Result<(), WriteError> {
        let first = w.len() as u64 + 1;
        // The records name one another in any order, so each has its id before the first is added.
        let number = |id: u64| {
            let at = self.records.binary_search_by_key(&id, |r| r.0).ok()?;
            Some(first + at as u64)
        };
        let lost = |anchor: u64| {
            // `check` found it there; better no file than one that lost it in silence.
            let cause = match self.kept.item(anchor) {
                Some(item) => NetCause::NotWritten { anchor, item },
                None => NetCause::Missing { record: anchor },
            };
            let net = self.nets.first().map_or(0, |n| n.0);
            let at = NetPlace { kept: self.at, net };
            WriteError::Net { at, cause }
        };
        // The representation that each record listed by one of a part is in.
        let mut homes: BTreeMap<(u64, u64), u64> = BTreeMap::new();
        let mut next = first + self.records.len() as u64;
        for ((id, _), listed) in &self.lists {
            next += match self.kept.list(*id).map(|e| to.part(*id).zip(shape(e))) {
                Some(Some(_)) => {
                    homes.extend(listed.iter().map(|record| ((*id, *record), next)));
                    2
                }
                Some(None) => 1,
                None => 0,
            };
        }
        for (_, e) in &self.records {
            let beside = to.beside(e);
            // A usage has one representation: found once for the record, however long it is.
            let usage = beside.is_empty() && USAGES.iter().any(|k| e.has(k));
            let named = usage.then(|| refs_of(e).find(|id| to.part(*id).is_some()));
            let home = named.flatten().and_then(|rep| {
                let to = refs_of(e).find_map(|item| homes.get(&(rep, item)))?;
                Some((rep, *to))
            });
            let lead = |id: u64| {
                let there = number(id);
                let there = there.or_else(|| home.filter(|h| h.0 == id).map(|h| h.1));
                let there = there.or_else(|| to.entity(id, &beside));
                there.ok_or_else(|| lost(id))
            };
            w.add_distinct(with(e, |p| led(p, &lead))?)?;
        }
        for ((id, _), listed) in &self.lists {
            let Some(e) = self.kept.list(*id) else {
                continue;
            };
            let own = |id: u64| number(id).ok_or_else(|| lost(id));
            let listed = listed.iter().map(|id| own(*id));
            let listed = refs(&listed.collect::<Result<Vec<_>, _>>()?);
            let (Some(part), Some((kind, name, context))) = (to.part(*id), shape(e)) else {
                w.add_distinct(with(e, |p| match p {
                    Param::List(_) => Ok(listed.clone()),
                    p => led(p, &own),
                })?)?;
                continue;
            };
            let rep = vec![s(name), listed, r(own(context)?)];
            let rep = w.add_distinct(Instance::simple(kind, rep))?;
            w.add_distinct(Instance::simple(
                "SHAPE_REPRESENTATION_RELATIONSHIP",
                vec![s(""), s(""), r(part.representation), r(rep)],
            ))?;
        }
        out.records += self.of_nets;
        for (net, _) in &self.nets {
            let at = NetPlace {
                kept: self.at,
                net: *net,
            };
            if let Some(root) = self.kept.root_of(*net).and_then(number) {
                out.nets.push(WrittenNet { at, root });
            }
        }
        Ok(())
    }
}

/// The contexts of the lists that are written again.
struct Contexts<'a> {
    kept: &'a KeptNets,
    /// The records of them that no net written has.
    more: BTreeMap<u64, &'a Instance>,
    /// The records looked at: `None` for one that cannot be written, or that needs one such.
    looked: BTreeMap<u64, Option<&'a Instance>>,
}

impl<'a> Contexts<'a> {
    /// Takes the record `id` and all it names into [`Self::more`], but for those in `records`.
    /// `false` where one is not there or `has` says that the file cannot have it.
    fn find(
        &mut self,
        id: u64,
        records: &BTreeMap<u64, &'a Instance>,
        has: impl Fn(&Instance) -> bool,
    ) -> bool {
        self.look(id, records, has);
        if matches!(self.looked.get(&id), Some(None)) {
            return false;
        }
        let mut open = vec![id];
        while let Some(id) = open.pop() {
            if let Some(Some(e)) = self.looked.get(&id)
                && self.more.insert(id, *e).is_none()
            {
                open.extend(refs_of(e));
            }
        }
        true
    }

    /// Looks at the record `id` and all it names, but for those in `records`: each once, whatever
    /// lists need it. One that cannot be written takes with it those that need it and no others.
    fn look(
        &mut self,
        id: u64,
        records: &BTreeMap<u64, &'a Instance>,
        has: impl Fn(&Instance) -> bool,
    ) {
        let mut named_by: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let (mut open, mut without) = (vec![id], Vec::new());
        while let Some(id) = open.pop() {
            if records.contains_key(&id) || self.looked.contains_key(&id) {
                continue;
            }
            let e = self.kept.list(id).or_else(|| self.kept.record(id));
            let e = e.filter(|e| has(e));
            self.looked.insert(id, e);
            let Some(e) = e else {
                without.push(id);
                continue;
            };
            for to in refs_of(e) {
                // One that was looked at for another list and cannot be written.
                if matches!(self.looked.get(&to), Some(None)) {
                    without.push(to);
                }
                named_by.entry(to).or_default().push(id);
                open.push(to);
            }
        }
        while let Some(id) = without.pop() {
            for by in named_by.remove(&id).into_iter().flatten() {
                if self.looked.insert(by, None).flatten().is_some() {
                    without.push(by);
                }
            }
        }
    }
}

/// A record of the nets handed in, looked at.
struct Looked {
    id: u64,
    editions: Option<Editions>,
    /// Why no net with it is written.
    cause: Option<NetCause>,
    /// The frame that asks for it, a filtration specification.
    filter_of: Option<Frame>,
}

/// The records of the nets `nets` of `kept`, by their ids. One that names a record with a cause has
/// that cause too: a net has all that its records name. `had` are the specifications that a frame
/// has from other nets.
fn look(
    kept: &KeptNets,
    nets: &[usize],
    names: &Known,
    there: &mut Anchors<'_, '_>,
    filters: &BTreeMap<Frame, &Filtration>,
    had: &BTreeSet<(Frame, u64)>,
    offered: &mut BTreeSet<Frame>,
) -> Vec<Looked> {
    let here = there.here;
    let of = |net: &usize| kept.records_of(*net);
    let mut ids: Vec<u64> = nets.iter().flat_map(of).copied().collect();
    ids.sort_unstable();
    ids.dedup();
    let mut known: BTreeMap<u64, Option<NetCause>> = BTreeMap::new();
    let mut fault = |anchor: u64| {
        let known = known.entry(anchor);
        *known.or_insert_with(|| there.fault(kept, anchor))
    };
    let mut named_by: Vec<Vec<usize>> = vec![Vec::new(); ids.len()];
    let mut out = Vec::with_capacity(ids.len());
    for (at, &id) in ids.iter().enumerate() {
        let record = kept.record(id);
        let mut cause = match record {
            Some(e) if has_form(e) => None,
            Some(_) => Some(NetCause::NoForm { record: id }),
            None => Some(NetCause::Missing { record: id }),
        };
        let mut filter_of = None;
        if let Some((frame, source)) = record.and_then(|e| kept.filter_frame(e, here))
            && let Some(filtration) = filters.get(&frame)
        {
            match filtration {
                Filtration::FromFile {
                    file,
                    entity,
                    specifications,
                } => {
                    // A number means a record only with its file.
                    let asked = *file == kept.nets.file()
                        && *entity == source
                        && specifications.contains(&id);
                    if asked && !had.contains(&(frame, id)) {
                        offered.insert(frame);
                        filter_of = Some(frame);
                    } else {
                        cause = Some(NetCause::OtherFilter { specification: id });
                    }
                }
                Filtration::None | Filtration::Filters(_) => {
                    if matches!(filtration, Filtration::None) {
                        offered.insert(frame);
                    }
                    cause = Some(NetCause::ReplacedFilter { specification: id });
                }
            }
        }
        for to in record.into_iter().flat_map(refs_of) {
            let place = ids.binary_search(&to).ok();
            match place.and_then(|p| named_by.get_mut(p)) {
                Some(by) => by.push(at),
                None => cause = cause.or_else(|| fault(to)),
            }
        }
        for by in kept.named_by(id) {
            if cause.is_none() && kept.is_of_part(*by) {
                cause = fault(*by);
            }
        }
        out.push(Looked {
            id,
            editions: record.and_then(|e| names.all(e)),
            cause,
            filter_of,
        });
    }
    let faulty = |(at, l): (usize, &Looked)| l.cause.map(|_| at);
    let mut open: VecDeque<usize> = out.iter().enumerate().filter_map(faulty).collect();
    while let Some(at) = open.pop_front() {
        let cause = out.get(at).and_then(|l| l.cause);
        for by in named_by
            .get_mut(at)
            .map(core::mem::take)
            .into_iter()
            .flatten()
        {
            if let Some(l) = out.get_mut(by).filter(|l| l.cause.is_none()) {
                l.cause = cause;
                open.push_back(by);
            }
        }
    }
    out
}

/// Whether every value of `e` can be written.
fn has_form(e: &Instance) -> bool {
    Writer::new().add_distinct(e.clone()).is_ok()
}

/// The editions that have the net `net` of `kept`, or why it is not written in any.
fn editions_of(kept: &KeptNets, net: usize, looked: &[Looked]) -> Result<Editions, NetCause> {
    let own_root = kept.root_of(net).ok_or(NetCause::NoEdition)?;
    let mut editions = Some((Ap242Edition::First, Ap242Edition::Fourth));
    let mut root = false;
    for id in kept.records_of(net) {
        let at = looked.binary_search_by_key(id, |l| l.id).ok();
        let missing = NetCause::Missing { record: *id };
        let record = at.and_then(|at| looked.get(at)).ok_or(missing)?;
        if let Some(cause) = record.cause {
            return Err(cause);
        }
        let both = editions.zip(record.editions);
        editions = both.map(|(a, b)| (a.0.max(b.0), a.1.min(b.1)));
        root |= *id == own_root;
    }
    if !root {
        return Err(NetCause::Missing { record: own_root });
    }
    let some = editions.filter(|(first, last)| first <= last);
    some.ok_or(NetCause::NoEdition)
}

/// What the file will have for the anchors.
struct Anchors<'a, 'p> {
    parts: &'a [Part<'p>],
    there: There<'a, 'p>,
    /// The meshes written, ascending, as the file counts them.
    meshes: &'a [usize],
    /// How many frames a tolerance has below its top one, by part.
    frames: BTreeMap<(usize, Record), usize>,
    here: &'a Here,
}

impl Anchors<'_, '_> {
    /// Why a net that names the anchor `id` of `kept` is not written, if there is a reason.
    fn fault(&mut self, kept: &KeptNets, id: u64) -> Option<NetCause> {
        let Some(anchor) = kept.anchor(id) else {
            return Some(NetCause::Missing { record: id });
        };
        if matches!(anchor, Anchor::List) {
            return Some(NetCause::List { anchor: id });
        }
        let item = match kept.settled(id) {
            Ok(item) => item,
            Err(cause) => return Some(cause),
        };
        let own = self.here.item(item);
        let there = own.map_or(Some(false), |item| self.has(anchor, item));
        match there {
            None => Some(NetCause::OtherKind { anchor: id, item }),
            Some(false) => Some(NetCause::NotWritten { anchor: id, item }),
            Some(true) => None,
        }
    }

    /// Whether the file has `item` for `anchor`; `None` where it is no such thing.
    fn has(&mut self, anchor: Anchor, item: NewItem) -> Option<bool> {
        Some(match (anchor, item) {
            (Anchor::Part { .. }, NewItem::Part(part)) => self.there.part(part).is_some(),
            (Anchor::Occurrence { .. }, NewItem::Occurrence { part, child }) => {
                let use_of = Target::Occurrence { part, child };
                self.there.has(&use_of).is_ok()
            }
            (Anchor::Body(_), NewItem::Body { part, body }) => {
                self.there.has(&Target::Body { part, body }).is_ok()
            }
            (Anchor::Mesh(_), NewItem::Mesh(mesh)) => self.meshes.binary_search(&mesh).is_ok(),
            (Anchor::Vertex(_), NewItem::Vertex { part, body, vertex }) => {
                self.there.vertex(part, body, vertex)
            }
            (Anchor::Face(_), NewItem::Face { .. }) | (Anchor::Edge(_), NewItem::Edge { .. }) => {
                let target = item.on().map(|(part, on)| Target::Item { part, on });
                target.is_some_and(|target| self.there.has(&target).is_ok())
            }
            (
                Anchor::Pmi {
                    record: was,
                    entity,
                    ..
                },
                NewItem::Record { part, record },
            ) => {
                if ids::record_key(was).0 != ids::record_key(record).0 {
                    return None;
                }
                let written = self.there.has(&Target::Record { part, record }).is_ok();
                written && self.has_entity(part, record, entity)
            }
            _ => return None,
        })
    }

    /// Whether the PMI record `record` of part `part` is written with an entity as `entity`.
    fn has_entity(&mut self, part: usize, record: Record, entity: PmiEntity) -> bool {
        let pmi = self.parts.get(part).map(|p| &p.pmi);
        match (entity, record) {
            (PmiEntity::Own, _) | (PmiEntity::Datum, Record::Datum(_)) => true,
            (PmiEntity::Datum, Record::Dimension(k)) => {
                let size = pmi.and_then(|p| p.dimensions.get(k));
                size.is_some_and(|d| d.datum.is_some())
            }
            (PmiEntity::Lower(n), _) => {
                let below = || {
                    let top = pmi.and_then(|p| match record {
                        Record::Tolerance(k) => p.tolerances.get(k),
                        Record::Overall(k) => p.overall.get(k),
                        Record::Unspecified(k) => p.unspecified.get(k),
                        _ => None,
                    });
                    let mut open: Vec<&Tolerance<On>> = top.into_iter().collect();
                    let mut below = 0;
                    while let Some(t) = open.pop() {
                        below += t.lower.len();
                        open.extend(&t.lower);
                    }
                    below
                };
                n < *self.frames.entry((part, record)).or_insert_with(below)
            }
            (PmiEntity::Datum, _) => false,
        }
    }
}

/// The entities of a part, in the file.
pub(super) struct PartEntities {
    pub product: u64,
    pub version: u64,
    pub definition: u64,
    pub shape: u64,
    /// The representation that the others are related to and that places the children.
    pub representation: u64,
    /// Those of its solids and of its sheets.
    pub reps: [Option<u64>; 2],
    pub meshes: Option<u64>,
    /// The first id of each body's surface model.
    pub sheets_from: Vec<Option<u64>>,
    /// Whether it has children.
    pub assembly: bool,
}

impl PartEntities {
    /// The representation that has the item `id` of its body `body`.
    fn with(&self, body: usize, id: u64) -> Option<u64> {
        let from = self.sheets_from.get(body).copied().flatten();
        let [solids, sheets] = self.reps;
        if from.is_some_and(|from| id >= from) {
            sheets
        } else {
            solids
        }
    }

    /// The representation with its shape.
    fn main(&self) -> u64 {
        let [solids, sheets] = self.reps;
        let own = solids.or(sheets).or(self.meshes);
        own.filter(|_| !self.assembly)
            .unwrap_or(self.representation)
    }
}

/// The entities of the file that an anchor becomes, beside those an identifier can stand on
/// ([`ids::Entities`]).
#[derive(Default)]
pub(super) struct Entities {
    parts: BTreeMap<usize, PartEntities>,
    /// The shape and the placement of each child, by part and child.
    uses: BTreeMap<(usize, usize), [u64; 2]>,
    /// The part and the solid or shell of each mesh.
    meshes: BTreeMap<usize, (usize, u64)>,
    records: BTreeMap<(usize, ids::RecordKey, PmiEntity), u64>,
}

impl Entities {
    pub fn part(&mut self, part: usize, entities: PartEntities) {
        self.parts.insert(part, entities);
    }

    pub fn occurrence(&mut self, part: usize, child: usize, shape: u64, placement: u64) {
        self.uses.insert((part, child), [shape, placement]);
    }

    pub fn meshes(&mut self, part: usize, of: &[(usize, u64)]) {
        self.meshes
            .extend(of.iter().map(|&(k, id)| (k, (part, id))));
    }

    pub fn records(&mut self, part: usize, of: Vec<(Record, PmiEntity, u64)>) {
        let of = of.into_iter();
        self.records
            .extend(of.map(|(record, e, id)| ((part, ids::record_key(record), e), id)));
    }
}

/// Where the references of the records of one [`KeptNets`] to its anchors lead.
struct Leads<'a> {
    kept: &'a KeptNets,
    here: &'a Here,
    ids: &'a ids::Entities,
    made: &'a Entities,
}

impl Leads<'_> {
    /// The anchor `id` and its new item, as this file has it.
    fn item(&self, id: u64) -> Option<(Anchor, NewItem)> {
        let (anchor, item) = (self.kept.anchor(id)?, self.kept.item(id)?);
        Some((anchor, self.here.item(item)?))
    }

    /// The part whose representation the anchor `id` is.
    fn part(&self, id: u64) -> Option<&PartEntities> {
        match self.item(id)? {
            (
                Anchor::Part {
                    record: PartRecord::Representation,
                    ..
                },
                NewItem::Part(part),
            ) => self.made.parts.get(&part),
            _ => None,
        }
    }

    /// The representations that have the items `e` names, by part: that of the first. None where it
    /// names no representation.
    fn beside(&self, e: &Instance) -> BTreeMap<usize, u64> {
        let mut out = BTreeMap::new();
        if !refs_of(e).any(|id| self.part(id).is_some()) {
            return out;
        }
        for id in refs_of(e) {
            let Some((_, item)) = self.item(id) else {
                continue;
            };
            let on = match item {
                NewItem::Body { part, body }
                | NewItem::Face { part, body, .. }
                | NewItem::Edge { part, body, .. }
                | NewItem::Vertex { part, body, .. } => Some((part, Some(body))),
                NewItem::Mesh(mesh) => self.made.meshes.get(&mesh).map(|m| (m.0, None)),
                _ => None,
            };
            let Some((part, body)) = on else { continue };
            let entity = self.entity(id, &BTreeMap::new());
            let made = self.made.parts.get(&part);
            let rep = made.zip(entity).and_then(|(made, entity)| match body {
                Some(body) => made.with(body, entity),
                None => made.meshes,
            });
            if let Some(rep) = rep {
                out.entry(part).or_insert(rep);
            }
        }
        out
    }

    /// The entity that the anchor `id` becomes in a record that names items in the representations
    /// `beside`.
    fn entity(&self, id: u64, beside: &BTreeMap<usize, u64>) -> Option<u64> {
        let first = |target| self.ids.get(&target).first().copied();
        let (anchor, item) = self.item(id)?;
        match (anchor, item) {
            (Anchor::Part { record, .. }, NewItem::Part(part)) => {
                let made = self.made.parts.get(&part)?;
                Some(match record {
                    PartRecord::Product => made.product,
                    PartRecord::Version => made.version,
                    PartRecord::Definition => made.definition,
                    PartRecord::Shape => made.shape,
                    PartRecord::Representation => {
                        beside.get(&part).copied().unwrap_or_else(|| made.main())
                    }
                })
            }
            (Anchor::Occurrence { record, .. }, NewItem::Occurrence { part, child }) => {
                let uses = || self.made.uses.get(&(part, child));
                match record {
                    UseRecord::Usage => first(Target::Occurrence { part, child }),
                    UseRecord::Shape => uses().map(|u| u[0]),
                    UseRecord::Placement => uses().map(|u| u[1]),
                }
            }
            (_, NewItem::Body { part, body }) => first(Target::Body { part, body }),
            (_, NewItem::Face { .. } | NewItem::Edge { .. } | NewItem::Vertex { .. }) => {
                let (part, on) = item.on()?;
                first(Target::Item { part, on })
            }
            (_, NewItem::Mesh(mesh)) => self.made.meshes.get(&mesh).map(|m| m.1),
            (Anchor::Pmi { entity, .. }, NewItem::Record { part, record }) => {
                if entity == PmiEntity::Own {
                    return first(Target::Record { part, record });
                }
                let key = (part, ids::record_key(record), entity);
                self.made.records.get(&key).copied()
            }
            _ => None,
        }
    }
}

/// The entity ids that `e` refers to, in its order.
fn refs_of(e: &Instance) -> impl Iterator<Item = u64> {
    e.records()
        .iter()
        .flat_map(|r| &r.params)
        .flat_map(named_in)
}

/// `e` with each parameter as `to` gives it.
fn with(
    e: &Instance,
    mut to: impl FnMut(&Param) -> Result<Param, WriteError>,
) -> Result<Instance, WriteError> {
    let mut record = |r: &P21Record| {
        let params = r.params.iter().map(&mut to).collect::<Result<_, _>>()?;
        Ok::<_, WriteError>(P21Record::new(&*r.name, params))
    };
    Ok(match e {
        Instance::Simple(r) => Instance::Simple(record(r)?),
        Instance::Complex(parts) => {
            Instance::Complex(parts.iter().map(record).collect::<Result<_, _>>()?)
        }
    })
}

/// `p` with each reference as `to` gives it.
fn led(p: &Param, to: &dyn Fn(u64) -> Result<u64, WriteError>) -> Result<Param, WriteError> {
    Ok(match p {
        Param::Ref(id) => Param::Ref(to(*id)?),
        Param::List(l) => Param::List(l.iter().map(|p| led(p, to)).collect::<Result<_, _>>()?),
        Param::Typed { name, value } => Param::typed(&**name, led(value, to)?),
        p => p.clone(),
    })
}

/// Move one record of a self-contained writer section past `offset` records.
pub(super) fn shifted(e: &Instance, offset: u64) -> Result<Instance, WriteError> {
    with(e, |p| led(p, &|id| Ok(offset + id)))
}

/// Whether `e` has one list, and nothing in it.
fn is_empty_list(e: &Instance) -> bool {
    let params = e.records().iter().flat_map(|r| &r.params);
    let mut lists = params.filter_map(Param::as_list);
    lists.next().is_some_and(<[Param]>::is_empty) && lists.next().is_none()
}

/// The representations of a part that may have only what a net gives them. The others have rules
/// for what is in them, as that an `ADVANCED_BREP_SHAPE_REPRESENTATION` has a solid.
const FREE: [&str; 3] = [
    "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
    "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
    "TESSELLATED_SHAPE_REPRESENTATION",
];

/// What says that something is at an item of a representation, and names both: the representation
/// has to have the item (ISO 10303-41, `item_identified_representation_usage`).
const USAGES: [&str; 4] = [
    "CHAIN_BASED_GEOMETRIC_ITEM_SPECIFIC_USAGE",
    "CHAIN_BASED_ITEM_IDENTIFIED_REPRESENTATION_USAGE",
    "GEOMETRIC_ITEM_SPECIFIC_USAGE",
    "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
];

/// The kind that a representation `e` of a part is written as with some of its items, its name and
/// its context.
fn shape(e: &Instance) -> Option<(&'static str, &str, u64)> {
    let own = e.record("REPRESENTATION");
    let params = own.or_else(|| Some(&*e.records().first()?.params));
    let [name, Param::List(_), Param::Ref(context), ..] = params? else {
        return None;
    };
    let kind = FREE.iter().find(|k| e.has(k)).copied();
    Some((
        kind.unwrap_or("SHAPE_REPRESENTATION"),
        name.as_str().unwrap_or_default(),
        *context,
    ))
}
