// Written for solidcorex (scx#561). Apache-2.0.
//! The records of a file that an import does not use, for a caller to keep with the design and
//! write back: its requirements, documents, saved views or ply tables.
//!
//! [`read`] gives them as **nets**. A [`Net`] is one record, its root, with everything that record
//! needs to be read again. It ends at the **anchors**: the records the import did use, each given
//! as the item the caller knows it by ([`Anchor`]). A requirement on a face is the net of the
//! requirement, the shape aspect it is on and the usage that names the face, and its anchors are
//! the face and the records of the part that these name.
//!
//! The records are those of the file, unchanged and under their own entity ids
//! ([`Nets::low_level`]). **Nothing here interprets them or checks them**: a net says which groups of
//! the import report it is of ([`Net::what`]), not what it means or whether it still holds after
//! the part has changed.
//!
//! **What belongs to a net.** All that its root refers to, and what that refers to, down to the
//! anchors. A record that only says something about another belongs to that other's net, which does
//! not name it: the date and the person of an approval, a second name, the usage of a face, the
//! further end of a relationship. Where such a record is itself one the import reports, it goes
//! only with a record that is in a net without it: so two requirements on one shape aspect are two
//! nets.
//!
//! **What is a root.** Each unused record that no other holds in this sense, and what the import
//! passes over in silence but holds one: the assignment of a document to a part, the
//! representation that lists a free surface. Of records that hold one another in a ring there is
//! one, the first that the report counts or else the first. So every record the report counts is
//! in a net or in [`Nets::left_out`], and a net has no other within it. What several nets need, as
//! a person that two requirements name, is in each of them and only once in [`Nets::low_level`].
//!
//! **What a net does not say.** An anchor can name a record of a net that does not name it back:
//! the part's representation lists a free surface, a tolerance has the measure that a net qualifies,
//! and the styles, the layers and the hidden items are lists the import reads. [`Nets::named_by`]
//! has these. And a net can hold what a reader of this crate gives as well, as an attribute with a
//! value it reads and another it does not.
//!
//! A caller saves them with its design as a text ([`Nets::to_text`]), which has the anchors and
//! which file it was ([`Nets::file`]) with the records, and hands them to the next write with what
//! each anchor is then ([`KeptNets`](crate::write::KeptNets)).
//!
//! An anchor is what the file's *read* took. A body or a mesh that [`import`](crate::import()) then
//! could not build is an anchor all the same, and the caller has it among those not built.
//!
//! [`read`] is a call of its own, which reads the file again; an import that does not ask for the
//! nets does nothing for them.
mod anchors;
mod graph;
mod saved;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::protocol::Ap242Edition;
use scx_p21::{DataSection, Exchange};

use crate::error::StepError;
use crate::pmi;
use crate::read::{ReadOptions, read_with};
use crate::unused::Kinds;
use graph::{Graph, Room};
pub use saved::{FileId, LoadError};

/// How much [`read`] gives. What is over it is in [`Nets::left_out`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    /// The most nets.
    pub nets: usize,
    /// The most records of all nets together, one that several share counted for each. Of what
    /// they share, sixteen times as many values are gone through again, for the nets that did not
    /// fit too.
    pub records: usize,
    /// The most bytes of the records given, each once: those of their names, texts and binaries,
    /// and eight for each other value and list. What is left of them is for
    /// what the lists that name a record say beside it, which a write puts back.
    pub bytes: usize,
}

impl Default for Limits {
    /// 100,000 nets, 1,000,000 records and 64 MiB.
    fn default() -> Self {
        Self {
            nets: 100_000,
            records: 1_000_000,
            bytes: 64 << 20,
        }
    }
}

/// The unused records of a file ([`read`]), kept apart from it: this holds its own copy of them
/// and nothing else of the file but its header.
///
/// **What stays the same** over the versions of this crate is what these methods say: which nets
/// there are, what each is of, and which anchors it ends at. [`Self::low_level`] gives the records
/// themselves in the form of `scx-p21`, which can change with that crate.
///
/// **What this does not promise.** Written as a file, the records are no STEP model of their own:
/// they name anchors that are not among them, and an entity id means something in the file it was
/// read from alone. So whoever keeps a net has to keep what its anchors are with it. A net also
/// does not say whether it still holds after the design has changed.
#[derive(Clone, Debug, PartialEq)]
pub struct Nets {
    file: FileId,
    exchange: Exchange,
    source: Source,
    anchors: BTreeMap<u64, Anchor>,
    pub(crate) given: Vec<Net>,
    pub(crate) named: BTreeMap<u64, Vec<u64>>,
    /// The lists among the anchors in `named`, as records under their ids: a representation of a
    /// part, the styled items, a layer, the hidden items. Each is as the file has it but for its
    /// list, which is empty here. With a representation goes its context, which says in which
    /// units its items are, and what that needs. One that is not here has more than one list,
    /// names something else that the import used, or is over [`Limits::bytes`].
    pub(crate) lists: DataSection,
    left_out: Vec<LeftOut>,
    reported: usize,
    bytes: usize,
}

impl Nets {
    /// No nets of the file `file`.
    fn none(file: FileId, source: Source) -> Self {
        Self {
            file,
            exchange: Exchange {
                sections: vec![DataSection::default()].into(),
                ..Exchange::default()
            },
            source,
            anchors: BTreeMap::new(),
            given: Vec::new(),
            named: BTreeMap::new(),
            lists: DataSection::default(),
            left_out: Vec::new(),
            reported: 0,
            bytes: 0,
        }
    }

    /// The nets, in the order of their roots' ids.
    pub fn iter(&self) -> core::slice::Iter<'_, Net> {
        self.given.iter()
    }

    /// How many nets are given.
    #[must_use]
    pub fn len(&self) -> usize {
        self.given.len()
    }

    /// Whether no net is given. [`Self::left_out`] may still have some.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.given.is_empty()
    }

    /// The nets that are not given, in the same order. With [`Self::iter`] these are all.
    #[must_use]
    pub fn left_out(&self) -> &[LeftOut] {
        &self.left_out
    }

    /// How many records the import report counts in all, as
    /// [`ImportWarning::Unused`](crate::ImportWarning::Unused). Each is in a net or in one that is
    /// left out.
    #[must_use]
    pub fn reported(&self) -> usize {
        self.reported
    }

    /// How many records are held: those of all nets, each once.
    #[must_use]
    pub fn records(&self) -> usize {
        self.exchange.len()
    }

    /// How many bytes these have, as [`Limits::bytes`] counts them.
    #[must_use]
    pub fn bytes(&self) -> usize {
        self.bytes
    }

    /// The anchor `#id`: of a net, or one that [`Self::named_by`] gives.
    #[must_use]
    pub fn anchor(&self, id: u64) -> Option<Anchor> {
        self.anchors.get(&id).copied()
    }

    /// All anchors with their entity ids, ascending.
    pub fn anchors(&self) -> impl Iterator<Item = (u64, Anchor)> + '_ {
        self.anchors.iter().map(|(id, anchor)| (*id, *anchor))
    }

    /// The anchors that name the record `#id` of a net, ascending: the representation of a part
    /// for a free curve, the layers for a drawn annotation. The record does not say so itself.
    /// Not told of a context, which every representation names, nor of what a body or a mesh is
    /// made of.
    #[must_use]
    pub fn named_by(&self, id: u64) -> &[u64] {
        self.named.get(&id).map_or(&[], Vec::as_slice)
    }

    /// The file the entity ids are of: [`FileId::of`] gives the same for it again.
    #[must_use]
    pub fn file(&self) -> FileId {
        self.file
    }

    /// What was particular about the file as a whole.
    #[must_use]
    pub fn source(&self) -> Source {
        self.source
    }

    /// The records as the file has them, under its header and in one DATA section. This is a view
    /// of what is held, in the form of `scx-p21`, and no complete file
    /// ([what this does not promise](Self)). The file's signatures are not with it: they are of
    /// the whole file.
    #[must_use]
    pub fn low_level(&self) -> &Exchange {
        &self.exchange
    }
}

impl<'a> IntoIterator for &'a Nets {
    type Item = &'a Net;
    type IntoIter = core::slice::Iter<'a, Net>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl core::fmt::Display for Nets {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(
            f,
            "{} net(s) of unused records, {} record(s), as the file has them: neither interpreted \
             nor checked; {} net(s) left out",
            self.len(),
            self.records(),
            self.left_out.len()
        )?;
        if self.source.ends_early {
            f.write_str("; the file ends early, so a net may lack what came after")?;
        }
        Ok(())
    }
}

/// What a reader of [`Nets`] has to know of the file they are from ([`Nets::source`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Source {
    /// The file ended before its end, and only the records it holds whole were read
    /// ([`Exchange::ends_early`]). What a net is missing ([`Net::missing`]) may have stood there,
    /// and so may a record that would have said more about it.
    pub ends_early: bool,
    /// It has an ANCHOR section, which names records for other files. Its text is not read and
    /// not held here; [`Exchange::anchor`] has it.
    pub anchor_section: bool,
    /// It has a REFERENCE section: a record a net is missing can be one that this takes from
    /// another file. Its text is not read and not held here; [`Exchange::reference`] has it.
    pub reference_section: bool,
}

/// An unused record with all it needs ([module documentation](self)).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Net {
    root: u64,
    what: Vec<Arc<str>>,
    records: Vec<u64>,
    anchors: Vec<u64>,
    missing: Vec<u64>,
    edition: Option<Ap242Edition>,
}

impl Net {
    /// The record that nothing else in the net has to be there for (entity id).
    #[must_use]
    pub fn root(&self) -> u64 {
        self.root
    }

    /// What it is, in the words of [`ImportWarning::Unused`](crate::ImportWarning::Unused): the
    /// root's group first, then those of the other records the report counts, in its order.
    pub fn what(&self) -> impl ExactSizeIterator<Item = &str> {
        self.what.iter().map(|w| &**w)
    }

    /// Its records (entity ids, ascending), the root among them: [`Nets::low_level`] has each.
    #[must_use]
    pub fn records(&self) -> &[u64] {
        &self.records
    }

    /// Its anchors (entity ids, ascending): [`Nets::anchor`] tells each. Without one of them the
    /// net does not hold together.
    #[must_use]
    pub fn anchors(&self) -> &[u64] {
        &self.anchors
    }

    /// The records it names that the file does not have (entity ids, ascending). It was already
    /// incomplete in the file, unless [`Nets::source`] says why.
    #[must_use]
    pub fn missing(&self) -> &[u64] {
        &self.missing
    }

    /// The lowest edition of AP242 that has the entity type of every one of its records; `None`
    /// where none has all: a type of another schema or of the sender's own, or one that was taken
    /// out before another came. Whether each attribute allows its value in that edition is not
    /// looked at, but for the type of a `GPS_FILTER`, whose words are of edition 4.
    #[must_use]
    pub fn edition(&self) -> Option<Ap242Edition> {
        self.edition
    }
}

/// A net that is not given.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct LeftOut {
    /// Its root (entity id).
    pub root: u64,
    /// The limit it is over with the nets before it.
    pub over: Limit,
}

/// Which of the [`Limits`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Limit {
    /// [`Limits::nets`].
    Nets,
    /// [`Limits::records`].
    Records,
    /// [`Limits::bytes`].
    Bytes,
}

/// A record of the file that the import used, as the item the caller knows. A net refers to it and
/// does not hold it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Anchor {
    /// A record of a part. One that several parts have is given for the first.
    Part {
        /// The part, by [`Part::definition`](crate::Part::definition).
        definition: u64,
        /// Which of its records.
        record: PartRecord,
    },
    /// A record of an occurrence: the use of a part in an assembly, with its placement.
    Occurrence {
        /// The occurrence, by [`Use::entity`](crate::Use::entity).
        usage: u64,
        /// Which of its records.
        record: UseRecord,
    },
    /// A body, by [`ImportedBody::entity`](crate::ImportedBody::entity), one of construction
    /// geometry too.
    Body(u64),
    /// A mesh, by [`ListedMesh::entity`](crate::ListedMesh::entity).
    Mesh(u64),
    /// An `ADVANCED_FACE` or a `FACE_SURFACE` of a body.
    Face(u64),
    /// An `EDGE_CURVE` of a body.
    Edge(u64),
    /// A `VERTEX_POINT` of a body.
    Vertex(u64),
    /// Construction geometry that is no body and no mesh, by
    /// [`ConstructionItem::entity`](crate::construction::ConstructionItem::entity), or a
    /// representation that lists some, by
    /// [`ConstructionItem::representation`](crate::construction::ConstructionItem::representation).
    Construction(u64),
    /// Free curves and points of a part: the set, by
    /// [`PlacedCurves::entity`](crate::curves::PlacedCurves::entity), or a curve or point of it. A
    /// set that has more than these is unused as a whole, and in a net. A curve or point that an
    /// import with default settings does not make ([`CurveSet`](crate::curves::CurveSet)) is no
    /// anchor: a net on it has its record.
    Curves(u64),
    /// A dimension, a tolerance, a datum or a datum target.
    Pmi {
        /// Its part, by [`PartPmi::shape`](crate::pmi::PartPmi::shape).
        shape: u64,
        /// Its record in [`PartPmi::pmi`](crate::pmi::PartPmi::pmi).
        record: pmi::Record,
        /// Which of the entities it is.
        entity: PmiEntity,
    },
    /// The document of an external file, by
    /// [`ExternalFile::document`](crate::external::ExternalFile::document).
    File(u64),
    /// A list that the import reads itself: styled items with their colours, a layer, or what is
    /// hidden. The caller has it on the items.
    List,
}

/// A record of a part ([`Anchor::Part`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PartRecord {
    /// The `PRODUCT`.
    Product,
    /// The `PRODUCT_DEFINITION_FORMATION`: its version.
    Version,
    /// The `PRODUCT_DEFINITION`.
    Definition,
    /// The `PRODUCT_DEFINITION_SHAPE`.
    Shape,
    /// A representation of its shape.
    Representation,
}

/// A record of an occurrence ([`Anchor::Occurrence`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UseRecord {
    /// The `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, or another kind of usage.
    Usage,
    /// The `PRODUCT_DEFINITION_SHAPE` its placement is given on.
    Shape,
    /// The relationship of the two representations that places it.
    Placement,
}

/// An entity of a dimension, a tolerance, a datum or a datum target ([`Anchor::Pmi`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum PmiEntity {
    /// Its own: of a datum its `DATUM_FEATURE`, of a composite tolerance its top frame.
    Own,
    /// The `DATUM` that a datum is, or that a size establishes.
    Datum,
    /// A frame below the top one of a composite tolerance, counted from 0: first those right
    /// below it, in their order, then in the same way those below the last of these, and so back.
    Lower(usize),
}

/// The records of `ex` that [`read`](crate::read()) with `opts` does not use, as nets.
///
/// This includes placement styles, even those resolved by [`crate::Import::presentation`].
/// A caller can keep a mesh override this way. When supplying a body or face override to
/// the writer directly, omit the corresponding net to avoid writing it twice.
///
/// The anchors are those of an [`import`](crate::import()) with default settings. One with others
/// can lack some, as a curve that a smaller budget did not make: who pairs the nets with such an
/// import looks whether each item is there, and keeps the file or says so where it is not. A write
/// leaves out and lists a net on an anchor that the caller has no item for.
///
/// The work grows with the file and with `limits`, whatever the records refer to.
pub fn read(ex: &Exchange, opts: &ReadOptions, limits: &Limits) -> Result<Nets, StepError> {
    let whole = read_with(ex, opts, None, BTreeSet::new())?;
    let mut kinds = Kinds::new(ex, &whole.taken);
    let used = kinds.used();
    let unused = kinds.unused(&used);
    let source = Source {
        ends_early: ex.ends_early.is_some(),
        anchor_section: ex.anchor.is_some(),
        reference_section: ex.reference.is_some(),
    };
    let mut out = Nets::none(FileId::of(ex), source);
    out.exchange.header = ex.header.clone();
    if unused.is_empty() {
        return Ok(out);
    }
    let anchors = anchors::of(ex, &whole);
    let graph = Graph::new(ex, &mut kinds, &whole, unused, &used, anchors);
    out.reported = graph.counted();
    let mut room = Room::new(limits);
    for root in graph.roots() {
        match graph.net(root, &mut room) {
            Ok(net) => out.given.push(net),
            Err(over) => out.left_out.push(LeftOut {
                root: graph.id(root),
                over,
            }),
        }
    }
    out.bytes = room.bytes_given(limits);
    out.named = graph.named(&room);
    (out.lists, _) = DataSection::new(None, graph.lists(&out.named, &mut room));
    let anchors = out.given.iter().flat_map(|n| &n.anchors);
    let anchors = anchors.chain(out.named.values().flatten()).copied();
    let anchors: BTreeSet<u64> = anchors.collect();
    let anchors = anchors
        .into_iter()
        .filter_map(|id| Some((id, graph.anchor(id)?)));
    out.anchors = anchors.collect();
    let (records, _) = DataSection::new(None, graph.given(&room));
    out.exchange.sections = vec![records].into();
    Ok(out)
}
