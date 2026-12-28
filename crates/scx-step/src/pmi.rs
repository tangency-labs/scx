// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! AP242 semantic PMI: datum features and datums, geometric tolerances with their datum
//! systems, and dimensions (sizes, distances, angles, a size of a pattern of like features),
//! each on the faces, edges and vertices it names.
//!
//! The records are plain data in a module per group (`datum` and `datum_modifier`, `tolerance`
//! with `zone`, `modifier`, `per_unit` and `contradiction`, `dimension`, `target`, `standard`, and
//! `part` for [`Pmi`]), generic over the item they name; those modules
//! read no file and know no body. What names either ([`On`], [`Item`], [`FileItem`]) is here, with
//! the reader.
//!
//! [`Pmi`] is the value both ways. The writer takes `Pmi<On>` per part
//! ([`Part::pmi`](crate::write::Part::pmi)) and writes each record whole. One that does not write
//! is left out, with what would mean something else without it, and listed
//! ([`Written::omitted`](crate::write::Written::omitted)), or refuses the whole file where the
//! caller asks for that ([`OnUnwritable`](crate::write::OnUnwritable)): a file never carries half
//! an annotation. [`read`] gives each part's `Pmi<FileItem>` on the file's own
//! `ADVANCED_FACE`, `EDGE_CURVE` and `VERTEX_POINT` ids, lists what it did not read with why
//! ([`Read::skipped`]), and names what a record it did read does not hold of the file
//! ([`Read::partial`]); [`on_bodies`] carries it onto the imported bodies, both lists with it.
//!
//! The entities follow the CAx-IF recommended practice for semantic PMI (RP 4.1) and the
//! AP242 ed4 long form's rules:
//! - a feature's items are one `GEOMETRIC_ITEM_SPECIFIC_USAGE` per representation, or an
//!   `ITEM_IDENTIFIED_REPRESENTATION_USAGE` with the set where it has several there (UR2: one
//!   usage per representation and aspect), the set a typed `SET_REPRESENTATION_ITEM`; the
//!   reader takes several usages too, and the items of a composite aspect's components
//!   (RP 4.1 §6.4, §6.5.1-2);
//! - a datum feature is a `DATUM_FEATURE` related to its `DATUM` (name `''`, WR4; the letters
//!   are its identification) by a `SHAPE_ASPECT_RELATIONSHIP`;
//! - a datum system is a `DATUM_SYSTEM` of `DATUM_REFERENCE_COMPARTMENT`s, primary first,
//!   named by its references (UR1 is name and shape); equal systems are one; a common datum
//!   (`A-B`) is a compartment whose base is a `COMMON_DATUM_LIST` of datum reference elements
//!   (RP 4.1 §6.9.8). Each element and the compartment can have their own modifiers.
//! - a zone that is no plain width is a `TOLERANCE_ZONE` with its `TOLERANCE_ZONE_FORM`; its
//!   directed and oriented subtypes have a datum system of their own. Projections, runout
//!   orientations and non-uniformity are zone definitions. The planes it lies by are shape
//!   aspects related to it (RP 4.1 §6.9.2).
//! - Ⓜ, Ⓛ and the other modifiers are `GEOMETRIC_TOLERANCE_WITH_MODIFIERS` and simple datum
//!   reference modifiers (§6.9.3, §6.9.7), a value per unit, an unequal disposition and an upper
//!   limit records of the tolerance beside them (§6.9.4-6);
//! - a tolerance all over is on the `PRODUCT_DEFINITION_SHAPE` itself (§6.3);
//! - a size is a `DIMENSIONAL_SIZE`, a distance a `DIMENSIONAL_LOCATION`, an angle an
//!   `ANGULAR_LOCATION`; the nominal value is a `SHAPE_DIMENSION_REPRESENTATION`, deviations a
//!   `PLUS_MINUS_TOLERANCE` of a `TOLERANCE_VALUE` and an ISO 286 class one of a
//!   `LIMITS_AND_FITS`; a basic or reference dimension has a `dimensional note`;
//! - an angle of one feature is an `ANGULAR_SIZE`, a size or a distance along a path one
//!   `..._WITH_PATH` (RP 4.1 §5.1.6-7); limits written as values are items beside the nominal
//!   one (§5.2.4), modifiers a `COMPOUND_REPRESENTATION_ITEM` of notes (§5.3), number formats
//!   and a `maximum` or `minimum` the qualifiers of a value (§5.2.2, §5.4), and a value whose
//!   format counts in another unit than the millimetre is written in that unit;
//! - a distance or an angle between components of an assembly, two parts or two placements of one,
//!   ends on `COMPONENT_PATH_SHAPE_ASPECT`s of the assembly (RP 4.1 §9.3.4). It reads with the items
//!   of each component's own part and the way to each ([`Placements`]), and is not written;
//! - a size of like features (`4X Ø6`) is on a `COMPOSITE_GROUP_SHAPE_ASPECT` described as
//!   `pattern of features`, related to one shape aspect per feature (RP 4.1 §6.4.1);
//! - a distance from a hole's centre ends on a `CENTRE_OF_SYMMETRY` derived from its cylinder
//!   face, not product definitional, and identified with the cylinder's axis, an
//!   `AXIS1_PLACEMENT` in a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` related to the face's
//!   representation (RP 4.1 §5.1.4). It reads back as the centre of that face; a centre of
//!   several faces derives from one aspect of them all, its geometry an axis or a placement in the middle plane;
//! - a size whose feature is a datum feature is one `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE`
//!   whose `applies_to` is itself (WR1).

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_p21::Exchange;
use scx_p21::exchange::{InIdOrder, Instance, Param};
use scx_p21::units::{UnitKind, unit_factor};

use crate::import::Built;
use crate::nets::PmiEntity;
use crate::units::scaled;

mod body_contexts;
mod contradiction;
pub mod counts;
mod datum;
mod datum_modifier;
mod dimension;
mod dimension_modifier;
mod dimensions;
pub mod elements;
mod format;
mod general;
pub(crate) mod generals;
mod held;
mod held_zone;
mod items;
mod losses;
mod modifier;
mod note;
mod notes;
mod part;
mod per_unit;
mod placements;
pub(crate) mod property;
mod standard;
pub mod symbol;
pub mod symbols;
mod target;
mod tolerance;
mod zone;

use body_contexts::body_contexts;
pub use contradiction::Contradiction;
pub use datum::{Compartment, Datum, DatumRef, Material};
pub use datum_modifier::{DatumModifier, DatumValue};
pub use dimension::{
    AngleSide, Bound, Dimension, Formats, Limit, Limits, Location, Measured, Placements, Qualifier,
    Range, Size,
};
pub use dimension_modifier::{DimensionModifier, Principle};
pub(crate) use dimensions::MAX_NOTES;
pub use format::{Format, Unit};
pub use general::{Allowed, Applies, Cell, General};
pub(crate) use held::MAX_HELD;
pub use losses::{Loss, Partial};
pub(crate) use losses::{MAX_TEXT, direction_relationship};
pub use modifier::ToleranceModifier;
pub use note::{Line, Note, NoteOn};
pub(crate) use notes::{PROPERTY as NOTE_PROPERTY, is_note};
pub use part::{Pmi, Record, Unspecified};
pub use per_unit::PerUnit;
pub(crate) use placements::placed_ends;
pub use property::Checks;
pub use standard::Standard;
pub use symbol::{Symbol, SymbolError};
pub use target::{Target, TargetKind, TargetShape};
pub use tolerance::{Tolerance, ToleranceKind};
pub use zone::{
    AffectedPlane, Projection, Runout, RunoutReference, Zone, ZoneDirection, ZoneWithDatum,
};

/// A face, an edge or a vertex of a written body, or the centre of a cylinder face.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Item {
    /// A face.
    Face(FaceId),
    /// An edge.
    Edge(EdgeId),
    /// A vertex.
    Vertex(VertexId),
    /// The axis of a cylinder face (a hole or boss seen end on); in its feature with other
    /// centres only.
    Centre(FaceId),
    /// The one centre of two faces or more together, in the file's order: the axis of a hole in
    /// halves, the middle plane of a slot's two sides. In its feature with other centres only.
    CentreOf(Vec<FaceId>),
}

/// An item of one body of a part: the body's index in the part (or in the imported bodies).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct On {
    /// The body's index.
    pub body: usize,
    /// The item.
    pub item: Item,
}

/// An item as the file names it: the entity id of an `ADVANCED_FACE`, `EDGE_CURVE` or
/// `VERTEX_POINT`, or the `ADVANCED_FACE` a centre of symmetry derives from.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FileItem {
    /// An `ADVANCED_FACE`.
    Face(u64),
    /// An `EDGE_CURVE`.
    Edge(u64),
    /// A `VERTEX_POINT`.
    Vertex(u64),
    /// The centre of symmetry of an `ADVANCED_FACE`.
    Centre(u64),
    /// The one centre of symmetry of several `ADVANCED_FACE`s together.
    CentreOf(Vec<u64>),
    /// Supplemental geometry the file names instead of a face, an edge or a vertex (RP 4.1
    /// §6.8: a point, a curve or a curve set, a surface, an axis, or a whole solid), by its
    /// entity id. No imported body has it, so [`on_bodies`] leaves a record with it out; the
    /// construction geometry of the file ([`ProductTree::construction`](crate::ProductTree))
    /// lists it by that id.
    Geometry(u64),
}

/// Why the reader left an entity out.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Skip {
    /// A shape aspect no usage names an item of.
    NoItems,
    /// A usage names something that is not a face, an edge, a vertex or supplemental geometry.
    NotAnItem {
        /// The entity named.
        entity: u64,
    },
    /// A centre of symmetry derived from something that is not a face, or from nothing.
    CentreNotOfOneFace,
    /// A feature whose centres of symmetry derive from more items, one counted for each centre,
    /// than the file has entities and 1024 more. Or a record past 64 times that for all features
    /// and all lists of the datum systems read, which records may share; or a
    /// dimension past 4 times that for the modifiers of all dimensions.
    TooManyItems,
    /// A datum feature with no datum letters, or a datum target related to no datum.
    NoLetters,
    /// A datum target whose description is none of the placed shapes (RP 4.1 Table 10) or the
    /// explicit `area` and `curve`.
    TargetKind(String),
    /// A placed datum target whose own context gives its place in a length unit with an SI prefix
    /// STEP does not define, where the part's bodies are not read in that context, or it is not
    /// certain that they are: how far away it is is not known. In the bodies' own context it is placed at the size they are read at,
    /// which the import's `UnknownPrefix` names.
    TargetUnit {
        /// The length unit (entity id).
        unit: u64,
    },
    /// A size name not in RP 4.1 Table 4.
    SizeName(String),
    /// A location name not in RP 4.1 Table 1 or Table 2.
    LocationName(String),
    /// A pattern of features with fewer than two features.
    PatternTooSmall,
    /// A `GEOMETRIC_TOLERANCE_RELATIONSHIP` that is not `composite` (`precedence` and
    /// `simultaneity` are not recommended, RP 4.1 §6.9.9), or a composite one whose frames
    /// cannot be read as a chain below a frame (a cycle, a frame below two, or one too deep),
    /// or whose frame below was itself skipped (that frame is listed with its cause) or is of
    /// another part.
    ToleranceRelationship,
    /// A nominal value that is no number, or it or a deviation in the wrong unit: an angle for a
    /// length, or the other way round. A dimension without a nominal value is
    /// read, its [`Dimension::value`] none.
    NoValue,
    /// A tolerance range that is neither a value nor an ISO 286 class.
    RangeKind,
    /// A tolerance with no length magnitude.
    NoMagnitude,
    /// A datum reference this reader does not read: one not on a `DATUM`, a nested common
    /// datum, a common datum with no elements, or with one and modifiers of the list's own, or a
    /// datum of another part where the tolerance's own has one of the same letters, which they
    /// would name.
    DatumReference,
    /// A dimension in an assembly whose ends are not placed by chains that hold together (RP 4.1
    /// §9.3.4): a chain is missing or empty, an occurrence in it is not of a part in the one before
    /// it, it comes to a part twice or goes deeper than the product tree is read
    /// ([`MAX_ASSEMBLY_DEPTH`](scx_p21::product::MAX_ASSEMBLY_DEPTH)), or its first or its last
    /// occurrence is not of the part whose shape aspect it leads from or to. Or the two ends start
    /// from two assemblies, are on two parts without a chain, or one without a chain, or the path
    /// between them, is on a face of a part placed in the assembly: which placement is not said.
    PlacementChain,
    /// An entity missing or of the wrong kind where a reference points.
    Broken,
    /// A dimension or a tolerance of a kind this reader has no record for, by its entity's name:
    /// a size as an angle (`ANGULAR_SIZE`), a size or a location along a path
    /// (`DIMENSIONAL_SIZE_WITH_PATH`), or a `GEOMETRIC_TOLERANCE` of no [`ToleranceKind`].
    Kind(String),
    /// A text note with no text.
    NoText,
    /// A text note on something other than a part, a feature of it or a record that is read.
    NotePlace {
        /// What it is on.
        entity: u64,
    },
    /// A text note past the lines and characters read of a file, which count each time several
    /// notes share them.
    TooManyNotes,
    /// A general tolerance past the values read of a file, which count each time several parts
    /// share them.
    TooManyTolerances,
    /// The file's drawn PMI (`DRAUGHTING_CALLOUT` and its kinds), all in one entry with the
    /// first one: how the annotations are drawn, not what they say.
    Callouts(usize),
}

/// An entity the reader left out, and why.
#[derive(Clone, Debug, PartialEq)]
pub struct Skipped {
    /// The datum feature, dimension, tolerance, datum target or note; of callouts the first.
    pub entity: u64,
    /// Why.
    pub why: Skip,
    /// What the file says of it that a record of it would not hold either (a projected zone on
    /// a tolerance with no items, say).
    pub lost: Vec<Loss>,
}

/// The PMI of one part of a file.
#[derive(Clone, Debug, PartialEq)]
pub struct PartPmi {
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub shape: u64,
    /// Its PMI on the file's entities.
    pub pmi: Pmi<FileItem>,
    /// The file's entities its records are read from, and the `DATUM`s they name.
    pub ids: RecordIds,
}

/// The file's entities of one part's PMI, beside its records: a record that is made and not read
/// has none. The `DATUM`s tell two datums of a part with the same letters apart, where a record
/// has the letters alone. Each list is in the order of the part's records of that kind.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RecordIds {
    /// Each datum's `DATUM`.
    pub datums: Vec<u64>,
    /// Each datum's `DATUM_FEATURE`, the entity its record is read from.
    pub features: Vec<u64>,
    /// Each tolerance's.
    pub tolerances: Vec<FrameIds>,
    /// Each tolerance's of the whole part.
    pub overall: Vec<FrameIds>,
    /// Each tolerance's of the faces without one of their own.
    pub unspecified: Vec<FrameIds>,
    /// The `DATUM` a dimension's feature establishes, where it does.
    pub dimensions: Vec<Option<u64>>,
    /// Each dimension's own entity.
    pub dimension_entities: Vec<u64>,
    /// The `DATUM` each datum target helps establish.
    pub targets: Vec<u64>,
    /// Each datum target's own entity.
    pub target_entities: Vec<u64>,
    /// Each note's `PROPERTY_DEFINITION`.
    pub notes: Vec<u64>,
    /// Each general tolerance's `PROPERTY_DEFINITION`.
    pub general: Vec<u64>,
}

/// The entities of one frame of a [`Tolerance`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FrameIds {
    /// The frame's own.
    pub entity: u64,
    /// The `DATUM` of each [`DatumRef`], compartment by compartment, the frame's first,
    /// then those of its directed or oriented zone.
    pub datums: Vec<u64>,
    /// Those of the frames below it, as in [`Tolerance::lower`].
    pub lower: Vec<Self>,
}

impl RecordIds {
    /// The place among the part's datums of the one that is the `DATUM` `id`, as a frame, a
    /// size or a target names it; none where that datum is not there (its feature was skipped,
    /// or did not come in on the bodies). Its letters would then find another with the same.
    #[must_use]
    pub fn datum(&self, id: u64) -> Option<usize> {
        self.datums.iter().position(|d| *d == id)
    }

    /// The record each entity is: a datum by its `DATUM_FEATURE` or its `DATUM`, a size that
    /// establishes a datum by itself or that `DATUM`, a tolerance by itself or a frame below it.
    /// A `DATUM` that only datum targets or datum references name is no record: they name the
    /// datum and are not it.
    #[must_use]
    pub fn records(&self) -> BTreeMap<u64, Record> {
        let all = self.entities().into_iter();
        all.map(|(id, (record, _))| (id, record)).collect()
    }

    /// [`Self::records`], each with which entity of the record it is.
    pub(crate) fn entities(&self) -> BTreeMap<u64, (Record, PmiEntity)> {
        fn put(
            out: &mut BTreeMap<u64, (Record, PmiEntity)>,
            ids: impl IntoIterator<Item = Option<u64>>,
            record: fn(usize) -> Record,
            entity: PmiEntity,
        ) {
            for (k, id) in ids.into_iter().enumerate() {
                if let Some(id) = id {
                    out.entry(id).or_insert_with(|| (record(k), entity));
                }
            }
        }
        // An entity's own record comes first, then the one of the datum it is.
        let own = |ids: &[u64]| ids.iter().copied().map(Some).collect::<Vec<_>>();
        let (is, datum) = (PmiEntity::Own, PmiEntity::Datum);
        let mut out = BTreeMap::new();
        put(&mut out, own(&self.features), Record::Datum, is);
        put(
            &mut out,
            own(&self.dimension_entities),
            Record::Dimension,
            is,
        );
        put(&mut out, own(&self.target_entities), Record::Target, is);
        put(&mut out, own(&self.notes), Record::Note, is);
        put(&mut out, own(&self.general), Record::General, is);
        let mut frames = |tops: &[FrameIds], record: fn(usize) -> Record| {
            for (k, top) in tops.iter().enumerate() {
                out.entry(top.entity).or_insert_with(|| (record(k), is));
                // In the order the writer has them, by which they are counted.
                let (mut frames, mut below) = (vec![top], 0..);
                while let Some(frame) = frames.pop() {
                    for (lower, n) in frame.lower.iter().zip(&mut below) {
                        let lowered = (record(k), PmiEntity::Lower(n));
                        out.entry(lower.entity).or_insert(lowered);
                        frames.push(lower);
                    }
                }
            }
        };
        frames(&self.tolerances, Record::Tolerance);
        frames(&self.overall, Record::Overall);
        frames(&self.unspecified, Record::Unspecified);
        put(&mut out, own(&self.datums), Record::Datum, datum);
        let established = self.dimensions.iter().copied();
        put(&mut out, established, Record::Dimension, datum);
        out
    }

    /// Those of the records that are not in `left`.
    fn without(&self, left: &[(Record, FileItem)]) -> Self {
        fn kept<T: Clone>(all: &[T], gone: impl Fn(usize) -> bool) -> Vec<T> {
            let kept = all.iter().enumerate().filter(|(k, _)| !gone(*k));
            kept.map(|(_, x)| x.clone()).collect()
        }
        let left: BTreeSet<Record> = left.iter().map(|(r, _)| *r).collect();
        Self {
            datums: kept(&self.datums, |k| left.contains(&Record::Datum(k))),
            features: kept(&self.features, |k| left.contains(&Record::Datum(k))),
            tolerances: kept(&self.tolerances, |k| left.contains(&Record::Tolerance(k))),
            overall: kept(&self.overall, |k| left.contains(&Record::Overall(k))),
            unspecified: kept(&self.unspecified, |k| {
                left.contains(&Record::Unspecified(k))
            }),
            dimensions: kept(&self.dimensions, |k| left.contains(&Record::Dimension(k))),
            dimension_entities: kept(&self.dimension_entities, |k| {
                left.contains(&Record::Dimension(k))
            }),
            targets: kept(&self.targets, |k| left.contains(&Record::Target(k))),
            target_entities: kept(&self.target_entities, |k| left.contains(&Record::Target(k))),
            notes: kept(&self.notes, |k| left.contains(&Record::Note(k))),
            // On no item, so none is left out.
            general: self.general.clone(),
        }
    }
}

/// What [`read`] finds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Read {
    /// Each part with PMI, in the order of its shape's id.
    pub parts: Vec<PartPmi>,
    /// What was not read.
    pub skipped: Vec<Skipped>,
    /// What the records that were read do not hold of the file, one entry for each thing. Two
    /// `DATUM`s of the same letters ([`Loss::DuplicateDatumLetters`]) are here also where neither
    /// is a record's, so not every entry joins one.
    pub partial: Vec<Partial>,
}

impl Read {
    /// The record each entity of the file is ([`RecordIds::records`]), with the place of its part
    /// in [`Read::parts`]: what refers to an entity, as a callout's link does
    /// ([`Link::definition`](crate::callouts::Link::definition)), finds the record.
    #[must_use]
    pub fn records(&self) -> BTreeMap<u64, (usize, Record)> {
        let mut out = BTreeMap::new();
        for (part, p) in self.parts.iter().enumerate() {
            for (id, record) in p.ids.records() {
                out.entry(id).or_insert((part, record));
            }
        }
        out
    }
}

/// The semantic PMI of `ex`, each part's on its own entities. A file with none reads as none;
/// what this reader does not understand is listed in [`Read::skipped`] and the rest is read,
/// with what a record does not hold in [`Read::partial`].
#[must_use]
pub fn read(ex: &Exchange) -> Read {
    read_by(&Reader::new(ex), losses::Room::new(ex.instances().count()))
}

/// [`read`], of the file `r` was made of, with `room` for what the records do not hold.
fn read_by(r: &Reader<'_>, room: losses::Room) -> Read {
    let mut parts: BTreeMap<u64, (Pmi<FileItem>, RecordIds)> = BTreeMap::new();
    let mut skipped = Vec::new();
    let mut done = Done {
        room,
        ..Done::default()
    };
    let shape_of = |aspect: u64| r.shape(aspect).unwrap_or(0);
    // Of an id two DATA sections define the first, as a reference to it finds it.
    for (id, e) in r.all.iter() {
        let is = |n: &str| e.has(n);
        if is("DATUM_FEATURE") && !is("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            match r.datum(id, &mut done.room) {
                Ok((d, datum)) => {
                    let (pmi, ids) = parts.entry(shape_of(id)).or_default();
                    pmi.datums.push(d);
                    ids.datums.push(datum);
                    ids.features.push(id);
                }
                Err(why) => r.skip(id, why, &mut done, &mut skipped),
            }
        } else if dimensions::ENTITIES.iter().any(|n| is(n)) {
            match r.dimension(id, e, &mut done.room) {
                Ok((shape, d, datum)) => {
                    r.keep(id, &mut done);
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.dimensions.push(d);
                    ids.dimensions.push(datum);
                    ids.dimension_entities.push(id);
                }
                Err(why) => r.skip(id, why, &mut done, &mut skipped),
            }
        } else if is("PLACED_DATUM_TARGET_FEATURE") || is("DATUM_TARGET") {
            match r.target(id, e, &mut done.room) {
                Ok((shape, t, datum)) => {
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.targets.push(t);
                    ids.targets.push(datum);
                    ids.target_entities.push(id);
                }
                Err(why) => r.skip(id, why, &mut done, &mut skipped),
            }
        } else if r.lowers.contains(&id) {
            // A frame below another is read with it.
        } else if let Some(kind) = e.records().iter().find_map(|x| ToleranceKind::of(&x.name)) {
            match r.tolerance(id, e, kind, &mut done.room) {
                Ok((shape, mut t)) => {
                    done.frames.insert(id);
                    r.keep(id, &mut done);
                    r.lower_frames(id, shape, &mut t, 0, &mut done, &mut skipped);
                    let (pmi, ids) = parts.entry(shape).or_default();
                    if r.is_unspecified(id) {
                        pmi.unspecified.push(t.0);
                        ids.unspecified.push(t.1);
                    } else if t.0.items.is_empty() {
                        pmi.overall.push(t.0);
                        ids.overall.push(t.1);
                    } else {
                        pmi.tolerances.push(t.0);
                        ids.tolerances.push(t.1);
                    }
                }
                Err(why) => {
                    r.skip_frames(id, &why, &mut done, &mut skipped);
                }
            }
        } else if let Some(kind) = losses::unread(e) {
            let why = Skip::Kind(kind.to_owned());
            if losses::is_tolerance(e) {
                r.skip_frames(id, &why, &mut done, &mut skipped);
            } else {
                r.skip(id, why, &mut done, &mut skipped);
            }
        }
    }
    // What no chain led to: a cycle of frames below one another, or a relationship of one.
    for &id in &r.lowers {
        if done.frames.insert(id) {
            r.skip(id, Skip::ToleranceRelationship, &mut done, &mut skipped);
        }
    }
    let composites = r.composites.iter().map(|c| c.0);
    for rel in composites.filter(|rel| done.relationships.insert(*rel)) {
        skipped.push(Skipped {
            entity: rel,
            why: Skip::ToleranceRelationship,
            lost: Vec::new(),
        });
    }
    skipped.extend(r.other_relationships.iter().map(|&rel| Skipped {
        entity: rel,
        why: Skip::ToleranceRelationship,
        lost: Vec::new(),
    }));
    r.general(&mut parts, &mut skipped);
    r.notes(&mut parts, &mut skipped);
    skipped.extend(losses::callouts(&r.all));
    done.partial.extend(r.duplicate_letters(&mut done.room));
    if !parts.is_empty() {
        let standards = Reader::standards(&r.all);
        for (&shape, (pmi, _)) in &mut parts {
            let pd = r
                .find(shape)
                .and_then(|e| e.params().get(2))
                .and_then(Param::as_ref_id);
            pmi.standard = pd.and_then(|pd| standards.get(&pd).map(|(_, s)| s.owned()));
        }
    }
    Read {
        parts: parts
            .into_iter()
            .map(|(shape, (pmi, ids))| PartPmi { shape, pmi, ids })
            .collect(),
        skipped,
        partial: done.partial,
    }
}

/// Whether `e` is an entity of a PMI record, read by [`read`] or not: a datum or its feature, a
/// dimension, a tolerance or a datum target.
pub(crate) fn is_record(e: &Instance) -> bool {
    const OTHERS: [&str; 5] = [
        "COMMON_DATUM",
        "DATUM",
        "DATUM_FEATURE",
        "DATUM_TARGET",
        "PLACED_DATUM_TARGET_FEATURE",
    ];
    let named = |n: &str| OTHERS.contains(&n) || dimensions::ENTITIES.contains(&n);
    e.records()
        .iter()
        .any(|r| named(&r.name) || ToleranceKind::of(&r.name).is_some())
        || losses::unread(e).is_some()
}

/// The PMI of one part on the imported bodies.
#[derive(Clone, Debug, PartialEq)]
pub struct PartOnBodies {
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub shape: u64,
    /// Its PMI on the bodies.
    pub pmi: Pmi<On>,
    /// The file's entities of these records, those of the ones left out with them.
    pub ids: RecordIds,
    /// Each record of the [`PartPmi`] left out, by its place there, with the item that came in
    /// as nothing.
    pub left: Vec<(Record, FileItem)>,
}

/// What [`on_bodies`] makes of a [`Read`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OnBodies {
    /// Each part of the [`Read`], in its order.
    pub parts: Vec<PartOnBodies>,
    /// [`Read::skipped`].
    pub skipped: Vec<Skipped>,
    /// [`Read::partial`].
    pub partial: Vec<Partial>,
}

/// `read` on the imported bodies `built` (an [`Import`](crate::Import)'s `built`): each file
/// item becomes every item of every body that stands for it, a centre the one face it derives
/// from. A record with an item that came in as nothing is left out and listed with that item.
/// What the reader itself left out comes along in the same two lists.
#[must_use]
pub fn on_bodies<'b>(read: &Read, built: impl IntoIterator<Item = &'b Built>) -> OnBodies {
    let mut faces: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    let mut edges: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    let mut vertices: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    for (body, b) in built.into_iter().enumerate() {
        for &(id, f) in &b.faces {
            faces.entry(id).or_default().push(On {
                body,
                item: Item::Face(f),
            });
        }
        let mut seen = BTreeSet::new();
        for &(id, e) in &b.edges {
            if seen.insert((id, e)) {
                edges.entry(id).or_default().push(On {
                    body,
                    item: Item::Edge(e),
                });
            }
        }
        let mut seen = BTreeSet::new();
        for &(id, v) in &b.vertices {
            if seen.insert((id, v)) {
                vertices.entry(id).or_default().push(On {
                    body,
                    item: Item::Vertex(v),
                });
            }
        }
    }
    // The one face a file's face came in as, with its body; none for several.
    let one_face = |id: &u64| match faces.get(id).map(Vec::as_slice) {
        Some(
            [
                On {
                    body,
                    item: Item::Face(f),
                },
            ],
        ) => Some((*body, *f)),
        _ => None,
    };
    let on = |item: &FileItem| {
        let found = match item {
            FileItem::Face(id) => faces.get(id).cloned(),
            FileItem::Edge(id) => edges.get(id).cloned(),
            FileItem::Vertex(id) => vertices.get(id).cloned(),
            FileItem::Geometry(_) => None,
            FileItem::Centre(id) => one_face(id).map(|(body, f)| {
                vec![On {
                    body,
                    item: Item::Centre(f),
                }]
            }),
            // All on one body, as the item is.
            FileItem::CentreOf(ids) => ids
                .iter()
                .map(one_face)
                .collect::<Option<Vec<_>>>()
                .and_then(|found| {
                    let body = found.first()?.0;
                    let same = found.iter().all(|x| x.0 == body);
                    same.then(|| {
                        vec![On {
                            body,
                            item: Item::CentreOf(found.iter().map(|x| x.1).collect()),
                        }]
                    })
                }),
        };
        found.filter(|v| !v.is_empty()).ok_or_else(|| item.clone())
    };
    OnBodies {
        parts: read
            .parts
            .iter()
            .map(|part| {
                let (pmi, left) = part.pmi.map(on);
                PartOnBodies {
                    shape: part.shape,
                    pmi,
                    ids: part.ids.without(&left),
                    left,
                }
            })
            .collect(),
        skipped: read.skipped.clone(),
        partial: read.partial.clone(),
    }
}

/// Each general tolerance of `pmi` for the faces without one of their own
/// ([`Pmi::unspecified`]) held against every face of the part: the faces it misses, and those it
/// names that have a tolerance of its type already ([`Pmi::untoleranced`]). `pmi` is as [`on_bodies`] gives it for the imported
/// bodies `built`, of which the part's are those at `bodies`; the others are another part's.
#[must_use]
pub fn check_unspecified(pmi: &Pmi<On>, built: &[Built], bodies: &[usize]) -> Vec<Unspecified<On>> {
    let faces: Vec<On> = bodies
        .iter()
        .filter_map(|&body| Some((body, built.get(body)?)))
        .flat_map(|(body, b)| {
            b.faces.iter().map(move |&(_, f)| On {
                body,
                item: Item::Face(f),
            })
        })
        .collect();
    pmi.check_unspecified(&faces)
}

/// The name the writer gives the group of the faces without a tolerance of their own.
pub(crate) const UNSPECIFIED: &str = "unless otherwise specified";

/// The shape aspects whose items are their components' (ed4: `composite_shape_aspect` and its
/// subtypes, and `datum_feature`, a composite unit by RP 4.1 §6.5.2).
const COMPOSITES: [&str; 7] = [
    "COMPOSITE_SHAPE_ASPECT",
    "COMPOSITE_GROUP_SHAPE_ASPECT",
    "COMPOSITE_UNIT_SHAPE_ASPECT",
    "CONTINUOUS_SHAPE_ASPECT",
    "ALL_AROUND_SHAPE_ASPECT",
    "BETWEEN_SHAPE_ASPECT",
    "DATUM_FEATURE",
];

/// The geometric representation items a usage may name as supplemental geometry (RP 4.1 §6.8)
/// or, for a feature of a whole body, as its solid.
pub(crate) const SUPPLEMENTAL: [&str; 19] = [
    "CARTESIAN_POINT",
    "LINE",
    "CIRCLE",
    "ELLIPSE",
    "PARABOLA",
    "HYPERBOLA",
    "B_SPLINE_CURVE",
    "TRIMMED_CURVE",
    "COMPOSITE_CURVE",
    "POLYLINE",
    "GEOMETRIC_SET",
    "GEOMETRIC_CURVE_SET",
    "PLANE",
    "CYLINDRICAL_SURFACE",
    "B_SPLINE_SURFACE",
    "AXIS1_PLACEMENT",
    "AXIS2_PLACEMENT_3D",
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
];

/// The documents the dimensioning standards of the file's parts are read from
/// ([`Pmi::standard`]), also of a part without other PMI, and those its general tolerances
/// ([`Pmi::general`]) are.
pub(crate) fn standard_documents(ex: &Exchange) -> BTreeSet<u64> {
    let all = ex.in_id_order();
    let standards = Reader::standards(&all).into_values();
    let mut out: BTreeSet<u64> = standards.map(|(document, _)| document).collect();
    if generals::any(&all) {
        out.extend(Reader::new(ex).general(&mut BTreeMap::new(), &mut Vec::new()));
    }
    out
}

/// The qualifiers of the dimensions' values, limits and deviations: number formats, bounds and
/// what else there is, all in a record or among its losses. Those of a tolerance's value are not
/// read.
pub(crate) fn dimension_qualifiers(ex: &Exchange) -> BTreeSet<u64> {
    let kinds = ["TYPE_QUALIFIER", "VALUE_FORMAT_TYPE_QUALIFIER"];
    let qualifies = |e: &Instance| kinds.iter().any(|k| e.has(k));
    // Many files have none, and the relations below take a pass of their own.
    if !ex.instances().any(|(_, e)| qualifies(e)) {
        return BTreeSet::new();
    }
    let r = Reader::new(ex);
    let values: BTreeSet<u64> = r.values.values().copied().collect();
    let items = values.into_iter().filter_map(|v| r.find(v)).flat_map(|v| {
        let items = losses::members(losses::representation(v).get(1));
        items.iter().filter_map(Param::as_ref_id)
    });
    let deviations = r.ranges.keys().flat_map(|&id| r.deviation_measures(id));
    let measures: BTreeSet<u64> = items.chain(deviations.flatten()).collect();
    let of = |id| r.qualifier_ids(id).collect::<Vec<_>>();
    measures.into_iter().flat_map(of).collect()
}

/// The lines the tolerances' affected planes are given by ([`AffectedPlane::Line`]), where a
/// record holds them: geometry whose shape the read has, not only its entity's id.
pub(crate) fn plane_lines(ex: &Exchange) -> BTreeSet<u64> {
    let relates = |e: &Instance| {
        let relationship = e.record("SHAPE_ASPECT_RELATIONSHIP");
        relationship.is_some_and(losses::affected_plane)
    };
    // Few files have one, and the relations below take a pass of their own.
    if !ex.instances().any(|(_, e)| relates(e)) {
        return BTreeSet::new();
    }
    let r = Reader::new(ex);
    let zones = r.zones.values().filter_map(|zones| zones.last().copied());
    let zones: BTreeSet<u64> = zones.collect();
    let mut units = held_zone::ContextUnits::new();
    let planes = zones.into_iter();
    let planes = planes.flat_map(|zone| r.affected_planes(zone, &mut units));
    let lines = planes.filter(|(_, plane)| matches!(plane, AffectedPlane::Line { .. }));
    let items = lines.filter_map(|(aspect, _)| r.usages.get(&aspect)?.first().copied());
    items.collect()
}

/// [`Limits`] with the class of a fit in the file's own text, which may be long and which many
/// dimensions may share.
enum FileLimits<'a> {
    /// Each deviation, and whether it is a plane angle.
    Deviations {
        upper: (f64, bool),
        lower: (f64, bool),
    },
    Fit {
        deviation: &'a str,
        grade: &'a str,
    },
}

impl From<FileLimits<'_>> for Limits {
    fn from(limits: FileLimits<'_>) -> Self {
        match limits {
            FileLimits::Deviations { upper, lower } => Self::Deviations {
                upper: upper.0,
                lower: lower.0,
            },
            FileLimits::Fit { deviation, grade } => Self::Fit {
                deviation: deviation.to_owned(),
                grade: grade.to_owned(),
            },
        }
    }
}

/// The application of the context a dimensioning standard is applied to (RP 4.1 §4, Figure 1).
pub(crate) const DIMENSIONING: &str = "geometrical dimensioning and tolerancing representation";

/// A dimensioning standard in the file's own words, which may be long and which many contexts and
/// parts may share.
#[derive(Clone, Copy)]
struct FileStandard<'a> {
    product: &'a str,
    edition: Option<&'a str>,
    /// Whether RP 4.1 §4 names it.
    named: bool,
}

impl<'a> FileStandard<'a> {
    /// The standard of a document; none for one without a product id, or of the two that Figure 2
    /// names for the presentation, whatever its context.
    fn of(product: &'a str, edition: Option<&'a str>) -> Option<Self> {
        // Not cut short: a document whose text is longer than is kept is named as not used.
        let kept = |text: &str| text.len() <= MAX_TEXT;
        if !kept(product) || !edition.is_none_or(kept) {
            return None;
        }
        let named = Standard::of(product, edition).is_some();
        let edition = edition.map(str::trim).filter(|e| !e.is_empty());
        let presentation = |s: &str| s.contains("Y14.41") || s.contains("ISO 16792");
        let other = !product.trim().is_empty()
            && !presentation(product)
            && !edition.is_some_and(presentation);
        (named || other).then_some(Self {
            product,
            edition,
            named,
        })
    }

    /// The record's standard: one RP 4.1 does not name by its own words.
    fn owned(self) -> Standard {
        Standard::of(self.product, self.edition).unwrap_or_else(|| Standard::Other {
            product: self.product.trim().to_owned(),
            edition: self.edition.map(str::to_owned),
        })
    }
}

/// The first of `found` that RP 4.1 names, else the first.
fn first_named<T>(found: impl Iterator<Item = T>, named: impl Fn(&T) -> bool) -> Option<T> {
    let mut first = None;
    for f in found {
        if named(&f) {
            return Some(f);
        }
        first.get_or_insert(f);
    }
    first
}

/// Gives `key` the standard `found`, with its document, unless it has one: one RP 4.1 names takes
/// the place of another.
fn keep_named<'a>(
    kept: &mut BTreeMap<u64, (u64, FileStandard<'a>)>,
    key: u64,
    found: (u64, FileStandard<'a>),
) {
    let slot = kept.entry(key).or_insert(found);
    if found.1.named && !slot.1.named {
        *slot = found;
    }
}

/// The file's relations the records need, gathered once.
pub(crate) struct Reader<'a> {
    ex: &'a Exchange,
    /// The most aspects and items looked at for one feature: more than the file has, each once.
    most_items: usize,
    /// The file's instances in one id space. An entity, a unit included, is looked up here: a file
    /// may have as many DATA sections as entities, and [`Exchange::get`] asks each in turn.
    all: InIdOrder<'a>,
    /// Each shape aspect's items, in file order.
    usages: BTreeMap<u64, Vec<u64>>,
    /// Each shape aspect's representations, those of its usages that say one, in file order.
    representations: BTreeMap<u64, Vec<u64>>,
    /// Shape aspect relationships, relating to related, in file order.
    related: BTreeMap<u64, Vec<u64>>,
    /// Derived shape aspect to the aspects it derives from.
    derived_from: BTreeMap<u64, Vec<u64>>,
    /// Dimension to its value's `SHAPE_DIMENSION_REPRESENTATION`.
    values: BTreeMap<u64, u64>,
    /// Dimension to its `PLUS_MINUS_TOLERANCE` ranges.
    ranges: BTreeMap<u64, Vec<u64>>,
    /// Each `LIMITS_AND_FITS`' deviation and grade: many dimensions may be of one with a long text.
    fits: BTreeMap<u64, (&'a str, &'a str)>,
    /// Measure to the qualifiers its `MEASURE_QUALIFICATION`s give it.
    qualifications: BTreeMap<u64, Vec<u64>>,
    /// Tolerance to its `TOLERANCE_ZONE`s, in file order.
    zones: BTreeMap<u64, Vec<u64>>,
    /// What a `GPS_FILTRATION_SPECIFICATION` is of, a tolerance say, to those, in file order.
    filters: BTreeMap<u64, Vec<u64>>,
    /// Tolerance zone to its definitions (`PROJECTED_ZONE_DEFINITION`), in file order.
    definitions: BTreeMap<u64, Vec<u64>>,
    /// Tolerance zone or toleranced feature to the shape aspects of its affected planes.
    planes: BTreeMap<u64, Vec<u64>>,
    /// Each zone form's and dimension value's name, without the blanks around it.
    names: BTreeMap<u64, &'a str>,
    /// Each `composite` `GEOMETRIC_TOLERANCE_RELATIONSHIP` (RP 4.1 §6.9.9): the relationship,
    /// then its relating (upper) and related (lower) frames; in id order of the relationships.
    composites: Vec<(u64, u64, u64)>,
    /// Upper frame to the relationships from it and the frames below it, in id order.
    below: BTreeMap<u64, Vec<(u64, u64)>>,
    /// The frames below another, by their entity ids.
    lowers: BTreeSet<u64>,
    /// The relationships that are not `composite`.
    other_relationships: Vec<u64>,
    /// Each property definition of a definition (a shape aspect), by the definition.
    properties: BTreeMap<u64, Vec<u64>>,
    /// Property definition to its `SHAPE_DEFINITION_REPRESENTATION`'s representation.
    shapes: BTreeMap<u64, u64>,
    /// Datum target to the feature aspect it lies on (`FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`).
    target_features: BTreeMap<u64, u64>,
    /// [`Reader::bindings`], found when they are first asked for.
    bindings: OnceCell<Bindings<'a>>,
    /// [`body_contexts`]' answers, found when one is first asked for.
    body_contexts: OnceCell<BTreeMap<u64, u64>>,
    /// What the representations are of, found when it is first asked for.
    shown: OnceCell<placements::Shown>,
}

type Why<T> = Result<T, Skip>;

/// What stands for a reference the file leaves out where one has to be: no instance has the id 0
/// (ISO 10303-21 §6.4.4), so looking it up is [`Skip::Broken`], as for an id the file does not
/// have.
const NOWHERE: u64 = 0;

/// The id `p` refers to, or [`NOWHERE`].
fn refers(p: &Param) -> u64 {
    p.as_ref_id().unwrap_or(NOWHERE)
}

/// The `DATUM`s each part has by their letters.
type Bindings<'a> = BTreeMap<u64, BTreeMap<&'a str, BTreeSet<u64>>>;

impl<'a> Reader<'a> {
    pub(crate) fn new(ex: &'a Exchange) -> Self {
        let mut r = Self {
            ex,
            most_items: ex.instances().count().saturating_add(losses::ROOM),
            all: InIdOrder::One(&[]),
            usages: BTreeMap::new(),
            representations: BTreeMap::new(),
            related: BTreeMap::new(),
            derived_from: BTreeMap::new(),
            values: BTreeMap::new(),
            ranges: BTreeMap::new(),
            fits: BTreeMap::new(),
            qualifications: BTreeMap::new(),
            zones: BTreeMap::new(),
            filters: BTreeMap::new(),
            definitions: BTreeMap::new(),
            planes: BTreeMap::new(),
            names: BTreeMap::new(),
            composites: Vec::new(),
            below: BTreeMap::new(),
            lowers: BTreeSet::new(),
            other_relationships: Vec::new(),
            properties: BTreeMap::new(),
            shapes: BTreeMap::new(),
            target_features: BTreeMap::new(),
            bindings: OnceCell::new(),
            body_contexts: OnceCell::new(),
            shown: OnceCell::new(),
        };
        let all = ex.in_id_order();
        let mut planes = Vec::new();
        let (mut related, mut directions) = (Vec::new(), BTreeSet::new());
        for (id, e) in all.iter() {
            // A kind of one of these has its attributes in that record where it is written as
            // a complex instance.
            let p = [
                "SHAPE_ASPECT_RELATIONSHIP",
                "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
                "PROPERTY_DEFINITION_REPRESENTATION",
            ]
            .iter()
            .find_map(|n| e.record(n))
            .unwrap_or_else(|| e.params());
            let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
            match e.name() {
                "PROPERTY_DEFINITION" => {
                    if let Some(definition) = at(2) {
                        r.properties.entry(definition).or_default().push(id);
                    }
                }
                _ if e.has("SHAPE_DEFINITION_REPRESENTATION") => {
                    if let (Some(property), Some(rep)) = (at(0), at(1)) {
                        r.shapes.insert(property, rep);
                    }
                }
                "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP" => {
                    if let (Some(feature), Some(target)) = (at(2), at(3)) {
                        r.target_features.entry(target).or_insert(feature);
                    }
                }
                "GEOMETRIC_TOLERANCE_RELATIONSHIP" => {
                    match (p.first().and_then(Param::as_str), at(2), at(3)) {
                        (Some("composite"), Some(upper), Some(lower)) => {
                            r.composites.push((id, upper, lower));
                            r.below.entry(upper).or_default().push((id, lower));
                            r.lowers.insert(lower);
                        }
                        _ => r.other_relationships.push(id),
                    }
                }
                "GEOMETRIC_ITEM_SPECIFIC_USAGE" | "ITEM_IDENTIFIED_REPRESENTATION_USAGE" => {
                    // A usage of one item written as a complex instance has its attributes in
                    // the record of the usage of a set.
                    let usage = e
                        .record("ITEM_IDENTIFIED_REPRESENTATION_USAGE")
                        .unwrap_or(p);
                    if let Some(aspect) = usage.get(2).and_then(Param::as_ref_id) {
                        if let Some(rep) = usage.get(3).and_then(Param::as_ref_id) {
                            r.representations.entry(aspect).or_default().push(rep);
                        }
                        let items = r.usages.entry(aspect).or_default();
                        // A set of items is a `SET_REPRESENTATION_ITEM` (a defined type in a
                        // select, so typed: ISO 10303-21 §12.1.8); a bare list is read too.
                        let item = match usage.get(4) {
                            Some(Param::Typed { name, value })
                                if name == "SET_REPRESENTATION_ITEM"
                                    || name == "LIST_REPRESENTATION_ITEM" =>
                            {
                                Some(&**value)
                            }
                            x => x,
                        };
                        match item {
                            Some(Param::List(l)) => {
                                items.extend(l.iter().map(refers));
                            }
                            Some(x) => items.push(refers(x)),
                            None => items.push(NOWHERE),
                        }
                    }
                }
                "SHAPE_ASPECT_RELATIONSHIP" => {
                    let plane = losses::affected_plane(p);
                    match (at(2), at(3)) {
                        (Some(a), Some(b)) if plane => planes.push((a, b)),
                        (Some(a), b) if !plane => {
                            related.push((id, a, b.unwrap_or(NOWHERE)));
                        }
                        _ => {}
                    }
                }
                "SHAPE_ASPECT_DERIVING_RELATIONSHIP" => {
                    // One it does not say is no other's: a centre of two faces is not that of one.
                    if let Some(a) = at(2) {
                        let from = at(3).unwrap_or(NOWHERE);
                        r.derived_from.entry(a).or_default().push(from);
                    }
                }
                "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION" => {
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        r.values.insert(a, b);
                    }
                }
                "MEASURE_QUALIFICATION" => {
                    if let Some(measure) = at(2) {
                        let given = losses::members(p.get(3)).iter();
                        let all = r.qualifications.entry(measure).or_default();
                        all.extend(given.filter_map(Param::as_ref_id));
                    }
                }
                "LIMITS_AND_FITS" => {
                    let word = |k: usize| p.get(k).and_then(Param::as_str).unwrap_or("");
                    let fit = || dimensions::fit(word(0), word(2));
                    r.fits.entry(id).or_insert_with(fit);
                }
                "PLUS_MINUS_TOLERANCE" => {
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        r.ranges.entry(b).or_default().push(a);
                    }
                }
                _ => {
                    directions.extend(direction_relationship(e));
                    if let Some(zone) = losses::zone_params(e) {
                        for t in losses::members(zone.first()) {
                            if let Some(t) = t.as_ref_id() {
                                r.zones.entry(t).or_default().push(id);
                            }
                        }
                    } else if let Some(zone) = losses::defined_zone(e) {
                        r.definitions.entry(zone).or_default().push(id);
                    } else if let Some(filtration) = e.record(losses::FILTRATION)
                        && let Some(of) = filtration.first().and_then(Param::as_ref_id)
                    {
                        r.filters.entry(of).or_default().push(id);
                    }
                }
            }
        }
        r.names = losses::names(&all, &r.values);
        r.all = all;
        for (id, a, b) in related {
            if !directions.contains(&id) {
                r.related.entry(a).or_default().push(b);
            }
        }
        for (a, b) in planes {
            // A zone is no plane: written the other way round, it is the second.
            let zone = |id| r.find(id).is_some_and(|e| losses::zone_params(e).is_some());
            let (of, plane) = if zone(b) && !zone(a) { (b, a) } else { (a, b) };
            r.planes.entry(of).or_default().push(plane);
        }
        r
    }

    /// The entity `id`.
    fn find(&self, id: u64) -> Option<&'a Instance> {
        self.all.get(id)
    }

    fn get(&self, id: u64) -> Why<&'a Instance> {
        self.find(id).ok_or(Skip::Broken)
    }

    /// The dimensioning standard of each product definition that has one (RP 4.1 §4), with its
    /// document: one applied to a context the product definition is associated with, equivalent
    /// to a standard's product (ISO) or edition (ASME). One RP 4.1 names comes before another, which
    /// counts only in a context of dimensioning; a standard of presentation (§4, Figure 2) is none. One pass over the file, and one
    /// over each kind of link found.
    fn standards<'f>(all: &InIdOrder<'f>) -> BTreeMap<u64, (u64, FileStandard<'f>)> {
        let refs = |p: Option<&Param>| -> Vec<u64> {
            let refs = losses::members(p).iter();
            refs.filter_map(Param::as_ref_id).collect()
        };
        let (mut contexts, mut applied, mut equivalent) = (Vec::new(), Vec::new(), Vec::new());
        for (_, e) in all.iter() {
            if e.has("PRODUCT_DEFINITION_CONTEXT_ASSOCIATION") {
                let p = e.params();
                contexts.push((refs(p.first()), refs(p.get(1))));
            } else if e.has("APPLIED_DOCUMENT_REFERENCE") {
                let document = losses::attributes(e, "DOCUMENT_REFERENCE", 0);
                let items = losses::attributes(e, "APPLIED_DOCUMENT_REFERENCE", 2);
                applied.push((refs(document.first()), refs(items.first())));
            } else if e.has("DOCUMENT_PRODUCT_EQUIVALENCE") {
                let p = losses::attributes(e, "DOCUMENT_PRODUCT_ASSOCIATION", 0);
                equivalent.push((refs(p.get(2)), refs(p.get(3))));
            }
        }
        let str_at = |id: u64, k: usize| {
            all.get(id)
                .and_then(|e| e.params().get(k))
                .and_then(Param::as_str)
        };
        let standard_of = |related: u64| {
            let e = all.get(related)?;
            let (product, edition) = match e.name() {
                "PRODUCT" => (str_at(related, 0)?, None),
                "PRODUCT_DEFINITION_FORMATION" => {
                    let product = e.params().get(2)?.as_ref_id()?;
                    (str_at(product, 0)?, Some(str_at(related, 0)?))
                }
                _ => return None,
            };
            FileStandard::of(product, edition)
        };
        let dimensions = |context: u64| {
            let application = all
                .get(context)
                .and_then(|e| e.params().get(1)?.as_ref_id())
                .and_then(|a| str_at(a, 0));
            application == Some(DIMENSIONING)
        };
        // Each document's standard, then each context's, then each product definition's: the
        // first in id order of several, one RP 4.1 names before another.
        let mut of_document = BTreeMap::new();
        for (documents, related) in &equivalent {
            let found = related.iter().filter_map(|&r| standard_of(r));
            if let Some(standard) = first_named(found, |s| s.named) {
                for &d in documents {
                    keep_named(&mut of_document, d, (d, standard));
                }
            }
        }
        let mut of_context = BTreeMap::new();
        for (documents, items) in &applied {
            let found = documents.iter().filter_map(|d| of_document.get(d));
            if let Some(&found) = first_named(found, |f| f.1.named) {
                for &i in items {
                    keep_named(&mut of_context, i, found);
                }
            }
        }
        let mut out = BTreeMap::new();
        for (pd, context) in &contexts {
            let Some(&pd) = pd.first() else {
                continue;
            };
            for &c in context {
                // Other documents hang on a part's other contexts: a material's, a drawing's.
                if let Some(&(document, standard)) = of_context.get(&c)
                    && (standard.named || dimensions(c))
                {
                    keep_named(&mut out, pd, (document, standard));
                }
            }
        }
        out
    }

    /// The letters and the entity of the datum a datum reference compartment or element `r` is
    /// on; none where it is on no `DATUM`, or on a common one.
    fn referred(&self, r: &Instance) -> Option<(&'a str, u64)> {
        let datum = losses::reference(r).first()?.as_ref_id()?;
        let e = self.find(datum)?;
        // A `COMMON_DATUM` is a datum of two others and none of its own letters.
        if e.has("COMMON_DATUM") {
            return None;
        }
        Some((losses::identification(e)?, datum))
    }

    /// The datum a datum reference compartment or element `r` names, with its
    /// modifiers; its `DATUM` goes into `ids`.
    fn datum_ref(
        &self,
        r: &Instance,
        ids: &mut FrameIds,
        room: &mut losses::Room,
    ) -> Why<DatumRef> {
        let (letters, datum) = self.referred(r).ok_or(Skip::DatumReference)?;
        room.take(Self::looked_at(r, letters))?;
        ids.datums.push(datum);
        Ok(DatumRef {
            letters: letters.to_owned(),
            modifiers: self.held_datum_modifiers(r),
        })
    }

    /// The shape aspect attributes of `id`: a simple instance's own, a complex one's
    /// `SHAPE_ASPECT` record.
    fn aspect(&self, id: u64) -> Option<&'a [Param]> {
        let e = self.find(id)?;
        if e.is_complex() {
            e.record("SHAPE_ASPECT")
        } else {
            Some(e.params())
        }
    }

    /// The `of_shape` of the shape aspect `id`.
    fn shape(&self, id: u64) -> Option<u64> {
        self.aspect(id)?.get(2)?.as_ref_id()
    }

    /// The letters of the datum the datum feature `feature` establishes, and its `DATUM`.
    fn letters(&self, feature: u64) -> Option<(String, u64)> {
        let (letters, datum) = self.established(feature)?;
        Some((letters.to_owned(), datum))
    }

    /// [`Reader::letters`], the file's own.
    fn established(&self, feature: u64) -> Option<(&'a str, u64)> {
        self.related
            .get(&feature)?
            .iter()
            .find_map(|&d| Some((self.datum_letters(d)?, d)))
    }

    /// The `DATUM`s of each part's shape by their letters: those that are of it, and those a
    /// datum feature, a size or a datum target of it establishes, whichever part they say they are
    /// of, as the record is of the part of that feature.
    fn bindings(&self) -> &Bindings<'a> {
        self.bindings.get_or_init(|| {
            let mut all = Bindings::new();
            let mut bind = |aspect: u64, datum: u64| {
                if let (Some(shape), Some(letters)) =
                    (self.shape(aspect), self.datum_letters(datum))
                {
                    let of_part = all.entry(shape).or_default();
                    of_part.entry(letters).or_default().insert(datum);
                }
            };
            for (id, e) in self.all.iter() {
                if e.has("DATUM") {
                    bind(id, id);
                }
                let establishes = [
                    "DATUM_FEATURE",
                    "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
                    "DATUM_TARGET",
                    "PLACED_DATUM_TARGET_FEATURE",
                ];
                if establishes.iter().any(|n| e.has(n))
                    && let Some((_, datum)) = self.established(id)
                {
                    bind(id, datum);
                }
            }
            all
        })
    }

    /// Whether the letters of the `DATUM` `datum` name another one in the part `shape`, and it is
    /// none of the part's own. A part may have two of the same letters, each a
    /// [`Loss::DuplicateDatumLetters`].
    fn names_another(&self, datum: u64, shape: u64) -> bool {
        let letters = self.datum_letters(datum).unwrap_or("");
        self.bindings()
            .get(&shape)
            .and_then(|all| all.get(letters))
            .is_some_and(|ids| !ids.contains(&datum))
    }

    /// The letters of the `DATUM` `datum`, where it has some.
    fn datum_letters(&self, datum: u64) -> Option<&'a str> {
        self.identification(datum).filter(|s| !s.is_empty())
    }

    /// The identification of the `DATUM` `datum`: its letters, or an empty text.
    fn identification(&self, datum: u64) -> Option<&'a str> {
        losses::identification(self.find(datum)?)
    }

    /// The datum target `id` (a `PLACED_DATUM_TARGET_FEATURE` or a `DATUM_TARGET`) and its
    /// part's shape: its datum's letters, its number, and a placed shape's placement and sizes
    /// (the `SHAPE_REPRESENTATION_WITH_PARAMETERS` of its property definition) or an explicit
    /// target's geometry (its usages).
    fn target(
        &self,
        id: u64,
        e: &Instance,
        room: &mut losses::Room,
    ) -> Why<(u64, Target<FileItem>, u64)> {
        let shape = self.shape(id).ok_or(Skip::Broken)?;
        let word = self.aspect(id).and_then(|p| p.get(1)?.as_str());
        let word = word.unwrap_or("");
        let number = losses::attributes(e, "DATUM_TARGET", 4).first();
        let number = number.and_then(Param::as_str).unwrap_or("").to_owned();
        let (datum, of) = self.letters(id).ok_or(Skip::NoLetters)?;
        let kind = match (!e.has("PLACED_DATUM_TARGET_FEATURE"), word) {
            (true, "area") => TargetKind::Area(self.items(id, room)?),
            (true, "curve") => TargetKind::Curve(self.items(id, room)?),
            (true, _) => return Err(Skip::TargetKind(word.to_owned())),
            (false, _) => self.placed(id, shape, word, room)?,
        };
        Ok((
            shape,
            Target {
                datum,
                id: number,
                kind,
            },
            of,
        ))
    }

    /// A placed datum target of description `word`: where it is and how big, from the
    /// representation of its property definition (RP 4.1 §6.6.1, Table 10), and the feature it
    /// lies on. `part` is the shape of the part it is of.
    fn placed(
        &self,
        id: u64,
        part: u64,
        word: &str,
        room: &mut losses::Room,
    ) -> Why<TargetKind<FileItem>> {
        let rep = self
            .properties
            .get(&id)
            .into_iter()
            .flatten()
            .find_map(|property| self.shapes.get(property))
            .ok_or(Skip::Broken)?;
        let rep = self.get(*rep)?;
        let context = rep.params().get(2).and_then(Param::as_ref_id);
        let resolved =
            crate::units::resolve(&self.all, context, None).map_err(|_| Skip::NoValue)?;
        if resolved.guessed.length
            && let Some(own) = context
            && (self.body_contexts.get_or_init(|| body_contexts(self))).get(&part) != Some(&own)
        {
            let read = scx_p21::units::context(&self.all, own).undefined_prefixes;
            let length = read.iter().find(|u| u.kind == UnitKind::Length);
            return Err(length.map_or(Skip::NoValue, |u| Skip::TargetUnit { unit: u.unit }));
        }
        let units = resolved.units;
        let (mut at, mut movable) = (None, None);
        let (mut length, mut width, mut diameter) = (None, None, None);
        for item in rep
            .params()
            .get(1)
            .and_then(Param::as_list)
            .unwrap_or(&[])
            .iter()
            .filter_map(Param::as_ref_id)
        {
            let x = self.get(item)?;
            if x.name() == "AXIS2_PLACEMENT_3D" {
                if at.is_none() && x.params().first().and_then(Param::as_str) == Some("orientation")
                {
                    let placement = scx_p21::part42::read::Reader::new(self.ex, units)
                        .placement(item)
                        .map_err(|_| Skip::Broken)?;
                    at = Some(crate::geom::frame(&placement).ok_or(Skip::Broken)?);
                }
            } else if x.has("DIRECTION") {
                let label = losses::attributes(x, "REPRESENTATION_ITEM", 0).first();
                if label.and_then(Param::as_str) != Some("movable direction") {
                    continue;
                }
                let ratios = losses::attributes(x, "DIRECTION", 1).first();
                let Some([a, b, c]) = ratios.and_then(Param::as_list) else {
                    return Err(Skip::Broken);
                };
                movable = Some([
                    a.as_f64().ok_or(Skip::Broken)?,
                    b.as_f64().ok_or(Skip::Broken)?,
                    c.as_f64().ok_or(Skip::Broken)?,
                ]);
            } else if let Ok((v, label, false)) = self.measure(item) {
                match label {
                    "target length" => length = Some(v),
                    "target width" => width = Some(v),
                    "target diameter" => diameter = Some(v),
                    _ => {}
                }
            }
        }
        let size = |v: Option<f64>| v.ok_or(Skip::NoValue);
        let shape = match word {
            "point" => TargetShape::Point,
            "line" => TargetShape::Line {
                length: size(length)?,
            },
            "circle" => TargetShape::Circle {
                diameter: size(diameter)?,
            },
            "circular curve" => TargetShape::CircularCurve {
                diameter: size(diameter)?,
            },
            "rectangle" => TargetShape::Rectangle {
                length: size(length)?,
                width: size(width)?,
            },
            other => return Err(Skip::TargetKind(other.to_owned())),
        };
        let on = match self.target_features.get(&id) {
            Some(feature) => self.items(*feature, room)?,
            None => Vec::new(),
        };
        Ok(TargetKind::Placed {
            shape,
            at: at.ok_or(Skip::Broken)?,
            on,
            movable,
        })
    }

    fn datum(&self, id: u64, room: &mut losses::Room) -> Why<(Datum<FileItem>, u64)> {
        let (letters, of) = self.letters(id).ok_or(Skip::NoLetters)?;
        let items = self.items(id, room)?;
        Ok((Datum { letters, items }, of))
    }

    /// A measure's value as the file has it, typed, and its unit. A `MEASURE_REPRESENTATION_ITEM`
    /// of its own has both after its name.
    fn measured(&self, id: u64) -> Option<(&'a Param, u64)> {
        let e = self.find(id)?;
        let params = e
            .record("MEASURE_WITH_UNIT")
            .or_else(|| {
                e.records()
                    .iter()
                    .find(|r| r.name.ends_with("_MEASURE_WITH_UNIT") && !r.params.is_empty())
                    .map(|r| r.params.as_slice())
            })
            .or_else(|| e.record("MEASURE_REPRESENTATION_ITEM")?.get(1..))?;
        Some((params.first()?, params.get(1)?.as_ref_id()?))
    }

    /// A measure's value in mm or radians, its representation item's name and whether it is a
    /// plane angle.
    fn measure(&self, id: u64) -> Why<(f64, &'a str, bool)> {
        let (Param::Typed { name, value }, unit) = self.measured(id).ok_or(Skip::Broken)? else {
            return Err(Skip::Broken);
        };
        let v = value.as_f64().ok_or(Skip::Broken)?;
        // A length is not so many radians or kilograms, nor an angle so many millimetres.
        let of = match name.as_str() {
            "LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE" => {
                UnitKind::Length
            }
            "PLANE_ANGLE_MEASURE" | "POSITIVE_PLANE_ANGLE_MEASURE" => UnitKind::Angle,
            _ => return Err(Skip::NoValue),
        };
        let v = unit_factor(&self.all, unit)
            .filter(|(kind, _)| *kind == of)
            .and_then(|(_, size)| scaled(v, size))
            .ok_or(Skip::NoValue)?;
        let label = dimensions::label(self.get(id)?);
        Ok((v, label, of == UnitKind::Angle))
    }

    fn tolerance(
        &self,
        id: u64,
        e: &Instance,
        kind: ToleranceKind,
        room: &mut losses::Room,
    ) -> Why<(u64, FrameRead)> {
        let gt = e
            .record("GEOMETRIC_TOLERANCE")
            .unwrap_or_else(|| e.params());
        let name = gt.first().and_then(Param::as_str).unwrap_or("").to_owned();
        let magnitude = gt
            .get(2)
            .and_then(Param::as_ref_id)
            .ok_or(Skip::NoMagnitude)?;
        let (value_mm, _, is_angle) = self.measure(magnitude)?;
        if is_angle {
            return Err(Skip::NoMagnitude);
        }
        let aspect = gt.get(3).and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
        // On the part's shape itself: a tolerance of the whole part (all over, RP 4.1 §6.3),
        // without items.
        let (shape, (items, element_sizes)) = if self.is_part_shape(aspect) {
            (aspect, Default::default())
        } else {
            let shape = self.shape(aspect).ok_or(Skip::Broken)?;
            (shape, self.by_element(e, aspect, room)?)
        };
        let systems = losses::members(Self::systems(e));
        let (datums, mut ids) = self.read_systems(systems, shape, room)?;
        ids.entity = id;
        let zone = self.held_zone(id);
        let zone_with_datum = zone.and_then(|z| self.zone_with_datum(z, shape, room, &mut ids));
        let mut tolerance = Tolerance {
            kind,
            name,
            value_mm,
            zone: self.zone(id),
            zone_with_datum,
            non_uniform: zone.is_some_and(|z| self.non_uniform(z)),
            projected: Vec::new(),
            runout: Vec::new(),
            affected_planes: Vec::new(),
            modifiers: held::held_modifiers(e),
            per_unit: self.per_unit(e),
            unequal_mm: self.unequal(e),
            upper_limit_mm: self.upper_limit(e),
            datums,
            items,
            element_sizes,
            lower: Vec::new(),
        };
        if let Some(z) = zone {
            self.fill_zone(id, z, shape, room, &mut tolerance);
        }
        debug_assert_eq!(tolerance.contradiction(), None);
        Ok((shape, (tolerance, ids)))
    }

    /// The datum systems of a frame or of its zone, keeping the referenced entities in order.
    fn read_systems(
        &self,
        systems: &[Param],
        shape: u64,
        room: &mut losses::Room,
    ) -> Why<(Vec<Compartment>, FrameIds)> {
        let (mut datums, mut ids) = (Vec::new(), FrameIds::default());
        // Any number of tolerances may name one system, and a list one reference many times:
        // each list is counted before it is gone through.
        room.take(systems.len())?;
        for system in systems.iter().filter_map(Param::as_ref_id) {
            let s = self.get(system)?;
            let compartments = losses::compartments(s).ok_or(Skip::DatumReference)?;
            room.take(compartments.len())?;
            for c in compartments.iter().filter_map(Param::as_ref_id) {
                let c = self.get(c)?;
                let reference = losses::reference(c);
                // One datum, or a common datum: a `COMMON_DATUM_LIST` of datum reference
                // elements. The compartment's modifiers apply to the whole list.
                let compartment = match reference.first() {
                    Some(Param::Typed { name, value }) if name == "COMMON_DATUM_LIST" => {
                        let elements = value.as_list().ok_or(Skip::DatumReference)?;
                        // The schema asks for two elements or more. A list of one is its
                        // datum, unless the list says something of its own.
                        let own = !losses::members(reference.get(1)).is_empty();
                        if elements.is_empty() || (elements.len() == 1 && own) {
                            return Err(Skip::DatumReference);
                        }
                        room.take(Self::looked_at(c, ""))?;
                        room.take(elements.len())?;
                        let datums = elements
                            .iter()
                            .map(|e| {
                                let e = e.as_ref_id().ok_or(Skip::DatumReference)?;
                                self.datum_ref(self.get(e)?, &mut ids, room)
                            })
                            .collect::<Why<Vec<_>>>()?;
                        Compartment {
                            references: datums,
                            modifiers: self.held_datum_modifiers(c),
                        }
                    }
                    _ => self.datum_ref(c, &mut ids, room)?.into(),
                };
                datums.push(compartment);
            }
        }
        // The record names a datum by its letters. A datum of another part may be meant (NIST
        // ftc_09 #11143), but not where this part has one of those letters.
        if ids.datums.iter().any(|&d| self.names_another(d, shape)) {
            return Err(Skip::DatumReference);
        }
        Ok((datums, ids))
    }

    /// The datum systems of the tolerance `e`: a simple instance of a kind with datums, or of
    /// the datum reference entity itself, carries them after the inherited four, a complex one
    /// in its datum reference record.
    fn systems(e: &Instance) -> Option<&Param> {
        match e.record("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE") {
            Some(p) => p.get(if e.is_complex() { 0 } else { 4 }),
            None if ToleranceKind::of(e.name()).is_some() && !e.is_complex() => e.params().get(4),
            None => None,
        }
    }

    /// Lists what the record read of `id` does not hold.
    fn keep(&self, id: u64, done: &mut Done) {
        let lost = self.losses_within(id, true, &mut done.room);
        let partial = lost.into_iter().map(|lost| Partial { entity: id, lost });
        done.partial.extend(partial);
    }

    /// Lists the entity `id` as skipped for `why`, with what else hung on it.
    fn skip(&self, id: u64, why: Skip, done: &mut Done, skipped: &mut Vec<Skipped>) {
        skipped.push(Skipped {
            entity: id,
            why,
            lost: self.losses_within(id, false, &mut done.room),
        });
    }

    /// The composite relationships from the frame `id`, each with the frame below it.
    fn below(&self, id: u64) -> &[(u64, u64)] {
        self.below.get(&id).map_or(&[], Vec::as_slice)
    }

    /// The frames below the frame `id` (RP 4.1 §6.9.9) read onto `t`, each with the frames
    /// below it. A frame that cannot be read, is not of the part `shape` as the first is, or that is already below another, is listed in
    /// `skipped` with its relationship, and the frames below it with it.
    fn lower_frames(
        &self,
        id: u64,
        shape: u64,
        t: &mut FrameRead,
        depth: usize,
        done: &mut Done,
        skipped: &mut Vec<Skipped>,
    ) {
        for &(rel, lower) in self.below(id) {
            done.relationships.insert(rel);
            // Below a tolerance of a feature, one of the whole part is no refinement of it.
            let wider = !t.0.items.is_empty()
                && self
                    .toleranced(lower)
                    .is_some_and(|on| self.is_part_shape(on));
            let read = if depth >= MAX_COMPOSITE_DEPTH || done.frames.contains(&lower) || wider {
                Err(Skip::ToleranceRelationship)
            } else {
                self.frame(lower, shape, depth + 1, done, skipped)
            };
            match read {
                Ok((frame, ids)) => {
                    t.0.lower.push(frame);
                    t.1.lower.push(ids);
                }
                Err(why) => {
                    skipped.push(Skipped {
                        entity: rel,
                        why: why.clone(),
                        lost: Vec::new(),
                    });
                    self.skip_frames(lower, &why, done, skipped);
                }
            }
        }
    }

    /// Whether the tolerance `id` is on the group of faces without one of their own, as the
    /// writer names it. The practice gives the group no mark (RP 4.1 §6.3), so another
    /// system's reads as a tolerance of its faces.
    fn is_unspecified(&self, id: u64) -> bool {
        self.toleranced(id).is_some_and(|on| {
            let name = self.aspect(on).and_then(|p| p.first()?.as_str());
            name == Some(UNSPECIFIED)
                && self
                    .find(on)
                    .is_some_and(|e| e.has("COMPOSITE_GROUP_SHAPE_ASPECT"))
        })
    }

    /// What the tolerance `id` is on.
    fn toleranced(&self, id: u64) -> Option<u64> {
        let e = self.find(id)?;
        let p = e
            .record("GEOMETRIC_TOLERANCE")
            .unwrap_or_else(|| e.params());
        p.get(3)?.as_ref_id()
    }

    /// The frame `id` with the frames below it; `Err` with its own cause where it is not read.
    fn frame(
        &self,
        id: u64,
        shape: u64,
        depth: usize,
        done: &mut Done,
        skipped: &mut Vec<Skipped>,
    ) -> Why<FrameRead> {
        let e = self.get(id)?;
        let kind = e
            .records()
            .iter()
            .find_map(|x| ToleranceKind::of(&x.name))
            .ok_or_else(|| losses::unread(e).map_or(Skip::Broken, |k| Skip::Kind(k.to_owned())))?;
        let (own, mut t) = self.tolerance(id, e, kind, &mut done.room)?;
        if own != shape {
            return Err(Skip::ToleranceRelationship);
        }
        done.frames.insert(id);
        self.keep(id, done);
        self.lower_frames(id, shape, &mut t, depth, done, skipped);
        Ok(t)
    }

    /// Lists the frame `id` as skipped for `why`, and the frames below it, each once with its
    /// relationship. The frame `id` itself is listed unless it is already done.
    fn skip_frames(&self, id: u64, why: &Skip, done: &mut Done, skipped: &mut Vec<Skipped>) {
        let mut stack = vec![id];
        while let Some(f) = stack.pop() {
            if done.frames.insert(f) {
                self.skip(f, why.clone(), done, skipped);
            }
            for &(rel, lower) in self.below(f) {
                if done.relationships.insert(rel) {
                    skipped.push(Skipped {
                        entity: rel,
                        why: why.clone(),
                        lost: Vec::new(),
                    });
                    stack.push(lower);
                }
            }
        }
    }
}

/// A frame as it is read: the tolerance and the `DATUM`s it names.
type FrameRead = (Tolerance<FileItem>, FrameIds);

/// What a read has taken so far, and what its records do not hold.
#[derive(Default)]
struct Done {
    /// The losses of the records read.
    partial: Vec<Partial>,
    /// How many losses more are listed, and looked for.
    room: losses::Room,
    /// The frames read or skipped.
    frames: BTreeSet<u64>,
    /// The relationships read or skipped.
    relationships: BTreeSet<u64>,
}

/// The most frames below one another that are read: a chain longer than any drawing's.
const MAX_COMPOSITE_DEPTH: usize = 16;

impl scx_brep::Located for Item {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Face(c0) | Self::Centre(c0) => c0.loci(),
            Self::Edge(c0) => c0.loci(),
            Self::Vertex(c0) => c0.loci(),
            Self::CentreOf(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for On {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.item.loci()
    }
}
