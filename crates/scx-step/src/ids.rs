// Written for solidcorex. Apache-2.0.
//! The persistent identifiers of AP242 edition 4 (ISO 10303-41, `uuid_attribute`), read as the
//! CAx-IF recommended practice *Persistent IDs for Design Iteration and Downstream Exchange* 1.8
//! gives them: which UUID stands on which product, version, face, edge, supplemental geometry,
//! PMI record or attribute, and the relationships a file states between UUIDs.
//!
//! The kernel carries identifiers and makes none. [`read`] says what the file says: an identifier
//! is kept letter for letter, and its [`Version`] is the entity's, not the digit in the text,
//! because the practice's own examples (§4.3.5.1, from shipping systems) disagree in that digit.
//!
//! - A `V5_UUID_ATTRIBUTE` or `V4_UUID_ATTRIBUTE` holds the UUID and a `UUID_SET_ITEM` (no order)
//!   or a `UUID_LIST_ITEM` (steps in order, each with items). One UUID may stand on several items:
//!   the two halves of a hole's cylinder.
//! - A `UUID_RELATIONSHIP` relates two UUIDs in one [`Role`]. Neither has to stand on anything in
//!   the same file: the older one of a split usually does not.
//!
//! Not read, because the practice tells readers not to: identifiers in the ANCHOR section
//! (§4.3.3, [`Note::AnchorSection`]), `ID_ATTRIBUTE`, and `HASH_BASED_V5_UUID_ATTRIBUTE`
//! (§4.3.2.3, [`Note::HashBased`]). A file of an earlier edition that holds these entities all the
//! same is read too: the entity says what it is.
//!
//! Every item is a file entity id, so it joins with what the other readers give: a part's
//! [`definition`](crate::Part::definition), a PMI record's own
//! ([`RecordIds::records`](crate::pmi::RecordIds::records)).
//! [`on_bodies`] carries faces and edges onto the imported bodies.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Exchange, InIdOrder, Instance, Param};
use scx_p21::product;

use crate::import::Built;
use crate::pmi::{Item, On, SUPPLEMENTAL, is_note, is_record};
use crate::skeleton;

/// The characters of a UUID's text (`uuid`, `STRING(36) FIXED`).
pub const UUID_LENGTH: usize = 36;

/// Whether `text` is a UUID as a file writes it: 32 hexadecimal digits of either case, in groups
/// of 8, 4, 4, 4 and 12 with a hyphen between two groups.
#[must_use]
pub fn is_uuid(text: &str) -> bool {
    text.len() == UUID_LENGTH
        && text.bytes().enumerate().all(|(k, c)| match k {
            8 | 13 | 18 | 23 => c == b'-',
            _ => c.is_ascii_hexdigit(),
        })
}

/// The UUID `text` stands for, as a key: the case of its digits says nothing (RFC 9562 §4).
pub(crate) fn key(text: &str) -> String {
    text.to_ascii_lowercase()
}

/// How a UUID was made, by the entity that holds it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Version {
    /// `V4_UUID_ATTRIBUTE`: from random numbers.
    V4,
    /// `V5_UUID_ATTRIBUTE`: from a namespace and a name, so it can be made again.
    V5,
}

impl Version {
    /// Its entity.
    #[must_use]
    pub const fn entity(self) -> &'static str {
        match self {
            Self::V4 => "V4_UUID_ATTRIBUTE",
            Self::V5 => "V5_UUID_ATTRIBUTE",
        }
    }
}

/// What a relationship says of its two UUIDs (`uuid_relationship_role`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[allow(missing_docs)]
pub enum Role {
    Supersedes,
    Merge,
    Split,
    DeriveFrom,
    SameAs,
    SimilarTo,
}

impl Role {
    /// Every role.
    pub const ALL: [Self; 6] = [
        Self::Supersedes,
        Self::Merge,
        Self::Split,
        Self::DeriveFrom,
        Self::SameAs,
        Self::SimilarTo,
    ];

    /// Its enumeration value.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Supersedes => "SUPERSEDES",
            Self::Merge => "MERGE",
            Self::Split => "SPLIT",
            Self::DeriveFrom => "DERIVE_FROM",
            Self::SameAs => "SAME_AS",
            Self::SimilarTo => "SIMILAR_TO",
        }
    }

    fn of(word: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|r| r.word() == word)
    }
}

/// A `UUID_RELATIONSHIP`: how one UUID came from, or stands to, another.
///
/// The direction is the file's. For a split the practice (§4.3.2.6.2) has the original first and
/// what it became second, and for a merge likewise; one split in two is two relationships with
/// the same first UUID.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relationship {
    /// The relationship's own UUID.
    pub uuid: String,
    /// The first UUID (`uuid_1`).
    pub uuid_1: String,
    /// The second UUID (`uuid_2`).
    pub uuid_2: String,
    /// What the relationship says of them.
    pub role: Role,
}

/// What an identifier stands on, by its entity id.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum FileTarget {
    /// A product: the `PRODUCT_DEFINITION_SHAPE` of its definition, where the practice puts it
    /// (§4.3.1, Example 1), or a `PRODUCT`.
    Product(u64),
    /// A version of a product: its `PRODUCT_DEFINITION`, where the practice puts it (§4.3.1,
    /// Example 2), or a `PRODUCT_DEFINITION_FORMATION`.
    Version(u64),
    /// A use of a part in an assembly: an occurrence of any [`OccurrenceKind`], or the
    /// `PRODUCT_DEFINITION_SHAPE` of one.
    ///
    /// [`OccurrenceKind`]: scx_p21::product::OccurrenceKind
    Occurrence(u64),
    /// A face the import builds, by the id [`Built::faces`] lists it under: an `ADVANCED_FACE` or
    /// `FACE_SURFACE`, or the one an `ORIENTED_FACE` wraps.
    Face(u64),
    /// An edge the import builds, by the id [`Built::edges`] lists it under: an `EDGE_CURVE`, or
    /// the one an `ORIENTED_EDGE` or `SEAM_EDGE` wraps.
    Edge(u64),
    /// Supplemental geometry (Figure 10).
    Geometry {
        /// The point, curve, surface, axis or whole body.
        item: u64,
        /// The `SHAPE_ASPECT` that carries the identifier and names the geometry; `None` where
        /// the identifier is on the geometry itself.
        aspect: Option<u64>,
    },
    /// A PMI record: a `DATUM_FEATURE`, a dimension, a geometric tolerance, a datum target, a
    /// text note or a surface texture. The PMI reader gives the record ([`RecordIds::records`]) or says why it
    /// has none ([`Read::skipped`]), but for a surface texture, which it does not read, and a
    /// `DATUM` that no datum feature establishes.
    ///
    /// [`RecordIds::records`]: crate::pmi::RecordIds::records
    /// [`Read::skipped`]: crate::pmi::Read::skipped
    Pmi(u64),
    /// A user-defined attribute: a `PROPERTY_DEFINITION` (Figure 11) or `GENERAL_PROPERTY`. A
    /// general tolerance's property has no name that tells it from one:
    /// [`RecordIds::records`](crate::pmi::RecordIds::records) has it.
    Attribute(u64),
    /// Any other `SHAPE_ASPECT`: a feature of the part.
    Aspect(u64),
    /// Any other entity.
    Other(u64),
}

/// One identifier of a file.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Identifier {
    /// The UUID, letter for letter.
    pub uuid: String,
    /// Which of the two kinds the file says it is.
    pub version: Version,
    /// What it stands on, in the file's order, at least one.
    pub on: Vec<FileTarget>,
    /// Of a `UUID_LIST_ITEM`, how many of `on` each of its steps holds, in order; empty for a
    /// `UUID_SET_ITEM`, whose items have no order.
    pub steps: Vec<usize>,
    /// The `V4_UUID_ATTRIBUTE` or `V5_UUID_ATTRIBUTE`.
    pub entity: u64,
}

/// What [`read`] did not take, or took with a doubt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Note {
    /// The ANCHOR section names UUIDs, which are not to be used (§4.3.3).
    AnchorSection {
        /// How many.
        uuids: usize,
    },
    /// An attribute or a relationship with text that is no UUID where one belongs; left out.
    NotAUuid {
        /// The attribute or relationship.
        entity: u64,
    },
    /// An attribute that names no entity of the file; left out.
    NoItems {
        /// The attribute.
        entity: u64,
    },
    /// An attribute names an entity the file does not have; its other items are read.
    MissingItem {
        /// The attribute.
        entity: u64,
        /// The entity named.
        item: u64,
    },
    /// A UUID an earlier attribute holds already (against `uuid_attribute` UR1); both are given.
    Repeated {
        /// The later attribute.
        entity: u64,
        /// The first one.
        first: u64,
    },
    /// An attribute names something that is no reference to an entity; what else it names is read.
    NotAnEntity {
        /// The attribute.
        entity: u64,
    },
    /// An attribute names an entity of a kind with no [`FileTarget`] of its own; it is there as
    /// [`FileTarget::Other`].
    OtherItem {
        /// The attribute.
        entity: u64,
        /// The entity named.
        item: u64,
    },
    /// An entity of UUIDs without a reading here (an attribute that is neither version 4 nor 5,
    /// say); left out.
    NoReading {
        /// The entity.
        entity: u64,
    },
    /// An attribute that holds more than its UUID and items, such as an approximate location,
    /// which is not read.
    MoreThanRead {
        /// The attribute.
        entity: u64,
    },
    /// A `HASH_BASED_V5_UUID_ATTRIBUTE`, deprecated (§4.3.2.3); left out.
    HashBased {
        /// The attribute.
        entity: u64,
    },
    /// A relationship whose role is none of [`Role`]; left out.
    UnknownRole {
        /// The relationship.
        entity: u64,
    },
}

/// The identifiers of a file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Read {
    /// The identifiers, by entity id.
    pub identifiers: Vec<Identifier>,
    /// Each `UUID_RELATIONSHIP` with its entity id, in the order of those.
    pub relationships: Vec<(u64, Relationship)>,
    /// What was left out or is in doubt.
    pub notes: Vec<Note>,
}

/// The persistent identifiers of `ex` and the relationships between them. A file with none reads
/// as none.
#[must_use]
pub fn read(ex: &Exchange) -> Read {
    let mut out = Read::default();
    if let Some(uuids) = ex.anchor.as_deref().map(anchored).filter(|n| *n > 0) {
        out.notes.push(Note::AnchorSection { uuids });
    }
    on_entities(&ex.in_id_order(), &mut out);
    out
}

/// What the entities `all` say, into `out`. Every entity named is looked up in this one list: a
/// file may have as many DATA sections as entities, and [`Exchange::get`] asks each in turn.
fn on_entities(all: &InIdOrder<'_>, out: &mut Read) {
    let mut held = Vec::new();
    for (id, e) in all.iter() {
        if e.has("HASH_BASED_V5_UUID_ATTRIBUTE") {
            out.notes.push(Note::HashBased { entity: id });
        } else if e.has(Version::V5.entity()) {
            held.push((id, e, Version::V5));
        } else if e.has(Version::V4.entity()) {
            held.push((id, e, Version::V4));
        } else if let Some(p) = e.record("UUID_RELATIONSHIP") {
            match relationship(id, p) {
                Ok(r) => out.relationships.push((id, r)),
                Err(note) => out.notes.push(note),
            }
        } else if e.records().iter().any(|r| is_of_uuids(&r.name)) {
            out.notes.push(Note::NoReading { entity: id });
        }
    }
    if held.is_empty() {
        return;
    }
    let supplemental = supplemental(all);
    let mut first: BTreeMap<String, u64> = BTreeMap::new();
    for (entity, e, version) in held {
        // A complex instance (one with an approximate location) has the two attributes in the
        // supertype's record.
        let p = e.record("UUID_ATTRIBUTE").unwrap_or_else(|| e.params());
        let Some(uuid) = p.first().and_then(Param::as_str).filter(|t| is_uuid(t)) else {
            out.notes.push(Note::NotAUuid { entity });
            continue;
        };
        if e.records().iter().any(|r| !READ.contains(&r.name.as_str())) {
            out.notes.push(Note::MoreThanRead { entity });
        }
        let Items {
            named,
            mut steps,
            strange,
        } = p.get(1).map_or_default(items);
        if strange {
            out.notes.push(Note::NotAnEntity { entity });
        }
        let mut on = Vec::with_capacity(named.len());
        let mut seen = BTreeSet::new();
        for (step, item) in named {
            let Some(x) = all.get(item) else {
                out.notes.push(Note::MissingItem { entity, item });
                if let Some(n) = steps.get_mut(step) {
                    *n = n.saturating_sub(1);
                }
                continue;
            };
            let target = match supplemental.get(&item) {
                Some(&Some(geometry)) => FileTarget::Geometry {
                    item: geometry,
                    aspect: Some(item),
                },
                _ => target(all, item, x),
            };
            // A face and an oriented face of it are one item of a set, or of one step of a list.
            if seen.insert((step, target)) {
                on.push(target);
                if matches!(target, FileTarget::Other(_)) {
                    out.notes.push(Note::OtherItem { entity, item });
                }
            } else if let Some(n) = steps.get_mut(step) {
                *n = n.saturating_sub(1);
            }
        }
        if on.is_empty() {
            out.notes.push(Note::NoItems { entity });
            continue;
        }
        match first.get(&key(uuid)) {
            Some(&first) => out.notes.push(Note::Repeated { entity, first }),
            None => {
                first.insert(key(uuid), entity);
            }
        }
        out.identifiers.push(Identifier {
            uuid: uuid.to_owned(),
            version,
            on,
            steps,
            entity,
        });
    }
}

/// The records of an attribute that is read whole.
const READ: [&str; 3] = ["UUID_ATTRIBUTE", Version::V4.entity(), Version::V5.entity()];

/// Whether an entity type is one of identifiers, by its name.
fn is_of_uuids(name: &str) -> bool {
    name.split('_').any(|word| word == "UUID")
}

/// Where the faces and edges that identifiers stand on are in the imported bodies
/// ([`on_bodies`]). Each is held once, however many identifiers stand on it: a file may put many
/// on a face that many bodies share.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OnBodies {
    found: BTreeMap<FileTarget, Vec<On>>,
}

impl OnBodies {
    /// Every face or edge of a body that stands for `target`, each once; none for what is no face
    /// or edge, or came in as nothing.
    #[must_use]
    pub fn target(&self, target: &FileTarget) -> &[On] {
        self.found.get(target).map_or(&[], Vec::as_slice)
    }

    /// Every face and edge `identifier` stands on, each once, in its order.
    #[must_use]
    pub fn of(&self, identifier: &Identifier) -> Vec<On> {
        let mut seen = BTreeSet::new();
        let all = identifier.on.iter().flat_map(|t| self.target(t));
        all.filter(|on| seen.insert(*on)).cloned().collect()
    }
}

/// The faces and edges `identifiers` stand on in the imported bodies `built` (an
/// [`Import`](crate::Import)'s `built`): a file entity becomes every face or edge that stands for
/// it.
#[must_use]
pub fn on_bodies(identifiers: &[Identifier], built: &[Built]) -> OnBodies {
    let mut found: BTreeMap<FileTarget, Vec<On>> = BTreeMap::new();
    for id in identifiers {
        for t in &id.on {
            if matches!(t, FileTarget::Face(_) | FileTarget::Edge(_)) {
                found.entry(*t).or_default();
            }
        }
    }
    for (body, b) in built.iter().enumerate() {
        let faces = b
            .faces
            .iter()
            .map(|&(id, f)| (FileTarget::Face(id), Item::Face(f)));
        let edges = b
            .edges
            .iter()
            .map(|&(id, e)| (FileTarget::Edge(id), Item::Edge(e)));
        let mut seen = BTreeSet::new();
        for (t, item) in faces.chain(edges) {
            if let Some(v) = found.get_mut(&t)
                && seen.insert((t, item.clone()))
            {
                v.push(On { body, item });
            }
        }
    }
    OnBodies { found }
}

/// The relationship the parameters `p` of `entity` state. The edition 4 schema gives it four
/// attributes; a fifth, the practice's `tree_root`, is passed over.
fn relationship(entity: u64, p: &[Param]) -> Result<Relationship, Note> {
    let uuid = |k: usize| {
        p.get(k)
            .and_then(Param::as_str)
            .filter(|t| is_uuid(t))
            .map(str::to_owned)
            .ok_or(Note::NotAUuid { entity })
    };
    Ok(Relationship {
        uuid: uuid(0)?,
        uuid_1: uuid(1)?,
        uuid_2: uuid(2)?,
        role: p
            .get(3)
            .and_then(Param::as_enum)
            .and_then(Role::of)
            .ok_or(Note::UnknownRole { entity })?,
    })
}

/// What an attribute's `identified_item` names.
#[derive(Default)]
struct Items {
    /// The entities, each with the index of its step.
    named: Vec<(usize, u64)>,
    /// The number each step holds; none for a set.
    steps: Vec<usize>,
    /// Whether something named is no reference to an entity.
    strange: bool,
}

/// The entities an attribute's `identified_item` names. The collection says itself which it is, so the bare
/// list of the practice's Examples 1 and 2 reads as the set it means. An entity named twice in a
/// set is one item.
fn items(p: &Param) -> Items {
    let p = match p {
        Param::Typed { value, .. } => &**value,
        p => p,
    };
    let list = match p {
        Param::List(list) => list.as_slice(),
        p => core::slice::from_ref(p),
    };
    if !list.iter().any(|x| x.as_list().is_some()) {
        let mut seen = BTreeSet::new();
        let set = list
            .iter()
            .filter_map(Param::as_ref_id)
            .filter(|id| seen.insert(*id))
            .map(|id| (0, id))
            .collect();
        return Items {
            named: set,
            steps: Vec::new(),
            strange: list.iter().any(|x| x.as_ref_id().is_none()),
        };
    }
    let (mut all, mut steps) = (Vec::new(), Vec::with_capacity(list.len()));
    let mut strange = false;
    for (k, step) in list.iter().enumerate() {
        let of = step
            .as_list()
            .unwrap_or_else(|| core::slice::from_ref(step));
        strange |= of.iter().any(|x| x.as_ref_id().is_none());
        let before = all.len();
        all.extend(of.iter().filter_map(Param::as_ref_id).map(|id| (k, id)));
        steps.push(all.len() - before);
    }
    Items {
        named: all,
        steps,
        strange,
    }
}

/// What the entity `e`, `#id`, is to an identifier: the same whether it is written as a simple
/// instance, which names its own type alone, or as a complex one, which names every supertype too.
fn target(all: &InIdOrder<'_>, id: u64, e: &Instance) -> FileTarget {
    let has = |names: &[&str]| names.iter().any(|n| e.has(n));
    if let Some(face) = skeleton::face_entity(all, id, e) {
        FileTarget::Face(face)
    } else if let Some(edge) = skeleton::edge_entity(all, id, e) {
        FileTarget::Edge(edge)
    } else if e.has("PRODUCT_DEFINITION_SHAPE") {
        let of = e
            .record("PROPERTY_DEFINITION")
            .unwrap_or_else(|| e.params())
            .get(2)
            .and_then(Param::as_ref_id)
            .and_then(|d| all.get(d));
        match of {
            Some(d) if is_occurrence(d) => FileTarget::Occurrence(id),
            Some(d) if defines(d) => FileTarget::Product(id),
            _ => FileTarget::Other(id),
        }
    } else if e.has("PRODUCT") {
        FileTarget::Product(id)
    } else if defines(e)
        || has(&[
            "PRODUCT_DEFINITION_FORMATION",
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
        ])
    {
        FileTarget::Version(id)
    } else if is_occurrence(e) {
        FileTarget::Occurrence(id)
    } else if is_record(e) || is_note(e) || has(&["SURFACE_TEXTURE", "SURFACE_TEXTURE_PARAMETER"]) {
        FileTarget::Pmi(id)
    } else if has(&["PROPERTY_DEFINITION", "GENERAL_PROPERTY"]) {
        FileTarget::Attribute(id)
    } else if is_aspect(e) {
        FileTarget::Aspect(id)
    } else if has(&SUPPLEMENTAL)
        || has(&SUBTYPES)
        || e.records()
            .iter()
            .any(|r| product::body_kind(&r.name).is_some())
    {
        FileTarget::Geometry {
            item: id,
            aspect: None,
        }
    } else {
        FileTarget::Other(id)
    }
}

/// Whether `e` is a shape aspect that stands for a feature of the part and nothing more. A
/// tolerance zone, a datum system or a view is a shape aspect too, and only a complex instance
/// says so; none of them is a feature.
pub(crate) fn is_aspect(e: &Instance) -> bool {
    let mut names = e.records().iter().map(|r| r.name.as_str());
    e.records().iter().any(|r| r.name.ends_with("SHAPE_ASPECT"))
        && names.all(|n| n.ends_with("SHAPE_ASPECT") || n == "CHARACTERIZED_OBJECT")
}

/// The other points, curves and surfaces a simple instance may be, by the edition 4 long form: an
/// instance names its own type and not its supertypes, so a plain spline is a
/// `B_SPLINE_CURVE_WITH_KNOTS` and no `B_SPLINE_CURVE`.
const SUBTYPES: [&str; 35] = [
    "APLL_POINT",
    "APLL_POINT_WITH_SURFACE",
    "CYLINDRICAL_POINT",
    "POLAR_POINT",
    "SPHERICAL_POINT",
    "BOUNDARY_CURVE",
    "BOUNDED_PCURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "LINE_AND_POINT_ON_PLANE",
    "LINE_ON_PLANE_PCURVE",
    "OUTER_BOUNDARY_CURVE",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "BEZIER_CURVE",
    "QUASI_UNIFORM_CURVE",
    "UNIFORM_CURVE",
    "OFFSET_CURVE_3D",
    "CURVE_REPLICA",
    "PCURVE",
    "SURFACE_CURVE",
    "BOUNDED_SURFACE_CURVE",
    "INTERSECTION_CURVE",
    "SEAM_CURVE",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "BEZIER_SURFACE",
    "QUASI_UNIFORM_SURFACE",
    "UNIFORM_SURFACE",
    "CONICAL_SURFACE",
    "SPHERICAL_SURFACE",
    "TOROIDAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE",
    "SURFACE_OF_LINEAR_EXTRUSION",
    "SURFACE_OF_REVOLUTION",
    "RECTANGULAR_TRIMMED_SURFACE",
    "OFFSET_SURFACE",
    "SURFACE_REPLICA",
];

/// Whether the product reader takes `e` as a use of a part.
fn is_occurrence(e: &Instance) -> bool {
    product::occurrence_of(e).is_some()
}

/// Whether the product reader takes `e` as a product definition.
fn defines(e: &Instance) -> bool {
    e.records().iter().any(|r| product::is_definition(&r.name))
}

/// The supplemental geometry each plain `SHAPE_ASPECT` stands for (Figure 10): the one item its
/// usages name in a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION`, alone or as a set of one. An aspect of
/// several is `None`: it is a feature, and giving each attribute on it the whole list would let a
/// small file ask for a large result.
fn supplemental(all: &InIdOrder<'_>) -> BTreeMap<u64, Option<u64>> {
    let mut out: BTreeMap<u64, Option<u64>> = BTreeMap::new();
    // It may be a characterized object too, which a complex instance names first.
    let plain = |id: u64| {
        all.get(id).is_some_and(|e| {
            let mut names = e.records().iter().map(|r| r.name.as_str());
            e.has("SHAPE_ASPECT")
                && names.all(|n| ["SHAPE_ASPECT", "CHARACTERIZED_OBJECT"].contains(&n))
        })
    };
    let constructive = |id: u64| {
        all.get(id)
            .is_some_and(|e| e.has("CONSTRUCTIVE_GEOMETRY_REPRESENTATION"))
    };
    for (_, e) in all.iter() {
        // A usage of one item written as a complex instance has its attributes in the record of
        // the usage of a set.
        let usage = e
            .record("ITEM_IDENTIFIED_REPRESENTATION_USAGE")
            .or_else(|| e.record("GEOMETRIC_ITEM_SPECIFIC_USAGE"));
        let Some(p) = usage else { continue };
        let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
        let (Some(aspect), Some(rep), Some(named)) = (at(2), at(3), p.get(4)) else {
            continue;
        };
        if plain(aspect) && constructive(rep) {
            for (_, item) in items(named).named {
                out.entry(aspect)
                    .and_modify(|one| *one = one.filter(|x| *x == item))
                    .or_insert(Some(item));
            }
        }
    }
    out.retain(|_, one| one.is_none_or(|item| all.get(item).is_some()));
    out
}

/// How many anchors of an ANCHOR section's text are named by a UUID (ISO 10303-21 §9:
/// `<name> = item;`). The text is as written, so comments, strings, binaries and the resources
/// that are an anchor's value are passed over whole: what they hold names nothing.
fn anchored(text: &str) -> usize {
    let mut n = 0;
    let mut rest = text;
    // Whether the next word starts an anchor.
    let mut starts = true;
    while let Some(c) = rest.chars().next() {
        let after = rest.get(c.len_utf8()..).unwrap_or("");
        // What ends the word `c` opens; anything else is one character.
        let (body, end) = match c {
            '/' if after.starts_with('*') => (after.get(1..).unwrap_or(""), "*/"),
            '<' => (after, ">"),
            // A doubled quote ends the string and opens the next.
            '\'' => (after, "'"),
            '"' => (after, "\""),
            _ => {
                if !c.is_whitespace() {
                    starts = c == ';';
                }
                rest = after;
                continue;
            }
        };
        let Some((word, next)) = body.split_once(end) else {
            break;
        };
        if c != '/' {
            n += usize::from(c == '<' && starts && is_uuid(word));
            starts = false;
        }
        rest = next;
    }
    n
}
