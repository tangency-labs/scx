// Written for solidcorex. Apache-2.0.
//! The user attributes of a STEP file (the CAx-IF recommended practices for user defined
//! attributes, version 1.8): a name and a typed value that the writing system added to a part,
//! an occurrence of one, its geometry or a record of its PMI. [`read`] takes them from the parsed
//! [`Exchange`].
//!
//! An attribute is stated in one of two forms:
//! - a `GENERAL_PROPERTY`, which names it, and a `GENERAL_PROPERTY_ASSOCIATION` to the
//!   `PROPERTY_DEFINITION` of the element it is on (section 5.1); a
//!   `PROPERTY_DEFINITION_REPRESENTATION` gives the value;
//! - a `PROPERTY_DEFINITION` alone, which older files use. Nothing marks it as an attribute, so
//!   it is one only where it is named and says a value (a text, a number, a measure) of something
//!   an attribute may be on, where its name is not one that another reader looks for (a note's, a
//!   document's), and where neither its name nor its description is one that the practices give to
//!   a check of the file (`geometric validation property`). A value that another reader gives (a
//!   material's name and density, the thickness of a ply, the class of the general tolerances) is
//!   not given again.
//!
//! The value is a text, an integer, a real, yes or no, or a measure with its unit ([`Value`]); a
//! length and an angle are converted as the geometry is. Attributes come in groups by a
//! `decomposition` between the definitions or between the properties (section 5.2).
//!
//! Nothing here fails. Each `GENERAL_PROPERTY_ASSOCIATION` is an [`Attribute`], or it is in
//! [`Read::left_out`] with its [`Reason`], and so is a property alone that is an attribute by the
//! rule above. Any other property alone is not reported: most are no attributes (a shape's, a
//! validation figure's), and nothing in the file tells which are. Some of what is listed is no user
//! attribute, though written like one, and has a place of its own: a validation property
//! ([`crate::validation`], [`crate::pmi`]), a material ([`crate::material`]), the text of a PMI
//! note (section 6.4.1). [`Reason::is_loss`] tells those from an attribute the caller does not get.
//!
//! A part gives at most [`Limits::attributes`], each of at most [`Limits::text_bytes`]; what is
//! past them is listed too. Over the file, a value or an item that attributes share is read at
//! most as often as the file has entities, so that a small file cannot ask for a large result.

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::product::representation_params;

use crate::composite;
use crate::material;
use crate::pmi::generals::{CLASS, DEFAULTS};
use crate::pmi::property::PROPERTY as PMI_VALIDATION;
use crate::validation::{Gathered, Numbers, Says, decomposition};

mod aspect;
mod measured;
mod target;
mod value;

pub(crate) use measured::{QUANTITIES, dimension_of};
use target::Targets;
pub use target::{Item, On};
use value::{Held, Values, item_name};
pub(crate) use value::{MAX_ELEMENTS, MAX_EXPONENT};
pub use value::{Measure, Quantity, Unit, Value};

/// The most bytes of a property's name that is compared with the names read elsewhere.
const MAX_KNOWN_NAME: usize = 128;

/// The names of the validation properties that [`crate::validation`] and [`crate::pmi`] read.
const VALIDATION: [&str; 2] = ["geometric validation property", PMI_VALIDATION];

/// The names of the validation properties of the recommended practices of which no reader takes
/// all. With an association such a property is an attribute like any other, but for the numbers
/// that [`crate::validation::compare`] reads ([`Numbers`]); alone it is none.
const CHECKS: [&str; 2] = [
    "attribute validation property",
    "tessellated validation property",
];

/// The names of the other validation properties of the practices: alone, such a property is no
/// attribute.
const ALONE: [&str; 2] = [
    "assembly validation property",
    "composite validation property",
];

/// The name of what a document says of itself, which is no attribute alone.
const OF_DOCUMENT: &str = "document property";

/// How much of a file's attributes [`read`] returns.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    /// The most attributes of a part, those on its geometry and its PMI among them, and of an
    /// occurrence.
    pub attributes: usize,
    /// The most bytes of a text, a name or a unit's name.
    pub text_bytes: usize,
}

impl Default for Limits {
    /// 256 attributes and 4096 bytes.
    fn default() -> Self {
        Self {
            attributes: 256,
            text_bytes: 4096,
        }
    }
}

/// An attribute of a file.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Attribute {
    /// Its name (empty where the file gives it none).
    pub name: Arc<str>,
    /// What it says.
    pub value: Value,
    /// What it is on.
    pub on: On,
    /// The name of the group it is in, if it is in one.
    pub group: Option<Arc<str>>,
    /// Where one attribute has several values (a check's result and the gap it measured), this
    /// value's own name; each is an [`Attribute`] of the same [`Self::entity`].
    pub component: Option<Arc<str>>,
    /// Its `GENERAL_PROPERTY_ASSOCIATION`, or its `PROPERTY_DEFINITION` where that stands alone
    /// (entity id).
    pub entity: u64,
    /// The representation item that gives the value (entity id).
    pub item: u64,
}

/// Values of an attribute that are not among [`Read::attributes`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct LeftOut {
    /// The attribute's entity, as [`Attribute::entity`].
    pub entity: u64,
    /// Its name (empty where the file gives it none).
    pub name: Arc<str>,
    /// What it is on; `None` where that is not read.
    pub on: Option<On>,
    /// How many values, at least one: a missing value is one.
    pub values: usize,
    /// Why.
    pub reason: Reason,
}

/// Why a value is not returned as an [`Attribute`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Reason {
    /// The part or occurrence already has [`Limits::attributes`].
    TooMany,
    /// The text, the name or the unit's name has this many bytes, over [`Limits::text_bytes`].
    TooLong {
        /// Its bytes, as UTF-8.
        bytes: usize,
    },
    /// The file reads the same values or items for so many attributes that together they pass
    /// the number of its entities.
    Shared,
    /// The file gives no value.
    NoValue,
    /// The value or its unit is of a kind this reader does not read, or not a finite number. Also
    /// where the context has no unit that says it is the value's, and one that might be.
    Unread {
        /// The representation item, the representation, the unit or its element, or the context.
        entity: u64,
    },
    /// An entity named on the way to the value, its unit or what it is on is not in the file.
    Dangling {
        /// The entity named.
        entity: u64,
    },
    /// It is on something other than a part, an occurrence, a shape aspect or a PMI record.
    NotOnAPart {
        /// What it is on.
        entity: u64,
    },
    /// It is on a geometric set the writing program keeps for itself, which the recommended
    /// practice (section 6.3) tells every other system to ignore.
    GeometricSet,
    /// It is a group's own entry, with no value but the number of attributes it has: its name is in
    /// [`Attribute::group`] of the group's members.
    Group,
    /// It is the text of a PMI note (`semantic text`, or an unnamed property of a note's
    /// aspect).
    Note,
    /// It is a validation property that [`crate::validation`] or [`crate::pmi`] reads, or only
    /// numbers of attributes that [`crate::validation::compare`] does.
    Validation,
    /// It is a material, which [`crate::material::read`] gives, or of one occurrence
    /// [`crate::material::occurrences`].
    Material,
}

impl Reason {
    /// Whether the caller loses a user attribute: `false` for what is none, but a group, a PMI
    /// note, a validation property or a material.
    #[must_use]
    pub const fn is_loss(self) -> bool {
        !matches!(
            self,
            Self::Group | Self::Note | Self::Validation | Self::Material
        )
    }
}

impl fmt::Display for Reason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooMany => f.write_str("the part has more attributes than are read"),
            Self::TooLong { bytes } => write!(f, "its text of {bytes} bytes is too long"),
            Self::Shared => f.write_str("too many attributes share their values or their items"),
            Self::NoValue => f.write_str("the file gives no value"),
            Self::Unread { entity } => {
                write!(f, "the value or unit #{entity} is of a kind not read")
            }
            Self::Dangling { entity } => write!(f, "the file has no entity #{entity}"),
            Self::NotOnAPart { entity } => write!(
                f,
                "#{entity} is not a part, an occurrence, a shape aspect or a PMI record"
            ),
            Self::GeometricSet => {
                f.write_str("it is on a geometric set the writing program keeps for itself")
            }
            Self::Group => f.write_str("it is a group of attributes"),
            Self::Note => f.write_str("it is the text of a PMI note"),
            Self::Validation => f.write_str("it is a validation property"),
            Self::Material => f.write_str("it is a material"),
        }
    }
}

/// What [`read`] finds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Read {
    /// The attributes, in the order of their entities.
    pub attributes: Vec<Attribute>,
    /// The associations, and the properties alone with a name and a value, that are not or not
    /// wholly among them, in the same order. A property alone that another reader takes is not here.
    pub left_out: Vec<LeftOut>,
}

/// The user attributes of `ex` within `limits`, and what is left out of them.
#[must_use]
pub fn read(ex: &Exchange, limits: &Limits) -> Read {
    let all = ex.in_id_order();
    let links = Links::new(ex, all.iter());
    let mut reader = Reader {
        ex,
        limits: *limits,
        targets: Targets::new(ex),
        values: Values::new(ex, limits.text_bytes),
        links: &links,
        taken: BTreeMap::new(),
        looks: ex.len(),
        materials: None,
        laminates: None,
        said: BTreeMap::new(),
        counts: BTreeMap::new(),
        trimmed: BTreeMap::new(),
        out: Read::default(),
    };
    for (id, e) in all.iter() {
        if let Some(p) = e.record("GENERAL_PROPERTY_ASSOCIATION") {
            reader.association(id, p);
        } else if let Some(p) = e.record("PROPERTY_DEFINITION")
            && links.numbers.association(id).is_none()
        {
            reader.alone(id, p);
        }
    }
    reader.out
}

/// The `GENERAL_PROPERTY`s of `ex` that [`read`] comes to: those an association names, whose
/// attribute it returns or lists, and the groups whose names it gives with their members.
pub(crate) fn taken(ex: &Exchange) -> BTreeSet<u64> {
    let all = ex.in_id_order();
    let links = Links::new(ex, all.iter());
    let mut out = BTreeSet::new();
    for (_, e) in all.iter() {
        if let Some(p) = e.record("GENERAL_PROPERTY_ASSOCIATION") {
            let general = reference(p, 2);
            let group = reference(p, 3).and_then(|property| links.group(property, general));
            // Either may name any entity: only a general property is this reader's.
            let is = |id: &u64| ex.get(*id).is_some_and(|e| e.has("GENERAL_PROPERTY"));
            out.extend(general.into_iter().chain(group).filter(is));
        }
    }
    out
}

/// The relations between the file's properties, gathered once.
#[derive(Default)]
struct Links {
    /// The properties an association names, the groups, and which items are values.
    numbers: Numbers,
    /// Property to its representations, in id order.
    values: BTreeMap<u64, Vec<u64>>,
    /// Property (general, or of an element) to the group it is in.
    groups: BTreeMap<u64, u64>,
}

impl Links {
    fn new<'a>(ex: &Exchange, all: impl Iterator<Item = (u64, &'a Instance)>) -> Self {
        let mut out = Self::default();
        let mut numbers = Gathered::default();
        for (id, e) in all {
            numbers.add(id, e);
            if let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") {
                if let (Some(property), Some(rep)) = (reference(p, 0), reference(p, 1)) {
                    out.values.entry(property).or_default().push(rep);
                }
            } else if let Some((group, member)) = decomposition(e) {
                out.groups.entry(member).or_insert(group);
            }
        }
        out.numbers = numbers.finish(ex);
        out
    }

    /// The group of an attribute: the one its property is in, or the one its general property is.
    fn group(&self, property: u64, general: Option<u64>) -> Option<u64> {
        let of = |id| self.groups.get(&id).copied();
        of(property).or_else(|| of(general?))
    }
}

/// The entity parameter `at` names.
fn reference(p: &[Param], at: usize) -> Option<u64> {
    p.get(at).and_then(Param::as_ref_id)
}

/// The text of parameter `at` (empty: none).
fn text(p: &[Param], at: usize) -> &str {
    p.get(at).and_then(Param::as_str).unwrap_or("")
}

/// The attributes (name, description, definition) of property `e`: a `PROPERTY_DEFINITION`, or
/// its subtype for a part's shape.
fn property(e: &Instance) -> Option<&[Param]> {
    filled(e, ["PROPERTY_DEFINITION", "PRODUCT_DEFINITION_SHAPE"])
}

/// The attributes of `e` in the first of `records` that has any: a complex instance keeps those a
/// type inherits in the record of the supertype, and the type's own record may be empty.
pub(crate) fn filled<'a>(e: &'a Instance, records: [&str; 2]) -> Option<&'a [Param]> {
    let mut filled = records.into_iter().filter_map(|name| e.record(name));
    filled.find(|p| !p.is_empty())
}

/// Whether readers may take a property named `name` for something other than an attribute: a note,
/// a validation property of the recommended practices or a material. This one asks what the
/// property has too ([`Reader::elsewhere`]), and none of its rules is behind [`CHECKS`]: that the
/// writer keeps clear of those is its own policy.
pub(crate) fn is_reserved(name: &str) -> bool {
    let name = name.trim();
    let mut known = VALIDATION
        .into_iter()
        .chain(CHECKS)
        .chain(["semantic text", material::NAME]);
    known.any(|n| name.eq_ignore_ascii_case(n))
}

/// Whether `name` is that of a validation property of the recommended practices.
fn is_check(name: &str) -> bool {
    let mut names = VALIDATION.iter().chain(&CHECKS).chain(&ALONE);
    names.any(|n| name.eq_ignore_ascii_case(n))
}

/// What a representation says.
#[derive(Clone, Copy, Default)]
struct Said {
    /// Whether it says a value, but for the class of a part's general tolerances.
    value: bool,
    /// Whether it is one of a part's general tolerances.
    general: bool,
}

/// An attribute on its way to its values.
struct Found<'a> {
    /// As [`Attribute::entity`].
    entity: u64,
    /// Its name and the entity that gives it.
    name: (u64, &'a str),
    /// Its `PROPERTY_DEFINITION`.
    property: u64,
    /// Its `GENERAL_PROPERTY`.
    general: Option<u64>,
}

struct Reader<'a> {
    ex: &'a Exchange,
    limits: Limits,
    targets: Targets<'a>,
    values: Values<'a>,
    links: &'a Links,
    /// The attributes each part and occurrence has so far (`None`: of a part the file does not
    /// say).
    taken: BTreeMap<Option<u64>, usize>,
    /// The representations and items that may still be read. Attributes with a value each of
    /// their own need fewer than the file has entities.
    looks: usize,
    /// What the readers of materials give, gathered at the first property of one asked about.
    materials: Option<material::Given<'a>>,
    /// What [`composite::read`](crate::composite::read()) takes, gathered at the first property
    /// alone.
    laminates: Option<BTreeSet<composite::Consumed>>,
    /// What each representation asked for says ([`Self::said`]).
    said: BTreeMap<u64, Said>,
    /// How many values each property's representations give, from each one on ([`Self::values`]).
    counts: BTreeMap<u64, Vec<usize>>,
    /// Each name longer than [`MAX_KNOWN_NAME`] that was asked for, by the entity that gives it
    /// ([`Self::trimmed`]).
    trimmed: BTreeMap<u64, &'a str>,
    out: Read,
}

impl<'a> Reader<'a> {
    /// The name `s` that entity `#of` gives, without the spaces around it (empty: none). A long
    /// one is looked through once: many attributes may share it.
    fn trimmed(&mut self, of: u64, s: &'a str) -> &'a str {
        if s.len() <= MAX_KNOWN_NAME {
            return s.trim();
        }
        self.trimmed.entry(of).or_insert_with(|| s.trim())
    }

    /// The attribute association `#id` states, whose parameters are `p`: (name, description,
    /// general property, property).
    fn association(&mut self, id: u64, p: &'a [Param]) {
        let ex = self.ex;
        let general = reference(p, 2)
            .and_then(|of| Some((of, ex.get(of)?.record("GENERAL_PROPERTY")?)))
            .map(|(of, p)| (of, text(p, 1)));
        let of = reference(p, 3);
        let property = of.and_then(|of| Some((of, property(ex.get(of)?)?)));
        let own = property.map(|(of, p)| (of, text(p, 0)));
        // Each with its name, as given and without the spaces around it.
        let names = [general, own].map(|n| n.map(|(of, s)| (of, s, self.trimmed(of, s))));
        let name = names
            .into_iter()
            .flatten()
            .find(|(_, _, trimmed)| !trimmed.is_empty())
            .map_or((id, ""), |(of, name, _)| (of, name));
        let Some((property, p)) = property else {
            let entity = of.unwrap_or(id);
            self.leave(id, name, None, 1, Reason::Dangling { entity });
            return;
        };
        let found = Found {
            entity: id,
            name,
            property,
            general: general.map(|(of, _)| of),
        };
        let of = reference(p, 2);
        let on = match of {
            Some(of) => self.targets.on(of),
            None => Err(Reason::NotOnAPart { entity: property }),
        };
        let place = self.elsewhere(property);
        let material = self.is_material(property);
        let unnamed_note = name.1.is_empty() && of.is_some_and(|of| self.targets.is_note(of));
        let values = self.values(&found, 0).max(1);
        let group =
            self.representations(&found).is_empty() && self.links.numbers.is_group(property);
        let none = place
            .or_else(|| material.then_some(Reason::Material))
            .or_else(|| unnamed_note.then_some(Reason::Note))
            .or_else(|| group.then_some(Reason::Group));
        match (none, on) {
            (Some(reason), on) => self.leave(id, name, on.ok(), values, reason),
            (None, Err(reason)) => self.leave(id, name, None, values, reason),
            (None, Ok(on)) => self.take(&found, &on),
        }
    }

    /// The attribute property `#id` states alone, whose parameters are `p`: a named one with a
    /// value, which no other reader looks for and which is no check. It is listed where it is on
    /// nothing an attribute may be on. One without a name or a value is not: nothing says that it
    /// was meant as an attribute.
    fn alone(&mut self, id: u64, p: &'a [Param]) {
        let name = text(p, 0);
        let found = Found {
            entity: id,
            name: (id, name),
            property: id,
            general: None,
        };
        let trimmed = self.trimmed(id, name);
        // Some writers name each check as they like and say in the description that it is one.
        if trimmed.is_empty()
            || trimmed.eq_ignore_ascii_case(OF_DOCUMENT)
            || is_check(trimmed)
            || is_check(text(p, 1).trim())
        {
            return;
        }
        let reps = self.representations(&found);
        if !reps.iter().any(|&rep| self.said(rep).value) {
            return;
        }
        if self.elsewhere(id).is_some() || self.is_material(id) {
            return;
        }
        let on = match reference(p, 2) {
            Some(of) => self.targets.on(of),
            None => Err(Reason::NotOnAPart { entity: id }),
        };
        let on = match on {
            Ok(on) => on,
            Err(reason) => {
                if self.says_more(id, reps) {
                    let values = self.values(&found, 0).max(1);
                    self.leave(id, found.name, None, values, reason);
                }
                return;
            }
        };
        // The part number a writer gives a second time, to say it was given
        // ([`crate::write::Part::part_number`]).
        if name == "part_number"
            && let On::Part(part) = on
            && let Some(number) = self.targets.part_number(part)
            // One past the limit is not compared for each of the properties that may share it.
            && self.values.short(number).is_ok()
            && self.one_text(reps) == Some(number)
        {
            return;
        }
        self.take(&found, &on);
    }

    /// What representation `#rep` says, looked through once: many properties may share it.
    fn said(&mut self, rep: u64) -> Said {
        if let Some(said) = self.said.get(&rep) {
            return *said;
        }
        let ex = self.ex;
        let mut said = Said::default();
        if let Some(p) = ex.get(rep).and_then(representation_params) {
            said.general = text(p, 0).trim().eq_ignore_ascii_case(DEFAULTS);
            let items = p.get(1).and_then(Param::as_list).unwrap_or(&[]);
            said.value = items.iter().filter_map(Param::as_ref_id).any(|item| {
                ex.get(item).is_some_and(value::is_value) && !(said.general && self.is_class(item))
            });
        }
        self.said.insert(rep, said);
        said
    }

    /// Whether item `#item` of a representation of general tolerances says their class, which
    /// [`crate::pmi`] reads.
    fn is_class(&mut self, item: u64) -> bool {
        let says = self
            .ex
            .get(item)
            .filter(|e| e.has("DESCRIPTIVE_REPRESENTATION_ITEM"));
        says.is_some_and(|e| self.trimmed(item, item_name(e)).eq_ignore_ascii_case(CLASS))
    }

    /// Whether `reps`, the representations of property `#property`, say a value that no other
    /// reader gives, or more than is looked through.
    fn says_more(&mut self, property: u64, reps: &[u64]) -> bool {
        let ex = self.ex;
        for &rep in reps {
            if self.looks == 0 {
                return true;
            }
            self.looks -= 1;
            let items = ex.get(rep).and_then(representation_params);
            let items = items.and_then(|p| p.get(1)?.as_list()).unwrap_or(&[]);
            for item in items {
                // What names no item is walked past too.
                if self.looks == 0 {
                    return true;
                }
                self.looks -= 1;
                let Some(item) = item.as_ref_id() else {
                    continue;
                };
                if ex.get(item).is_some_and(value::is_value) && !self.is_given(property, rep, item)
                {
                    return true;
                }
            }
        }
        false
    }

    /// The text `reps` say, where they are one representation of one text.
    fn one_text(&self, reps: &[u64]) -> Option<&'a str> {
        let [rep] = reps else { return None };
        let p = representation_params(self.ex.get(*rep)?)?;
        let [item] = p.get(1)?.as_list()? else {
            return None;
        };
        let item = self.ex.get(item.as_ref_id()?)?;
        value::own(item, "DESCRIPTIVE_REPRESENTATION_ITEM")?
            .first()?
            .as_str()
    }

    /// Whether another reader gives the value that item `#item` of representation `#rep` says for
    /// property `#property`: the name or the density of a material, what a laminate table has of
    /// its layers, or the class of a part's general tolerances.
    fn is_given(&mut self, property: u64, rep: u64, item: u64) -> bool {
        let ex = self.ex;
        if self.said(rep).general && self.is_class(item) {
            return true;
        }
        let laminates = self
            .laminates
            .get_or_insert_with(|| composite::consumed(ex));
        laminates.contains(&(property, rep, item))
            || (self.names_material(property) && self.materials().says(property, item))
    }

    /// The name in the `PROPERTY_DEFINITION` record of property `#property`, without the spaces
    /// around it: what the other readers know a property by. A general property's name is the
    /// user's.
    fn own_name(&mut self, property: u64) -> Option<&'a str> {
        let p = self.ex.get(property)?.record("PROPERTY_DEFINITION")?;
        Some(self.trimmed(property, text(p, 0)))
    }

    /// Which other reader takes property `#property`, if one does and whatever it is on: a material
    /// is not asked for here ([`Self::is_material`]).
    fn elsewhere(&mut self, property: u64) -> Option<Reason> {
        let name = self.own_name(property)?;
        if name.eq_ignore_ascii_case("semantic text") {
            return Some(Reason::Note);
        }
        // Those readers go by a property's own representations.
        (VALIDATION.iter().any(|n| name.eq_ignore_ascii_case(n))
            && self.links.values.contains_key(&property))
        .then_some(Reason::Validation)
    }

    /// Whether [`crate::material::read`] or, of one occurrence, [`crate::material::occurrences`]
    /// gives every value of property `#property`. One of which they give less is an attribute: what
    /// is left of it would be lost there.
    fn is_material(&mut self, property: u64) -> bool {
        self.names_material(property) && self.materials().whole(property)
    }

    /// Whether property `#property` has the name of a material's.
    fn names_material(&mut self, property: u64) -> bool {
        self.own_name(property)
            .is_some_and(|name| name.eq_ignore_ascii_case(material::NAME))
    }

    /// What the readers of materials give.
    fn materials(&mut self) -> &material::Given<'a> {
        let ex = self.ex;
        self.materials
            .get_or_insert_with(|| material::Given::new(ex))
    }

    /// The representations of the values of `found`: its property's or, for an attribute whose
    /// value is the same wherever it is, its general property's.
    fn representations(&self, found: &Found<'_>) -> &'a [u64] {
        self.source(found).map_or(&[], |(_, reps)| reps)
    }

    /// The property that gives the values of `found`, with its representations.
    fn source(&self, found: &Found<'_>) -> Option<(u64, &'a [u64])> {
        let links = self.links;
        let of = |id| Some((id, links.values.get(&id)?.as_slice()));
        of(found.property).or_else(|| of(found.general?))
    }

    /// How many values the representations of `found` give from the one at `from` on, a
    /// representation that does not read as one. Counted once for each property, whichever
    /// attributes share it.
    fn values(&mut self, found: &Found<'_>, from: usize) -> usize {
        let Some((of, reps)) = self.source(found) else {
            return 0;
        };
        let ex = self.ex;
        let counts = self.counts.entry(of).or_insert_with(|| {
            let mut sum = 0_usize;
            let mut counts: Vec<usize> = reps
                .iter()
                .rev()
                .map(|&rep| {
                    let items = ex
                        .get(rep)
                        .and_then(representation_params)
                        .and_then(|p| p.get(1)?.as_list());
                    sum = sum.saturating_add(items.map_or(1, <[Param]>::len));
                    sum
                })
                .collect();
            counts.reverse();
            counts
        });
        counts.get(from).copied().unwrap_or(0)
    }

    /// Lists `values` values of the attribute `entity` as left out.
    fn leave(
        &mut self,
        entity: u64,
        (of, name): (u64, &str),
        on: Option<On>,
        values: usize,
        reason: Reason,
    ) {
        self.out.left_out.push(LeftOut {
            entity,
            name: self.values.text(of, Held::Name, name),
            on,
            values,
            reason,
        });
    }

    /// Returns the values of `found`, which is on `on`, as far as the limits go.
    fn take(&mut self, found: &Found<'a>, on: &On) {
        let ex = self.ex;
        let leave = |r: &mut Self, values, reason| {
            r.leave(found.entity, found.name, Some(on.clone()), values, reason);
        };
        let (name, group) = match self.names(found) {
            Ok(names) => names,
            Err(reason) => {
                let values = self.values(found, 0).max(1);
                return leave(self, values, reason);
            }
        };
        // Of a property alone, what another reader has already is not given twice.
        let alone = found.entity == found.property;
        let (mut listed, mut counted, mut given) = (0, false, false);
        let numbers = &self.links.numbers;
        let reps = self.representations(found);
        for (at, &rep) in reps.iter().enumerate() {
            if self.looks == 0 {
                let values = self.values(found, at).max(1);
                return leave(self, values, Reason::Shared);
            }
            self.looks -= 1;
            let Some(e) = ex.get(rep) else {
                leave(self, 1, Reason::Dangling { entity: rep });
                listed += 1;
                continue;
            };
            let p = representation_params(e).unwrap_or(&[]);
            let Some(items) = p.get(1).and_then(Param::as_list) else {
                leave(self, 1, Reason::Unread { entity: rep });
                listed += 1;
                continue;
            };
            for (k, item) in items.iter().enumerate() {
                // The file's own number of its attributes (section 8) is none.
                let says = |item| numbers.says(ex, found.property, item);
                if self.looks > 0 && item.as_ref_id().map(says) == Some(Says::Number) {
                    self.looks -= 1;
                    counted = true;
                    continue;
                }
                if alone
                    && self.looks > 0
                    && let Some(item) = item.as_ref_id()
                    && self.is_given(found.property, rep, item)
                {
                    self.looks -= 1;
                    given = true;
                    continue;
                }
                let taken = self.taken.get(&on.holder()).copied().unwrap_or(0);
                let full = if taken >= self.limits.attributes {
                    Some(Reason::TooMany)
                } else if self.looks == 0 {
                    Some(Reason::Shared)
                } else {
                    None
                };
                if let Some(reason) = full {
                    let values = (items.len() - k).saturating_add(self.values(found, at + 1));
                    return leave(self, values, reason);
                }
                self.looks -= 1;
                listed += 1;
                let several = items.len() > 1 || reps.len() > 1;
                let value = match item.as_ref_id() {
                    Some(item) => self
                        .values
                        .read(item, reference(p, 2))
                        .and_then(|value| Ok((value, self.component(item, several, &name)?, item))),
                    None => Err(Reason::Unread { entity: rep }),
                };
                match value {
                    Err(reason) => leave(self, 1, reason),
                    Ok((value, component, item)) => {
                        *self.taken.entry(on.holder()).or_default() += 1;
                        self.out.attributes.push(Attribute {
                            name: Arc::clone(&name),
                            value,
                            on: on.clone(),
                            group: group.clone(),
                            component,
                            entity: found.entity,
                            item,
                        });
                    }
                }
            }
        }
        if listed == 0 && !(alone && (counted || given)) {
            let reason = if !counted {
                Reason::NoValue
            } else if numbers.is_check(found.property) {
                Reason::Validation
            } else {
                Reason::Group
            };
            leave(self, 1, reason);
        }
    }

    /// The name of the value item `#id` gives, one of `several` of the attribute `name`.
    fn component(
        &mut self,
        id: u64,
        several: bool,
        name: &str,
    ) -> Result<Option<Arc<str>>, Reason> {
        let own = self.ex.get(id).filter(|_| several).map_or("", item_name);
        if self.trimmed(id, own).is_empty() || own == name {
            return Ok(None);
        }
        let own = self.values.short(own)?;
        Ok(Some(self.values.text(id, Held::Name, own)))
    }

    /// The names of `found` and of the group it is in: the one its property is in, or the one
    /// its general property is.
    fn names(&mut self, found: &Found<'a>) -> Result<(Arc<str>, Option<Arc<str>>), Reason> {
        let ex = self.ex;
        let (of, name) = found.name;
        let name = self.values.short(name)?;
        let name = self.values.text(of, Held::Name, name);
        let group = self.links.group(found.property, found.general);
        let group = group.and_then(|id| {
            let e = ex.get(id)?;
            let name = match e.record("GENERAL_PROPERTY") {
                Some(p) => text(p, 1),
                None => text(property(e)?, 0),
            };
            (!self.trimmed(id, name).is_empty()).then_some((id, name))
        });
        let group = match group {
            Some((id, name)) => {
                let name = self.values.short(name)?;
                Some(self.values.text(id, Held::Name, name))
            }
            None => None,
        };
        Ok((name, group))
    }
}
