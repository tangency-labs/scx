// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What a file's PMI says that the records do not hold. [`read`](super::read) keeps a tolerance
//! without its projected zone and a dimension without its statistical modifier, as each is still
//! worth having, and names what is missing here: one [`Loss`] for each thing, in
//! [`Read::partial`] for a record that was read and in [`Skipped::lost`] for one that was not.
//!
//! The names and enumerations are those of the CAx-IF recommended practice for semantic PMI 4.1
//! (RP 4.1): dimension modifiers §5.3, zones §6.9.2, tolerance modifiers §6.9.3, datum reference
//! modifiers §6.9.7.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{InIdOrder, Instance, Param};

use super::dimensions::{ENTITIES, HeldValues, grouped, kept_text, note};
use super::filter::Filters;
use super::held::{ModifierWord, held_modifiers, projection_params, toleranced};
use super::held_zone::{HeldZones, zone_system};
use super::{
    Bound, COMPOSITES, FileLimits, Format, Principle, Qualifier, Read, Reader, Skip, Skipped,
    ToleranceKind, ToleranceModifier, Why, Zone,
};

/// Something the file says of a record that the record does not hold. Lengths are millimetres,
/// angles radians; a number is `None` where the file's cannot be read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Loss {
    /// A modifier of a tolerance past the 64 its record holds, or one that is no word a record
    /// can hold.
    Modifier(String),
    /// A modifier of a datum reference past the 64 its record holds, one without a value that can
    /// be read, or one of a reference that is not read.
    DatumModifier {
        /// The letters of the datum referenced; empty for a common datum's own modifier.
        letters: String,
        /// Its word in RP 4.1 Table 15 (`TRANSLATION`), or the kind of a modifier with a value.
        word: String,
        /// The value of a `DATUM_REFERENCE_MODIFIER_WITH_VALUE`.
        value_mm: Option<f64>,
    },
    /// An enumeration given with the wrong type for this modifier.
    ModifierType {
        /// `None` on the tolerance. On a datum reference, its letters or an empty string
        /// for a common datum's own modifier.
        datum: Option<String>,
        /// The enumeration word inside the typed parameter.
        word: String,
        /// The type name the file gave the word.
        supplied: String,
        /// The length of a modifier with a value, where readable.
        value_mm: Option<f64>,
    },
    /// A zone form that is not the one the record holds, by its name: that of another zone of the
    /// tolerance, or a longer name than is kept, where the zone is [`Zone::Unknown`]. Empty where
    /// the zone leads to no form or its form gives no name (`$`); a form that says its name is
    /// empty or `unknown` is no loss.
    ZoneForm(String),
    /// A projected tolerance zone (Ⓟ, RP 4.1 §6.9.2.2) with no length, from a feature that is not
    /// read whole, past the 64 of its zone, or past what the read holds of zones that tolerances
    /// share.
    ProjectedZone {
        /// The `PROJECTED_ZONE_DEFINITION`; a zone may have several, one for each hole.
        definition: u64,
        /// How far it projects.
        length_mm: Option<f64>,
    },
    /// A zone that is not of one width all along (RP 4.1 §6.9.2.3) by its definition, with a form
    /// of another name than `non uniform`, or beside the zone the record holds. Of a tolerance that
    /// is not read, also by its form's name.
    NonUniformZone,
    /// The shape aspects a definition of the zone names as its boundaries. RP 4.1 §6.9.2 does not
    /// use them, and a record has the definition without them.
    ZoneBoundaries {
        /// The definition (`NON_UNIFORM_ZONE_DEFINITION`).
        definition: u64,
    },
    /// An intersection or orientation plane the zone lies by (RP 4.1 §6.9.2.1). Found where the
    /// relationship leads from the zone or the toleranced feature to the plane, as the practice has
    /// it, or from the plane to the zone. One from the plane to a toleranced feature is not told from
    /// that feature's own and is not named.
    AffectedPlane {
        /// The plane's shape aspect.
        aspect: u64,
    },
    /// The value holds for each unit of length or area, not for the whole feature (RP 4.1
    /// §6.9.6).
    UnitBasis {
        /// The unit's size: a length, a circle's diameter, a square's side or a rectangle's
        /// first side or a cylindrical area's length. Angles are never reported as lengths.
        size_mm: Option<f64>,
        /// The unit area's kind as given in the file; none for a length.
        area: Option<String>,
        /// A rectangle's second side.
        second_mm: Option<f64>,
    },
    /// An unequally disposed zone (Ⓤ, RP 4.1 §6.9.4).
    Disposition {
        /// The part of the zone that lies outside the material.
        displacement_mm: Option<f64>,
    },
    /// The most a tolerance with a material condition may grow to (RP 4.1 §6.9.5).
    MaximumTolerance {
        /// That value.
        value_mm: Option<f64>,
    },
    /// A filter the tolerance is checked with (AP242's `gps_filtration_specification`, from edition
    /// 2 on): a value measured with another filter is another requirement. One entry for each
    /// filter of the specification, and one for a specification that names none. One that is
    /// stated of the toleranced feature or of a property, and not of the tolerance, is not here.
    Filter {
        /// The `GPS_FILTRATION_SPECIFICATION`, which [`nets`](crate::nets) keeps with the tolerance
        /// for the next write.
        specification: u64,
        /// The `GPS_FILTER`; none where the specification names something else or nothing.
        filter: Option<u64>,
        /// The filter's `filter_type` (`GAUSSIAN`, `SPLINE`); empty where it cannot be read.
        word: String,
        /// The filter's values in their order, a cut-off length say: `None` for one that is no
        /// length, as a number of undulations, and for one that cannot be read.
        lengths_mm: Vec<Option<f64>>,
    },
    /// A note of a dimension without words, a second one of RP 4.1 Table 7, one past the 64 its
    /// record holds, or one of more than 200 bytes, by its first 200 characters. Any other note is
    /// one of the record's [`DimensionModifier`](super::DimensionModifier)s.
    DimensionNote(String),
    /// A qualifier of a dimension's nominal value beside the [`Bound`](super::Bound) the record
    /// holds (RP 4.1 Table 6: `maximum`, `minimum`, `average`), or any of a deviation or a limit
    /// (`designed`, NIST's `ctc_05`).
    ValueQualifier(String),
    /// A number format (RP 4.1 §5.4) that is not of Table 9's forms, a second one, or one of a
    /// number in a unit that is no [`Unit`](super::Unit).
    NumberFormat(String),
    /// Limits a dimension states as values beside the nominal one (RP 4.1 §5.2.4) that neither
    /// the record's [`Range`](super::Range) holds nor its [`Limits`](super::Limits) give: a
    /// number of the other kind of unit, or any of a dimension that was not read. Where a limit is
    /// stated more than once, each such value is an entry of its own, without the other limit.
    ValueRange {
        /// The lower limit the record holds.
        lower: Option<f64>,
        /// The upper limit the record holds.
        upper: Option<f64>,
    },
    /// The tolerance principle a dimension that was not read names for itself (RP 4.1 Table 5):
    /// `independency` or `envelope requirement`. That of one that was read is its record's
    /// [`Principle`](super::Principle); any other name is a label, as exporters give their records
    /// (`Linear Size.17`), and no loss.
    TolerancePrinciple(String),
    /// Another datum of the part has the same letters: a reference names one of them by
    /// [`FrameIds::datums`](super::FrameIds::datums).
    DuplicateDatumLetters {
        /// The letters both have.
        letters: String,
        /// The first `DATUM` of the part with them.
        first: u64,
    },
    /// Something else on the record that the reader has no reading for, by its entity's name
    /// (`RUNOUT_ZONE_DEFINITION`, `DIRECTED_TOLERANCE_ZONE`).
    Entity(String),
    /// The record has, or may have, more losses than are listed. The reader lists 64 of one
    /// record, and of a file as many as it has entities and 1024 more. It looks at 16 times as
    /// many list members of what records share (zones, datum systems, values); a record past
    /// that has this entry for what was not looked at.
    More,
}

/// A loss of a record that was read.
#[derive(Clone, Debug, PartialEq)]
pub struct Partial {
    /// The record's entity: the tolerance, the dimension or the `DATUM`, which may be no
    /// record's.
    pub entity: u64,
    /// What it does not hold.
    pub lost: Loss,
}

impl Read {
    /// Every loss with its entity: those of the records read, then those of the entities skipped.
    /// A file's projected zones, say, are all here, whether their tolerances were read or not. One
    /// that two tolerances share is here for each, and [`Loss::More`] stands for what is past the
    /// reader's bounds, so this is no count of the file's entities.
    pub fn losses(&self) -> impl Iterator<Item = (u64, &Loss)> {
        let partial = self.partial.iter().map(|p| (p.entity, &p.lost));
        let skipped = self
            .skipped
            .iter()
            .flat_map(|s| s.lost.iter().map(|l| (s.entity, l)));
        partial.chain(skipped)
    }
}

/// The most losses listed of one record. Records share zones, datum systems and values, so
/// without a bound a file could ask for the product of two of its counts.
const MAX_LOSSES: usize = 64;

/// How many losses a read lists beside one for each entity of the file.
pub(super) const ROOM: usize = 1024;

/// How many members of the lists that records share a read looks at, for each loss it may list.
/// A drawing's tolerance has about ten: its datum system, zone and what they are made of.
const VISITS: usize = 16;

/// How many aspects and items of features and members of datum systems a read looks at, for each
/// loss it may list: any number of records may be on one feature of thousands of faces or name one
/// datum system, and each has them all.
const ITEMS: usize = 64;

/// The most characters kept of a word or a text of the file: more than any name of RP 4.1 has.
/// Records share those too.
pub(crate) const MAX_TEXT: usize = 200;

/// How far a limit may be from the nominal value and its deviation, in mm or radians, to be the
/// same one written with other digits.
const ROUNDING: f64 = 1e-6;

/// How many notes the dimensions of a read hold, for each loss it may list: a dimension is three
/// entities or more, and any number of them may share a compound of 64 long ones.
const NOTES: usize = 4;

/// What a read may still list, and still look at to find it.
#[derive(Default)]
pub(super) struct Room {
    losses: usize,
    pub(super) visits: usize,
    /// Separate space for the filters of retained frames and their parameters. A shared
    /// list of measures can fill the second without using up the first.
    pub(super) filter_entries: usize,
    pub(super) filter_values: usize,
    /// The filters read so far, which other records may name too.
    pub(super) known: Filters,
    /// How many aspects and items more are looked at for the records' features, and how many
    /// members of the lists of the datum systems for their references.
    pub(super) items: usize,
    /// What the zones hold, and which tolerances there was no room for it.
    pub(super) zones: HeldZones,
    /// What the dimensions' values hold.
    pub(super) values: HeldValues,
    /// How many notes more the dimensions may hold.
    pub(super) notes: usize,
}

impl Room {
    /// The room for a file of `entities`.
    pub(super) fn new(entities: usize) -> Self {
        let losses = entities.saturating_add(ROOM);
        Self {
            losses,
            visits: losses.saturating_mul(VISITS),
            filter_entries: losses.saturating_mul(VISITS),
            filter_values: losses.saturating_mul(VISITS),
            known: Filters::default(),
            items: losses.saturating_mul(ITEMS),
            zones: HeldZones::default(),
            values: HeldValues::default(),
            notes: losses.saturating_mul(NOTES),
        }
    }

    /// Counts `n` members of a list, before it is gone through or copied.
    pub(super) fn take(&mut self, n: usize) -> Why<()> {
        self.items = self.items.checked_sub(n).ok_or(Skip::TooManyItems)?;
        Ok(())
    }

    /// The losses `lost` of one record, or [`Loss::More`] where there is no room for them.
    fn list(&mut self, lost: Vec<Loss>) -> Vec<Loss> {
        match self.losses.checked_sub(lost.len()) {
            Some(left) => {
                self.losses = left;
                lost
            }
            None => vec![Loss::More],
        }
    }
}

/// The losses of one record, each once.
struct Lost<'a> {
    list: Vec<Loss>,
    /// The filters read so far.
    known: &'a mut Filters,
    /// How many members of shared lists the read still looks at.
    visits: &'a mut usize,
    /// What the records hold of their zones.
    zones: &'a HeldZones,
}

impl Lost<'_> {
    fn push(&mut self, loss: Loss) {
        if self.full() || self.list.contains(&loss) {
            return;
        }
        self.list.push(if self.list.len() == MAX_LOSSES {
            Loss::More
        } else {
            loss
        });
    }

    /// Whether nothing more is listed.
    fn full(&self) -> bool {
        self.list.last() == Some(&Loss::More)
    }

    /// [`Lost::visit`] of each of `counts` in turn, up to the first there is no room for: their sum
    /// may be more than a `usize` holds.
    fn visit_each(&mut self, mut counts: impl Iterator<Item = usize>) -> bool {
        counts.all(|n| self.visit(n))
    }

    /// Whether the `count` members of a list other records may share are looked at. Where they
    /// are too many for what is left of the read, [`Loss::More`] stands for them.
    fn visit(&mut self, count: usize) -> bool {
        if self.full() {
            return false;
        }
        let left = self.visits.checked_sub(count);
        match left {
            Some(left) => *self.visits = left,
            None => self.list.push(Loss::More),
        }
        left.is_some()
    }
}

/// `text` without the blanks around it; none for one longer than is kept. Records share texts, so
/// what is asked of one for each of them is not to go through all of a long one.
pub(super) fn trimmed(text: &str) -> Option<&str> {
    (text.len() <= MAX_TEXT).then(|| text.trim())
}

/// The first [`MAX_TEXT`] characters of `text`.
pub(super) fn head(text: &str) -> &str {
    let end = text.char_indices().nth(MAX_TEXT);
    end.map_or(text, |(k, _)| &text[..k])
}

pub(super) fn clip(text: &str) -> String {
    head(text).to_owned()
}

/// The entities of RP 4.1 that are records of their own and that the reader has no reading for,
/// the most telling name of a complex instance first: a location that is a datum feature or between
/// faces turned a stated way, a size another document defines, and a geometric tolerance of no
/// [`ToleranceKind`]. The first three are here for their simple instances: a complex one names the
/// dimension or the datum feature it also is, and is read as that.
const UNREAD: [&str; 12] = [
    "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE",
    "DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT",
    "EXTERNALLY_DEFINED_DIMENSION_DEFINITION",
    GROUP,
    "GEOMETRIC_TOLERANCE",
    "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
    "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
    "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
    MODIFIED,
];

/// A tolerance with its material condition as older protocols have it: a record without a
/// reading.
const MODIFIED: &str = "MODIFIED_GEOMETRIC_TOLERANCE";

/// One tolerance of a group of features with a datum system for each: a record without a reading.
const GROUP: &str = "GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE";

/// The kind of `e`, where it is a record of a kind the reader has no reading for. Asked of what
/// is no dimension and no tolerance the reader reads.
pub(super) fn unread(e: &Instance) -> Option<&'static str> {
    UNREAD.into_iter().find(|n| e.has(n))
}

/// The records of a complex tolerance the reader reads or names a loss of its own for.
const TOLERANCE_RECORDS: [&str; 7] = [
    "GEOMETRIC_TOLERANCE",
    "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
    "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
    "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
];

/// The dimensions the reader has no reading for by these names ([`UNREAD`]).
const UNREAD_DIMENSIONS: [&str; 3] = [
    "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE",
    "DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT",
    "EXTERNALLY_DEFINED_DIMENSION_DEFINITION",
];

/// The [`ENTITIES`] whose path a record holds.
const WITH_PATH: [&str; 2] = [
    "DIMENSIONAL_SIZE_WITH_PATH",
    "DIMENSIONAL_LOCATION_WITH_PATH",
];

/// Whether `e` is a dimension, of a kind the reader reads or not.
fn is_dimension(e: &Instance) -> bool {
    let named = |n: &&str| e.has(n);
    ENTITIES.iter().any(named) || UNREAD_DIMENSIONS.iter().any(named)
}

/// A zone projected out of the part (RP 4.1 §6.9.2.2), and its kind that starts off the part.
const PROJECTED: &str = "PROJECTED_ZONE_DEFINITION";
const PROJECTED_WITH_OFFSET: &str = "PROJECTED_ZONE_DEFINITION_WITH_OFFSET";

/// The filters of a tolerance, of a feature or of a property: what it is of, then its
/// `GPS_FILTER`s.
pub(super) const FILTRATION: &str = "GPS_FILTRATION_SPECIFICATION";

/// The attributes the entity `name` gives `e`: those of its record in a complex instance; in a
/// simple one, of that entity or a kind of it, all but the `inherited` ones before them.
pub(super) fn attributes<'e>(e: &'e Instance, name: &str, inherited: usize) -> &'e [Param] {
    let own = if e.is_complex() {
        e.record(name)
    } else {
        e.params().get(inherited..)
    };
    own.unwrap_or(&[])
}

/// The compartments of the datum system `e`; none for any other entity.
pub(super) fn compartments(e: &Instance) -> Option<&[Param]> {
    let system = "DATUM_SYSTEM";
    e.has(system)
        .then(|| members(attributes(e, system, 4).first()))
}

/// What the datum reference compartment or element `e` refers to, then its modifiers.
pub(super) fn reference(e: &Instance) -> &[Param] {
    attributes(e, "GENERAL_DATUM_REFERENCE", 4)
}

/// The name of a dimension's value `e`, a representation, then its items.
pub(super) fn representation(e: &Instance) -> &[Param] {
    attributes(e, "REPRESENTATION", 0)
}

/// Whether `e` is a geometric tolerance, of a kind the reader reads or not.
pub(super) fn is_tolerance(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        let n = r.name.as_str();
        TOLERANCE_RECORDS.contains(&n)
            || [MODIFIED, GROUP].contains(&n)
            || ToleranceKind::of(n).is_some()
    })
}

/// The members of a set attribute: a list's, or the one value some files write without the list
/// (RP 4.1's own examples do).
pub(super) fn members(p: Option<&Param>) -> &[Param] {
    match p {
        None | Some(Param::Unset | Param::Derived) => &[],
        Some(p) => p.as_list().unwrap_or_else(|| core::slice::from_ref(p)),
    }
}

/// The modifiers of the tolerance `e`: the first attribute of their record in a complex
/// instance, in a simple one of a kind that has them after the four every tolerance has.
pub(super) fn modifiers(e: &Instance) -> &[Param] {
    const WITH_MODIFIERS: &str = "GEOMETRIC_TOLERANCE_WITH_MODIFIERS";
    members(if e.is_complex() {
        e.record(WITH_MODIFIERS).and_then(|p| p.first())
    } else if [WITH_MODIFIERS, "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE"].contains(&e.name()) {
        e.params().get(4)
    } else {
        None
    })
}

/// The enumeration as given, even in a type the reader cannot use. The modifier and filter
/// readers check the enclosing type before giving the word a meaning.
pub(super) fn word(p: &Param) -> Option<&str> {
    match p {
        Param::Typed { value, .. } => value.as_enum(),
        p => p.as_enum(),
    }
}

/// The name of each zone form of `ex` and of each of the dimensions' `values`, without the blanks
/// around it. Many records share one, so each is gone through once, here, and not for each.
pub(super) fn names<'a>(
    all: &InIdOrder<'a>,
    values: &BTreeMap<u64, u64>,
) -> BTreeMap<u64, &'a str> {
    let values: BTreeSet<u64> = values.values().copied().collect();
    let named = |(id, e): (u64, &'a Instance)| {
        let p = match e.record("TOLERANCE_ZONE_FORM") {
            Some(form) => form,
            None if values.contains(&id) => representation(e),
            None => return None,
        };
        Some((id, p.first()?.as_str()?.trim()))
    };
    all.iter().filter_map(named).collect()
}

/// The identification of the `DATUM` `e`, its letters or an empty text; none for any other
/// entity.
pub(super) fn identification(e: &Instance) -> Option<&str> {
    let datum = "DATUM";
    e.has(datum)
        .then(|| attributes(e, datum, 4).first()?.as_str())?
}

impl Reader<'_> {
    /// The zone of the tolerance `id`: that of its (last) `TOLERANCE_ZONE`, a width without one,
    /// and not known where that has no form to read.
    pub(super) fn zone(&self, id: u64) -> Zone {
        self.held_zone(id)
            .map_or(Zone::Width, |z| self.form(z).unwrap_or(Zone::Unknown))
    }

    /// The name of the form of the `TOLERANCE_ZONE` `zone`, without blanks around it.
    pub(super) fn form_name(&self, zone: u64) -> Option<&str> {
        let zone = zone_params(self.find(zone)?)?;
        let form = zone.get(1)?.as_ref_id()?;
        self.find(form)?.record("TOLERANCE_ZONE_FORM")?;
        self.names.get(&form).copied()
    }

    /// A length in mm; none for what is not one.
    pub(super) fn length(&self, p: Option<&Param>) -> Option<f64> {
        let (v, _, is_angle) = self.measure(p?.as_ref_id()?).ok()?;
        (v.is_finite() && !is_angle).then_some(v)
    }

    /// What the file says of the entity `id`, a tolerance or a dimension, that its record does
    /// not hold; nothing for any other entity. One that is not `read` has no record: all the file
    /// says of it is said, but its material modifiers. The members of shared lists are looked at
    /// for it as long as `room` has visits.
    fn losses(&self, id: u64, read: bool, room: &mut Room) -> Vec<Loss> {
        let mut lost = Lost {
            list: Vec::new(),
            known: &mut room.known,
            visits: &mut room.visits,
            zones: &room.zones,
        };
        if let Some(e) = self.find(id) {
            if is_tolerance(e) {
                self.tolerance_losses(id, e, read, &mut lost);
            } else if is_dimension(e) {
                self.dimension_losses(id, e, read, &mut lost);
            }
        }
        lost.list
    }

    /// [`Reader::losses`], as long as `room` for them is left in the read.
    pub(super) fn losses_within(&self, id: u64, read: bool, room: &mut Room) -> Vec<Loss> {
        let lost = self.losses(id, read, room);
        room.list(lost)
    }

    /// The datums of a part with the letters of one before them, as long as `room` for them is
    /// left in the read: those that are of the part, and those a feature, a size or a target of
    /// it establishes.
    pub(super) fn duplicate_letters(&self, room: &mut Room) -> Vec<Partial> {
        let mut found = BTreeSet::new();
        for (id, e) in self.all.iter() {
            if let Some(letters) = identification(e).filter(|s| !s.is_empty()) {
                found.insert((id, self.shape(id), letters));
            }
        }
        for (&shape, all) in self.bindings() {
            for (&letters, ids) in all {
                found.extend(ids.iter().map(|&id| (id, Some(shape), letters)));
            }
        }
        let mut first: BTreeMap<(Option<u64>, &str), u64> = BTreeMap::new();
        let mut said = BTreeSet::new();
        let mut out = Vec::new();
        for (id, shape, letters) in found {
            let first = *first.entry((shape, letters)).or_insert(id);
            if first != id && said.insert((id, first)) {
                let lost = room.list(vec![Loss::DuplicateDatumLetters {
                    letters: clip(letters),
                    first,
                }]);
                out.extend(lost.into_iter().map(|lost| Partial { entity: id, lost }));
            }
        }
        out
    }

    fn tolerance_losses(&self, id: u64, e: &Instance, read: bool, lost: &mut Lost) {
        let mut held = held_modifiers(e);
        held.retain(|m| read || m.material().is_some());
        for m in modifiers(e) {
            let ModifierWord { word, wrong_type } = ModifierWord::tolerance(m);
            if let Some(name) = wrong_type {
                lost.push(Loss::ModifierType {
                    datum: None,
                    word: clip(word),
                    supplied: clip(name),
                    value_mm: None,
                });
            } else if !held.contains(&ToleranceModifier::of(word)) {
                lost.push(Loss::Modifier(clip(word)));
            }
            if lost.full() {
                return;
            }
        }
        for r in e.records() {
            // A record's own attributes: all it has in a complex instance, in a simple one what
            // comes after the `inherited`.
            let own = |inherited: usize| {
                let first = if e.is_complex() { 0 } else { inherited };
                r.params.get(first..).unwrap_or(&[])
            };
            match r.name.as_str() {
                "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT" if read && self.per_unit(e).is_some() => {}
                "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE" if read && self.unequal(e).is_some() => {}
                "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE"
                    if read && self.upper_limit(e).is_some() => {}
                "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT" => {
                    let area = e.record("GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT");
                    lost.push(self.unit_basis(own(4).first(), area));
                }
                "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT" => {
                    // A complex instance's size is in the record above, which names both.
                    if !e.has("GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT") {
                        let size = own(4).first().filter(|_| !e.is_complex());
                        lost.push(self.unit_basis(size, Some(own(5))));
                    }
                }
                "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE" => {
                    lost.push(Loss::Disposition {
                        displacement_mm: self.length(own(4).first()),
                    });
                }
                "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE" => {
                    lost.push(Loss::MaximumTolerance {
                        value_mm: self.length(own(5).first()),
                    });
                }
                n if TOLERANCE_RECORDS.contains(&n) || ToleranceKind::of(n).is_some() => {}
                // A simple instance is skipped by this name.
                MODIFIED | GROUP if !e.is_complex() => {}
                n => lost.push(Loss::Entity(clip(n))),
            }
        }
        self.filter_losses(id, lost);
        self.datum_losses(members(Self::systems(e)), read, lost);
        self.zone_losses(id, read, lost);
        let toleranced = toleranced(e);
        if let Some(aspect) = toleranced {
            self.plane_losses(aspect, &[], lost);
        }
    }

    fn unit_basis(&self, size: Option<&Param>, area: Option<&[Param]>) -> Loss {
        Loss::UnitBasis {
            size_mm: self.length(size),
            area: area.map(|a| clip(a.first().and_then(Param::as_enum).unwrap_or(""))),
            second_mm: self.length(area.and_then(|a| a.get(1))),
        }
    }

    /// The filters stated of the tolerance `id`. No reference is followed past a filter's values,
    /// so one that leads back is only one that is no filter or no value.
    fn filter_losses(&self, id: u64, lost: &mut Lost) {
        for &specification in self.filters.get(&id).map_or(&[][..], Vec::as_slice) {
            let given = self.find(specification).and_then(|e| e.record(FILTRATION));
            let given = members(given.and_then(|p| p.get(1)));
            if !lost.visit(given.len().max(1)) {
                return;
            }
            // Without one the specification is said all the same.
            for k in 0..given.len().max(1) {
                let id = given.get(k).and_then(Param::as_ref_id);
                let read = id.and_then(|id| self.filter(id, lost.known));
                let filter = id.filter(|_| read.is_some());
                let (count, word) = read.map_or((0, String::new()), |f| (f.count, f.word.clone()));
                // Any number of specifications may name one filter.
                if !lost.visit(count) {
                    return;
                }
                let values = filter.map_or(&[][..], |id| self.filter_parameters(id, lost.known));
                let lengths_mm = values.iter().map(|p| p.mm()).collect();
                lost.push(Loss::Filter {
                    specification,
                    filter,
                    word,
                    lengths_mm,
                });
                if lost.full() {
                    return;
                }
            }
        }
    }

    /// The modifiers of the datum references of a frame or of its zone.
    fn datum_losses(&self, systems: &[Param], read: bool, lost: &mut Lost) {
        let entity = |r: &Param| self.find(r.as_ref_id()?);
        for system in systems.iter().filter_map(entity) {
            let Some(compartments) = compartments(system) else {
                continue;
            };
            if !lost.visit(compartments.len()) {
                return;
            }
            for c in compartments.iter().filter_map(entity) {
                self.reference_losses(c, read, lost);
                if let Some(Param::Typed { name, value }) = reference(c).first()
                    && name == "COMMON_DATUM_LIST"
                {
                    let elements = members(Some(&**value));
                    if !lost.visit(elements.len()) {
                        return;
                    }
                    for element in elements.iter().filter_map(entity) {
                        self.reference_losses(element, read, lost);
                    }
                }
                if lost.full() {
                    return;
                }
            }
        }
    }

    /// The modifiers of one datum reference compartment or element.
    fn reference_losses(&self, e: &Instance, read: bool, lost: &mut Lost) {
        let reference = reference(e);
        let modifiers = members(reference.get(1));
        if modifiers.is_empty() || !lost.visit(modifiers.len()) {
            return;
        }
        // A read compartment keeps its own modifiers even when its base is a list.
        // On a skip only a single datum's material modifier is accounted for elsewhere.
        let mut held = self.held_datum_modifiers(e);
        if !read {
            let datum = self.referred(e).is_some();
            held.retain(|m| datum && m.material().is_some());
        }
        let letters = reference
            .first()
            .and_then(Param::as_ref_id)
            .and_then(|d| self.datum_letters(d))
            .map_or_else(String::new, clip);
        for m in modifiers {
            if self.datum_modifier(m).is_some_and(|m| held.contains(&m)) {
                continue;
            }
            let (modifier, value_mm) = match self.valued_modifier(m) {
                Some(v) => (ModifierWord::valued(v), self.length(v.params().get(1))),
                None => (ModifierWord::datum(m), None),
            };
            let word = clip(modifier.word);
            lost.push(match modifier.wrong_type {
                Some(name) => Loss::ModifierType {
                    datum: Some(letters.clone()),
                    word,
                    supplied: clip(name),
                    value_mm,
                },
                None => Loss::DatumModifier {
                    letters: letters.clone(),
                    word,
                    value_mm,
                },
            });
            if lost.full() {
                return;
            }
        }
    }

    /// What the zones of the tolerance `id` say beyond what its record holds of the one it holds.
    fn zone_losses(&self, id: u64, read: bool, lost: &mut Lost) {
        let (held, shape) = (self.held_zone(id), self.zone(id));
        for &zone in self.zones.get(&id).map_or(&[][..], Vec::as_slice) {
            let is_held = read && held == Some(zone);
            let form = self.form(zone);
            let named = !read && matches!(form, Some(Zone::Named(_)));
            if form.as_ref() != Some(&shape) || named {
                lost.push(Loss::ZoneForm(clip(self.form_name(zone).unwrap_or(""))));
            }
            // A record that is read has the form; of one that is not, what its name says is said.
            let tapered = [
                Zone::NonUniform,
                Zone::BetweenNonEquidistantLines,
                Zone::BetweenNonEquidistantPlanes,
            ];
            if !read && form.is_some_and(|f| tapered.contains(&f)) {
                lost.push(Loss::NonUniformZone);
            }
            let records = self.find(zone).map_or(&[][..], Instance::records);
            let definitions = self.definitions.get(&zone).map_or(&[][..], Vec::as_slice);
            if !lost.visit(records.len() + definitions.len()) {
                return;
            }
            let directed = is_held && lost.zones.directed.contains(&id);
            if directed && let Some(system) = self.find(zone).and_then(zone_system) {
                self.datum_losses(core::slice::from_ref(system), true, lost);
            }
            for r in records {
                match r.name.as_str() {
                    "TOLERANCE_ZONE" | "SHAPE_ASPECT" => {}
                    "TOLERANCE_ZONE_WITH_DATUM"
                    | "DIRECTED_TOLERANCE_ZONE"
                    | "ORIENTED_TOLERANCE_ZONE"
                        if directed => {}
                    name => lost.push(Loss::Entity(clip(name))),
                }
            }
            let [projections, planes, runout] = if is_held {
                lost.zones.of(id, zone)
            } else {
                Default::default()
            };
            let non_uniform = is_held && self.non_uniform(zone);
            for &definition in definitions {
                let Some(d) = self.find(definition) else {
                    continue;
                };
                if !lost.visit(d.records().len()) {
                    return;
                }
                let inherited = d.record("TOLERANCE_ZONE_DEFINITION");
                let inherited = inherited.unwrap_or_else(|| d.params());
                if !members(inherited.get(1)).is_empty() {
                    lost.push(Loss::ZoneBoundaries { definition });
                }
                for r in d.records() {
                    match r.name.as_str() {
                        PROJECTED | PROJECTED_WITH_OFFSET => {
                            // A complex instance has the length in the first of the two.
                            let own = r.name == PROJECTED || !d.has(PROJECTED);
                            if own && !projections.contains(&definition) {
                                let length = projection_params(d).and_then(|p| p.get(1));
                                lost.push(Loss::ProjectedZone {
                                    definition,
                                    length_mm: self.length(length),
                                });
                            }
                            if r.name == PROJECTED_WITH_OFFSET
                                && (!projections.contains(&definition)
                                    || self.projection_offset(d).is_none())
                            {
                                lost.push(Loss::Entity(r.name.clone()));
                            }
                        }
                        "RUNOUT_ZONE_DEFINITION" if runout.contains(&definition) => {}
                        "NON_UNIFORM_ZONE_DEFINITION" if non_uniform => {}
                        "NON_UNIFORM_ZONE_DEFINITION" => lost.push(Loss::NonUniformZone),
                        // The kind of definition is in another record.
                        "TOLERANCE_ZONE_DEFINITION" if d.is_complex() => {}
                        name => lost.push(Loss::Entity(clip(name))),
                    }
                }
                if lost.full() {
                    return;
                }
            }
            self.plane_losses(zone, &planes, lost);
            if lost.full() {
                return;
            }
        }
    }

    /// The affected planes related to `aspect`, a zone or a toleranced feature, but those `held`.
    fn plane_losses(&self, aspect: u64, held: &[u64], lost: &mut Lost) {
        let planes = self.planes.get(&aspect).map_or(&[][..], Vec::as_slice);
        if !lost.visit(planes.len()) {
            return;
        }
        for &plane in planes {
            if !held.contains(&plane) {
                lost.push(Loss::AffectedPlane { aspect: plane });
            }
            if lost.full() {
                return;
            }
        }
    }

    /// What the dimension `id` says that its record has no field for, or all but its qualifier
    /// where it is not `read`.
    fn dimension_losses(&self, id: u64, e: &Instance, read: bool, lost: &mut Lost) {
        let angle = e.has("ANGULAR_SIZE") || e.has("ANGULAR_LOCATION");
        for r in e.records() {
            let n = r.name.as_str();
            let known = (ENTITIES.contains(&n) && ((read && !angle) || !WITH_PATH.contains(&n)))
                || COMPOSITES.contains(&n)
                || ["SHAPE_ASPECT", "SHAPE_ASPECT_RELATIONSHIP"].contains(&n);
            // A simple instance's one record is its kind, which is read or skipped by name.
            if e.is_complex() && !known {
                lost.push(Loss::Entity(clip(n)));
            }
        }
        let formats = self.deviation_formats(id);
        for (deviation, format) in self.deviation_measures(id).into_iter().zip(formats) {
            if let Some(deviation) = deviation {
                self.qualifier_losses(deviation, false, format, lost);
            }
        }
        let Some((value, rep)) = self.values.get(&id).and_then(|v| Some((v, self.find(*v)?)))
        else {
            return;
        };
        if !read && let Some(principle) = self.names.get(value).and_then(|n| Principle::of(n)) {
            lost.push(Loss::TolerancePrinciple(principle.name().to_owned()));
        }
        let items = members(representation(rep).get(1));
        let compounds = items.iter().filter_map(|i| self.find(i.as_ref_id()?));
        if !lost.visit(items.len()) || !lost.visit_each(compounds.map(|x| grouped(x).len())) {
            return;
        }
        self.note_losses(items, read, lost);
        let (mut nominal, mut lower, mut upper) = (None, Vec::new(), Vec::new());
        for item in items.iter().filter_map(Param::as_ref_id) {
            let Some(x) = self.find(item) else {
                continue;
            };
            if x.has("COMPOUND_REPRESENTATION_ITEM") {
                let entity = |m: &Param| self.find(m.as_ref_id()?);
                for m in grouped(x).iter().filter_map(entity) {
                    if note(m).is_none() {
                        lost.push(Loss::Entity(clip(m.name())));
                    }
                }
            } else if note(x).is_none() {
                match self.measure(item) {
                    Ok((v, "nominal value", angle)) => {
                        nominal = Some((v, angle));
                        self.qualifier_losses(item, read, self.format(item), lost);
                    }
                    Ok((v, "lower limit", angle)) => {
                        lower.push((v, angle));
                        self.qualifier_losses(item, false, self.format(item), lost);
                    }
                    Ok((v, "upper limit", angle)) => {
                        upper.push((v, angle));
                        self.qualifier_losses(item, false, self.format(item), lost);
                    }
                    _ => lost.push(Loss::Entity(clip(x.name()))),
                }
            }
            if lost.full() {
                return;
            }
        }
        let held = if read { self.range(items, angle) } else { None };
        let held = [
            held.and_then(|r| r.lower).map(|l| (l.value, angle)),
            held.and_then(|r| r.upper).map(|l| (l.value, angle)),
        ];
        self.range_losses(id, nominal, held, [&lower, &upper], lost);
    }

    /// The notes of a dimension that are neither its qualifier nor one of its modifiers: a
    /// second one of Table 7, one without words, one past those a record holds; one that is not
    /// `read` holds no modifier.
    fn note_losses(&self, items: &[Param], read: bool, lost: &mut Lost) {
        let held = self.qualifier(items);
        let modifiers = if read {
            self.modifiers(items)
        } else {
            Vec::new()
        };
        for note in self.noted(items) {
            let kept = match Qualifier::of(note) {
                Some(q) => held == Some(q),
                None => kept_text(note).is_some_and(|m| modifiers.contains(&m)),
            };
            if !kept {
                lost.push(Loss::DimensionNote(clip(note)));
            }
            if lost.full() {
                return;
            }
        }
    }

    /// The lower and the upper limits the dimension `id` states as values, each with whether it
    /// is a plane angle, that its record does not hold (`held`) and its deviations from `nominal`
    /// do not give: together where it states one of each at most, else each such value, whatever
    /// their order.
    fn range_losses(
        &self,
        id: u64,
        nominal: Option<(f64, bool)>,
        held: [Option<(f64, bool)>; 2],
        [lower, upper]: [&[(f64, bool)]; 2],
        lost: &mut Lost,
    ) {
        if lower.is_empty() && upper.is_empty() {
            return;
        }
        let (low, high) = match self.limits(id) {
            Ok(Some(FileLimits::Deviations { upper, lower })) => (Some(lower), Some(upper)),
            _ => (None, None),
        };
        let given = |(v, angle): (f64, bool), deviation: Option<(f64, bool)>| {
            nominal.zip(deviation).is_some_and(|(n, d)| {
                n.1 == angle && d.1 == angle && (v - (n.0 + d.0)).abs() <= ROUNDING
            })
        };
        let finite = |v: &(f64, bool)| Some(v.0).filter(|v| v.is_finite());
        let one_each = lower.len() <= 1 && upper.len() <= 1;
        let [held_low, held_high] = held;
        let lower: Vec<_> = lower.iter().filter(|&&v| Some(v) != held_low).collect();
        let upper: Vec<_> = upper.iter().filter(|&&v| Some(v) != held_high).collect();
        if one_each {
            if !lower.iter().all(|&&v| given(v, low)) || !upper.iter().all(|&&v| given(v, high)) {
                lost.push(Loss::ValueRange {
                    lower: lower.first().and_then(|v| finite(v)),
                    upper: upper.first().and_then(|v| finite(v)),
                });
            }
            return;
        }
        for v in lower.iter().filter(|&&&v| !given(v, low)) {
            lost.push(Loss::ValueRange {
                lower: finite(v),
                upper: None,
            });
        }
        for v in upper.iter().filter(|&&&v| !given(v, high)) {
            lost.push(Loss::ValueRange {
                lower: None,
                upper: finite(v),
            });
        }
    }

    /// The qualifiers of the measure `id` that the record does not hold: one that is not the
    /// `bound` a nominal value may have, a number format that is not the `format` held (one of
    /// another form or in a unit that is not known), and any other kind. How many significant
    /// digits it is shown with is no loss of the value.
    fn qualifier_losses(&self, id: u64, bound: bool, format: Option<Format>, lost: &mut Lost) {
        let bound = self.bound(id).filter(|_| bound);
        if !lost.visit(self.qualifier_count(id)) {
            return;
        }
        for q in self.qualifiers(id) {
            let text = q.params().first().and_then(Param::as_str).unwrap_or("");
            match q.name() {
                "TYPE_QUALIFIER" => {
                    if bound.is_none() || Bound::of(text) != bound {
                        lost.push(Loss::ValueQualifier(clip(text)));
                    }
                }
                "VALUE_FORMAT_TYPE_QUALIFIER" => {
                    let held = format.map(|f| Format { unit: None, ..f });
                    if held.is_none() || Format::of(text) != held {
                        lost.push(Loss::NumberFormat(clip(text)));
                    }
                }
                "PRECISION_QUALIFIER" => {}
                name => lost.push(Loss::Entity(clip(name))),
            }
            if lost.full() {
                return;
            }
        }
    }
}

/// A `TOLERANCE_ZONE`'s own attributes, its tolerances and its form, whether the zone is that or
/// a kind of it (`DIRECTED_TOLERANCE_ZONE`), simple or complex; none for any other entity.
pub(super) fn zone_params(e: &Instance) -> Option<&[Param]> {
    /// The tolerance zone and its kinds.
    const ZONES: [&str; 4] = [
        "TOLERANCE_ZONE",
        "TOLERANCE_ZONE_WITH_DATUM",
        "DIRECTED_TOLERANCE_ZONE",
        "ORIENTED_TOLERANCE_ZONE",
    ];
    if e.is_complex() {
        e.record("TOLERANCE_ZONE")
    } else if ZONES.contains(&e.name()) {
        // After the shape aspect's four.
        e.params().get(4..)
    } else {
        None
    }
}

/// The tolerance zone `e` defines something of (`PROJECTED_ZONE_DEFINITION`); none for any other
/// entity.
pub(super) fn defined_zone(e: &Instance) -> Option<u64> {
    let defines = |n: &str| {
        n.strip_suffix("_WITH_OFFSET")
            .unwrap_or(n)
            .ends_with("_ZONE_DEFINITION")
    };
    if !e.records().iter().any(|r| defines(&r.name)) {
        return None;
    }
    e.record("TOLERANCE_ZONE_DEFINITION")
        .unwrap_or_else(|| e.params())
        .first()?
        .as_ref_id()
}

/// The relationship that gives the direction the runout orientation `e` is measured from. Its
/// second feature is no component of the first, though a composite has every other one it relates
/// to for its own.
pub(crate) fn direction_relationship(e: &Instance) -> Option<u64> {
    let name = "RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION";
    e.has(name)
        .then(|| attributes(e, name, 1).first()?.as_ref_id())?
}

/// Whether a `SHAPE_ASPECT_RELATIONSHIP` of the attributes `p` relates a tolerance zone or a
/// toleranced feature to a plane it lies by (RP 4.1 §6.9.2.1): its description says so, or its
/// name.
pub(super) fn affected_plane(p: &[Param]) -> bool {
    p.iter().take(2).any(|x| {
        x.as_str()
            .is_some_and(|s| s.trim().eq_ignore_ascii_case("affected plane association"))
    })
}

/// `DRAUGHTING_CALLOUT` and its subtypes in the schemas of AP 203, 214 and 242.
const CALLOUTS: [&str; 17] = [
    "ANGULAR_DIMENSION",
    "CURVE_DIMENSION",
    "DATUM_FEATURE_CALLOUT",
    "DATUM_TARGET_CALLOUT",
    "DIAMETER_DIMENSION",
    "DIMENSION_CURVE_DIRECTED_CALLOUT",
    "DRAUGHTING_CALLOUT",
    "DRAUGHTING_ELEMENTS",
    "GEOMETRICAL_TOLERANCE_CALLOUT",
    "LEADER_DIRECTED_CALLOUT",
    "LEADER_DIRECTED_DIMENSION",
    "LINEAR_DIMENSION",
    "ORDINATE_DIMENSION",
    "PROJECTION_DIRECTED_CALLOUT",
    "RADIUS_DIMENSION",
    "STRUCTURED_DIMENSION_CALLOUT",
    "SURFACE_CONDITION_CALLOUT",
];

/// Whether `e` is a drawn callout, of any kind.
pub(super) fn is_callout(e: &Instance) -> bool {
    let mut names = e.records().iter().map(|r| r.name.as_str());
    names.any(|n| CALLOUTS.contains(&n))
}

/// The drawn callouts of the file, all in one entry.
pub(super) fn callouts(all: &InIdOrder<'_>) -> Option<Skipped> {
    let mut ids = all.iter().filter(|(_, e)| is_callout(e)).map(|(id, _)| id);
    let entity = ids.next()?;
    Some(Skipped {
        entity,
        why: Skip::Callouts(1 + ids.count()),
        lost: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::super::dimensions::LONG_FIT_BYTES;
    use super::super::read_by;
    use super::*;

    /// Many records share a value whose label may be long: reading the value takes the label
    /// from the file and no copy of it.
    #[test]
    fn the_label_of_a_value_is_the_files_own_text() {
        let file = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#1)\
REPRESENTATION_ITEM('projected length'));
ENDSEC;
END-ISO-10303-21;
";
        let ex = scx_p21::parse(file).unwrap().exchange;
        let text = ex.get(2).unwrap().record("REPRESENTATION_ITEM").unwrap()[0]
            .as_str()
            .unwrap();
        let (value, label, is_angle) = Reader::new(&ex).measure(2).unwrap();
        assert_eq!((value, label.len(), is_angle), (25.0, text.len(), false));
        assert_eq!(label.as_ptr(), text.as_ptr());
    }

    /// Many dimensions share a fit whose class may be long: comparing their limits takes the
    /// class from the file and no copy of it.
    #[test]
    fn the_class_of_a_fit_is_the_files_own_text() {
        let file = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=LIMITS_AND_FITS('H','hole','7','');
#2=PLUS_MINUS_TOLERANCE(#1,#3);
#3=DIMENSIONAL_SIZE(#4,'diameter');
#4=SHAPE_ASPECT('',$,$,.T.);
ENDSEC;
END-ISO-10303-21;
";
        let ex = scx_p21::parse(file).unwrap().exchange;
        let text = |k: usize| ex.get(1).unwrap().params()[k].as_str().unwrap();
        let Ok(Some(FileLimits::Fit { deviation, grade })) = Reader::new(&ex).limits(3) else {
            panic!("the fit is not read");
        };
        assert_eq!((deviation, grade), ("H", "7"));
        assert_eq!(deviation.as_ptr(), text(0).as_ptr());
        assert_eq!(grade.as_ptr(), text(2).as_ptr());
    }

    /// Each entity in a DATA section of its own, and every other tolerance in a unit of its own:
    /// a unit is looked up in the reader's one list and not section by section, the shared one the
    /// last sections define like the others. No look through the sections is needed: the reader
    /// has none to look through here, and reads the same.
    #[test]
    fn the_units_of_many_tolerances_are_found_in_the_one_list() {
        const N: u64 = 1000;
        let inch = |id: u64| {
            format!(
                "#{id}=CONVERSION_BASED_UNIT(*,'INCH',#{});#{}=LENGTH_MEASURE_WITH_UNIT(\
                 LENGTH_MEASURE(2.54),#1);",
                id + 1,
                id + 1
            )
        };
        let frame = |k: u64| {
            let id = 10 * k;
            let (unit, own) = if k.is_multiple_of(2) {
                (8, String::new())
            } else {
                (id + 2, inch(id + 2))
            };
            format!(
                "#{id}=FLATNESS_TOLERANCE('','',#{},#4);#{}=LENGTH_MEASURE_WITH_UNIT(\
                 LENGTH_MEASURE({k}.),#{unit});{own}",
                id + 1,
                id + 1
            )
        };
        let frames: String = (1..=N).map(frame).collect();
        let file = format!(
            "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'4;1');FILE_NAME('','',(''),(''),'','','');\
             FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;\n{frames}\
             #4=SHAPE_ASPECT('','',#7,.T.);#5=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#4,$,#6);\
             #6=ADVANCED_FACE('',(),$,.T.);#7=PRODUCT_DEFINITION_SHAPE('','',$);{}\
             #1=SI_UNIT(*,.CENTI.,.METRE.);ENDSEC;END-ISO-10303-21;",
            inch(8)
        );
        let ex = scx_p21::parse(&file.replace(";#", ";ENDSEC;DATA;#"))
            .unwrap()
            .exchange;
        assert_eq!(ex.sections.len() as u64, 3 * N + 7);
        let whole = super::super::read(&ex);
        assert_eq!((whole.parts.len(), whole.skipped.len()), (1, 0));
        let tolerances = &whole.parts[0].pmi.tolerances;
        assert_eq!(tolerances.len() as u64, N);
        for (k, t) in (1_u32..).zip(tolerances) {
            assert_eq!(t.value_mm, f64::from(k) * (2.54 * (1e-2 * 1000.0)), "{k}");
        }
        let none = scx_p21::Exchange::default();
        let reader = Reader {
            ex: &none,
            ..Reader::new(&ex)
        };
        assert_eq!(read_by(&reader, Room::new(ex.len())), whole);
    }

    /// Many references to one long list: the sum of their lengths is past what a `usize` holds.
    #[test]
    fn lengths_past_the_largest_count_are_too_many() {
        let zones = HeldZones::default();
        let mut visits = usize::MAX;
        let mut lost = Lost {
            list: Vec::new(),
            known: &mut Filters::default(),
            visits: &mut visits,
            zones: &zones,
        };
        let half = usize::MAX / 2 + 1;
        assert!(lost.visit_each([].into_iter()));
        assert!(!lost.visit_each([half; 4].into_iter()));
        assert_eq!(lost.list, [Loss::More]);
        assert_eq!(visits, usize::MAX - half);
    }

    /// A filter and its measures, which any number of others may name, are gone through once for
    /// the file: what was read is given again without the file.
    #[test]
    fn a_shared_filter_is_gone_through_once() {
        let ex = scx_p21::parse(
            "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 3 1 4 }'));ENDSEC;
DATA;
#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#63,#5));
#63=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),#5);
ENDSEC;END-ISO-10303-21;",
        );
        let ex = ex.unwrap().exchange;
        let mut known = Filters::default();
        let whole = Reader::new(&ex);
        assert_eq!(whole.filter(62, &mut known).unwrap().count, 2);
        let first = whole.filter_parameters(62, &mut known).to_vec();
        let lengths: Vec<_> = first.iter().map(|p| p.mm()).collect();
        assert_eq!(lengths, [Some(0.8), None]);
        assert!(whole.filter(63, &mut known).is_none());
        let none = scx_p21::Exchange::default();
        let nothing = Reader::new(&none);
        assert_eq!(nothing.filter(62, &mut known).unwrap().word, "GAUSSIAN");
        assert_eq!(nothing.filter_parameters(62, &mut known), first);
        let again = [63, 5].map(|id| nothing.filter_parameter(&Param::Ref(id), &mut known));
        assert_eq!(again.as_slice(), first);
    }

    /// Thousands of sizes, each first of one class that has a long grade in its first text, and then
    /// of the same or of deviations: the text is gone through once for the file, not for each.
    #[test]
    fn the_text_of_a_shared_class_is_gone_through_once() {
        const SIZES: usize = 2000;
        let class = format!("H{}", "7".repeat(19_999));
        let mut data = format!(
            "#1=PRODUCT_DEFINITION_SHAPE('','',$);
#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11),$);
#11=ADVANCED_FACE('',(),$,.T.);
#20=SHAPE_ASPECT('',$,#1,.T.);
#21=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#20,#10,#11);
#54=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.05),#5);
#55=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#5);
#56=TOLERANCE_VALUE(#54,#55);
#90=LIMITS_AND_FITS('{class}','hole','','');
"
        );
        for k in 1000..1000 + SIZES {
            let last = if k % 2 == 0 { 90 } else { 56 };
            data.extend([format!(
                "#{k}=DIMENSIONAL_SIZE(#20,'diameter');
#{}=PLUS_MINUS_TOLERANCE(#90,#{k});
#{}=PLUS_MINUS_TOLERANCE(#{last},#{k});
",
                k + 10_000,
                k + 20_000
            )]);
        }
        let file = format!(
            "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
{data}ENDSEC;
END-ISO-10303-21;
"
        );
        let ex = scx_p21::parse(&file).unwrap().exchange;
        let got = crate::pmi::read(&ex);
        let bytes = LONG_FIT_BYTES.load(core::sync::atomic::Ordering::Relaxed);
        assert_eq!(bytes, class.len());
        // Those of deviations are read, and of the others as many as there is room for.
        let read = got.parts[0].pmi.dimensions.len();
        assert!((SIZES / 2 + 1..SIZES).contains(&read), "{read}");
        assert_eq!(read + got.skipped.len(), SIZES);
    }

    /// The reader finds what [`Exchange::get`](scx_p21::Exchange::get) finds, in one DATA section
    /// and in several: the first definition of an id, and none of one that is not there.
    #[test]
    fn an_entity_is_found_as_the_exchange_finds_it() {
        let point = |id: u64, x: usize| format!("#{id}=CARTESIAN_POINT('',({x}.,0.,0.));");
        let sections: [&[&[u64]]; 3] = [&[], &[&[2, 5, 9]], &[&[5, 9], &[], &[2, 5], &[12, 9]]];
        for ids in sections {
            let section = |(k, ids): (usize, &&[u64])| {
                let points: Vec<_> = ids.iter().map(|&id| point(id, k)).collect();
                format!("DATA;\n{}\nENDSEC;\n", points.join("\n"))
            };
            let data: Vec<_> = ids.iter().enumerate().map(section).collect();
            let file = format!(
                "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
{}END-ISO-10303-21;
",
                data.concat()
            );
            let ex = scx_p21::parse(&file).unwrap().exchange;
            assert_eq!(ex.sections.len(), ids.len());
            let reader = Reader::new(&ex);
            for id in 0..14 {
                let (found, want) = (reader.find(id), ex.get(id));
                assert_eq!(found, want, "#{id} of {ids:?}");
                assert_eq!(want.is_some(), ids.iter().any(|s| s.contains(&id)));
            }
        }
    }
}
