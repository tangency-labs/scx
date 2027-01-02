// Written for solidcorex. Apache-2.0.
//! A part's PMI as QIF's datums, datum reference frames and characteristics.
//!
//! Each dimension and each geometric tolerance is one characteristic: a definition (what is
//! allowed) and a nominal (on which features, with the target value, the name and the
//! designator). The number of a requirement is its nominal's.
//!
//! - **A dimension without a tolerance** is written `NonTolerance` `MEASURED`: the schema asks
//!   for a tolerance or this. A basic one has `DimensionType` `BASIC_OR_TED`, a reference one
//!   `REFERENCE_OR_AUXILIARY`.
//! - **Deviations** are the upper and lower tolerance (`DefinedAsLimit` false), not limits.
//! - **A distance** is one-dimensional, along the normal of a plane at one of its ends or square
//!   to two parallel axes, and three-dimensional otherwise.
//! - **A line profile** needs the normal of its plane, which only a circle or arc says.
//! - **A composite tolerance** of up to four frames of one kind on the same items is one
//!   characteristic with composite segments (position, profiles; symmetry up to three).
//! - **Datums** in a frame have no material modifier `NONE`, or `MAXIMUM` or `LEAST`; several of
//!   equal weight are one `CompoundDatum`. Frames that say the same are one.
//! - **A datum target** has a feature zone of its shape and place. A point or a line has its normal
//!   from the feature it lies on, so one on none is left out ([`Omission::Target`]).
//! - **The standard** is required (`FormalStandardId`); where the part names none, the document
//!   says `not stated`.
//!
//! - **A tolerance in inches** is not tighter than the one given ([`limits`]).
//!
//! - **How a number is shown** ([`scx_step::pmi::Formats`]) is not in the document: it changes no
//!   limit.
//!
//! Notes, surface requirements, general tolerances and tolerances of the part or faces without one
//! of their own are left out and named ([`Omission::Kind`]), and so is a dimension or a tolerance
//! that says more than is written of it ([`Omission::Unsaid`]).
//!
//! A record that QIF has no element for, or that is wrong in itself, is left out and named
//! ([`Omission`]), and so is what would say something else without it: a tolerance to a datum
//! that is not written, or that has fewer targets than it was given. A datum stays with the
//! targets it has left; with none left it goes, since the document would say that the whole
//! feature is the datum. The STEP writer has the same rule. Nothing of a record left out is in
//! the document: the records are made again without it.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_step::pmi::{
    Compartment, DatumRef, Dimension, Filtration, Item, Limits, Location, Material, Measured,
    NoteOn, On, Pmi, Qualifier, Record, Size, Standard, Target, TargetKind, TargetShape, Tolerance,
    ToleranceKind, Zone,
};

use super::document::{PERSISTENT_ID, decimal, vector};
use super::element::El;
use super::feature::{Fault, Features, Form, Made, direction, plane_of};
use super::geometry::{V3, along, point};
use super::model::{Ids, Model};
use super::xml::is_character;
use super::{LengthUnit, Mark, Omission, Requirements, limits};
use crate::error::{LostRequirement, QifError, RequirementCause, Unsaid};
use crate::uuid::Uuid;

/// The parts of the document the requirements are, `None` where there is nothing to say.
#[derive(Default)]
pub(super) struct Sections {
    pub standards: Option<El>,
    pub datums: Option<El>,
    pub targets: Option<El>,
    pub frames: Option<El>,
    pub features: Option<El>,
    pub zones: Option<El>,
    pub characteristics: Option<El>,
    /// The lists of the part that name them, in the schema's order.
    pub of_part: Vec<El>,
    pub numbers: Vec<(Record, u32)>,
    pub left_out: Vec<LostRequirement>,
}

/// A characteristic: its schema name, what its definition says, and what its nominal says
/// after the designator.
struct Characteristic {
    kind: &'static str,
    definition: Vec<El>,
    features: Option<El>,
    name: String,
    nominal: Vec<El>,
}

struct Work<'a, 'm> {
    ids: Ids,
    unit: LengthUnit,
    /// The letters of every datum given, one that is not written too.
    given: &'a BTreeSet<&'a str>,
    features: Features<'m>,
    /// Each datum's letters, its definition's number and its features.
    datums: BTreeMap<String, DatumOut>,
    letters: Vec<String>,
    frames: Vec<(&'a [Compartment], u32)>,
    /// Each frame's number by what it says.
    stated: BTreeMap<Vec<Vec<(&'a str, &'static str)>>, u32>,
    zones: Vec<(u32, El)>,
    targets: Vec<(u32, El)>,
    /// The letters and number of each target.
    labels: BTreeSet<(&'a str, &'a str)>,
    definitions: Vec<El>,
    nominals: Vec<(u32, El)>,
}

struct DatumOut {
    id: u32,
    features: Vec<u32>,
    targets: Vec<u32>,
    /// The identifiers of the records that state it, in their order, each once.
    uuids: Vec<Uuid>,
}

/// `all` as the document's sections; its items are entities of `model`.
///
/// # Errors
///
/// [`QifError::NoSuchRecord`] and [`QifError::MarkedTwice`] for a wrong list of marks,
/// [`QifError::Cancelled`] once `stop` is set.
pub(super) fn sections(
    model: &Model,
    ids: &mut Ids,
    all: &Requirements,
    unit: LengthUnit,
    stop: &Stop,
) -> Result<Sections, QifError> {
    let pmi = &all.pmi;
    let marks = marks(pmi, &all.marks)?;
    if pmi.is_empty() {
        return Ok(Sections::default());
    }
    let given: BTreeSet<&str> = pmi
        .datums
        .iter()
        .map(|d| d.letters.as_str())
        .chain(pmi.dimensions.iter().filter_map(|d| d.datum.as_deref()))
        .collect();
    let mut lost = Lost::default();
    let mut kind = |count: usize, record: fn(usize) -> Record| {
        lost.why
            .extend((0..count).map(|k| (record(k), Omission::Kind)));
    };
    kind(pmi.notes.len(), Record::Note);
    kind(pmi.general.len(), Record::General);
    kind(pmi.surfaces.len(), Record::Surface);
    kind(pmi.overall.len(), Record::Overall);
    kind(pmi.unspecified.len(), Record::Unspecified);
    // Once where everything is written, and once more for each time something is left out: what
    // a record left behind is thrown away with the whole.
    loop {
        let mut w = Work {
            ids: ids.clone(),
            unit,
            given: &given,
            features: Features::new(model),
            datums: BTreeMap::new(),
            letters: Vec::new(),
            frames: Vec::new(),
            stated: BTreeMap::new(),
            zones: Vec::new(),
            targets: Vec::new(),
            labels: BTreeSet::new(),
            definitions: Vec::new(),
            nominals: Vec::new(),
        };
        let before = lost.why.len();
        let numbers = w.records(pmi, &marks, &mut lost, stop)?;
        if lost.why.len() == before {
            *ids = w.ids.clone();
            let mut out = w.finish(pmi.standard.as_ref(), ids)?;
            out.numbers = numbers;
            out.left_out = lost
                .why
                .into_iter()
                .map(|(record, why)| LostRequirement {
                    record,
                    items: items(pmi, record),
                    why,
                })
                .collect();
            return Ok(out);
        }
        lost.take_along(pmi);
    }
}

/// The records left out.
#[derive(Default)]
struct Lost<'a> {
    why: BTreeMap<Record, Omission>,
    /// The letters of a datum that is not what it was given as, whatever other record states
    /// them too.
    datums: BTreeSet<&'a str>,
}

impl<'a> Lost<'a> {
    /// The records of `list` that are not left out.
    fn kept<'b, T>(
        &self,
        list: &'b [T],
        record: fn(usize) -> Record,
    ) -> impl Iterator<Item = (Record, &'b T)> {
        let all = list.iter().enumerate().map(move |(k, t)| (record(k), t));
        all.filter(|(r, _)| !self.why.contains_key(r))
    }

    /// Leaves out what would say something else without a record left out.
    fn take_along(&mut self, pmi: &'a Pmi<On>) {
        let stated: BTreeSet<&str> = self
            .kept(&pmi.datums, Record::Datum)
            .map(|(_, d)| d.letters.as_str())
            .chain(
                self.kept(&pmi.dimensions, Record::Dimension)
                    .filter_map(|(_, d)| d.datum.as_deref()),
            )
            .collect();
        let mut datums = self.datums.clone();
        // A size left out takes its datum along, unless another record states it on the same
        // feature.
        for (k, d) in pmi.dimensions.iter().enumerate() {
            if let Some(l) = d.datum.as_deref()
                && self.why.contains_key(&Record::Dimension(k))
                && !stated.contains(l)
            {
                datums.insert(l);
            }
        }
        let mut more = Vec::new();
        let (mut based, mut reduced) = (BTreeSet::new(), BTreeSet::new());
        for (k, t) in pmi.targets.iter().enumerate() {
            let r = Record::Target(k);
            let l = t.datum.as_str();
            let gone = self.why.contains_key(&r);
            if !gone && datums.contains(l) {
                more.push((r, Omission::Datum));
            }
            if gone || datums.contains(l) {
                reduced.insert(l);
            } else {
                based.insert(l);
            }
        }
        let bare: BTreeSet<&str> = reduced.difference(&based).copied().collect();
        for (r, d) in self.kept(&pmi.datums, Record::Datum) {
            if bare.contains(d.letters.as_str()) {
                more.push((r, Omission::NoTarget));
            }
        }
        for (r, d) in self.kept(&pmi.dimensions, Record::Dimension) {
            if d.datum.as_deref().is_some_and(|l| bare.contains(l)) {
                more.push((r, Omission::NoTarget));
            }
        }
        datums.extend(bare);
        for (r, t) in self.kept(&pmi.tolerances, Record::Tolerance) {
            let frames = t.frames();
            let named = |of: &BTreeSet<&str>| {
                let mut all = frames
                    .iter()
                    .flat_map(|t| t.datums.iter())
                    .flat_map(|c| &c.references);
                all.any(|d| of.contains(d.letters.as_str()))
            };
            if named(&datums) {
                more.push((r, Omission::Datum));
            } else if named(&reduced) {
                more.push((r, Omission::DatumTarget));
            }
        }
        self.datums = datums;
        self.why.extend(more);
    }
}

/// The items `record` is on.
fn items(pmi: &Pmi<On>, record: Record) -> Vec<On> {
    let of = match record {
        Record::Datum(k) => pmi.datums.get(k).map(|d| d.items.clone()),
        Record::Dimension(k) => pmi.dimensions.get(k).map(|d| match &d.measured {
            Measured::Size { items, .. } => items.clone(),
            Measured::Pattern { features, .. } => features.concat(),
            Measured::Distance { from, to, .. } | Measured::Angle { from, to } => {
                [from.as_slice(), to].concat()
            }
        }),
        Record::Tolerance(k) => pmi.tolerances.get(k).map(|t| t.items.clone()),
        Record::Target(k) => pmi.targets.get(k).map(|t| match &t.kind {
            TargetKind::Placed { on, .. } => on.clone(),
            TargetKind::Area(items) | TargetKind::Curve(items) => items.clone(),
        }),
        Record::Note(k) => pmi.notes.get(k).map(|n| match &n.on {
            // No note is on another.
            NoteOn::Part | NoteOn::Record(Record::Note(_)) => Vec::new(),
            NoteOn::Items(on) => on.clone(),
            NoteOn::Record(record) => items(pmi, *record),
        }),
        Record::General(_) => None,
        Record::Surface(k) => pmi.surfaces.get(k).map(|s| s.faces.clone()),
        Record::Overall(k) => pmi.overall.get(k).map(|t| t.items.clone()),
        Record::Unspecified(k) => pmi.unspecified.get(k).map(|t| t.items.clone()),
    };
    of.unwrap_or_default()
}

/// A record's list and place in it.
const fn place(r: Record) -> (u8, usize) {
    match r {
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

fn marks<'a>(
    pmi: &Pmi<On>,
    marks: &'a [Mark],
) -> Result<BTreeMap<(u8, usize), &'a Mark>, QifError> {
    let mut out = BTreeMap::new();
    for m in marks {
        let (list, k) = place(m.record);
        let count = match list {
            0 => pmi.datums.len(),
            1 => pmi.dimensions.len(),
            2 => pmi.tolerances.len(),
            3 => pmi.targets.len(),
            4 => pmi.notes.len(),
            5 => pmi.general.len(),
            6 => pmi.overall.len(),
            7 => pmi.unspecified.len(),
            _ => pmi.surfaces.len(),
        };
        if k >= count {
            return Err(QifError::NoSuchRecord { record: m.record });
        }
        if out.insert((list, k), m).is_some() {
            return Err(QifError::MarkedTwice { record: m.record });
        }
    }
    Ok(out)
}

/// A length above 0.
fn size(x: f64) -> Made<f64> {
    if x > 0.0 && x.is_finite() {
        Ok(x)
    } else {
        Err(RequirementCause::Value { value: x }.into())
    }
}

/// The direction `v` as a unit vector.
fn unit(v: V3) -> Made<V3> {
    let most = v.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
    // The greatest over itself first, so that no square overflows or vanishes. `max` passes
    // over a NaN, which the length then has.
    let v = v.map(|x| x / most);
    let l = super::geometry::distance(v, [0.0; 3]);
    if most > 0.0 && l.is_finite() {
        Ok(v.map(|x| x / l))
    } else {
        Err(RequirementCause::Direction.into())
    }
}

/// `x`, a tolerance value: finite and not below 0. A zero one at a material condition gives the
/// whole of the bonus.
fn limit(x: f64) -> Made<f64> {
    if x >= 0.0 && x.is_finite() {
        Ok(x)
    } else {
        Err(RequirementCause::Value { value: x }.into())
    }
}

fn finite(x: f64) -> Made<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(RequirementCause::Value { value: x }.into())
    }
}

/// Whether `letters` can be a `DatumLabel` (`xs:NMTOKEN`) that a reader gives back unchanged.
fn is_label(letters: &str) -> bool {
    !letters.is_empty() && letters.chars().all(is_name_character)
}

/// XML's `NameChar` (XML 1.0, fifth edition, §2.3).
const fn is_name_character(c: char) -> bool {
    matches!(c,
        '-' | '.' | '0'..='9' | ':' | 'A'..='Z' | '_' | 'a'..='z' | '\u{B7}'
        | '\u{C0}'..='\u{D6}' | '\u{D8}'..='\u{F6}' | '\u{F8}'..='\u{37D}'
        | '\u{37F}'..='\u{1FFF}' | '\u{200C}'..='\u{200D}' | '\u{203F}'..='\u{2040}'
        | '\u{2070}'..='\u{218F}' | '\u{2C00}'..='\u{2FEF}' | '\u{3001}'..='\u{D7FF}'
        | '\u{F900}'..='\u{FDCF}' | '\u{FDF0}'..='\u{FFFD}' | '\u{10000}'..='\u{EFFFF}')
}

/// Whether `deviation` and `grade` are an ISO 286-1 class: one or two letters of one case, grade
/// `01`, `0` or `1` to `18`.
pub(crate) fn is_fit(deviation: &str, grade: &str) -> bool {
    let graded = grade == "01"
        || grade
            .parse::<u8>()
            .is_ok_and(|g| g <= 18 && grade == g.to_string());
    let upper = deviation.chars().all(|c| c.is_ascii_uppercase());
    let lower = deviation.chars().all(|c| c.is_ascii_lowercase());
    (1..=2).contains(&deviation.len()) && (upper || lower) && graded
}

const fn material(m: Option<Material>) -> &'static str {
    match m {
        None => "NONE",
        Some(Material::Maximum) => "MAXIMUM",
        Some(Material::Least) => "LEAST",
    }
}

/// The attributes that hold `uuids`, `None` for none.
fn persistent<'u>(uuids: impl IntoIterator<Item = &'u Uuid>) -> Option<El> {
    let each = uuids.into_iter().map(|uuid| {
        El::new("AttributeQPId")
            .with("name", PERSISTENT_ID)
            .child(El::leaf("Value", uuid.as_str()))
    });
    El::list("Attributes", each.collect())
}

/// `text` as an `xs:token`, whose white space is single spaces between words.
fn token(text: &str) -> Made<String> {
    if let Some(character) = text.chars().find(|c| !is_character(*c)) {
        return Err(RequirementCause::Text { character }.into());
    }
    let words = text.split([' ', '\t', '\r', '\n']);
    let words: Vec<&str> = words.filter(|w| !w.is_empty()).collect();
    Ok(words.join(" "))
}

impl<'a> Work<'a, '_> {
    /// Makes every record of `pmi` that is not `lost`, and gives the numbers of those made. The
    /// others become lost.
    fn records(
        &mut self,
        pmi: &'a Pmi<On>,
        marks: &BTreeMap<(u8, usize), &Mark>,
        lost: &mut Lost<'a>,
        stop: &Stop,
    ) -> Result<Vec<(Record, u32)>, QifError> {
        let Pmi {
            standard: _,
            datums,
            dimensions,
            tolerances,
            targets,
            // No definition is made of a datum without a feature, so its targets and frames name
            // an unknown datum.
            on_targets: _,
            // Left out by name before the first record is made.
            notes: _,
            general: _,
            overall: _,
            unspecified: _,
            surfaces: _,
        } = pmi;
        let mark = |record: Record| marks.get(&place(record)).copied();
        let poll = || stop.check().map_err(|_| QifError::Cancelled);
        let mut out = Vec::new();
        let mut left: Vec<(Record, Omission)> = Vec::new();
        let mut keep = |r: Record, made: Made<u32>| match made {
            Ok(id) => {
                out.push((r, id));
                Ok(true)
            }
            Err(Fault::Omitted(why)) => {
                left.push((r, why));
                Ok(false)
            }
            Err(Fault::Document(e)) => Err(e),
        };
        let mut unsure = Vec::new();
        // Datums first: the frames name them.
        for (r, d) in lost.kept(datums, Record::Datum) {
            poll()?;
            let uuid = mark(r).and_then(|m| m.uuid.clone());
            if !keep(r, self.datum(&d.letters, &d.items, uuid))? {
                unsure.push(d.letters.as_str());
            }
        }
        // Why the datum of a size is not made, where it is not.
        let mut on_size = BTreeMap::new();
        for (r, d) in lost.kept(dimensions, Record::Dimension) {
            poll()?;
            if let (Some(letters), Measured::Size { items, .. }) = (&d.datum, &d.measured) {
                match self.datum(letters, items, None) {
                    Ok(_) => {}
                    Err(Fault::Omitted(why)) => {
                        unsure.push(letters.as_str());
                        on_size.insert(r, why);
                    }
                    Err(Fault::Document(e)) => return Err(e),
                }
            }
        }
        for (r, t) in lost.kept(targets, Record::Target) {
            poll()?;
            keep(r, self.target(t, mark(r)))?;
        }
        for (r, d) in lost.kept(dimensions, Record::Dimension) {
            poll()?;
            let made = match on_size.remove(&r) {
                Some(why) => Err(why.into()),
                None => self.dimension(d),
            };
            let made = made.and_then(|c| self.characteristic(c, mark(r)));
            keep(r, made)?;
        }
        for (r, t) in lost.kept(tolerances, Record::Tolerance) {
            poll()?;
            let made = self.tolerance(t);
            let made = made.and_then(|c| self.characteristic(c, mark(r)));
            keep(r, made)?;
        }
        lost.datums.extend(unsure);
        lost.why.extend(left);
        Ok(out)
    }

    /// The number of the datum `letters` on `items`. Several records may state one, and a
    /// dimension too: then on the same feature. It has the identifiers of all of them.
    fn datum(&mut self, letters: &str, items: &[On], uuid: Option<Uuid>) -> Made<u32> {
        if !is_label(letters) {
            return Err(RequirementCause::Letters.into());
        }
        let features = self.features.each(&mut self.ids, items)?;
        if let Some(d) = self.datums.get_mut(letters) {
            if d.features != features {
                return Err(RequirementCause::DatumTwice.into());
            }
            d.uuids.extend(uuid.filter(|u| !d.uuids.contains(u)));
            return Ok(d.id);
        }
        let id = self.ids.next()?;
        self.letters.push(letters.to_owned());
        self.datums.insert(
            letters.to_owned(),
            DatumOut {
                id,
                features,
                targets: Vec::new(),
                uuids: uuid.into_iter().collect(),
            },
        );
        Ok(id)
    }

    /// The number of the datum reference frame of `datums`, `None` for none.
    fn frame(&mut self, datums: &'a [Compartment]) -> Made<Option<El>> {
        if datums.is_empty() {
            return Ok(None);
        }
        if datums.len() > 3 {
            return Err(RequirementCause::TooManyDatums.into());
        }
        let mut said = Vec::with_capacity(datums.len());
        for c in datums {
            let mut each = BTreeSet::new();
            if c.references.is_empty() || !c.references.iter().all(|d| each.insert(&d.letters)) {
                return Err(RequirementCause::Compartment.into());
            }
            if !c.modifiers.is_empty() {
                return Err(Omission::Unsaid(Unsaid::DatumModifier).into());
            }
            for d in &c.references {
                let DatumRef {
                    letters: _,
                    modifiers,
                } = d;
                if modifiers.len() > usize::from(d.material().is_some()) {
                    return Err(Omission::Unsaid(Unsaid::DatumModifier).into());
                }
                if !self.given.contains(d.letters.as_str()) {
                    return Err(RequirementCause::UnknownDatum.into());
                }
                if !self.datums.contains_key(&d.letters) {
                    return Err(Omission::Datum.into());
                }
            }
            let each = c
                .references
                .iter()
                .map(|d| (d.letters.as_str(), material(d.material())));
            said.push(each.collect::<Vec<_>>());
        }
        let id = if let Some(id) = self.stated.get(&said) {
            *id
        } else {
            let id = self.ids.next()?;
            self.frames.push((datums, id));
            self.stated.insert(said, id);
            id
        };
        Ok(Some(El::number("DatumReferenceFrameId", id)))
    }

    fn dimension(&mut self, d: &Dimension<On>) -> Made<Characteristic> {
        let Dimension {
            measured: _,
            placements,
            path,
            value,
            bound,
            limits: _,
            range,
            // How the numbers are shown, no part of what is asked.
            formats: _,
            principle,
            qualifier: _,
            modifiers,
            datum: _,
        } = d;
        let more = [
            (placements.is_some(), Unsaid::Placements),
            (!path.is_empty(), Unsaid::Path),
            (bound.is_some(), Unsaid::Bound),
            (range.is_some(), Unsaid::Range),
            (principle.is_some(), Unsaid::Principle),
            (!modifiers.is_empty(), Unsaid::DimensionModifier),
        ];
        if let Some((_, what)) = more.into_iter().find(|m| m.0) {
            return Err(Omission::Unsaid(what).into());
        }
        let value = value.ok_or(Omission::Unsaid(Unsaid::NoValue))?;
        let on_diameter = matches!(
            d.measured,
            Measured::Size {
                size: Size::Diameter,
                ..
            } | Measured::Pattern {
                size: Size::Diameter,
                ..
            }
        );
        if matches!(d.limits, Some(Limits::Fit { .. })) && !on_diameter {
            return Err(Omission::Fit.into());
        }
        if d.limits.is_some() && d.qualifier == Some(Qualifier::Theoretical) {
            return Err(RequirementCause::BasicToleranced.into());
        }
        if d.datum.is_some() && !matches!(d.measured, Measured::Size { .. }) {
            return Err(RequirementCause::DatumNotOnASize.into());
        }
        let features = |ids: Vec<u32>| El::ids("FeatureNominalIds", &ids);
        let (kind, on, mut nominal) = match &d.measured {
            Measured::Size { size: s, items } => {
                size(value)?;
                let Some(kind) = size_kind(*s) else {
                    return Err(Omission::Size(*s).into());
                };
                let one = self.features.one(&mut self.ids, items)?;
                (kind, features(vec![one]), Vec::new())
            }
            Measured::Pattern {
                size: s,
                features: all,
            } => {
                size(value)?;
                let Some(kind) = size_kind(*s) else {
                    return Err(Omission::Size(*s).into());
                };
                let mut ids = Vec::new();
                for items in all {
                    ids.push(self.features.one(&mut self.ids, items)?);
                }
                if ids.is_empty() {
                    return Err(RequirementCause::NoItems.into());
                }
                (kind, features(ids), Vec::new())
            }
            Measured::Distance { location, from, to } => {
                size(value)?;
                let (from, to) = (&self.features.centres(from)?, &self.features.centres(to)?);
                let straight = match location {
                    Location::Linear => true,
                    // A feature's place is its centre or axis.
                    Location::Centre => self.is_round(from)? != self.is_round(to)?,
                    _ => false,
                };
                if !straight {
                    return Err(Omission::Location(*location).into());
                }
                let pair = self.pair(from, to)?;
                let along = self.along(from, to)?;
                let mode = if along.is_some() {
                    "ONEDIMENSIONAL"
                } else {
                    "THREEDIMENSIONAL"
                };
                let rest = [
                    Some(pair),
                    along.map(|v| El::leaf("AnalysisVector", vector(v))),
                    Some(El::leaf("AnalysisMode", mode)),
                ];
                (
                    "DistanceBetween",
                    None,
                    rest.into_iter().flatten().collect(),
                )
            }
            Measured::Angle { from, to } => {
                if value >= core::f64::consts::TAU {
                    return Err(RequirementCause::Value { value }.into());
                }
                size(value)?;
                let pair = self.pair(from, to)?;
                let mode = El::leaf("AnalysisMode", "THREEDIMENSIONAL");
                ("AngleBetween", None, vec![pair, mode])
            }
        };
        let kinds = d.qualifier.map(|q| {
            El::leaf(
                "DimensionType",
                match q {
                    Qualifier::Theoretical => "BASIC_OR_TED",
                    Qualifier::Auxiliary => "REFERENCE_OR_AUXILIARY",
                },
            )
        });
        // An angle is in radians in any document.
        let unit = match &d.measured {
            Measured::Angle { .. } => LengthUnit::Millimetre,
            _ => self.unit,
        };
        let mut target = limits::length(unit, value)?;
        let allowed = match &d.limits {
            None => El::leaf("NonTolerance", "MEASURED"),
            Some(Limits::Deviations { upper, lower }) => {
                let (upper, lower) = (finite(*upper)?, finite(*lower)?);
                if lower > upper {
                    return Err(RequirementCause::Limits { upper, lower }.into());
                }
                let (nominal, upper, lower) = limits::deviations(unit, value, upper, lower)
                    .ok_or(RequirementCause::Limits { upper, lower })?;
                target = nominal;
                El::new("Tolerance")
                    .child(El::leaf("MaxValue", decimal(upper)))
                    .child(El::leaf("MinValue", decimal(lower)))
                    .child(El::leaf("DefinedAsLimit", "false"))
            }
            Some(Limits::Fit { deviation, grade }) => {
                if !is_fit(deviation, grade) {
                    return Err(RequirementCause::Fit.into());
                }
                let hole = deviation.chars().all(char::is_uppercase);
                El::new("LimitsAndFitsSpecification")
                    .with("zoneVariance", if hole { "HOLE" } else { "SHAFT" })
                    .child(El::leaf("FormVariance", deviation.as_str()))
                    .child(El::leaf("Grade", grade.as_str()))
            }
        };
        nominal.insert(0, El::leaf("TargetValue", decimal(target)));
        Ok(Characteristic {
            kind,
            definition: kinds.into_iter().chain([allowed]).collect(),
            features: on,
            name: String::new(),
            nominal,
        })
    }

    fn pair(&mut self, from: &[On], to: &[On]) -> Made<El> {
        let a = self.features.one(&mut self.ids, from)?;
        let b = self.features.one(&mut self.ids, to)?;
        Ok(El::new("FeatureNominalPairs").with("n", "1").child(
            El::new("FeaturePair")
                .child(El::number("FirstFeature", a))
                .child(El::number("SecondFeature", b)),
        ))
    }

    fn forms(&self, items: &[On]) -> Made<Vec<Form>> {
        items.iter().map(|on| self.features.form(on)).collect()
    }

    fn along(&self, from: &[On], to: &[On]) -> Made<Option<V3>> {
        Ok(direction(&self.forms(from)?, &self.forms(to)?))
    }

    /// Whether `items` are of circular cross section, with a centre or axis for their place.
    fn is_round(&self, items: &[On]) -> Made<bool> {
        Ok(self.forms(items)?.iter().all(Form::is_round))
    }

    fn tolerance(&mut self, t: &'a Tolerance<On>) -> Made<Characteristic> {
        use ToleranceKind as K;
        let unit = self.unit;
        let value = |t: &Tolerance<On>| -> Made<El> {
            let value = t.value_mm;
            let zone = limits::zone(unit, limit(value)?);
            let zone = zone.ok_or(RequirementCause::Value { value })?;
            Ok(El::leaf("ToleranceValue", decimal(zone)))
        };
        // A frame below may have none: it holds the items to each other.
        if t.kind.needs_datums() && t.datums.is_empty() {
            return Err(RequirementCause::NeedsDatum.into());
        }
        let segments = chain(t)?;
        for s in std::iter::once(t).chain(segments.iter().copied()) {
            if let Some(why) = no_form(s) {
                return Err(why.into());
            }
        }
        let mut nominal = Vec::new();
        if t.kind == K::LineProfile {
            let forms = self.forms(&t.items)?;
            // The schema asks for the normal of the plane the profile is taken in.
            let Some(n) = plane_of(&forms) else {
                return Err(Omission::SectionPlane.into());
            };
            nominal.push(El::leaf("Vector", vector(n)));
        }
        let features = self.features.each(&mut self.ids, &t.items)?;
        let condition = El::leaf("MaterialCondition", material(t.material()));
        let v = value(t)?;
        let frame = self.frame(&t.datums)?;
        let mut composite = Vec::new();
        for (s, nth) in segments.iter().copied().zip(["Second", "Third", "Fourth"]) {
            let part = match t.kind {
                K::Position => "Position",
                K::Symmetry => "Symmetry",
                _ => "Profile",
            };
            let e = El::new(format!("{nth}CompositeSegment{part}Definition"))
                .maybe(self.frame(&s.datums)?)
                .child(value(s)?);
            composite.push(if t.kind == K::Position {
                e.child(El::leaf("MaterialCondition", material(s.material())))
                    .child(zone(s))
            } else {
                e
            });
        }
        let head = |rest: Vec<El>| -> Vec<El> {
            [Some(v), frame].into_iter().flatten().chain(rest).collect()
        };
        let (kind, definition) = match t.kind {
            K::Straightness => ("Straightness", head(vec![condition, zone(t)])),
            K::Flatness => ("Flatness", head(vec![condition])),
            K::Roundness => ("Circularity", head(Vec::new())),
            K::Cylindricity => ("Cylindricity", head(Vec::new())),
            // The segments come before the frame here.
            K::LineProfile | K::SurfaceProfile => (
                if t.kind == K::LineProfile {
                    "LineProfile"
                } else {
                    "SurfaceProfile"
                },
                std::iter::once(value(t)?)
                    .chain(composite)
                    .chain(self.frame(&t.datums)?)
                    .collect(),
            ),
            K::Parallelism => ("Parallelism", head(vec![condition, zone(t)])),
            K::Perpendicularity => ("Perpendicularity", head(vec![condition, zone(t)])),
            K::Angularity => ("Angularity", head(vec![condition, zone(t)])),
            K::Position => (
                "Position",
                head([condition, zone(t)].into_iter().chain(composite).collect()),
            ),
            K::Coaxiality => ("Coaxiality", head(vec![zone(t)])),
            K::Concentricity => ("Concentricity", head(vec![zone(t)])),
            K::Symmetry => ("Symmetry", head(composite)),
            K::CircularRunout => ("CircularRunout", head(Vec::new())),
            K::TotalRunout => ("TotalRunout", head(Vec::new())),
        };
        Ok(Characteristic {
            kind,
            definition,
            features: El::ids("FeatureNominalIds", &features),
            name: token(&t.name)?,
            nominal,
        })
    }

    /// Writes `c` and gives its nominal's number. A mark without a designator, which the schema
    /// asks for beside an identifier, gets the characteristic's place in the document.
    fn characteristic(&mut self, c: Characteristic, mark: Option<&Mark>) -> Made<u32> {
        let (d, n) = (self.ids.next()?, self.ids.next()?);
        self.definitions.push(
            El::new(format!("{}CharacteristicDefinition", c.kind))
                .id(d)
                .all(c.definition),
        );
        let own = mark.map(|m| token(&m.designator)).transpose()?;
        let designator = mark.zip(own).map(|(m, own)| {
            let text = if own.is_empty() {
                self.definitions.len().to_string()
            } else {
                own
            };
            El::new("CharacteristicDesignator")
                .child(El::leaf("Designator", text))
                .maybe(m.uuid.as_ref().map(|u| El::leaf("UUID", u.as_str())))
        });
        let name = (!c.name.is_empty()).then(|| El::leaf("Name", c.name));
        self.nominals.push((
            n,
            El::new(format!("{}CharacteristicNominal", c.kind))
                .id(n)
                .child(El::number("CharacteristicDefinitionId", d))
                .maybe(c.features)
                .maybe(name)
                .maybe(designator)
                .all(c.nominal),
        ));
        Ok(n)
    }

    /// Writes the datum target `t` and gives its number.
    fn target(&mut self, t: &'a Target<On>, mark: Option<&Mark>) -> Made<u32> {
        if !is_label(&t.datum) || !is_label(&t.id) {
            return Err(RequirementCause::Letters.into());
        }
        if !self.given.contains(t.datum.as_str()) {
            return Err(RequirementCause::UnknownDatum.into());
        }
        if !self.labels.insert((&t.datum, &t.id)) {
            return Err(RequirementCause::TargetTwice.into());
        }
        let (kind, on, shape, movable) = match &t.kind {
            TargetKind::Placed {
                shape,
                at,
                on,
                movable,
            } => {
                // Their normal is their feature's, and the document has no other place for it.
                if on.is_empty() && matches!(shape, TargetShape::Point | TargetShape::Line { .. }) {
                    return Err(Omission::Target.into());
                }
                let (kind, e) = placed(*shape, at, self.unit)?;
                if !e.is_finite() {
                    return Err(RequirementCause::Value {
                        value: f64::INFINITY,
                    }
                    .into());
                }
                (kind, on.clone(), vec![e], *movable)
            }
            TargetKind::Area(items) => {
                let mut ids = Vec::new();
                for on in items {
                    if !matches!(on.item, Item::Face(_)) {
                        return Err(Omission::Target.into());
                    }
                    ids.extend_from_slice(self.features.written(on)?);
                }
                let faces = El::ids("FaceIds", &ids).ok_or(RequirementCause::NoItems)?;
                ("AreaIrregular", items.clone(), vec![faces], None)
            }
            TargetKind::Curve(items) => {
                let [on] = items.as_slice() else {
                    return Err(Omission::Target.into());
                };
                if !matches!(on.item, Item::Edge(_)) {
                    return Err(Omission::Target.into());
                }
                let (kind, e) = match self.features.form(on)? {
                    Form::Line { ends } => ("CurveLine", line(ends)),
                    Form::Circle {
                        centre,
                        normal,
                        diameter,
                    } => ("CurveCircular", circle(centre, diameter, normal)),
                    _ => return Err(Omission::Target.into()),
                };
                let edges = El::ids("EdgeIds", self.features.written(on)?);
                (
                    kind,
                    Vec::new(),
                    edges.into_iter().chain([e]).collect(),
                    None,
                )
            }
        };
        let movable = movable.map(unit).transpose()?;
        let lies = if on.is_empty() {
            None
        } else {
            Some(self.features.one(&mut self.ids, &on)?)
        };
        let (z, id) = (self.ids.next()?, self.ids.next()?);
        let zone = El::new(format!("FeatureZone{kind}"))
            .id(z)
            .maybe(lies.map(|f| El::number("SurfaceFeatureNominalId", f)))
            .all(shape);
        self.zones.push((z, zone));
        let e = El::new("DatumTarget")
            .id(id)
            .maybe(persistent(mark.and_then(|m| m.uuid.as_ref())))
            .child(El::leaf("DatumTargetLabel", format!("{}{}", t.datum, t.id)))
            .maybe(lies.map(|f| El::number("FeatureNominalId", f)))
            .child(El::number("TargetZoneId", z))
            .maybe(movable.map(|v| {
                El::new("MovableDatumTarget")
                    .child(El::leaf("DatumTargetTranslationDirection", vector(v)))
            }));
        self.targets.push((id, e));
        self.datums
            .get_mut(&t.datum)
            .ok_or(Omission::Datum)?
            .targets
            .push(id);
        Ok(id)
    }

    fn finish(self, standard: Option<&Standard>, ids: &mut Ids) -> Result<Sections, QifError> {
        let mut out = Sections::default();
        let datum_ids: Vec<u32> = self
            .letters
            .iter()
            .filter_map(|l| self.datums.get(l).map(|d| d.id))
            .collect();
        let frame_ids: Vec<u32> = self.frames.iter().map(|f| f.1).collect();
        let numbers = |of: &[(u32, El)]| -> Vec<u32> { of.iter().map(|x| x.0).collect() };
        out.of_part = [
            El::ids("FeatureNominalIds", &self.features.ids),
            El::ids("FeatureZoneIds", &numbers(&self.zones)),
            El::ids("CharacteristicNominalIds", &numbers(&self.nominals)),
            El::ids("DatumDefinitionIds", &datum_ids),
            El::ids("DatumTargetDefinitionIds", &numbers(&self.targets)),
            El::ids("DatumReferenceFrameIds", &frame_ids),
        ]
        .into_iter()
        .flatten()
        .collect();
        if !self.nominals.is_empty() {
            let id = ids.next()?;
            out.standards = El::list("StandardsDefinitions", vec![standard_el(standard, id)]);
            out.characteristics = Some(
                El::new("Characteristics")
                    .child(El::number("FormalStandardId", id))
                    .maybe(El::list("CharacteristicDefinitions", self.definitions))
                    .maybe(El::list(
                        "CharacteristicNominals",
                        self.nominals.into_iter().map(|n| n.1).collect(),
                    )),
            );
        }
        let datums = &self.datums;
        out.datums = El::list(
            "DatumDefinitions",
            self.letters
                .iter()
                .filter_map(|l| {
                    let d = datums.get(l)?;
                    Some(
                        El::new("DatumDefinition")
                            .id(d.id)
                            .maybe(persistent(&d.uuids))
                            .child(El::leaf("DatumLabel", l.as_str()))
                            .maybe(El::ids("DatumTargetIds", &d.targets))
                            .maybe(El::ids("FeatureNominalIds", &d.features)),
                    )
                })
                .collect(),
        );
        out.frames = El::list(
            "DatumReferenceFrames",
            self.frames
                .iter()
                .map(|(datums, id)| frame_el(&self.datums, datums).id(*id))
                .collect(),
        );
        out.targets = El::list(
            "DatumTargetDefinitions",
            self.targets.into_iter().map(|t| t.1).collect(),
        );
        out.zones = El::list(
            "FeatureZones",
            self.zones.into_iter().map(|z| z.1).collect(),
        );
        if !self.features.nominals.is_empty() {
            out.features = Some(
                El::new("Features")
                    .maybe(El::list("FeatureDefinitions", self.features.definitions))
                    .maybe(El::list("FeatureNominals", self.features.nominals)),
            );
        }
        Ok(out)
    }
}

/// QIF's characteristic for a size, `None` where it has none.
const fn size_kind(s: Size) -> Option<&'static str> {
    match s {
        Size::CurveLength => Some("CurveLength"),
        Size::Diameter => Some("Diameter"),
        Size::SphericalDiameter => Some("SphericalDiameter"),
        Size::Radius => Some("Radius"),
        Size::SphericalRadius => Some("SphericalRadius"),
        Size::Thickness => Some("Thickness"),
        _ => None,
    }
}

/// The frames below `t`, each the one below the last, where they are the composite segments
/// QIF has for its kind.
fn chain(t: &Tolerance<On>) -> Result<Vec<&Tolerance<On>>, Omission> {
    let most = match t.kind {
        ToleranceKind::Position | ToleranceKind::LineProfile | ToleranceKind::SurfaceProfile => 3,
        ToleranceKind::Symmetry => 2,
        _ => 0,
    };
    let same = |a: &[On], b: &[On]| {
        let sorted = |x: &[On]| {
            let mut x = x.to_vec();
            x.sort_unstable();
            x
        };
        sorted(a) == sorted(b)
    };
    let mut out: Vec<&Tolerance<On>> = Vec::new();
    let mut at = t;
    while let Some(next) = at.lower.first() {
        let fits = at.lower.len() == 1
            && out.len() < most
            && next.kind == t.kind
            && same(&next.items, &t.items);
        if !fits {
            return Err(Omission::Composite);
        }
        out.push(next);
        at = next;
    }
    Ok(out)
}

/// What of one frame QIF's characteristic of its kind cannot say.
fn no_form(t: &Tolerance<On>) -> Option<Omission> {
    use ToleranceKind as K;
    // Every field by name, here and where the other records are read: one that is added to them
    // has to be written or left out by name before this compiles.
    let Tolerance {
        kind: _,
        name: _,
        value_mm: _,
        zone: _,
        zone_with_datum,
        non_uniform,
        projected,
        runout,
        affected_planes,
        modifiers,
        filtration,
        per_unit,
        unequal_mm,
        upper_limit_mm,
        datums: _,
        items: _,
        element_sizes,
        lower: _,
    } = t;
    let more = [
        (*non_uniform, Unsaid::NonUniformZone),
        (zone_with_datum.is_some(), Unsaid::ZoneDirection),
        (!projected.is_empty(), Unsaid::ProjectedZone),
        (!runout.is_empty(), Unsaid::RunoutZone),
        (!affected_planes.is_empty(), Unsaid::AffectedPlane),
        (
            modifiers.len() > usize::from(t.material().is_some()),
            Unsaid::ToleranceModifier,
        ),
        (*filtration != Filtration::None, Unsaid::Filtration),
        (per_unit.is_some(), Unsaid::PerUnit),
        (unequal_mm.is_some(), Unsaid::UnequalZone),
        (upper_limit_mm.is_some(), Unsaid::UpperLimit),
        (!element_sizes.is_empty(), Unsaid::Elements),
    ];
    if let Some((_, what)) = more.into_iter().find(|m| m.0) {
        return Some(Omission::Unsaid(what));
    }
    let material = matches!(
        t.kind,
        K::Straightness
            | K::Flatness
            | K::Parallelism
            | K::Perpendicularity
            | K::Angularity
            | K::Position
    );
    let round = matches!(
        t.kind,
        K::Straightness
            | K::Parallelism
            | K::Perpendicularity
            | K::Angularity
            | K::Position
            | K::Coaxiality
            | K::Concentricity
    );
    let ball = matches!(t.kind, K::Position | K::Concentricity);
    let zoneless = match t.zone {
        Zone::Width => false,
        Zone::Diameter => !round,
        Zone::SphericalDiameter => !ball,
        _ => true,
    };
    if t.material().is_some() && !material {
        Some(Omission::Material)
    } else if zoneless {
        Some(Omission::Zone)
    } else if t.kind == K::Straightness
        && t.zone == Zone::Width
        && t.items.iter().any(|on| matches!(on.item, Item::Centre(_)))
    {
        // Between two lines it is that of the surface's own lines, not of the axis.
        Some(Omission::Zone)
    } else if t.kind.takes_no_datums() && !t.datums.is_empty() {
        Some(Omission::Datums)
    } else {
        None
    }
}

/// The `ZoneShape` of a frame of a kind that has one.
fn zone(t: &Tolerance<On>) -> El {
    use ToleranceKind as K;
    let flat = matches!(t.kind, K::Parallelism | K::Perpendicularity | K::Angularity);
    El::new("ZoneShape").child(El::new(match t.zone {
        Zone::Diameter => "DiametricalZone",
        Zone::SphericalDiameter => "SphericalZone",
        Zone::Width if flat => "PlanarZone",
        // Any other is left out before ([`no_form`]).
        _ => "NonDiametricalZone",
    }))
}

fn frame_el(of: &BTreeMap<String, DatumOut>, datums: &[Compartment]) -> El {
    let simple = |d: &DatumRef| {
        El::new("SimpleDatum")
            .maybe(
                of.get(&d.letters)
                    .map(|o| El::number("DatumDefinitionId", o.id)),
            )
            .child(El::leaf("MaterialModifier", material(d.material())))
            .child(El::leaf("ReferencedComponent", "NOMINAL"))
    };
    let each = datums
        .iter()
        .zip(["PRIMARY", "SECONDARY", "TERTIARY"])
        .map(|(c, rank)| {
            let datum = match c.references.as_slice() {
                [one] => simple(one),
                all => El::new("CompoundDatum")
                    .with("n", all.len().to_string())
                    .all(all.iter().map(|d| {
                        // Equal weight: one place in the sequence.
                        El::new("Datum")
                            .child(simple(d))
                            .child(El::leaf("SequenceNumber", "1"))
                    })),
            };
            El::new("Datum")
                .child(datum)
                .child(El::new("Precedence").child(El::leaf("PrecedenceEnum", rank)))
        })
        .collect();
    El::new("DatumReferenceFrame").maybe(El::list("Datums", each))
}

fn standard_el(s: Option<&Standard>, id: u32) -> El {
    let e = El::new("Standard").id(id);
    let Some(s) = s else {
        return e
            .child(
                El::new("Organization").child(El::leaf("OtherStandardsOrganization", "not stated")),
            )
            .child(El::leaf("Designator", "not stated"));
    };
    let product = s.product();
    // One of another body is in its own words.
    let organization = match ["ASME", "ISO"].into_iter().find(|o| product.starts_with(o)) {
        Some(known) => El::leaf("StandardsOrganizationEnum", known),
        None => El::leaf("OtherStandardsOrganization", product),
    };
    e.child(El::new("Organization").child(organization))
        .child(El::leaf("Designator", s.edition().unwrap_or(product)))
}

fn line(ends: [V3; 2]) -> El {
    let [a, b] = ends;
    El::new("Line")
        .child(El::point("StartPoint", a))
        .child(El::point("EndPoint", b))
}

fn circle(centre: V3, diameter: f64, normal: V3) -> El {
    El::new("Circle")
        .child(El::point("CenterPoint", centre))
        .child(El::length("Diameter", diameter))
        .child(El::leaf("Normal", vector(normal)))
}

/// The kind of the feature zone of a placed target, and its shape, for a document in `unit`.
fn placed(shape: TargetShape, at: &Frame, unit: LengthUnit) -> Made<(&'static str, El)> {
    let size = |x: f64| -> Made<f64> {
        let x = size(x)?;
        limits::length(unit, x)?;
        Ok(x)
    };
    let o = point(at.origin());
    let arr = |v: scx_num::vector3d::UnitVec3| [v.x, v.y, v.z];
    let (x, z) = (arr(at.x()), arr(at.z()));
    let y = super::geometry::cross(z, x);
    Ok(match shape {
        TargetShape::Point => ("Point", El::point("Point", o)),
        TargetShape::Line { length } => {
            let h = 0.5 * size(length)?;
            let ends = [along(o, x, -h), along(o, x, h)];
            // Its length is only in its ends, whose numbers may be the same.
            let [a, b] = ends.map(|p| p.map(|x| unit.of_mm(x)));
            if a == b {
                return Err(Omission::TooSmall { value: length }.into());
            }
            ("CurveLine", line(ends))
        }
        TargetShape::Circle { diameter } => ("AreaCircular", circle(o, size(diameter)?, z)),
        TargetShape::CircularCurve { diameter } => ("CurveCircular", circle(o, size(diameter)?, z)),
        TargetShape::Rectangle { length, width } => {
            let (l, w) = (size(length)?, size(width)?);
            let corner = along(along(o, x, -0.5 * l), y, -0.5 * w);
            (
                "AreaRectangular",
                El::new("Rectangle")
                    .child(El::length("Length", l))
                    .child(El::point("CornerPoint", corner))
                    .child(El::length("Width", w))
                    .child(El::leaf("WidthDirection", vector(y)))
                    .child(El::leaf("LengthDirection", vector(x))),
            )
        }
    })
}
