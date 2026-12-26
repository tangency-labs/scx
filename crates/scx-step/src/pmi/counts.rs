// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The semantic PMI counts of a part (CAx-IF recommended practice 4.1 §10.1.1, Table 22) and
//! those of its text notes (§7.4.3, Table 17), the writer's and the reader's. A part states them in one `pmi validation property` on its
//! `PRODUCT_DEFINITION_SHAPE`; [`stated`] reads what a file says and [`check`] compares each
//! figure with what [`read`](super::read) found for the part, so a record the reader lost, or a
//! count the file's writer made another way, shows. Nothing here fails or refuses: a mismatch
//! is a finding for the caller.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};
use scx_p21::product::representation_params;

use super::{Dimension, Note, NoteOn, Pmi, Read, Reader, Record, Tolerance};

/// The name every PMI validation property carries.
pub(super) const PROPERTY: &str = "pmi validation property";

/// One of the part-level counts of RP 4.1 Tables 22 and 17.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Count {
    /// `number of semantic pmi elements`: the datums, dimensions, geometric tolerances and datum
    /// targets together (a size on a datum feature counts once here and once in each of its
    /// own).
    Elements,
    /// `number of dimensional locations`: distances and angles.
    Locations,
    /// `number of dimensional sizes`.
    Sizes,
    /// `number of geometric tolerances`: every frame of a composite tolerance counts.
    Tolerances,
    /// `number of composite tolerances`: the `composite` relationships, one for each frame
    /// below another.
    CompositeTolerances,
    /// `number of datums`.
    Datums,
    /// `number of datum features`: the name older files give the datums' count (NIST's
    /// `ctc_01`, `stc_07`), the same figure here.
    DatumFeatures,
    /// `number of datum targets`: the placed and the explicit ones.
    DatumTargets,
    /// `number of semantic text notes`: all of the part's. A note is no PMI element
    /// ([`Self::Elements`], §10.1.1).
    Notes,
    /// `number of semantic text notes on part`.
    NotesOnPart,
    /// `number of semantic text notes on geometry`.
    NotesOnGeometry,
    /// `number of semantic text notes on PMI`.
    NotesOnPmi,
}

impl Count {
    /// Every count the writer states of a part with PMI, in the order it writes them.
    pub const WRITTEN: [Self; 7] = [
        Self::Elements,
        Self::Locations,
        Self::Sizes,
        Self::Tolerances,
        Self::CompositeTolerances,
        Self::Datums,
        Self::DatumTargets,
    ];

    /// The counts it states after those of a part with notes.
    pub const OF_NOTES: [Self; 4] = [
        Self::Notes,
        Self::NotesOnPart,
        Self::NotesOnGeometry,
        Self::NotesOnPmi,
    ];

    /// Its representation item's name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Elements => "number of semantic pmi elements",
            Self::Locations => "number of dimensional locations",
            Self::Sizes => "number of dimensional sizes",
            Self::Tolerances => "number of geometric tolerances",
            Self::CompositeTolerances => "number of composite tolerances",
            Self::Datums => "number of datums",
            Self::DatumFeatures => "number of datum features",
            Self::DatumTargets => "number of datum targets",
            Self::Notes => "number of semantic text notes",
            Self::NotesOnPart => "number of semantic text notes on part",
            Self::NotesOnGeometry => "number of semantic text notes on geometry",
            Self::NotesOnPmi => "number of semantic text notes on PMI",
        }
    }

    /// The one a representation item named `name` states.
    pub(crate) fn of(name: &str) -> Option<Self> {
        let mut all = [Self::DatumFeatures]
            .into_iter()
            .chain(Self::WRITTEN)
            .chain(Self::OF_NOTES);
        all.find(|c| c.name() == name)
    }
}

impl<I> Pmi<I> {
    /// Each count of `Count::WRITTEN` of these records.
    #[must_use]
    pub fn counts(&self) -> [(Count, u64); 7] {
        let dimensions: Vec<_> = self.dimensions.iter().collect();
        let general = self.overall.iter().chain(&self.unspecified);
        let tolerances: Vec<_> = self.tolerances.iter().chain(general).collect();
        of_records(
            self.datums.len(),
            &dimensions,
            &tolerances,
            self.targets.len(),
        )
    }

    /// Each count of `Count::OF_NOTES` of these records.
    #[must_use]
    pub fn note_counts(&self) -> [(Count, u64); 4] {
        of_notes(&self.notes)
    }
}

/// Each count of `Count::WRITTEN` of these records, `features` of them datum features and
/// `targets` datum targets.
pub(crate) fn of_records<I>(
    features: usize,
    dimensions: &[&Dimension<I>],
    tolerances: &[&Tolerance<I>],
    targets: usize,
) -> [(Count, u64); 7] {
    use super::Measured::{Angle, Distance};
    let n = |len: usize| u64::try_from(len).unwrap_or(u64::MAX);
    let frames: usize = tolerances.iter().map(|t| t.frames().len()).sum();
    let locations = dimensions
        .iter()
        .filter(|d| matches!(d.measured, Distance { .. } | Angle { .. }))
        .count();
    // A datum's letters are written once, whether from a datum feature or from a size.
    let datums = features + dimensions.iter().filter(|d| d.datum.is_some()).count();
    [
        (
            Count::Elements,
            n(features + dimensions.len() + frames + targets),
        ),
        (Count::Locations, n(locations)),
        (Count::Sizes, n(dimensions.len() - locations)),
        (Count::Tolerances, n(frames)),
        (Count::CompositeTolerances, n(frames - tolerances.len())),
        (Count::Datums, n(datums)),
        (Count::DatumTargets, n(targets)),
    ]
}

/// Each count of `Count::OF_NOTES` of `notes`.
pub(crate) fn of_notes<'n, I: 'n>(
    notes: impl IntoIterator<Item = &'n Note<I>>,
) -> [(Count, u64); 4] {
    let (mut part, mut geometry, mut pmi) = (0, 0, 0);
    for note in notes {
        match note.on {
            NoteOn::Part => part += 1,
            NoteOn::Items(_) => geometry += 1,
            NoteOn::Record(_) => pmi += 1,
        }
    }
    note_figures([part, geometry, pmi])
}

/// The figures of so many notes on the part, on geometry and on PMI.
const fn note_figures([part, geometry, pmi]: [u64; 3]) -> [(Count, u64); 4] {
    [
        (Count::Notes, part + geometry + pmi),
        (Count::NotesOnPart, part),
        (Count::NotesOnGeometry, geometry),
        (Count::NotesOnPmi, pmi),
    ]
}

/// One figure a file states for a part.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stated {
    /// The part: its `PRODUCT_DEFINITION_SHAPE` (entity id), as [`PartPmi::shape`](super::PartPmi).
    pub shape: u64,
    /// Which count.
    pub count: Count,
    /// The figure (the file writes it as a real, in an `INTEGER_REPRESENTATION_ITEM` or in a
    /// `VALUE_REPRESENTATION_ITEM`).
    pub value: u64,
}

/// Every count the file's PMI validation properties state, in file order of the properties and,
/// within one, of its items. A count a property gives twice is read twice; an item that is not
/// one of Table 22's, or not a whole non-negative number, is not read.
#[must_use]
pub fn stated(ex: &Exchange) -> Vec<Stated> {
    use crate::validation;

    let mut out = Vec::new();
    for (_, link) in ex.in_id_order().iter() {
        let Some(link) = link.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let (Some(property), Some(rep)) = (
            link.first().and_then(Param::as_ref_id),
            link.get(1).and_then(Param::as_ref_id),
        ) else {
            continue;
        };
        let Some(p) = ex
            .get(property)
            .and_then(|e| e.record("PROPERTY_DEFINITION"))
        else {
            continue;
        };
        let named = p
            .first()
            .and_then(Param::as_str)
            .is_some_and(|n| n.trim().eq_ignore_ascii_case(PROPERTY));
        let shape = p
            .get(2)
            .and_then(Param::as_ref_id)
            .filter(|&s| ex.get(s).is_some_and(|e| e.has("PRODUCT_DEFINITION_SHAPE")));
        let (true, Some(shape)) = (named, shape) else {
            continue;
        };
        let items = ex
            .get(rep)
            .and_then(representation_params)
            .and_then(|r| r.get(1))
            .and_then(Param::as_list)
            .unwrap_or(&[]);
        for item in items.iter().filter_map(Param::as_ref_id) {
            let Some(e) = ex.get(item) else { continue };
            if let (Some(count), Some(value)) =
                (Count::of(validation::item_name(e)), validation::count(e))
            {
                out.push(Stated {
                    shape,
                    count,
                    value,
                });
            }
        }
    }
    out
}

/// A stated count that is not the number of records read for its part.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mismatch {
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub shape: u64,
    /// Which count.
    pub count: Count,
    /// What the file states.
    pub stated: u64,
    /// What [`read`](super::read) found of it.
    pub read: u64,
    /// How many entities of the count's kind on the part [`read`](super::read) left out with
    /// a [`Skip`](super::Skip) ([`Count::Elements`]: of all three kinds); none for the two
    /// counts that are not read.
    pub skipped: u64,
}

impl Mismatch {
    /// Whether the file's figure is the records read plus the entities skipped: the reader lost
    /// none the file states; they are in [`Read::skipped`].
    #[must_use]
    pub const fn accounted(&self) -> bool {
        self.read + self.skipped == self.stated
    }
}

/// What [`read`](super::read) found of each count, and left out of it, by the part's shape.
pub(crate) struct Figures {
    /// Counted once, however many counts a file states of a part.
    records: BTreeMap<u64, [(Count, u64); 7]>,
    /// The notes on the part, on geometry and on PMI.
    notes: BTreeMap<u64, [u64; 3]>,
    skipped: BTreeMap<(u64, Count), u64>,
}

impl Figures {
    /// Those of `read`, which is [`read`](super::read) of `ex`.
    pub(crate) fn new(ex: &Exchange, read: &Read) -> Self {
        let reader = Reader::new(ex);
        let ids = read.parts.iter().flat_map(|p| {
            // No note is on a general tolerance, as the reader has it.
            let ids = p.ids.records().into_iter();
            let ids = ids.filter(|(_, r)| !matches!(r, Record::General(_)));
            ids.map(|(id, _)| (id, p.shape))
        });
        let places = reader.note_places(&ids.collect());
        let mut skipped: BTreeMap<(u64, Count), u64> = BTreeMap::new();
        let mut unread = BTreeSet::new();
        for s in &read.skipped {
            if let Some(&(shape, place)) = places.get(&s.entity) {
                // A note is no element.
                unread.insert(s.entity);
                for kind in [Count::Notes, place] {
                    *skipped.entry((shape, kind)).or_default() += 1;
                }
                continue;
            }
            let Some(e) = reader.find(s.entity) else {
                continue;
            };
            let Some((shape, kinds)) = reader.kinds_and_shape(s.entity, e) else {
                continue;
            };
            // A composite relationship is no element of its own: its frames are.
            let element = !kinds.contains(&Count::CompositeTolerances);
            for kind in kinds.iter().chain(element.then_some(&Count::Elements)) {
                *skipped.entry((shape, *kind)).or_default() += 1;
            }
        }
        let mut notes: BTreeMap<u64, [u64; 3]> = BTreeMap::new();
        for (_, (shape, place)) in places.iter().filter(|(id, _)| !unread.contains(id)) {
            let [part, geometry, pmi] = notes.entry(*shape).or_default();
            *match place {
                Count::NotesOnPart => part,
                Count::NotesOnGeometry => geometry,
                _ => pmi,
            } += 1;
        }
        let mut records = BTreeMap::new();
        for p in &read.parts {
            records.entry(p.shape).or_insert_with(|| p.pmi.counts());
        }
        Self {
            records,
            notes,
            skipped,
        }
    }

    /// How many of `count` were read of the part shape `#shape`: none of one with no record.
    pub(crate) fn of(&self, shape: u64, count: Count) -> u64 {
        let of = match count {
            Count::DatumFeatures => Count::Datums,
            count => count,
        };
        let records = self.records.get(&shape).into_iter().flatten();
        let notes = note_figures(self.notes.get(&shape).copied().unwrap_or_default());
        let mut all = records.chain(&notes);
        all.find(|f| f.0 == of).map_or(0, |f| f.1)
    }
}

/// Each stated count of `ex` that is not the number of `read`'s records of its part
/// (`read` is [`read`](super::read) of the same file); a part with no record has none read.
#[must_use]
pub fn check(ex: &Exchange, read: &Read) -> Vec<Mismatch> {
    let figures = Figures::new(ex, read);
    let mut out = Vec::new();
    for s in stated(ex) {
        let read_n = figures.of(s.shape, s.count);
        if read_n != s.value {
            let skipped = figures.skipped.get(&(s.shape, s.count));
            out.push(Mismatch {
                shape: s.shape,
                count: s.count,
                stated: s.value,
                read: read_n,
                skipped: skipped.copied().unwrap_or(0),
            });
        }
    }
    out
}

/// Whether a note on the record `e` that is not read is on its items: a datum feature's or a
/// datum target's, which are shape aspects.
fn is_feature(e: &Instance) -> bool {
    e.has("DATUM_FEATURE") || e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE")
}

impl Reader<'_> {
    /// Each note of the file by its property: its part's shape and where it is, as the count of
    /// RP 4.1 Table 17 says it, by the entity the file has it on. `records` are the records read,
    /// by entity, as the reader finds a note's. A shape aspect described `NOTE` was made for the
    /// note and is no feature of the part, so a note on it is on PMI, as NIST's `stc_08` counts.
    fn note_places(&self, records: &BTreeMap<u64, u64>) -> BTreeMap<u64, (u64, Count)> {
        let mut notes = self.gather_notes(BTreeMap::new());
        let mut place = |on: u64| {
            let e = self.find(on)?;
            if e.has("PRODUCT_DEFINITION_SHAPE") {
                return Some((on, Count::NotesOnPart));
            }
            if let Some(&shape) = notes.shapes.get(&on) {
                return Some((shape, Count::NotesOnPart));
            }
            if let Some(&shape) = records.get(&on) {
                return Some((shape, Count::NotesOnPmi));
            }
            // A record that was skipped: a note on it is skipped too, or is on its items.
            if let Some((shape, _)) = self.kinds_and_shape(on, e).filter(|_| !is_feature(e)) {
                return Some((shape, Count::NotesOnPmi));
            }
            let shape = self.shape(on)?;
            let described = self.aspect(on).and_then(|p| p.get(1)?.as_str());
            let its_own = described.is_some_and(|d| d.trim().eq_ignore_ascii_case("note"));
            let on_pmi = its_own || e.has("DATUM");
            if on_pmi {
                return Some((shape, Count::NotesOnPmi));
            }
            // An aspect without items is the whole part, as the reader has it.
            Some(match self.note_on(on, &mut notes) {
                Ok((_, NoteOn::Part)) => (shape, Count::NotesOnPart),
                _ => (shape, Count::NotesOnGeometry),
            })
        };
        let all = self.note_properties().into_iter();
        all.filter_map(|(id, on)| Some((id, place(on?)?))).collect()
    }

    /// The counts an entity the reader skips would have been in (but for [`Count::Elements`]),
    /// and its part's shape (0 where its references do not lead to one).
    fn kinds_and_shape(&self, id: u64, e: &Instance) -> Option<(u64, &'static [Count])> {
        const DATUM: &[Count] = &[Count::Datums, Count::DatumFeatures];
        const SIZE: &[Count] = &[Count::Sizes];
        // A size on a datum feature is both.
        const SIZE_DATUM: &[Count] = &[Count::Sizes, Count::Datums, Count::DatumFeatures];
        const LOCATION_DATUM: &[Count] = &[Count::Locations, Count::Datums, Count::DatumFeatures];
        let aspect_shape = |a: Option<u64>| {
            let part = a.filter(|a| self.is_part_shape(*a));
            part.or_else(|| self.shape(a?)).unwrap_or(0)
        };
        let at = |p: &[Param], k: usize| p.get(k).and_then(Param::as_ref_id);
        if e.has("PLACED_DATUM_TARGET_FEATURE") || e.has("DATUM_TARGET") {
            Some((aspect_shape(Some(id)), &[Count::DatumTargets]))
        } else if e.name() == "GEOMETRIC_TOLERANCE_RELATIONSHIP" {
            // Only a composite one is counted; the part is the upper frame's.
            let own = self.composites.binary_search_by_key(&id, |c| c.0).ok()?;
            let upper = self.composites.get(own)?.1;
            let gt = self.find(upper)?;
            let gt = gt
                .record("GEOMETRIC_TOLERANCE")
                .unwrap_or_else(|| gt.params());
            Some((aspect_shape(at(gt, 3)), &[Count::CompositeTolerances]))
        } else if e.has("DATUM_FEATURE") && !e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            Some((aspect_shape(Some(id)), DATUM))
        } else if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            Some((aspect_shape(Some(id)), SIZE_DATUM))
        } else if e.has("DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE") {
            // Simple: a complex one is the datum feature above, as it is read.
            Some((aspect_shape(Some(id)), LOCATION_DATUM))
        } else if e.has("DIMENSIONAL_SIZE")
            || e.has("ANGULAR_SIZE")
            || e.has("DIMENSIONAL_SIZE_WITH_PATH")
            || e.has("EXTERNALLY_DEFINED_DIMENSION_DEFINITION")
        {
            let p = e.record("DIMENSIONAL_SIZE").unwrap_or_else(|| e.params());
            Some((aspect_shape(at(p, 0)), SIZE))
        } else if e.has("DIMENSIONAL_LOCATION")
            || e.has("DIRECTED_DIMENSIONAL_LOCATION")
            || e.has("ANGULAR_LOCATION")
            || e.has("DIMENSIONAL_LOCATION_WITH_PATH")
            || e.has("DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT")
        {
            let p = super::losses::attributes(e, "SHAPE_ASPECT_RELATIONSHIP", 0);
            Some((aspect_shape(at(p, 2)), &[Count::Locations]))
        } else if super::losses::is_tolerance(e) {
            let gt = e
                .record("GEOMETRIC_TOLERANCE")
                .unwrap_or_else(|| e.params());
            Some((aspect_shape(at(gt, 3)), &[Count::Tolerances]))
        } else {
            None
        }
    }
}
