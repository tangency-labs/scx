// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The semantic PMI counts of a part (CAx-IF recommended practice 4.1 §10.1.1, Table 22), the
//! writer's and the reader's. A part states them in one `pmi validation property` on its
//! `PRODUCT_DEFINITION_SHAPE`; [`stated`] reads what a file says and [`check`] compares each
//! figure with what [`read`](super::read) found for the part, so a record the reader lost, or a
//! count the file's writer made another way, shows. Nothing here fails or refuses: a mismatch
//! is a finding for the caller.

use std::collections::BTreeMap;

use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};
use scx_p21::product::representation_params;

use super::{Pmi, Read, Reader, ToleranceKind};

/// The name every PMI validation property carries.
const PROPERTY: &str = "pmi validation property";

/// One of the part-level counts of RP 4.1 Table 22.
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
}

impl Count {
    /// Every count the writer states, in the order it writes them.
    pub const WRITTEN: [Self; 7] = [
        Self::Elements,
        Self::Locations,
        Self::Sizes,
        Self::Tolerances,
        Self::CompositeTolerances,
        Self::Datums,
        Self::DatumTargets,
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
        }
    }

    fn of(name: &str) -> Option<Self> {
        let all = [Self::DatumFeatures]
            .into_iter()
            .chain(Self::WRITTEN)
            .collect::<Vec<_>>();
        all.into_iter().find(|c| c.name() == name)
    }
}

impl<I> Pmi<I> {
    /// Each count of `Count::WRITTEN` of these records.
    #[must_use]
    pub fn counts(&self) -> [(Count, u64); 7] {
        use super::Measured::{Angle, Distance};
        let n = |len: usize| u64::try_from(len).unwrap_or(u64::MAX);
        let frames: usize = self.tolerances.iter().map(|t| t.frames().len()).sum();
        let locations = self
            .dimensions
            .iter()
            .filter(|d| matches!(d.measured, Distance { .. } | Angle { .. }))
            .count();
        // A datum's letters are written once, whether from a datum feature or from a size.
        let datums =
            self.datums.len() + self.dimensions.iter().filter(|d| d.datum.is_some()).count();
        [
            (
                Count::Elements,
                n(self.datums.len() + self.dimensions.len() + frames + self.targets.len()),
            ),
            (Count::Locations, n(locations)),
            (Count::Sizes, n(self.dimensions.len() - locations)),
            (Count::Tolerances, n(frames)),
            (
                Count::CompositeTolerances,
                n(frames - self.tolerances.len()),
            ),
            (Count::Datums, n(datums)),
            (Count::DatumTargets, n(self.targets.len())),
        ]
    }
}

/// One figure a file states for a part.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stated {
    /// The part: its `PRODUCT_DEFINITION_SHAPE` (entity id), as [`PartPmi::shape`](super::PartPmi).
    pub shape: u64,
    /// Which count.
    pub count: Count,
    /// The figure (the file writes it as a real).
    pub value: u64,
}

/// Every count the file's PMI validation properties state, in file order of the properties and,
/// within one, of its items. A count a property gives twice is read twice; an item that is not
/// one of Table 22's, or not a whole non-negative number, is not read.
#[must_use]
pub fn stated(ex: &Exchange) -> Vec<Stated> {
    let mut out = Vec::new();
    for (_, link) in ex.instances() {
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
            let Some(e) = ex
                .get(item)
                .and_then(|e| e.record("INTEGER_REPRESENTATION_ITEM"))
            else {
                continue;
            };
            let count = e.first().and_then(Param::as_str).and_then(Count::of);
            let value = e
                .get(1)
                .and_then(Param::as_f64)
                .filter(|v| *v >= 0.0 && v.fract() == 0.0 && *v <= f64::from(u32::MAX));
            if let (Some(count), Some(value)) = (count, value) {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                out.push(Stated {
                    shape,
                    count,
                    value: value as u64,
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

/// Each stated count of `ex` that is not the number of `read`'s records of its part
/// (`read` is [`read`](super::read) of the same file); a part with no record has none read.
#[must_use]
pub fn check(ex: &Exchange, read: &Read) -> Vec<Mismatch> {
    let reader = Reader::new(ex);
    let mut skipped: BTreeMap<(u64, Count), u64> = BTreeMap::new();
    for s in &read.skipped {
        let Some(e) = ex.get(s.entity) else { continue };
        let Some((shape, kinds)) = reader.kinds_and_shape(s.entity, e) else {
            continue;
        };
        // A composite relationship is no element of its own: its frames are.
        let element = !kinds.contains(&Count::CompositeTolerances);
        for kind in kinds.iter().chain(element.then_some(&Count::Elements)) {
            *skipped.entry((shape, *kind)).or_default() += 1;
        }
    }
    let empty = Pmi::<super::FileItem>::default();
    let mut out = Vec::new();
    for s in stated(ex) {
        let pmi = read
            .parts
            .iter()
            .find(|p| p.shape == s.shape)
            .map_or(&empty, |p| &p.pmi);
        let found = pmi.counts();
        let figure = match s.count {
            Count::DatumFeatures => found.iter().find(|c| c.0 == Count::Datums),
            c => found.iter().find(|f| f.0 == c),
        };
        let read_n = figure.map_or(0, |f| f.1);
        if read_n != s.value {
            out.push(Mismatch {
                shape: s.shape,
                count: s.count,
                stated: s.value,
                read: read_n,
                skipped: skipped.get(&(s.shape, s.count)).copied().unwrap_or(0),
            });
        }
    }
    out
}

impl Reader<'_> {
    /// The counts an entity the reader skips would have been in (but for [`Count::Elements`]),
    /// and its part's shape (0 where its references do not lead to one).
    fn kinds_and_shape(&self, id: u64, e: &Instance) -> Option<(u64, &'static [Count])> {
        const DATUM: &[Count] = &[Count::Datums, Count::DatumFeatures];
        const SIZE: &[Count] = &[Count::Sizes];
        // A size on a datum feature is both.
        const SIZE_DATUM: &[Count] = &[Count::Sizes, Count::Datums, Count::DatumFeatures];
        let aspect_shape = |a: Option<u64>| a.and_then(|a| self.shape(a)).unwrap_or(0);
        let at = |p: &[Param], k: usize| p.get(k).and_then(Param::as_ref_id);
        if e.has("PLACED_DATUM_TARGET_FEATURE") || e.has("DATUM_TARGET") {
            Some((aspect_shape(Some(id)), &[Count::DatumTargets]))
        } else if e.name() == "GEOMETRIC_TOLERANCE_RELATIONSHIP" {
            // Only a composite one is counted; the part is the upper frame's.
            let upper = self.composites.iter().find(|c| c.0 == id)?.1;
            let gt = self.ex.get(upper)?;
            let gt = gt
                .record("GEOMETRIC_TOLERANCE")
                .unwrap_or_else(|| gt.params());
            Some((aspect_shape(at(gt, 3)), &[Count::CompositeTolerances]))
        } else if e.has("DATUM_FEATURE") && !e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            Some((aspect_shape(Some(id)), DATUM))
        } else if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            Some((aspect_shape(Some(id)), SIZE_DATUM))
        } else if e.has("DIMENSIONAL_SIZE") {
            let p = e.record("DIMENSIONAL_SIZE").unwrap_or_else(|| e.params());
            Some((aspect_shape(at(p, 0)), SIZE))
        } else if e.has("DIMENSIONAL_LOCATION")
            || e.has("DIRECTED_DIMENSIONAL_LOCATION")
            || e.has("ANGULAR_LOCATION")
        {
            Some((aspect_shape(at(e.params(), 2)), &[Count::Locations]))
        } else if e
            .records()
            .iter()
            .any(|x| ToleranceKind::of(&x.name).is_some())
        {
            let gt = e
                .record("GEOMETRIC_TOLERANCE")
                .unwrap_or_else(|| e.params());
            Some((aspect_shape(at(gt, 3)), &[Count::Tolerances]))
        } else {
            None
        }
    }
}
