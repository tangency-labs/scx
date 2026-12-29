// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The filters of a frame, in the order of the two lists in AP242 edition 4.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::Param;

use super::losses::{FILTRATION, Room, clip, members, word};
use super::{FrameIds, On, Reader, Tolerance};
use crate::nets::FileId;

/// What to write with a tolerance frame. When editing an imported requirement, set
/// [`Tolerance::filtration`] to [`Self::Filters`] with the
/// edited [`FrameIds::filters`]. This replaces even a specification supplied in kept nets.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum Filtration {
    /// A new requirement without filtration.
    #[default]
    None,
    /// [`on_bodies`](super::on_bodies) found specifications on this source frame. Its records
    /// can go back unchanged through [`nets`](crate::nets). The writer reports a loss
    /// if any of `specifications` is missing, and takes no other in their place: a net of another
    /// file, or of another frame, is left out and listed
    /// ([`NetCause::OtherFilter`](crate::write::NetCause::OtherFilter)).
    ///
    /// This is of the frame and not of its value. A tolerance whose value is edited, or one made
    /// as a copy, still asks for the same specifications: set [`Self::None`] for a requirement
    /// without them, or [`Self::Filters`] for others.
    FromFile {
        /// The file that the ids below are of ([`Read::file`](super::Read::file)): the same as
        /// [`Nets::file`](crate::nets::Nets::file) of the nets that have the records.
        file: FileId,
        /// The tolerance frame in the source file.
        entity: u64,
        /// The ids of every `GPS_FILTRATION_SPECIFICATION` of the frame, also of those whose
        /// filters a reader limit left out.
        specifications: BTreeSet<u64>,
    },
    /// The complete ordered list for this frame. An empty list explicitly removes
    /// filtration and reports the loss. An unread or truncated list cannot be written
    /// in part.
    Filters(Vec<GpsFilter>),
}

/// Keep just the source identities on the bound frame. Several filters can share
/// a specification. The caller may have supplied typed values before binding.
pub(super) fn mark_sources(frames: &mut [Tolerance<On>], ids: &[FrameIds], file: FileId) {
    let mut open: Vec<_> = frames.iter_mut().zip(ids).collect();
    while let Some((frame, source)) = open.pop() {
        if !source.filters.is_empty() && frame.filtration == Filtration::None {
            frame.filtration = Filtration::FromFile {
                file,
                entity: source.entity,
                specifications: source.filters.iter().map(|f| f.specification).collect(),
            };
        }
        open.extend(frame.lower.iter_mut().zip(&source.lower));
    }
}

/// One entry of a frame's filtration specification. The owning tolerance is
/// [`FrameIds::entity`](super::FrameIds::entity). A missing or unreadable list still
/// gives an entry, so it cannot mean the frame has no filter.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GpsFilter {
    /// The `GPS_FILTRATION_SPECIFICATION`, zero for a new specification.
    pub specification: u64,
    /// The reference as given, even where it does not lead to a `GPS_FILTER`.
    pub filter: Option<u64>,
    /// What filter the file names.
    pub kind: FilterKind,
    /// The measures in list order, including a place for each unread one.
    pub parameters: Vec<FilterParameter>,
    /// The reader had no room for this entry's measures or for the rest of the list.
    /// The reference and kind are still given. See [`FrameIds::filters_truncated`].
    pub truncated: bool,
}

impl GpsFilter {
    /// A new filter. Consecutive entries with the same `specification` go into one
    /// list. The writer assigns fresh references to the filter and its measures.
    #[must_use]
    pub const fn new(kind: FilterKind, parameters: Vec<FilterParameter>) -> Self {
        Self {
            specification: 0,
            filter: None,
            kind,
            parameters,
            truncated: false,
        }
    }
}

/// The choices of `GPS_FILTRATION_ENUMERATION` this reader recognises.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FilterKind {
    /// `GAUSSIAN`.
    Gaussian,
    /// `CUTOFF_LENGTH`.
    CutoffLength,
    /// An unsupported choice or broken record.
    Unread,
}

/// One measure of a filter. Its place alone gives it no further meaning.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FilterParameter {
    /// A length in the unit the measure names.
    Length(FilterLength),
    /// A broken or unsupported measure, with its reference where given.
    Unread(Option<u64>),
}

/// A length as stated and in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FilterLength {
    /// The `MEASURE_WITH_UNIT`.
    pub measure: u64,
    /// Its unit in the file.
    pub unit: u64,
    value: f64,
    mm_per_unit: f64,
}

// Both numbers are private and finite by construction.
impl Eq for FilterLength {}

impl FilterLength {
    /// A finite length in millimetres. New measures have no source ids (both are zero).
    #[must_use]
    pub fn from_mm(value: f64) -> Option<Self> {
        value.is_finite().then_some(Self {
            measure: 0,
            unit: 0,
            value,
            mm_per_unit: 1.0,
        })
    }

    /// The number in the file.
    #[must_use]
    pub const fn value(self) -> f64 {
        self.value
    }

    /// The size of one unit in millimetres.
    #[must_use]
    pub const fn mm_per_unit(self) -> f64 {
        self.mm_per_unit
    }

    /// The length in millimetres.
    #[must_use]
    pub fn mm(self) -> f64 {
        self.value * self.mm_per_unit
    }
}

impl FrameIds {
    /// Whether a reader limit left out filters or their measures on this frame.
    /// An unknown type or broken reference alone does not count as truncation.
    #[must_use]
    pub fn filters_truncated(&self) -> bool {
        self.filters.iter().any(|f| f.truncated)
    }
}

impl FilterKind {
    fn of(params: &[Param]) -> Self {
        let [Param::Typed { name, value }, Param::List(values)] = params else {
            return Self::Unread;
        };
        if name != "GPS_FILTRATION_ENUMERATION" || values.is_empty() {
            return Self::Unread;
        }
        match value.as_enum() {
            Some("GAUSSIAN") => Self::Gaussian,
            Some("CUTOFF_LENGTH") => Self::CutoffLength,
            _ => Self::Unread,
        }
    }
}

impl FilterParameter {
    /// Its length in millimetres, `None` where it is unread.
    pub(super) fn mm(self) -> Option<f64> {
        match self {
            Self::Length(l) => Some(l.mm()),
            Self::Unread(_) => None,
        }
    }
}

/// A `GPS_FILTER` by itself.
pub(super) struct Filter {
    kind: FilterKind,
    /// The name of its type, whether it is read or not.
    pub(super) word: String,
    /// How many measures its list has.
    pub(super) count: usize,
    /// Those, once a reader with room for `count` of them has asked.
    parameters: Option<Vec<FilterParameter>>,
}

/// The filters read so far and their measures, by entity. Any number of specifications may name
/// one filter, and any number of filters one measure: each is read once for the file.
#[derive(Default)]
pub(super) struct Filters {
    filters: BTreeMap<u64, Option<Filter>>,
    lengths: BTreeMap<u64, Option<FilterLength>>,
}

impl Reader<'_> {
    /// The `GPS_FILTER` `id`; `None` where it is something else or nothing. Its list is not gone
    /// through: one filter may name more measures than the read has room for.
    pub(super) fn filter<'k>(&self, id: u64, known: &'k mut Filters) -> Option<&'k Filter> {
        let read = || {
            let params = self.find(id)?.record("GPS_FILTER")?;
            Some(Filter {
                kind: FilterKind::of(params),
                word: clip(params.first().and_then(word).unwrap_or("")),
                count: members(params.get(1)).len(),
                parameters: None,
            })
        };
        known.filters.entry(id).or_insert_with(read).as_ref()
    }

    /// The measures of the `GPS_FILTER` `id`, none where it is no filter. Whoever asks has counted
    /// [`Filter::count`] of them against its room.
    pub(super) fn filter_parameters<'k>(
        &self,
        id: u64,
        known: &'k mut Filters,
    ) -> &'k [FilterParameter] {
        if self
            .filter(id, known)
            .is_some_and(|f| f.parameters.is_none())
        {
            let params = self.find(id).and_then(|e| e.record("GPS_FILTER"));
            let read = members(params.and_then(|p| p.get(1)))
                .iter()
                .map(|p| self.filter_parameter(p, known))
                .collect();
            if let Some(Some(f)) = known.filters.get_mut(&id) {
                f.parameters = Some(read);
            }
        }
        let filter = known.filters.get(&id).and_then(Option::as_ref);
        filter
            .and_then(|f| f.parameters.as_deref())
            .unwrap_or_default()
    }

    /// Each specification belongs to one target, but any number of them may name the
    /// same filter. Charge each occurrence and each copy of its measures separately.
    ///
    /// Every specification has an entry, also past the room: who writes the frame back has to know
    /// of each. These are no more than the file has specifications.
    pub(super) fn frame_filters(&self, frame: &mut FrameIds, room: &mut Room) {
        let Some(specifications) = self.filters.get(&frame.entity) else {
            return;
        };
        for &specification in specifications {
            let spec = self.find(specification).and_then(|e| e.record(FILTRATION));
            let list = spec.and_then(|p| p.get(1));
            let given = members(list);
            // An empty or broken specification still has a place of its own.
            for k in 0..given.len().max(1) {
                let filter = given.get(k).and_then(Param::as_ref_id);
                let read = filter.and_then(|id| self.filter(id, &mut room.known));
                let count = read.map_or(0, |f| f.count);
                let kind = read
                    .filter(|_| list.and_then(Param::as_list).is_some())
                    .map_or(FilterKind::Unread, |f| f.kind);
                let mut entry = GpsFilter {
                    specification,
                    filter,
                    kind,
                    parameters: Vec::new(),
                    truncated: true,
                };
                let Some(left) = room.filter_entries.checked_sub(1) else {
                    // Its first omitted reference stands for the rest of its list.
                    frame.filters.push(entry);
                    break;
                };
                room.filter_entries = left;
                if let Some(left) = room.filter_values.checked_sub(count) {
                    room.filter_values = left;
                    if let Some(id) = filter {
                        entry.parameters = self.filter_parameters(id, &mut room.known).to_vec();
                    }
                    entry.truncated = false;
                }
                frame.filters.push(entry);
            }
        }
    }

    pub(super) fn filter_parameter(&self, p: &Param, known: &mut Filters) -> FilterParameter {
        let id = p.as_ref_id();
        let length = |measure| {
            let (value, unit, mm_per_unit, angle) = self.quantity(measure).ok()?;
            (!angle).then_some(FilterLength {
                measure,
                unit,
                value,
                mm_per_unit,
            })
        };
        let length = id.and_then(|m| *known.lengths.entry(m).or_insert_with(|| length(m)));
        length.map_or(FilterParameter::Unread(id), FilterParameter::Length)
    }
}

#[cfg(test)]
mod tests {
    use super::super::losses::Loss;
    use super::*;

    /// #46 has a filter of `long` measures the file does not have, then one of one; #47 has one of
    /// its own.
    fn file(long: usize) -> scx_p21::Exchange {
        let missing: Vec<_> = (0..long).map(|k| format!("#{}", 1_000 + k)).collect();
        let text = format!(
            "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 3 1 4 }}'));ENDSEC;
DATA;
#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#46=FLATNESS_TOLERANCE('','',#63,#22);
#47=FLATNESS_TOLERANCE('','',#63,#22);
#61=GPS_FILTRATION_SPECIFICATION(#46,(#62));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),({}));
#63=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),#5);
#71=GPS_FILTRATION_SPECIFICATION(#46,(#72));
#72=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#63));
#81=GPS_FILTRATION_SPECIFICATION(#47,(#82));
#82=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#63));
ENDSEC;END-ISO-10303-21;",
            missing.join(",")
        );
        scx_p21::parse(&text).unwrap().exchange
    }

    fn frame(entity: u64) -> FrameIds {
        FrameIds {
            entity,
            ..FrameIds::default()
        }
    }

    /// Whether the measures of the filter `id` were gone through; `None` where it was not read.
    fn walked(room: &Room, id: u64) -> Option<bool> {
        let filter = room.known.filters.get(&id)?.as_ref()?;
        Some(filter.parameters.is_some())
    }

    fn measures(room: &Room) -> Vec<u64> {
        room.known.lengths.keys().copied().collect()
    }

    /// The first list that is read is longer than the room: neither the frame nor its losses go
    /// through it, whichever comes first, and the short one after it is read.
    #[test]
    fn a_list_past_the_room_is_told_by_its_length() {
        const LONG: usize = 20_000;
        let ex = file(LONG);
        let reader = Reader::new(&ex);
        let mut room = Room::new(ex.len());
        let values = room.filter_values;
        assert!(values < LONG && room.visits < LONG);

        let mut first = frame(46);
        reader.frame_filters(&mut first, &mut room);
        let [long, short] = first.filters.as_slice() else {
            panic!("{first:?}");
        };
        assert_eq!((long.filter, long.kind), (Some(62), FilterKind::Gaussian));
        assert!(long.truncated && long.parameters.is_empty());
        assert_eq!(short.filter, Some(72));
        assert_eq!(short.kind, FilterKind::CutoffLength);
        assert!(!short.truncated);
        assert_eq!(short.parameters[0].mm(), Some(0.8));
        assert_eq!(room.filter_values, values - 1);
        assert_eq!(reader.losses_within(46, true, &mut room), [Loss::More]);
        assert_eq!(
            (walked(&room, 62), walked(&room, 72)),
            (Some(false), Some(true))
        );
        assert_eq!(measures(&room), [63]);

        // The losses first.
        let mut room = Room::new(ex.len());
        assert_eq!(reader.losses_within(46, true, &mut room), [Loss::More]);
        assert_eq!((walked(&room, 62), walked(&room, 72)), (Some(false), None));
        assert!(measures(&room).is_empty());
        let mut again = frame(46);
        reader.frame_filters(&mut again, &mut room);
        assert_eq!(again, first);
        assert_eq!(measures(&room), [63]);

        // One that fits is gone through, by either.
        let ex = file(3);
        let reader = Reader::new(&ex);
        let mut room = Room::new(ex.len());
        assert_eq!(reader.losses_within(46, true, &mut room).len(), 2);
        assert_eq!(walked(&room, 62), Some(true));
        assert_eq!(measures(&room), [63, 1_000, 1_001, 1_002]);
    }

    /// With no room for an entry, the one that marks its frame has its reference and kind, and
    /// nothing of its list is read.
    #[test]
    fn a_filter_past_the_last_entry_is_marked_by_its_header() {
        let ex = file(1);
        let reader = Reader::new(&ex);
        let mut room = Room::new(ex.len());
        room.filter_entries = 0;
        let mut second = frame(47);
        reader.frame_filters(&mut second, &mut room);
        let [marker] = second.filters.as_slice() else {
            panic!("{second:?}");
        };
        assert_eq!((marker.specification, marker.filter), (81, Some(82)));
        assert_eq!(marker.kind, FilterKind::CutoffLength);
        assert!(marker.truncated && marker.parameters.is_empty());
        assert_eq!(walked(&room, 82), Some(false));
        assert!(measures(&room).is_empty());
    }

    /// With no room at all each specification of the frame is still said, once.
    #[test]
    fn every_specification_past_the_room_is_told() {
        let ex = file(1);
        let reader = Reader::new(&ex);
        for entries in 0..3 {
            let mut room = Room::new(ex.len());
            room.filter_entries = entries;
            let mut first = frame(46);
            reader.frame_filters(&mut first, &mut room);
            let told: Vec<_> = first.filters.iter().map(|f| f.specification).collect();
            assert_eq!(told, [61, 71]);
            let cut = first.filters.iter().filter(|f| f.truncated).count();
            assert_eq!(cut, 2 - entries);
        }
    }
}
