// Written for solidcorex (docs/research/100-step-pmi.md, slice 20); the reading of what is
// measured moved from `pmi.rs`. Apache-2.0.
//! Reading a dimension: what it measures, and what its `SHAPE_DIMENSION_REPRESENTATION` and its
//! `PLUS_MINUS_TOLERANCE` say of its value (RP 4.1 §5.1 to §5.4). What the record has no field
//! for is a [`Loss`](super::Loss).

use super::losses::{MAX_TEXT, Room, attributes, members, representation};
use super::{
    AngleSide, Bound, Dimension, DimensionModifier, FileItem, FileLimits, Format, Formats, Limit,
    Limits, Location, Measured, Placements, Principle, Qualifier, Range, Reader, Size, Skip, Unit,
    Why,
};
use std::collections::BTreeMap;

use scx_p21::exchange::{Instance, Param};
use scx_p21::units::unit_factor;

use crate::units::scaled;

/// The entities that are dimensions, simple or as a record of a complex instance.
pub(super) const ENTITIES: [&str; 8] = [
    "DIMENSIONAL_SIZE",
    "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
    "DIMENSIONAL_SIZE_WITH_PATH",
    "ANGULAR_SIZE",
    "DIMENSIONAL_LOCATION",
    "DIRECTED_DIMENSIONAL_LOCATION",
    "DIMENSIONAL_LOCATION_WITH_PATH",
    "ANGULAR_LOCATION",
];

/// The most notes of one dimension, and qualifiers of one value, that are looked at for its
/// record: more than Tables 6 to 8 have. Dimensions share both, so without a bound a file could ask for the product
/// of two of its counts.
pub(crate) const MAX_NOTES: usize = 64;

/// The text of a `DESCRIPTIVE_REPRESENTATION_ITEM`; none for any other item.
pub(super) fn note(item: &Instance) -> Option<&str> {
    let kind = "DESCRIPTIVE_REPRESENTATION_ITEM";
    let text = || attributes(item, kind, 1).first()?.as_str();
    item.has(kind).then(|| text().unwrap_or(""))
}

/// The name of a representation item.
pub(super) fn label(item: &Instance) -> &str {
    item.record("REPRESENTATION_ITEM")
        .or_else(|| item.record("MEASURE_REPRESENTATION_ITEM"))
        .and_then(|p| p.first())
        .and_then(Param::as_str)
        .unwrap_or("")
}

/// What a value representation says of the dimension it is of.
#[derive(Clone, Default)]
struct HeldValue {
    nominal: Option<f64>,
    bound: Option<Bound>,
    format: Option<Format>,
    range: Option<Range>,
    principle: Option<Principle>,
    qualifier: Option<Qualifier>,
    modifiers: Vec<DimensionModifier>,
}

/// The value representations read so far, each once as an angle or a length: any number of
/// dimensions may be of one.
#[derive(Default)]
pub(super) struct HeldValues(BTreeMap<(u64, bool), Why<HeldValue>>);

impl<'a> Reader<'a> {
    /// The dimension `id`, with the part's shape before it and the `DATUM` of its letters after.
    pub(super) fn dimension(
        &self,
        id: u64,
        e: &Instance,
        room: &mut Room,
    ) -> Why<(u64, Dimension<FileItem>, Option<u64>)> {
        let mut placements = None;
        let (shape, measured) = if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            // Simple: the shape aspect's four, then `applies_to` and the size's name.
            let (name, shape) = if e.is_complex() {
                (
                    e.record("DIMENSIONAL_SIZE").and_then(|p| p.get(1)),
                    e.record("SHAPE_ASPECT").and_then(|p| p.get(2)),
                )
            } else {
                (e.params().get(5), e.params().get(2))
            };
            let shape = shape.and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
            let size = Self::size_of(e, name)?;
            let items = self.items(id, room)?;
            (shape, Measured::Size { size, items })
        } else if [
            "DIMENSIONAL_SIZE",
            "DIMENSIONAL_SIZE_WITH_PATH",
            "ANGULAR_SIZE",
        ]
        .iter()
        .any(|n| e.has(n))
        {
            let p = e.record("DIMENSIONAL_SIZE").unwrap_or_else(|| e.params());
            let size = Self::size_of(e, p.get(1))?;
            let aspect = p.first().and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
            self.sized(size, aspect, room)?
        } else {
            let (shape, measured, placed) = self.located(e, room)?;
            placements = placed;
            (shape, measured)
        };
        let (mut datum, mut datum_entity) = (None, None);
        if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            let (letters, entity) = self.letters(id).ok_or(Skip::NoLetters)?;
            (datum, datum_entity) = (Some(letters), Some(entity));
        }
        let angle = measured.is_angle();
        let mut path = Vec::new();
        for (name, inherited) in [
            ("DIMENSIONAL_SIZE_WITH_PATH", 2),
            ("DIMENSIONAL_LOCATION_WITH_PATH", 4),
        ] {
            // No angle is measured along one: it stays a loss.
            if e.has(name) && !angle {
                let aspect = attributes(e, name, inherited)
                    .first()
                    .and_then(Param::as_ref_id);
                let aspect = aspect.ok_or(Skip::Broken)?;
                let part = self.path_part(aspect, shape, placements.as_ref())?;
                path = self.items_on_part(part, aspect, room)?;
            }
        }
        let value = match self.values.get(&id) {
            Some(&rep) => self.value_of(rep, angle, room)?,
            None => HeldValue::default(),
        };
        let limits = self.limits(id)?;
        if let Some(FileLimits::Deviations { upper, lower }) = &limits
            && (upper.1 != angle || lower.1 != angle)
        {
            return Err(Skip::NoValue);
        }
        // Any number of dimensions may be of one class with long texts, which each has as its own.
        if let Some(FileLimits::Fit { deviation, grade }) = &limits {
            let long = (deviation.len() + grade.len()) / MAX_TEXT;
            room.notes = left_after(room.notes, long)?;
        }
        let [lower, upper] = self.deviation_formats(id);
        Ok((
            shape,
            Dimension {
                measured,
                placements,
                path,
                value: value.nominal,
                bound: value.bound,
                limits: limits.map(Limits::from),
                range: value.range,
                formats: Formats {
                    value: value.format,
                    upper,
                    lower,
                },
                principle: value.principle,
                qualifier: value.qualifier,
                modifiers: value.modifiers,
                datum,
            },
            datum_entity,
        ))
    }

    /// [`Reader::held_value`], read once however many dimensions are of `rep`. Each has its notes
    /// as its own, and values may share compounds of them, so all come out of the read's `room`.
    fn value_of(&self, rep: u64, angle: bool, room: &mut Room) -> Why<HeldValue> {
        if let Some(held) = room.values.0.get(&(rep, angle)) {
            let held = held.as_ref().map_err(Clone::clone)?;
            room.notes = left_after(room.notes, held.modifiers.len())?;
            return Ok(held.clone());
        }
        // Twice: what is kept, and this dimension's own.
        let held = self.held_value(rep, angle).and_then(|held| {
            room.notes = left_after(room.notes, 2 * held.modifiers.len())?;
            Ok(held)
        });
        room.values.0.insert((rep, angle), held.clone());
        held
    }

    /// What the `SHAPE_DIMENSION_REPRESENTATION` `rep` says, of an angle or a length as asked.
    fn held_value(&self, rep: u64, angle: bool) -> Why<HeldValue> {
        let items = members(representation(self.get(rep)?).get(1));
        let nominal = self.nominal(items, angle)?;
        Ok(HeldValue {
            nominal: nominal.map(|n| n.1),
            bound: nominal.and_then(|n| self.bound(n.0)),
            format: nominal.and_then(|n| self.format(n.0)),
            range: self.range(items, angle),
            principle: self.names.get(&rep).and_then(|name| Principle::of(name)),
            qualifier: self.qualifier(items),
            modifiers: self.modifiers(items),
        })
    }

    /// The size of a dimension: the angle of an `ANGULAR_SIZE`, else the one of its name.
    fn size_of(e: &Instance, name: Option<&Param>) -> Why<Size> {
        if e.has("ANGULAR_SIZE") {
            let side = attributes(e, "ANGULAR_SIZE", 2)
                .first()
                .and_then(Param::as_enum);
            return side
                .and_then(AngleSide::of)
                .map(Size::Angle)
                .ok_or(Skip::Broken);
        }
        let name = name.and_then(Param::as_str).unwrap_or("");
        Size::of(name).ok_or_else(|| Skip::SizeName(name.to_owned()))
    }

    /// A size of the shape aspect `aspect`, of each of its features where it is a pattern of
    /// them, with the part's shape.
    fn sized(&self, size: Size, aspect: u64, room: &mut Room) -> Why<(u64, Measured<FileItem>)> {
        let shape = self.shape(aspect).ok_or(Skip::Broken)?;
        let a = self.get(aspect)?;
        let pattern = a.has("COMPOSITE_GROUP_SHAPE_ASPECT")
            || (a.has("COMPOSITE_SHAPE_ASPECT")
                && self
                    .aspect(aspect)
                    .and_then(|p| p.get(1))
                    .and_then(Param::as_str)
                    == Some("pattern of features"));
        if !pattern {
            let items = self.items(aspect, room)?;
            return Ok((shape, Measured::Size { size, items }));
        }
        let features = self.components_within(aspect, room)?;
        if features.len() < 2 {
            return Err(Skip::PatternTooSmall);
        }
        let features = features
            .iter()
            .map(|m| self.items(*m, room))
            .collect::<Why<Vec<_>>>()?;
        Ok((shape, Measured::Pattern { size, features }))
    }

    /// A distance or an angle between two features, with the part's shape before it and where its
    /// ends are after: between components it is of the assembly their placements start from.
    fn located(
        &self,
        e: &Instance,
        room: &mut Room,
    ) -> Why<(u64, Measured<FileItem>, Option<Placements>)> {
        let p = attributes(e, "SHAPE_ASPECT_RELATIONSHIP", 0);
        let end = |k: usize| p.get(k).and_then(Param::as_ref_id).ok_or(Skip::Broken);
        let (from, to) = (end(2)?, end(3)?);
        let shape = self.shape(from).ok_or(Skip::Broken)?;
        let (ends, placements) = self.component_ends([from, to], room)?;
        let [(from, one), (to, other)] = ends;
        let from = self.items_on_part(one, from, room)?;
        let to = self.items_on_part(other, to, room)?;
        if e.has("ANGULAR_LOCATION") {
            return Ok((shape, Measured::Angle { from, to }, placements));
        }
        let name = p.first().and_then(Param::as_str).unwrap_or("");
        let location = Location::of(name).ok_or_else(|| Skip::LocationName(name.to_owned()))?;
        let measured = Measured::Distance { location, from, to };
        Ok((shape, measured, placements))
    }

    /// The nominal value of a dimension's value items with its entity, the last one that is a
    /// number; none where no item is named so. Where one is of the other kind, or none is a
    /// number, there is no value to go by.
    fn nominal(&self, items: &[Param], angle: bool) -> Why<Option<(u64, f64)>> {
        let (mut nominal, mut unread) = (None, false);
        for item in items.iter().filter_map(Param::as_ref_id) {
            if label(self.get(item)?) != "nominal value" {
                continue;
            }
            match self.measure(item) {
                Ok((v, _, is_angle)) if v.is_finite() => {
                    if is_angle != angle {
                        return Err(Skip::NoValue);
                    }
                    nominal = Some((item, v));
                }
                _ => unread = true,
            }
        }
        if nominal.is_none() && unread {
            return Err(Skip::NoValue);
        }
        Ok(nominal)
    }

    /// The finite number of the measure `item`, an angle or a length as asked.
    fn number(&self, item: u64, angle: bool) -> Option<f64> {
        let (v, _, is_angle) = self.measure(item).ok()?;
        (v.is_finite() && is_angle == angle).then_some(v)
    }

    /// The limits written as values among a dimension's value items (RP 4.1 §5.2.4): the last of
    /// each end that is a number of the dimension's kind. None where they are not in order, or
    /// beside a basic value, which has no limits: the writer takes neither, and the dimension
    /// says enough without.
    pub(super) fn range(&self, items: &[Param], angle: bool) -> Option<Range> {
        let mut range = Range::default();
        for item in items.iter().filter_map(Param::as_ref_id) {
            let end = match self.find(item).map(label) {
                Some("lower limit") => &mut range.lower,
                Some("upper limit") => &mut range.upper,
                _ => continue,
            };
            if let Some(value) = self.number(item, angle) {
                let format = self.format(item);
                *end = Some(Limit { value, format });
            }
        }
        let held = match (range.lower, range.upper) {
            (Some(l), Some(u)) => l.value < u.value,
            (l, u) => l.is_some() || u.is_some(),
        };
        (held && self.qualifier(items) != Some(Qualifier::Theoretical)).then_some(range)
    }

    /// How the dimension `id` is toleranced: a `TOLERANCE_VALUE` holds deviations from the
    /// nominal value, not limits (RP 4.1 §5.2.3).
    pub(super) fn limits(&self, id: u64) -> Why<Option<FileLimits<'a>>> {
        let mut limits = None;
        for range in self.ranges.get(&id).map_or(&[][..], Vec::as_slice) {
            let x = self.get(*range)?;
            let p = x.params();
            limits = Some(match x.name() {
                "TOLERANCE_VALUE" => {
                    let limit = |k: usize| {
                        p.get(k)
                            .and_then(Param::as_ref_id)
                            .ok_or(Skip::Broken)
                            .and_then(|l| self.measure(l))
                            .map(|(v, _, angle)| (v, angle))
                    };
                    FileLimits::Deviations {
                        lower: limit(0)?,
                        upper: limit(1)?,
                    }
                }
                "LIMITS_AND_FITS" => {
                    let &(deviation, grade) = self.fits.get(range).ok_or(Skip::Broken)?;
                    FileLimits::Fit { deviation, grade }
                }
                _ => return Err(Skip::RangeKind),
            });
        }
        Ok(limits)
    }

    /// The measures of the lower and the upper deviation [`Reader::limits`] reads, for what else
    /// they say.
    pub(super) fn deviation_measures(&self, id: u64) -> [Option<u64>; 2] {
        let last = self.ranges.get(&id).and_then(|r| self.find(*r.last()?));
        let p = last
            .filter(|x| x.name() == "TOLERANCE_VALUE")
            .map_or(&[][..], Instance::params);
        [0, 1].map(|k| p.get(k).and_then(Param::as_ref_id))
    }

    /// The number formats of the lower and the upper deviation. In two units, which no file may
    /// have (`tolerance_value` WR2) and none is written with, only the lower's.
    pub(super) fn deviation_formats(&self, id: u64) -> [Option<Format>; 2] {
        match self.deviation_measures(id).map(|m| self.format(m?)) {
            [Some(l), Some(u)] if l.unit != u.unit => [Some(l), None],
            formats => formats,
        }
    }

    /// What qualifies the measure `id` (RP 4.1 §5.2.2, §5.4): the qualifiers of its own record,
    /// or those a `MEASURE_QUALIFICATION` gives a measure that is no representation item.
    pub(super) fn qualifiers(&self, id: u64) -> impl Iterator<Item = &Instance> {
        self.qualifier_ids(id).filter_map(|q| self.find(q))
    }

    /// The entities of [`Reader::qualifiers`].
    pub(super) fn qualifier_ids(&self, id: u64) -> impl Iterator<Item = u64> {
        let (own, given) = self.qualifier_lists(id);
        own.iter()
            .filter_map(Param::as_ref_id)
            .chain(given.iter().copied())
    }

    /// How many [`Reader::qualifier_ids`] there are at most, without going through them.
    pub(super) fn qualifier_count(&self, id: u64) -> usize {
        let (own, given) = self.qualifier_lists(id);
        own.len() + given.len()
    }

    /// The qualifiers of the measure `id` in its own record, and those given it from outside.
    fn qualifier_lists(&self, id: u64) -> (&'a [Param], &[u64]) {
        let own = self
            .find(id)
            .and_then(|e| e.record("QUALIFIED_REPRESENTATION_ITEM"))
            .and_then(|p| p.first());
        let given = self.qualifications.get(&id).map_or(&[][..], Vec::as_slice);
        (members(own), given)
    }

    /// The first [`MAX_NOTES`] qualifiers of the measure `id`, one that the file does not have
    /// counted too.
    fn first_qualifiers(&self, id: u64) -> impl Iterator<Item = &Instance> {
        let (own, given) = self.qualifier_lists(id);
        own.iter()
            .map(Param::as_ref_id)
            .chain(given.iter().copied().map(Some))
            .take(MAX_NOTES)
            .filter_map(|q| self.find(q?))
    }

    /// The first bound among the qualifiers of the nominal value `id`.
    pub(super) fn bound(&self, id: u64) -> Option<Bound> {
        self.first_qualifiers(id)
            .filter(|q| q.name() == "TYPE_QUALIFIER")
            .find_map(|q| Bound::of(q.params().first()?.as_str()?))
    }

    /// The first number format among the qualifiers of the measure `id`, with the unit the file
    /// has the number in. In a unit that is not one of [`Unit`] the digits say nothing of the
    /// record's number, so there is none.
    pub(super) fn format(&self, id: u64) -> Option<Format> {
        let mut format = self
            .first_qualifiers(id)
            .filter(|q| q.name() == "VALUE_FORMAT_TYPE_QUALIFIER")
            .find_map(|q| Format::of(q.params().first()?.as_str()?))?;
        let (_, _, angle) = self.measure(id).ok()?;
        let (_, size) = unit_factor(&self.all, self.measured(id)?.1)?;
        let scale = scaled(1.0, size)?;
        // A file rounds what a degree is; no two units are this near one another.
        let near = |s: f64| (scale - s).abs() <= 1e-6 * s;
        if !near(1.0) {
            let unit = Unit::ALL
                .into_iter()
                .find(|u| u.is_angle() == angle && near(u.scale()));
            format.unit = Some(unit?);
        }
        Some(format)
    }

    /// The notes among a dimension's value items, those a `COMPOUND_REPRESENTATION_ITEM` groups
    /// in its place (RP 4.1 §5.3).
    pub(super) fn noted<'s>(&'s self, items: &'s [Param]) -> impl Iterator<Item = &'s str> {
        self.notes_within(items, usize::MAX)
    }

    /// [`Reader::noted`], of each compound those among its first `most` items.
    fn notes_within<'s>(
        &'s self,
        items: &'s [Param],
        most: usize,
    ) -> impl Iterator<Item = &'s str> {
        let entity = |i: &Param| self.find(i.as_ref_id()?);
        items
            .iter()
            .filter_map(entity)
            .flat_map(move |x| {
                let within = grouped(x).iter().take(most);
                core::iter::once(x).chain(within.filter_map(entity))
            })
            .filter_map(note)
    }

    /// The notes a record holds: the first [`MAX_NOTES`]. Many values may share a compound, so
    /// of each no more items than that are looked at, notes or not.
    fn held_notes<'s>(&'s self, items: &'s [Param]) -> impl Iterator<Item = &'s str> {
        self.notes_within(items, MAX_NOTES).take(MAX_NOTES)
    }

    /// The qualifier the record holds of a dimension's value items: the last of Table 7 among
    /// the notes it holds.
    pub(super) fn qualifier(&self, items: &[Param]) -> Option<Qualifier> {
        self.held_notes(items).filter_map(Qualifier::of).last()
    }

    /// The modifiers of a dimension's value items: those of the notes a record holds that are not
    /// of Table 7 and no longer than is kept, each once.
    pub(super) fn modifiers(&self, items: &[Param]) -> Vec<DimensionModifier> {
        let mut modifiers = Vec::new();
        for words in self.held_notes(items) {
            if Qualifier::of(words).is_none()
                && let Some(modifier) = kept_text(words)
                && !modifiers.contains(&modifier)
            {
                modifiers.push(modifier);
            }
        }
        modifiers
    }
}

/// What is `left` of a read's room after `n`.
fn left_after(left: usize, n: usize) -> Why<usize> {
    left.checked_sub(n).ok_or(Skip::TooManyItems)
}

/// The modifier the text of a note is; none for one without words or longer than is kept.
pub(super) fn kept_text(words: &str) -> Option<DimensionModifier> {
    let kept = words.len() <= MAX_TEXT && !words.trim().is_empty();
    kept.then(|| DimensionModifier::of(words))
}

/// The items `item` groups, where it is a `COMPOUND_REPRESENTATION_ITEM`.
pub(super) fn grouped(item: &Instance) -> &[Param] {
    let kind = "COMPOUND_REPRESENTATION_ITEM";
    if !item.has(kind) {
        return &[];
    }
    match attributes(item, kind, 1).first() {
        Some(Param::Typed { value, .. }) => members(Some(&**value)),
        p => members(p),
    }
}

/// How many bytes [`fit`] was given in classes longer than any other text kept: those of the one
/// test that has such a class.
#[cfg(test)]
pub(super) static LONG_FIT_BYTES: core::sync::atomic::AtomicUsize =
    core::sync::atomic::AtomicUsize::new(0);

/// The deviation and the grade of an ISO 286 class; some files have both in the first and
/// nothing in the second (`'G6','hole',''`, NIST's `ftc_10`).
pub(super) fn fit<'t>(variance: &'t str, grade: &'t str) -> (&'t str, &'t str) {
    #[cfg(test)]
    if variance.len() > MAX_TEXT {
        LONG_FIT_BYTES.fetch_add(variance.len(), core::sync::atomic::Ordering::Relaxed);
    }
    let letters = variance.trim_end_matches(|c: char| c.is_ascii_digit());
    let digits = &variance[letters.len()..];
    if grade.is_empty() && !letters.is_empty() && !digits.is_empty() {
        (letters, digits)
    } else {
        (variance, grade)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a dimension's texts are asked is asked of 200 bytes at most, the blanks around the
    /// words counted: with one more a format, a bound, a qualifier and a modifier are none.
    #[test]
    fn a_text_of_200_bytes_is_read_and_one_of_201_is_not() {
        let blanks = |text: &str, bytes: usize| {
            let before = " ".repeat((bytes - text.len()) / 2);
            let after = " ".repeat(bytes - text.len() - before.len());
            format!("{before}{text}{after}")
        };
        for (bytes, held) in [(200, true), (201, false)] {
            let text = |words| blanks(words, bytes);
            assert_eq!(text("NR2 1.3").len(), bytes);
            assert_eq!(Format::of(&text("NR2 1.3")).is_some(), held);
            let bound = held.then_some(Bound::Maximum);
            assert_eq!(Bound::of(&text("maximum")), bound);
            let qualifier = held.then_some(Qualifier::Auxiliary);
            assert_eq!(Qualifier::of(&text("auxiliary")), qualifier);
            let other = held.then(|| DimensionModifier::Other("between".to_owned()));
            assert_eq!(kept_text(&text("between")), other);
            // A character of two bytes counts as two.
            let wide = format!("é{}", "n".repeat(bytes - 2));
            assert_eq!(kept_text(&wide).is_some(), held);
        }
    }
}
