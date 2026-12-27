// Written for solidcorex (docs/research/100-step-pmi.md, slice 20); the entities of what is
// measured moved from `write/pmi.rs`. Apache-2.0.
//! Writing a dimension: its entity, and what its representation, its tolerance and their
//! qualifiers say of its value (RP 4.1 §5.1 to §5.4).

use std::collections::BTreeSet;

use scx_p21::exchange::{Instance, Param, Record as P21Record};

use super::check::fit_class;
use super::{E, Out, PmiCause, R, WriteError, affected, logical, r, real, refs, s};
use crate::nets::PmiEntity;
use crate::pmi::{
    AngleSide, Bound, Dimension, DimensionModifier, Format, Formats, Limits, MAX_NOTES, MAX_TEXT,
    Measured, On, Qualifier, Range, Record, Size, Unit,
};

/// Whether `d` can be written: it is of one part, and so can its values.
pub(super) fn check(d: &Dimension<On>) -> Result<(), PmiCause> {
    // Without its placements it would be one of a part's own.
    if d.placements.is_some() {
        return Err(PmiCause::Placements);
    }
    let angle = d.is_angle();
    let value = d.value.ok_or(PmiCause::NoValue)?;
    if angle {
        if !(value.is_finite() && value > 0.0 && value < core::f64::consts::TAU) {
            return Err(PmiCause::NotAnAngle { value });
        }
    } else if !(value.is_finite() && value > 0.0) {
        return Err(PmiCause::NotALength { value });
    }
    let theoretical = d.qualifier == Some(Qualifier::Theoretical);
    match &d.limits {
        Some(_) if theoretical => return Err(PmiCause::TheoreticalToleranced),
        Some(Limits::Deviations { upper, lower })
            if !(upper.is_finite() && lower.is_finite() && upper > lower) =>
        {
            return Err(PmiCause::Deviations {
                upper: *upper,
                lower: *lower,
            });
        }
        Some(Limits::Fit { .. }) if angle => return Err(PmiCause::FitOnAngle),
        Some(Limits::Fit { deviation, grade }) if !fit_class(deviation, grade) => {
            return Err(PmiCause::NotAFit {
                class: format!("{deviation}{grade}"),
            });
        }
        _ => {}
    }
    if let Some(range) = &d.range {
        if theoretical {
            return Err(PmiCause::TheoreticalToleranced);
        }
        check_range(range)?;
    }
    if d.datum.is_some() && !matches!(d.measured, Measured::Size { .. }) {
        return Err(PmiCause::DatumNotOnASize);
    }
    if angle && !d.path.is_empty() {
        return Err(PmiCause::PathOfAnAngle);
    }
    check_formats(d, angle)?;
    check_units(d, value)?;
    let mut seen = BTreeSet::new();
    for m in &d.modifiers {
        // Words that would read back as another modifier or as a qualifier say another thing.
        // The reader does not keep a text that long, as of a zone's name.
        let words = m.words();
        let same = DimensionModifier::of(words) == *m && Qualifier::of(words).is_none();
        if words.is_empty() || words.len() > MAX_TEXT || !same || !seen.insert(words) {
            return Err(PmiCause::DimensionModifier {
                words: words.to_owned(),
            });
        }
    }
    Ok(())
}

/// A range has an end, its ends are finite and in order.
fn check_range(range: &Range) -> Result<(), PmiCause> {
    let (lower, upper) = (range.lower.map(|l| l.value), range.upper.map(|l| l.value));
    let finite = [lower, upper].into_iter().flatten().all(f64::is_finite);
    let ordered = match (lower, upper) {
        (Some(l), Some(u)) => l < u,
        (l, u) => l.is_some() || u.is_some(),
    };
    if finite && ordered {
        Ok(())
    } else {
        Err(PmiCause::Range { lower, upper })
    }
}

/// Each format is of a number that is there and in a unit of its kind; the two deviations, whose
/// units have to be one (`tolerance_value` WR2), have no two.
fn check_formats(d: &Dimension<On>, angle: bool) -> Result<(), PmiCause> {
    let f = &d.formats;
    let deviations = matches!(d.limits, Some(Limits::Deviations { .. }));
    let ends = d.range.map_or([None; 2], |r| [r.lower, r.upper]);
    let ends = ends.into_iter().flatten().filter_map(|l| l.format);
    let units = [f.value, f.upper, f.lower]
        .into_iter()
        .flatten()
        .chain(ends)
        .filter_map(|f| f.unit);
    let two = matches!((f.upper, f.lower), (Some(u), Some(l)) if u.unit != l.unit);
    let none = !deviations && (f.upper.is_some() || f.lower.is_some());
    if none || two || units.into_iter().any(|u| u.is_angle() != angle) {
        return Err(PmiCause::Format);
    }
    Ok(())
}

/// The unit both deviations are written in where either has a format.
fn deviation_unit(f: &Formats) -> Option<Unit> {
    f.upper.or(f.lower)?.unit
}

/// That the numbers of `d` are still what they say once they are in the units of their formats:
/// a number that is not zero is not written as zero or past the largest there is, and of two limits
/// or deviations the lower reads back below the upper.
fn check_units(d: &Dimension<On>, value: f64) -> Result<(), PmiCause> {
    let unit = |f: Option<Format>| f.and_then(|f| f.unit);
    read_back(value, unit(d.formats.value))?;
    if let Some(range) = &d.range {
        let [lower, upper] =
            [range.lower, range.upper].map(|l| l.map(|l| (l.value, unit(l.format))));
        in_order(lower, upper)?;
    }
    if let Some(Limits::Deviations { upper, lower }) = &d.limits {
        let unit = deviation_unit(&d.formats);
        in_order(Some((*lower, unit)), Some((*upper, unit)))?;
    }
    Ok(())
}

/// That both ends, each with its unit, are held by the file and read back in their order.
fn in_order(
    lower: Option<(f64, Option<Unit>)>,
    upper: Option<(f64, Option<Unit>)>,
) -> Result<(), PmiCause> {
    let back = |end: Option<(f64, Option<Unit>)>| end.map(|(v, u)| read_back(v, u)).transpose();
    if let (Some(l), Some(u)) = (back(lower)?, back(upper)?)
        && l >= u
        && let Some((value, unit)) = [upper, lower]
            .into_iter()
            .flatten()
            .find_map(|(v, unit)| Some((v, unit?)))
    {
        return Err(PmiCause::ValueInUnit { value, unit });
    }
    Ok(())
}

/// What `v`, written in `unit`, reads back as.
fn read_back(v: f64, unit: Option<Unit>) -> Result<f64, PmiCause> {
    let Some(unit) = unit else {
        return Ok(v);
    };
    let written = unit.from_model(v);
    let back = written * unit.scale();
    let zero = v != 0.0 && (written == 0.0 || back == 0.0);
    if zero || !written.is_finite() || !back.is_finite() {
        return Err(PmiCause::ValueInUnit { value: v, unit });
    }
    Ok(back)
}

/// The modifiers of `d` a file has: beside its qualifier no more than the reader takes as notes
/// of one dimension. The first list is written, the second is not.
pub(super) fn written_modifiers(d: &Dimension<On>) -> (&[DimensionModifier], &[DimensionModifier]) {
    let most = MAX_NOTES - usize::from(d.qualifier.is_some());
    d.modifiers.split_at(d.modifiers.len().min(most))
}

impl Out<'_, '_, '_> {
    pub(super) fn dimension(&mut self, k: usize, d: &Dimension<On>) -> R<()> {
        let rec = Record::Dimension(k);
        let no = |c: PmiCause| E::Pmi((rec, c));
        let value = d.value.ok_or_else(|| no(PmiCause::NoValue))?;
        let dimension = self.measured(rec, d, value)?;
        self.did(rec, dimension, dimension);
        match self.checks.and_then(|c| c.sizes.get(&k)) {
            // With no figure there is no property for the edition to take, only one to list.
            Some(found) if self.on_records || (found.area, found.length) == (None, None) => {
                self.figures(rec, dimension, found, None)?;
            }
            Some(_) => {}
            None => self.element(rec, dimension, &affected(d), None)?,
        }
        self.value(d, dimension, value)?;
        self.limits(d, dimension)
    }

    /// The dimension's own entity on the shape aspects of what it measures.
    fn measured(&mut self, rec: Record, d: &Dimension<On>, value: f64) -> R<u64> {
        match &d.measured {
            Measured::Size { size, items } => match &d.datum {
                None => {
                    let aspect = self.aspect(rec, items)?;
                    self.size(rec, d, *size, aspect)
                }
                Some(letters) => self.datum_size(rec, d, *size, items, letters),
            },
            Measured::Pattern { size, features } => {
                let p = vec![
                    s(""),
                    s("pattern of features"),
                    r(self.at.pds),
                    logical(true),
                ];
                let group = self.add("COMPOSITE_GROUP_SHAPE_ASPECT", p)?;
                for items in features {
                    let member = self.aspect(rec, items)?;
                    self.relate(group, member)?;
                }
                self.size(rec, d, *size, group)
            }
            Measured::Distance { location, from, to } => {
                let (from, to) = (self.aspect(rec, from)?, self.aspect(rec, to)?);
                let mut p = vec![s(location.name()), s(""), r(from), r(to)];
                if d.path.is_empty() {
                    return self.add("DIMENSIONAL_LOCATION", p);
                }
                p.push(r(self.aspect(rec, &d.path)?));
                self.add("DIMENSIONAL_LOCATION_WITH_PATH", p)
            }
            Measured::Angle { from, to } => {
                let side = match value.total_cmp(&core::f64::consts::PI) {
                    core::cmp::Ordering::Less => AngleSide::Small,
                    core::cmp::Ordering::Equal => AngleSide::Equal,
                    core::cmp::Ordering::Greater => AngleSide::Large,
                };
                let (from, to) = (self.aspect(rec, from)?, self.aspect(rec, to)?);
                self.add(
                    "ANGULAR_LOCATION",
                    vec![
                        s("angular location"),
                        s(""),
                        r(from),
                        r(to),
                        Param::Enum(side.word().to_owned()),
                    ],
                )
            }
        }
    }

    /// A size of the shape aspect `aspect`.
    fn size(&mut self, rec: Record, d: &Dimension<On>, size: Size, aspect: u64) -> R<u64> {
        let mut p = vec![r(aspect), s(size.name())];
        let entity = match self.size_kind(rec, d, size)? {
            Some((entity, own)) => {
                p.push(own);
                entity
            }
            None => "DIMENSIONAL_SIZE",
        };
        self.add(entity, p)
    }

    /// The entity of an angle or of a size along a path, with its own attribute; none for a
    /// plain size.
    fn size_kind(
        &mut self,
        rec: Record,
        d: &Dimension<On>,
        size: Size,
    ) -> R<Option<(&'static str, Param)>> {
        Ok(if let Size::Angle(side) = size {
            Some(("ANGULAR_SIZE", Param::Enum(side.word().to_owned())))
        } else if d.path.is_empty() {
            None
        } else {
            let path = self.aspect(rec, &d.path)?;
            Some(("DIMENSIONAL_SIZE_WITH_PATH", r(path)))
        })
    }

    /// A size whose feature establishes the datum `letters`: one entity is both the datum
    /// feature and the size, its `applies_to` itself (WR1), so its id is the next one. An angle
    /// or a size along a path is that kind as well, in one complex instance.
    fn datum_size(
        &mut self,
        rec: Record,
        d: &Dimension<On>,
        size: Size,
        items: &[On],
        letters: &str,
    ) -> R<u64> {
        let kind = self.size_kind(rec, d, size)?;
        let me = self.w.len() as u64 + 1;
        let mut p = self.four("", true);
        let own = [r(me), s(size.name())];
        let feature = if let Some((entity, attribute)) = kind {
            self.complex(vec![
                P21Record::new(entity, vec![attribute]),
                P21Record::new("DATUM_FEATURE", vec![]),
                P21Record::new("DIMENSIONAL_SIZE", own.to_vec()),
                P21Record::new("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE", vec![]),
                P21Record::new("SHAPE_ASPECT", p),
            ])?
        } else {
            p.extend(own);
            self.add("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE", p)?
        };
        debug_assert_eq!(feature, me);
        self.usages(rec, feature, items)?;
        let datum = self.datum_of(letters, feature)?;
        self.done.others.push((rec, PmiEntity::Datum, datum));
        self.element(rec, datum, items, None)?;
        Ok(feature)
    }

    /// The representation of the value of `d`: the nominal value, the limits written as values,
    /// the notes, and the tolerance principle as its name.
    fn value(&mut self, d: &Dimension<On>, dimension: u64, value: f64) -> R<()> {
        let angle = d.is_angle();
        let mut items = vec![self.item(value, angle, "nominal value", d.formats.value, d.bound)?];
        let range = d.range.unwrap_or_default();
        for (end, name) in [(range.upper, "upper limit"), (range.lower, "lower limit")] {
            if let Some(l) = end {
                items.push(self.item(l.value, angle, name, l.format, None)?);
            }
        }
        if let Some(q) = d.qualifier {
            items.push(self.dimensional_note(q.word())?);
        }
        let (modifiers, _) = written_modifiers(d);
        if !modifiers.is_empty() {
            let mut notes = Vec::with_capacity(modifiers.len());
            for m in modifiers {
                notes.push(self.dimensional_note(m.words())?);
            }
            let notes = Param::typed("LIST_REPRESENTATION_ITEM", refs(&notes));
            items.push(self.add("COMPOUND_REPRESENTATION_ITEM", vec![s("modifiers"), notes])?);
        }
        let name = d.principle.map_or("", crate::pmi::Principle::name);
        let ctx = self.at.ctx;
        let shape = self.add(
            "SHAPE_DIMENSION_REPRESENTATION",
            vec![s(name), refs(&items), r(ctx)],
        )?;
        self.add(
            "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION",
            vec![r(dimension), r(shape)],
        )?;
        Ok(())
    }

    fn dimensional_note(&mut self, words: &str) -> R<u64> {
        self.add(
            "DESCRIPTIVE_REPRESENTATION_ITEM",
            vec![s("dimensional note"), s(words)],
        )
    }

    /// The tolerance of `d`.
    fn limits(&mut self, d: &Dimension<On>, dimension: u64) -> R<()> {
        let angle = d.is_angle();
        let range = match &d.limits {
            None => return Ok(()),
            Some(Limits::Deviations { upper, lower }) => {
                let f = &d.formats;
                let ends = if f.upper.is_none() && f.lower.is_none() {
                    [
                        self.measure_item(*lower, angle, "lower limit")?,
                        self.measure_item(*upper, angle, "upper limit")?,
                    ]
                } else {
                    let unit = deviation_unit(f);
                    [
                        self.deviation(*lower, angle, unit, f.lower)?,
                        self.deviation(*upper, angle, unit, f.upper)?,
                    ]
                };
                self.add("TOLERANCE_VALUE", ends.into_iter().map(r).collect())?
            }
            Some(Limits::Fit { deviation, grade }) => {
                let zone = if deviation.chars().all(|c| c.is_ascii_uppercase()) {
                    "hole"
                } else {
                    "shaft"
                };
                self.add(
                    "LIMITS_AND_FITS",
                    vec![s(deviation), s(zone), s(grade), s("")],
                )?
            }
        };
        self.add("PLUS_MINUS_TOLERANCE", vec![r(range), r(dimension)])?;
        Ok(())
    }

    /// A deviation shown in `format`: a measure qualified from outside, as it is no
    /// representation item (RP 4.1 §5.2.3, Figure 19; `measure_qualification` WR2).
    fn deviation(
        &mut self,
        v: f64,
        angle: bool,
        unit: Option<Unit>,
        format: Option<Format>,
    ) -> R<u64> {
        let (entity, value) = self.in_unit(v, angle, unit)?;
        let measure = self.add(entity, value)?;
        if let Some(f) = format {
            let f = self.format(f)?;
            self.add(
                "MEASURE_QUALIFICATION",
                vec![s(""), s(""), r(measure), refs(&[f])],
            )?;
        }
        Ok(measure)
    }

    /// The value item `name`, with its number format and its bound.
    fn item(
        &mut self,
        v: f64,
        angle: bool,
        name: &str,
        format: Option<Format>,
        bound: Option<Bound>,
    ) -> R<u64> {
        if format.is_none() && bound.is_none() {
            return self.measure_item(v, angle, name);
        }
        let mut qualifiers = Vec::new();
        if let Some(b) = bound {
            qualifiers.push(self.shared("TYPE_QUALIFIER", vec![s(b.name())])?);
        }
        if let Some(f) = format {
            qualifiers.push(self.format(f)?);
        }
        let (entity, value) = self.in_unit(v, angle, format.and_then(|f| f.unit))?;
        self.complex(vec![
            P21Record::new(entity, vec![]),
            P21Record::new("MEASURE_REPRESENTATION_ITEM", vec![]),
            P21Record::new("MEASURE_WITH_UNIT", value),
            P21Record::new("QUALIFIED_REPRESENTATION_ITEM", vec![refs(&qualifiers)]),
            P21Record::new("REPRESENTATION_ITEM", vec![s(name)]),
        ])
    }

    fn format(&mut self, f: Format) -> R<u64> {
        self.shared("VALUE_FORMAT_TYPE_QUALIFIER", vec![s(&f.text())])
    }

    fn complex(&mut self, records: Vec<P21Record>) -> R<u64> {
        Ok(self.w.add_distinct(Instance::complex(records))?)
    }

    /// The measure entity of `v`, a length or an angle, and its value and unit: in `unit`, or in
    /// the file's own millimetre or radian.
    fn in_unit(
        &mut self,
        v: f64,
        angle: bool,
        unit: Option<Unit>,
    ) -> Result<(&'static str, Vec<Param>), WriteError> {
        let (entity, kind, own) = if angle {
            (
                "PLANE_ANGLE_MEASURE_WITH_UNIT",
                "PLANE_ANGLE_MEASURE",
                self.at.rad,
            )
        } else {
            ("LENGTH_MEASURE_WITH_UNIT", "LENGTH_MEASURE", self.at.mm)
        };
        let (v, unit) = match unit {
            None => (v, own),
            Some(u) => (u.from_model(v), self.unit(u, entity, kind, own)?),
        };
        Ok((entity, vec![Param::typed(kind, real(v)), r(unit)]))
    }

    /// The entity of `unit`, one for the whole file: an SI unit with its prefix, or one
    /// converted to `own`, the file's unit of its kind.
    fn unit(
        &mut self,
        unit: Unit,
        entity: &'static str,
        kind: &'static str,
        own: u64,
    ) -> Result<u64, WriteError> {
        let word = |w: &str| Param::Enum(w.to_owned());
        let si = |prefix| {
            vec![
                P21Record::new("LENGTH_UNIT", vec![]),
                P21Record::new("NAMED_UNIT", vec![Param::Derived]),
                P21Record::new("SI_UNIT", vec![prefix, word("METRE")]),
            ]
        };
        let (name, exponents, kind_of) = match unit {
            Unit::Micrometre => return Ok(self.w.add(Instance::complex(si(word("MICRO"))))?),
            Unit::Centimetre => return Ok(self.w.add(Instance::complex(si(word("CENTI"))))?),
            Unit::Metre => return Ok(self.w.add(Instance::complex(si(Param::Unset)))?),
            Unit::Inch => ("INCH", 1.0, "LENGTH_UNIT"),
            Unit::Foot => ("FOOT", 1.0, "LENGTH_UNIT"),
            Unit::Degree => ("DEGREE", 0.0, "PLANE_ANGLE_UNIT"),
        };
        let mut powers = vec![real(0.0); 7];
        if let Some(length) = powers.first_mut() {
            *length = real(exponents);
        }
        let powers = self
            .w
            .add(Instance::simple("DIMENSIONAL_EXPONENTS", powers))?;
        let factor = self.w.add(Instance::simple(
            entity,
            vec![Param::typed(kind, real(unit.scale())), r(own)],
        ))?;
        Ok(self.w.add(Instance::complex(vec![
            P21Record::new("CONVERSION_BASED_UNIT", vec![s(name), r(factor)]),
            P21Record::new(kind_of, vec![]),
            P21Record::new("NAMED_UNIT", vec![r(powers)]),
        ]))?)
    }
}
