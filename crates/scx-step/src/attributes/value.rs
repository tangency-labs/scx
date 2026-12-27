// Written for solidcorex. Apache-2.0.
//! What an attribute says: the representation item that holds its value, as text, a number, yes
//! or no, or a measure with its unit (the recommended practice's section 7).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_num::fmath::powi;
use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::units;

use super::Reason;
use super::measured::Units;

/// The most elements of a derived unit whose size is worked out. The measures here need three (a
/// moment of inertia is a mass and a length); a value in a unit of more is kept as written, under
/// its name.
pub(crate) const MAX_ELEMENTS: usize = 8;

/// The largest exponent of an element, either way, for the same.
pub(crate) const MAX_EXPONENT: i64 = 9;

/// The quantities that are converted ([`sized`]), each under what its unit measures ([`measured`]).
pub(super) const SIZED: [(&str, Quantity); 6] = [
    ("LENGTH", Quantity::Length),
    ("PLANE_ANGLE", Quantity::Angle),
    ("AREA", Quantity::Area),
    ("VOLUME", Quantity::Volume),
    ("MASS", Quantity::Mass),
    ("TIME", Quantity::Time),
];

/// The value of an attribute.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Value {
    /// A text, both STEP encodings of its characters decoded.
    Text(Arc<str>),
    /// A whole number. A file usually writes it as a real (`3.`), which is the practice.
    Integer(i64),
    /// A real number without a unit.
    Real(f64),
    /// Yes or no.
    Boolean(bool),
    /// A quantity with its unit.
    Measure(Measure),
}

/// A quantity with its unit.
#[derive(Clone, Debug, PartialEq)]
pub struct Measure {
    /// What is measured.
    pub quantity: Quantity,
    /// How much, in [`Self::unit`].
    pub value: f64,
    /// The unit of [`Self::value`].
    pub unit: Unit,
}

/// What a measure measures.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Quantity {
    /// A length.
    Length,
    /// A plane angle.
    Angle,
    /// An area.
    Area,
    /// A volume.
    Volume,
    /// A mass.
    Mass,
    /// A time.
    Time,
    /// A ratio. Writers also use it for what STEP has no measure of, such as a density, and say
    /// so by the unit.
    Ratio,
    /// A plain number or a count.
    Number,
    /// Another measure, by the name of its type in the file (`PRESSURE_MEASURE`).
    Other(Arc<str>),
}

/// The unit of a measure. A length, an angle, an area, a volume, a mass or a time whose unit has
/// a stated size is converted to the first one of its kind here, so that the length of a file in
/// inches compares with its geometry; any other value stays as the file writes it, under
/// [`Unit::Named`] or [`Unit::Missing`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unit {
    /// Millimetres.
    Millimetre,
    /// Radians.
    Radian,
    /// Square millimetres.
    SquareMillimetre,
    /// Cubic millimetres.
    CubicMillimetre,
    /// Grams.
    Gram,
    /// Seconds.
    Second,
    /// The unit as the file names it, for a value it does not convert: `kilogram metre^-3`,
    /// `HRC`.
    Named(Arc<str>),
    /// The file names no unit for it, or one with an empty name. A value without a unit of its own
    /// has none either where its context names several for the quantity that differ. Where the
    /// unit is there and cannot be read, or one of the context might be the value's and does not
    /// say so, the value is left out instead.
    Missing,
}

/// Which of an entity's texts.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Held {
    /// Its name.
    Name,
    /// The text that is its value.
    Text,
    /// The name of its measure's type.
    Type,
}

/// A unit's name (empty: none), or why it cannot be read.
type UnitName = Result<Arc<str>, Reason>;

/// Reads values, each unit's name and each context's units once.
pub(super) struct Values<'a> {
    ex: &'a Exchange,
    /// The most bytes of a text or of a unit's name.
    text_bytes: usize,
    /// Each text read, by the entity that holds it and which of its texts it is: one that many
    /// attributes share is kept once.
    texts: BTreeMap<(u64, Held), Arc<str>>,
    /// Each unit's name, or why it has none.
    names: BTreeMap<u64, UnitName>,
    /// Each unit's name that it states itself ([`stated_name`]): many derived units may share one.
    stated: BTreeMap<u64, UnitName>,
    /// What the units measure, and those of each representation context.
    units: Units<'a>,
}

impl<'a> Values<'a> {
    pub(super) const fn new(ex: &'a Exchange, text_bytes: usize) -> Self {
        Self {
            ex,
            text_bytes,
            texts: BTreeMap::new(),
            names: BTreeMap::new(),
            stated: BTreeMap::new(),
            units: Units::new(ex),
        }
    }

    /// The text `s` of entity `#of`.
    pub(super) fn text(&mut self, of: u64, held: Held, s: &str) -> Arc<str> {
        Arc::clone(self.texts.entry((of, held)).or_insert_with(|| s.into()))
    }

    /// `s`, unless it is longer than a text may be.
    pub(super) fn short<'s>(&self, s: &'s str) -> Result<&'s str, Reason> {
        if s.len() <= self.text_bytes {
            Ok(s)
        } else {
            Err(Reason::TooLong { bytes: s.len() })
        }
    }

    /// The value of representation item `#id`, in a representation of context `#context`.
    pub(super) fn read(&mut self, id: u64, context: Option<u64>) -> Result<Value, Reason> {
        let e = self.ex.get(id).ok_or(Reason::Dangling { entity: id })?;
        let unread = Reason::Unread { entity: id };
        // A value the file leaves out is missing; one of another type is not read.
        let given = |p: Option<&'a Param>| match p {
            None | Some(Param::Unset | Param::Derived) => Err(Reason::NoValue),
            Some(p) => Ok(p),
        };
        if let Some(p) = own(e, "DESCRIPTIVE_REPRESENTATION_ITEM") {
            let s = given(p.first())?.as_str().ok_or(unread)?;
            let s = self.short(s)?;
            return Ok(Value::Text(self.text(id, Held::Text, s)));
        }
        if let Some(p) = literal(e, "INTEGER_REPRESENTATION_ITEM", "LITERAL_NUMBER") {
            return number(given(p.first())?, true).ok_or(unread);
        }
        if let Some(p) = literal(e, "REAL_REPRESENTATION_ITEM", "LITERAL_NUMBER") {
            return number(given(p.first())?, false).ok_or(unread);
        }
        if let Some(p) = literal(e, "BOOLEAN_REPRESENTATION_ITEM", "BOOLEAN_LITERAL")
            .or_else(|| literal(e, "LOGICAL_REPRESENTATION_ITEM", "LOGICAL_LITERAL"))
        {
            let yes = bare(given(p.first())?).as_bool().ok_or(unread)?;
            return Ok(Value::Boolean(yes));
        }
        if e.has("MEASURE_REPRESENTATION_ITEM") {
            // A simple item is (name, value, unit); a complex one keeps its value and unit in
            // MEASURE_WITH_UNIT.
            let p = if e.is_complex() {
                e.record("MEASURE_WITH_UNIT").unwrap_or(&[])
            } else {
                e.params().get(1..).unwrap_or(&[])
            };
            let value = given(p.first())?;
            let unit = match p.get(1) {
                None | Some(Param::Unset | Param::Derived) => None,
                Some(unit) => Some(unit.as_ref_id().ok_or(unread)?),
            };
            return self.measure(id, value, unit).map(Value::Measure);
        }
        if let Some(p) = own(e, "VALUE_REPRESENTATION_ITEM") {
            // A value without a unit of its own; where the schema has no integer and real items
            // (AP214) a count is an integer and a number a real.
            let value = given(p.first())?;
            return match value {
                Param::Typed { name, value } if name == "DESCRIPTIVE_MEASURE" => {
                    let s = value.as_str().ok_or(unread)?;
                    let s = self.short(s)?;
                    Ok(Value::Text(self.text(id, Held::Text, s)))
                }
                Param::Typed { name, .. } if name == "COUNT_MEASURE" => {
                    number(value, true).ok_or(unread)
                }
                Param::Typed { name, .. } if quantity(name) != Some(Quantity::Number) => {
                    self.in_context(id, value, context).map(Value::Measure)
                }
                _ => number(value, false).ok_or(unread),
            };
        }
        Err(unread)
    }

    /// The measure `value` of item `#item` in unit `#unit`.
    fn measure(&mut self, item: u64, value: &Param, unit: Option<u64>) -> Result<Measure, Reason> {
        let ex = self.ex;
        let unread = Reason::Unread { entity: item };
        let written = value.as_f64().ok_or(unread)?;
        let quantity = match value {
            Param::Typed { name, .. } => {
                if let Some(quantity) = quantity(name) {
                    quantity
                } else {
                    let name = self.short(name)?;
                    Quantity::Other(self.text(item, Held::Type, name))
                }
            }
            _ => unit.map_or(Quantity::Number, |id| self.units.quantity(id)),
        };
        let converted = unit.and_then(|id| sized(ex, &quantity, id));
        let (value, unit) = match (converted, unit) {
            (Some((factor, unit)), _) => (written * factor, unit),
            (None, Some(id)) => (written, self.unit(id)?),
            (None, None) => (written, Unit::Missing),
        };
        if !value.is_finite() {
            return Err(unread);
        }
        Ok(Measure {
            quantity,
            value,
            unit,
        })
    }

    /// Unit `#id` by its name.
    fn unit(&mut self, id: u64) -> Result<Unit, Reason> {
        let (ex, most) = (self.ex, self.text_bytes);
        let stated = &mut self.stated;
        let name = self
            .names
            .entry(id)
            .or_insert_with(|| unit_name(ex, id, most, stated).map(Arc::from))
            .clone()?;
        Ok(if name.is_empty() {
            Unit::Missing
        } else {
            Unit::Named(name)
        })
    }

    /// The measure `value` of item `#item`, whose unit is the one its representation's context
    /// gives for what it measures (ISO 10303-43 `value_representation_item`).
    ///
    /// # Errors
    /// As [`Units::in_context`].
    fn in_context(
        &mut self,
        item: u64,
        value: &Param,
        context: Option<u64>,
    ) -> Result<Measure, Reason> {
        let unit = match (value, context) {
            (Param::Typed { name, .. }, Some(id)) => self.units.in_context(id, name)?,
            _ => None,
        };
        self.measure(item, value, unit)
    }
}

/// The attributes representation item `e` has of its own type `name`, after the item's name: a
/// complex instance keeps the name in its `REPRESENTATION_ITEM` record.
pub(super) fn own<'a>(e: &'a Instance, name: &str) -> Option<&'a [Param]> {
    let p = e.record(name)?;
    if e.is_complex() { Some(p) } else { p.get(1..) }
}

/// As [`own`], for a type that has its value from the literal `of`: a complex instance keeps it in
/// that record.
fn literal<'a>(e: &'a Instance, name: &str, of: &str) -> Option<&'a [Param]> {
    let p = own(e, name)?;
    e.record(of).filter(|_| p.is_empty()).or(Some(p))
}

/// Whether representation item `e` says a value, of a kind [`Values::read`] reads or of another.
pub(super) fn is_value(e: &Instance) -> bool {
    [
        "DESCRIPTIVE_REPRESENTATION_ITEM",
        "MEASURE_REPRESENTATION_ITEM",
        "VALUE_REPRESENTATION_ITEM",
        "INTEGER_REPRESENTATION_ITEM",
        "REAL_REPRESENTATION_ITEM",
        "BOOLEAN_REPRESENTATION_ITEM",
        "LOGICAL_REPRESENTATION_ITEM",
    ]
    .into_iter()
    .any(|n| e.has(n))
}

/// The name of representation item `e` (empty: none).
pub(super) fn item_name(e: &Instance) -> &str {
    let p = if e.is_complex() {
        e.record("REPRESENTATION_ITEM").unwrap_or(&[])
    } else {
        e.params()
    };
    p.first().and_then(Param::as_str).unwrap_or("")
}

/// The parameter a typed one holds, or itself.
fn bare(p: &Param) -> &Param {
    match p {
        Param::Typed { value, .. } => value,
        p => p,
    }
}

/// A number: an integer where `whole` and it is one, however the file writes it, else a real.
/// `None` when it is not a finite number.
fn number(p: &Param, whole: bool) -> Option<Value> {
    let p = bare(p);
    whole
        .then(|| p.as_i64())
        .flatten()
        .map(Value::Integer)
        .or_else(|| p.as_f64().map(Value::Real))
}

/// The quantity of a measure type (ISO 10303-41 `measure_value`); `None` for one that is
/// [`Quantity::Other`].
fn quantity(name: &str) -> Option<Quantity> {
    Some(match name {
        "LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE" => {
            Quantity::Length
        }
        "PLANE_ANGLE_MEASURE" | "POSITIVE_PLANE_ANGLE_MEASURE" => Quantity::Angle,
        "AREA_MEASURE" => Quantity::Area,
        "VOLUME_MEASURE" => Quantity::Volume,
        "MASS_MEASURE" => Quantity::Mass,
        "TIME_MEASURE" => Quantity::Time,
        "RATIO_MEASURE" | "POSITIVE_RATIO_MEASURE" => Quantity::Ratio,
        "NUMERIC_MEASURE" | "COUNT_MEASURE" | "PARAMETER_VALUE" => Quantity::Number,
        _ => return None,
    })
}

/// Whether `name` is spelt as the entity types that are units are (AP242's `named_unit`,
/// `derived_unit` and their subtypes): a type of no schema so spelt passes. One subtype ends
/// otherwise, `CONVERSION_BASED_UNIT_WITH_OFFSET`. The other types whose names end alike have a
/// unit: `LENGTH_MEASURE_WITH_UNIT`, `GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT`.
fn is_unit(name: &str) -> bool {
    let name = name.strip_suffix("_WITH_OFFSET").unwrap_or(name);
    name.ends_with("_UNIT") && !name.contains("_WITH_") || name.ends_with("CURRENCY")
}

/// What derived unit `e` (`DERIVED_UNIT`, `AREA_UNIT`, `VOLUME_UNIT`) lists as its elements.
/// `None` when it is not one.
pub(super) fn listed(e: &Instance) -> Option<&[Param]> {
    // A derived unit of a kind of its own has them in its own record (`VELOCITY_UNIT((..))`), or as
    // a complex instance in `DERIVED_UNIT`.
    let mut units = e.records().iter().filter(|r| r.name.ends_with("_UNIT"));
    units.find_map(|r| r.params.first()?.as_list())
}

/// The named unit and the exponent of `element`, which derived unit `#id` lists.
///
/// # Errors
/// [`Reason::Dangling`] when it is not in the file, [`Reason::Unread`] when it is no element or
/// one of the two is not there.
pub(super) fn element(ex: &Exchange, id: u64, element: &Param) -> Result<(u64, f64), Reason> {
    let entity = element.as_ref_id().ok_or(Reason::Unread { entity: id })?;
    let e = ex.get(entity).ok_or(Reason::Dangling { entity })?;
    let p = e.record("DERIVED_UNIT_ELEMENT").unwrap_or(&[]);
    let unit = p.first().and_then(Param::as_ref_id);
    let exponent = p.get(1).and_then(Param::as_f64);
    unit.zip(exponent).ok_or(Reason::Unread { entity })
}

/// The elements of derived unit `#id` that a size is worked out from: each named unit with its
/// exponent. `None` when it is not one, has more than [`MAX_ELEMENTS`], or an exponent that is not
/// a whole number up to [`MAX_EXPONENT`]. Its name has no such bounds ([`unit_name`]).
fn elements(ex: &Exchange, id: u64) -> Option<Vec<(u64, i32)>> {
    let list = listed(ex.get(id)?)?;
    if list.len() > MAX_ELEMENTS {
        return None;
    }
    list.iter()
        .map(|p| {
            let (unit, exponent) = element(ex, id, p).ok()?;
            let whole = Param::Real(exponent).as_i64()?;
            let within = (-MAX_EXPONENT..=MAX_EXPONENT).contains(&whole);
            Some((unit, i32::try_from(whole).ok().filter(|_| within)?))
        })
        .collect()
}

/// The size of unit `#id` of `quantity`, in the unit that quantity is converted to, which comes
/// with it. `None` where the size is not stated, or the quantity is not converted.
pub(super) fn sized(ex: &Exchange, quantity: &Quantity, id: u64) -> Option<(f64, Unit)> {
    Some(match quantity {
        Quantity::Length => (units::length_mm(ex, id)?, Unit::Millimetre),
        Quantity::Angle => (units::angle_rad(ex, id)?, Unit::Radian),
        Quantity::Area => (power_of_mm(ex, id, 2)?, Unit::SquareMillimetre),
        Quantity::Volume => (power_of_mm(ex, id, 3)?, Unit::CubicMillimetre),
        Quantity::Mass => (units::grams(ex, id)?, Unit::Gram),
        Quantity::Time => (units::seconds(ex, id)?, Unit::Second),
        _ => return None,
    })
}

/// The square or cubic millimetres in unit `#id`, a derived unit of lengths whose sizes are
/// stated and whose exponents add up to `dimension`. Unlike the geometry's reader it takes no
/// unit without a size for a millimetre: such a value is kept as written.
fn power_of_mm(ex: &Exchange, id: u64, dimension: i32) -> Option<f64> {
    let (mut size, mut sum) = (1.0, 0);
    for (unit, exponent) in elements(ex, id)? {
        size *= powi(units::length_mm(ex, unit)?, exponent);
        sum += exponent;
    }
    (sum == dimension && size.is_finite() && size > 0.0).then_some(size)
}

/// The name of unit `#id` as the file gives it ([`stated_name`]), a derived unit's without one
/// from its elements: `kilogram metre^-3`, `second^0.5`. Empty: it has none, as a plain ratio's or
/// one whose label is. `known` keeps the names that units state themselves.
///
/// # Errors
/// [`Reason::TooLong`] past `most` bytes. [`Reason::Dangling`] when the unit, an element or an
/// element's unit is not in the file, and [`Reason::Unread`] when one of these is no unit
/// ([`is_unit`]), an element cannot be read ([`element`]) or a derived unit says nothing: a value is
/// not given as if it had no unit.
fn unit_name(
    ex: &Exchange,
    id: u64,
    most: usize,
    known: &mut BTreeMap<u64, UnitName>,
) -> Result<String, Reason> {
    let mut stated = |id: u64| {
        let name = known.entry(id).or_insert_with(|| {
            let e = ex.get(id).ok_or(Reason::Dangling { entity: id })?;
            if !e.records().iter().any(|r| is_unit(&r.name)) {
                return Err(Reason::Unread { entity: id });
            }
            stated_name(e, most).map(Arc::from)
        });
        name.clone()
    };
    let e = ex.get(id).ok_or(Reason::Dangling { entity: id })?;
    let mut out = stated(id)?.to_string();
    let labelled = e.has("CONTEXT_DEPENDENT_UNIT") || e.has("CONVERSION_BASED_UNIT");
    if labelled || !out.is_empty() {
        return Ok(out);
    }
    for p in listed(e).unwrap_or(&[]) {
        let (unit, exponent) = element(ex, id, p)?;
        let name = stated(unit)?;
        if !out.is_empty() {
            out.push(' ');
        }
        // An element without a name is no reason to give the others as the whole unit.
        out.push_str(if name.is_empty() { "?" } else { &name });
        let power = match Param::Real(exponent).as_i64() {
            Some(1) => String::new(),
            Some(whole) => format!("^{whole}"),
            // The shortest digits that say it, `1e300` among them.
            None => format!("^{exponent:?}"),
        };
        out.push_str(&power);
        if out.len() > most {
            return Err(Reason::TooLong { bytes: out.len() });
        }
    }
    if out.is_empty()
        && let Some(r) = e.records().iter().find(|r| {
            let plain = ["NAMED_UNIT", "DERIVED_UNIT", "RATIO_UNIT"];
            is_unit(&r.name) && !plain.contains(&r.name.as_str())
        })
    {
        // A unit of a kind the file says and no more.
        if r.name.len() > most {
            return Err(Reason::TooLong {
                bytes: r.name.len(),
            });
        }
        out.push_str(&words(&r.name));
    }
    if out.is_empty() && e.has("DERIVED_UNIT") {
        return Err(Reason::Unread { entity: id });
    }
    Ok(out)
}

/// The name unit `e` states itself (empty: none): the label of a conversion based or context
/// dependent one, the prefix and name of an SI unit, also of a derived one with a name
/// (`SI_FORCE_UNIT((..),*,$,.NEWTON.)`).
///
/// # Errors
/// [`Reason::TooLong`] past `most` bytes.
fn stated_name<'a>(e: &'a Instance, most: usize) -> Result<String, Reason> {
    let label = |record: &str| units::declared(e, record)?.first()?.as_str();
    let label = label("CONVERSION_BASED_UNIT").or_else(|| label("CONTEXT_DEPENDENT_UNIT"));
    let mut out = String::new();
    if let Some(label) = label.map(str::trim).filter(|l| !l.is_empty()) {
        if label.len() > most {
            return Err(Reason::TooLong { bytes: label.len() });
        }
        out.push_str(label);
    } else if let Some(si) = e.records().iter().find(|r| {
        // Of a complex one it is in `SI_UNIT`, and the record of the derived one is empty.
        r.name.starts_with("SI_") && r.name.ends_with("UNIT") && !r.params.is_empty()
    }) {
        // A prefix given as a text is none STEP knows; the name says it all the same.
        let part = |p: &'a Param| p.as_enum().or_else(|| p.as_str());
        for part in si.params.iter().filter_map(part).take(2) {
            if out.len() + part.len() > most {
                return Err(Reason::TooLong {
                    bytes: out.len() + part.len(),
                });
            }
            out.push_str(&words(part));
        }
    }
    Ok(out)
}

/// A name of the schema as words: `DEGREE_CELSIUS` as `degree celsius`.
fn words(name: &str) -> String {
    name.to_ascii_lowercase().replace('_', " ")
}
