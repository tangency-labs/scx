// Derived from solidcore `solidcore/crates/solidcore-record/src/step/units.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's `crates/step`,
// MIT OR Apache-2.0).
// Upstream record (verbatim from that file):
// The units of a representation context (ISO 10303-41 measures and units, ISO 10303-43
// representation contexts): `GLOBAL_UNIT_ASSIGNED_CONTEXT`'s length and plane angle units and
// `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`'s distance uncertainty, read from a parsed
// [`Exchange`]. Missing or malformed units read as millimetres and radians; nothing here fails.
//
// Changed in solidcorex (research 74 §23): a unit the context does not name is `Unit::Missing`
// and two different ones `Unit::Conflicting`, not millimetres and radians; the uncertainty is the
// largest the context states, with a flag when it states several. A length or plane angle unit
// whose size no record states has no factor, not 1 (scx#292), and neither has a unit whose SI
// prefix STEP does not define; geometry keeps the pin's reading of it, as unprefixed, and says so.
// One function (`reading`) reads the size of a unit for every reader, in a simple instance, whose
// dimensions come first, as in a complex one; a conversion factor is read wherever a complex one
// lists its measure; and a length in radians has no size (scx#436, research 74 §23.10). The unit is
// looked up in what the caller has, the exchange or its list in id order (`Lookup`), and once.
//
// A unit is a factor: millimetres per file length unit, radians per file plane angle unit. An
// SI unit is its prefix times its base (`METRE` = 1000 mm, `RADIAN` = 1 rad); a
// `CONVERSION_BASED_UNIT` is the value of its measure times the factor of the measure's own unit
// (an inch is `LENGTH_MEASURE(25.4)` of millimetres, a degree `PLANE_ANGLE_MEASURE(0.01745…)`
// of radians). Only multiplications: the factor of a degree is the number the file writes, not
// a π computed here (the record computes no geometric quantity, docs/layers.md §4).
//
// Origin: SolidCraft's `crates/step/src/units.rs` and the `Units` type of
// `crates/step/src/read.rs` at `a5b71ca2` (MIT OR Apache-2.0), carried over with their
// behaviour unchanged.
//
// Deviations from SolidCraft: [`Units`] lives here (it was in `read.rs`, which is not carried
// over yet). The nesting bound of a `CONVERSION_BASED_UNIT` chain is the named
// `MAX_CONVERSION_DEPTH` (was the literal 4, now 5). Otherwise only formatting and doc comments on every
// public item.
// Changes: `context` reads its records through `and_then`; the test helper
// `parse` reads through this crate's `parse`. Paths otherwise. Results unchanged.
//! The units of a representation context (ISO 10303-41 measures and units, ISO 10303-43
//! representation contexts): `GLOBAL_UNIT_ASSIGNED_CONTEXT`'s length and plane angle units and
//! `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`'s distance uncertainty, read from a parsed
//! [`Exchange`](crate::Exchange) or its list in id order (each a [`Lookup`]). A unit the context
//! does not name is [`Unit::Missing`], and two different ones are [`Unit::Conflicting`]; nothing is
//! defaulted here, and nothing here fails.
//!
//! A unit is a factor: millimetres per file length unit, radians per file plane angle unit. An
//! SI unit is its prefix times its base (`METRE` = 1000 mm, `RADIAN` = 1 rad); a
//! `CONVERSION_BASED_UNIT` is the value of its measure times the factor of the measure's own unit
//! (an inch is `LENGTH_MEASURE(25.4)` of millimetres, a degree `PLANE_ANGLE_MEASURE(0.01745…)`
//! of radians). Only multiplications: the factor of a degree is the number the file writes, not
//! a π computed here (the record computes no geometric quantity, docs/layers.md §4).
//!
//! Origin: SolidCraft's `crates/step/src/units.rs` and the `Units` type of
//! `crates/step/src/read.rs` at `a5b71ca2` (MIT OR Apache-2.0), carried over with their
//! behaviour unchanged.
//!
//! Deviations from SolidCraft: [`Units`] lives here (it was in `read.rs`, which is not carried
//! over yet). The nesting bound of a `CONVERSION_BASED_UNIT` chain is the named
//! `MAX_CONVERSION_DEPTH` (was the literal 4, now 5). Otherwise only formatting and doc comments on every
//! public item.

use std::collections::BTreeMap;

use crate::exchange::{Instance, Lookup, Param, Record};

/// Most `CONVERSION_BASED_UNIT` links followed from one unit (a unit defined from a unit defined
/// from …); a deeper chain, or a cycle, reads as no unit. (The pin follows four; the PMI's own reader,
/// which this one replaced, followed five.)
const MAX_CONVERSION_DEPTH: usize = 5;

/// The units of a representation context.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Units {
    /// Millimetres per file length unit.
    pub len: f64,
    /// Radians per file plane angle unit.
    pub ang: f64,
}

impl Default for Units {
    /// Millimetres and radians. For a caller that chooses them (an assumption it states, a
    /// test); [`context`] never applies it.
    fn default() -> Self {
        Units { len: 1.0, ang: 1.0 }
    }
}

/// A length unit a file can be written in ([`Writer::in_unit`](crate::write::Writer::in_unit)).
/// Millimetres are what the kernel holds.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum LengthUnit {
    /// The millimetre: what a file is written in unless asked otherwise.
    #[default]
    Millimetre,
    /// The centimetre.
    Centimetre,
    /// The metre.
    Metre,
    /// The inch, 25.4 mm.
    Inch,
    /// The foot, 304.8 mm.
    Foot,
}

impl LengthUnit {
    /// Every unit, in the order a list shows them.
    pub const ALL: [Self; 5] = [
        Self::Millimetre,
        Self::Centimetre,
        Self::Metre,
        Self::Inch,
        Self::Foot,
    ];

    /// How many millimetres one of it is.
    #[must_use]
    pub const fn mm(self) -> f64 {
        match self {
            Self::Millimetre => 1.0,
            Self::Centimetre => 10.0,
            Self::Metre => 1000.0,
            Self::Inch => 25.4,
            Self::Foot => 304.8,
        }
    }

    /// Its symbol: `mm`, `cm`, `m`, `in` or `ft`.
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Millimetre => "mm",
            Self::Centimetre => "cm",
            Self::Metre => "m",
            Self::Inch => "in",
            Self::Foot => "ft",
        }
    }

    /// The unit with this symbol.
    #[must_use]
    pub fn from_symbol(symbol: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|u| u.symbol() == symbol)
    }
}

/// What a representation context says about one kind of unit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Unit {
    /// The context names no unit of this kind that reads as a finite, positive factor.
    #[default]
    Missing,
    /// The context names this factor (millimetres per file length unit, radians per file plane
    /// angle unit), once or several times alike.
    Named(f64),
    /// The context names two different factors.
    Conflicting,
}

impl Unit {
    /// The factor, when the context names exactly one.
    #[must_use]
    pub const fn named(self) -> Option<f64> {
        match self {
            Self::Named(f) => Some(f),
            _ => None,
        }
    }

    /// Record the factor `f` a context names.
    fn name(&mut self, f: f64) {
        *self = match *self {
            Self::Missing => Self::Named(f),
            Self::Named(old) if old == f => Self::Named(old),
            _ => Self::Conflicting,
        };
    }
}

/// Which of a context's two units (an error names the ones at fault).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MissingUnits {
    /// The length unit.
    pub length: bool,
    /// The plane angle unit.
    pub angle: bool,
}

impl MissingUnits {
    /// Whether anything is named.
    #[must_use]
    pub const fn any(self) -> bool {
        self.length || self.angle
    }

    /// "length unit", "plane angle unit" or "length unit or plane angle unit".
    #[must_use]
    pub const fn describe(self) -> &'static str {
        match (self.length, self.angle) {
            (true, true) => "length unit or plane angle unit",
            (false, true) => "plane angle unit",
            _ => "length unit",
        }
    }

    /// The plural of [`MissingUnits::describe`].
    #[must_use]
    pub const fn describe_plural(self) -> &'static str {
        match (self.length, self.angle) {
            (true, true) => "length units and plane angle units",
            (false, true) => "plane angle units",
            _ => "length units",
        }
    }
}

/// Why a context's units cannot be used.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UnitsFault {
    /// The context names no such unit, and none was assumed.
    Missing(MissingUnits),
    /// The context names two different such units.
    Conflicting(MissingUnits),
}

/// A context's distance uncertainty in millimetres.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Uncertainty {
    /// The largest finite, positive one the context states (the file's stated accuracy is the
    /// coarsest it claims); `None` when it states none.
    pub largest: Option<f64>,
    /// The context states several different ones.
    pub several: bool,
}

/// A length or plane angle unit read as if its undefined SI prefix were not there.
#[derive(Clone, Debug, PartialEq)]
pub struct UndefinedPrefix {
    /// The unit the context lists (entity id).
    pub unit: u64,
    /// What it measures: a length or a plane angle.
    pub kind: UnitKind,
    /// The unit whose `SI_UNIT` has the prefix (entity id): `unit` itself, or the one it is a
    /// conversion of.
    pub si: u64,
    /// The prefix as written, without its dots; `None` where it is not an enumeration.
    pub prefix: Option<String>,
    /// The millimetres or radians `unit` is read as.
    pub size: f64,
}

/// What a representation context says about its numbers. Nothing is assumed: see [`Unit`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Context {
    /// The length unit.
    pub length: Unit,
    /// The plane angle unit.
    pub angle: Unit,
    /// Each `UNCERTAINTY_MEASURE_WITH_UNIT` the context lists with a readable value: the value
    /// and the factor of its unit (`None` when it names no unit, or a
    /// length unit of the context's whose size does not read where none of them reads: what the
    /// caller assumes stands in for that unit here too).
    pub distances: Vec<(f64, Option<f64>)>,
    /// The units [`Context::length`] and [`Context::angle`] come from whose SI prefix, their own or
    /// that of the unit they are a conversion of, STEP does not define, as listed. A model needs
    /// some size, so it is read as if the unit had no prefix, as the pin reads it (its
    /// `units::length_unit_note`, #34933); no figure is ([`unit_factor`], [`length_mm`], [`grams`]).
    /// Only where no unit of the kind states its size: beside one that does it is
    /// [`Context::unreadable`].
    pub undefined_prefixes: Vec<UndefinedPrefix>,
    /// The length and plane angle units (entity ids) the context lists whose size does not read,
    /// as listed. They name no factor: another of the kind that reads is the context's.
    pub unreadable: Vec<(UnitKind, u64)>,
    /// The `UNCERTAINTY_MEASURE_WITH_UNIT`s (entity ids) in a unit whose size does not read, or
    /// which the file does not have. How far they reach is not known, so they are in no
    /// [`Context::distances`].
    pub unreadable_distances: Vec<u64>,
}

impl Context {
    /// The distance uncertainty in millimetres. A measure with no factor is in
    /// `length`, the length unit the caller uses (the context's own, or one it assumes); a
    /// product that is not finite and positive is left out.
    #[must_use]
    pub fn uncertainty(&self, length: f64) -> Uncertainty {
        let mut mm: Vec<f64> = self
            .distances
            .iter()
            .map(|&(v, f)| v * f.unwrap_or(length))
            .filter(|t| size(*t))
            .collect();
        mm.sort_by(f64::total_cmp);
        mm.dedup();
        Uncertainty {
            largest: mm.last().copied(),
            several: mm.len() > 1,
        }
    }

    /// The units to read the context's numbers in. A unit the context leaves out is taken
    /// from `assume` (which the caller states; the file's own units always win); with `None`
    /// it is [`UnitsFault::Missing`]. A conflict is [`UnitsFault::Conflicting`] either way.
    /// The second value says which units were assumed.
    ///
    /// # Errors
    /// [`UnitsFault`] as above.
    pub fn units(&self, assume: Option<Units>) -> Result<(Units, MissingUnits), UnitsFault> {
        let conflict = MissingUnits {
            length: self.length == Unit::Conflicting,
            angle: self.angle == Unit::Conflicting,
        };
        if conflict.any() {
            return Err(UnitsFault::Conflicting(conflict));
        }
        let missing = MissingUnits {
            length: self.length == Unit::Missing,
            angle: self.angle == Unit::Missing,
        };
        match (
            self.length.named().or_else(|| assume.map(|a| a.len)),
            self.angle.named().or_else(|| assume.map(|a| a.ang)),
        ) {
            (Some(len), Some(ang)) => Ok((Units { len, ang }, missing)),
            _ => Err(UnitsFault::Missing(missing)),
        }
    }

    /// The length factor of [`Self::units`], also where only the plane angle unit is at fault.
    ///
    /// # Errors
    /// The fault of [`Self::units`] where the length unit has one.
    pub fn length_factor(&self, assume: Option<Units>) -> Result<f64, UnitsFault> {
        match (self.length, assume) {
            (Unit::Named(len), _) | (Unit::Missing, Some(Units { len, .. })) => Ok(len),
            _ => self.units(assume).map(|(units, _)| units.len),
        }
    }
}

/// A unit factor that reads as a size.
fn size(f: f64) -> bool {
    f.is_finite() && f > 0.0
}

/// The factor of an SI prefix (`$`: 1) where it is stated: `None` for one STEP does not define.
#[must_use]
pub fn stated_prefix(p: Option<&Param>) -> Option<f64> {
    match p {
        None | Some(Param::Unset) => Some(1.0),
        Some(p) => prefix_factor(p),
    }
}

/// The SI prefix of unit `#id` as written, without its dots.
fn prefix_name(ex: &impl Lookup, id: u64) -> Option<String> {
    let si = declared(ex.instance(id)?, "SI_UNIT")?;
    si.first()?.as_enum().map(str::to_owned)
}

/// The factor of an SI prefix STEP defines; `None` for any other parameter.
fn prefix_factor(p: &Param) -> Option<f64> {
    Some(match p.as_enum()? {
        "EXA" => 1e18,
        "PETA" => 1e15,
        "TERA" => 1e12,
        "GIGA" => 1e9,
        "MEGA" => 1e6,
        "KILO" => 1e3,
        "HECTO" => 1e2,
        "DECA" => 1e1,
        "DECI" => 1e-1,
        "CENTI" => 1e-2,
        "MILLI" => 1e-3,
        "MICRO" => 1e-6,
        "NANO" => 1e-9,
        "PICO" => 1e-12,
        "FEMTO" => 1e-15,
        "ATTO" => 1e-18,
        _ => return None,
    })
}

/// What a unit measures.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UnitKind {
    /// A `LENGTH_UNIT`, or a unit of the metre whose type does not say what it measures.
    Length,
    /// A `PLANE_ANGLE_UNIT`, or a unit of the radian whose type does not say what it measures.
    Angle,
    /// Any other unit (solid angle, mass, …).
    Other,
}

/// The SI unit a size is stated in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Base {
    Metre,
    Radian,
    Gram,
    Second,
}

impl Base {
    /// The base an `SI_UNIT` with the attributes `si` (prefix, name) names; `None` for one no
    /// reader here takes a size in (a steradian, a kelvin, ...).
    fn of(si: &[Param]) -> Option<Self> {
        match si.get(1).and_then(Param::as_enum)? {
            "METRE" => Some(Self::Metre),
            "RADIAN" => Some(Self::Radian),
            "GRAM" => Some(Self::Gram),
            "SECOND" => Some(Self::Second),
            _ => None,
        }
    }

    /// Its size: millimetres, radians, grams or seconds.
    const fn size(self) -> f64 {
        match self {
            Self::Metre => 1000.0,
            Self::Radian | Self::Gram | Self::Second => 1.0,
        }
    }

    const fn kind(self) -> UnitKind {
        match self {
            Self::Metre => UnitKind::Length,
            Self::Radian => UnitKind::Angle,
            Self::Gram | Self::Second => UnitKind::Other,
        }
    }

    /// Whether unit `e` can be of this size by its type: a length is not so many radians. A unit
    /// whose type says none of the four can.
    fn fits(self, e: &Instance) -> bool {
        [
            ("LENGTH_UNIT", Self::Metre),
            ("PLANE_ANGLE_UNIT", Self::Radian),
            ("MASS_UNIT", Self::Gram),
            ("TIME_UNIT", Self::Second),
        ]
        .into_iter()
        .all(|(name, base)| base == self || !e.has(name))
    }
}

/// The attributes that type `record` of named unit `e` (ISO 10303-41 `named_unit`) declares
/// itself: an `SI_UNIT`'s prefix and name, a `CONVERSION_BASED_UNIT`'s name and factor, a
/// `CONTEXT_DEPENDENT_UNIT`'s name. The dimensions of every named unit are in a complex instance's
/// `NAMED_UNIT`, and come first in a simple one: `SI_UNIT(*,.CENTI.,.METRE.)`. One that leaves them
/// out is read by what is there.
#[must_use]
pub fn declared<'a>(e: &'a Instance, record: &str) -> Option<&'a [Param]> {
    let p = e.record(record)?;
    let own = if record == "CONTEXT_DEPENDENT_UNIT" {
        1
    } else {
        2
    };
    if e.is_complex() || p.len() <= own {
        Some(p)
    } else {
        p.get(1..)
    }
}

/// The value and unit of a conversion factor `m`, and what its record has after them: the record
/// named `...MEASURE_WITH_UNIT` with at least two values, wherever a complex instance lists it, or
/// a simple `MEASURE_REPRESENTATION_ITEM` after its name.
#[must_use]
pub fn measure_record(m: &Instance) -> Option<&[Param]> {
    let mut records = m.records().iter();
    let own = records.find(|r| r.name.ends_with("MEASURE_WITH_UNIT") && r.params.len() >= 2);
    let item = || {
        let item = m.record("MEASURE_REPRESENTATION_ITEM");
        let after = item.filter(|_| !m.is_complex())?.get(1..)?;
        (after.len() >= 2).then_some(after)
    };
    own.map(|r| r.params.as_slice()).or_else(item)
}

/// The value and unit (entity id) of conversion factor `#id`: the first two values of the record
/// named `...MEASURE_WITH_UNIT` that has them, wherever a complex instance lists it, or else of the
/// first record, after the name of a simple `MEASURE_REPRESENTATION_ITEM` that has one.
fn measure(ex: &impl Lookup, id: u64) -> Option<(f64, u64)> {
    let m = ex.instance(id)?;
    let read = |p: &[Param]| Some((p.first()?.as_f64()?, p.get(1)?.as_ref_id()?));
    let mut records = m.records().iter();
    let after_name = || {
        let item = m.name() == "MEASURE_REPRESENTATION_ITEM";
        read(m.params().get(1..).filter(|_| item)?)
    };
    records
        .find_map(|r| read(&r.params).filter(|_| r.name.ends_with("MEASURE_WITH_UNIT")))
        .or_else(|| read(m.params()))
        .or_else(after_name)
}

/// The value and unit (entity id) one of the `CONVERSION_BASED_UNIT` `e` is.
fn conversion(ex: &impl Lookup, e: &Instance) -> Option<(f64, u64)> {
    let factor = declared(e, "CONVERSION_BASED_UNIT")?.get(1)?;
    measure(ex, factor.as_ref_id()?)
}

/// What the records of a unit say of its size.
struct Reading {
    base: Base,
    /// How many millimetres, radians, grams or seconds, by the base.
    size: f64,
    /// The unit (entity id) whose SI prefix STEP does not define, this one or the one it is a
    /// conversion of: `size` is as if it had no prefix.
    undefined: Option<u64>,
}

/// The size of unit `#id`, the instance `e`, by the base it is stated in: of an `SI_UNIT` of the
/// metre, the radian, the gram or the second, or of a `CONVERSION_BASED_UNIT` of a unit that reads, each as a
/// simple or a complex instance. `None` for any other unit, one whose type does not fit the base (a length in
/// radians), a size that is not finite and positive, and a chain of more than
/// `MAX_CONVERSION_DEPTH` conversions, so one that comes back to itself.
///
/// Every reader takes a unit's size from here ([`context`], [`unit_factor`], [`length_mm`],
/// [`angle_rad`], [`grams`], [`seconds`]), so that the geometry, the PMI, the validation properties and the materials of a file
/// agree. Only [`context`] takes one with an undefined prefix, and says so; to the others the file
/// states no size there ([`stated`]).
fn reading(ex: &impl Lookup, id: u64, e: &Instance, depth: usize) -> Option<Reading> {
    if depth > MAX_CONVERSION_DEPTH {
        return None;
    }
    let read = if let Some(si) = declared(e, "SI_UNIT") {
        let base = Base::of(si)?;
        let prefix = stated_prefix(si.first());
        Reading {
            base,
            size: prefix.unwrap_or(1.0) * base.size(),
            undefined: prefix.is_none().then_some(id),
        }
    } else {
        let (value, of) = conversion(ex, e)?;
        let of = reading(ex, of, ex.instance(of)?, depth + 1)?;
        Reading {
            size: value * of.size,
            ..of
        }
    };
    (size(read.size) && read.base.fits(e)).then_some(read)
}

/// The base and size of unit `#id`, the instance `e`, where the file states them ([`reading`]).
fn stated(ex: &impl Lookup, id: u64, e: &Instance) -> Option<(Base, f64)> {
    let read = reading(ex, id, e, 0).filter(|r| r.undefined.is_none())?;
    Some((read.base, read.size))
}

/// What unit `e` measures by its type; `None` for a unit that has none that says it, as a simple
/// `SI_UNIT` or `CONVERSION_BASED_UNIT`.
fn typed_kind(e: &Instance) -> Option<UnitKind> {
    let plain = |r: &Record| {
        matches!(
            r.name.as_str(),
            "NAMED_UNIT" | "SI_UNIT" | "CONVERSION_BASED_UNIT"
        )
    };
    if e.has("LENGTH_UNIT") {
        Some(UnitKind::Length)
    } else if e.has("PLANE_ANGLE_UNIT") {
        Some(UnitKind::Angle)
    } else {
        (!e.records().iter().all(plain)).then_some(UnitKind::Other)
    }
}

/// What unit `e` measures: by its type, or, where it has none that says it, by its SI unit or
/// that of the unit it is converted from. That holds whether or not its size reads.
fn kind_of(ex: &impl Lookup, e: &Instance) -> UnitKind {
    let mut next = Some(e);
    for _ in 0..=MAX_CONVERSION_DEPTH {
        let Some(e) = next else { break };
        if let Some(kind) = typed_kind(e) {
            return kind;
        }
        if let Some(si) = declared(e, "SI_UNIT") {
            return Base::of(si).map_or(UnitKind::Other, Base::kind);
        }
        next = conversion(ex, e).and_then(|(_, of)| ex.instance(of));
    }
    UnitKind::Other
}

/// A unit's kind and size: millimetres for lengths, radians for plane angles (1 for anything
/// else, times the values of the conversions to it; nobody reads it). `None` when `#id` is not an
/// entity, or is a length or plane angle whose size the file does not state: an `SI_UNIT` of
/// another base (one that is not its kind's included) or with a prefix STEP does not define, a
/// unit with neither an `SI_UNIT` nor a `CONVERSION_BASED_UNIT` record, a conversion of any of
/// these, or one whose measure cannot be read or is not finite and positive.
pub fn unit_factor(ex: &impl Lookup, id: u64) -> Option<(UnitKind, f64)> {
    let e = ex.instance(id)?;
    let kind = kind_of(ex, e);
    let factor = match kind {
        UnitKind::Length | UnitKind::Angle => stated(ex, id, e).map(|(_, f)| f),
        UnitKind::Other => unread_factor(ex, id, e, 0),
    };
    Some((kind, factor?))
}

/// The factor of a unit that is neither a length nor a plane angle, as the pin has it.
fn unread_factor(ex: &impl Lookup, id: u64, e: &Instance, depth: usize) -> Option<f64> {
    if depth > MAX_CONVERSION_DEPTH {
        return None;
    }
    if e.has("SI_UNIT") || !e.has("CONVERSION_BASED_UNIT") {
        return Some(match stated(ex, id, e) {
            Some((Base::Metre | Base::Radian, f)) => f,
            _ => 1.0,
        });
    }
    let (value, of) = conversion(ex, e)?;
    Some(value * unread_factor(ex, of, ex.instance(of)?, depth + 1)?).filter(|f| size(*f))
}

/// The millimetres in length unit `#id`, when its size is stated ([`unit_factor`]). `None` for a
/// unit that is not a length, or one whose size is not stated: a quantity never guesses a size.
#[must_use]
pub fn length_mm(ex: &impl Lookup, id: u64) -> Option<f64> {
    match unit_factor(ex, id)? {
        (UnitKind::Length, mm) => Some(mm),
        _ => None,
    }
}

/// The radians in plane angle unit `#id`, when its size is stated, as [`length_mm`] reads a length.
#[must_use]
pub fn angle_rad(ex: &impl Lookup, id: u64) -> Option<f64> {
    match unit_factor(ex, id)? {
        (UnitKind::Angle, rad) => Some(rad),
        _ => None,
    }
}

/// The grams in mass unit `#id` (ISO 10303-41 `mass_unit`; the pin's `units::grams`, #25702): an
/// `SI_UNIT` of the gram with its prefix (a kilogram is 1000), or a `CONVERSION_BASED_UNIT` of a
/// mass unit (a pound given as 0.45359237 kg). `None` for a unit that is not a mass, or one whose
/// size cannot be read.
#[must_use]
pub fn grams(ex: &impl Lookup, id: u64) -> Option<f64> {
    in_si(ex, id, "MASS_UNIT", Base::Gram)
}

/// The seconds in time unit `#id` (ISO 10303-41 `time_unit`), read as [`grams`] reads a mass: a
/// minute given as 60 s is 60.
#[must_use]
pub fn seconds(ex: &impl Lookup, id: u64) -> Option<f64> {
    in_si(ex, id, "TIME_UNIT", Base::Second)
}

/// The size of unit `#id` by `base`, where its type is `kind` or it has none that says what it
/// measures: [`grams`], [`seconds`].
fn in_si(ex: &impl Lookup, id: u64, kind: &str, base: Base) -> Option<f64> {
    let e = ex
        .instance(id)
        .filter(|e| e.has(kind) || typed_kind(e).is_none())?;
    stated(ex, id, e)
        .filter(|(b, _)| *b == base)
        .map(|(_, f)| f)
}

/// The length and plane angle units (entity ids) the representation context `#id` lists, in its
/// order. Of each kind those whose type says it (a `LENGTH_UNIT`); where the context lists none,
/// those without such a type that measure it (`SI_UNIT(*,.MILLI.,.METRE.)`), which beside one that
/// has it are not taken for a second unit of the context.
#[must_use]
pub fn listed(ex: &impl Lookup, id: u64) -> Vec<(UnitKind, u64)> {
    let context = ex.instance(id);
    let units = context.map_or_else(Vec::new, |e| listed_by(ex, e));
    units.into_iter().map(|u| (u.kind, u.id)).collect()
}

/// A length or plane angle unit a context lists.
#[derive(Clone, Copy)]
struct Listed<'a> {
    kind: UnitKind,
    id: u64,
    unit: &'a Instance,
}

/// [`listed`], of the context `e`.
fn listed_by<'a>(ex: &'a impl Lookup, e: &Instance) -> Vec<Listed<'a>> {
    let units: Vec<(Listed<'a>, bool)> = assigned(e, "GLOBAL_UNIT_ASSIGNED_CONTEXT")
        .unwrap_or(&[])
        .iter()
        .filter_map(|p| {
            let id = p.as_ref_id()?;
            let unit = ex.instance(id)?;
            let kind = kind_of(ex, unit);
            Some((Listed { kind, id, unit }, typed_kind(unit).is_some()))
        })
        .collect();
    let any_typed = |kind| units.iter().any(|(u, typed)| *typed && u.kind == kind);
    let lengths = any_typed(UnitKind::Length);
    let angles = any_typed(UnitKind::Angle);
    units
        .into_iter()
        .filter(|(u, typed)| match u.kind {
            UnitKind::Length => *typed || !lengths,
            UnitKind::Angle => *typed || !angles,
            UnitKind::Other => false,
        })
        .map(|(u, _)| u)
        .collect()
}

/// The list that type `record` of the representation context `e` declares: the first value, also of
/// a simple instance that leaves its identifier and type out, or the one after those two.
fn assigned<'a>(e: &'a Instance, record: &str) -> Option<&'a [Param]> {
    let p = e.record(record)?;
    let whole = || p.get(2).filter(|_| !e.is_complex())?.as_list();
    p.first()?.as_list().or_else(whole)
}

/// The units and uncertainty of the representation context `#id` (nothing named when `#id` is
/// not an entity or lists no readable unit).
///
/// Each unit `GLOBAL_UNIT_ASSIGNED_CONTEXT` lists that reads as a finite, positive length or
/// plane angle factor is named for its kind: [`Unit::Named`] for one factor (listed once or
/// several times alike), [`Unit::Conflicting`] for two different ones; a kind it names no
/// unit of is [`Unit::Missing`]. Units with an SI prefix STEP does not define count only for a
/// kind no other unit of which reads ([`Context::undefined_prefixes`]). Each
/// `UNCERTAINTY_MEASURE_WITH_UNIT` that `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT` lists with a readable value is kept for
/// [`Context::uncertainty`], unless its unit is of another dimension than length (an angle
/// uncertainty is no distance tolerance, as the pin's since #23899) or of a size that does not
/// read ([`Context::unreadable_distances`]).
#[must_use]
pub fn context(ex: &impl Lookup, id: u64) -> Context {
    let mut c = Context::default();
    let Some(e) = ex.instance(id) else { return c };
    let mut undefined = Vec::new();
    for Listed { kind, id, unit } in listed_by(ex, e) {
        match reading(ex, id, unit, 0) {
            Some(Reading {
                size,
                undefined: Some(si),
                ..
            }) => undefined.push(UndefinedPrefix {
                unit: id,
                kind,
                si,
                prefix: prefix_name(ex, si),
                size,
            }),
            Some(r) if kind == UnitKind::Length => c.length.name(r.size),
            Some(r) => c.angle.name(r.size),
            None => c.unreadable.push((kind, id)),
        }
    }
    // Beside a unit that states its size, one that does not is left out.
    let named = (c.length != Unit::Missing, c.angle != Unit::Missing);
    for u in undefined {
        let (unit, beside) = match u.kind {
            UnitKind::Length => (&mut c.length, named.0),
            _ => (&mut c.angle, named.1),
        };
        if beside {
            c.unreadable.push((u.kind, u.unit));
        } else {
            unit.name(u.size);
            c.undefined_prefixes.push(u);
        }
    }
    let Some(uncertainties) = assigned(e, "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") else {
        return c;
    };
    // The context's own length units that state no size: what each is read as, or `None` where only
    // an assumption can size it.
    let mut own: BTreeMap<u64, Option<f64>> = BTreeMap::new();
    if c.length == Unit::Missing {
        let lengths = c.unreadable.iter().filter(|u| u.0 == UnitKind::Length);
        own.extend(lengths.map(|&(_, unit)| (unit, None)));
    }
    own.extend(c.undefined_prefixes.iter().map(|u| (u.unit, Some(u.size))));
    for uid in uncertainties.iter().filter_map(Param::as_ref_id) {
        let Some(m) = ex.instance(uid) else { continue };
        let Some(v) = m.params().first().and_then(Param::as_f64) else {
            continue;
        };
        let Some(unit) = m.params().get(1).and_then(Param::as_ref_id) else {
            c.distances.push((v, None));
            continue;
        };
        // An angle or other dimension cannot describe a distance tolerance, whether or not its
        // size reads.
        let e = ex.instance(unit);
        if e.is_some_and(|e| kind_of(ex, e) != UnitKind::Length) {
            continue;
        }
        // A size the file states, or the one the context's own unit is read as.
        match (e.and_then(|e| stated(ex, unit, e)), own.get(&unit)) {
            (Some((_, f)), _) => c.distances.push((v, Some(f))),
            (None, Some(&f)) => c.distances.push((v, f)),
            (None, None) => c.unreadable_distances.push(uid),
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Exchange;
    use std::f64::consts::PI;
    use std::fmt::Write as _;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// Millimetres, radians and steradians as SolidCraft's writer and its topology tests
    /// (`crates/step/src/topology_tests.rs`, `file`) write them.
    const MM: &str = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
         #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
         #3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());";

    fn parse(data: &str) -> Exchange {
        let t = format!(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
        );
        match crate::parse(&t) {
            Ok(p) => p.exchange,
            Err(e) => panic!("{}\n{t}", e.one_line()),
        }
    }

    const MM_RAD: Units = Units { len: 1.0, ang: 1.0 };

    /// The units of `c` when it names both, else the fault with no assumption.
    fn units_of(c: &Context) -> Units {
        c.units(None).expect("both named").0
    }

    /// A context `#100` with the units `units` and the uncertainties `unc` (entity ids).
    fn ctx(data: &str, units: &str, unc: &str) -> Context {
        let c = format!(
            "#100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({unc}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT(({units}))REPRESENTATION_CONTEXT('',''));"
        );
        context(&parse(&format!("{data}{c}")), 100)
    }

    #[test]
    fn solidcraft_file_context() {
        // SolidCraft's topology test file: mm, rad, sr and an uncertainty of 1e-7 mm.
        let c = ctx(
            &format!(
                "{MM}#4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#1,'distance_accuracy_value','');"
            ),
            "#1,#2,#3",
            "#4",
        );
        assert_eq!(units_of(&c), MM_RAD);
        // 1e-7 times MILLI (1e-3) times METRE (1000 mm).
        assert_eq!(c.uncertainty(1.0).largest, Some(1e-7 * (1e-3 * 1000.0)));
    }

    #[test]
    fn si_prefixes() {
        for (prefix, mm) in [
            (".MILLI.", 1e-3 * 1000.0),
            ("$", 1000.0),
            (".MICRO.", 1e-6 * 1000.0),
            (".CENTI.", 1e-2 * 1000.0),
            (".KILO.", 1e3 * 1000.0),
        ] {
            let c = ctx(
                &format!("#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.METRE.));"),
                "#1",
                "",
            );
            assert_eq!(c.length, Unit::Named(mm), "{prefix}");
            assert_eq!(c.angle, Unit::Missing, "{prefix}");
            assert_eq!(c.uncertainty(1.0).largest, None, "{prefix}");
        }
        // The products the table defines: a millimetre is exactly 1, a metre 1000.
        assert_eq!(1e-3 * 1000.0, 1.0);
        let ex = parse("#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MICRO.,.METRE.));");
        assert_eq!(unit_factor(&ex, 1), Some((UnitKind::Length, 1e-6 * 1000.0)));
        // A milliradian.
        let ex = parse("#1=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.MILLI.,.RADIAN.));");
        assert_eq!(unit_factor(&ex, 1), Some((UnitKind::Angle, 1e-3)));
    }

    #[test]
    fn inches_and_degrees() {
        // An inch as 25.4 mm, a degree as π/180 rad (written as the shortest decimal of
        // PI / 180, so it reads as exactly that double).
        let data = format!(
            "{MM}#10=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
             #11=(CONVERSION_BASED_UNIT('INCH',#10)LENGTH_UNIT()NAMED_UNIT(#12));\
             #12=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\
             #13=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#2);\
             #14=(CONVERSION_BASED_UNIT('DEGREE',#13)NAMED_UNIT(#15)PLANE_ANGLE_UNIT());\
             #15=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);"
        );
        let c = ctx(&data, "#11,#14,#3", "");
        assert_eq!(
            c.units(None).unwrap().0,
            Units {
                len: 25.4,
                ang: PI / 180.0
            }
        );
        // An inch defined from metres: 0.0254 times 1000 mm.
        let c = ctx(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #10=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.0254),#1);\
             #11=(CONVERSION_BASED_UNIT('INCH',#10)LENGTH_UNIT()NAMED_UNIT(*));",
            "#11",
            "",
        );
        assert_eq!(c.length, Unit::Named(0.0254 * 1000.0));
        // A foot defined from the inch: a chain of two conversions, 12 times 25.4 mm.
        let c = ctx(
            &format!(
                "{data}#20=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#11);\
                 #21=(CONVERSION_BASED_UNIT('FOOT',#20)LENGTH_UNIT()NAMED_UNIT(*));"
            ),
            "#21",
            "",
        );
        assert_eq!(c.length, Unit::Named(12.0 * 25.4));
    }

    #[test]
    fn missing_or_broken_units_are_missing_not_mm_and_rad() {
        // No such context, or a context without units.
        assert_eq!(context(&parse(MM), 100), Context::default());
        assert_eq!(context(&parse(MM), 1), Context::default());
        assert_eq!(Context::default().length, Unit::Missing);
        assert_eq!(Context::default().angle, Unit::Missing);
        for (data, units) in [
            // Dangling references.
            ("", "#7,#8"),
            // A conversion whose measure is missing, unreadable, zero, negative or infinite.
            (
                "#1=(CONVERSION_BASED_UNIT('INCH',#9)LENGTH_UNIT()NAMED_UNIT(*));",
                "#1",
            ),
            (
                "#2=(NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.)LENGTH_UNIT());\
                 #3=LENGTH_MEASURE_WITH_UNIT($,#2);\
                 #1=(CONVERSION_BASED_UNIT('INCH',#3)LENGTH_UNIT()NAMED_UNIT(*));",
                "#1",
            ),
            (
                "#2=(NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.)LENGTH_UNIT());\
                 #3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.),#2);\
                 #1=(CONVERSION_BASED_UNIT('INCH',#3)LENGTH_UNIT()NAMED_UNIT(*));",
                "#1",
            ),
            (
                "#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
                 #3=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(-1.),#2);\
                 #1=(CONVERSION_BASED_UNIT('DEGREE',#3)PLANE_ANGLE_UNIT()NAMED_UNIT(*));",
                "#1",
            ),
            (
                "#2=(NAMED_UNIT(*)SI_UNIT(.EXA.,.METRE.)LENGTH_UNIT());\
                 #3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E300),#2);\
                 #1=(CONVERSION_BASED_UNIT('BIG',#3)LENGTH_UNIT()NAMED_UNIT(*));",
                "#1",
            ),
            // A conversion that refers to itself: the depth bound ends it.
            (
                "#3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#1);\
                 #1=(CONVERSION_BASED_UNIT('LOOP',#3)LENGTH_UNIT()NAMED_UNIT(*));",
                "#1",
            ),
            // Units that are neither lengths nor plane angles.
            (MM, "#3"),
            // An empty list.
            (MM, ""),
        ] {
            let c = ctx(data, units, "");
            assert_eq!(c.length, Unit::Missing, "{data} / {units}");
            assert_eq!(c.angle, Unit::Missing, "{data} / {units}");
            // Nothing is defaulted: only an assumption the caller states is used.
            assert_eq!(
                c.units(None),
                Err(UnitsFault::Missing(MissingUnits {
                    length: true,
                    angle: true
                }))
            );
        }
        // An SI unit with an unknown base has no factor: it is refused, not read as 1.
        for (kind, base) in [("LENGTH_UNIT", "FURLONG"), ("PLANE_ANGLE_UNIT", "TURN")] {
            let data = format!("#1=({kind}()NAMED_UNIT(*)SI_UNIT(.MILLI.,.{base}.));");
            let ex = parse(&data);
            assert_eq!(unit_factor(&ex, 1), None, "{base}");
            let c = ctx(&data, "#1", "");
            assert_eq!(
                (c.length, c.angle),
                (Unit::Missing, Unit::Missing),
                "{base}"
            );
        }
        // Known bases still read exactly, and a unit of another kind is not refused.
        let ex = parse(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
             #3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());",
        );
        assert_eq!(unit_factor(&ex, 1), Some((UnitKind::Length, 1e-3 * 1000.0)));
        assert_eq!(unit_factor(&ex, 2), Some((UnitKind::Angle, 1.0)));
        assert_eq!(unit_factor(&ex, 3), Some((UnitKind::Other, 1.0)));
        // A measure named in an unknown-base unit is left out, not read in the context's.
        let c = ctx(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.FURLONG.));\
             #3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-03),#2,'d','');",
            "#1",
            "#3",
        );
        assert_eq!(c.uncertainty(1000.0).largest, None);
        assert_eq!(c.unreadable_distances, [3]);
        // A unit list that is not a list.
        let ex = parse(&format!(
            "{MM}#100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT(#1)REPRESENTATION_CONTEXT('',''));"
        ));
        assert_eq!(context(&ex, 100), Context::default());
        // A broken length unit leaves the readable angle unit in place.
        let c = ctx(
            "#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.MILLI.,.RADIAN.));\
             #1=(CONVERSION_BASED_UNIT('INCH',#9)LENGTH_UNIT()NAMED_UNIT(*));",
            "#1,#2",
            "",
        );
        assert_eq!(c.length, Unit::Missing);
        assert_eq!(c.angle, Unit::Named(1e-3));
        // The caller's assumption fills only what is missing.
        let inch = Units {
            len: 25.4,
            ang: 0.5,
        };
        assert_eq!(
            c.units(Some(inch)),
            Ok((
                Units {
                    len: 25.4,
                    ang: 1e-3
                },
                MissingUnits {
                    length: true,
                    angle: false
                }
            ))
        );
    }

    /// scx#292: a length or plane angle unit whose size no record this reader knows states, or
    /// which is a conversion of one, is no unit. It was read as 1 mm or 1 rad.
    #[test]
    fn a_unit_of_no_stated_size_is_missing() {
        for (kind, base) in [("LENGTH_UNIT", "METRE"), ("PLANE_ANGLE_UNIT", "RADIAN")] {
            for unit in [
                format!("({kind}()NAMED_UNIT(*)WIBBLE_UNIT($,.{base}.))"),
                format!("({kind}()NAMED_UNIT(*))"),
                format!("(CONTEXT_DEPENDENT_UNIT('u'){kind}()NAMED_UNIT(*))"),
            ] {
                // `#1`, `#3` a conversion of it, and `#5` of the same with no record of its kind.
                let other = unit.replace(&format!("{kind}()"), "");
                let data = format!(
                    "#1={unit};#2=MEASURE_WITH_UNIT(RATIO_MEASURE(25.4),#1);\
                     #3=(CONVERSION_BASED_UNIT('INCH',#2){kind}()NAMED_UNIT(*));\
                     #4=MEASURE_WITH_UNIT(RATIO_MEASURE(25.4),#6);#6={other};\
                     #5=(CONVERSION_BASED_UNIT('INCH',#4){kind}()NAMED_UNIT(*));"
                );
                let ex = parse(&data);
                for id in [1, 3, 5] {
                    assert_eq!(unit_factor(&ex, id), None, "#{id} of {data}");
                    assert_eq!(length_mm(&ex, id), None, "#{id} of {data}");
                    let c = ctx(&data, &format!("#{id}"), "");
                    assert_eq!(
                        (c.length, c.angle),
                        (Unit::Missing, Unit::Missing),
                        "#{id} of {data}"
                    );
                    let of = match kind {
                        "LENGTH_UNIT" => UnitKind::Length,
                        _ => UnitKind::Angle,
                    };
                    assert_eq!(c.unreadable, [(of, id)], "#{id} of {data}");
                }
            }
        }
        // Another kind keeps its factor of 1, and a conversion of it the number it states.
        let ex = parse(
            "#1=(MASS_UNIT()NAMED_UNIT(*)WIBBLE_UNIT(.KILO.,.GRAM.));\
             #2=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.45359237),#1);\
             #3=(CONVERSION_BASED_UNIT('POUND',#2)MASS_UNIT()NAMED_UNIT(*));",
        );
        assert_eq!(unit_factor(&ex, 1), Some((UnitKind::Other, 1.0)));
        assert_eq!(unit_factor(&ex, 3), Some((UnitKind::Other, 0.45359237)));
    }

    /// A prefix STEP does not define leaves the size unstated (scx#292): of the unit itself, of a
    /// conversion of it, and of a mass. A context in such a unit is read as if it had none, and
    /// names it (`undefined_prefixes`).
    #[test]
    fn an_undefined_si_prefix_states_no_size() {
        let ex = parse(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));\
             #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
             #3=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));\
             #4=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.BOGUS.,.RADIAN.));\
             #5=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.5),#4);\
             #6=(CONVERSION_BASED_UNIT('HALF',#5)NAMED_UNIT(*)PLANE_ANGLE_UNIT());\
             #7=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.GRAM.));\
             #8=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(453.59237),#7);\
             #9=(CONVERSION_BASED_UNIT('POUND',#8)MASS_UNIT()NAMED_UNIT(*));\
             #10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT('MILLI',.METRE.));\
             #11=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(*,.METRE.));\
             #12=(NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));",
        );
        for id in [1, 3, 4, 6, 10, 11, 12] {
            assert_eq!(unit_factor(&ex, id), None, "#{id}");
        }
        assert_eq!((grams(&ex, 7), grams(&ex, 9)), (None, None));
        let read = |listed: &str, uncertainty: &str| {
            let c = ctx(
                &format!(
                    "{MM}#4=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.BOGUS.,.RADIAN.));\
                     #5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));\
                     #6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);\
                     #7=(CONVERSION_BASED_UNIT('INCH',#6)LENGTH_UNIT()NAMED_UNIT(*));\
                     #20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.5),{uncertainty},'d','');"
                ),
                listed,
                "#20",
            );
            let named: Vec<_> = (c.undefined_prefixes.iter())
                .map(|u| {
                    (
                        u.unit,
                        u.si,
                        u.kind,
                        u.prefix.as_deref() == Some("BOGUS"),
                        u.size,
                    )
                })
                .collect();
            (c.length, c.angle, named, c.distances)
        };
        let (length, angle) = (UnitKind::Length, UnitKind::Angle);
        let (mm, none) = (Unit::Named(1.0), Unit::Missing);
        let inch = 25.4 * 1000.0;
        assert_eq!(
            read("#1,#4", "#1"),
            (
                mm,
                mm,
                vec![(4, 4, angle, true, 1.0)],
                vec![(0.5, Some(1.0))]
            )
        );
        let named = vec![(7, 5, length, true, inch)];
        assert_eq!(
            read("#7", "#7"),
            (Unit::Named(inch), none, named, vec![(0.5, Some(inch))])
        );
        // The uncertainty's unit alone: how far it reaches is not known, so it is left out.
        assert_eq!(read("#1", "#5"), (mm, none, vec![], vec![]));
        // The context's own length unit, also where an uncertainty is in another such unit.
        let metre = Unit::Named(1000.0);
        let named = vec![(5, 5, length, true, 1000.0)];
        let own = vec![(0.5, Some(1000.0))];
        assert_eq!(read("#5", "#5"), (metre, none, named.clone(), own));
        assert_eq!(read("#5", "#7"), (metre, none, named, vec![]));
    }

    /// Conversions that lead back to themselves, or too far, have no size with or without an
    /// undefined prefix, and end.
    #[test]
    fn a_cycle_of_conversions_ends() {
        let mut data = String::from("#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));");
        for i in 1..=6 {
            let (m, u) = (10 * i, 10 * i + 1);
            let of = if i == 1 { 1 } else { u - 10 };
            write!(
                data,
                "#{m}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{of});\
                 #{u}=(CONVERSION_BASED_UNIT('two',#{m})LENGTH_UNIT()NAMED_UNIT(*));"
            )
            .unwrap();
        }
        data += "#80=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#81);\
                 #81=(CONVERSION_BASED_UNIT('two',#80)LENGTH_UNIT()NAMED_UNIT(*));";
        // Five conversions are followed, the bound, and a sixth is not.
        let deepest = 10 * MAX_CONVERSION_DEPTH as u64 + 1;
        let c = ctx(&data, &format!("#{deepest}"), "");
        assert_eq!(c.length, Unit::Named(32.0 * 1000.0));
        assert_eq!(c.undefined_prefixes[0].si, 1);
        for unit in [deepest + 10, 61, 81] {
            let c = ctx(&data, &format!("#{unit}"), "");
            assert_eq!(c.length, Unit::Missing, "#{unit}");
            assert_eq!(c.unreadable, [(UnitKind::Length, unit)]);
            assert_eq!(length_mm(&parse(&data), unit), None, "#{unit}");
        }
    }

    /// A length unit with an undefined prefix gives way to one that states its size, whichever
    /// is listed first, and is named either way (finding 5051135921). Two of them must agree.
    #[test]
    fn an_undefined_prefix_is_named_beside_another_length_unit() {
        let units = "#4=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));\
             #6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);\
             #7=(CONVERSION_BASED_UNIT('INCH',#6)LENGTH_UNIT()NAMED_UNIT(*));\
             #8=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #9=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.WIBBLE.,.METRE.));";
        let metre = Unit::Named(1000.0);
        let ids = |ids: &[u64]| ids.to_vec();
        for (listed, length, undefined, unreadable) in [
            ("#5,#8", metre, ids(&[]), ids(&[5])),
            ("#8,#5", metre, ids(&[]), ids(&[5])),
            ("#4,#5", Unit::Named(1.0), ids(&[]), ids(&[5])),
            ("#7,#4", Unit::Named(1.0), ids(&[]), ids(&[7])),
            ("#5,#9", metre, ids(&[5, 9]), ids(&[])),
            ("#5,#7", Unit::Conflicting, ids(&[5, 7]), ids(&[])),
            ("#8", metre, ids(&[]), ids(&[])),
        ] {
            let c = ctx(units, listed, "");
            let of = |v: &[(UnitKind, u64)]| v.iter().map(|u| u.1).collect::<Vec<_>>();
            let named: Vec<u64> = c.undefined_prefixes.iter().map(|u| u.unit).collect();
            assert_eq!(
                (c.length, named, of(&c.unreadable)),
                (length, undefined, unreadable),
                "{listed}"
            );
        }
    }

    #[test]
    fn two_different_units_conflict() {
        let c = ctx(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #3=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));",
            "#1,#2,#3,#3",
            "",
        );
        assert_eq!(c.length, Unit::Conflicting);
        // The same unit listed twice is one unit.
        assert_eq!(c.angle, Unit::Named(1.0));
        let fault = UnitsFault::Conflicting(MissingUnits {
            length: true,
            angle: false,
        });
        assert_eq!(c.units(None), Err(fault));
        assert_eq!(c.units(Some(Units::default())), Err(fault));
    }

    #[test]
    fn conversion_depth_is_bounded() {
        // #1 is millimetres; #2..=#7 each 2 of the one before, so #(1+k) is 2^k mm and
        // MAX_CONVERSION_DEPTH links are followed from the unit asked for.
        let mut data = String::from("#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));");
        for k in 2..=7 {
            write!(
                data,
                "#{m}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{p});\
                 #{k}=(CONVERSION_BASED_UNIT('U',#{m})LENGTH_UNIT()NAMED_UNIT(*));",
                m = 100 + k,
                p = k - 1
            )
            .unwrap();
        }
        let ex = parse(&data);
        assert_eq!(unit_factor(&ex, 6), Some((UnitKind::Length, 32.0)));
        assert_eq!(unit_factor(&ex, 7), None);
    }

    #[test]
    fn uncertainty_in_file_units() {
        let inch = format!(
            "{MM}#10=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
             #11=(CONVERSION_BASED_UNIT('INCH',#10)LENGTH_UNIT()NAMED_UNIT(*));"
        );
        // 1e-4 inch is 1e-4 * 25.4 mm.
        let c = ctx(
            &format!("{inch}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#11,'d','');"),
            "#11,#2",
            "#20",
        );
        assert_eq!(c.length, Unit::Named(25.4));
        assert_eq!(c.uncertainty(25.4).largest, Some(1e-4 * 25.4));
        // A measure in metres in an inch context: its own unit, 1e-6 * 1000 mm.
        let c = ctx(
            &format!(
                "{inch}#12=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
                 #20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),#12,'d','');"
            ),
            "#11",
            "#20",
        );
        assert_eq!(c.uncertainty(25.4).largest, Some(1e-6 * 1000.0));
        // A measure that names no unit is in the context's length unit.
        let c = ctx(
            &format!("{inch}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),$,'d','');"),
            "#11",
            "#20",
        );
        assert_eq!(c.uncertainty(25.4).largest, Some(1e-4 * 25.4));
        // And the unit the caller assumes when the context names no length unit.
        let c = ctx(
            "#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),$,'d','');",
            "",
            "#20",
        );
        assert_eq!(c.length, Unit::Missing);
        assert_eq!(c.uncertainty(25.4).largest, Some(1e-4 * 25.4));
        // The largest one listed is the stated accuracy, and several is said.
        let c = ctx(
            &format!(
                "{MM}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.E-04),#1,'d','');\
                 #21=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#1,'d','');"
            ),
            "#1",
            "#20,#21",
        );
        let u = c.uncertainty(1.0);
        assert_eq!(u.largest, Some(2e-4 * (1e-3 * 1000.0)));
        assert!(u.several);
        // Equal ones are one.
        let c = ctx(
            &format!(
                "{MM}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#1,'d','');\
                 #21=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#1,'d','');"
            ),
            "#1",
            "#20,#21",
        );
        assert!(!c.uncertainty(1.0).several);
    }

    /// #23899 (pin d0ca331962): an angle or solid angle uncertainty is no distance tolerance.
    #[test]
    fn uncertainty_of_another_dimension_is_left_out() {
        let data = format!(
            "{MM}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#1,'distance','');\
             #21=UNCERTAINTY_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.1),#2,'angle','');\
             #22=UNCERTAINTY_MEASURE_WITH_UNIT(SOLID_ANGLE_MEASURE(0.2),#3,'solid angle','');"
        );
        let u = ctx(&data, "#1,#2,#3", "#20,#21,#22").uncertainty(1.0);
        assert_eq!((u.largest, u.several), (Some(1e-4), false));
        assert_eq!(
            ctx(&data, "#1,#2,#3", "#21,#22").uncertainty(1.0).largest,
            None
        );
        assert_eq!(
            ctx(&data, "#1,#2,#3", "#21,#20").uncertainty(1.0).largest,
            Some(1e-4)
        );
        // So is an angle whose unit cannot be read: it does not turn into a length.
        for unit in ["WIBBLE_UNIT($,.RADIAN.)", "SI_UNIT($,.TURN.)"] {
            let c = ctx(
                &format!(
                    "{MM}#4=(NAMED_UNIT(*)PLANE_ANGLE_UNIT(){unit});\
                     #21=UNCERTAINTY_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.1),#4,'angle','');"
                ),
                "#1,#2,#3",
                "#21",
            );
            assert_eq!(c.uncertainty(1.0).largest, None, "{unit}");
        }
    }

    /// An uncertainty in a unit of its own that states no size is not read in the context's: in
    /// metres the 0.001 would be 1 mm, and neither that nor 0.001 mm is in the file.
    #[test]
    fn uncertainty_in_a_unit_of_no_stated_size_is_left_out() {
        for unit in [
            "(CONTEXT_DEPENDENT_UNIT('u')LENGTH_UNIT()NAMED_UNIT(*))",
            "(LENGTH_UNIT()NAMED_UNIT(*))",
            "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.FURLONG.))",
            "(CONVERSION_BASED_UNIT('INCH',#99)LENGTH_UNIT()NAMED_UNIT(*))",
            // The file has no `#4`.
            "",
        ] {
            let four = if unit.is_empty() {
                String::new()
            } else {
                format!("#4={unit};")
            };
            let data = format!(
                "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));{four}\
                 #20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-03),#4,'d','');\
                 #21=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),$,'d','');"
            );
            let c = ctx(&data, "#1", "#20");
            assert_eq!(c.length, Unit::Named(1000.0), "{unit}");
            assert_eq!(c.uncertainty(1000.0), Uncertainty::default(), "{unit}");
            assert_eq!(c.unreadable_distances, [20], "{unit}");
            // Beside one that names no unit, which is the context's.
            let c = ctx(&data, "#1", "#20,#21");
            assert_eq!(c.uncertainty(1000.0).largest, Some(1e-6 * 1000.0), "{unit}");
            assert!(!c.uncertainty(1000.0).several, "{unit}");
            assert_eq!(c.unreadable_distances, [20], "{unit}");
        }
    }

    /// In the context's own unit that does not read, an uncertainty is in what the caller assumes
    /// for that unit; where another of the context's reads, nothing is assumed and it is left out.
    #[test]
    fn uncertainty_in_the_context_s_unreadable_unit_is_in_the_assumed_one() {
        let data = "#1=(LENGTH_UNIT()NAMED_UNIT(*));\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-03),#1,'d','');";
        let c = ctx(data, "#1", "#20");
        assert_eq!(c.uncertainty(25.4).largest, Some(1e-3 * 25.4));
        assert_eq!(c.unreadable_distances, []);
        let c = ctx(data, "#1,#2", "#20");
        assert_eq!(c.uncertainty(1.0).largest, None);
        assert_eq!(c.unreadable_distances, [20]);
    }

    /// A unit that reads wins over those of its kind that do not, in any order, and they are
    /// listed; two different ones that read still conflict.
    #[test]
    fn an_unreadable_unit_beside_a_readable_one_is_listed() {
        let data = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #3=(LENGTH_UNIT()NAMED_UNIT(*));\
             #4=(CONTEXT_DEPENDENT_UNIT('u')LENGTH_UNIT()NAMED_UNIT(*));";
        let (three, four) = ((UnitKind::Length, 3), (UnitKind::Length, 4));
        for (units, length, unreadable) in [
            ("#1", Unit::Named(1e-2 * 1000.0), vec![]),
            ("#1,#3", Unit::Named(1e-2 * 1000.0), vec![three]),
            ("#4,#1,#3", Unit::Named(1e-2 * 1000.0), vec![four, three]),
            ("#4,#3", Unit::Missing, vec![four, three]),
            ("#1,#3,#2", Unit::Conflicting, vec![three]),
        ] {
            let c = ctx(data, units, "");
            assert_eq!((c.length, c.unreadable), (length, unreadable), "{units}");
        }
    }

    #[test]
    fn uncertainty_zero_negative_or_infinite_is_none() {
        for v in ["0.", "-1.E-04", "1.E300"] {
            // In exametres (1e21 mm): 0, negative, and 1e300 * 1e21 mm, which is infinite.
            let c = ctx(
                &format!(
                    "{MM}#12=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.EXA.,.METRE.));\
                     #20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({v}),#12,'d','');"
                ),
                "#1",
                "#20",
            );
            assert_eq!(c.uncertainty(1.0).largest, None, "{v}");
        }
        // A bad one beside a good one is left out.
        let c = ctx(
            &format!(
                "{MM}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#1,'d','');\
                 #21=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.),#1,'d','');"
            ),
            "#1",
            "#20,#21",
        );
        assert_eq!(c.uncertainty(1.0).largest, Some(1e-4 * (1e-3 * 1000.0)));
        // One without a readable value, or a dangling reference, is skipped.
        let c = ctx(
            &format!(
                "{MM}#20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),#1,'d','');\
                 #21=UNCERTAINTY_MEASURE_WITH_UNIT($,#1,'d','');"
            ),
            "#1",
            "#20,#21,#99",
        );
        assert_eq!(c.uncertainty(1.0).largest, Some(1e-4 * (1e-3 * 1000.0)));
    }

    /// A length unit whose `SI_UNIT` names the radian (or an angle unit naming the metre), or that
    /// is converted from an angle, has no size. The pin's
    /// `a_unit_whose_si_base_is_not_its_kind_has_no_strict_size` (#25702) has geometry read it at
    /// the base's: a length of so many radians as so many millimetres.
    #[test]
    fn a_unit_whose_si_base_is_not_its_kind_has_no_size() {
        let ex = parse(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.));\
             #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.MILLI.,.METRE.));\
             #3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#1);\
             #4=(CONVERSION_BASED_UNIT('two',#3)LENGTH_UNIT()NAMED_UNIT(*));\
             #5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #6=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
             #7=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#6);\
             #8=(CONVERSION_BASED_UNIT('two',#7)LENGTH_UNIT()NAMED_UNIT(*));",
        );
        for id in [1, 2, 4, 8] {
            assert_eq!(unit_factor(&ex, id), None, "#{id}");
            assert_eq!(length_mm(&ex, id), None, "#{id}");
        }
        // A centimetre: 1e-2 of 1000 mm.
        assert_eq!(length_mm(&ex, 5), Some(1e-2 * 1000.0));
        assert_eq!(length_mm(&ex, 6), None);
    }

    /// A prefix STEP does not define states no size for [`length_mm`], nor for a conversion of
    /// such a unit.
    #[test]
    fn an_unknown_prefix_has_no_strict_size() {
        let ex = parse(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));\
             #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#1);\
             #3=(CONVERSION_BASED_UNIT('two',#2)LENGTH_UNIT()NAMED_UNIT(*));\
             #4=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));",
        );
        assert_eq!(length_mm(&ex, 1), None);
        assert_eq!(length_mm(&ex, 3), None);
        assert_eq!(length_mm(&ex, 4), Some(1000.0));
    }

    /// An inch whose conversion factor is a complex instance listing an empty
    /// `LENGTH_MEASURE_WITH_UNIT()` before the `MEASURE_WITH_UNIT` that holds 25.4 of a
    /// millimetre is read from its measure record, 25.4 x (1e-3 x 1000 mm), by geometry as by a
    /// density. In the pin's `a_complex_inch_factor_is_read_for_a_density_and_not_for_geometry`
    /// (#25702) geometry reads the first record, which has no value.
    #[test]
    fn a_complex_inch_factor_is_read_wherever_it_lists_its_measure() {
        let ex = parse(
            "#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #6=(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5));\
             #7=(CONVERSION_BASED_UNIT('INCH',#6)LENGTH_UNIT()NAMED_UNIT(#8));\
             #8=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);",
        );
        let inch = 25.4 * (1e-3 * 1000.0);
        assert_eq!(length_mm(&ex, 7), Some(inch));
        assert_eq!(unit_factor(&ex, 7), Some((UnitKind::Length, inch)));
    }

    /// Mass units: a kilogram is 1000 g, a gram 1 g, a pound given as 0.45359237 kg is that many
    /// thousand grams, also through a complex factor listing its measure record last; a length,
    /// an `SI_UNIT` of another base and a mass with no stated size have no grams.
    #[test]
    fn grams_of_mass_units() {
        let ex = parse(
            "#1=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT(.KILO.,.GRAM.));\
             #2=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT($,.GRAM.));\
             #3=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.45359237),#1);\
             #4=(CONVERSION_BASED_UNIT('POUND',#3)MASS_UNIT()NAMED_UNIT(*));\
             #5=(MASS_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(MASS_MEASURE(0.45359237),#1)REPRESENTATION_ITEM('pound'));\
             #6=(CONVERSION_BASED_UNIT('POUND',#5)MASS_UNIT()NAMED_UNIT(*));\
             #7=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #8=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #9=(CONTEXT_DEPENDENT_UNIT('lump')MASS_UNIT()NAMED_UNIT(*));",
        );
        assert_eq!(grams(&ex, 1), Some(1e3));
        assert_eq!(grams(&ex, 2), Some(1.0));
        assert_eq!(grams(&ex, 4), Some(0.45359237 * 1e3));
        assert_eq!(grams(&ex, 6), Some(0.45359237 * 1e3));
        for id in [7, 8, 9, 99] {
            assert_eq!(grams(&ex, id), None, "#{id}");
        }
    }

    /// The SI unit `si` of type `of` as a complex and a simple instance, and the two again without
    /// the type and without the dimensions.
    fn si_forms(of: &str, si: &str) -> [String; 4] {
        [
            format!("({of}()NAMED_UNIT(*)SI_UNIT({si}))"),
            format!("SI_UNIT(*,{si})"),
            format!("(NAMED_UNIT(*)SI_UNIT({si}))"),
            format!("SI_UNIT({si})"),
        ]
    }

    /// The dimensions of a named unit are the first attribute of a simple instance and in
    /// `NAMED_UNIT` in a complex one: the size is the same (scx#436). `SI_UNIT(*,.CENTI.,.METRE.)`
    /// was read as a unit of the base `CENTI`, so that an inch of 2.54 of it had no size, and as
    /// one without a prefix by PMI.
    #[test]
    fn a_unit_has_one_size_in_a_simple_and_a_complex_instance() {
        let degree = PI / 180.0;
        for (kind, of, si, value, size) in [
            (UnitKind::Length, "LENGTH_UNIT", "$,.METRE.", 0.0254, 25.4),
            (
                UnitKind::Length,
                "LENGTH_UNIT",
                ".CENTI.,.METRE.",
                2.54,
                25.4,
            ),
            (
                UnitKind::Length,
                "LENGTH_UNIT",
                ".MILLI.,.METRE.",
                25.4,
                25.4,
            ),
            (
                UnitKind::Length,
                "LENGTH_UNIT",
                ".MICRO.,.METRE.",
                25400.0,
                25.4,
            ),
            (
                UnitKind::Angle,
                "PLANE_ANGLE_UNIT",
                "$,.RADIAN.",
                degree,
                degree,
            ),
            (
                UnitKind::Angle,
                "PLANE_ANGLE_UNIT",
                ".MILLI.,.RADIAN.",
                1e3 * degree,
                degree,
            ),
        ] {
            for base in si_forms(of, si) {
                for unit in [
                    format!("(CONVERSION_BASED_UNIT('U',#2){of}()NAMED_UNIT(#9))"),
                    "CONVERSION_BASED_UNIT(#9,'U',#2)".to_owned(),
                ] {
                    for factor in [
                        format!("MEASURE_WITH_UNIT(RATIO_MEASURE({value:?}),#1)"),
                        format!("(A()MEASURE_WITH_UNIT(RATIO_MEASURE({value:?}),#1))"),
                        format!("MEASURE_REPRESENTATION_ITEM('u',RATIO_MEASURE({value:?}),#1)"),
                    ] {
                        // `#5` is 12 of `#3`, itself converted.
                        let data = format!(
                            "#1={base};#2={factor};#3={unit};\
                             #4=MEASURE_WITH_UNIT(RATIO_MEASURE(12.),#3);\
                             #5=CONVERSION_BASED_UNIT(#9,'TWELVE',#4);"
                        );
                        let ex = parse(&data);
                        for (id, size) in [(1, size / value), (3, size), (5, 12.0 * size)] {
                            let is = |got: f64| (got - size).abs() <= 1e-12 * size;
                            let got = unit_factor(&ex, id);
                            assert!(
                                got.is_some_and(|(k, f)| k == kind && is(f)),
                                "#{id} of {data}: {got:?}"
                            );
                            let c = ctx(&data, &format!("#{id}"), "");
                            let named = match kind {
                                UnitKind::Length => c.length.named(),
                                _ => c.angle.named(),
                            };
                            assert!(named.is_some_and(is), "#{id} of {data}: {c:?}");
                        }
                    }
                }
            }
        }
        // Grams, of a unit that is one or whose type says nothing.
        for base in si_forms("MASS_UNIT", ".KILO.,.GRAM.") {
            let ex = parse(&format!(
                "#1={base};#2=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.45359237),#1);\
                 #3=CONVERSION_BASED_UNIT(#9,'POUND',#2);\
                 #4=(LENGTH_UNIT()NAMED_UNIT(*)CONVERSION_BASED_UNIT('POUND',#2));"
            ));
            let pound = Some(0.45359237 * 1e3);
            assert_eq!((grams(&ex, 1), grams(&ex, 3)), (Some(1e3), pound), "{base}");
            assert_eq!((grams(&ex, 4), length_mm(&ex, 4)), (None, None), "{base}");
        }
    }

    /// A unit whose size cannot be told has none in either form, and the context names it where
    /// it can tell what it measures; nothing stands for it, not even 1.
    #[test]
    fn a_simple_unit_of_no_stated_size_is_missing() {
        let length = (UnitKind::Length, 1);
        for (unit, unreadable) in [
            // A base of another quantity, or none.
            ("SI_UNIT(*,.CENTI.,.STERADIAN.)", vec![]),
            ("SI_UNIT(*,.CENTI.,.FURLONG.)", vec![]),
            ("SI_UNIT(*,.METRE.,.CENTI.)", vec![]),
            ("SI_UNIT(*)", vec![]),
            // Converted from a solid angle, from nothing, and from itself.
            ("CONVERSION_BASED_UNIT(#9,'U',#4)", vec![]),
            // A length in radians.
            (
                "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.))",
                vec![length],
            ),
            ("CONVERSION_BASED_UNIT(#9,'U',#99)", vec![]),
            ("CONVERSION_BASED_UNIT(#9,'U',#2)", vec![]),
            ("CONVERSION_BASED_UNIT(#9,'U',#6)", vec![]),
            ("CONVERSION_BASED_UNIT(#9,'U')", vec![]),
            ("CONTEXT_DEPENDENT_UNIT(#9,'U')", vec![]),
        ] {
            // `#3` and `#5` are 25.4 of the unit, `#4` is 3 of a steradian, and `#6` is 2 of `#5`.
            let data = format!(
                "#1={unit};#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
                 #3=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));\
                 #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(3.),#8);\
                 #8=SI_UNIT(*,$,.STERADIAN.);\
                 #5=CONVERSION_BASED_UNIT(#9,'V',#2);\
                 #6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#5);"
            );
            let ex = parse(&data);
            let c = ctx(&data, "#1", "");
            assert_eq!(
                (c.length, c.angle),
                (Unit::Missing, Unit::Missing),
                "{unit}"
            );
            assert_eq!(
                (c.unreadable, c.undefined_prefixes),
                (unreadable, vec![]),
                "{unit}"
            );
            for id in [1, 3] {
                assert_eq!((length_mm(&ex, id), grams(&ex, id)), (None, None), "{unit}");
            }
            // Converted to a length, it is one of no stated size.
            assert_eq!(unit_factor(&ex, 3), None, "{unit}");
            let c = ctx(&data, "#3", "");
            assert_eq!(
                (c.length, c.unreadable),
                (Unit::Missing, vec![(UnitKind::Length, 3)])
            );
        }
    }

    /// A simple unit with an undefined prefix, and a conversion of one, states no size either, and
    /// the context that has no other reads it as if it had none and names it.
    #[test]
    fn a_simple_unit_with_an_undefined_prefix_is_named_as_a_complex_one() {
        let (length, angle) = (UnitKind::Length, UnitKind::Angle);
        for (unit, kind, prefix, size) in [
            ("SI_UNIT(*,.WIBBLE.,.METRE.)", length, Some("WIBBLE"), 1e3),
            ("SI_UNIT(*,'MILLI',.METRE.)", length, None, 1e3),
            ("SI_UNIT(*,.WIBBLE.,.RADIAN.)", angle, Some("WIBBLE"), 1.0),
        ] {
            let data = format!(
                "#1={unit};#2=MEASURE_WITH_UNIT(RATIO_MEASURE(25.4),#1);\
                 #3=CONVERSION_BASED_UNIT(#9,'U',#2);"
            );
            let ex = parse(&data);
            for (id, size) in [(1, size), (3, 25.4 * size)] {
                assert_eq!(unit_factor(&ex, id), None, "{unit}");
                let c = ctx(&data, &format!("#{id}"), "");
                let named = UndefinedPrefix {
                    unit: id,
                    kind,
                    si: 1,
                    prefix: prefix.map(str::to_owned),
                    size,
                };
                assert_eq!(c.undefined_prefixes, [named], "{unit}");
                let named = if kind == length { c.length } else { c.angle };
                assert_eq!((named, c.unreadable), (Unit::Named(size), vec![]), "{unit}");
            }
        }
    }

    /// The bound on conversions holds in the simple form.
    #[test]
    fn conversion_depth_is_bounded_in_the_simple_form() {
        let mut data = String::from("#1=SI_UNIT(*,.MILLI.,.METRE.);");
        for k in 2..=8 {
            write!(
                data,
                "#{m}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{p});\
                 #{k}=CONVERSION_BASED_UNIT(#9,'U',#{m});",
                m = 100 + k,
                p = k - 1
            )
            .unwrap();
        }
        let ex = parse(&data);
        assert_eq!(unit_factor(&ex, 6), Some((UnitKind::Length, 32.0)));
        assert_eq!((length_mm(&ex, 7), length_mm(&ex, 8)), (None, None));
    }

    /// Beside a `LENGTH_UNIT` an SI unit without a type is not a second length unit of the
    /// context: the file reads as it did.
    #[test]
    fn a_context_s_typed_unit_is_its_unit() {
        let data = format!("{MM}#5=SI_UNIT(*,$,.METRE.);#6=SI_UNIT(*,.CENTI.,.METRE.);");
        for (units, length) in [
            ("#5,#1", Unit::Named(1e-3 * 1000.0)),
            ("#1,#5", Unit::Named(1e-3 * 1000.0)),
            ("#5,#2", Unit::Named(1000.0)),
            ("#5,#5", Unit::Named(1000.0)),
            ("#5,#6", Unit::Conflicting),
        ] {
            let c = ctx(&data, units, "");
            assert_eq!((c.length, c.unreadable), (length, vec![]), "{units}");
        }
        let ex = parse(&format!(
            "{data}#100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#3,#5,#2,#1))REPRESENTATION_CONTEXT('',''));"
        ));
        assert_eq!(
            listed(&ex, 100),
            [(UnitKind::Angle, 2), (UnitKind::Length, 1)]
        );
        assert_eq!(listed(&ex, 1), []);
        assert_eq!(listed(&ex, 99), []);
    }

    /// A context that is nothing else is a simple instance, its identifier and type first.
    #[test]
    fn a_context_of_units_alone_names_them() {
        let ex = parse(&format!(
            "{MM}#100=GLOBAL_UNIT_ASSIGNED_CONTEXT('','',(#1,#2,#3));"
        ));
        assert_eq!(units_of(&context(&ex, 100)), MM_RAD);
        assert_eq!(
            listed(&ex, 100),
            [(UnitKind::Length, 1), (UnitKind::Angle, 2)]
        );
    }

    /// A simple context may leave its identifier and type out, and its units and its uncertainties
    /// are read all the same: a file in centimetres is not taken for one that names no unit.
    #[test]
    fn a_context_is_read_with_and_without_its_identifier_and_type() {
        let data = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
             #5=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-4),#1,'d','');";
        for before in ["", "'','',", "$,$,"] {
            let ex = parse(&format!(
                "{data}#3=GLOBAL_UNIT_ASSIGNED_CONTEXT({before}(#1,#2));\
                 #4=GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT({before}(#5));"
            ));
            let c = context(&ex, 3);
            let cm = 1e-2 * 1000.0;
            assert_eq!(
                (c.length, c.angle),
                (Unit::Named(cm), Unit::Named(1.0)),
                "{before}"
            );
            assert_eq!(
                listed(&ex, 3),
                [(UnitKind::Length, 1), (UnitKind::Angle, 2)]
            );
            assert_eq!(context(&ex, 4).distances, [(1e-4, Some(cm))], "{before}");
            assert_eq!(listed(&ex, 4), []);
        }
        // The identifier and type of a complex one are in its REPRESENTATION_CONTEXT.
        let ex = parse(&format!(
            "{data}#3=(GLOBAL_UNIT_ASSIGNED_CONTEXT('','',(#1,#2))REPRESENTATION_CONTEXT('',''));"
        ));
        assert_eq!(context(&ex, 3), Context::default());
    }

    /// A conversion factor's value and unit in the forms that leave something out.
    #[test]
    fn a_conversion_factor_is_read_with_and_without_its_name() {
        for factor in [
            "MEASURE_REPRESENTATION_ITEM('inch',LENGTH_MEASURE(2.54),#1)",
            "MEASURE_REPRESENTATION_ITEM(LENGTH_MEASURE(2.54),#1)",
            "(MEASURE_REPRESENTATION_ITEM(LENGTH_MEASURE(2.54),#1)MEASURE_WITH_UNIT($,$))",
            "LENGTH_MEASURE_WITH_UNIT(2.54,#1)",
        ] {
            let ex = parse(&format!(
                "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));#2={factor};\
                 #3=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));"
            ));
            assert_eq!(length_mm(&ex, 3), Some(2.54 * (1e-2 * 1000.0)), "{factor}");
        }
    }

    /// An uncertainty in a simple SI unit is a distance: it was left out as one of another kind.
    #[test]
    fn uncertainty_in_a_simple_unit_is_in_that_unit() {
        let data = format!(
            "{MM}#5=SI_UNIT(*,.MICRO.,.METRE.);#6=SI_UNIT(*,.MILLI.,.RADIAN.);\
             #20=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.5),#5,'d','');\
             #21=UNCERTAINTY_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.5),#6,'a','');"
        );
        for units in ["#1", "#5"] {
            let c = ctx(&data, units, "#20,#21");
            let u = c.uncertainty(1.0);
            assert_eq!((u.largest, u.several), (Some(0.5 * (1e-6 * 1000.0)), false));
        }
    }

    /// The attributes a unit's type declares, after the dimensions a simple instance has first.
    #[test]
    fn a_unit_s_own_attributes_are_after_its_dimensions() {
        let ex = parse(
            "#1=SI_UNIT(*,.CENTI.,.METRE.);\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #3=CONVERSION_BASED_UNIT(#9,'INCH',#8);\
             #4=(CONVERSION_BASED_UNIT('INCH',#8)LENGTH_UNIT()NAMED_UNIT(#9));\
             #5=CONTEXT_DEPENDENT_UNIT(#9,'PIXEL');\
             #6=(CONTEXT_DEPENDENT_UNIT('PIXEL')LENGTH_UNIT()NAMED_UNIT(#9));",
        );
        for (simple, complex, record) in [
            (1, 2, "SI_UNIT"),
            (3, 4, "CONVERSION_BASED_UNIT"),
            (5, 6, "CONTEXT_DEPENDENT_UNIT"),
        ] {
            let of = |id| declared(ex.get(id).unwrap(), record);
            assert!(of(complex).is_some_and(|p| !p.is_empty()), "{record}");
            assert_eq!(of(simple), of(complex), "{record}");
            assert_eq!(declared(ex.get(simple).unwrap(), "NAMED_UNIT"), None);
        }
    }

    /// Looks up what the wrapped one does, and counts how often it is asked.
    struct Counted<'a, L> {
        of: &'a L,
        asked: AtomicUsize,
    }

    impl<L: Lookup> Lookup for Counted<'_, L> {
        fn instance(&self, id: u64) -> Option<&Instance> {
            self.asked.fetch_add(1, Ordering::Relaxed);
            self.of.instance(id)
        }
    }

    impl<L> Counted<'_, L> {
        /// How often it was asked since the last call.
        fn asks(&self) -> usize {
            self.asked.swap(0, Ordering::Relaxed)
        }
    }

    /// Checks the sizes of the units of the file below, looked up in `ex`, and how many instances
    /// each asks for.
    fn asks_as_few_as_it_can(ex: &impl Lookup) {
        let ex = Counted {
            of: ex,
            asked: AtomicUsize::new(0),
        };
        let length = |mm| Some((UnitKind::Length, mm));
        // Each unit, its size and how many instances are asked for.
        for (id, size, asks) in [
            (1, length(1.0), 1),
            (11, length(25.4), 3),
            (21, length(12.0 * 25.4), 5),
            (4, length(1e-2 * 1000.0), 1),
            (31, length(2.54 * (1e-2 * 1000.0)), 5),
            (3, Some((UnitKind::Other, 1.0)), 1),
            (999, None, 1),
        ] {
            assert_eq!(unit_factor(&ex, id), size, "#{id}");
            assert_eq!(ex.asks(), asks, "#{id}");
        }
        assert_eq!(grams(&ex, 41), Some(500.0));
        assert_eq!(ex.asks(), 3);
        // The context, its three units with the four instances the foot is converted from, the
        // uncertainty and its unit.
        let c = context(&ex, 100);
        assert_eq!(ex.asks(), 1 + 3 + 4 + 2);
        assert_eq!(units_of(&c).len, 12.0 * 25.4);
        assert_eq!(c.uncertainty(1.0).largest, Some(0.01));
        assert_eq!(listed(&ex, 100).len(), 2);
        assert_eq!(ex.asks(), 1 + 3);
    }

    /// A unit is asked for once, with the factors and units it is converted from, in what the
    /// caller has: the exchange, or its list in id order, which is as quick in a file of many DATA
    /// sections. One whose type does not say what it measures is followed twice.
    #[test]
    fn a_unit_asks_for_as_few_instances_in_many_sections_as_in_one() {
        const N: usize = 500;
        let mut fillers = String::new();
        for k in 0..N {
            write!(fillers, "#{}=X('{}');", 1000 + k, "x".repeat(60)).unwrap();
        }
        // The units come last, the ones they are converted from after them.
        let data = format!(
            "{fillers}#100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#101))GLOBAL_UNIT_ASSIGNED_CONTEXT((#21,#2,#3))\
             REPRESENTATION_CONTEXT('',''));\
             #101=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.01),#1,'','');\
             #41=(CONVERSION_BASED_UNIT('POUND',#40)MASS_UNIT()NAMED_UNIT(*));\
             #40=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.5),#5);\
             #5=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT(.KILO.,.GRAM.));\
             #31=CONVERSION_BASED_UNIT(*,'INCH',#30);\
             #30=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#4);\
             #4=SI_UNIT(*,.CENTI.,.METRE.);\
             #21=(CONVERSION_BASED_UNIT('FOOT',#20)LENGTH_UNIT()NAMED_UNIT(*));\
             #20=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#11);\
             #11=(CONVERSION_BASED_UNIT('INCH',#10)LENGTH_UNIT()NAMED_UNIT(*));\
             #10=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);{MM}"
        );
        let one = parse(&data);
        let many = parse(&data.replace(";#", ";\nENDSEC;\nDATA;\n#"));
        assert_eq!((one.sections.len(), many.sections.len()), (1, N + 15));
        asks_as_few_as_it_can(&one);
        asks_as_few_as_it_can(&one.in_id_order());
        asks_as_few_as_it_can(&many);
        asks_as_few_as_it_can(&many.in_id_order());
    }

    /// A unit that is a simple instance has the dimensions first and no type of its kind. Its size
    /// is that of the complex one, with that type or without it. Geometry reads
    /// the same size.
    #[test]
    fn a_simple_unit_has_the_size_of_the_complex_one() {
        let ex = parse(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #2=(NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #3=SI_UNIT(*,.CENTI.,.METRE.);\
             #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#3);\
             #5=(CONVERSION_BASED_UNIT('INCH',#4)LENGTH_UNIT()NAMED_UNIT(#99));\
             #6=CONVERSION_BASED_UNIT(#99,'INCH',#4);\
             #7=SI_UNIT(*,$,.RADIAN.);\
             #8=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.5),#7);\
             #9=CONVERSION_BASED_UNIT(#99,'half',#8);\
             #10=SI_UNIT(*,.KILO.,.GRAM.);\
             #11=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.5),#10);\
             #12=CONVERSION_BASED_UNIT(#99,'half',#11);\
             #13=SI_UNIT(*,.MILLI.,.SECOND.);\
             #14=SI_UNIT(*,.KILOO.,.METRE.);\
             #15=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #16=SI_UNIT(.CENTI.,.METRE.);\
             #99=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);",
        );
        let centimetre = 1e-2 * 1000.0;
        for id in [1, 2, 3] {
            assert_eq!(length_mm(&ex, id), Some(centimetre), "#{id}");
        }
        for id in [5, 6] {
            assert_eq!(length_mm(&ex, id), Some(2.54 * centimetre), "#{id}");
        }
        assert_eq!(
            (angle_rad(&ex, 7), angle_rad(&ex, 9)),
            (Some(1.0), Some(0.5))
        );
        assert_eq!((grams(&ex, 10), grams(&ex, 12)), (Some(1e3), Some(500.0)));
        assert_eq!(seconds(&ex, 13), Some(1e-3));
        // Of another kind, or with a prefix STEP does not define.
        assert_eq!(length_mm(&ex, 16), Some(centimetre));
        for id in [7, 9, 10, 12, 13, 14, 15] {
            assert_eq!(length_mm(&ex, id), None, "#{id}");
        }
        for id in [3, 6, 7, 13] {
            assert_eq!(grams(&ex, id), None, "#{id}");
        }
        assert_eq!(unit_factor(&ex, 1), Some((UnitKind::Length, centimetre)));
        for (id, mm) in [(3, centimetre), (6, 2.54 * centimetre)] {
            assert_eq!(unit_factor(&ex, id), Some((UnitKind::Length, mm)), "#{id}");
        }
    }

    /// The factor of a conversion as a measure item: a simple one has its name first, a complex one
    /// its value and unit in a record of their own. Geometry reads both.
    #[test]
    fn a_measure_item_is_a_factor() {
        let ex = parse(
            "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\
             #2=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.54),#1);\
             #3=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
             MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#1)REPRESENTATION_ITEM(''));\
             #4=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT($,.GRAM.));\
             #5=MEASURE_REPRESENTATION_ITEM('',MASS_MEASURE(28.),#4);\
             #6=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.54));\
             #12=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));\
             #13=(CONVERSION_BASED_UNIT('INCH',#3)LENGTH_UNIT()NAMED_UNIT(*));\
             #15=(CONVERSION_BASED_UNIT('OUNCE',#5)MASS_UNIT()NAMED_UNIT(*));\
             #16=(CONVERSION_BASED_UNIT('INCH',#6)LENGTH_UNIT()NAMED_UNIT(*));",
        );
        let inch = 2.54 * (1e-2 * 1000.0);
        assert_eq!(length_mm(&ex, 12), Some(inch));
        assert_eq!(length_mm(&ex, 13), Some(inch));
        assert_eq!(grams(&ex, 15), Some(28.0));
        assert_eq!(length_mm(&ex, 16), None);
        for id in [12, 13] {
            assert_eq!(
                unit_factor(&ex, id),
                Some((UnitKind::Length, inch)),
                "#{id}"
            );
        }
        assert_eq!(unit_factor(&ex, 16), None);
    }

    /// Time units: a second is 1 s, a millisecond 1e-3 s, a minute given as 60 s and an hour given
    /// as 60 of those minutes; a mass, a time naming the gram and one with no stated size have no
    /// seconds.
    #[test]
    fn seconds_of_time_units() {
        let ex = parse(
            "#1=(NAMED_UNIT(*)SI_UNIT($,.SECOND.)TIME_UNIT());\
             #2=(NAMED_UNIT(*)SI_UNIT(.MILLI.,.SECOND.)TIME_UNIT());\
             #3=TIME_MEASURE_WITH_UNIT(TIME_MEASURE(60.),#1);\
             #4=(CONVERSION_BASED_UNIT('MINUTE',#3)NAMED_UNIT(*)TIME_UNIT());\
             #5=TIME_MEASURE_WITH_UNIT(TIME_MEASURE(60.),#4);\
             #6=(CONVERSION_BASED_UNIT('HOUR',#5)NAMED_UNIT(*)TIME_UNIT());\
             #7=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT($,.GRAM.));\
             #8=(NAMED_UNIT(*)SI_UNIT($,.GRAM.)TIME_UNIT());\
             #9=(CONTEXT_DEPENDENT_UNIT('shift')NAMED_UNIT(*)TIME_UNIT());",
        );
        assert_eq!(seconds(&ex, 1), Some(1.0));
        assert_eq!(seconds(&ex, 2), Some(1e-3));
        assert_eq!(seconds(&ex, 4), Some(60.0));
        assert_eq!(seconds(&ex, 6), Some(3600.0));
        for id in [7, 8, 9, 99] {
            assert_eq!(seconds(&ex, id), None, "#{id}");
        }
    }

    /// Plane angle units: a radian is 1, a degree the number the file gives; a length, an angle
    /// naming the metre and one with no stated size have no radians.
    #[test]
    fn radians_of_plane_angle_units() {
        let ex = parse(
            "#1=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\
             #2=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925),#1);\
             #3=(CONVERSION_BASED_UNIT('DEGREE',#2)NAMED_UNIT(*)PLANE_ANGLE_UNIT());\
             #4=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
             #5=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.MILLI.,.METRE.));\
             #6=(CONTEXT_DEPENDENT_UNIT('turn')NAMED_UNIT(*)PLANE_ANGLE_UNIT());",
        );
        assert_eq!(angle_rad(&ex, 1), Some(1.0));
        assert_eq!(angle_rad(&ex, 3), Some(0.0174532925));
        for id in [4, 5, 6, 99] {
            assert_eq!(angle_rad(&ex, id), None, "#{id}");
        }
    }

    /// A prefix STEP does not define leaves the size of a length, an angle, a mass and a time
    /// unstated, also of a unit converted to one of these. For geometry it has none either
    /// ([`an_undefined_si_prefix_states_no_size`]).
    #[test]
    fn a_prefix_step_does_not_define_states_no_size() {
        for prefix in [".KILOO.", "'MILLI'", "1.", "*"] {
            let ex = parse(&format!(
                "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.METRE.));\
                 #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
                 #3=(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(*));\
                 #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#3);\
                 #5=(CONVERSION_BASED_UNIT('FOOT',#4)LENGTH_UNIT()NAMED_UNIT(*));\
                 #6=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT({prefix},.RADIAN.));\
                 #7=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.5),#6);\
                 #8=(CONVERSION_BASED_UNIT('HALF',#7)NAMED_UNIT(*)PLANE_ANGLE_UNIT());\
                 #9=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.GRAM.));\
                 #10=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(453.59237),#9);\
                 #11=(CONVERSION_BASED_UNIT('POUND',#10)MASS_UNIT()NAMED_UNIT(*));\
                 #12=(NAMED_UNIT(*)SI_UNIT({prefix},.SECOND.)TIME_UNIT());\
                 #13=TIME_MEASURE_WITH_UNIT(TIME_MEASURE(60.),#12);\
                 #14=(CONVERSION_BASED_UNIT('MINUTE',#13)NAMED_UNIT(*)TIME_UNIT());",
            ));
            for id in [1, 3, 5] {
                assert_eq!(length_mm(&ex, id), None, "#{id} {prefix}");
            }
            for id in [6, 8] {
                assert_eq!(angle_rad(&ex, id), None, "#{id} {prefix}");
            }
            assert_eq!((grams(&ex, 9), grams(&ex, 11)), (None, None), "{prefix}");
            assert_eq!(
                (seconds(&ex, 12), seconds(&ex, 14)),
                (None, None),
                "{prefix}"
            );
            assert_eq!(unit_factor(&ex, 1), None, "{prefix}");
        }
    }
}
