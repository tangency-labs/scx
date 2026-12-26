// Written for solidcorex. Apache-2.0.
//! What the units of a file measure, and which of a context's units is that of a value: by the
//! names of their types, their SI name or their conversion factor, and where none of these says
//! it by their dimension, whether or not their size can be worked out.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::units;

use super::value::{Quantity, SIZED, element, listed, sized};
use super::{MAX_KNOWN_NAME, Reason};

/// The exponents of a dimension: of length, mass, time, electric current, temperature, amount of
/// substance and luminous intensity (ISO 10303-41 `dimensional_exponents`).
type Dimension = [f64; 7];

/// What the measures of the schema measure ([`measured`]; ISO 10303-41 `measure_value`), each with
/// its dimension. Not a ratio, which files also state a density as, nor the measures without a
/// dimension: a number, a count, a text and a `CONTEXT_DEPENDENT_MEASURE`.
pub(crate) const QUANTITIES: [(&str, [i8; 7]); 32] = [
    ("LENGTH", [1, 0, 0, 0, 0, 0, 0]),
    ("AREA", [2, 0, 0, 0, 0, 0, 0]),
    ("VOLUME", [3, 0, 0, 0, 0, 0, 0]),
    ("MASS", [0, 1, 0, 0, 0, 0, 0]),
    ("TIME", [0, 0, 1, 0, 0, 0, 0]),
    ("PLANE_ANGLE", [0; 7]),
    ("SOLID_ANGLE", [0; 7]),
    ("ABSORBED_DOSE", [2, 0, -2, 0, 0, 0, 0]),
    ("ACCELERATION", [1, 0, -2, 0, 0, 0, 0]),
    ("AMOUNT_OF_SUBSTANCE", [0, 0, 0, 0, 0, 1, 0]),
    ("CAPACITANCE", [-2, -1, 4, 2, 0, 0, 0]),
    (CELSIUS, [0, 0, 0, 0, 1, 0, 0]),
    ("CONDUCTANCE", [-2, -1, 3, 2, 0, 0, 0]),
    ("DOSE_EQUIVALENT", [2, 0, -2, 0, 0, 0, 0]),
    ("ELECTRIC_CHARGE", [0, 0, 1, 1, 0, 0, 0]),
    ("ELECTRIC_CURRENT", [0, 0, 0, 1, 0, 0, 0]),
    ("ELECTRIC_POTENTIAL", [2, 1, -3, -1, 0, 0, 0]),
    ("ENERGY", [2, 1, -2, 0, 0, 0, 0]),
    ("FORCE", [1, 1, -2, 0, 0, 0, 0]),
    ("FREQUENCY", [0, 0, -1, 0, 0, 0, 0]),
    ("ILLUMINANCE", [-2, 0, 0, 0, 0, 0, 1]),
    ("INDUCTANCE", [2, 1, -2, -2, 0, 0, 0]),
    ("LUMINOUS_FLUX", [0, 0, 0, 0, 0, 0, 1]),
    ("LUMINOUS_INTENSITY", [0, 0, 0, 0, 0, 0, 1]),
    ("MAGNETIC_FLUX_DENSITY", [0, 1, -2, -1, 0, 0, 0]),
    ("MAGNETIC_FLUX", [2, 1, -2, -1, 0, 0, 0]),
    ("POWER", [2, 1, -3, 0, 0, 0, 0]),
    ("PRESSURE", [-1, 1, -2, 0, 0, 0, 0]),
    ("RADIOACTIVITY", [0, 0, -1, 0, 0, 0, 0]),
    ("RESISTANCE", [2, 1, -3, -2, 0, 0, 0]),
    (TEMPERATURE, [0, 0, 0, 0, 1, 0, 0]),
    ("VELOCITY", [1, 0, -1, 0, 0, 0, 0]),
];

/// What a `CELSIUS_TEMPERATURE_MEASURE` measures ([`measured`]).
const CELSIUS: &str = "CELSIUS_TEMPERATURE";

/// What a `THERMODYNAMIC_TEMPERATURE_MEASURE` measures.
const TEMPERATURE: &str = "THERMODYNAMIC_TEMPERATURE";

/// How far an exponent may be from a whole number and still be it: a sum of `0.1` and `0.9`.
const NEAR: f64 = 1e-6;

/// The dimension of what `kind` names ([`QUANTITIES`]), `None` for one that has none.
pub(crate) fn dimension_of(kind: &str) -> Option<[i8; 7]> {
    let mut quantities = QUANTITIES.into_iter();
    quantities.find_map(|(name, dimension)| (name == kind).then_some(dimension))
}

/// Whether `dimension` is `of`.
fn is(dimension: &Dimension, of: [i8; 7]) -> bool {
    let mut both = dimension.iter().zip(of);
    both.all(|(x, of)| (x - f64::from(of)).abs() <= NEAR)
}

/// Something that a unit measures.
struct Kind<'a> {
    /// Its name ([`measured`]).
    name: &'a str,
    /// The unit's size ([`sized`]).
    size: Option<f64>,
    /// Whether only its dimension or its elements say it.
    inferred: bool,
}

/// What a unit measures.
struct Kinds<'a> {
    of: Vec<Kind<'a>>,
    /// The values it might be the unit of too, for all the file says, and why it does not say.
    unsure: Option<(Unsure, Reason)>,
}

/// The values that a unit might be the unit of.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Unsure {
    /// Every one: its dimension cannot be read.
    Any,
    /// One without a dimension, such as an angle or a ratio: it has none itself.
    Dimensionless,
    /// One whose type does not say its dimension, such as a ratio: no quantity of the schema has
    /// the unit's.
    NoQuantity,
    /// One in degrees Celsius: it is a temperature's, and no SI unit.
    Celsius,
}

/// The unit that a context has for one quantity.
struct Choice {
    /// Of several the one whose size is stated or, where none is, the only one. `None` where two
    /// of them differ in size, or there are several without one.
    unit: Option<u64>,
    size: Option<f64>,
    /// The first of them that is only inferred to be of the quantity, whether or not its size
    /// tells it from another: which of them come before it must not matter where none is decided on.
    inferred: Option<u64>,
    /// Whether it gives way to a unit that says it is of the quantity.
    gives_way: bool,
}

/// The units of a representation context.
#[derive(Default)]
struct ContextUnits<'a> {
    /// Each under what it measures.
    of: BTreeMap<&'a str, Choice>,
    /// Why the first of them that might be a value's too does not say so.
    unsure: BTreeMap<Unsure, Reason>,
}

impl<'a> ContextUnits<'a> {
    /// Adds unit `#id`, which is of `kind`.
    fn add(&mut self, id: u64, kind: &Kind<'a>) {
        // A length is what has the dimension of one. A torque has that of an energy, and is none.
        let gives_way = kind.inferred && !SIZED.iter().any(|(name, _)| *name == kind.name);
        let inferred = kind.inferred.then_some(id);
        let new = Choice {
            unit: Some(id),
            size: kind.size,
            inferred,
            gives_way,
        };
        let Some(kept) = self.of.get_mut(kind.name) else {
            self.of.insert(kind.name, new);
            return;
        };
        if kept.gives_way != gives_way {
            if kept.gives_way {
                *kept = new;
            }
            return;
        }
        let inferred = kept.inferred.or(inferred);
        let differ = match (kept.size, kind.size) {
            (None, Some(_)) => {
                *kept = new;
                false
            }
            (None, None) => kept.unit != Some(id),
            (Some(a), Some(b)) => a != b,
            (Some(_), None) => false,
        };
        kept.inferred = inferred;
        if differ {
            kept.unit = None;
        }
    }

    /// The unit of a value of `kind`; `None` where the context names none for it, or several that
    /// all say they are and differ.
    ///
    /// # Errors
    /// Why there may be one all the same.
    fn unit(&self, kind: &str) -> Result<Option<u64>, Reason> {
        let choice = self.of.get(kind);
        if let Some(unit) = choice.and_then(|c| c.unit) {
            return Ok(Some(unit));
        }
        let inferred = choice.and_then(|c| c.inferred);
        let might: &[Unsure] = match dimension_of(kind) {
            _ if kind == CELSIUS => &[Unsure::Any, Unsure::Celsius],
            None => &[Unsure::Any, Unsure::Dimensionless, Unsure::NoQuantity],
            Some([0, 0, 0, 0, 0, 0, 0]) => &[Unsure::Any, Unsure::Dimensionless],
            Some(_) => &[Unsure::Any],
        };
        let mut unsure = might.iter().filter_map(|u| self.unsure.get(u).copied());
        let reason = inferred
            .map(|entity| Reason::Unread { entity })
            .or_else(|| unsure.next());
        reason.map_or(Ok(None), Err)
    }
}

/// What the units of a file measure, each looked through once.
pub(super) struct Units<'a> {
    ex: &'a Exchange,
    kinds: BTreeMap<u64, Arc<Kinds<'a>>>,
    /// The dimension of each named unit, or why it cannot be read: many derived ones may share it.
    named: BTreeMap<u64, Result<Dimension, Reason>>,
    contexts: BTreeMap<u64, Result<ContextUnits<'a>, Reason>>,
}

impl<'a> Units<'a> {
    pub(super) const fn new(ex: &'a Exchange) -> Self {
        Self {
            ex,
            kinds: BTreeMap::new(),
            named: BTreeMap::new(),
            contexts: BTreeMap::new(),
        }
    }

    /// The unit that representation context `#context` gives for a value of type `measure`; `None`
    /// where it names none for it, or several that all say they are for it and differ.
    ///
    /// # Errors
    /// [`Reason::Dangling`] when the context is not in the file. Without a unit for the value, why
    /// one of the context's might be it all the same: [`Reason::Dangling`] when that is not in the
    /// file, or names an entity that is not, and [`Reason::Unread`] when what it measures cannot
    /// be read or decided.
    pub(super) fn in_context(
        &mut self,
        context: u64,
        measure: &str,
    ) -> Result<Option<u64>, Reason> {
        let unit = |units: &Result<ContextUnits<'a>, Reason>| match units {
            Ok(units) => units.unit(measured(measure)),
            Err(reason) => Err(*reason),
        };
        if let Some(units) = self.contexts.get(&context) {
            return unit(units);
        }
        let units = self.context(context);
        let found = unit(&units);
        self.contexts.insert(context, units);
        found
    }

    /// The units of representation context `#id`.
    fn context(&mut self, id: u64) -> Result<ContextUnits<'a>, Reason> {
        let context = self.ex.get(id).ok_or(Reason::Dangling { entity: id })?;
        let mut out = ContextUnits::default();
        // A complex instance has the list alone, a simple one after the context's own two texts.
        let Some(p) = context.record("GLOBAL_UNIT_ASSIGNED_CONTEXT") else {
            return Ok(out);
        };
        let at = if context.is_complex() { 0 } else { 2 };
        let units = match (p.iter().take(3).find_map(Param::as_list), p.get(at)) {
            (Some(units), _) => units,
            (None, None | Some(Param::Unset | Param::Derived)) => &[],
            (None, Some(_)) => return Err(Reason::Unread { entity: id }),
        };
        for unit in units {
            let Some(unit) = unit.as_ref_id() else {
                let unread = Reason::Unread { entity: id };
                out.unsure.entry(Unsure::Any).or_insert(unread);
                continue;
            };
            let kinds = self.kinds(unit);
            for kind in &kinds.of {
                out.add(unit, kind);
            }
            if let Some((of, reason)) = kinds.unsure {
                out.unsure.entry(of).or_insert(reason);
            }
        }
        Ok(out)
    }

    /// The quantity of a number the file gives no measure type, by what its unit `#id` measures.
    pub(super) fn quantity(&mut self, id: u64) -> Quantity {
        let derived = self.ex.get(id).is_some_and(|e| listed(e).is_some());
        let kinds = self.kinds(id);
        let of = |kind: &Kind<'_>| {
            // Of a derived unit without a type only an area's and a volume's are taken for one.
            let taken = !(derived && kind.inferred) || matches!(kind.name, "AREA" | "VOLUME");
            let mut sized = SIZED.into_iter().filter(|_| taken);
            sized
                .find_map(|(name, quantity)| (name == kind.name).then_some(quantity))
                .or_else(|| (kind.name == "RATIO").then_some(Quantity::Ratio))
        };
        kinds.of.iter().find_map(of).unwrap_or(Quantity::Number)
    }

    /// What unit `#id` measures.
    fn kinds(&mut self, id: u64) -> Arc<Kinds<'a>> {
        if let Some(kinds) = self.kinds.get(&id) {
            return Arc::clone(kinds);
        }
        let kinds = Arc::new(self.look_at(id));
        self.kinds.insert(id, Arc::clone(&kinds));
        kinds
    }

    /// [`Units::kinds`], looked through.
    fn look_at(&mut self, id: u64) -> Kinds<'a> {
        let ex = self.ex;
        let Some(e) = ex.get(id) else {
            let missing = Reason::Dangling { entity: id };
            return Kinds {
                of: Vec::new(),
                unsure: Some((Unsure::Any, missing)),
            };
        };
        let unread = Reason::Unread { entity: id };
        let size = |quantity| sized(ex, &quantity, id).map(|(size, _)| size);
        let kind = |name, inferred| Kind {
            name,
            size: None,
            inferred,
        };
        let typed = |name| {
            let sized = SIZED.into_iter().find(|(kind, _)| *kind == name);
            Kind {
                size: sized.and_then(|(_, quantity)| size(quantity)),
                ..kind(name, false)
            }
        };
        let mut of: Vec<Kind<'a>> = types(e).map(typed).collect();
        if of.is_empty() {
            // No type says it, as of any simple instance: what its size is of, or its own names.
            let inferred = listed(e).is_some();
            of.extend(SIZED.into_iter().filter_map(|(name, quantity)| {
                Some(Kind {
                    size: Some(size(quantity)?),
                    ..kind(name, inferred)
                })
            }));
            if of.is_empty() {
                of.extend(untyped_kind(ex, e).map(|name| kind(name, false)));
            }
            if e.has("CONTEXT_DEPENDENT_UNIT") {
                of.push(kind("CONTEXT_DEPENDENT", true));
            }
        }
        // A temperature in degrees Celsius is in no other unit of temperature.
        if si_name(e) == Some("DEGREE_CELSIUS") {
            of.push(kind(CELSIUS, false));
        }
        let mut unsure = None;
        let known = |kind: &Kind<'_>| kind.name == "RATIO" || dimension_of(kind.name).is_some();
        if !of.iter().any(known) {
            unsure = match self.dimension(id) {
                Err(reason) => Some((Unsure::Any, reason)),
                Ok(none) if is(&none, [0; 7]) => Some((Unsure::Dimensionless, unread)),
                Ok(dimension) => {
                    let before = of.len();
                    let same = QUANTITIES
                        .into_iter()
                        .filter(|(name, of)| *name != CELSIUS && is(&dimension, *of));
                    of.extend(same.map(|(name, _)| kind(name, true)));
                    (of.len() == before).then_some((Unsure::NoQuantity, unread))
                }
            };
        }
        if of.iter().any(|kind| kind.name == TEMPERATURE)
            && !matches!(si_name(e), Some("KELVIN" | "DEGREE_CELSIUS"))
        {
            unsure = Some((Unsure::Celsius, unread));
        }
        Kinds { of, unsure }
    }

    /// The dimension of unit `#id`, a derived one's from all of its elements.
    ///
    /// # Errors
    /// [`Reason::Dangling`] when it, an element or an element's unit is not in the file, and
    /// [`Reason::Unread`] when one of them does not say it, or the exponents are too large to be
    /// summed up.
    fn dimension(&mut self, id: u64) -> Result<Dimension, Reason> {
        let e = self.ex.get(id).ok_or(Reason::Dangling { entity: id })?;
        let Some(list) = listed(e).filter(|list| !list.is_empty()) else {
            return self.named(id);
        };
        let (mut sum, mut size) = ([0.0; 7], 0.0);
        for p in list {
            let (unit, exponent) = element(self.ex, id, p)?;
            for (sum, x) in sum.iter_mut().zip(self.named(unit)?) {
                *sum += x * exponent;
                size += (x * exponent).abs();
            }
        }
        // What rounding may have added up to; also not a number.
        let error = size * list.len() as f64 * f64::EPSILON;
        if error < NEAR / 2.0 {
            Ok(sum)
        } else {
            Err(Reason::Unread { entity: id })
        }
    }

    /// The dimension of named unit `#id`: that of what it says it measures, or its exponents.
    ///
    /// # Errors
    /// As [`Units::dimension`].
    fn named(&mut self, id: u64) -> Result<Dimension, Reason> {
        let ex = self.ex;
        let of = || {
            let e = ex.get(id).ok_or(Reason::Dangling { entity: id })?;
            let unread = Reason::Unread { entity: id };
            let mut kinds = types(e).chain(untyped_kind(ex, e));
            let said = kinds.find_map(|kind| match kind {
                "RATIO" => Some([0; 7]),
                kind => dimension_of(kind),
            });
            if let Some(said) = said {
                return Ok(said.map(f64::from));
            }
            // A simple instance has them before its own attributes.
            let p = if e.is_complex() {
                e.record("NAMED_UNIT").unwrap_or(&[])
            } else {
                e.params()
            };
            let entity = p.first().and_then(Param::as_ref_id).ok_or(unread)?;
            let exponents = ex.get(entity).ok_or(Reason::Dangling { entity })?;
            let p = exponents.record("DIMENSIONAL_EXPONENTS").ok_or(unread)?;
            let mut out = [0.0; 7];
            for (at, out) in out.iter_mut().enumerate() {
                let x = p.get(at).and_then(Param::as_f64);
                *out = x.filter(|x| x.is_finite()).ok_or(unread)?;
            }
            Ok(out)
        };
        *self.named.entry(id).or_insert_with(of)
    }
}

/// What unit `e` measures as its types say: `LENGTH` for a `LENGTH_UNIT`, nothing for the types
/// that say how a unit is given.
fn types(e: &Instance) -> impl Iterator<Item = &str> {
    e.records().iter().filter_map(|r| {
        let kind = r.name.strip_suffix("_UNIT")?;
        let kind = kind.strip_prefix("SI_").unwrap_or(kind);
        let given = matches!(kind, "NAMED" | "DERIVED" | "SI")
            || kind.ends_with("CONVERSION_BASED")
            || kind.ends_with("CONTEXT_DEPENDENT");
        (!given && kind.len() <= MAX_KNOWN_NAME).then_some(kind)
    })
}

/// The name of SI unit `e`, without its prefix.
fn si_name(e: &Instance) -> Option<&str> {
    units::declared(e, "SI_UNIT")?.get(1)?.as_enum()
}

/// What named unit `e` measures where none of its types says it: by its SI name, or as the type of
/// the value of its conversion factor.
fn untyped_kind<'a>(ex: &'a Exchange, e: &Instance) -> Option<&'a str> {
    if let Some(name) = si_name(e) {
        return si_kind(name);
    }
    let factor = units::declared(e, "CONVERSION_BASED_UNIT")?.get(1)?;
    match units::measure_record(ex.get(factor.as_ref_id()?)?)?.first()? {
        Param::Typed { name, .. } if name.len() <= MAX_KNOWN_NAME => Some(measured(name)),
        _ => None,
    }
}

/// What the SI unit `name` measures ([`measured`]; ISO 10303-41 `si_unit_name`).
fn si_kind(name: &str) -> Option<&'static str> {
    Some(match name {
        "METRE" => "LENGTH",
        "GRAM" => "MASS",
        "SECOND" => "TIME",
        "AMPERE" => "ELECTRIC_CURRENT",
        "KELVIN" | "DEGREE_CELSIUS" => "THERMODYNAMIC_TEMPERATURE",
        "MOLE" => "AMOUNT_OF_SUBSTANCE",
        "CANDELA" => "LUMINOUS_INTENSITY",
        "RADIAN" => "PLANE_ANGLE",
        "STERADIAN" => "SOLID_ANGLE",
        "HERTZ" => "FREQUENCY",
        "NEWTON" => "FORCE",
        "PASCAL" => "PRESSURE",
        "JOULE" => "ENERGY",
        "WATT" => "POWER",
        "COULOMB" => "ELECTRIC_CHARGE",
        "VOLT" => "ELECTRIC_POTENTIAL",
        "FARAD" => "CAPACITANCE",
        "OHM" => "RESISTANCE",
        "SIEMENS" => "CONDUCTANCE",
        "WEBER" => "MAGNETIC_FLUX",
        "TESLA" => "MAGNETIC_FLUX_DENSITY",
        "HENRY" => "INDUCTANCE",
        "LUMEN" => "LUMINOUS_FLUX",
        "LUX" => "ILLUMINANCE",
        "BECQUEREL" => "RADIOACTIVITY",
        "GRAY" => "ABSORBED_DOSE",
        "SIEVERT" => "DOSE_EQUIVALENT",
        _ => return None,
    })
}

/// What a measure of type `name` measures, as the type of its unit has it: `LENGTH` for a
/// `POSITIVE_LENGTH_MEASURE`, whose unit is a `LENGTH_UNIT`. Only [`CELSIUS`] has no type of unit
/// of its own: degrees Celsius are a `THERMODYNAMIC_TEMPERATURE_UNIT` too.
fn measured(name: &str) -> &str {
    let name = name.strip_suffix("_MEASURE").unwrap_or(name);
    name.strip_prefix("POSITIVE_")
        .or_else(|| name.strip_prefix("NON_NEGATIVE_"))
        .unwrap_or(name)
}
