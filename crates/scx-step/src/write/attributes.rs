// Written for solidcorex. Apache-2.0.
//! User attributes in the file, as the CAx-IF recommended practices for user defined attributes
//! 1.8 give them and [`crate::attributes`] reads them back: a `GENERAL_PROPERTY` and a
//! `PROPERTY_DEFINITION` of the same name for each attribute (section 5.1), joined by a
//! `GENERAL_PROPERTY_ASSOCIATION`, and one representation item for its value (section 7). The
//! property is of the part's `PRODUCT_DEFINITION`, of the occurrence or of a `SHAPE_ASPECT` of the
//! face (section 6). A group is a `PROPERTY_DEFINITION` of the same element that decomposes into
//! its members (section 5.2.2).
//!
//! Each part with attributes, or with occurrences or faces that have some, states their numbers
//! in an `attribute validation property` ([`AttributeCounts`], section 8), and each group the
//! number of its members, unless the file is to have no validation properties.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::FaceId;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::{P21Error, Writer};

use super::error::{AttributeCause, WriteError};
use super::validation::power;
use super::{Omitted, Part, millimetre, r, refs, s};
use crate::attributes::{
    self, MAX_ELEMENTS, MAX_EXPONENT, Measure, QUANTITIES, Quantity, Unit, Value, dimension_of,
};

/// Whole numbers below this in size are written as reals, which hold them exactly and which a
/// reader takes back as whole ([`Param::as_i64`]).
const REAL_INTEGERS: u64 = 9_000_000_000_000_000;

/// A user attribute to write. One that cannot be written is left out of the file and listed
/// ([`Omitted::Attribute`]) or refuses it ([`WriteError::Attribute`]), as
/// [`WriteOptions::unwritable`](super::WriteOptions::unwritable) says. The writer sets no limit to
/// their number or the length of a text; [`crate::attributes::read`] returns as many and as long
/// ones as its [`Limits`](crate::attributes::Limits) allow, and lists the rest.
#[derive(Clone, Debug, PartialEq)]
pub struct Attribute<'a> {
    /// Its name. One that readers take for something else is refused
    /// ([`AttributeCause::Reserved`]): `semantic text`, `material property`, and `geometric`,
    /// `pmi`, `attribute` or `tessellated validation property`, without the spaces around it and
    /// in any case. The last two are this writer's policy: [`crate::attributes::read`] can return
    /// such an attribute, but a part's own counts have the one name, and other systems may take
    /// either for a check of the file.
    pub name: &'a str,
    /// What it says. A measure is in the unit its [`Unit`] says. One in a unit of the caller's own
    /// ([`Unit::Named`]) is written with that unit's name and no size, except that a product of SI
    /// units, named as [`crate::attributes`] names it (`kilogram metre^-3`), is written as those
    /// units where its quantity is not one the kernel has a unit for. Such a product must be of its
    /// quantity's dimension ([`AttributeCause::Unit`]): a force is not in `metre`. A ratio may be in
    /// one that no quantity of the schema has too, as files state a density. A plain number and a
    /// `CONTEXT_DEPENDENT_MEASURE` may be in any unit, and are read back with its name: a number in
    /// [`Unit::Millimetre`] as one in `millimetre`.
    pub value: Value,
    /// The name of the group it is in; empty: none. The attributes of one element with the same
    /// group name are one group. A name refused for the attribute is refused here.
    pub group: &'a str,
}

impl<'a> Attribute<'a> {
    /// An attribute in no group.
    #[must_use]
    pub const fn new(name: &'a str, value: Value) -> Self {
        Self {
            name,
            value,
            group: "",
        }
    }

    /// Why it cannot be written, if it cannot.
    pub(super) fn fault(&self) -> Option<AttributeCause> {
        if [self.name, self.group]
            .into_iter()
            .any(attributes::is_reserved)
        {
            return Some(AttributeCause::Reserved);
        }
        let finite = match &self.value {
            Value::Real(x) | Value::Measure(Measure { value: x, .. }) => x.is_finite(),
            _ => true,
        };
        if !finite {
            return Some(AttributeCause::NotFinite);
        }
        let Value::Measure(m) = &self.value else {
            return None;
        };
        let Some(stated) = stated(&m.quantity) else {
            return Some(AttributeCause::Quantity);
        };
        let fits = match &m.unit {
            _ if in_any_unit(&m.quantity) => true,
            Unit::Millimetre => m.quantity == Quantity::Length,
            Unit::Radian => m.quantity == Quantity::Angle,
            Unit::SquareMillimetre => m.quantity == Quantity::Area,
            Unit::CubicMillimetre => m.quantity == Quantity::Volume,
            Unit::Gram => m.quantity == Quantity::Mass,
            Unit::Second => m.quantity == Quantity::Time,
            Unit::Named(name) => measures(&m.quantity, stated.dimension, name),
            Unit::Missing => true,
        };
        (!fits).then_some(AttributeCause::Unit)
    }
}

/// Where a part has a user attribute: the list it is in and its index there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AttributePlace {
    /// The part's own ([`Part::attributes`]).
    Part {
        /// Its index.
        index: usize,
    },
    /// One of its children's ([`Child::attributes`](super::Child::attributes)).
    Child {
        /// The child, by its index in [`Part::children`].
        child: usize,
        /// Its index.
        index: usize,
    },
    /// On a face of one of its bodies ([`Body::face_attributes`](super::Body::face_attributes)).
    Face {
        /// The body, by its index in [`Part::bodies`].
        body: usize,
        /// Its index.
        index: usize,
    },
}

/// The numbers of attributes a part's file states (section 8): by what they are on, whose sum is
/// that of the integers, reals, texts and yes or no values. An occurrence's count at the part it
/// is used in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct AttributeCounts {
    /// On the part (`part user attributes`).
    pub part: usize,
    /// On the occurrences the part holds (`instance user attributes`).
    pub instance: usize,
    /// On its faces (`face user attributes`).
    pub face: usize,
    /// Whole numbers (`integer user attributes`).
    pub integer: usize,
    /// Real numbers, measures among them (`real user attributes`).
    pub real: usize,
    /// Texts (`text user attributes`).
    pub text: usize,
    /// Yes or no (`boolean user attributes`).
    pub boolean: usize,
    /// Measures, counted a second time (`measure value user attributes`).
    pub measure: usize,
    /// Groups (`user attribute groups`).
    pub groups: usize,
}

impl AttributeCounts {
    /// Each count with its name in the file.
    const fn named(&self) -> [(&'static str, usize); 9] {
        [
            ("part user attributes", self.part),
            ("instance user attributes", self.instance),
            ("face user attributes", self.face),
            ("integer user attributes", self.integer),
            ("real user attributes", self.real),
            ("text user attributes", self.text),
            ("boolean user attributes", self.boolean),
            ("measure value user attributes", self.measure),
            ("user attribute groups", self.groups),
        ]
    }

    /// Counts an attribute of `value` on `element`.
    const fn add(&mut self, element: Bearer, value: &Value) {
        match element {
            Bearer::Part(_) => self.part += 1,
            Bearer::Occurrence(_) => self.instance += 1,
            Bearer::Face(_) => self.face += 1,
        }
        match value {
            Value::Text(_) => self.text += 1,
            Value::Integer(_) => self.integer += 1,
            Value::Real(_) => self.real += 1,
            Value::Boolean(_) => self.boolean += 1,
            Value::Measure(_) => {
                self.real += 1;
                self.measure += 1;
            }
        }
    }
}

/// How the file states a quantity.
struct Stated<'a> {
    /// Its measure type.
    measure: &'a str,
    /// The entity type of its named units, where the schema has one.
    unit: Option<&'static str>,
    /// The exponents of its dimension, as [`QUANTITIES`] has them.
    dimension: [i8; 7],
}

/// How the file states `quantity`; `None` for a type the schema does not have.
fn stated(quantity: &Quantity) -> Option<Stated<'_>> {
    let (measure, unit, dimension) = match quantity {
        Quantity::Length => ("LENGTH_MEASURE", Some("LENGTH_UNIT"), [1, 0, 0, 0, 0, 0, 0]),
        Quantity::Angle => ("PLANE_ANGLE_MEASURE", Some("PLANE_ANGLE_UNIT"), [0; 7]),
        // Area and volume units are derived ones, so a named one is of no type of its own.
        Quantity::Area => ("AREA_MEASURE", None, [2, 0, 0, 0, 0, 0, 0]),
        Quantity::Volume => ("VOLUME_MEASURE", None, [3, 0, 0, 0, 0, 0, 0]),
        Quantity::Mass => ("MASS_MEASURE", Some("MASS_UNIT"), [0, 1, 0, 0, 0, 0, 0]),
        Quantity::Time => ("TIME_MEASURE", Some("TIME_UNIT"), [0, 0, 1, 0, 0, 0, 0]),
        Quantity::Ratio => ("RATIO_MEASURE", None, [0; 7]),
        Quantity::Number => ("NUMERIC_MEASURE", None, [0; 7]),
        Quantity::Other(name) => {
            let dimension = match name.strip_suffix("_MEASURE")? {
                // Each has a variant of its own.
                "LENGTH" | "PLANE_ANGLE" | "AREA" | "VOLUME" | "MASS" | "TIME" => return None,
                "CONTEXT_DEPENDENT" => [0; 7],
                kind => dimension_of(kind)?,
            };
            (&**name, None, dimension)
        }
    };
    Some(Stated {
        measure,
        unit,
        dimension,
    })
}

/// The names of the SI prefixes in a file (ISO 10303-41 `si_prefix`).
const PREFIXES: [&str; 16] = [
    "EXA", "PETA", "TERA", "GIGA", "MEGA", "KILO", "HECTO", "DECA", "DECI", "CENTI", "MILLI",
    "MICRO", "NANO", "PICO", "FEMTO", "ATTO",
];

/// The names of the SI units in a file (ISO 10303-41 `si_unit_name`), each with the entity type of
/// its units, empty for a derived one, and its dimension as [`QUANTITIES`] has them.
const SI_NAMES: [(&str, &str, [i8; 7]); 28] = [
    ("METRE", "LENGTH_UNIT", [1, 0, 0, 0, 0, 0, 0]),
    ("GRAM", "MASS_UNIT", [0, 1, 0, 0, 0, 0, 0]),
    ("SECOND", "TIME_UNIT", [0, 0, 1, 0, 0, 0, 0]),
    ("AMPERE", "ELECTRIC_CURRENT_UNIT", [0, 0, 0, 1, 0, 0, 0]),
    (
        "KELVIN",
        "THERMODYNAMIC_TEMPERATURE_UNIT",
        [0, 0, 0, 0, 1, 0, 0],
    ),
    ("MOLE", "AMOUNT_OF_SUBSTANCE_UNIT", [0, 0, 0, 0, 0, 1, 0]),
    ("CANDELA", "LUMINOUS_INTENSITY_UNIT", [0, 0, 0, 0, 0, 0, 1]),
    ("RADIAN", "PLANE_ANGLE_UNIT", [0; 7]),
    ("STERADIAN", "SOLID_ANGLE_UNIT", [0; 7]),
    ("HERTZ", "", [0, 0, -1, 0, 0, 0, 0]),
    ("NEWTON", "", [1, 1, -2, 0, 0, 0, 0]),
    ("PASCAL", "", [-1, 1, -2, 0, 0, 0, 0]),
    ("JOULE", "", [2, 1, -2, 0, 0, 0, 0]),
    ("WATT", "", [2, 1, -3, 0, 0, 0, 0]),
    ("COULOMB", "", [0, 0, 1, 1, 0, 0, 0]),
    ("VOLT", "", [2, 1, -3, -1, 0, 0, 0]),
    ("FARAD", "", [-2, -1, 4, 2, 0, 0, 0]),
    ("OHM", "", [2, 1, -3, -2, 0, 0, 0]),
    ("SIEMENS", "", [-2, -1, 3, 2, 0, 0, 0]),
    ("WEBER", "", [2, 1, -2, -1, 0, 0, 0]),
    ("TESLA", "", [0, 1, -2, -1, 0, 0, 0]),
    ("HENRY", "", [2, 1, -2, -2, 0, 0, 0]),
    ("DEGREE_CELSIUS", "", [0, 0, 0, 0, 1, 0, 0]),
    ("LUMEN", "", [0, 0, 0, 0, 0, 0, 1]),
    ("LUX", "", [-2, 0, 0, 0, 0, 0, 1]),
    ("BECQUEREL", "", [0, 0, -1, 0, 0, 0, 0]),
    ("GRAY", "", [2, 0, -2, 0, 0, 0, 0]),
    ("SIEVERT", "", [2, 0, -2, 0, 0, 0, 0]),
];

/// An SI unit: the entity type of its units, its prefix and its name.
type Si = (&'static str, Option<&'static str>, &'static str);

/// The SI units of `name` with their exponents, as [`crate::attributes`] names a unit it has no
/// size for (`kilogram metre^-3`, `newton`); `None` where one of its words is none.
fn si_units(name: &str) -> Option<Vec<(Si, i32)>> {
    let one = |word: &str| -> Option<(Si, i32)> {
        let (unit, exponent) = match word.split_once('^') {
            Some((unit, exponent)) => (unit, exponent.parse::<i32>().ok()?),
            None => (word, 1),
        };
        // Not `Newton`, which would be read back as `newton`.
        if unit.bytes().any(|b| b.is_ascii_uppercase()) || i64::from(exponent).abs() > MAX_EXPONENT
        {
            return None;
        }
        let unit = unit.to_ascii_uppercase();
        let known = |name: &str| SI_NAMES.iter().find(|(n, ..)| *n == name);
        let plain = known(&unit).map(|(n, kind, _)| ((*kind, None, *n), exponent));
        plain.or_else(|| {
            PREFIXES.iter().find_map(|prefix| {
                let (n, kind, _) = known(unit.strip_prefix(prefix)?)?;
                Some(((*kind, Some(*prefix), *n), exponent))
            })
        })
    };
    // The one name of two words.
    let name = name.replace("degree celsius", "degree_celsius");
    if name.split(' ').count() > MAX_ELEMENTS {
        return None;
    }
    name.split(' ').map(one).collect()
}

/// Whether `quantity` has no dimension in the schema, so that its unit may be any.
fn in_any_unit(quantity: &Quantity) -> bool {
    match quantity {
        Quantity::Number => true,
        Quantity::Other(name) => &**name == "CONTEXT_DEPENDENT_MEASURE",
        _ => false,
    }
}

/// Whether the unit `name` may be one of `quantity`, whose dimension is `dimension`. Only a product
/// of SI units says what it measures ([`si_units`]).
fn measures(quantity: &Quantity, dimension: [i8; 7], name: &str) -> bool {
    let Some(units) = si_units(name) else {
        return true;
    };
    let mut its = [0; 7];
    for ((_, _, unit), exponent) in units {
        let of = SI_NAMES.iter().find(|(n, ..)| *n == unit);
        for (sum, x) in its.iter_mut().zip(of.map_or([0; 7], |(_, _, d)| *d)) {
            *sum += i32::from(x) * exponent;
        }
    }
    let is = |dimension: &[i8; 7]| dimension.map(i32::from) == its;
    match quantity {
        // What files state a quantity as that the schema has no type for, a density.
        Quantity::Ratio => is(&dimension) || !QUANTITIES.iter().any(|(_, dimension)| is(dimension)),
        _ => is(&dimension),
    }
}

/// An attribute that cannot be written.
pub(super) struct Fault<'a> {
    at: AttributePlace,
    name: &'a str,
    cause: AttributeCause,
}

impl Fault<'_> {
    /// The refusal of the file, the attribute being one of the part at `part`.
    pub(super) fn error(self, part: usize) -> WriteError {
        WriteError::Attribute {
            part,
            at: self.at,
            name: self.name.to_owned(),
            cause: self.cause,
        }
    }

    /// Its entry in the list of what is left out.
    pub(super) fn omitted(self) -> Omitted {
        Omitted::Attribute {
            at: self.at,
            name: self.name.to_owned(),
            cause: self.cause,
        }
    }
}

/// The attributes of the parts `order` that cannot be written, each with its part's index.
/// [`Attributes`] writes none of them.
pub(super) fn faults<'a>(
    parts: &'a [Part<'_>],
    order: &'a [usize],
) -> impl Iterator<Item = (usize, Fault<'a>)> {
    order.iter().flat_map(move |&part| {
        let p = parts.get(part);
        let own = p.into_iter().flat_map(|p| {
            let list = p.attributes.iter().enumerate();
            list.map(|(index, a)| (AttributePlace::Part { index }, a, a.fault()))
        });
        let children = p.into_iter().flat_map(|p| p.children.iter().enumerate());
        let of_children = children.flat_map(|(child, c)| {
            let list = c.attributes.iter().enumerate();
            list.map(move |(index, a)| (AttributePlace::Child { child, index }, a, a.fault()))
        });
        let bodies = p.into_iter().flat_map(|p| p.bodies.iter().enumerate());
        let of_faces = bodies.flat_map(|(body, b)| {
            let list = b.face_attributes.iter().enumerate();
            list.map(move |(index, (face, a))| {
                let no_face = b.body.face(*face).is_none();
                let cause = no_face.then_some(AttributeCause::NotItsFace { face: *face });
                let at = AttributePlace::Face { body, index };
                (at, a, cause.or_else(|| a.fault()))
            })
        });
        own.chain(of_children)
            .chain(of_faces)
            .filter_map(move |(at, a, cause)| {
                let (name, cause) = (a.name, cause?);
                Some((part, Fault { at, name, cause }))
            })
    })
}

/// What an attribute is written on: the entity its property is of.
#[derive(Clone, Copy)]
pub(super) enum Bearer {
    /// A part's `PRODUCT_DEFINITION`.
    Part(u64),
    /// A `NEXT_ASSEMBLY_USAGE_OCCURRENCE`.
    Occurrence(u64),
    /// A face's `SHAPE_ASPECT`.
    Face(u64),
}

/// Writes the attributes of a file.
pub(super) struct Attributes {
    /// Whether the file states the numbers of attributes: they are validation properties.
    states: bool,
    /// The representation context.
    ctx: u64,
    /// The length unit and the radian of the context.
    length: u64,
    rad: u64,
    /// Each part's numbers, by its index.
    counts: BTreeMap<usize, AttributeCounts>,
}

impl Attributes {
    pub(super) const fn new(states: bool, ctx: u64, length: u64, rad: u64) -> Self {
        Self {
            states,
            ctx,
            length,
            rad,
            counts: BTreeMap::new(),
        }
    }

    /// Writes `list` on `element`, counted at part `part`.
    pub(super) fn on<'a>(
        &mut self,
        w: &mut Writer,
        part: usize,
        element: Bearer,
        list: impl IntoIterator<Item = &'a Attribute<'a>>,
    ) -> Result<(), P21Error> {
        let (Bearer::Part(of) | Bearer::Occurrence(of) | Bearer::Face(of)) = element;
        // The groups of this element with their numbers of members: a group is of one element, as
        // its members are.
        let mut groups: BTreeMap<&str, (u64, usize)> = BTreeMap::new();
        for a in list.into_iter().filter(|a| a.fault().is_none()) {
            let general = w.add_distinct(Instance::simple(
                "GENERAL_PROPERTY",
                vec![s(""), s(a.name), Param::Unset],
            ))?;
            let property = property(w, a.name, of)?;
            w.add_distinct(Instance::simple(
                "GENERAL_PROPERTY_ASSOCIATION",
                vec![s(""), Param::Unset, r(general), r(property)],
            ))?;
            let item = self.item(w, &a.value)?;
            self.represent(w, property, &[item])?;
            let counts = self.counts.entry(part).or_default();
            counts.add(element, &a.value);
            if a.group.trim().is_empty() {
                continue;
            }
            let (group, members) = match groups.entry(a.group) {
                Entry::Occupied(known) => known.into_mut(),
                Entry::Vacant(new) => {
                    counts.groups += 1;
                    new.insert((self::property(w, a.group, of)?, 0))
                }
            };
            *members += 1;
            w.add_distinct(Instance::simple(
                "PROPERTY_DEFINITION_RELATIONSHIP",
                vec![s("decomposition"), Param::Unset, r(*group), r(property)],
            ))?;
        }
        for (group, members) in groups.into_values().filter(|_| self.states) {
            let item = count(w, "group user attributes", members)?;
            self.represent(w, group, &[item])?;
        }
        Ok(())
    }

    /// Writes the attributes `list` of a body's faces, each face's on one `SHAPE_ASPECT` of the
    /// part's shape `pds`. `written` is each face of the body with a representation and an entity it
    /// has there, looked through once: none for a face the body does not have, every other one is
    /// written.
    pub(super) fn faces(
        &mut self,
        w: &mut Writer,
        part: usize,
        pds: u64,
        list: &[(FaceId, Attribute<'_>)],
        written: impl Iterator<Item = (FaceId, u64, u64)>,
    ) -> Result<(), P21Error> {
        let mut of_faces: BTreeMap<FaceId, Vec<&Attribute<'_>>> = BTreeMap::new();
        for (face, a) in list.iter().filter(|(_, a)| a.fault().is_none()) {
            of_faces.entry(*face).or_default().push(a);
        }
        // The entities of each of these faces, by their representations.
        let mut entities: BTreeMap<FaceId, BTreeMap<u64, BTreeSet<u64>>> = BTreeMap::new();
        for (face, rep, id) in written.filter(|(face, ..)| of_faces.contains_key(face)) {
            let of_face = entities.entry(face).or_default();
            of_face.entry(rep).or_default().insert(id);
        }
        for (face, attributes) in of_faces {
            let Some(entities) = entities.remove(&face) else {
                continue;
            };
            let aspect = w.add_distinct(Instance::simple(
                "SHAPE_ASPECT",
                vec![s(""), Param::Unset, r(pds), Param::Enum("F".into())],
            ))?;
            for (rep, ids) in entities {
                let ids: Vec<u64> = ids.into_iter().collect();
                // One item, or a set of them, typed as a select's (ISO 10303-21 §12.1.8).
                let (kind, item) = match ids.as_slice() {
                    [one] => ("GEOMETRIC_ITEM_SPECIFIC_USAGE", r(*one)),
                    _ => (
                        "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
                        Param::typed("SET_REPRESENTATION_ITEM", refs(&ids)),
                    ),
                };
                w.add_distinct(Instance::simple(
                    kind,
                    vec![s(""), Param::Unset, r(aspect), r(rep), item],
                ))?;
            }
            self.on(w, part, Bearer::Face(aspect), attributes)?;
        }
        Ok(())
    }

    /// Writes each part's numbers on its `PRODUCT_DEFINITION`, which `definitions` has by the
    /// part's index, where the file states them, and gives them.
    pub(super) fn counts(
        self,
        w: &mut Writer,
        definitions: &[u64],
    ) -> Result<Vec<(usize, AttributeCounts)>, P21Error> {
        for (part, counts) in self.counts.iter().filter(|_| self.states) {
            let Some(&of) = definitions.get(*part) else {
                continue;
            };
            let property = property(w, "attribute validation property", of)?;
            let mut items = Vec::new();
            for (name, number) in counts.named() {
                items.push(count(w, name, number)?);
            }
            self.represent(w, property, &items)?;
        }
        Ok(self.counts.into_iter().collect())
    }

    /// Gives property `property` the representation of `items`.
    fn represent(&self, w: &mut Writer, property: u64, items: &[u64]) -> Result<(), P21Error> {
        let rep = w.add_distinct(Instance::simple(
            "REPRESENTATION",
            vec![s(""), refs(items), r(self.ctx)],
        ))?;
        w.add_distinct(Instance::simple(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(property), r(rep)],
        ))?;
        Ok(())
    }

    /// The representation item of `value`, without a name of its own (section 7: empty, or the
    /// attribute's again).
    fn item(&self, w: &mut Writer, value: &Value) -> Result<u64, P21Error> {
        let (kind, mut p) = match value {
            Value::Text(text) => ("DESCRIPTIVE_REPRESENTATION_ITEM", vec![s(text)]),
            // As a real, by the practice (section 7.2), where that is exact.
            Value::Integer(i) if i.unsigned_abs() < REAL_INTEGERS => {
                ("INTEGER_REPRESENTATION_ITEM", vec![Param::Real(*i as f64)])
            }
            Value::Integer(i) => ("INTEGER_REPRESENTATION_ITEM", vec![Param::Int(*i)]),
            Value::Real(x) => ("REAL_REPRESENTATION_ITEM", vec![Param::Real(*x)]),
            Value::Boolean(yes) => {
                let letter = if *yes { "T" } else { "F" };
                (
                    "BOOLEAN_REPRESENTATION_ITEM",
                    vec![Param::Enum(letter.into())],
                )
            }
            Value::Measure(m) => {
                let (value, unit) = self.measured(w, m)?;
                let measure = stated(&m.quantity).map_or("NUMERIC_MEASURE", |k| k.measure);
                (
                    "MEASURE_REPRESENTATION_ITEM",
                    vec![Param::typed(measure, Param::Real(value)), r(unit)],
                )
            }
        };
        p.insert(0, s(""));
        w.add_distinct(Instance::simple(kind, p))
    }

    /// The number of `m` in the file and its unit. A length, an area and a volume follow the file's
    /// length unit. A plain number keeps the millimetre a caller gave it: that is a name there, and is
    /// read back as one.
    fn measured(&self, w: &mut Writer, m: &Measure) -> Result<(f64, u64), P21Error> {
        let plain = in_any_unit(&m.quantity);
        let value = match &m.unit {
            _ if plain => m.value,
            Unit::Millimetre => w.length(m.value),
            Unit::SquareMillimetre => w.area(m.value),
            Unit::CubicMillimetre => w.volume(m.value),
            _ => m.value,
        };
        Ok((value, self.unit(w, m, plain)?))
    }

    /// The unit of `m`, shared by the file's measures; `plain`: as it is named, whatever the file's
    /// length unit is.
    fn unit(&self, w: &mut Writer, m: &Measure, plain: bool) -> Result<u64, P21Error> {
        let length = |w: &mut Writer| {
            if plain {
                millimetre(w)
            } else {
                Ok(self.length)
            }
        };
        let name = match &m.unit {
            Unit::Millimetre => return length(w),
            Unit::Radian => return Ok(self.rad),
            Unit::SquareMillimetre => {
                let length = length(w)?;
                return power(w, length, "AREA_UNIT", 2.0);
            }
            Unit::CubicMillimetre => {
                let length = length(w)?;
                return power(w, length, "VOLUME_UNIT", 3.0);
            }
            Unit::Gram => return si_unit(w, ("MASS_UNIT", None, "GRAM")),
            Unit::Second => return si_unit(w, ("TIME_UNIT", None, "SECOND")),
            Unit::Named(name) => &**name,
            Unit::Missing => "",
        };
        let sized = matches!(
            m.quantity,
            Quantity::Length
                | Quantity::Angle
                | Quantity::Area
                | Quantity::Volume
                | Quantity::Mass
                | Quantity::Time
        );
        // A reader would size the unit of such a quantity, and not give it as named.
        if let Some(units) = si_units(name).filter(|_| !sized) {
            return si_product(w, &units);
        }
        let stated = stated(&m.quantity);
        let dimension = stated.as_ref().map_or([0; 7], |k| k.dimension);
        let exponents = w.add(Instance::simple(
            "DIMENSIONAL_EXPONENTS",
            dimension
                .iter()
                .map(|x| Param::Real(f64::from(*x)))
                .collect(),
        ))?;
        // A unit the file has no size for: its name, or for a plain ratio that it is one.
        let mut records = vec![Record::new("NAMED_UNIT", vec![r(exponents)])];
        if name.is_empty() && m.quantity == Quantity::Ratio {
            records.push(Record::new("RATIO_UNIT", vec![]));
        } else {
            records.push(Record::new("CONTEXT_DEPENDENT_UNIT", vec![s(name)]));
            records.extend(
                stated
                    .and_then(|k| k.unit)
                    .map(|kind| Record::new(kind, vec![])),
            );
        }
        w.add(Instance::complex(records))
    }
}

/// An SI unit.
fn si_unit(w: &mut Writer, (kind, prefix, name): Si) -> Result<u64, P21Error> {
    let prefix = prefix.map_or(Param::Unset, |p| Param::Enum(p.into()));
    let mut records = vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("SI_UNIT", vec![prefix, Param::Enum(name.into())]),
    ];
    if !kind.is_empty() {
        records.push(Record::new(kind, vec![]));
    }
    w.add(Instance::complex(records))
}

/// The product of SI units: the unit itself where it is one, else a `DERIVED_UNIT`. Its elements are
/// a set, so a factor that comes twice (`metre metre`) has an element of its own each time.
fn si_product(w: &mut Writer, units: &[(Si, i32)]) -> Result<u64, P21Error> {
    if let [(unit, 1)] = units {
        return si_unit(w, *unit);
    }
    let mut elements = Vec::new();
    for (unit, exponent) in units {
        let unit = si_unit(w, *unit)?;
        let element = Instance::simple(
            "DERIVED_UNIT_ELEMENT",
            vec![r(unit), Param::Real(f64::from(*exponent))],
        );
        let shared = w.add(element.clone())?;
        elements.push(if elements.contains(&shared) {
            w.add_distinct(element)?
        } else {
            shared
        });
    }
    w.add(Instance::simple("DERIVED_UNIT", vec![refs(&elements)]))
}

/// The `PROPERTY_DEFINITION` `name` of `#of`.
fn property(w: &mut Writer, name: &str, of: u64) -> Result<u64, P21Error> {
    w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION",
        vec![s(name), Param::Unset, r(of)],
    ))
}

/// The item that states the number of what `name` says, a real as whole numbers are (section 7.2).
fn count(w: &mut Writer, name: &str, number: usize) -> Result<u64, P21Error> {
    w.add_distinct(Instance::simple(
        "INTEGER_REPRESENTATION_ITEM",
        vec![s(name), Param::Real(number as f64)],
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The faces a body is written with are looked through once, however many have attributes, and
    /// each is named by every entity it has.
    #[test]
    fn the_faces_of_a_body_are_looked_through_once() {
        const FACES: u32 = 1000;
        let list: Vec<(FaceId, Attribute<'_>)> = (0..FACES)
            .map(|face| {
                (
                    FaceId::from_raw(face),
                    Attribute::new("n", Value::Integer(1)),
                )
            })
            .collect();
        let mut looks = 0;
        // Two of each of twice as many faces, in the representation #7.
        let written = (0..4 * FACES)
            .map(|at| {
                (
                    FaceId::from_raw(at % (2 * FACES)),
                    7,
                    10_000 + u64::from(at),
                )
            })
            .inspect(|_| looks += 1);
        let mut w = Writer::new();
        let mut attributes = Attributes::new(true, 1, 2, 3);
        attributes.faces(&mut w, 0, 4, &list, written).unwrap();
        assert_eq!(looks, 4 * FACES);

        let section = w.finish(None);
        let named: Vec<&Param> = section
            .instances()
            .iter()
            .filter(|(_, e)| e.name() == "ITEM_IDENTIFIED_REPRESENTATION_USAGE")
            .map(|(_, e)| &e.params()[4])
            .collect();
        let set = |face: u64| {
            let ids = [10_000 + face, 10_000 + 2 * u64::from(FACES) + face];
            Param::typed("SET_REPRESENTATION_ITEM", refs(&ids))
        };
        let expected: Vec<Param> = (0..u64::from(FACES)).map(set).collect();
        assert_eq!(named, expected.iter().collect::<Vec<_>>());
    }
}
