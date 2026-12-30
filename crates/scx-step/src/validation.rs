// Written for solidcorex. Apache-2.0.
//! The validation properties a STEP file states (the CAx-IF recommended practice for geometric
//! and assembly validation properties; the pin's `solidcore_step::validation`, #24943, #24955):
//! a part's volume, surface area, centre and box, an assembly's number of children, and more,
//! which the writing system adds so that a reader can check what it built. [`read`] takes a
//! part's volume, areas and centres from the parsed [`Exchange`] in millimetres; [`compare`]
//! compares all it knows with what the caller measured of the bodies it built and gives an
//! [`Answer`] for each: it matches, it differs, it was not checked and why, or the file does not
//! state it. A face left out, a hole not cut or a part placed wrong shows there, where the import
//! would otherwise look whole. [`check`] gives the differences of what [`read`] reads alone, a
//! [`Mismatch`] each, within one limit for all ([`RELATIVE`]). An item that
//! a part has through two representations is one figure for [`read`] and [`check`], in the first
//! context that gives it a size, and one for each representation in [`compare`].
//!
//! A property is a `PROPERTY_DEFINITION` named `geometric validation property`, or described as one
//! where its name is another (`volume of #4613`), and so for the kinds below. Its
//! `PROPERTY_DEFINITION_REPRESENTATION` gives a representation of its values:
//! - `MEASURE_REPRESENTATION_ITEM`s named `volume measure` (a `VOLUME_MEASURE`), and
//!   `surface area measure`, `wetted area measure` (the outer shells' area) and
//!   `independent surface area measure` (the surface models' area), each an `AREA_MEASURE`, in
//!   the unit the item gives (a derived unit of length units), and `curve length measure` (a
//!   `LENGTH_MEASURE`);
//! - `CARTESIAN_POINT`s named `centre point` (the solids' centre) and `surface centre point` (the
//!   surface models'), and two named `bounding box corner point`, in the length unit of the
//!   representation's context.
//!
//! It is of a part (its `PRODUCT_DEFINITION_SHAPE`), of a `SHAPE_ASPECT` that names some of the
//! part's bodies, faces or edges, or of an occurrence, a part where an assembly places it. An
//! `assembly validation property` has an assembly's `number of children` and its
//! `notional solids centroid`. A `tessellated validation property` has the number of facets, the
//! area, the centre and the box of a part's meshes, or of one mesh. An `attribute validation
//! property` has the numbers of a part's user attributes, and a `pmi validation property` those
//! of its PMI records.
//!
//! [`read`] takes a part's values and passes over the rest, and over a figure in a unit whose
//! size the file does not state (a `CONTEXT_DEPENDENT_UNIT`). A centre whose context names no
//! single length unit of a stated size is one of those: nothing defaults to millimetres (the pin
//! reads it in millimetres). [`compare`] says of each value it cannot compare that it was not
//! checked. Each kind of value has its own limit there ([`Limits`]), the practice's unless the
//! caller gives another. Nothing here fails, and nothing here is on the import's path: a caller
//! that wants the check measures the bodies [`needed`] names, and what [`Found`] takes besides
//! them, and calls [`compare`].

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use scx_num::extent3d::Extent3d;
use scx_num::fmath::{cbrt, powi};
use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};
use scx_p21::product::{BodyKind, body_kind, representation_params};
use scx_p21::units::{UnitKind, length_mm, listed};

use crate::turned::{Digits, Turns};
use crate::units::scaled;

mod assembly;
mod attributes;
mod compare;
mod group_range;
mod items;
mod known;
mod limits;
mod meshes;
mod numbers;
mod outcome;
mod pmi;
pub(crate) mod sums;

pub use attributes::AttributeCount;
pub use compare::{Found, compare, needed, unit_name};
pub use items::measure_items;
pub(crate) use items::within;
pub(crate) use known::kind;
pub use limits::{Limits, Near};
pub use outcome::{Answer, Compared, Kind, On, Outcome, Report, Value, Why};

pub(crate) use assembly::{NAME as ASSEMBLY, NOTIONAL_NAME};
pub(crate) use meshes::{NAME as TESSELLATED, Sizes};
pub(crate) use numbers::{Gathered, Numbers, Says, decomposition};

/// The name every geometric validation property carries.
const NAME: &str = "geometric validation property";

/// The items a file lists as solids, beside those it gives by their construction
/// ([`BodyKind::is_constructed`]); every other body item (a surface model, a shell of one, a
/// tessellated shell) is a sheet, whose figures are the independent surface's (the pin's
/// `SOLID_ITEMS`).
const SOLID_ITEMS: [&str; 4] = [
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
    "FACETED_BREP",
    "TESSELLATED_SOLID",
];

/// How far a volume, an area or a centre may be from the file's figure for [`check`], as a
/// fraction of it (of the part's size, for a centre): validation properties are written to a few
/// significant figures, and the bodies are measured far finer than that (the pin's `RELATIVE`).
/// [`compare`] has a limit for each kind of value ([`Limits`]).
pub const RELATIVE: f64 = 1e-3;

/// The widest exponent of a derived unit's element read (the pin's bound): cubes at most.
const MAX_EXPONENT: i64 = 3;

/// The cubic or square millimetres ([`scale`]) in each unit asked for, by the unit and the power.
/// A derived unit can have as many elements as the file has room for, and every value can name
/// it: each is gone through once.
type Scales = BTreeMap<(u64, i64), Option<f64>>;

/// What a property states, in millimetres, in the part's coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Quantity {
    /// The solids' volume (mm³).
    Volume(f64),
    /// The solids' surface area, every shell's (mm²).
    Area(f64),
    /// The area of the solids' outer shells (mm²).
    WettedArea(f64),
    /// The surface models' area (mm²).
    SheetArea(f64),
    /// The solids' centre (mm).
    Centre([f64; 3]),
    /// The surface models' centre (mm).
    SheetCentre([f64; 3]),
}

impl Quantity {
    /// How a mismatch names it.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Volume(_) => "volume",
            Self::Area(_) => "surface area",
            Self::WettedArea(_) => "outer surface area",
            Self::SheetArea(_) => "sheet area",
            Self::Centre(_) => "centre",
            Self::SheetCentre(_) => "sheet centre",
        }
    }

    /// Whether it is a figure of the surface models rather than of the solids.
    #[must_use]
    pub const fn of_sheets(self) -> bool {
        matches!(self, Self::SheetArea(_) | Self::SheetCentre(_))
    }

    /// Which value it is, and the value.
    const fn figure(self) -> Figure {
        match self {
            Self::Volume(v) => (Kind::Volume, Value::Number(v)),
            Self::Area(a) => (Kind::Area, Value::Number(a)),
            Self::WettedArea(a) => (Kind::WettedArea, Value::Number(a)),
            Self::SheetArea(a) => (Kind::SheetArea, Value::Number(a)),
            Self::Centre(c) => (Kind::Centre, Value::Point(c)),
            Self::SheetCentre(c) => (Kind::SheetCentre, Value::Point(c)),
        }
    }

    /// The quantity a figure is; `None` for one of a kind that is none.
    const fn of(figure: Figure) -> Option<Self> {
        Some(match figure {
            (Kind::Volume, Value::Number(v)) => Self::Volume(v),
            (Kind::Area, Value::Number(a)) => Self::Area(a),
            (Kind::WettedArea, Value::Number(a)) => Self::WettedArea(a),
            (Kind::SheetArea, Value::Number(a)) => Self::SheetArea(a),
            (Kind::Centre, Value::Point(c)) => Self::Centre(c),
            (Kind::SheetCentre, Value::Point(c)) => Self::SheetCentre(c),
            _ => return None,
        })
    }
}

/// A value a file states, in millimetres, and which it is.
type Figure = (Kind, Value);

/// One figure a file states for a part.
#[derive(Clone, Debug, PartialEq)]
pub struct Stated {
    /// The `PROPERTY_DEFINITION` (entity id).
    pub property: u64,
    /// The part: the `PRODUCT_DEFINITION` (entity id) whose shape the property is defined on.
    pub definition: u64,
    /// The figure.
    pub quantity: Quantity,
}

/// A `PROPERTY_DEFINITION` with one `PROPERTY_DEFINITION_REPRESENTATION` of its values.
struct Property<'e> {
    /// The property (entity id).
    id: u64,
    /// What it is a property of (entity id).
    of: Option<u64>,
    /// The representation of its values (entity id).
    representation: Option<u64>,
    /// The representation's name.
    name: &'e str,
    /// The representation's items; `None` when it does not read.
    items: Option<&'e [Param]>,
    /// The representation's context (entity id).
    context: Option<u64>,
    /// The millimetres in the context's length unit ([`stated_length`]).
    length: Option<f64>,
}

impl Property<'_> {
    /// Whether its items are a cloud of sampling points on a face (the practice's section 6),
    /// which the representation's name says.
    fn is_cloud(&self) -> bool {
        ["smooth sampling points", "sharp sampling points"]
            .iter()
            .any(|n| self.name.trim().eq_ignore_ascii_case(n))
    }
}

/// The millimetres in the length unit of representation context `#id`, when it names one length
/// and the file states its size ([`length_mm`]).
fn stated_length(ex: &Exchange, id: u64) -> Option<f64> {
    let mut lengths = listed(ex, id)
        .into_iter()
        .filter(|(kind, _)| *kind == UnitKind::Length)
        .map(|(_, unit)| length_mm(ex, unit));
    let mm = lengths.next()??;
    lengths.all(|other| other == Some(mm)).then_some(mm)
}

/// The file's validation properties of the kind `wanted` ([`kind`]), in the order of their
/// `PROPERTY_DEFINITION_REPRESENTATION`s.
fn properties<'e>(ex: &'e Exchange, wanted: &str) -> Vec<Property<'e>> {
    properties_that(ex, |_, p| kind(p) == Some(wanted))
}

/// The file's properties that `wanted` picks by id and parameters, in the order of their
/// `PROPERTY_DEFINITION_REPRESENTATION`s. Many of those may name one property, whose texts can be as
/// long as the file, so `wanted` is asked once for each property.
fn properties_that(ex: &Exchange, wanted: impl Fn(u64, &[Param]) -> bool) -> Vec<Property<'_>> {
    let mut lengths: BTreeMap<u64, Option<f64>> = BTreeMap::new();
    let mut asked: BTreeMap<u64, bool> = BTreeMap::new();
    let mut out = Vec::new();
    for (_, e) in ex.instances() {
        let Some(link) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let Some(id) = link.first().and_then(Param::as_ref_id) else {
            continue;
        };
        let Some(p) = ex.get(id).and_then(|e| e.record("PROPERTY_DEFINITION")) else {
            continue;
        };
        if !*asked.entry(id).or_insert_with(|| wanted(id, p)) {
            continue;
        }
        let representation = link.get(1).and_then(Param::as_ref_id);
        let r = representation
            .and_then(|r| ex.get(r))
            .and_then(representation_params)
            .unwrap_or(&[]);
        let context_id = r.get(2).and_then(Param::as_ref_id);
        out.push(Property {
            id,
            of: p.get(2).and_then(Param::as_ref_id),
            representation,
            name: r.first().and_then(Param::as_str).unwrap_or(""),
            items: r.get(1).and_then(Param::as_list),
            context: context_id,
            length: context_id
                .and_then(|c| *lengths.entry(c).or_insert_with(|| stated_length(ex, c))),
        });
    }
    out
}

/// The items a walk of a file's validation properties may still look at. The properties of a
/// file of n entities can list n items each, so a file made to can ask for n² steps; one that
/// states its values once needs fewer steps than it has entities. [`compare`] keeps to it.
struct Walk {
    left: usize,
    over: bool,
}

impl Walk {
    fn new(ex: &Exchange) -> Self {
        Self {
            left: ex.len().saturating_mul(4),
            over: false,
        }
    }

    /// Takes a step; `false` when there is none left.
    fn step(&mut self) -> bool {
        match self.left.checked_sub(1) {
            Some(left) => self.left = left,
            None => self.over = true,
        }
        !self.over
    }

    /// Whether a step was asked for past the last.
    const fn over(&self) -> bool {
        self.over
    }
}

/// Every figure the file's geometric validation properties state for its parts, in the order of
/// their `PROPERTY_DEFINITION_REPRESENTATION`s and, within one, of the representation's items;
/// an item a part's properties list again is read once, from the first that gives it a size.
///
/// The list is whole however often a file lists its items, since [`check`] has no way to say
/// that a figure is missing from it; [`compare`], which has, stops at a limit.
#[must_use]
pub fn read(ex: &Exchange) -> Vec<Stated> {
    let mut stated = Vec::new();
    let mut seen: BTreeSet<(u64, u64)> = BTreeSet::new();
    let mut walked: BTreeSet<(u64, Option<u64>)> = BTreeSet::new();
    let mut scales = Scales::new();
    for p in properties(ex, NAME) {
        let Some(definition) = p.of.and_then(|t| part(ex, t)) else {
            continue;
        };
        // A representation reads the same for a part each time it is linked to it.
        if !walked.insert((definition, p.representation)) {
            continue;
        }
        for item in p.items.unwrap_or(&[]) {
            let Some(item) = item.as_ref_id() else {
                continue;
            };
            if seen.contains(&(definition, item)) {
                continue;
            }
            let figure = figure(ex, item, p.length, &Kind::GEOMETRIC, &mut scales).ok();
            if let Some(quantity) = figure.and_then(Quantity::of) {
                seen.insert((definition, item));
                stated.push(Stated {
                    property: p.id,
                    definition,
                    quantity,
                });
            }
        }
    }
    stated
}

/// Whether `name` is a string that is `wanted` but for case and surrounding spaces.
fn named(name: Option<&Param>, wanted: &str) -> bool {
    name.and_then(Param::as_str)
        .is_some_and(|n| n.trim().eq_ignore_ascii_case(wanted))
}

/// What `#id` is the shape of: a part or an occurrence, for a `PRODUCT_DEFINITION_SHAPE` of a
/// `PRODUCT_DEFINITION` or of a `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, or some of a part's geometry,
/// for a `SHAPE_ASPECT`. `None` for anything else.
fn shape_of(ex: &Exchange, id: u64) -> Option<On> {
    if items::is_aspect(ex, id) {
        return Some(On::Aspect(id));
    }
    let e = ex.get(id)?;
    let own = e.record("PRODUCT_DEFINITION_SHAPE")?;
    // A complex instance has it in the PROPERTY_DEFINITION it is.
    let shape = if e.is_complex() {
        e.record("PROPERTY_DEFINITION")?
    } else {
        own
    };
    let of = shape.get(2)?.as_ref_id()?;
    if is_definition(ex, of) {
        Some(On::Part(of))
    } else if is_occurrence(ex, of) {
        Some(On::Occurrence(of))
    } else {
        None
    }
}

/// The product definition whose shape `#id` is ([`shape_of`], not of an occurrence).
fn part(ex: &Exchange, id: u64) -> Option<u64> {
    match shape_of(ex, id) {
        Some(On::Part(definition)) => Some(definition),
        _ => None,
    }
}

/// Whether `#id` is a product definition.
fn is_definition(ex: &Exchange, id: u64) -> bool {
    ex.get(id).is_some_and(|e| {
        e.has("PRODUCT_DEFINITION") || e.has("PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
    })
}

/// Whether `#id` is a use of a part in an assembly, one of those the number of children counts.
pub(crate) fn is_occurrence(ex: &Exchange, id: u64) -> bool {
    ex.get(id)
        .is_some_and(|e| e.has("NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
}

/// Why an item states no figure.
enum Unread<'e> {
    /// Its name is none this module reads (empty: it has none).
    Name(&'e str),
    /// Its value is not one of its kind.
    Value(Kind),
    /// Its unit has no size; the unit, when a measure names one.
    Unit(Kind, Option<u64>),
}

/// The name of a representation item (empty: it has none).
pub(crate) fn item_name(e: &Instance) -> &str {
    // A simple item carries its name first; a complex one in its REPRESENTATION_ITEM record.
    let name = if e.is_complex() {
        e.record("REPRESENTATION_ITEM").and_then(<[Param]>::first)
    } else {
        e.params().first()
    };
    name.and_then(Param::as_str).unwrap_or("")
}

/// The point item `e` states as its value of `kind`, in millimetres (`length` as for
/// [`quantity`]).
fn point(e: &Instance, kind: Kind, length: Option<f64>) -> Result<[f64; 3], Unread<'_>> {
    let bad = || Unread::Value(kind);
    let point = e.record("CARTESIAN_POINT").ok_or_else(bad)?;
    let coordinates = point.get(usize::from(!e.is_complex()));
    let Some([x, y, z]) = coordinates.and_then(Param::as_list) else {
        return Err(bad());
    };
    let [Some(x), Some(y), Some(z)] = [x, y, z].map(Param::as_f64) else {
        return Err(bad());
    };
    let length = length.ok_or(Unread::Unit(kind, None))?;
    match [x, y, z].map(|v| scaled(v, length)) {
        [Some(x), Some(y), Some(z)] => Ok([x, y, z]),
        _ => Err(bad()),
    }
}

/// The figure validation item `#id` states, scaled to millimetres (`length`: the millimetres in
/// its representation context's length unit, [`stated_length`]). It is one of `kinds`.
fn figure<'e>(
    ex: &'e Exchange,
    id: u64,
    length: Option<f64>,
    kinds: &[Kind],
    scales: &mut Scales,
) -> Result<Figure, Unread<'e>> {
    let e = ex.get(id).ok_or(Unread::Value(Kind::Other))?;
    let name = item_name(e);
    let kind = Kind::of(name, kinds).ok_or(Unread::Name(name))?;
    let bad = || Unread::Value(kind);
    if kind.is_point() {
        return Ok((kind, Value::Point(point(e, kind, length)?)));
    }
    if kind.is_count() {
        return Ok((kind, Value::Count(count(e).ok_or_else(bad)?)));
    }
    let item = e.record("MEASURE_REPRESENTATION_ITEM").ok_or_else(bad)?;
    // A simple item is (name, value, unit); a complex one keeps its value and unit in
    // MEASURE_WITH_UNIT.
    let (value, unit) = if e.is_complex() {
        let measure = e.record("MEASURE_WITH_UNIT").ok_or_else(bad)?;
        (measure.first(), measure.get(1))
    } else {
        (item.get(1), item.get(2))
    };
    let (measure, dimension) = match kind {
        Kind::Volume => ("VOLUME_MEASURE", 3),
        Kind::Area | Kind::WettedArea | Kind::SheetArea | Kind::MeshArea => ("AREA_MEASURE", 2),
        Kind::Length | Kind::CurveLength => ("LENGTH_MEASURE", 1),
        _ => return Err(bad()),
    };
    let Some(Param::Typed { name, value }) = value else {
        return Err(bad());
    };
    // The practice's name of a length's type, and the one the schema has for lengths over 0.
    let named = name == measure || dimension == 1 && name == "POSITIVE_LENGTH_MEASURE";
    let value = value.as_f64().filter(|_| named).ok_or_else(bad)?;
    let unit = unit.and_then(Param::as_ref_id);
    let size = unit
        .and_then(|u| match dimension {
            1 => length_mm(ex, u),
            _ => *scales
                .entry((u, dimension))
                .or_insert_with(|| scale(ex, u, dimension)),
        })
        .ok_or(Unread::Unit(kind, unit))?;
    let v = scaled(value, size).ok_or_else(bad)?;
    Ok((kind, Value::Number(v)))
}

/// The count item `e` states: an `INTEGER_REPRESENTATION_ITEM`, whose value is a real number in
/// the file (`4.`), or a `VALUE_REPRESENTATION_ITEM` of a `COUNT_MEASURE` or, as older files
/// write it, of a `NUMERIC_MEASURE`. A simple item has its name before it; a complex one has the
/// name in its `REPRESENTATION_ITEM`, and an integer item's number in the `LITERAL_NUMBER` it is
/// (some files have it in the `INTEGER_REPRESENTATION_ITEM`).
pub(crate) fn count(e: &Instance) -> Option<u64> {
    let at = usize::from(!e.is_complex());
    let count = if let Some(item) = e.record("INTEGER_REPRESENTATION_ITEM") {
        let own = item.get(at);
        own.or_else(|| e.record("LITERAL_NUMBER")?.first())?
    } else {
        match e.record("VALUE_REPRESENTATION_ITEM")?.get(at)? {
            Param::Typed { name, value }
                if matches!(name.as_str(), "COUNT_MEASURE" | "NUMERIC_MEASURE") =>
            {
                value
            }
            _ => return None,
        }
    };
    u64::try_from(count.as_i64()?).ok()
}

/// The elements of derived unit `#id`, when it is one.
fn elements(ex: &Exchange, id: u64) -> Option<&[Param]> {
    let e = ex.get(id)?;
    ["DERIVED_UNIT", "AREA_UNIT", "VOLUME_UNIT"]
        .into_iter()
        .find_map(|n| e.record(n)?.first()?.as_list())
}

/// The cubic or square millimetres in unit `#id`: a derived unit (`DERIVED_UNIT`, `AREA_UNIT`,
/// `VOLUME_UNIT`) of length units whose whole-number exponents add up to `dimension`. `None` for
/// any other unit, or one of a length whose size the file does not state ([`length_mm`]).
pub(crate) fn scale(ex: &Exchange, id: u64, dimension: i64) -> Option<f64> {
    let mut scale = 1.0;
    let mut sum = 0;
    for element in elements(ex, id)? {
        let p = ex
            .get(element.as_ref_id()?)?
            .record("DERIVED_UNIT_ELEMENT")?;
        let mm = length_mm(ex, p.first()?.as_ref_id()?)?;
        let exponent = p
            .get(1)?
            .as_i64()
            .filter(|x| (-MAX_EXPONENT..=MAX_EXPONENT).contains(x))?;
        sum += exponent;
        scale *= powi(mm, i32::try_from(exponent).ok()?);
    }
    (sum == dimension && scale.is_finite() && scale > 0.0).then_some(scale)
}

/// One body the caller built, measured in its part's coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Measured {
    /// Its volume (mm³; 0 for an open body).
    pub volume: f64,
    /// Its surface area, every shell's (mm²).
    pub area: f64,
    /// How many shells its material has: one, and one more for each cavity. (Those of a `Brep`'s
    /// solid regions: [`Brep::shells`](scx_brep::Brep::shells) also has the outside's.)
    pub shells: usize,
    /// Its centre: of its volume, or of its area for an open body (mm).
    pub centroid: [f64; 3],
    /// Whether it is a closed solid.
    pub closed: bool,
}

/// A body item of a part (a solid, a surface model or a shell of one), as the caller read it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PartItem {
    /// The file's item (entity id).
    pub item: u64,
    /// The body it became (the caller's index); `None` when it was not imported.
    pub body: Option<usize>,
}

/// A part (a product definition) at one place the caller read it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PartBodies {
    /// The `PRODUCT_DEFINITION` (entity id).
    pub definition: u64,
    /// Its name, for the mismatches (empty: it has none).
    pub name: String,
    /// It places parts of its own (an assembly).
    pub assembly: bool,
    /// Its own body items at this place, those that came in and those that did not, but those
    /// the file hides. An item that became several bodies (a surface model of open and closed
    /// shells) is there once for each.
    pub items: Vec<PartItem>,
}

/// The parts a figure in `stated` is about, each at the first of `parts` that is its definition,
/// but assemblies: a figure on an assembly is a total over the parts it places, which the import
/// does not compose, so it is not compared, rather than compared with the assembly's own bodies
/// alone.
fn checked<'p>(stated: &[Stated], parts: &'p [PartBodies]) -> BTreeMap<u64, &'p PartBodies> {
    let wanted: BTreeSet<u64> = stated.iter().map(|s| s.definition).collect();
    let mut first: BTreeMap<u64, &PartBodies> = BTreeMap::new();
    for part in parts.iter().filter(|p| wanted.contains(&p.definition)) {
        first.entry(part.definition).or_insert(part);
    }
    first.retain(|_, p| !p.assembly);
    first
}

/// The bodies [`check`] needs measured for `stated`: those of the parts its figures are about,
/// in index order. ([`needed`] says which [`compare`] does.)
#[must_use]
pub fn covered(stated: &[Stated], parts: &[PartBodies]) -> Vec<usize> {
    let bodies: BTreeSet<usize> = checked(stated, parts)
        .values()
        .flat_map(|p| p.items.iter().filter_map(|i| i.body))
        .collect();
    bodies.into_iter().collect()
}

/// Why a figure was not compared.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unchecked {
    /// A body item of its part did not come in.
    NotImported,
    /// A body could not be measured, or it, or the bodies' total with it, is not finite.
    Unmeasured,
    /// A solid came in as an open surface of the faces that read (for the solids' figures).
    Opened,
}

/// What bodies of one kind (solids, or sheets) add up to.
#[derive(Clone, Copy, Debug)]
#[allow(clippy::large_enum_variant)] // a plain `Copy` value, and nearly every one is `Known`
enum Totals {
    /// They cannot be added up, and why.
    Unknown(Why),
    /// Their sums.
    Known(Sum),
}

/// The sums of some bodies.
#[derive(Clone, Copy, Debug)]
struct Sum {
    volume: f64,
    area: f64,
    /// Their volume-weighted centres, not yet divided.
    by_volume: [f64; 3],
    /// Their area-weighted centres, not yet divided.
    by_area: [f64; 3],
    /// How far each of the two may be off by the digits the file writes its places with, and by the
    /// rounding of these ([`Written::turn`](crate::turned::Written::turn)).
    written: [f64; 2],
    /// The same if directions that seem exact were rounded too
    /// ([`Written::open`](crate::turned::Written::open)).
    open: [f64; 2],
    /// What of `open` is not by the one place of `turns`.
    others: [f64; 2],
    /// Which of the places they stand in the digits may have turned.
    turns: Turns,
    /// Whether each has one shell.
    single_shells: bool,
    /// Whether any has the centre of its volume, which is not its area's.
    closed: bool,
    /// Whether there is any.
    any: bool,
    /// The first item of their shapes that is not in the file: it may have been one of them.
    dangling: Option<u64>,
}

impl Sum {
    /// No bodies.
    const NONE: Self = Self {
        volume: 0.0,
        area: 0.0,
        by_volume: [0.0; 3],
        by_area: [0.0; 3],
        written: [0.0; 2],
        open: [0.0; 2],
        others: [0.0; 2],
        turns: Turns::None,
        single_shells: true,
        closed: false,
        any: false,
        dangling: None,
    };

    /// Whether every sum is a number.
    fn is_finite(&self) -> bool {
        [self.volume, self.area]
            .into_iter()
            .chain(self.by_volume)
            .chain(self.by_area)
            .all(f64::is_finite)
    }

    /// These bodies and `more`.
    fn and(&self, more: &Self) -> Self {
        let sum = |a: [f64; 3], b: [f64; 3]| {
            let ([ax, ay, az], [bx, by, bz]) = (a, b);
            [ax + bx, ay + by, az + bz]
        };
        let both = |[av, aa]: [f64; 2], [bv, ba]: [f64; 2]| [av + bv, aa + ba];
        Self {
            volume: self.volume + more.volume,
            area: self.area + more.area,
            by_volume: sum(self.by_volume, more.by_volume),
            by_area: sum(self.by_area, more.by_area),
            written: both(self.written, more.written),
            open: both(self.open, more.open),
            others: both(self.others, more.others),
            turns: match (self.turns, more.turns) {
                (turns, _) if !more.any => turns,
                (_, turns) if !self.any => turns,
                (turns, more) => turns.beside(more),
            },
            single_shells: self.single_shells && more.single_shells,
            closed: self.closed || more.closed,
            any: self.any || more.any,
            dangling: self.dangling.or(more.dangling),
        }
    }
}

/// Whether body item `#item` is a solid; every other is a sheet.
fn solid(ex: &Exchange, item: u64) -> bool {
    ex.get(item).is_some_and(|e| {
        e.records().iter().any(|r| {
            SOLID_ITEMS.contains(&r.name.as_str())
                || body_kind(&r.name).is_some_and(BodyKind::is_constructed)
        })
    })
}

/// The totals of the solids (`sheets` false) or sheets among a part's `items`, from `measured`; `open`
/// says how far the digits of the mapped items that place a body leave open where its centre is, by its
/// index, where any do.
fn totals<'p>(
    ex: &Exchange,
    items: impl IntoIterator<Item = &'p PartItem>,
    sheets: bool,
    measured: &BTreeMap<usize, Measured>,
    open: impl Fn(usize) -> Option<Digits>,
) -> Totals {
    let (mut sum, mut unmeasured, mut opened) = (Sum::NONE, None, None);
    let mut overflowed = None;
    for i in items {
        // A body of the other kind has no part in these totals, whatever became of it.
        if solid(ex, i.item) == sheets {
            continue;
        }
        let Some(k) = i.body else {
            return bodies(Unchecked::NotImported, i.item);
        };
        let Some(m) = measured.get(&k).filter(|m| {
            [m.volume, m.area]
                .into_iter()
                .chain(m.centroid)
                .all(f64::is_finite)
        }) else {
            unmeasured = unmeasured.or(Some(i.item));
            continue;
        };
        if !sheets && !m.closed {
            opened = opened.or(Some(i.item));
            continue;
        }
        let digits = open(k).unwrap_or(Digits::NONE);
        let of = |by: f64| {
            let off = |w: f64| if by > 0.0 { by * w } else { 0.0 };
            [off(m.volume), off(m.area)]
        };
        sum = sum.and(&Sum {
            volume: m.volume,
            area: m.area,
            by_volume: m.centroid.map(|c| c * m.volume),
            by_area: m.centroid.map(|c| c * m.area),
            written: of(digits.turn),
            open: of(digits.open),
            others: of(digits.others),
            turns: digits.turns,
            single_shells: m.shells <= 1,
            closed: m.closed,
            any: true,
            dangling: None,
        });
        // Finite bodies can add up to more than a number holds, and nothing compares with that.
        if !sum.is_finite() {
            overflowed = overflowed.or(Some(i.item));
        }
    }
    if let Some(item) = unmeasured.or(overflowed) {
        bodies(Unchecked::Unmeasured, item)
    } else if let Some(item) = opened {
        bodies(Unchecked::Opened, item)
    } else {
        Totals::Known(sum)
    }
}

/// Sums not known because of body item `#item`.
const fn bodies(why: Unchecked, item: u64) -> Totals {
    Totals::Unknown(Why::Bodies { why, item })
}

/// How a figure and the bodies differ.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Finding {
    /// A volume or an area past [`RELATIVE`] of the file's figure.
    Differs {
        /// The file's figure.
        stated: f64,
        /// The bodies' total.
        measured: f64,
    },
    /// A centre past [`RELATIVE`] of the part's size from the file's.
    Moved {
        /// The file's centre.
        stated: [f64; 3],
        /// The bodies' centre.
        measured: [f64; 3],
        /// How far apart, mm.
        distance: f64,
    },
    /// The figure was not compared.
    Unchecked(Unchecked),
}

/// A figure the bodies of its part do not match, or could not be compared with.
#[derive(Clone, Debug, PartialEq)]
pub struct Mismatch {
    /// The part (`PRODUCT_DEFINITION` entity id).
    pub definition: u64,
    /// Its name, trimmed (empty: it has none).
    pub part: String,
    /// The file's figure.
    pub quantity: Quantity,
    /// How they differ.
    pub finding: Finding,
}

impl fmt::Display for Mismatch {
    /// The pin's wording of the import warning.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.part.is_empty() {
            f.write_str("a part")?;
        } else {
            write!(f, "part '{}'", self.part)?;
        }
        let what = self.quantity.name();
        let unit = if matches!(self.quantity, Quantity::Volume(_)) {
            "mm³"
        } else {
            "mm²"
        };
        match self.finding {
            Finding::Unchecked(why) => {
                let why = match why {
                    Unchecked::NotImported => "some of its bodies were not imported",
                    Unchecked::Unmeasured => "some of its bodies could not be measured",
                    Unchecked::Opened => "some of its solids came in as open surfaces",
                };
                write!(f, ": its {what} the file states was not checked: {why}")
            }
            Finding::Differs { stated, measured } => {
                write!(
                    f,
                    ": the file states its {what} as {stated:.6} {unit}; it imported as {measured:.6} {unit}"
                )?;
                if stated == 0.0 {
                    Ok(())
                } else {
                    let off = 100.0 * (measured - stated).abs() / stated.abs();
                    write!(f, " ({off:.3}% off)")
                }
            }
            Finding::Moved {
                stated: [sx, sy, sz],
                measured: [mx, my, mz],
                distance,
            } => write!(
                f,
                ": the file states its {what} at ({sx:.4}, {sy:.4}, {sz:.4}) mm; it imported at ({mx:.4}, {my:.4}, {mz:.4}) mm, {distance:.4} mm away"
            ),
        }
    }
}

/// What comparing a figure with the bodies' totals says.
enum Judged {
    /// It is theirs, within what it was compared to (none for a count).
    Matches(Option<Compared>),
    /// It differs.
    Off {
        /// The file's figure.
        stated: Value,
        /// The bodies'.
        found: Value,
        /// By how much, and how much it might.
        compared: Option<Compared>,
    },
    /// It was not compared.
    Skipped(Why),
}

/// `stated` against what was built: whether they are at most `limit` apart, in their own unit;
/// not when that is no number. Nothing is said of values past what a number holds: not where one
/// of the two or the distance between them is, or where there is no `limit` for the size. A
/// distance that comes out infinite may be one that a number just holds, rounded up.
fn near(stated: Value, found: Value, limit: Option<f64>) -> Judged {
    let off = stated.distance(found).unwrap_or(f64::NAN);
    let known = stated.is_finite() && found.is_finite() && off.is_finite();
    let Some(limit) = limit.filter(|_| known) else {
        return Judged::Skipped(Why::TooLarge);
    };
    let compared = Some(Compared { off, limit });
    if off <= limit {
        Judged::Matches(compared)
    } else {
        Judged::Off {
            stated,
            found,
            compared,
        }
    }
}

/// A volume, an area or a length against what was built, to `limit` of the file's (none is within
/// a limit below 0, not even 0 of 0).
fn scalar(stated: f64, measured: f64, limit: f64) -> Judged {
    let limit = if limit >= 0.0 {
        limit * stated.abs()
    } else {
        f64::NAN
    };
    near(Value::Number(stated), Value::Number(measured), Some(limit))
}

/// A count against what was built.
fn counted(stated: u64, found: u64) -> Judged {
    if stated == found {
        Judged::Matches(None)
    } else {
        Judged::Off {
            stated: Value::Count(stated),
            found: Value::Count(found),
            compared: None,
        }
    }
}

/// How far apart two points are.
fn apart([ax, ay, az]: [f64; 3], [bx, by, bz]: [f64; 3]) -> f64 {
    sums::norm([ax - bx, ay - by, az - bz])
}

/// The space diagonal of a box.
fn diagonal(b: Extent3d) -> f64 {
    let [low, high] = corners(b);
    apart(low, high)
}

/// The least and the greatest corner of a box.
pub(crate) fn corners(b: Extent3d) -> [[f64; 3]; 2] {
    [
        [b.x_min(), b.y_min(), b.z_min()],
        [b.x_max(), b.y_max(), b.z_max()],
    ]
}

/// A box against what was built: the farther of its two corners counts (the practice's section
/// 4.13.2).
fn judged_box(stated: [[f64; 3]; 2], found: Extent3d, limit: Near) -> Judged {
    let ends = Value::Box(corners(found));
    near(Value::Box(stated), ends, limit.of(diagonal(found)))
}

/// A centre against that of `sum`'s volume, or of its area (`by_area`), by what is near for their
/// `size` (nothing to compare when that has no weight), or by the digits ([`by_digits`]).
fn centre(stated: [f64; 3], sum: &Sum, by_area: bool, size: f64, limit: Near) -> Judged {
    let (weighted, w, [turn, open, others]) = if by_area {
        let digits = [sum.written, sum.open, sum.others].map(|[_, by_area]| by_area);
        (sum.by_area, sum.area, digits)
    } else {
        let digits = [sum.written, sum.open, sum.others].map(|[by_volume, _]| by_volume);
        (sum.by_volume, sum.volume, digits)
    };
    if w.is_nan() || w <= 0.0 {
        return Judged::Skipped(Why::NoSize);
    }
    let measured = weighted.map(|x| x / w);
    let judged = near(Value::Point(stated), Value::Point(measured), limit.of(size));
    let digits = Digits {
        turn: turn / w,
        open: open / w,
        others: others / w,
        turns: sum.turns,
    };
    by_digits(judged, [measured, stated], &digits, size, 0.0)
}

/// `judged`, what the centre `stated` is against that `found` of things of the `size`, where they may
/// be apart by `digits`, and by `error` for another reason.
///
/// Where it is further off, the digits the file writes the places with may still allow it. How far
/// they do is a bound on the way a point goes, not a proof that it goes there. Beyond the widest, that
/// of [`Written::open`](crate::turned::Written::open), it differs. Within that the centre matches
/// only where all things are turned by one place and directions are found for it that are written
/// with the same digits and take them there ([`Turn::takes`](crate::turned::Turn::takes)), and it
/// differs where no turn does ([`Turn::keeps`](crate::turned::Turn::keeps)). Else the digits leave it
/// open: where none are found, where several places are turned, and where they allow more than the
/// `size`.
fn by_digits(
    judged: Judged,
    [found, stated]: [[f64; 3]; 2],
    digits: &Digits,
    size: f64,
    error: f64,
) -> Judged {
    let Judged::Off {
        compared: Some(Compared { off, limit }),
        ..
    } = judged
    else {
        return judged;
    };
    // Nothing is within a limit that is none, or below 0.
    if limit.is_nan() || limit < 0.0 || off > limit + error + digits.open {
        return judged;
    }
    match digits.turns {
        Turns::One(turn) if digits.others <= limit => {
            let slack = limit + error + digits.others;
            if !turn.keeps(found, stated, slack) {
                judged
            } else if off > limit + digits.turn
                || digits.turn > size
                || !turn.takes(found, stated, limit + digits.others)
            {
                Judged::Skipped(Why::FewDigits)
            } else {
                let limit = limit + digits.turn;
                Judged::Matches(Some(Compared { off, limit }))
            }
        }
        _ => Judged::Skipped(Why::FewDigits),
    }
}

/// `judged`, of a box, where each point of what is in it may be off by `open` mm for the digits of its
/// places, and a corner by `error` for another reason: a corner of the box by the first on each axis.
/// A box says nothing of how it was turned, so it is left open then.
fn box_by_digits(judged: Judged, open: f64, error: f64) -> Judged {
    match judged {
        Judged::Off {
            compared: Some(Compared { off, limit }),
            ..
        } if limit >= 0.0 && open > 0.0 && off <= limit + error + 3.0_f64.sqrt() * open => {
            Judged::Skipped(Why::FewDigits)
        }
        judged => judged,
    }
}

/// Figure `stated` of a part against its bodies, `sums` giving the totals of its solids
/// (`false`) or its sheets; `limits` and `size` as for [`judged`]. A file this crate wrote before
/// PF8662 states the area of both together under the solids' name: that is no difference, and not
/// the solids' area either.
fn judged_of_part(
    stated: Figure,
    mut sums: impl FnMut(bool) -> Totals,
    limits: &Limits,
    size: impl FnOnce(&Sum) -> f64,
) -> Judged {
    let sheets = matches!(stated.0, Kind::SheetArea | Kind::SheetCentre);
    let judged = judged(stated, &sums(sheets), limits, size);
    if let ((Kind::Area, Value::Number(area)), Judged::Off { .. } | Judged::Skipped(Why::NoBodies)) =
        (stated, &judged)
        && let (Totals::Known(solids), Totals::Known(sheets)) = (sums(false), sums(true))
        && sheets.any
        && matches!(
            scalar(area, solids.area + sheets.area, limits.area),
            Judged::Matches(_)
        )
    {
        return Judged::Skipped(Why::AreaOfBoth);
    }
    judged
}

/// Figure `stated`, which is `kind`, against the totals `sum` of the bodies it is of; `size` is
/// theirs, when it is known better than from their volume or area.
fn judged(
    (kind, stated): Figure,
    sum: &Totals,
    limits: &Limits,
    size: impl FnOnce(&Sum) -> f64,
) -> Judged {
    let sum = match sum {
        Totals::Unknown(why) => return Judged::Skipped(*why),
        // An assembly's: a part's own are told from the body at fault ([`totals`]).
        Totals::Known(sum) if !sum.is_finite() => return Judged::Skipped(Why::TooLarge),
        Totals::Known(Sum { any: false, .. }) => return Judged::Skipped(Why::NoBodies),
        Totals::Known(sum) => sum,
    };
    match (kind, stated) {
        (Kind::Volume, Value::Number(v)) => scalar(v, sum.volume, limits.volume),
        (Kind::WettedArea, _) if !sum.single_shells => Judged::Skipped(Why::InnerShells),
        (Kind::Area | Kind::SheetArea | Kind::WettedArea, Value::Number(a)) => {
            scalar(a, sum.area, limits.area)
        }
        (Kind::Centre, Value::Point(c)) => centre(c, sum, false, size(sum), limits.centre),
        // Not even where the two agree: the file may state the wrong one of them.
        (Kind::SheetCentre, Value::Point(_)) if sum.closed => Judged::Skipped(Why::CentreOfVolume),
        (Kind::SheetCentre, Value::Point(c)) => centre(c, sum, true, size(sum), limits.centre),
        _ => Judged::Skipped(Why::Unsupported),
    }
}

/// A [`Mismatch`] for each figure in `stated` that the bodies of `parts` do not match, and for
/// each one that could not be checked because a body item of its part, of the kind it is of (a
/// solid, or a sheet), did not come in, could not be measured, or (a solid) came in open. A
/// figure not compared for another reason is passed over here; [`compare`] has an answer for
/// every one.
///
/// A part is checked at the first of `parts` that is its definition; an assembly is not
/// ([`covered`] says which bodies that needs). `measured` holds the bodies measured in their
/// part's coordinates. A solid's figures are its solids' totals (a volume-weighted centre), a
/// sheet's its surface models' (an area-weighted centre). A volume or an area matches when it is
/// within [`RELATIVE`] of the file's figure, a centre when it is within [`RELATIVE`] of the
/// part's size (the side of a cube of its volume, or of a square of its area); the outer area is
/// compared only when each body has one shell, the measured area being every shell's. A surface
/// model that came in as a closed solid has the centre of its volume, which says nothing against
/// the file's centre of the area.
#[must_use]
pub fn check(
    ex: &Exchange,
    stated: &[Stated],
    parts: &[PartBodies],
    measured: &BTreeMap<usize, Measured>,
) -> Vec<Mismatch> {
    let parts = checked(stated, parts);
    let mut sums: BTreeMap<(u64, bool), Totals> = BTreeMap::new();
    let mut out = Vec::new();
    for s in stated {
        let Some(part) = parts.get(&s.definition) else {
            continue;
        };
        // The part's size is the side of a cube of its volume, or of a square of its area.
        let sheets = s.quantity.of_sheets();
        let size = |sum: &Sum| {
            if sheets {
                sum.area.sqrt()
            } else {
                cbrt(sum.volume)
            }
        };
        let sums = |sheets| {
            *sums
                .entry((s.definition, sheets))
                .or_insert_with(|| totals(ex, &part.items, sheets, measured, |_| None))
        };
        let judged = judged_of_part(s.quantity.figure(), sums, &Limits::all(RELATIVE), size);
        let finding = match judged {
            Judged::Off {
                stated: Value::Number(stated),
                found: Value::Number(measured),
                ..
            } => Some(Finding::Differs { stated, measured }),
            Judged::Off {
                stated: Value::Point(stated),
                found: Value::Point(measured),
                ..
            } => Some(Finding::Moved {
                stated,
                measured,
                distance: apart(stated, measured),
            }),
            Judged::Skipped(Why::Bodies { why, .. }) => Some(Finding::Unchecked(why)),
            Judged::Skipped(Why::TooLarge) => Some(Finding::Unchecked(Unchecked::Unmeasured)),
            // Two values of one figure are of one form.
            Judged::Matches(_) | Judged::Skipped(_) | Judged::Off { .. } => None,
        };
        out.extend(finding.map(|finding| Mismatch {
            definition: s.definition,
            part: part.name.trim().to_owned(),
            quantity: s.quantity,
            finding,
        }));
    }
    out
}
