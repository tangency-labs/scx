// Written for solidcorex. Apache-2.0.
//! The geometric validation properties a STEP file states for its parts (the CAx-IF recommended
//! practice for geometric validation properties; the pin's `solidcore_step::validation`, #24943,
//! #24955): a part's volume, surface area and centre, which the writing system adds so that a
//! reader can check what it built. [`read`] takes them from the parsed [`Exchange`] in
//! millimetres; [`check`] compares them with what the caller measured of the bodies it built and
//! gives a [`Mismatch`] for each part that differs. A face left out, a hole not cut or a part
//! placed wrong shows there, where the import would otherwise look whole.
//!
//! A property is a `PROPERTY_DEFINITION` named `geometric validation property` on a part's
//! `PRODUCT_DEFINITION_SHAPE`, whose `PROPERTY_DEFINITION_REPRESENTATION` gives a representation
//! of its values:
//! - `MEASURE_REPRESENTATION_ITEM`s named `volume measure` (a `VOLUME_MEASURE`), and
//!   `surface area measure`, `wetted area measure` (the outer shells' area) and
//!   `independent surface area measure` (the surface models' area), each an `AREA_MEASURE`, in
//!   the unit the item gives (a derived unit of length units);
//! - `CARTESIAN_POINT`s named `centre point` (the solids' centre) and `surface centre point` (the
//!   surface models'), in the length unit of the representation's context.
//!
//! Anything else is not read: a property of a shape aspect (some of a part's solids) or of an
//! occurrence, a figure of faces or curves, a figure in a unit that cannot be read. A centre
//! whose context names no single length unit is one of those: nothing defaults to millimetres
//! (the pin reads it in millimetres). Nothing here fails, and nothing here is on the import's
//! path: a caller that wants the check measures the bodies [`covered`] names and calls [`check`].

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use scx_num::fmath::{cbrt, powi};
use scx_p21::Exchange;
use scx_p21::exchange::Param;
use scx_p21::product::representation_params;
use scx_p21::units::{UnitKind, context, unit_factor};

/// The name every geometric validation property carries.
const NAME: &str = "geometric validation property";

/// The items a file lists as solids; every other body item (a surface model, a shell of one, a
/// tessellated shell) is a sheet, whose figures are the independent surface's (the pin's
/// `SOLID_ITEMS`).
const SOLID_ITEMS: [&str; 4] = [
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
    "FACETED_BREP",
    "TESSELLATED_SOLID",
];

/// How far a volume, an area or a centre may be from the file's figure, as a fraction of it (of
/// the part's size, for a centre): validation properties are written to a few significant
/// figures, and the bodies are measured far finer than that (the pin's `RELATIVE`).
pub const RELATIVE: f64 = 1e-3;

/// The widest exponent of a derived unit's element read (the pin's bound): cubes at most.
const MAX_EXPONENT: i64 = 3;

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
}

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

/// Every figure the file's geometric validation properties state for its parts, in the order of
/// their `PROPERTY_DEFINITION_REPRESENTATION`s and, within one, of the representation's items;
/// an item a part's properties list again is read once.
#[must_use]
pub fn read(ex: &Exchange) -> Vec<Stated> {
    let mut stated = Vec::new();
    let mut seen: BTreeSet<(u64, u64)> = BTreeSet::new();
    for (_, e) in ex.instances() {
        let Some(link) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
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
        if !named(p.first(), NAME) {
            continue;
        }
        let Some(definition) = p
            .get(2)
            .and_then(Param::as_ref_id)
            .and_then(|t| part(ex, t))
        else {
            continue;
        };
        let Some(r) = ex.get(rep).and_then(representation_params) else {
            continue;
        };
        let Some(items) = r.get(1).and_then(Param::as_list) else {
            continue;
        };
        let length = r
            .get(2)
            .and_then(Param::as_ref_id)
            .and_then(|c| context(ex, c).length.named());
        for item in items.iter().filter_map(Param::as_ref_id) {
            if !seen.insert((definition, item)) {
                continue;
            }
            if let Some(quantity) = quantity(ex, item, length) {
                stated.push(Stated {
                    property,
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

/// The product definition whose shape `#id` is: a `PRODUCT_DEFINITION_SHAPE` of a
/// `PRODUCT_DEFINITION` (not of an occurrence). `None` for anything else.
fn part(ex: &Exchange, id: u64) -> Option<u64> {
    let definition = ex
        .get(id)?
        .record("PRODUCT_DEFINITION_SHAPE")?
        .get(2)?
        .as_ref_id()?;
    let d = ex.get(definition)?;
    (d.has("PRODUCT_DEFINITION") || d.has("PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"))
        .then_some(definition)
}

/// The figure validation item `#id` states, scaled to millimetres (`length`: the millimetres in
/// its representation context's length unit, when it names one), or `None` when it states none
/// this module reads.
fn quantity(ex: &Exchange, id: u64, length: Option<f64>) -> Option<Quantity> {
    let e = ex.get(id)?;
    if let Some(point) = e.record("CARTESIAN_POINT") {
        // A simple point carries its name first; a complex one in its REPRESENTATION_ITEM record.
        let (name, coordinates) = if e.is_complex() {
            (e.record("REPRESENTATION_ITEM")?.first(), point.first())
        } else {
            (point.first(), point.get(1))
        };
        let make: fn([f64; 3]) -> Quantity = if named(name, "centre point") {
            Quantity::Centre
        } else if named(name, "surface centre point") {
            Quantity::SheetCentre
        } else {
            return None;
        };
        let length = length?;
        let [x, y, z] = coordinates?.as_list()? else {
            return None;
        };
        let c = [
            x.as_f64()? * length,
            y.as_f64()? * length,
            z.as_f64()? * length,
        ];
        return c.iter().all(|v| v.is_finite()).then(|| make(c));
    }
    let item = e.record("MEASURE_REPRESENTATION_ITEM")?;
    // A simple item is (name, value, unit); a complex one keeps its name in REPRESENTATION_ITEM
    // and its value and unit in MEASURE_WITH_UNIT.
    let (name, value, unit) = if e.is_complex() {
        let measure = e.record("MEASURE_WITH_UNIT")?;
        (
            e.record("REPRESENTATION_ITEM")?.first(),
            measure.first(),
            measure.get(1),
        )
    } else {
        (item.first(), item.get(1), item.get(2))
    };
    let Some(Param::Typed { name: kind, .. }) = value else {
        return None;
    };
    let (dimension, make): (i64, fn(f64) -> Quantity) = match kind.as_str() {
        "VOLUME_MEASURE" if named(name, "volume measure") => (3, Quantity::Volume),
        "AREA_MEASURE" if named(name, "surface area measure") => (2, Quantity::Area),
        "AREA_MEASURE" if named(name, "wetted area measure") => (2, Quantity::WettedArea),
        "AREA_MEASURE" if named(name, "independent surface area measure") => {
            (2, Quantity::SheetArea)
        }
        _ => return None,
    };
    let v = value?.as_f64()? * scale(ex, unit?.as_ref_id()?, dimension)?;
    v.is_finite().then(|| make(v))
}

/// The cubic or square millimetres in unit `#id`: a derived unit (`DERIVED_UNIT`, `AREA_UNIT`,
/// `VOLUME_UNIT`) of length units whose whole-number exponents add up to `dimension`. `None` for
/// any other unit.
pub(crate) fn scale(ex: &Exchange, id: u64, dimension: i64) -> Option<f64> {
    let e = ex.get(id)?;
    let elements = ["DERIVED_UNIT", "AREA_UNIT", "VOLUME_UNIT"]
        .into_iter()
        .find_map(|n| e.record(n)?.first()?.as_list())?;
    let mut scale = 1.0;
    let mut sum = 0;
    for element in elements {
        let p = ex
            .get(element.as_ref_id()?)?
            .record("DERIVED_UNIT_ELEMENT")?;
        let (UnitKind::Length, mm) = unit_factor(ex, p.first()?.as_ref_id()?)? else {
            return None;
        };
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
    /// How many shells it has.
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
    /// the file hides.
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
/// in index order.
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
    /// A body could not be measured, or measured to a number that is not finite.
    Unmeasured,
    /// A solid came in as an open surface of the faces that read (for the solids' figures).
    Opened,
}

/// What a part's bodies of one kind (solids, or sheets) add up to.
enum Totals {
    Unchecked(Unchecked),
    /// Their volume and area, their volume- and area-weighted centres (sums, not yet divided),
    /// whether each has one shell, and whether there is any.
    Sum {
        volume: f64,
        area: f64,
        by_volume: [f64; 3],
        by_area: [f64; 3],
        single_shells: bool,
        any: bool,
    },
}

/// The totals of `part`'s solids (`sheets` false) or sheets, from `measured`.
fn totals(
    ex: &Exchange,
    part: &PartBodies,
    sheets: bool,
    measured: &BTreeMap<usize, Measured>,
) -> Totals {
    let (mut volume, mut area) = (0.0, 0.0);
    let (mut by_volume, mut by_area) = ([0.0; 3], [0.0; 3]);
    let (mut single_shells, mut any, mut unmeasured, mut opened) = (true, false, false, false);
    for i in &part.items {
        let Some(k) = i.body else {
            return Totals::Unchecked(Unchecked::NotImported);
        };
        let Some(m) = measured.get(&k).filter(|m| {
            [m.volume, m.area]
                .into_iter()
                .chain(m.centroid)
                .all(f64::is_finite)
        }) else {
            unmeasured = true;
            continue;
        };
        let solid = ex.get(i.item).is_some_and(|e| {
            e.records()
                .iter()
                .any(|r| SOLID_ITEMS.contains(&r.name.as_str()))
        });
        match (solid, sheets) {
            (true, false) if !m.closed => opened = true,
            (true, false) | (false, true) => {
                volume += m.volume;
                area += m.area;
                for (k, c) in m.centroid.iter().enumerate() {
                    if let (Some(v), Some(a)) = (by_volume.get_mut(k), by_area.get_mut(k)) {
                        *v += c * m.volume;
                        *a += c * m.area;
                    }
                }
                single_shells &= m.shells <= 1;
                any = true;
            }
            _ => {}
        }
    }
    if unmeasured {
        Totals::Unchecked(Unchecked::Unmeasured)
    } else if opened {
        Totals::Unchecked(Unchecked::Opened)
    } else {
        Totals::Sum {
            volume,
            area,
            by_volume,
            by_area,
            single_shells,
            any,
        }
    }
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

/// The finding for a volume or an area, if past [`RELATIVE`].
fn scalar(stated: f64, measured: f64) -> Option<Finding> {
    ((measured - stated).abs() > RELATIVE * stated.abs())
        .then_some(Finding::Differs { stated, measured })
}

/// The finding for a centre, `weighted / w`, if past [`RELATIVE`] of `size` (none when the
/// weight is not positive).
fn centre(stated: [f64; 3], weighted: [f64; 3], w: f64, size: f64) -> Option<Finding> {
    if w.is_nan() || w <= 0.0 {
        return None;
    }
    let measured = weighted.map(|x| x / w);
    let distance = measured
        .iter()
        .zip(stated)
        .map(|(a, b)| (a - b) * (a - b))
        .sum::<f64>()
        .sqrt();
    // A distance or size that is not a number reads as past it, as the pin's.
    (distance.is_nan() || size.is_nan() || distance > RELATIVE * size).then_some(Finding::Moved {
        stated,
        measured,
        distance,
    })
}

/// A [`Mismatch`] for each figure in `stated` that the bodies of `parts` do not match, and for
/// each one that could not be checked because a body item of its part did not come in, could not
/// be measured, or (a solid) came in open.
///
/// A part is checked at the first of `parts` that is its definition; an assembly is not
/// ([`covered`] says which bodies that needs). `measured` holds the bodies measured in their
/// part's coordinates. A solid's figures are its solids' totals (a volume-weighted centre), a
/// sheet's its surface models' (an area-weighted centre). A volume or an area matches when it is
/// within [`RELATIVE`] of the file's figure, a centre when it is within [`RELATIVE`] of the
/// part's size (the side of a cube of its volume, or of a square of its area); the outer area is
/// compared only when each body has one shell, the measured area being every shell's.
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
        let sheets = s.quantity.of_sheets();
        let sum = sums
            .entry((s.definition, sheets))
            .or_insert_with(|| totals(ex, part, sheets, measured));
        let finding = match *sum {
            Totals::Unchecked(why) => Some(Finding::Unchecked(why)),
            Totals::Sum { any: false, .. } => None,
            Totals::Sum {
                volume,
                area,
                by_volume,
                by_area,
                single_shells,
                any: true,
            } => match s.quantity {
                Quantity::Volume(v) => scalar(v, volume),
                Quantity::Area(a) | Quantity::SheetArea(a) => scalar(a, area),
                Quantity::WettedArea(a) if single_shells => scalar(a, area),
                Quantity::WettedArea(_) => None,
                Quantity::Centre(c) => centre(c, by_volume, volume, cbrt(volume)),
                Quantity::SheetCentre(c) => centre(c, by_area, area, area.sqrt()),
            },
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
