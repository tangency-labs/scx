// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The general tolerances of a file (CAx-IF recommended practice 4.1 §4.1, Figure 3; ISO/TS
//! 10303-1052): a property of the part whose representation is named `default tolerances`, with
//! the class, or is a `DEFAULT_TOLERANCE_TABLE`; the table of the former is the one a `general
//! tolerance definition` relates to it, and a document applied to the property is the standard.
//!
//! One that cannot be read whole is skipped whole, with its cause: half a table would give a
//! dimension the wrong tolerance.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{InIdOrder, Instance, Param};
use scx_p21::product::representation_params;
use scx_p21::units::{UnitKind, unit_factor};

use super::losses::{attributes, members};
use super::notes::described;
use super::{
    Allowed, Applies, Cell, FileItem, General, NOWHERE, Pmi, Reader, RecordIds, Skip, Skipped, Why,
    refers,
};
use crate::units::scaled;

/// The name of the representation with the class.
pub(crate) const DEFAULTS: &str = "default tolerances";
/// The name of the relationship of its table to it.
pub(crate) const DEFINITION: &str = "general tolerance definition";
/// The names of the items of the representation and of a cell.
pub(crate) const CLASS: &str = "tolerance class";
pub(crate) const DECIMALS: &str = "number of decimal places";
pub(crate) const DIGITS: &str = "significant number of digits";
pub(crate) const FROM: &str = "lower limit";
pub(crate) const TO: &str = "upper limit";
pub(crate) const PLUS_MINUS: &str = "plus minus tolerance value";
pub(crate) const LOWER: &str = "lower tolerance value";
pub(crate) const UPPER: &str = "upper tolerance value";
pub(crate) const TEXT: &str = "cell description";

/// How often, on average, each entity and each character of a file may be read for its general
/// tolerances, and how many may be in any case.
const SHARED: usize = 4;
const ALWAYS: usize = 1 << 16;

/// What a file relates to its general tolerances, gathered once.
#[derive(Default)]
struct Links {
    /// Each `default tolerances` representation's tables.
    tables: BTreeMap<u64, Vec<u64>>,
    /// Each property's documents.
    applied: BTreeMap<u64, Vec<u64>>,
    /// Each document's product, or edition of one.
    products: BTreeMap<u64, u64>,
}

/// What may still be read for the general tolerances of a file.
struct Budget {
    /// Items and cells.
    entries: usize,
    /// Bytes of text that is copied.
    bytes: usize,
}

impl Budget {
    fn new(all: &InIdOrder<'_>, entities: usize) -> Self {
        let texts = all.iter().map(|(_, e)| match described(e) {
            Some((_, text)) => text.len(),
            None if e.has(CELL) => text(attributes(e, "REPRESENTATION_ITEM", 0), 0).len(),
            None => text(identified(e), 0).len(),
        });
        Self {
            entries: entities.saturating_mul(SHARED).max(ALWAYS),
            bytes: texts
                .fold(0, usize::saturating_add)
                .saturating_mul(SHARED)
                .max(ALWAYS),
        }
    }

    fn take(&mut self, entries: usize) -> Why<()> {
        let left = self.entries.checked_sub(entries);
        self.entries = left.ok_or(Skip::TooManyTolerances)?;
        Ok(())
    }

    /// `text`, copied.
    fn copy(&mut self, text: &str) -> Why<String> {
        let left = self.bytes.checked_sub(text.len());
        self.bytes = left.ok_or(Skip::TooManyTolerances)?;
        Ok(text.to_owned())
    }
}

impl Links {
    /// The document that is the standard of `property`: the first applied to it.
    fn document(&self, property: u64) -> Option<u64> {
        self.applied.get(&property)?.first().copied()
    }
}

const CELL: &str = "DEFAULT_TOLERANCE_TABLE_CELL";

/// The attributes, its id the first, of the document, product or edition of one `e`; none for any
/// other entity.
fn identified(e: &Instance) -> &[Param] {
    let kinds = [EDITION, "DOCUMENT", "PRODUCT"];
    let of = |kind: &str| {
        if e.is_complex() {
            return e.has(kind);
        }
        // Their subtypes add attributes after their own.
        let more = e.name().strip_prefix(kind);
        more.is_some_and(|more| ["", "_FILE", "_WITH_SPECIFIED_SOURCE"].contains(&more))
    };
    kinds
        .iter()
        .find(|kind| of(kind))
        .map_or(&[], |kind| attributes(e, kind, 0))
}

/// The edition of a product.
const EDITION: &str = "PRODUCT_DEFINITION_FORMATION";

/// Whether the file has a general tolerance, read or not.
pub(super) fn any(all: &InIdOrder<'_>) -> bool {
    all.iter().any(|(_, e)| is_general(e))
}

/// Whether the representation `e` is a general tolerance's.
fn is_general(e: &Instance) -> bool {
    e.has("DEFAULT_TOLERANCE_TABLE")
        || representation_params(e)
            .is_some_and(|p| text(p, 0).trim().eq_ignore_ascii_case(DEFAULTS))
}

fn reference(p: &[Param], at: usize) -> Option<u64> {
    p.get(at).and_then(Param::as_ref_id)
}

fn text(p: &[Param], at: usize) -> &str {
    p.get(at).and_then(Param::as_str).unwrap_or("")
}

impl Reader<'_> {
    /// Reads the file's general tolerances onto `parts`, each on its own, and gives the documents
    /// their standards are read from.
    pub(super) fn general(
        &self,
        parts: &mut BTreeMap<u64, (Pmi<FileItem>, RecordIds)>,
        skipped: &mut Vec<Skipped>,
    ) -> BTreeSet<u64> {
        let is_general = |rep: u64| self.find(rep).is_some_and(is_general);
        let mut found = Vec::new();
        for (id, e) in self.all.iter() {
            let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
                continue;
            };
            let Some(rep) = reference(p, 1).filter(|&rep| is_general(rep)) else {
                continue;
            };
            match reference(p, 0) {
                Some(property) => found.push((property, rep)),
                // Of nothing, so there is no property to name.
                None => skipped.push(Skipped {
                    entity: id,
                    why: Skip::Broken,
                    lost: Vec::new(),
                }),
            }
        }
        let mut documents = BTreeSet::new();
        if found.is_empty() {
            return documents;
        }
        let mut links = Links::default();
        for (_, e) in self.all.iter() {
            if let Some(p) = e.record("REPRESENTATION_RELATIONSHIP") {
                if text(p, 0).trim().eq_ignore_ascii_case(DEFINITION) {
                    // Figure 3 does not say which of the two is which; the module's rule WR2
                    // has the table first. One the file does not have is taken for the table.
                    let at = |k| p.get(k).map_or(NOWHERE, refers);
                    let (a, b) = (at(2), at(3));
                    let second =
                        is_table(self.find(b)) || (!is_table(self.find(a)) && is_general(a));
                    let (table, rep) = if second { (b, a) } else { (a, b) };
                    links.tables.entry(rep).or_default().push(table);
                }
            } else if e.has("APPLIED_DOCUMENT_REFERENCE") {
                // As `standards` reads the two, simple or complex.
                let document = attributes(e, "DOCUMENT_REFERENCE", 0).first();
                let document = document.map_or(NOWHERE, refers);
                let items = attributes(e, "APPLIED_DOCUMENT_REFERENCE", 2).first();
                for item in members(items).iter().filter_map(Param::as_ref_id) {
                    links.applied.entry(item).or_default().push(document);
                }
            } else if e.has("DOCUMENT_PRODUCT_EQUIVALENCE") {
                let p = attributes(e, "DOCUMENT_PRODUCT_ASSOCIATION", 0);
                let product = members(p.get(3)).first().map_or(NOWHERE, refers);
                for document in members(p.get(2)).iter().filter_map(Param::as_ref_id) {
                    links.products.entry(document).or_insert(product);
                }
            }
        }
        let mut budget = Budget::new(&self.all, self.ex.len());
        for (property, rep) in found {
            let of = self
                .find(property)
                .and_then(|e| e.record("PROPERTY_DEFINITION"))
                .and_then(|p| reference(p, 2));
            let read = of
                .filter(|&of| self.is_part_shape(of))
                .ok_or(Skip::Broken)
                .and_then(|shape| {
                    Ok((shape, self.one_general(property, rep, &links, &mut budget)?))
                });
            match read {
                Ok((shape, general)) => {
                    documents.extend(links.document(property));
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.general.push(general);
                    ids.general.push(property);
                }
                Err(why) => skipped.push(Skipped {
                    entity: property,
                    why,
                    lost: Vec::new(),
                }),
            }
        }
        documents
    }

    /// The general tolerance of `property` that its representation `rep` gives.
    fn one_general(
        &self,
        property: u64,
        rep: u64,
        links: &Links,
        budget: &mut Budget,
    ) -> Why<General> {
        let mut out = General::default();
        let of_rep = [rep];
        let its_tables = if is_table(self.find(rep)) {
            &of_rep[..]
        } else {
            for item in self.items_of(rep, budget)? {
                if let Some((name, class)) = described(self.get(item)?)
                    && name.trim().eq_ignore_ascii_case(CLASS)
                {
                    out.class = budget.copy(class)?;
                }
            }
            links.tables.get(&rep).map_or(&[][..], Vec::as_slice)
        };
        for &table in its_tables {
            for cell in self.items_of(table, budget)? {
                out.cells.push(self.cell(self.get(cell)?, budget)?);
            }
        }
        if let Some(document) = links.document(property) {
            // An edition is named by its own id where it has one, as ASME's are.
            let e = self.get(*links.products.get(&document).unwrap_or(&document))?;
            let p = identified(e);
            let mut id = text(p, 0);
            let edition = e.records().iter().any(|r| r.name.starts_with(EDITION));
            if id.is_empty() && edition {
                let product = p.get(2).map_or(NOWHERE, refers);
                id = text(identified(self.get(product)?), 0);
            }
            // A standard without a name is not to be taken for none.
            if id.is_empty() {
                return Err(Skip::NoValue);
            }
            out.standard = budget.copy(id)?;
        }
        if out.is_empty() {
            return Err(Skip::NoValue);
        }
        Ok(out)
    }

    /// The items of representation `rep`.
    fn items_of(&self, rep: u64, budget: &mut Budget) -> Why<Vec<u64>> {
        let e = self.get(rep)?;
        // A simple table is a representation too, by a name `representation_params` has not.
        let table = (!e.is_complex() && is_table(Some(e))).then(|| e.params());
        let items = table
            .or_else(|| representation_params(e))
            .and_then(|p| p.get(1))
            .and_then(Param::as_list)
            .ok_or(Skip::Broken)?;
        // One for the representation: many may share empty ones.
        budget.take(items.len().saturating_add(1))?;
        items
            .iter()
            .map(|i| i.as_ref_id().ok_or(Skip::Broken))
            .collect()
    }

    /// The cell `e` is.
    fn cell(&self, e: &Instance, budget: &mut Budget) -> Why<Cell> {
        if !e.has(CELL) {
            return Err(Skip::Broken);
        }
        // The items are a select's set, so typed.
        let items = match attributes(e, "COMPOUND_REPRESENTATION_ITEM", 1).first() {
            Some(Param::Typed { value, .. }) => value.as_list(),
            Some(p) => p.as_list(),
            None => None,
        }
        .ok_or(Skip::Broken)?;
        budget.take(items.len())?;
        let mut out = String::new();
        let (mut from, mut to) = (None, None);
        let (mut decimals, mut digits) = (None, None);
        let (mut lower, mut upper) = (None, None);
        for item in items {
            let item = self.get(item.as_ref_id().ok_or(Skip::Broken)?)?;
            if let Some((_, said)) = described(item) {
                out = budget.copy(said)?;
                continue;
            }
            let Some((name, value)) = self.value(item) else {
                return Err(Skip::NoValue);
            };
            match name.trim() {
                FROM => from = Some(value.length()?),
                TO => to = Some(value.length()?),
                DECIMALS => decimals = Some(value.count()?),
                DIGITS => digits = Some(value.count()?),
                PLUS_MINUS => (lower, upper) = (Some(value.times(-1.0)), Some(value)),
                LOWER => lower = Some(value),
                UPPER => upper = Some(value),
                _ => return Err(Skip::RangeKind),
            }
        }
        let of = match (from, to, decimals, digits) {
            (Some(from), Some(to), None, None) => Applies::Sizes { from, to },
            (None, None, Some(n), None) => Applies::Decimals(n),
            (None, None, None, Some(n)) => Applies::Digits(n),
            _ => return Err(Skip::RangeKind),
        };
        let limits = match (lower, upper) {
            (None, None) if matches!(of, Applies::Decimals(_)) => None,
            (Some(Value::Length(lower)), Some(Value::Length(upper))) => {
                Some(Allowed::Length { lower, upper })
            }
            (Some(Value::Angle(lower)), Some(Value::Angle(upper))) => {
                Some(Allowed::Angle { lower, upper })
            }
            _ => return Err(Skip::NoValue),
        };
        let cell = Cell {
            class: budget.copy(text(attributes(e, "REPRESENTATION_ITEM", 0), 0))?,
            of,
            limits,
            text: out,
        };
        // Limits the wrong way round are no tolerance, and none that would write.
        cell.in_order().then_some(cell).ok_or(Skip::NoValue)
    }

    /// The name and value of the measure `e`, a finite number.
    fn value<'e>(&self, e: &'e Instance) -> Option<(&'e str, Value)> {
        let (name, value, unit) =
            if let Some([name, value, unit, ..]) = e.record("MEASURE_REPRESENTATION_ITEM") {
                (name, value, unit)
            } else {
                let name = e.record("REPRESENTATION_ITEM")?.first()?;
                let [value, unit, ..] = e.record("MEASURE_WITH_UNIT")? else {
                    return None;
                };
                (name, value, unit)
            };
        let Param::Typed { name: kind, value } = value else {
            return None;
        };
        let v = value.as_f64()?;
        // A measure in a unit of another kind, or one its unit takes past a number or to zero, is
        // no value of the file.
        let sized = |of: UnitKind| {
            let (kind, size) = unit_factor(&self.all, unit.as_ref_id()?)?;
            scaled(v, size).filter(|_| kind == of)
        };
        let value = match kind.as_str() {
            "COUNT_MEASURE" => Value::Count(v),
            "LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE" => {
                Value::Length(sized(UnitKind::Length)?)
            }
            "PLANE_ANGLE_MEASURE" | "POSITIVE_PLANE_ANGLE_MEASURE" => {
                Value::Angle(sized(UnitKind::Angle)?)
            }
            _ => return None,
        };
        value.is_finite().then_some((name.as_str()?, value))
    }
}

fn is_table(e: Option<&Instance>) -> bool {
    e.is_some_and(|e| e.has("DEFAULT_TOLERANCE_TABLE"))
}

/// A measure's value, in millimetres, radians or as it is.
#[derive(Clone, Copy)]
enum Value {
    Count(f64),
    Length(f64),
    Angle(f64),
}

impl Value {
    const fn is_finite(self) -> bool {
        let (Self::Count(v) | Self::Length(v) | Self::Angle(v)) = self;
        v.is_finite()
    }

    fn times(self, by: f64) -> Self {
        match self {
            Self::Count(v) => Self::Count(v * by),
            Self::Length(v) => Self::Length(v * by),
            Self::Angle(v) => Self::Angle(v * by),
        }
    }

    fn length(self) -> Why<f64> {
        match self {
            Self::Length(v) => Ok(v),
            _ => Err(Skip::NoValue),
        }
    }

    /// A number of digits or places: at most 255, more than any number has.
    fn count(self) -> Why<u8> {
        let Self::Count(v) = self else {
            return Err(Skip::NoValue);
        };
        (0..=u8::MAX)
            .find(|&n| f64::from(n) == v)
            .ok_or(Skip::NoValue)
    }
}
