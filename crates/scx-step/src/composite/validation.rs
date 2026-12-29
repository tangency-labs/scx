// Written for solidcorex. Apache-2.0.
//! The counts and sums a file states for its composite parts (the CAx-IF recommended practice
//! "Validation Properties for Composites" 1.0, 23 June 2026, sections 4.1 to 4.4), compared with
//! what [`read`](super::read) found: [`compare`] gives an [`Answer`] for each. A ply lost on
//! the way in shows there.
//!
//! A value is an item of a `PROPERTY_DEFINITION` named `composite validation property`, or
//! described as one where its name is another, on a part, a laminate table, a sequence or a ply.
//! Compared are the numbers of tables, sequences, plies, cores, materials, orientations, rosettes and ply pieces, and the total ply surface
//! area, for which the caller gives the area of each ply ([`Areas`], [`areas`]). Any other value
//! of the practice (volumes, centres, curve lengths, ordered lists) is answered as not checked.
//!
//! The practice leaves open how a shared ply counts. Here a ply, core or material is counted
//! once for each product definition, however many tables use it, and a core is not a ply. A part's
//! counts are those of its own tables, not of the laminates used as layers in them.

use std::collections::BTreeMap;
use std::fmt;

use scx_brep::op::Cx;
use scx_mass::{RelAccuracy, area};
use scx_p21::exchange::{Exchange, Instance, Param};

use super::graph::{items, plain};
use super::orientation::item_name;
use super::shape::{Links, Shape};
use super::tally::{Entry, Tally, tally};
use super::unit;
use super::{Composites, LaminateTable, Ply, PlyKind, ShapeKind};
use crate::validation::{RELATIVE, kind};
use crate::{ReadOptions, SolidOrSheet, build_body};

/// The name of every such property.
pub(crate) const NAME: &str = "composite validation property";

/// Which value is stated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum Quantity {
    /// The part's laminate tables.
    Tables,
    /// The sequences of a table or of all the part's.
    Sequences,
    /// The plies.
    Plies,
    /// The cores.
    Cores,
    /// The stock materials.
    Materials,
    /// The different ply angles.
    Orientations,
    /// The different bases the ply angles are measured from.
    Rosettes,
    /// The pieces of a ply.
    Pieces,
    /// The surface area of all plies (mm²).
    PlyArea,
    /// A value that is not compared.
    Other,
}

impl Quantity {
    /// The values that are compared.
    const NAMED: [Self; 9] = [
        Self::Tables,
        Self::Sequences,
        Self::Plies,
        Self::Cores,
        Self::Materials,
        Self::Orientations,
        Self::Rosettes,
        Self::Pieces,
        Self::PlyArea,
    ];

    /// The name of the item that states it, as the practice gives it (its section 5).
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Tables => "number of tables",
            Self::Sequences => "number of sequences",
            Self::Plies => "number of plies",
            Self::Cores => "number of cores",
            Self::Materials => "number of materials",
            Self::Orientations => "number of orientations",
            Self::Rosettes => "number of rosettes",
            Self::Pieces => "number of ply pieces per ply",
            Self::PlyArea => "total ply surface area",
            Self::Other => "value",
        }
    }
}

/// What a value is stated of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum On {
    /// A part made of layers: its `PRODUCT_DEFINITION` (entity id).
    Part(u64),
    /// A laminate table (entity id).
    Table(u64),
    /// A sequence (entity id).
    Sequence(u64),
    /// A ply or core: its `PRODUCT_DEFINITION` (entity id).
    Ply(u64),
    /// Anything else (the entity the property names, if any): a table that is a
    /// [`TableFault`](super::TableFault) among it.
    Other(Option<u64>),
}

/// Why a value was not compared.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Why {
    /// It is none of the values compared here, or not one the practice has at that place.
    Unsupported,
    /// The file writes no number there, or an area in a unit whose size it does not say.
    Unreadable,
    /// What it is of was not read ([`On::Other`]).
    NotRead,
    /// The file's properties list more items than [`MAX_LINKS`](super::MAX_LINKS): this one and
    /// the rest are not read.
    TooMany,
    /// The caller gave no area of this ply (its `PRODUCT_DEFINITION`).
    Unmeasured {
        /// The first such ply.
        ply: u64,
    },
}

/// What the comparison of one value says. The names are those of the geometric validation
/// properties' outcomes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Outcome {
    /// What was read has the value stated.
    Matches,
    /// What was read has another.
    Differs {
        /// The file's value.
        stated: f64,
        /// What was read.
        found: f64,
    },
    /// It was not compared: neither a pass nor a difference.
    NotChecked {
        /// Why.
        why: Why,
    },
}

/// What the comparison says of one value the file states.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Answer {
    /// The `PROPERTY_DEFINITION` (entity id).
    pub property: u64,
    /// The item that states the value (entity id).
    pub item: u64,
    /// What it is of.
    pub on: On,
    /// Which value.
    pub quantity: Quantity,
    /// What the comparison says.
    pub outcome: Outcome,
}

impl fmt::Display for Answer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (what, id) = match self.on {
            On::Part(id) => ("part", id),
            On::Table(id) => ("laminate table", id),
            On::Sequence(id) => ("sequence", id),
            On::Ply(id) => ("ply", id),
            On::Other(id) => ("entity", id.unwrap_or_default()),
        };
        write!(f, "{what} #{id}: its {} ", self.quantity.name())?;
        match self.outcome {
            Outcome::Matches => f.write_str("is as the file states"),
            Outcome::Differs { stated, found } => write!(f, "is stated as {stated}, found {found}"),
            Outcome::NotChecked { why } => {
                f.write_str("was not checked: ")?;
                match why {
                    Why::Unsupported => f.write_str("scx does not compare it"),
                    Why::Unreadable => f.write_str("it states no number that reads"),
                    Why::NotRead => f.write_str("what it is of was not read"),
                    Why::TooMany => f.write_str("the file lists too many"),
                    Why::Unmeasured { ply } => write!(f, "ply #{ply} has no measured area"),
                }
            }
        }
    }
}

/// The surface area of each ply (mm²), by its `PRODUCT_DEFINITION`.
pub type Areas = BTreeMap<u64, f64>;

/// The shape whose sheets are a ply's surface: the nominal laid shape, else the one projected on
/// a surface, else those of the manufacturing shapes. A flat pattern or a view is another area.
pub(crate) fn surface_rank(kind: ShapeKind, manufacturing: bool) -> Option<u8> {
    let rank = match kind {
        ShapeKind::Laid => 0,
        ShapeKind::OnSurface => 1,
        _ => return None,
    };
    Some(rank + 2 * u8::from(manufacturing))
}

/// The surface areas of the plies of `c` whose laid or projected shape is made of sheets, each
/// sheet built and measured to `accuracy`. A ply with no such shape, with a body of it that was
/// not read ([`Shape::whole`]), or with a sheet that does not build with every face or does not
/// measure, has none; one drawn as a solid has a volume, and no such area.
pub fn areas(
    ex: &Exchange,
    c: &Composites,
    opts: &ReadOptions,
    accuracy: RelAccuracy,
    cx: &mut Cx<'_>,
) -> Areas {
    let mut areas = Areas::new();
    for p in &c.plies {
        let shape = p
            .shapes
            .iter()
            .filter(|s| !s.bodies.is_empty() || !s.whole)
            .filter_map(|s| Some((surface_rank(s.kind, s.manufacturing)?, s)))
            .min_by_key(|s| s.0);
        if let Some((_, s)) = shape
            && s.whole
            && let Some(a) = sheet_area(ex, s, opts, accuracy, cx)
        {
            areas.insert(p.definition, a);
        }
    }
    areas
}

fn sheet_area(
    ex: &Exchange,
    shape: &Shape,
    opts: &ReadOptions,
    accuracy: RelAccuracy,
    cx: &mut Cx<'_>,
) -> Option<f64> {
    let mut total = 0.0;
    for b in &shape.bodies {
        if b.kind != SolidOrSheet::Sheet {
            return None;
        }
        let built = build_body(ex, b, opts, cx).ok()?;
        let left_out = built.surfaces.as_ref().map(|s| !s.left_out.is_empty());
        if left_out == Some(true) {
            return None;
        }
        let mut budget = cx.budget();
        let a = area(&built.body, accuracy, cx.scratch, &mut budget, cx.stop).ok()?;
        total += a.value;
    }
    Some(total)
}

/// An answer for every value the file states of its composite parts, in entity order: `c` is
/// what [`read`](super::read) gave for `ex`, `areas` what the caller measured ([`areas`]; empty:
/// the areas are not checked). Counts match exactly, an area within
/// [`RELATIVE`](crate::validation::RELATIVE).
#[must_use]
pub fn compare(ex: &Exchange, c: &Composites, areas: &Areas) -> Vec<Answer> {
    let places = Places::new(c);
    let mut found: BTreeMap<On, Vec<(Quantity, Found)>> = BTreeMap::new();
    let mut angles = Angles::default();
    let mut out = Vec::new();
    let mut left = Links(super::MAX_LINKS);
    // What each property asked about is of, if it is one: many representations may be of one.
    let mut known: BTreeMap<u64, Option<On>> = BTreeMap::new();
    let on = |property| {
        let p = ex.get(property)?.record("PROPERTY_DEFINITION")?;
        let of = || places.of(ex, p.get(2).and_then(Param::as_ref_id));
        (kind(p) == Some(NAME)).then(of)
    };
    for (_, e) in ex.in_id_order().iter() {
        let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let at = |i: usize| p.get(i).and_then(Param::as_ref_id);
        let (Some(property), Some(rep)) = (at(0), at(1)) else {
            continue;
        };
        let Some(on) = *known.entry(property).or_insert_with(|| on(property)) else {
            continue;
        };
        let found = found
            .entry(on)
            .or_insert_with(|| places.found(on, areas, &mut angles));
        for item in ex.get(rep).into_iter().flat_map(items) {
            if !left.one() {
                let why = Why::TooMany;
                out.push(Answer {
                    property,
                    item,
                    on,
                    quantity: Quantity::Other,
                    outcome: Outcome::NotChecked { why },
                });
                return out;
            }
            let Some(e) = ex.get(item) else { continue };
            let name = plain(item_name(e));
            let quantity = Quantity::NAMED
                .into_iter()
                .find(|q| q.name() == name)
                .unwrap_or(Quantity::Other);
            out.push(Answer {
                property,
                item,
                on,
                quantity,
                outcome: outcome(ex, e, on, quantity, found),
            });
        }
    }
    out
}

/// What was read of one quantity.
#[derive(Clone, Copy)]
enum Found {
    Count(usize),
    Area(f64),
    /// The area of this ply is not known.
    Unmeasured(u64),
}

fn outcome(
    ex: &Exchange,
    e: &Instance,
    on: On,
    quantity: Quantity,
    found: &[(Quantity, Found)],
) -> Outcome {
    let not = |why| Outcome::NotChecked { why };
    if quantity == Quantity::Other {
        return not(Why::Unsupported);
    }
    if matches!(on, On::Other(_)) {
        return not(Why::NotRead);
    }
    let Some(&(_, found)) = found.iter().find(|f| f.0 == quantity) else {
        return not(Why::Unsupported);
    };
    let (stated, found, near) = match found {
        Found::Unmeasured(ply) => return not(Why::Unmeasured { ply }),
        Found::Count(n) => {
            #[allow(clippy::cast_precision_loss)]
            let n = n as f64;
            (count(e), n, 0.0)
        }
        Found::Area(a) => (unit::area(ex, e).and_then(Result::ok), a, RELATIVE),
    };
    let Some(stated) = stated else {
        return not(Why::Unreadable);
    };
    if (stated - found).abs() <= near * stated.abs() {
        Outcome::Matches
    } else {
        Outcome::Differs { stated, found }
    }
}

/// The number of an `INTEGER_REPRESENTATION_ITEM`, which Part 21 writes as a real (the
/// practice's section 4.1.1); older files have it as an integer.
fn count(e: &Instance) -> Option<f64> {
    let own = e.record("INTEGER_REPRESENTATION_ITEM")?;
    if e.is_complex() {
        let value = ["LITERAL_NUMBER", "INT_LITERAL"]
            .iter()
            .find_map(|n| e.record(n)?.first());
        value?.as_f64()
    } else {
        own.get(1)?.as_f64()
    }
}

/// An angle and its basis, an index into the rosettes.
type Measured = (f64, Option<usize>);

/// The angle and basis of each ply in each table (its entity id), once asked for, also where the
/// file does not say which: a ply can stand in a table any number of times, with any number of
/// angles.
#[derive(Default)]
struct Angles {
    of: BTreeMap<(u64, usize), Option<Measured>>,
    /// How many times a ply's angles were gone through.
    #[cfg(test)]
    walks: usize,
}

impl Angles {
    fn of(&mut self, t: &LaminateTable, ply: usize, p: &Ply) -> Option<Measured> {
        *self.of.entry((t.entity, ply)).or_insert_with(|| {
            #[cfg(test)]
            {
                self.walks += 1;
            }
            super::measured(t, &p.orientations).map(|o| (o.angle, o.rosette))
        })
    }
}

/// Where the entities a property can be of are in what was read.
struct Places<'a> {
    c: &'a Composites,
    /// The tables of each part.
    parts: BTreeMap<u64, Vec<&'a LaminateTable>>,
    /// Each sequence's table and place in it.
    sequences: BTreeMap<u64, (&'a LaminateTable, usize)>,
    plies: BTreeMap<u64, &'a Ply>,
}

impl<'a> Places<'a> {
    fn new(c: &'a Composites) -> Self {
        let (mut parts, mut sequences) = (BTreeMap::new(), BTreeMap::new());
        for t in &c.tables {
            if let Some(p) = t.part {
                parts.entry(p).or_insert_with(Vec::new).push(t);
            }
            for (i, s) in t.sequences.iter().enumerate() {
                if let Some(s) = s.entity {
                    sequences.entry(s).or_insert((t, i));
                }
            }
        }
        Self {
            c,
            parts,
            sequences,
            plies: c.plies.iter().map(|p| (p.definition, p)).collect(),
        }
    }

    /// What `#id` is: itself, or what it is the shape of.
    fn of(&self, ex: &Exchange, id: Option<u64>) -> On {
        let Some(id) = id else {
            return On::Other(None);
        };
        let shape = ex
            .get(id)
            .and_then(|e| e.record("PRODUCT_DEFINITION_SHAPE"));
        let id = shape
            .and_then(|p| p.get(2))
            .and_then(Param::as_ref_id)
            .unwrap_or(id);
        if self.c.table(id).is_some() {
            On::Table(id)
        } else if self.sequences.contains_key(&id) {
            On::Sequence(id)
        } else if self.parts.contains_key(&id) {
            On::Part(id)
        } else if self.plies.contains_key(&id) {
            On::Ply(id)
        } else {
            On::Other(Some(id))
        }
    }

    /// The values `on` has.
    fn found(&self, on: On, areas: &Areas, angles: &mut Angles) -> Vec<(Quantity, Found)> {
        match on {
            On::Part(id) => {
                let tables = self.parts.get(&id).map_or(&[][..], Vec::as_slice);
                let mut out = self.tables(tables, areas, angles);
                out.push((Quantity::Tables, Found::Count(tables.len())));
                out
            }
            On::Table(id) => self
                .c
                .table(id)
                .map_or_else(Vec::new, |t| self.tables(&[t], areas, angles)),
            On::Sequence(id) => {
                let Some(&(t, i)) = self.sequences.get(&id) else {
                    return Vec::new();
                };
                let entries = t.sequences.get(i).map_or(&[][..], |s| s.entries.as_slice());
                Self::counts(tally(
                    entries.iter().filter_map(|&p| self.entry(t, p, angles)),
                ))
            }
            On::Ply(id) => {
                let pieces = self.plies.get(&id).map_or(0, |p| p.pieces.len());
                vec![(Quantity::Pieces, Found::Count(pieces))]
            }
            On::Other(_) => Vec::new(),
        }
    }

    fn entry(&self, t: &LaminateTable, ply: usize, angles: &mut Angles) -> Option<Entry> {
        let p = self.c.plies.get(ply)?;
        let o = angles.of(t, ply, p);
        Some(Entry {
            ply,
            kind: p.kind,
            material: p.material,
            angle: o.map(|o| o.0),
            rosette: o.and_then(|o| o.1),
        })
    }

    fn counts(t: Tally) -> Vec<(Quantity, Found)> {
        [
            (Quantity::Plies, t.plies),
            (Quantity::Cores, t.cores),
            (Quantity::Materials, t.materials),
            (Quantity::Orientations, t.orientations),
            (Quantity::Rosettes, t.rosettes),
        ]
        .map(|(q, n)| (q, Found::Count(n)))
        .to_vec()
    }

    fn tables(
        &self,
        tables: &[&LaminateTable],
        areas: &Areas,
        angles: &mut Angles,
    ) -> Vec<(Quantity, Found)> {
        let mut entries = Vec::new();
        for t in tables {
            let plies = t.sequences.iter().flat_map(|s| &s.entries);
            entries.extend(plies.filter_map(|&p| self.entry(t, p, angles)));
        }
        let mut out = Self::counts(tally(entries.iter().copied()));
        let sequences = tables.iter().flat_map(|t| &t.sequences);
        let sequences = sequences.filter(|s| s.entity.is_some()).count();
        out.push((Quantity::Sequences, Found::Count(sequences)));
        // Each ply once, as it is counted.
        let mut plies: Vec<usize> = entries
            .iter()
            .filter(|e| e.kind == PlyKind::Ply)
            .map(|e| e.ply)
            .collect();
        plies.sort_unstable();
        plies.dedup();
        let mut total = Found::Area(0.0);
        for p in plies.iter().filter_map(|&p| self.c.plies.get(p)) {
            total = match (total, areas.get(&p.definition)) {
                (Found::Area(sum), Some(a)) => Found::Area(sum + a),
                (Found::Area(_), None) => Found::Unmeasured(p.definition),
                (known, _) => known,
            };
        }
        out.push((Quantity::PlyArea, total));
        out
    }
}

#[cfg(test)]
mod tests;
