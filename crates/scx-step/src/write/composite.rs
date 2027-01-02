// Written for solidcorex. Apache-2.0.
//! Composite parts written as the CAx-IF recommended practice "Composite Materials" 4.4 has
//! them, with the counts and sums of "Validation Properties for Composites" 1.0:
//! [`write_composite`](super::write_composite) takes a [`Composite`] beside the parts, and
//! [`crate::composite::read`] reads it back.
//!
//! The practice is for edition 4 of ISO 10303-242, so a file with layers is in that one, and one
//! named for an earlier edition has none. Everything is checked before the first record: a table
//! that would not read back as it was given (a zone that leads back to its own ply, a piece in
//! two plies, a thickness that is no number) is left out whole, with the tables its part is a
//! layer of, and listed in [`Written::omitted`](super::Written::omitted) with a typed cause, or
//! refuses the file with [`OnUnwritable::Refuse`](super::OnUnwritable::Refuse). A ply's body that
//! does not write refuses it in either case, as a part's does. How much work one read does is the
//! reader's own limit ([`MAX_LINKS`](crate::composite::MAX_LINKS)), which is not looked at here.

mod instruction;

pub use instruction::{Document, Instruction, PlyShapeId};

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_mass::RelAccuracy;
use scx_num::cert::Owed;
use scx_p21::exchange::{self, Exchange, Instance, Param};
use scx_p21::part42::geom::{Curve, P3, Placement, Surface};
use scx_p21::part42::read::Reader;
use scx_p21::part42::write as p42;
use scx_p21::protocol::Ap242Edition;
use scx_p21::units::Units;
use scx_p21::{P21Error, Writer};

use super::edition::{EditionChoice, Element, Needs};
use super::error::{BodyCause, CompositeCause};
use super::topology::{self, Fault, Named};
use super::{EntityAccuracy, Omitted, Part, WriteError, Written, validation};
use super::{r, refs, s};
use crate::composite::shape::CARRIERS;
use crate::composite::tally::{Entry, Tally, tally};
use crate::composite::validation::{NAME, Quantity, surface_rank};
use crate::composite::{
    Basis, OrientationKind, Outline, PlyKind, ShapeKind, TableKind, no_material,
};

/// The practice's identification, for `FILE_DESCRIPTION` (its section 2).
pub(super) const PRACTICE: &str = "CAx-IF Rec.Pracs.---Composite Materials---4.4---2025-12-03";

/// The first edition of AP242 that holds layers as the practice has them. Most of the entities are
/// in the third too; the practice is written for the fourth.
const FIRST: Ap242Edition = Ap242Edition::Fourth;

/// The layers of the parts of one file. Its lists name one another by index, so that tables can
/// share plies, and plies a material or a basis.
///
/// [`crate::composite::read`] gives every text without the blanks round it, and the id of a
/// material with no name as its name. It follows up to [`MAX_LINKS`](crate::composite::MAX_LINKS)
/// layers over all tables, a limit of its own: a file with more is written, no table is left out
/// for it, and the reader says which tables it did not finish.
#[derive(Clone, Debug, Default)]
pub struct Composite<'a> {
    /// The stock materials.
    pub materials: Vec<Stock<'a>>,
    /// The basis directions.
    pub rosettes: Vec<Rosette<'a>>,
    /// The plies, cores and laminates used as layers, and the pieces of plies.
    pub plies: Vec<Ply<'a>>,
    /// The tables.
    pub tables: Vec<Table<'a>>,
    /// The instructions for a region of a ply, each naming its ply's shape by [`PlyShape::key`], so
    /// that the order of the plies does not matter.
    pub instructions: Vec<Instruction<'a>>,
}

/// A stock material.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Stock<'a> {
    /// Its id.
    pub id: &'a str,
    /// Its name.
    pub name: &'a str,
    /// Its category, one of the practice's section 3.1.3.1: `filament_assembly`, `stock_core`,
    /// `isotropic_material`, ...
    pub category: &'a str,
    /// Its density in grams per cubic centimetre, if the file is to state it.
    pub density: Option<f64>,
}

/// A basis direction.
#[derive(Clone, Debug, PartialEq)]
pub struct Rosette<'a> {
    /// Its name.
    pub name: &'a str,
    /// The direction. [`Basis::Unread`] has none to write.
    pub basis: Basis,
}

/// A ply, a core, or a part used as a layer.
#[derive(Clone, Debug)]
pub struct Ply<'a> {
    /// What it is.
    pub kind: PlyKind,
    /// Its name.
    pub name: &'a str,
    /// What it is made from (an index into [`Composite::materials`]).
    pub material: Option<usize>,
    /// Its thickness (mm).
    pub thickness: Option<f64>,
    /// The share of a percentage ply, in per cent.
    pub percentage: Option<f64>,
    /// Its fibre angle.
    pub angle: Option<Angle<'a>>,
    /// Its shapes.
    pub shapes: Vec<PlyShape<'a>>,
    /// The part a [`PlyKind::Laminate`] is (an index into the parts written). The layer is that
    /// part: the file has only the angle beside it, and its thickness is its table's. A laminate
    /// with another thickness, or with a material, share, shape or piece, is
    /// [`CompositeCause::Misplaced`].
    pub part: Option<usize>,
    /// The pieces it is put together from, in order (indices into [`Composite::plies`]).
    pub pieces: Vec<usize>,
}

impl<'a> Ply<'a> {
    /// A ply, core or laminate named `name`, with nothing else said of it.
    #[must_use]
    pub const fn new(kind: PlyKind, name: &'a str) -> Self {
        Self {
            kind,
            name,
            material: None,
            thickness: None,
            percentage: None,
            angle: None,
            shapes: Vec::new(),
            part: None,
            pieces: Vec::new(),
        }
    }
}

/// A fibre angle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Angle<'a> {
    /// How the angle was supplied. Use [`OrientationKind::Unspecified`] when not stated.
    pub kind: OrientationKind,
    /// The angle (radians), right-handed about the direction from the base surface outwards.
    pub radians: f64,
    /// Its name, such as `45`.
    pub name: &'a str,
    /// The basis it is measured from (an index into [`Composite::rosettes`]).
    pub rosette: usize,
}

/// One shape of a ply, in the part's coordinates.
#[derive(Clone, Debug)]
pub struct PlyShape<'a> {
    /// The caller's own key for this shape, by which an [`Instruction`] names it. The file does
    /// not have it. A shape that no instruction names needs none.
    pub key: Option<PlyShapeId>,
    /// What it shows. [`ShapeKind::Other`], [`ShapeKind::BaseSurface`] and
    /// [`ShapeKind::ResultingSurface`] are no ply's.
    pub kind: ShapeKind,
    /// Whether it is the manufacturing shape, not the nominal one.
    pub manufacturing: bool,
    /// Its sheets and solids: all one or all the other.
    pub bodies: Vec<&'a Brep>,
    /// Its curves.
    pub curves: Vec<Outline>,
}

/// A laminate table.
#[derive(Clone, Debug)]
pub struct Table<'a> {
    /// The part made of the layers (an index into the parts written).
    pub part: usize,
    /// Which table it is. A ply table takes plies alone, a thickness table one ply or core for
    /// each sequence, a percentage table percentage plies in one sequence.
    pub kind: TableKind,
    /// Its id.
    pub name: &'a str,
    /// Its description: of a thickness table, the zone, which no other may have.
    pub description: &'a str,
    /// Its layers, from the base surface outwards.
    pub sequences: Vec<Sequence<'a>>,
    /// The thickness a percentage table states (mm); the others' follows from their layers and
    /// is not written.
    pub thickness: Option<f64>,
    /// The surface the first layer lies on, and the side of it the material is on.
    pub base: Option<(Surface, P3)>,
    /// Its basis directions (indices into [`Composite::rosettes`]), beside those its plies'
    /// angles name.
    pub rosettes: Vec<usize>,
}

/// One layer of a table.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Sequence<'a> {
    /// Its id; not written for a thickness or percentage table, which has no such record.
    pub name: &'a str,
    /// The plies side by side in it (indices into [`Composite::plies`]).
    pub entries: Vec<usize>,
}

impl Composite<'_> {
    /// Whether there is nothing to write.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.materials.is_empty()
            && self.rosettes.is_empty()
            && self.plies.is_empty()
            && self.tables.is_empty()
            && self.instructions.is_empty()
    }

    /// Each entry of `table`, layer by layer.
    fn entries(table: &Table<'_>) -> impl Iterator<Item = usize> {
        table.sequences.iter().flat_map(|q| &q.entries).copied()
    }

    /// The plies retained with a table. Pieces cannot themselves have pieces.
    fn table_plies(&self, table: &Table<'_>) -> impl Iterator<Item = usize> {
        Self::entries(table).flat_map(|i| {
            let pieces = self.plies.get(i).into_iter().flat_map(|p| &p.pieces);
            core::iter::once(i).chain(pieces.copied())
        })
    }

    /// A ply shared across parts has no unique formation for an instruction. Several
    /// tables of the same part still give the same formation.
    fn owners(&self, keep: impl Fn(usize) -> bool) -> BTreeMap<usize, Option<usize>> {
        let mut owners = BTreeMap::new();
        for (i, t) in self.tables.iter().enumerate() {
            if !keep(i) {
                continue;
            }
            for ply in self.table_plies(t) {
                let part = owners.entry(ply).or_insert(Some(t.part));
                if *part != Some(t.part) {
                    *part = None;
                }
            }
        }
        owners
    }

    fn tally<'t>(&self, plies: impl Iterator<Item = usize> + 't) -> Tally {
        tally(plies.filter_map(|p| {
            let of = self.plies.get(p)?;
            Some(Entry {
                ply: p,
                kind: of.kind,
                material: of.material,
                angle: of.angle.map(|a| a.radians),
                rosette: of.angle.map(|a| a.rosette),
            })
        }))
    }
}

/// One record of a [`Composite`], by its index in the list of its kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum Record {
    /// A table.
    Table(usize),
    /// A ply.
    Ply(usize),
    /// A material.
    Material(usize),
    /// A rosette.
    Rosette(usize),
    /// An instruction for a region of a ply.
    Instruction(usize),
}

/// Which records of a [`Composite`] are written, decided for every one before the first is. A
/// table is written whole or not at all: with a layer less it would be another laminate.
pub(super) struct Held {
    /// Which tables are written.
    tables: Vec<bool>,
    /// For each instruction, the part it will be written with, if any.
    instructions: Vec<Option<usize>>,
    /// What is not, and why, in the order found, each with the part it is of.
    left: Vec<(Option<usize>, Record, CompositeCause)>,
}

type Checked = Result<(), CompositeCause>;

impl Held {
    /// The tables of `c` that would read back as they are given, for `parts` parts.
    pub fn check(c: &Composite<'_>, parts: usize) -> Self {
        let mut held = Self {
            tables: vec![false; c.tables.len()],
            instructions: Vec::new(),
            left: Vec::new(),
        };
        let mut sift = Sift::new(c, parts);
        for (table, t) in c.tables.iter().enumerate() {
            match sift.table(table, t) {
                Ok(()) => {
                    if let Some(k) = held.tables.get_mut(table) {
                        *k = true;
                    }
                }
                Err(cause) => held.leave(c, table, cause),
            }
        }
        // A laminate that lost a table takes the tables it is a layer of along.
        let mut above: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (table, t) in c.tables.iter().enumerate() {
            for part in Composite::entries(t).filter_map(|p| c.plies.get(p)?.part) {
                above.entry(part).or_default().push(table);
            }
        }
        let mut next: Vec<usize> = held.left_tables().collect();
        while let Some(lost) = next.pop() {
            let part = c.tables.get(lost).map(|t| t.part);
            // Once is enough: every table above it goes with the first.
            for table in part.and_then(|p| above.remove(&p)).into_iter().flatten() {
                if held.holds(table) {
                    held.leave(c, table, CompositeCause::LaminateLeftOut { table: lost });
                    next.push(table);
                }
            }
        }
        for record in sift.unused() {
            held.left.push((None, record, CompositeCause::Unused));
        }
        held
    }

    fn left_tables(&self) -> impl Iterator<Item = usize> + '_ {
        let tables = self.tables.iter().enumerate();
        tables.filter(|(_, k)| !**k).map(|(t, _)| t)
    }

    fn leave(&mut self, c: &Composite<'_>, table: usize, cause: CompositeCause) {
        if let Some(k) = self.tables.get_mut(table) {
            *k = false;
        }
        let part = c.tables.get(table).map(|t| t.part);
        self.left.push((part, Record::Table(table), cause));
    }

    pub fn holds(&self, table: usize) -> bool {
        self.tables.get(table) == Some(&true)
    }

    /// The first record left out, as the refusal of the file where `refuse` asks for one.
    pub fn refused(&self, refuse: bool) -> Result<(), WriteError> {
        match self.left.first() {
            Some((_, _, cause)) if refuse => Err(cause.clone().into()),
            _ => Ok(()),
        }
    }

    /// Reports the tables as needing edition 4, the one the practice is for.
    pub fn needs(&self, needs: &mut Needs) {
        for (table, _) in self.tables.iter().enumerate().filter(|(_, k)| **k) {
            needs.add(Element::Table { table }, FIRST);
        }
        for (instruction, part) in self.instructions.iter().enumerate() {
            if part.is_some() {
                needs.add(Element::Instruction { instruction }, FIRST);
            }
        }
    }

    /// Leaves out every table where the edition `choice` names does not hold them; whether it did.
    pub fn within(&mut self, choice: EditionChoice) -> bool {
        let named = matches!(choice, EditionChoice::Named(edition) if edition < FIRST);
        if !named || !self.tables.contains(&true) {
            return false;
        }
        for (table, k) in self.tables.iter_mut().enumerate() {
            if core::mem::replace(k, false) {
                // The part is filled in by `omitted`, which has the tables.
                let cause = CompositeCause::Edition { first: FIRST };
                self.left.push((None, Record::Table(table), cause));
            }
        }
        for (i, part) in self.instructions.iter_mut().enumerate() {
            if let Some(part) = part.take() {
                let cause = CompositeCause::Edition { first: FIRST };
                self.left.push((Some(part), Record::Instruction(i), cause));
            }
        }
        true
    }

    /// The parts written: those `placed` has, and the laminates used as layers in them. A table
    /// of any other part is left out.
    ///
    /// # Errors
    ///
    /// [`WriteError::Recursive`]: a part that is a layer or component of itself.
    pub fn reached(
        &mut self,
        c: &Composite<'_>,
        parts: &[Part<'_>],
        placed: &[bool],
    ) -> Result<Vec<bool>, WriteError> {
        // A part in itself is told also through a table left out only for a laminate of several
        // tables or with something misplaced, or for one that rests on such a table: the loop is there whichever is meant.
        let mut several = BTreeSet::new();
        for (_, record, cause) in &self.left {
            let rests = match cause {
                CompositeCause::Tables { .. } | CompositeCause::Misplaced { .. } => true,
                CompositeCause::LaminateLeftOut { table } => several.contains(table),
                _ => false,
            };
            if let Record::Table(table) = record
                && rests
            {
                several.insert(*table);
            }
        }
        if !several.is_empty() {
            let below = Self::below(c, parts, |t| self.holds(t) || several.contains(&t));
            reached(below, placed)?;
        }
        let mut reach = placed.to_vec();
        if !self.tables.contains(&true) {
            return Ok(reach);
        }
        let below = Self::below(c, parts, |t| self.holds(t));
        reach = reached(below, &reach)?;
        for (table, t) in c.tables.iter().enumerate() {
            if self.holds(table) && reach.get(t.part) != Some(&true) {
                self.leave(c, table, CompositeCause::BadTable { table });
            }
        }
        Ok(reach)
    }

    /// The parts directly below each: its children, and the laminates in those of its tables
    /// that `counts` takes.
    fn below(
        c: &Composite<'_>,
        parts: &[Part<'_>],
        counts: impl Fn(usize) -> bool,
    ) -> Vec<Vec<usize>> {
        let children = |p: &Part<'_>| p.children.iter().map(|c| c.part).collect();
        let mut below: Vec<Vec<usize>> = parts.iter().map(children).collect();
        for (table, t) in c.tables.iter().enumerate() {
            if let Some(b) = below.get_mut(t.part).filter(|_| counts(table)) {
                let laminates = Composite::entries(t).filter_map(|p| c.plies.get(p)?.part);
                // One that is no part is told of the table, where that is not left out anyway.
                b.extend(laminates.filter(|q| *q < parts.len()));
            }
        }
        below
    }

    /// The tables written with what they use, and which ply of `c` each ply of that is.
    pub fn kept<'a>(&self, c: &Composite<'a>) -> (Composite<'a>, Vec<usize>) {
        let mut plies = BTreeSet::new();
        let mut rosettes = BTreeSet::new();
        let tables = || c.tables.iter().enumerate().filter(|t| self.holds(t.0));
        for (_, t) in tables() {
            rosettes.extend(t.rosettes.iter().copied());
            plies.extend(c.table_plies(t));
        }
        let used = |f: fn(&Ply<'_>) -> Option<usize>| {
            let plies = plies.iter().filter_map(|&p| c.plies.get(p));
            plies.filter_map(f).collect::<BTreeSet<usize>>()
        };
        let materials = used(|p| p.material);
        rosettes.extend(used(|p| p.angle.map(|a| a.rosette)));
        // The new index of each kept, in order.
        let index = |of: &BTreeSet<usize>| -> BTreeMap<usize, usize> {
            of.iter()
                .enumerate()
                .map(|(new, &old)| (old, new))
                .collect()
        };
        let (new_ply, new_rosette) = (index(&plies), index(&rosettes));
        let new_material = index(&materials);
        let renumber = |l: &mut Vec<usize>, to: &BTreeMap<usize, usize>| {
            *l = l.iter().filter_map(|i| to.get(i).copied()).collect();
        };
        let mut out = Composite {
            materials: pick(&c.materials, &materials),
            rosettes: pick(&c.rosettes, &rosettes),
            plies: pick(&c.plies, &plies),
            tables: tables().map(|(_, t)| t.clone()).collect(),
            instructions: c
                .instructions
                .iter()
                .zip(&self.instructions)
                .filter_map(|(a, part)| part.map(|_| a.clone()))
                .collect(),
        };
        for p in &mut out.plies {
            p.material = p.material.and_then(|m| new_material.get(&m).copied());
            if let Some(a) = &mut p.angle
                && let Some(&r) = new_rosette.get(&a.rosette)
            {
                a.rosette = r;
            }
            renumber(&mut p.pieces, &new_ply);
        }
        for t in &mut out.tables {
            renumber(&mut t.rosettes, &new_rosette);
            for q in &mut t.sequences {
                renumber(&mut q.entries, &new_ply);
            }
        }
        (out, plies.into_iter().collect())
    }

    /// What is left out, each with its part, `root` for a record of no one part.
    pub fn omitted(&self, c: &Composite<'_>, root: usize) -> Vec<(usize, Omitted)> {
        let of = |record: Record| match record {
            Record::Table(t) => c.tables.get(t).map(|t| t.part),
            _ => None,
        };
        self.left
            .iter()
            .map(|(part, record, cause)| {
                let (record, cause) = (*record, cause.clone());
                let part = part.or_else(|| of(record)).unwrap_or(root);
                (part, Omitted::Composite { record, cause })
            })
            .collect()
    }
}

fn pick<T: Clone>(all: &[T], which: &BTreeSet<usize>) -> Vec<T> {
    which.iter().filter_map(|&i| all.get(i).cloned()).collect()
}

/// The parts reached from `placed` through `below`.
///
/// # Errors
///
/// [`WriteError::Recursive`] where one of them is below itself, and
/// [`WriteError::BadReference`] where one has a part below it that is none.
fn reached(mut below: Vec<Vec<usize>>, placed: &[bool]) -> Result<Vec<bool>, WriteError> {
    let mut reach = placed.to_vec();
    let mut next: Vec<usize> = (0..below.len())
        .filter(|&p| reach.get(p) == Some(&true))
        .collect();
    while let Some(at) = next.pop() {
        for &p in below.get(at).into_iter().flatten() {
            match reach.get_mut(p) {
                Some(r) if !*r => {
                    *r = true;
                    next.push(p);
                }
                Some(_) => {}
                None => return Err(WriteError::BadReference { part: at }),
            }
        }
    }
    for (p, b) in below.iter_mut().enumerate() {
        if reach.get(p) != Some(&true) {
            b.clear();
        }
    }
    if loops(&below) {
        return Err(WriteError::Recursive);
    }
    Ok(reach)
}

/// Whether a part of `below` is below itself.
fn loops(below: &[Vec<usize>]) -> bool {
    // Take away the parts with none below left: what stays is in a loop, or above one.
    let mut open: Vec<usize> = below.iter().map(Vec::len).collect();
    let mut above: Vec<Vec<usize>> = vec![Vec::new(); below.len()];
    for (p, b) in below.iter().enumerate() {
        for &q in b {
            if let Some(a) = above.get_mut(q) {
                a.push(p);
            }
        }
    }
    let mut ready: Vec<usize> = (0..below.len())
        .filter(|&p| open.get(p) == Some(&0))
        .collect();
    let mut taken = 0;
    while let Some(p) = ready.pop() {
        taken += 1;
        for &a in above.get(p).into_iter().flatten() {
            if let Some(n) = open.get_mut(a) {
                *n -= 1;
                if *n == 0 {
                    ready.push(a);
                }
            }
        }
    }
    taken < below.len()
}

/// What the tables are checked against, and what those that write claim.
struct Sift<'a, 'c> {
    c: &'a Composite<'c>,
    parts: usize,
    /// Why each ply does not write, by itself or by what it names.
    faults: Vec<Option<CompositeCause>>,
    /// The plies that are pieces.
    pieces: BTreeSet<usize>,
    /// The parts that have a table, and whether that is the only one.
    laminates: BTreeMap<usize, bool>,
    /// The thickness each of these has by its only table, where every layer has one.
    thicknesses: BTreeMap<usize, f64>,
    /// The angle each part is a layer at, of the tables that write.
    angles: BTreeMap<usize, Option<Angle<'a>>>,
    /// The descriptions of the zones that write.
    zones: BTreeSet<&'a str>,
    /// The part each percentage ply is a definition of.
    owner: BTreeMap<usize, usize>,
}

impl<'a, 'c> Sift<'a, 'c> {
    fn new(c: &'a Composite<'c>, parts: usize) -> Self {
        let mut s = Self {
            c,
            parts,
            faults: Vec::new(),
            pieces: BTreeSet::new(),
            laminates: BTreeMap::new(),
            thicknesses: thicknesses(c),
            angles: BTreeMap::new(),
            zones: BTreeSet::new(),
            owner: BTreeMap::new(),
        };
        for t in &c.tables {
            let more = s.laminates.contains_key(&t.part);
            s.laminates.insert(t.part, !more);
        }
        s.faults = (0..c.plies.len()).map(|p| s.ply(p).err()).collect();
        for ply in 0..c.plies.len() {
            if let (Err(cause), Some(f @ None)) = (s.pieces(ply), s.faults.get_mut(ply)) {
                *f = Some(cause);
            }
        }
        s
    }

    /// Whether ply `ply`, its pieces apart, has a form.
    fn ply(&self, ply: usize) -> Checked {
        let c = self.c;
        let Some(p) = c.plies.get(ply) else {
            return Err(CompositeCause::BadReference { ply });
        };
        let missing = CompositeCause::BadReference { ply };
        let laminate = p.part.filter(|q| *q < self.parts);
        let laminate = laminate.and_then(|q| self.laminates.get(&q));
        if (p.kind == PlyKind::Laminate) != p.part.is_some()
            || p.part.is_some() != laminate.is_some()
        {
            return Err(missing);
        }
        if laminate == Some(&false) {
            return Err(CompositeCause::Tables { ply });
        }
        size(p.thickness, 0.0)?;
        size(p.percentage, 0.0)?;
        // The file has no place for these, or another value in it.
        let laminate = p.kind == PlyKind::Laminate;
        let other = p.thickness.is_some_and(|given| {
            let own = p.part.and_then(|q| self.thicknesses.get(&q));
            own.is_none_or(|own| (given - own).abs() > SAME * own.abs())
        });
        let more = p.material.is_some() || !p.pieces.is_empty() || !p.shapes.is_empty();
        if laminate && (other || more) || p.percentage.is_some() && p.kind != PlyKind::Percentage {
            return Err(CompositeCause::Misplaced { ply });
        }
        if let Some(m) = p.material {
            let of = c.materials.get(m).ok_or_else(|| missing.clone())?;
            size(of.density, f64::MIN_POSITIVE)?;
            if no_material(of.category) {
                return Err(CompositeCause::Category { material: m });
            }
        }
        if let Some(a) = p.angle {
            size(Some(a.radians), f64::MIN)?;
            let r = c.rosettes.get(a.rosette).ok_or(missing)?;
            if !writable(&r.basis) {
                return Err(CompositeCause::Basis { rosette: a.rosette });
            }
        }
        for shape in &p.shapes {
            let empty = shape.bodies.is_empty() && shape.curves.is_empty();
            let both = !shape.bodies.is_empty() && !shape.curves.is_empty();
            let curves = || shape.curves.iter().all(|o| joinable(o) && has_form(o));
            // One representation has solids or sheets, never both. A body of neither that is not
            // empty does not write: that refuses the file, where the bodies are written.
            let forms: Vec<_> = shape.bodies.iter().map(|b| topology::forms(b)).collect();
            let unwritten = |b: &&Brep| {
                topology::forms(b) == [false; 2]
                    && (b.faces().len() > 0 || b.edges().len() > 0 || b.vertices().len() > 0)
            };
            let one = shape.bodies.iter().any(unwritten)
                || forms
                    .iter()
                    .all(|f| f[0] != f[1] && Some(f) == forms.first());
            if empty || both || !one || aspect(shape).is_none() || !curves() {
                return Err(CompositeCause::Shape { ply });
            }
        }
        Ok(())
    }

    /// Whether the pieces of ply `ply` write, each a piece of this ply alone.
    fn pieces(&mut self, ply: usize) -> Checked {
        let c = self.c;
        for &q in c.plies.get(ply).map_or(&[][..], |p| p.pieces.as_slice()) {
            let whole = c.plies.get(q).filter(|p| p.pieces.is_empty() && q != ply);
            // A percentage ply is a definition of the part of its table, which a piece has not.
            let none = |p: &Ply<'_>| matches!(p.kind, PlyKind::Laminate | PlyKind::Percentage);
            if whole.is_none_or(none) {
                return Err(CompositeCause::BadReference { ply });
            }
            if let Some(Some(cause)) = self.faults.get(q) {
                return Err(cause.clone());
            }
            if !self.pieces.insert(q) {
                return Err(CompositeCause::Repeated { ply: q });
            }
        }
        Ok(())
    }

    /// Whether table `table` writes; one that does claims its zone and its percentage plies.
    fn table(&mut self, table: usize, t: &'a Table<'c>) -> Checked {
        let c = self.c;
        let mismatch = CompositeCause::Mismatch { table };
        if t.part >= self.parts {
            return Err(CompositeCause::BadTable { table });
        }
        for &rosette in &t.rosettes {
            let r = c.rosettes.get(rosette);
            let r = r.ok_or(CompositeCause::BadTable { table })?;
            if !writable(&r.basis) {
                return Err(CompositeCause::Basis { rosette });
            }
        }
        size(t.thickness, 0.0)?;
        if let Some((_, side)) = &t.base {
            for x in side {
                size(Some(*x), f64::MIN)?;
            }
            if *side == [0.0; 3] {
                return Err(CompositeCause::NotANumber { value: 0.0 });
            }
        }
        if let Some((surface, side)) = &t.base
            && !(reads(|w| p42::surface(w, surface), |r, id| r.surface(id).is_ok())
                && reads(
                    |w| p42::direction(w, *side),
                    |r, id| r.direction(id).is_ok(),
                ))
        {
            return Err(CompositeCause::Base { table });
        }
        if t.thickness.is_some() && t.kind != TableKind::Percentage
            || t.kind == TableKind::Percentage && t.sequences.len() > 1
            || t.kind == TableKind::Thickness && t.sequences.iter().any(|q| q.entries.len() != 1)
        {
            return Err(mismatch);
        }
        // In a chain of plies none can come twice; in a sequence none lies beside itself.
        let mut seen = BTreeSet::new();
        let mut parts = BTreeSet::new();
        let mut angles: BTreeMap<usize, Option<Angle<'a>>> = BTreeMap::new();
        for q in &t.sequences {
            if t.kind != TableKind::Thickness {
                seen.clear();
                parts.clear();
            }
            for &ply in &q.entries {
                let p = c.plies.get(ply).ok_or(CompositeCause::BadTable { table })?;
                if let Some(Some(cause)) = self.faults.get(ply) {
                    return Err(cause.clone());
                }
                let takes = match t.kind {
                    TableKind::Ply => p.kind == PlyKind::Ply,
                    TableKind::CompositeAssembly => p.kind != PlyKind::Percentage,
                    TableKind::Thickness => {
                        !matches!(p.kind, PlyKind::Percentage | PlyKind::Laminate)
                    }
                    TableKind::Percentage => p.kind == PlyKind::Percentage,
                };
                if !takes || self.owner.get(&ply).is_some_and(|o| *o != t.part) {
                    return Err(mismatch);
                }
                if !seen.insert(ply) || self.pieces.contains(&ply) {
                    return Err(CompositeCause::Repeated { ply });
                }
                // Layers that are one part are one definition in the file, with one angle.
                if let Some(part) = p.part {
                    if !parts.insert(part) {
                        return Err(CompositeCause::Repeated { ply });
                    }
                    let before = angles.get(&part).or_else(|| self.angles.get(&part));
                    if before.is_some_and(|a| *a != p.angle) {
                        return Err(CompositeCause::Angles { ply });
                    }
                    angles.insert(part, p.angle);
                }
            }
        }
        if t.kind == TableKind::Thickness {
            self.zone(table, t)?;
        }
        if t.kind == TableKind::Percentage {
            for ply in Composite::entries(t) {
                self.owner.insert(ply, t.part);
            }
        }
        self.angles.extend(angles);
        Ok(())
    }

    /// Whether the description of zone `t` tells its chain from the others'.
    fn zone(&mut self, table: usize, t: &'a Table<'c>) -> Checked {
        let zone = t.description.trim();
        // The occurrences of a blank one are told from no others.
        let others = Composite::entries(t)
            .any(|p| self.c.plies.get(p).is_some_and(|p| !p.pieces.is_empty()));
        let alone = zone.is_empty() && (others || !self.zones.is_empty());
        if alone || self.zones.contains("") || !self.zones.insert(zone) {
            return Err(CompositeCause::Zone { table });
        }
        Ok(())
    }

    /// The plies, materials and rosettes no table names, one left out among them.
    fn unused(&self) -> Vec<Record> {
        let c = self.c;
        let mut plies: BTreeSet<usize> = c.tables.iter().flat_map(Composite::entries).collect();
        let pieces: Vec<usize> = plies
            .iter()
            .filter_map(|&p| c.plies.get(p))
            .flat_map(|p| p.pieces.iter().copied())
            .collect();
        plies.extend(pieces);
        let materials: BTreeSet<usize> = c.plies.iter().filter_map(|p| p.material).collect();
        let angles = c.plies.iter().filter_map(|p| Some(p.angle?.rosette));
        let listed = c.tables.iter().flat_map(|t| t.rosettes.iter().copied());
        let rosettes: BTreeSet<usize> = angles.chain(listed).collect();
        let not = |n: usize, used: &BTreeSet<usize>, record: fn(usize) -> Record| {
            let not = (0..n).filter(|i| !used.contains(i));
            not.map(record).collect::<Vec<_>>()
        };
        let mut out = not(c.plies.len(), &plies, Record::Ply);
        out.extend(not(c.materials.len(), &materials, Record::Material));
        out.extend(not(c.rosettes.len(), &rosettes, Record::Rosette));
        out
    }
}

/// How far apart, in parts of it, two thicknesses are that are one.
const SAME: f64 = 1e-12;

/// The thickness of each part with one table, as the reader has it: each sequence as thick as its
/// thickest entry, that of a laminate its own table's. A part with a layer of none has none,
/// nor has one whose sum is not finite.
fn thicknesses(c: &Composite<'_>) -> BTreeMap<usize, f64> {
    let mut of_part: BTreeMap<usize, Option<&Table<'_>>> = BTreeMap::new();
    for t in &c.tables {
        let only = !of_part.contains_key(&t.part);
        of_part.insert(t.part, only.then_some(t));
    }
    // The parts whose tables wait for each laminate's, and how many each waits for.
    let mut above: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut open: BTreeMap<usize, usize> = BTreeMap::new();
    let laminates = |t: &Table<'_>| -> Vec<usize> {
        let entries = Composite::entries(t);
        entries.filter_map(|p| c.plies.get(p)?.part).collect()
    };
    for (&part, t) in &of_part {
        let below = t.map_or_default(laminates);
        open.insert(part, below.len());
        for q in below {
            above.entry(q).or_default().push(part);
        }
    }
    let mut out: BTreeMap<usize, f64> = BTreeMap::new();
    let mut ready: Vec<usize> = open.iter().filter(|o| *o.1 == 0).map(|o| *o.0).collect();
    while let Some(part) = ready.pop() {
        let entry = |p: usize| {
            let p = c.plies.get(p)?;
            match p.part {
                Some(q) => out.get(&q).copied(),
                None => p.thickness,
            }
        };
        let layer = |q: &Sequence<'_>| {
            let mut entries = q.entries.iter().map(|&p| entry(p));
            let first = entries.next()??;
            entries.try_fold(first, |thickest, e| Some(thickest.max(e?)))
        };
        let whole = of_part.get(&part).copied().flatten().and_then(|t| {
            if t.kind == TableKind::Percentage {
                return t.thickness;
            }
            let mut layers = t.sequences.iter().map(layer);
            let first = layers.next()??;
            layers.try_fold(first, |sum, l| Some(sum + l?))
        });
        if let Some(whole) = whole.filter(|w: &f64| w.is_finite()) {
            out.insert(part, whole);
        }
        for a in above.remove(&part).into_iter().flatten() {
            if let Some(n) = open.get_mut(&a) {
                *n -= 1;
                if *n == 0 {
                    ready.push(a);
                }
            }
        }
    }
    out
}

/// Refuses a number that is not finite or below `least`.
fn size(value: Option<f64>, least: f64) -> Checked {
    match value {
        Some(value) if !(value.is_finite() && value >= least) => {
            Err(CompositeCause::NotANumber { value })
        }
        _ => Ok(()),
    }
}

/// The name of a ply shape's aspect; `None` for a kind that is no ply's.
fn aspect(shape: &PlyShape<'_>) -> Option<String> {
    let (name, may_be_made) = match shape.kind {
        ShapeKind::Laid => ("laid ply shape", true),
        ShapeKind::FlatPattern => ("flat pattern ply shape", true),
        ShapeKind::OnSurface => ("surface normal projected surface ply shape", true),
        ShapeKind::OnView => ("surface normal projected view ply shape", true),
        ShapeKind::OuterEdge => ("outer edge", false),
        ShapeKind::Cutouts => ("cutouts", false),
        ShapeKind::BasisSurface => ("basis surface", false),
        _ => return None,
    };
    match (shape.manufacturing, may_be_made) {
        (true, true) => Some(format!("manufacturing {name}")),
        (true, false) => None,
        (false, _) => Some(name.to_owned()),
    }
}

/// Whether `c` ends by itself, as a segment of a composite curve has to.
fn bounded(c: &Curve) -> bool {
    matches!(
        c,
        Curve::Polyline(_) | Curve::Trimmed { .. } | Curve::BSpline(_)
    )
}

fn joinable(o: &Outline) -> bool {
    match o.segments.as_slice() {
        [] => false,
        [only] => only.same_sense || bounded(&only.curve),
        more => more.iter().all(|g| bounded(&g.curve)),
    }
}

/// Whether the geometry reader takes what the geometry writer makes of something: each refuses
/// some that the other's types can hold.
fn reads(
    make: impl FnOnce(&mut Writer) -> Exchanged<u64>,
    read: impl FnOnce(&mut Reader<'_>, u64) -> bool,
) -> bool {
    let mut w = Writer::new();
    let Ok(root) = make(&mut w) else {
        return false;
    };
    let mut ex = Exchange::default();
    ex.sections.push(w.finish(None));
    let units = Units { len: 1.0, ang: 1.0 };
    read(&mut Reader::new(&ex, units), root)
}

/// Whether every curve of `o` has a form in the file.
fn has_form(o: &Outline) -> bool {
    o.segments
        .iter()
        .all(|g| reads(|w| p42::curve(w, &g.curve), |r, id| r.curve(id).is_ok()))
}

/// Whether a basis has a form: a placement that makes a frame, or a curve that is bounded or
/// one of the kinds a complex instance is written of.
fn writable(b: &Basis) -> bool {
    let curve = |o: &Outline| {
        joinable(o)
            && has_form(o)
            && o.segments.iter().all(|g| {
                bounded(&g.curve)
                    || matches!(
                        *g.curve,
                        Curve::Line { .. }
                            | Curve::Circle { .. }
                            | Curve::Ellipse { .. }
                            | Curve::Hyperbola { .. }
                            | Curve::Parabola { .. }
                    )
            })
    };
    match b {
        Basis::Placement(p) | Basis::Radial(p) => {
            crate::geom::frame(p).is_some()
                && reads(|w| p42::placement(w, p), |r, id| r.placement(id).is_ok())
        }
        Basis::Curve {
            curve: c, offset, ..
        } => offset.is_finite() && curve(c),
        Basis::Cylinder(c) => curve(c),
        Basis::Unread => false,
    }
}

/// What the layers hang on: the ids of the parts written, by part, and what every record names.
pub(super) struct Anchors<'a> {
    pub products: &'a [u64],
    pub formations: &'a [u64],
    pub definitions: &'a [u64],
    pub pctx: u64,
    pub pdctx: u64,
    pub ctx: u64,
    /// The unit of the file's lengths.
    pub length: u64,
    pub rad: u64,
    /// The accuracy the areas are measured at; `None` writes no validation property.
    pub validation: Option<RelAccuracy>,
    /// The document's resolution (mm).
    pub zone: f64,
    /// The index each ply was given with.
    pub ply_of: &'a [usize],
}

/// The state of one write.
struct Writing<'a, 'w> {
    w: &'w mut Writer,
    c: &'a Composite<'a>,
    at: &'a Anchors<'a>,
    /// The unit of a ratio, once written.
    ratio: Option<u64>,
    density: Option<u64>,
    /// The number of the last usage: each has an id of its own.
    usages: usize,
    /// The definitions that have their angle: layers of one part share it.
    turned: BTreeSet<u64>,
    /// The products of each category, in the order first met.
    categories: Vec<(String, Vec<u64>)>,
    /// Where each is in that list.
    category: BTreeMap<String, usize>,
    /// The faces written of each body of a shape, by the ply and the shape's place in it.
    faces: BTreeMap<(usize, usize), Vec<Faces>>,
    /// The ply of each shape with a key, and the representation written for it.
    targets: BTreeMap<PlyShapeId, (usize, u64)>,
}

type Exchanged<T> = Result<T, P21Error>;

/// The faces of a body and the entity each is written as.
type Faces = Vec<(FaceId, u64)>;

/// A body as it was written: its solids, its surface models and its faces.
type Bodied = (Vec<u64>, Vec<u64>, Faces);

/// Writes `c`, of which [`Held`] kept what writes. What the bodies of its plies owe goes to `out`.
pub(super) fn write(
    w: &mut Writer,
    c: &Composite<'_>,
    at: &Anchors<'_>,
    out: &mut Written,
    cx: &mut Cx<'_>,
) -> Result<(), WriteError> {
    let mut x = Writing {
        w,
        c,
        at,
        ratio: None,
        density: None,
        usages: 0,
        turned: BTreeSet::new(),
        categories: Vec::new(),
        category: BTreeMap::new(),
        faces: BTreeMap::new(),
        targets: BTreeMap::new(),
    };
    let mut materials = Vec::with_capacity(c.materials.len());
    for m in &c.materials {
        materials.push(x.material(m)?);
    }
    let mut rosettes = Vec::with_capacity(c.rosettes.len());
    for r in &c.rosettes {
        rosettes.push(x.rosette(r)?);
    }
    let owner = c.owners(|_| true);
    let mut plies = Vec::with_capacity(c.plies.len());
    for (i, p) in c.plies.iter().enumerate() {
        let part = owner.get(&i).copied().flatten();
        plies.push(x.ply(i, p, part, &materials, &rosettes, out, cx)?);
    }
    x.instructions(&owner)?;
    for (p, &d) in c.plies.iter().zip(&plies) {
        let mut before = d;
        for next in p.pieces.iter().filter_map(|&q| plies.get(q)) {
            x.uses(before, *next, "")?;
            before = *next;
        }
        if at.validation.is_some() && !p.pieces.is_empty() {
            let pieces = x.count(Quantity::Pieces, p.pieces.len())?;
            x.stated(d, &[pieces])?;
        }
    }
    let mut areas = Areas::default();
    let mut of_part: BTreeMap<usize, Vec<&Table<'_>>> = BTreeMap::new();
    for t in &c.tables {
        x.table(t, &plies, &rosettes, &mut areas, out, cx)?;
        of_part.entry(t.part).or_default().push(t);
    }
    for (&part, tables) in &of_part {
        x.part(part, tables, &mut areas, out, cx)?;
    }
    for (name, products) in core::mem::take(&mut x.categories) {
        x.w.add_distinct(Instance::simple(
            "PRODUCT_RELATED_PRODUCT_CATEGORY",
            vec![s(&name), s(""), refs(&products)],
        ))?;
    }
    Ok(())
}

/// The area of each ply measured so far: `None` where it has none to state.
type Areas = BTreeMap<usize, Option<f64>>;

impl Writing<'_, '_> {
    fn simple(&mut self, name: &str, params: Vec<Param>) -> Exchanged<u64> {
        self.w.add_distinct(Instance::simple(name, params))
    }

    fn categorised(&mut self, product: u64, category: &str) {
        let known = self.category.get(category);
        if let Some((_, products)) = known.and_then(|&at| self.categories.get_mut(at)) {
            products.push(product);
        } else {
            let at = self.categories.len();
            self.category.insert(category.to_owned(), at);
            self.categories.push((category.to_owned(), vec![product]));
        }
    }

    /// A product of `category` with its formation and definition: the definition.
    fn product(&mut self, id: &str, name: &str, category: &str) -> Exchanged<u64> {
        let product = self.of_category(id, name, category)?;
        let of = self.version("", product)?;
        self.definition("PRODUCT_DEFINITION", "design", "", of)
    }

    fn of_category(&mut self, id: &str, name: &str, category: &str) -> Exchanged<u64> {
        let pctx = self.at.pctx;
        let product = self.simple("PRODUCT", vec![s(id), s(name), s(""), refs(&[pctx])])?;
        self.categorised(product, category);
        Ok(product)
    }

    fn version(&mut self, id: &str, product: u64) -> Exchanged<u64> {
        self.simple(
            "PRODUCT_DEFINITION_FORMATION",
            vec![s(id), s(""), r(product)],
        )
    }

    fn definition(&mut self, kind: &str, id: &str, about: &str, of: u64) -> Exchanged<u64> {
        let pdctx = self.at.pdctx;
        self.simple(kind, vec![s(id), s(about), r(of), r(pdctx)])
    }

    fn uses(&mut self, parent: u64, child: u64, about: &str) -> Exchanged<()> {
        self.usages += 1;
        let id = format!("layer {}", self.usages);
        self.simple(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
            vec![s(&id), s(""), s(about), r(parent), r(child), Param::Unset],
        )
        .map(|_| ())
    }

    /// The unit of a plain ratio.
    fn one(&mut self) -> Exchanged<u64> {
        if let Some(u) = self.ratio {
            return Ok(u);
        }
        let none = self.w.add(Instance::simple(
            "DIMENSIONAL_EXPONENTS",
            vec![Param::Real(0.0); 7],
        ))?;
        let u = self.w.add(Instance::complex(vec![
            exchange::Record::new("NAMED_UNIT", vec![r(none)]),
            exchange::Record::new("RATIO_UNIT", vec![]),
        ]))?;
        self.ratio = Some(u);
        Ok(u)
    }

    fn made_from(&mut self, made: u64, from: u64) -> Exchanged<()> {
        let one = self.one()?;
        let quantity = self.w.add(Instance::simple(
            "RATIO_MEASURE_WITH_UNIT",
            vec![Param::typed("RATIO_MEASURE", Param::Real(1.0)), r(one)],
        ))?;
        self.usages += 1;
        let id = format!("made from {}", self.usages);
        self.simple(
            "MAKE_FROM_USAGE_OPTION",
            vec![
                s(&id),
                s(""),
                s(""),
                r(made),
                r(from),
                Param::Int(1),
                s(""),
                r(quantity),
            ],
        )
        .map(|_| ())
    }

    /// A property `name` of `of`, given by a representation of `items`.
    fn property(&mut self, name: &str, of: u64, rep_name: &str, items: &[u64]) -> Exchanged<()> {
        let ctx = self.at.ctx;
        let rep = self.simple("REPRESENTATION", vec![s(rep_name), refs(items), r(ctx)])?;
        self.represented(name, of, rep)
    }

    fn represented(&mut self, name: &str, of: u64, rep: u64) -> Exchanged<()> {
        let p = self.simple("PROPERTY_DEFINITION", vec![s(name), s(""), r(of)])?;
        self.simple("PROPERTY_DEFINITION_REPRESENTATION", vec![r(p), r(rep)])
            .map(|_| ())
    }

    fn measure(&mut self, name: &str, kind: &str, value: f64, unit: u64) -> Exchanged<u64> {
        self.simple(
            "MEASURE_REPRESENTATION_ITEM",
            vec![s(name), Param::typed(kind, Param::Real(value)), r(unit)],
        )
    }

    fn thickness(&mut self, of: u64, mm: f64) -> Exchanged<()> {
        let (value, unit) = (self.w.length(mm), self.at.length);
        let item = self.measure("thickness", "LENGTH_MEASURE", value, unit)?;
        self.property("thickness", of, "thickness", &[item])
    }

    fn material(&mut self, m: &Stock<'_>) -> Exchanged<u64> {
        let d = self.product(m.id, m.name, m.category)?;
        if let Some(density) = m.density {
            let m = super::Material {
                name: m.name.to_owned(),
                density,
            };
            super::material_property(self.w, &mut self.density, d, &m, self.at.ctx)?;
        }
        Ok(d)
    }

    /// The `REINFORCEMENT_ORIENTATION_BASIS` of `x`.
    fn rosette(&mut self, x: &Rosette<'_>) -> Exchanged<u64> {
        let ctx = self.at.ctx;
        let item = match &x.basis {
            Basis::Placement(p) => self.placed(p, "CARTESIAN_11", x.name)?,
            Basis::Radial(p) => self.placed(p, "POLAR_11", x.name)?,
            Basis::Cylinder(c) => self.guide(c, "CYLINDRICAL_11", x.name, 0.0)?,
            Basis::Curve {
                curve,
                offset,
                reverse,
            } => {
                let item = self.guide(curve, "CURVE_11", x.name, *offset)?;
                if *reverse {
                    let flag = self.simple(
                        "BOOLEAN_REPRESENTATION_ITEM",
                        vec![s("reverse"), Param::Enum("T".into())],
                    )?;
                    self.simple("REPRESENTATION", vec![s(""), refs(&[item, flag]), r(ctx)])?;
                }
                item
            }
            // `Held` left it out.
            Basis::Unread => return self.simple("USER_DEFINED_11", vec![s(x.name)]),
        };
        self.simple(
            "REINFORCEMENT_ORIENTATION_BASIS",
            vec![s(""), refs(&[item]), r(ctx)],
        )
    }

    fn placed(&mut self, p: &Placement, basis: &str, name: &str) -> Exchanged<u64> {
        self.grafted(
            |w| p42::placement(w, p),
            |e| as_complex(&e, basis, name, Vec::new()),
        )
    }

    /// The curve `o` as the basis direction `basis`: a curve of its own kind, or the composite
    /// curve the practice's example is, since only that takes a bounded curve.
    fn guide(&mut self, o: &Outline, basis: &str, name: &str, offset: f64) -> Exchanged<u64> {
        let mut more = Vec::new();
        if offset != 0.0 {
            let angle = Param::typed("PLANE_ANGLE_MEASURE", Param::Real(offset));
            more.push(exchange::Record::new("MEASURE_REPRESENTATION_ITEM", vec![]));
            more.push(exchange::Record::new(
                "MEASURE_WITH_UNIT",
                vec![angle, r(self.at.rad)],
            ));
        }
        if let [only] = o.segments.as_slice()
            && !bounded(&only.curve)
        {
            return self.grafted(
                |w| p42::curve(w, &only.curve),
                |e| as_complex(&e, basis, name, more),
            );
        }
        let segments = self.segments(o)?;
        more.extend([
            exchange::Record::new("BOUNDED_CURVE", vec![]),
            exchange::Record::new("COMPOSITE_CURVE", segments),
            exchange::Record::new("CURVE", vec![]),
            exchange::Record::new(basis, vec![]),
            exchange::Record::new("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            exchange::Record::new("REPRESENTATION_ITEM", vec![s(name)]),
        ]);
        self.w.add_distinct(Instance::complex(more))
    }

    /// The `segments` and `self_intersect` of a composite curve.
    fn segments(&mut self, o: &Outline) -> Exchanged<Vec<Param>> {
        let mut ids = Vec::with_capacity(o.segments.len());
        for (i, g) in o.segments.iter().enumerate() {
            let curve = p42::curve(self.w, &g.curve)?;
            let joined = if i + 1 < o.segments.len() {
                "CONTINUOUS"
            } else {
                "DISCONTINUOUS"
            };
            ids.push(self.simple(
                "COMPOSITE_CURVE_SEGMENT",
                vec![
                    Param::Enum(joined.into()),
                    Param::Enum(if g.same_sense { "T" } else { "F" }.into()),
                    r(curve),
                ],
            )?);
        }
        Ok(vec![refs(&ids), Param::Enum("U".into())])
    }

    fn outline(&mut self, o: &Outline) -> Exchanged<u64> {
        if let [only] = o.segments.as_slice()
            && only.same_sense
        {
            return p42::curve(self.w, &only.curve);
        }
        let mut params = vec![s("")];
        params.extend(self.segments(o)?);
        self.simple("COMPOSITE_CURVE", params)
    }

    /// Adds what `make` writes, its last instance as `edit` gives it. The geometry writer has no
    /// names and no complex instances, which this gives it without leaving the plain instance in
    /// the file.
    fn grafted(
        &mut self,
        make: impl FnOnce(&mut Writer) -> Exchanged<u64>,
        edit: impl FnOnce(Instance) -> Instance,
    ) -> Exchanged<u64> {
        let mut own = Writer::in_unit(self.w.length_unit());
        let root = make(&mut own)?;
        let mut ids: Vec<u64> = Vec::with_capacity(own.len());
        let mut edit = Some(edit);
        for (id, e) in own.finish(None).instances() {
            let mut e = e.clone();
            let records: &mut [exchange::Record] = match &mut e {
                Instance::Simple(one) => core::slice::from_mut(one),
                Instance::Complex(all) => all,
            };
            for p in records.iter_mut().flat_map(|r| &mut r.params) {
                renumber(p, &ids);
            }
            if let Some(edit) = edit.take_if(|_| *id == root) {
                let new = self.w.add_distinct(edit(e))?;
                return Ok(new);
            }
            ids.push(self.w.add(e)?);
        }
        Ok(root)
    }

    /// The definition of ply `p` (the `i`th), with all that is said of it.
    #[allow(clippy::too_many_arguments)]
    fn ply(
        &mut self,
        i: usize,
        p: &Ply<'_>,
        part: Option<usize>,
        materials: &[u64],
        rosettes: &[u64],
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Result<u64, WriteError> {
        let laminate = p.part.and_then(|q| self.at.definitions.get(q));
        let d = match (p.kind, laminate) {
            (_, Some(&d)) => d,
            (PlyKind::Percentage, _) => {
                let of = part.and_then(|q| self.at.formations.get(q));
                let of = of.copied().unwrap_or_default();
                self.definition("PRODUCT_DEFINITION", p.name, "", of)?
            }
            (PlyKind::Core, _) => self.product(p.name, p.name, "processed_core")?,
            (PlyKind::FilamentLaminate, _) => self.product(p.name, p.name, "filament_laminate")?,
            _ => self.product(p.name, p.name, "ply")?,
        };
        if let Some(a) = p.angle
            && let Some(&basis) = rosettes.get(a.rosette)
            && self.turned.insert(d)
        {
            let (rad, ctx) = (self.at.rad, self.at.ctx);
            let item = self.measure(a.name, "PLANE_ANGLE_MEASURE", a.radians, rad)?;
            let rep = self.simple(
                "PLY_ANGLE_REPRESENTATION",
                vec![s(""), refs(&[item]), r(ctx)],
            )?;
            self.represented("orientation", d, rep)?;
            self.simple(a.kind.entity(), vec![s(""), s(""), r(basis), r(rep)])?;
        }
        if laminate.is_some() {
            return Ok(d);
        }
        if let Some(&m) = p.material.and_then(|m| materials.get(m)) {
            self.made_from(d, m)?;
        }
        if let Some(mm) = p.thickness {
            self.thickness(d, mm)?;
        }
        if let Some(share) = p.percentage {
            // A per cent is a hundredth of the plain ratio.
            let one = self.one()?;
            let hundredth = self.w.add(Instance::simple(
                "RATIO_MEASURE_WITH_UNIT",
                vec![Param::typed("RATIO_MEASURE", Param::Real(0.01)), r(one)],
            ))?;
            let none = self.w.add(Instance::simple(
                "DIMENSIONAL_EXPONENTS",
                vec![Param::Real(0.0); 7],
            ))?;
            let unit = self.w.add(Instance::complex(vec![
                exchange::Record::new("CONVERSION_BASED_UNIT", vec![s("PERCENT"), r(hundredth)]),
                exchange::Record::new("NAMED_UNIT", vec![r(none)]),
                exchange::Record::new("RATIO_UNIT", vec![]),
            ]))?;
            let item = self.measure("percentage", "RATIO_MEASURE", share, unit)?;
            self.property("percentage", d, "percentage", &[item])?;
        }
        self.shapes(i, p, d, out, cx)?;
        Ok(d)
    }

    /// The shapes of ply `p`, all aspects of its one `PRODUCT_DEFINITION_SHAPE`, its surface and
    /// edges related to its defining shape (the practice's figure 22).
    fn shapes(
        &mut self,
        i: usize,
        p: &Ply<'_>,
        d: u64,
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Result<(), WriteError> {
        if p.shapes.is_empty() {
            return Ok(());
        }
        let ctx = self.at.ctx;
        let pds = self.simple("PRODUCT_DEFINITION_SHAPE", vec![s(""), s(""), r(d)])?;
        let mut defining = None;
        let mut others = Vec::new();
        for (k, shape) in p.shapes.iter().enumerate() {
            let (mut solids, mut items) = (Vec::new(), Vec::new());
            for b in &shape.bodies {
                let (solid, sheet, faces) = self.body(i, p.name, b, out, cx)?;
                self.faces.entry((i, k)).or_default().push(faces);
                solids.extend(solid);
                items.extend(sheet);
            }
            if !shape.curves.is_empty() {
                let mut curves = Vec::with_capacity(shape.curves.len());
                for o in &shape.curves {
                    curves.push(self.outline(o)?);
                }
                let set = self.simple("GEOMETRIC_CURVE_SET", vec![s(""), refs(&curves)])?;
                items.push(set);
            }
            // One representation has solids or sheets, never both.
            let rep = match (solids.is_empty(), items.is_empty()) {
                (true, false) if !shape.bodies.is_empty() && shape.curves.is_empty() => {
                    self.w.add_distinct(Instance::complex(vec![
                        exchange::Record::new("COMPOSITE_SHEET_REPRESENTATION", vec![]),
                        exchange::Record::new("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", vec![]),
                        exchange::Record::new(
                            "REPRESENTATION",
                            vec![s(p.name), refs(&items), r(ctx)],
                        ),
                        exchange::Record::new("SHAPE_REPRESENTATION", vec![]),
                    ]))?
                }
                (true, false) if shape.bodies.is_empty() => self.simple(
                    "SHAPE_REPRESENTATION",
                    vec![s(p.name), refs(&items), r(ctx)],
                )?,
                (false, true) => self.simple(
                    "ADVANCED_BREP_SHAPE_REPRESENTATION",
                    vec![s(p.name), refs(&solids), r(ctx)],
                )?,
                _ => return Err(CompositeCause::Shape { ply: i }.into()),
            };
            self.aspect(pds, &aspect(shape).unwrap_or_default(), rep)?;
            if let Some(key) = shape.key {
                self.targets.insert(key, (i, rep));
            }
            match shape.kind {
                ShapeKind::Laid | ShapeKind::OnSurface | ShapeKind::OnView => {
                    defining = defining.or(Some(rep));
                }
                ShapeKind::FlatPattern => {}
                _ => others.push(rep),
            }
        }
        for rep in others {
            if let Some(d) = defining {
                self.simple(
                    "SHAPE_REPRESENTATION_RELATIONSHIP",
                    vec![s(""), s(""), r(d), r(rep)],
                )?;
            }
        }
        Ok(())
    }

    fn aspect(&mut self, pds: u64, name: &str, rep: u64) -> Exchanged<()> {
        let aspect = self.simple(
            "SHAPE_ASPECT",
            vec![s(name), s(""), r(pds), Param::Enum("T".into())],
        )?;
        let shape = self.simple("PROPERTY_DEFINITION", vec![s(""), s(""), r(aspect)])?;
        self.simple("SHAPE_DEFINITION_REPRESENTATION", vec![r(shape), r(rep)])
            .map(|_| ())
    }

    /// Writes body `b` of ply `ply`: its solids, its surface models, and its faces as written. What of it is not at
    /// the document's resolution or not certified goes to `out`, as for a part's body.
    fn body(
        &mut self,
        ply: usize,
        name: &str,
        b: &Brep,
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Result<Bodied, WriteError> {
        let mut budget = cx.budget();
        let unnamed = |_| String::new();
        let named = Named::default();
        let written = topology::body(
            self.w,
            b,
            name,
            &unnamed,
            &named,
            out.uncertainty,
            &mut budget,
            cx.stop,
        )
        .map_err(|f| match f {
            Fault::Body(BodyCause::Sign(_)) if cx.stop.is_set() => WriteError::Cancelled,
            Fault::Body(cause) => CompositeCause::Body {
                ply: self.at.ply_of.get(ply).copied().unwrap_or(ply),
                cause,
            }
            .into(),
            Fault::Exchange(e) => WriteError::from(e),
            // Only the trial of a sweep's face ends so, and it writes no body.
            Fault::Ended => WriteError::Cancelled,
        })?;
        let edges = written.edges.iter().map(|e| (e.1, e.2));
        let vertices = written.vertices.iter().map(|v| (v.1, v.2));
        let zone = self.at.zone;
        for (entity, accuracy) in edges.chain(vertices) {
            if let Some(accuracy) = accuracy.filter(|a| *a > zone) {
                out.accuracies.push(EntityAccuracy { entity, accuracy });
            }
        }
        super::cuts_of(&written, out);
        let by_face = super::first_of_each(&written.faces, !written.loose.is_empty());
        for &(f, gap) in &written.loose {
            let entity = by_face.get(&f).copied();
            if let (Some(entity), Some(accuracy)) = (entity, gap) {
                for entity in written.all_of(entity) {
                    out.accuracies.push(EntityAccuracy { entity, accuracy });
                }
            }
            out.provenance.export(Owed::ExportNetGap);
        }
        out.provenance.mark_body(b);
        let mut seen = BTreeSet::new();
        for &(f, proof) in &written.nets {
            if seen.insert(f) {
                out.provenance.net(proof);
            }
        }
        let faces = written.whole_faces();
        let sheets = written.sheets.into_iter().chain(written.closed).collect();
        Ok((written.solids, sheets, faces))
    }

    fn table(
        &mut self,
        t: &Table<'_>,
        plies: &[u64],
        rosettes: &[u64],
        areas: &mut Areas,
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Result<(), WriteError> {
        let id = |of: &[u64]| of.get(t.part).copied().unwrap_or_default();
        let (part, formation) = (id(self.at.definitions), id(self.at.formations));
        let own = self.definition(t.kind.entity(), t.name, t.description, formation)?;
        self.made_from(part, own)?;
        if let Some((surface, side)) = &t.base {
            let surface =
                self.grafted(|w| p42::surface(w, surface), |e| renamed(e, "base_surface"))?;
            let side = p42::direction(self.w, *side)?;
            let ctx = self.at.ctx;
            let rep = self.simple(
                "SHAPE_REPRESENTATION",
                vec![s(""), refs(&[surface, side]), r(ctx)],
            )?;
            let pds = self.simple("PRODUCT_DEFINITION_SHAPE", vec![s(""), s(""), r(own)])?;
            self.aspect(pds, "base surface", rep)?;
        }
        let named = Composite::entries(t).filter_map(|p| Some(self.c.plies.get(p)?.angle?.rosette));
        let bases: BTreeSet<usize> = t.rosettes.iter().copied().chain(named).collect();
        for basis in bases.iter().filter_map(|&b| rosettes.get(b)) {
            self.represented("basis", own, *basis)?;
        }
        if let Some(mm) = t.thickness {
            self.thickness(own, mm)?;
        }
        let ids = |q: &Sequence<'_>| -> Vec<u64> {
            let entries = q.entries.iter();
            entries.filter_map(|&p| plies.get(p)).copied().collect()
        };
        match t.kind {
            TableKind::Percentage => {
                for d in t.sequences.iter().flat_map(ids) {
                    self.uses(own, d, "")?;
                }
            }
            TableKind::Thickness => {
                // Every occurrence of the chain carries the zone, so that zones can share plies.
                let mut before = own;
                for d in t.sequences.iter().flat_map(ids) {
                    self.uses(before, d, t.description)?;
                    before = d;
                }
            }
            TableKind::Ply | TableKind::CompositeAssembly => {
                let kind = if t.kind == TableKind::Ply {
                    "PLY_LAMINATE_SEQUENCE_DEFINITION"
                } else {
                    "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION"
                };
                let mut before = own;
                for q in &t.sequences {
                    let d = self.definition(kind, q.name, "", formation)?;
                    self.uses(before, d, "")?;
                    for ply in ids(q) {
                        self.uses(d, ply, "")?;
                    }
                    if self.at.validation.is_some() {
                        let held = self.c.tally(q.entries.iter().copied()).plies;
                        let n = self.count(Quantity::Plies, held)?;
                        self.stated(d, &[n])?;
                    }
                    before = d;
                }
            }
        }
        let held = self.c.tally(Composite::entries(t));
        let sequences = if t.kind == TableKind::Percentage || t.kind == TableKind::Thickness {
            None
        } else {
            Some(t.sequences.len())
        };
        self.totals(own, t.part, None, sequences, held, &[t], areas, out, cx)
    }

    /// The categories and validation properties of the part of `tables`.
    fn part(
        &mut self,
        part: usize,
        tables: &[&Table<'_>],
        areas: &mut Areas,
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Result<(), WriteError> {
        if let Some(&product) = self.at.products.get(part) {
            let assembly = tables
                .iter()
                .any(|t| t.kind == TableKind::CompositeAssembly);
            let category = if assembly {
                "composite_assembly"
            } else {
                "ply_laminate"
            };
            self.categorised(product, category);
        }
        let held = self
            .c
            .tally(tables.iter().flat_map(|t| Composite::entries(t)));
        let sequences = tables
            .iter()
            .filter(|t| matches!(t.kind, TableKind::Ply | TableKind::CompositeAssembly))
            .map(|t| t.sequences.len())
            .sum();
        let d = self.at.definitions.get(part).copied().unwrap_or_default();
        let n = Some(tables.len());
        self.totals(d, part, n, Some(sequences), held, tables, areas, out, cx)
    }

    /// The counts of `tables`, and the area of their plies where each has one, as the validation
    /// property of `of`.
    #[allow(clippy::too_many_arguments)]
    fn totals(
        &mut self,
        of: u64,
        part: usize,
        number: Option<usize>,
        sequences: Option<usize>,
        held: Tally,
        tables: &[&Table<'_>],
        areas: &mut Areas,
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Result<(), WriteError> {
        let Some(accuracy) = self.at.validation else {
            return Ok(());
        };
        let mut items = Vec::new();
        for (q, n) in [
            (Quantity::Tables, number),
            (Quantity::Sequences, sequences),
            (Quantity::Plies, Some(held.plies)),
            (Quantity::Cores, Some(held.cores)),
            (Quantity::Materials, Some(held.materials)),
            (Quantity::Orientations, Some(held.orientations)),
            // The practice has the rosettes at the part alone.
            (Quantity::Rosettes, number.map(|_| held.rosettes)),
        ] {
            if let Some(n) = n {
                items.push(self.count(q, n)?);
            }
        }
        let plies: BTreeSet<usize> = tables
            .iter()
            .flat_map(|t| Composite::entries(t))
            .filter(|&p| self.c.plies.get(p).is_some_and(|p| p.kind == PlyKind::Ply))
            .collect();
        let mut total = Some(0.0);
        for p in plies.iter().copied() {
            let a = if let Some(a) = areas.get(&p) {
                *a
            } else {
                let a = self.area(p, part, accuracy, out, cx);
                areas.insert(p, a);
                a
            };
            total = total.zip(a).map(|(t, a)| t + a);
        }
        if let Some(total) = total.filter(|_| !plies.is_empty()) {
            let unit = validation::derived(self.w, "AREA_UNIT", 2.0)?;
            let total = self.w.area(total);
            items.push(self.measure(Quantity::PlyArea.name(), "AREA_MEASURE", total, unit)?);
        }
        self.stated(of, &items)?;
        Ok(())
    }

    /// The area of ply `p`'s sheets; `None` where it has none, or where it is not measured
    /// within `accuracy`, which `out` then says of its part.
    fn area(
        &self,
        p: usize,
        part: usize,
        accuracy: RelAccuracy,
        out: &mut Written,
        cx: &mut Cx<'_>,
    ) -> Option<f64> {
        let shapes = &self.c.plies.get(p)?.shapes;
        let (_, k, shape) = shapes
            .iter()
            .enumerate()
            .filter(|(_, x)| !x.bodies.is_empty())
            .filter_map(|(k, x)| Some((surface_rank(x.kind, x.manufacturing)?, k, x)))
            .min_by_key(|x| x.0)?;
        let faces = self.faces.get(&(p, k))?.iter().map(Vec::as_slice);
        let bodies = shape.bodies.iter().copied().zip(faces);
        let mut budget = cx.budget();
        let of = validation::totals(part, bodies, accuracy, cx.scratch, &mut budget, cx.stop);
        match of {
            // A solid has a volume, and its surface is not the ply's.
            Ok(v) if v.volume.is_some() => None,
            Ok(v) if validation::within(&v, accuracy) => {
                if !v.gaps_proved {
                    out.provenance.figures();
                }
                Some(v.area)
            }
            Ok(v) => {
                out.omitted.push((part, Omitted::Inexact(v)));
                None
            }
            Err(e) => {
                out.omitted.push((part, Omitted::Mass(e)));
                None
            }
        }
    }

    /// A count as the practice writes it: an integer item whose value is a real in Part 21 (its
    /// section 4.1.1).
    fn count(&mut self, q: Quantity, n: usize) -> Exchanged<u64> {
        #[allow(clippy::cast_precision_loss)]
        let n = Param::Real(n as f64);
        self.simple("INTEGER_REPRESENTATION_ITEM", vec![s(q.name()), n])
    }

    fn stated(&mut self, of: u64, items: &[u64]) -> Exchanged<()> {
        self.property(NAME, of, "", items)
    }
}

/// `e` named `name`.
fn renamed(mut e: Instance, name: &str) -> Instance {
    let named = match &mut e {
        Instance::Simple(one) => Some(one),
        Instance::Complex(all) => all.iter_mut().find(|r| r.name == "REPRESENTATION_ITEM"),
    };
    if let Some(first) = named.and_then(|r| r.params.first_mut()) {
        *first = s(name);
    }
    e
}

/// The simple placement or unbounded curve `e` as the complex instance that is the basis `basis`
/// too, with the records `more`.
fn as_complex(e: &Instance, basis: &str, name: &str, more: Vec<exchange::Record>) -> Instance {
    let mut records = more;
    let own = e.params().get(1..).unwrap_or_default();
    let carrier = CARRIERS.iter().find(|c| c.0 == e.name());
    let own = match carrier.and_then(|c| c.1.first()) {
        // The first attribute after the name is the supertype's.
        Some(from) if !own.is_empty() => {
            let (first, rest) = own.split_at(1);
            records.push(exchange::Record::new(*from, first.to_vec()));
            rest
        }
        _ => own,
    };
    records.push(exchange::Record::new(e.name(), own.to_vec()));
    if e.name() != "AXIS2_PLACEMENT_3D" {
        records.push(exchange::Record::new("CURVE", vec![]));
    }
    records.push(exchange::Record::new(basis, vec![]));
    records.push(exchange::Record::new(
        "GEOMETRIC_REPRESENTATION_ITEM",
        vec![],
    ));
    records.push(exchange::Record::new("REPRESENTATION_ITEM", vec![s(name)]));
    Instance::complex(records)
}

/// Gives each reference in `p` the id `ids` has for it.
fn renumber(p: &mut Param, ids: &[u64]) {
    match p {
        Param::Ref(id) => {
            let at = usize::try_from(*id).ok().and_then(|i| i.checked_sub(1));
            if let Some(new) = at.and_then(|i| ids.get(i)) {
                *id = *new;
            }
        }
        Param::List(l) => l.iter_mut().for_each(|p| renumber(p, ids)),
        Param::Typed { value, .. } => renumber(value, ids),
        _ => {}
    }
}
