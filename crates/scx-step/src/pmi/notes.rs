// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The text notes of a file (CAx-IF recommended practice 4.1 §7.4.2, Figure 77): each
//! `PROPERTY_DEFINITION` named `semantic text`, its lines the `DESCRIPTIVE_REPRESENTATION_ITEM`s
//! of its representations.
//!
//! What a note is on decides its [`NoteOn`]: the part's shape (or the part itself, as a user
//! attribute may be) is the part; a datum feature, dimension, tolerance or datum target that is
//! read is that record; any other shape aspect is its items. An aspect the file gives no items at
//! all is a note of the whole part: that is how several systems write their general notes. One of
//! which a part has none, or names something the file does not have, is skipped: the rest is not
//! all the note is on.
//!
//! [`crate::pmi::read`] lists a note it cannot read as skipped. The lines and characters it reads
//! are at most a few times what the file holds, however many notes share them.

use std::collections::BTreeMap;

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::product::representation_params;

use super::losses::attributes;
use super::{
    FileItem, Line, NOWHERE, Note, NoteOn, Pmi, Reader, Record, RecordIds, Skip, Skipped, Why,
    is_record,
};
use crate::ids::is_aspect as is_feature;

/// The name of the property a note is.
pub(crate) const PROPERTY: &str = "semantic text";

/// The entities a part is.
const PARTS: [&str; 2] = [
    "PRODUCT_DEFINITION",
    "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS",
];

/// How often, on average, each line, item and character of a file may be read for its notes, and
/// how many lines and items or characters may be in any case.
const SHARED: usize = 4;
const ALWAYS: usize = 1 << 16;

/// Each part's records so far, by its shape.
type Parts = BTreeMap<u64, (Pmi<FileItem>, RecordIds)>;

/// The records read and their parts' shapes, by the entities each was read from.
type Records = BTreeMap<u64, (u64, Record)>;

/// The name and the text of a `DESCRIPTIVE_REPRESENTATION_ITEM`, empty where not given. A complex
/// instance has its name in its `REPRESENTATION_ITEM` record.
pub(super) fn described(e: &Instance) -> Option<(&str, &str)> {
    let p = e.record("DESCRIPTIVE_REPRESENTATION_ITEM")?;
    let (name, text) = if e.is_complex() {
        let named = e.record("REPRESENTATION_ITEM").and_then(|p| p.first());
        (named, p.first())
    } else {
        (p.first(), p.get(1))
    };
    let name = name.and_then(Param::as_str).unwrap_or("");
    Some((name, text.and_then(Param::as_str).unwrap_or("")))
}

/// Whether `e` is a note's property.
pub(crate) fn is_note(e: &Instance) -> bool {
    e.record("PROPERTY_DEFINITION")
        .and_then(|p| p.first())
        .and_then(Param::as_str)
        .is_some_and(|name| name.trim().eq_ignore_ascii_case(PROPERTY))
}

/// What the `PRODUCT_DEFINITION_SHAPE` `e` is the shape of; `None` for any other entity. A complex
/// instance has it in its `PROPERTY_DEFINITION` record.
fn shape_of(e: &Instance) -> Option<u64> {
    let p = e
        .has("PRODUCT_DEFINITION_SHAPE")
        .then(|| attributes(e, "PROPERTY_DEFINITION", 0))?;
    p.get(2)?.as_ref_id()
}

/// Whether `e` is a part.
fn is_part(e: &Instance) -> bool {
    PARTS.iter().any(|n| e.has(n))
}

/// What may still be read for the notes of a file.
pub(super) struct Budget {
    /// Lines and items.
    entries: usize,
    /// Bytes of text.
    bytes: usize,
}

impl Budget {
    fn new(ex: &Exchange) -> Self {
        let texts = ex.instances().filter_map(|(_, e)| {
            let (name, text) = described(e)?;
            Some(name.len().saturating_add(text.len()))
        });
        Self {
            entries: ex.len().saturating_mul(SHARED).max(ALWAYS),
            bytes: texts
                .fold(0, usize::saturating_add)
                .saturating_mul(SHARED)
                .max(ALWAYS),
        }
    }

    #[cfg(test)]
    pub(super) fn of(entries: usize, bytes: usize) -> Self {
        Self { entries, bytes }
    }

    #[cfg(test)]
    pub(super) fn left(&self) -> (usize, usize) {
        (self.entries, self.bytes)
    }

    pub(super) fn take(&mut self, entries: usize, bytes: usize) -> Why<()> {
        let left = |have: usize, n: usize| have.checked_sub(n).ok_or(Skip::TooManyNotes);
        self.entries = left(self.entries, entries)?;
        self.bytes = left(self.bytes, bytes)?;
        Ok(())
    }
}

/// What a file relates to its notes, gathered once.
pub(super) struct Notes {
    /// Each property's representations, in file order.
    pub(super) representations: BTreeMap<u64, Vec<u64>>,
    /// Each part's (`PRODUCT_DEFINITION`) shape.
    pub(super) shapes: BTreeMap<u64, u64>,
    /// The items of each aspect a note was on; none of one that stands for nothing. Each list was
    /// within the budget before it was gathered.
    items: BTreeMap<u64, Why<Vec<FileItem>>>,
    on: Records,
    pub(super) budget: Budget,
}

/// Whether `e` is a shape aspect of any kind: by its name, or by the fourth attribute that every
/// one has and no other entity on a shape: whether it is on the product's boundary.
pub(super) fn is_aspect(e: &Instance) -> bool {
    if e.is_complex() {
        return e.has("SHAPE_ASPECT");
    }
    e.name().ends_with("SHAPE_ASPECT") || e.params().get(3).and_then(Param::as_enum).is_some()
}

impl Reader<'_> {
    /// Whether `id` is the shape of a part, not of an occurrence of one.
    pub(super) fn is_part_shape(&self, id: u64) -> bool {
        self.find(id)
            .and_then(shape_of)
            .and_then(|part| self.find(part))
            .is_some_and(is_part)
    }

    /// Reads the file's notes onto `parts`, each on its own, once the other records are read.
    pub(super) fn notes(&self, parts: &mut Parts, skipped: &mut Vec<Skipped>) {
        let found = self.note_properties();
        if found.is_empty() {
            return;
        }
        let mut on = Records::new();
        for (&shape, (_, ids)) in &*parts {
            // A general tolerance is a property, and no property is on another.
            let records = ids.records().into_iter();
            let records = records.filter(|(_, r)| !matches!(r, Record::General(_)));
            on.extend(records.map(|(id, r)| (id, (shape, r))));
        }
        let mut notes = self.gather_notes(on);
        for (id, definition) in found {
            match self.note(id, definition, &mut notes) {
                Ok((shape, note)) => {
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.notes.push(note);
                    ids.notes.push(id);
                }
                Err(why) => skipped.push(Skipped {
                    entity: id,
                    why,
                    lost: Vec::new(),
                }),
            }
        }
    }

    /// What the file relates to its notes, the records `on` being read.
    pub(super) fn gather_notes(&self, on: Records) -> Notes {
        let mut notes = Notes {
            representations: BTreeMap::new(),
            shapes: BTreeMap::new(),
            items: BTreeMap::new(),
            on,
            budget: Budget::new(self.ex),
        };
        for (id, e) in self.all.iter() {
            let at = |p: &[Param], k: usize| p.get(k).and_then(Param::as_ref_id);
            if let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") {
                if let Some(property) = at(p, 0) {
                    let rep = at(p, 1).unwrap_or(NOWHERE);
                    notes.representations.entry(property).or_default().push(rep);
                }
            } else if let Some(part) = shape_of(e) {
                notes.shapes.entry(part).or_insert(id);
            }
        }
        notes
    }

    /// Each note's property and what it is of, in file order.
    pub(super) fn note_properties(&self) -> Vec<(u64, Option<u64>)> {
        self.all
            .iter()
            .filter(|(_, e)| is_note(e))
            .map(|(id, e)| {
                let p = e.record("PROPERTY_DEFINITION").unwrap_or(&[]);
                (id, p.get(2).and_then(Param::as_ref_id))
            })
            .collect()
    }

    /// The note that property `id` of `definition` is, and its part's shape.
    fn note(
        &self,
        id: u64,
        definition: Option<u64>,
        notes: &mut Notes,
    ) -> Why<(u64, Note<FileItem>)> {
        let definition = definition.ok_or(Skip::Broken)?;
        let (shape, on) = self.note_on(definition, notes)?;
        let lines = self.lines(id, notes)?;
        Ok((shape, Note { lines, on }))
    }

    /// The lines of note `id`: the texts of its representations, in their order.
    fn lines(&self, id: u64, notes: &mut Notes) -> Why<Vec<Line>> {
        let mut lines = Vec::new();
        for rep in notes.representations.get(&id).into_iter().flatten() {
            let items = representation_params(self.get(*rep)?)
                .and_then(|p| p.get(1))
                .and_then(Param::as_list)
                .ok_or(Skip::Broken)?;
            notes.budget.take(items.len(), 0)?;
            for item in items {
                let item = item.as_ref_id().ok_or(Skip::Broken)?;
                let e = self.get(item)?;
                let Some((name, text)) = described(e) else {
                    continue;
                };
                // Some systems keep a whole note in one item, with line breaks. Each is at least
                // a byte of its text, so the lines are within the budget; their name is not.
                notes.budget.take(0, text.len())?;
                let mut rest = Some(text);
                while let Some(at) = rest {
                    notes.budget.take(0, name.len())?;
                    // A `\r` is part of the break only before its `\n`.
                    let (line, after) = match at.split_once('\n') {
                        Some((line, after)) => {
                            (line.strip_suffix('\r').unwrap_or(line), Some(after))
                        }
                        None => (at, None),
                    };
                    lines.push(Line {
                        name: name.to_owned(),
                        text: line.to_owned(),
                    });
                    rest = after;
                }
            }
        }
        if lines.iter().all(|l| l.text.is_empty()) {
            return Err(Skip::NoText);
        }
        Ok(lines)
    }

    /// The part's shape and what of the part the entity `definition` is.
    pub(super) fn note_on(
        &self,
        definition: u64,
        notes: &mut Notes,
    ) -> Why<(u64, NoteOn<FileItem>)> {
        let e = self.get(definition)?;
        let other = || Skip::NotePlace { entity: definition };
        if e.has("PRODUCT_DEFINITION_SHAPE") {
            // A shape of an occurrence of a part is none of a part.
            let part = self.is_part_shape(definition);
            return part.then_some((definition, NoteOn::Part)).ok_or_else(other);
        }
        if let Some(&shape) = notes.shapes.get(&definition)
            && is_part(e)
        {
            return Ok((shape, NoteOn::Part));
        }
        if let Some(&(shape, record)) = notes.on.get(&definition) {
            return Ok((shape, NoteOn::Record(record)));
        }
        // Another entity may have a part's shape in the same place, as a property has.
        let shape = self
            .shape(definition)
            .filter(|&s| is_aspect(e) && self.is_part_shape(s))
            .ok_or_else(other)?;
        let items = if let Some(known) = notes.items.get(&definition) {
            notes.budget.take(known.as_ref().map_or(0, Vec::len), 0)?;
            known.clone()?
        } else {
            let found = self.items_or_nothing(definition, &mut notes.budget.entries);
            if found == Err(Skip::TooManyItems) {
                return Err(Skip::TooManyNotes);
            }
            notes.items.insert(definition, found.clone());
            found?
        };
        if !items.is_empty() {
            return Ok((shape, NoteOn::Items(items)));
        }
        // A datum or another record that is not read is no feature without geometry, nor is a
        // tolerance zone or a datum system.
        if is_record(e) || !is_feature(e) {
            return Err(other());
        }
        Ok((shape, NoteOn::Part))
    }
}
