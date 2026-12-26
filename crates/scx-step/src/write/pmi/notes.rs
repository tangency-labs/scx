// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! A part's text notes, as `semantic text` properties (CAx-IF recommended practice 4.1 §7.4.2,
//! Figure 77; read back by [`crate::pmi::read`]).

use std::collections::BTreeMap;

use super::{E, Out, PmiCause, R, Record, r, refs, s};
use crate::pmi::{NOTE_PROPERTY, Note, NoteOn, On};

impl Out<'_, '_, '_> {
    /// Note `k`: a property of the part's shape, of a shape aspect of its items or of the
    /// entity its record has in `records`, with one `DESCRIPTIVE_REPRESENTATION_ITEM` for each line.
    pub(super) fn note(
        &mut self,
        k: usize,
        n: &Note<On>,
        records: &BTreeMap<Record, u64>,
    ) -> R<()> {
        let rec = Record::Note(k);
        let on = match &n.on {
            NoteOn::Part => self.at.pds,
            NoteOn::Items(items) => self.aspect(rec, items)?,
            NoteOn::Record(of) => *records.get(of).ok_or(E::Pmi((rec, PmiCause::NoteRecord)))?,
        };
        let property = self.add("PROPERTY_DEFINITION", vec![s(NOTE_PROPERTY), s(""), r(on)])?;
        self.did(rec, property, property);
        let mut lines = Vec::with_capacity(n.lines.len());
        for line in &n.lines {
            for text in line.text.split('\n') {
                lines.push(self.add(
                    "DESCRIPTIVE_REPRESENTATION_ITEM",
                    vec![s(&line.name), s(text)],
                )?);
            }
        }
        let rep = self.add("REPRESENTATION", vec![s(""), refs(&lines), r(self.at.ctx)])?;
        self.add(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(property), r(rep)],
        )?;
        Ok(())
    }
}
