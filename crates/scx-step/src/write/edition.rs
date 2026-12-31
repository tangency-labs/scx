// Written for solidcorex. Apache-2.0.
//! The edition of AP242 a file is written in: which one it is, and what the file says of it.
//!
//! **Which.** With [`EditionChoice::LowestThatFits`], the default, it is the lowest edition that
//! holds everything that is written; nothing is left out to stay on a lower one. (Two rules of
//! edition 4 are against tolerances the earlier ones hold: where another record takes the file
//! there these are left out and listed, `write/pmi/tolerance.rs`, `edition_fits`.) A named edition
//! ([`EditionChoice::Named`]) is taken as it is, also where a lower one would do; what it does
//! not hold is left out, with what would be wrong without it, and each is listed with its cause
//! in [`Written::omitted`](super::Written::omitted), or refuses the file with
//! [`OnUnwritable::Refuse`](super::OnUnwritable::Refuse). Edition 1 holds the exact bodies and
//! meshes. A scan needs edition 2 for both its dataset and its representation.
//!
//! It is settled before the first instance, since the second states the protocol's year. So
//! whatever came with a later edition is reported to [`Needs::add`] first, with the first edition
//! that holds it, and is written only where [`Taken::holds`] that edition. An edition can also
//! drop an entity (the fourth has no `SEAM_EDGE` any more): none that the writer uses, so the
//! first edition says enough, but for the nets of a file that was read ([`super::nets`]), which
//! ask for the last one too.
//!
//! **What the file says**: the object identifier after the schema's name in `FILE_SCHEMA`, and
//! the year of its `APPLICATION_PROTOCOL_DEFINITION`. The schema's name is the same in every
//! edition. Nothing else of a file depends on the edition.
//!
//! **PMI in edition 1.** The basic PMI records have the same attributes in
//! the same order as in editions 2, 3 and 4 (docs/research/100-step-pmi.md, "The editions of
//! AP242"). Two things are wider than its long form allows. Some words of a tolerance (its
//! modifiers, its zone's form) came with a later edition, so such a tolerance needs that one
//! (`write/pmi/tolerance.rs`). And the validation property of a tolerance
//! or a size is a `PROPERTY_DEFINITION` on that record, and `definition` takes one only from
//! edition 2 on (`characterized_item`). So each such property is a need of its own
//! ([`Element::Check`], [`Taken::need`]), beside its record's: with no edition named it takes the
//! file to edition 2, and in edition 1 the record is written without it. A text note on such a
//! record is a property on it too, and needs edition 2 itself.

use std::collections::BTreeSet;

use scx_num::budget::Stop;
use scx_p21::protocol::Ap242Edition;

use super::drawn::Piece;
use super::error::IdPlace;
use super::nets::NetPlace;
use super::{Omitted, WriteError};
use crate::pmi::Record;

/// The schema's name, shared by every edition.
const NAME: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";

/// Which edition of AP242 a file is written in.
///
/// The validation properties of a tolerance or of an ordinary size (what it affects, RP 4.1
/// §10.1.2) need edition 2, the record itself does not: a file with them is in edition 2 where
/// none is named, and in edition 1 the record is written without them, each listed
/// ([`Omitted::Check`](super::Omitted::Check)). Without validation properties
/// ([`WriteOptions::validation`](super::WriteOptions::validation)) there are none.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum EditionChoice {
    /// The lowest that holds everything that is written: nothing is left out for its sake, but
    /// a tolerance that edition 4's rules are against where another record needs edition 4
    /// ([`PmiCause::ModifierRule`](super::PmiCause::ModifierRule)).
    #[default]
    LowestThatFits,
    /// This one, also where a lower one would do. What it does not hold is left out, with what
    /// would be wrong without it (a tolerance without its datum), and listed in
    /// [`Written::omitted`](super::Written::omitted) with the cause, or refuses the file
    /// ([`WriteOptions::unwritable`](super::WriteOptions::unwritable)).
    Named(Ap242Edition),
}

/// One thing given to write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Element {
    /// A plain point cloud.
    Scan {
        /// Its index in [the scans](super::WriteOptions::scans).
        scan: usize,
    },
    /// A record of a part's semantic PMI.
    Pmi {
        /// The part.
        part: usize,
        /// The record in its PMI.
        record: Record,
    },
    /// The GPS filters of a tolerance. Those before 4 can still hold the tolerance alone.
    Filter {
        /// The part.
        part: usize,
        /// The tolerance.
        record: Record,
    },
    /// A piece of a part's drawn PMI ([`WriteOptions::drawn`](super::WriteOptions::drawn)).
    Drawn {
        /// The part.
        part: usize,
        /// The piece.
        piece: Piece,
    },
    /// The validation properties on a tolerance or an ordinary size itself (RP 4.1 §10.1.2),
    /// which say what it affects; the record is [`Self::Pmi`].
    Check {
        /// The part.
        part: usize,
        /// The record in its PMI.
        record: Record,
    },
    /// A persistent identifier, or a relationship between two.
    Id {
        /// Which of those handed in.
        at: IdPlace,
    },
    /// A net of unused records ([`WriteOptions::nets`](super::WriteOptions::nets)).
    Net {
        /// Which of those handed in.
        at: NetPlace,
    },
    /// An instruction for a region of a composite ply
    /// ([`Composite::instructions`](super::composite::Composite::instructions)).
    Instruction {
        /// Its index in the supplied list of instructions.
        instruction: usize,
    },
    /// A laminate table of the composite parts, with its layers
    /// ([`Composite::tables`](super::composite::Composite::tables)).
    Table {
        /// The table.
        table: usize,
    },
}

/// Something a file holds that edition 1 of AP242 does not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Need {
    /// What it is.
    pub element: Element,
    /// The first edition that holds it.
    pub first: Ap242Edition,
}

/// What is given to write that edition 1 does not hold.
#[derive(Debug, Default)]
pub(super) struct Needs(Vec<Need>);

impl Needs {
    /// `element` is given to write, and `first` is the first edition that holds it.
    pub fn add(&mut self, element: Element, first: Ap242Edition) {
        if first > Ap242Edition::First {
            self.0.push(Need { element, first });
        }
    }

    /// The edition the file is written in.
    pub fn take(self, choice: EditionChoice) -> Taken {
        let edition = match choice {
            EditionChoice::Named(edition) => edition,
            EditionChoice::LowestThatFits => {
                let firsts = self.0.iter().map(|n| n.first);
                firsts.max().unwrap_or(Ap242Edition::First)
            }
        };
        Taken {
            named: matches!(choice, EditionChoice::Named(_)),
            edition,
            needs: self.0,
        }
    }
}

/// The edition a file is written in.
#[derive(Debug)]
pub(super) struct Taken {
    pub edition: Ap242Edition,
    /// Whether the caller named it: it stands then, whatever is needed.
    named: bool,
    needs: Vec<Need>,
}

impl Taken {
    /// Whether the file holds what `first` is the first edition to hold.
    pub fn holds(&self, first: Ap242Edition) -> bool {
        first <= self.edition
    }

    /// `element`, found once the records of the file were settled, needs `first`: takes the file
    /// to that edition where none was named, and says whether the file holds it. A later edition
    /// holds every record the one before did, so nothing settled changes.
    pub fn need(&mut self, element: Element, first: Ap242Edition) -> bool {
        if !self.named {
            self.edition = self.edition.max(first);
        }
        if first > Ap242Edition::First {
            self.needs.push(Need { element, first });
        }
        self.holds(first)
    }

    /// What is in the file that edition 1 does not hold: `left_out` says what is not in it,
    /// though its edition would hold it.
    pub fn needing(mut self, left_out: impl Fn(Element) -> bool) -> Vec<Need> {
        let mut needs = core::mem::take(&mut self.needs);
        needs.retain(|n| self.holds(n.first) && !left_out(n.element));
        needs
    }
}

/// The PMI records and drawn pieces that were left out, to be asked for one at a time: whatever
/// else was left out, there may be any number of it, is gone through once.
#[derive(Debug, Default)]
pub(super) struct Left {
    records: BTreeSet<(usize, Record)>,
    pieces: BTreeSet<(usize, Piece)>,
}

impl Left {
    /// Those of `omitted`. The caller's stop is looked at before each item.
    ///
    /// # Errors
    ///
    /// [`WriteError::Cancelled`].
    pub fn of<'a>(
        omitted: impl IntoIterator<Item = &'a (usize, Omitted)>,
        stop: &Stop,
    ) -> Result<Self, WriteError> {
        let mut left = Self::default();
        for (part, o) in omitted {
            if stop.is_set() {
                return Err(WriteError::Cancelled);
            }
            match o {
                Omitted::Pmi { record, .. } => {
                    left.records.insert((*part, *record));
                }
                Omitted::Drawn { piece, .. } => {
                    left.pieces.insert((*part, *piece));
                }
                _ => {}
            }
        }
        Ok(left)
    }

    /// Whether the record `record` of the part `part` was.
    pub fn record(&self, part: usize, record: Record) -> bool {
        self.records.contains(&(part, record))
    }

    /// Whether the piece `piece` of the part `part` was, by itself or with one that takes it.
    pub fn piece(&self, part: usize, piece: Piece) -> bool {
        piece.takers().any(|p| self.pieces.contains(&(part, p)))
    }
}

/// The `FILE_SCHEMA` entry of a file in `edition`: the name and the edition's object
/// identifier, which [`scx_p21::protocol::declared`] reads back.
pub(super) fn schema(edition: Ap242Edition) -> String {
    // The long form's version in ISO/TS 10303-442, not the edition's number.
    let version = match edition {
        Ap242Edition::First => 1,
        Ap242Edition::Second => 3,
        Ap242Edition::Third => 4,
        Ap242Edition::Fourth => 7,
    };
    format!("{NAME} {{ 1 0 10303 442 {version} 1 4 }}")
}

/// The year ISO 10303-242 was published in `edition`: its `application_protocol_year`.
pub(super) const fn year(edition: Ap242Edition) -> i64 {
    match edition {
        Ap242Edition::First => 2014,
        Ap242Edition::Second => 2020,
        Ap242Edition::Third => 2022,
        Ap242Edition::Fourth => 2025,
    }
}

#[cfg(test)]
mod tests;
