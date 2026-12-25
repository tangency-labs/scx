// Written for solidcorex. Apache-2.0.
//! Why a document is not written: one typed cause each.

use std::fmt;

use scx_brep::{Entity, Located, Locus};
use scx_num::error::{ErrorKind, chain};
use scx_step::pmi::On;
use scx_step::pmi::Record;
use scx_step::write::BodyCause;

/// What is wrong with a requirement.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum RequirementCause {
    /// It names no item.
    NoItems,
    /// It names an item the document does not have: no entity of its body, or a collapsed edge.
    NotWritten {
        /// The item.
        on: On,
    },
    /// A size that is not above 0, a tolerance value below 0, or a value that is not finite.
    Value {
        /// The value.
        value: f64,
    },
    /// A lower deviation above the upper one.
    Limits {
        /// The upper deviation.
        upper: f64,
        /// The lower deviation.
        lower: f64,
    },
    /// A fit whose deviation is not letters of one case, or whose grade is not a number.
    Fit,
    /// A datum's letters or a target's number that no label can be.
    Letters,
    /// Two datums of the same letters on different features.
    DatumTwice,
    /// A direction a datum target moves in that is not finite or has no length.
    Direction,
    /// Letters that no datum of the part has.
    UnknownDatum,
    /// More than three datums in a frame.
    TooManyDatums,
    /// A mark on a record the part does not have.
    NoSuchRecord,
    /// Two marks on one record.
    MarkedTwice,
}

impl RequirementCause {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoItems => "qif_no_items",
            Self::NotWritten { .. } => "qif_not_written",
            Self::Value { .. } => "qif_value",
            Self::Limits { .. } => "qif_limits",
            Self::Fit => "qif_fit",
            Self::Letters => "qif_letters",
            Self::DatumTwice => "qif_datum_twice",
            Self::Direction => "qif_direction",
            Self::UnknownDatum => "qif_unknown_datum",
            Self::TooManyDatums => "qif_too_many_datums",
            Self::NoSuchRecord => "qif_no_such_record",
            Self::MarkedTwice => "qif_marked_twice",
        }
    }
}

impl fmt::Display for RequirementCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoItems => f.write_str("it names no item"),
            Self::NotWritten { on } => {
                write!(
                    f,
                    "it names an item of body {} that is not written",
                    on.body
                )
            }
            Self::Value { value } => write!(f, "the value {value} is out of range"),
            Self::Limits { upper, lower } => {
                write!(f, "the lower deviation {lower} is above the upper {upper}")
            }
            Self::Fit => f.write_str("the fit is not an ISO 286 class"),
            Self::Letters => f.write_str("the letters cannot be a label"),
            Self::DatumTwice => f.write_str("another feature has the same datum letters"),
            Self::Direction => f.write_str("the direction is not finite or has no length"),
            Self::UnknownDatum => f.write_str("no datum of the part has the letters"),
            Self::TooManyDatums => f.write_str("a frame has more than three datums"),
            Self::NoSuchRecord => f.write_str("the part has no such record"),
            Self::MarkedTwice => f.write_str("the record is marked twice"),
        }
    }
}

impl std::error::Error for RequirementCause {}

impl Located for RequirementCause {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::NotWritten { on } => on.loci(),
            Self::NoItems
            | Self::Value { .. }
            | Self::Limits { .. }
            | Self::Fit
            | Self::Letters
            | Self::DatumTwice
            | Self::Direction
            | Self::UnknownDatum
            | Self::TooManyDatums
            | Self::NoSuchRecord
            | Self::MarkedTwice => Vec::new(),
        }
    }
}

/// Why a document is not written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum QifError {
    /// Nothing to write: no body with a face.
    Nothing,
    /// Text that is no UUID where one belongs.
    Uuid(String),
    /// A time that is no `xs:dateTime`.
    Time(String),
    /// A body that does not write (the STEP writer's causes: the forms are the same).
    Body {
        /// The body's index.
        body: usize,
        /// Why.
        cause: BodyCause,
    },
    /// An identifier for an entity the body does not have.
    NoSuchEntity {
        /// The body's index.
        body: usize,
        /// The entity named.
        at: Entity,
    },
    /// Two identifiers for one entity.
    TwoIdentifiers {
        /// The body's index.
        body: usize,
        /// The entity named twice.
        at: Entity,
    },
    /// A requirement that is not one.
    Requirement {
        /// Its record.
        record: Record,
        /// What is wrong.
        cause: RequirementCause,
    },
    /// More elements than a document has numbers for (`QIFIdType`, 32 bits).
    TooMany,
    /// Text with a character no XML document can hold.
    Text {
        /// The character.
        character: char,
    },
    /// The document's text could not be put together: a fault of this crate.
    Unfinished,
}

impl QifError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Nothing
            | Self::Uuid(_)
            | Self::Time(_)
            | Self::NoSuchEntity { .. }
            | Self::TwoIdentifiers { .. }
            | Self::Requirement { .. }
            | Self::Text { .. } => ErrorKind::Refused,
            Self::Unfinished => ErrorKind::Defect,
            Self::Body { cause, .. } => cause.kind(),
            Self::TooMany => ErrorKind::Exhausted,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Nothing => "qif_nothing",
            Self::Uuid(_) => "qif_uuid",
            Self::Time(_) => "qif_time",
            Self::Body { cause, .. } => cause.name(),
            Self::NoSuchEntity { .. } => "qif_no_such_entity",
            Self::TwoIdentifiers { .. } => "qif_two_identifiers",
            Self::Requirement { cause, .. } => cause.name(),
            Self::TooMany => "qif_too_many",
            Self::Text { .. } => "qif_text",
            Self::Unfinished => "qif_unfinished",
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

impl fmt::Display for QifError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Nothing => f.write_str("no body with a face to write"),
            Self::Uuid(text) => write!(f, "`{}` is not a UUID", text.escape_debug()),
            Self::Time(text) => {
                write!(f, "`{}` is not a date and time", text.escape_debug())
            }
            Self::Body { body, .. } => write!(f, "body {body} does not write"),
            Self::NoSuchEntity { body, at } => {
                write!(f, "body {body} has no {} to identify", at.kind().name())
            }
            Self::TwoIdentifiers { body, at } => {
                write!(
                    f,
                    "a {} of body {body} has two identifiers",
                    at.kind().name()
                )
            }
            Self::Requirement { record, .. } => {
                let (kind, k) = match record {
                    Record::Datum(k) => ("datum", k),
                    Record::Dimension(k) => ("dimension", k),
                    Record::Tolerance(k) => ("tolerance", k),
                    Record::Target(k) => ("datum target", k),
                };
                write!(f, "{kind} {k} does not write")
            }
            Self::TooMany => f.write_str("the document has more elements than QIF can number"),
            Self::Text { character } => write!(
                f,
                "a text has the character U+{:04X}, which no document can hold",
                u32::from(*character)
            ),
            Self::Unfinished => f.write_str("the document could not be put together"),
        }
    }
}

impl std::error::Error for QifError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Body { cause, .. } => Some(cause),
            Self::Requirement { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

impl Located for QifError {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::Requirement { cause, .. } => cause.loci(),
            Self::Body { cause, .. } => cause.loci(),
            Self::NoSuchEntity { at, .. } | Self::TwoIdentifiers { at, .. } => at.loci(),
            Self::Nothing
            | Self::Uuid(_)
            | Self::Time(_)
            | Self::TooMany
            | Self::Text { .. }
            | Self::Unfinished => Vec::new(),
        }
    }
}
