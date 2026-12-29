// Written for solidcorex. Apache-2.0.
//! Why a document is not read.

use std::fmt;

use scx_brep::{Located, Locus};
use scx_num::error::{ErrorKind, chain};

/// A place in a document. Lines end at a line feed, a carriage return, or the two together.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Position {
    /// The line, counted from 1.
    pub line: usize,
    /// The column in characters, counted from 1. A byte order mark is not counted.
    pub column: usize,
}

impl Position {
    /// The first character of a document.
    pub const START: Self = Self { line: 1, column: 1 };

    /// The place `at` bytes into `text`.
    pub(super) fn of(text: &str, at: usize) -> Self {
        let mut out = Self::START;
        let mut before = ' ';
        for (k, c) in text.char_indices() {
            if k >= at {
                break;
            }
            match c {
                '\u{FEFF}' if k == 0 => {}
                '\n' if before == '\r' => {}
                '\n' | '\r' => {
                    out.line += 1;
                    out.column = 1;
                }
                _ => out.column += 1,
            }
            before = c;
        }
        out
    }
}

/// How a document is no XML this crate reads.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum XmlFault {
    /// It breaks XML 1.0 or its namespaces; how.
    Syntax(&'static str),
    /// It ends before its root element does.
    End,
    /// It refers to an entity that is none of the five predefined ones; the name's beginning.
    Entity(String),
    /// It has a document type declaration, which could declare entities and name other files.
    DocumentType,
    /// It is in an encoding other than UTF-8 and UTF-16; the name's beginning.
    Encoding(String),
    /// It is beyond a limit.
    Limit(XmlLimit),
}

/// The limits on a document's XML.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum XmlLimit {
    /// [`MAX_BYTES`](super::MAX_BYTES).
    Bytes,
    /// [`MAX_DEPTH`](super::MAX_DEPTH).
    Depth,
    /// [`MAX_ATTRIBUTES`](super::MAX_ATTRIBUTES), or 128 namespace declarations in scope.
    Attributes,
    /// [`MAX_NAME`](super::MAX_NAME).
    Name,
    /// [`MAX_NODES`](super::MAX_NODES).
    Nodes,
}

impl XmlFault {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Syntax(_) => "qif_xml_syntax",
            Self::End => "qif_xml_end",
            Self::Entity(_) => "qif_xml_entity",
            Self::DocumentType => "qif_xml_document_type",
            Self::Encoding(_) => "qif_xml_encoding",
            Self::Limit(_) => "qif_xml_limit",
        }
    }
}

impl fmt::Display for XmlFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Syntax(what) => f.write_str(what),
            Self::End => f.write_str("the document ends too early"),
            Self::Entity(name) => write!(f, "the entity `{}` is not declared", name.escape_debug()),
            Self::DocumentType => f.write_str("a document type declaration is not read"),
            Self::Encoding(name) => write!(f, "the encoding `{}` is not read", name.escape_debug()),
            Self::Limit(limit) => f.write_str(match limit {
                XmlLimit::Bytes => "the document is too large",
                XmlLimit::Depth => "elements are nested too deeply",
                XmlLimit::Attributes => "an element has too many attributes",
                XmlLimit::Name => "a name is too long",
                XmlLimit::Nodes => "the document has too many nodes",
            }),
        }
    }
}

/// What is wrong with an element.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Malformed {
    /// An element the schema requires is missing in it.
    Missing(&'static str),
    /// An `id` that is no number from 1 to 2^32 - 1.
    Id,
    /// An `id` an earlier element has.
    RepeatedId,
    /// A `QPId` that is no UUID.
    Uuid,
    /// A unit without a name, with a factor that is no number above 0, or beside another of its
    /// kind.
    Unit,
    /// A second element of this name where one is meant.
    Repeated(&'static str),
    /// Text beside elements, where the schemas have one or the other.
    Mixed,
    /// This attribute on a reference that the schema gives none, as an assembly path on a
    /// plan's link to a fixture. What it would refer to is not known.
    Attribute(&'static str),
}

impl Malformed {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Missing(_) => "qif_missing",
            Self::Id => "qif_id",
            Self::RepeatedId => "qif_repeated_id",
            Self::Uuid => "qif_uuid",
            Self::Unit => "qif_unit",
            Self::Repeated(_) => "qif_repeated",
            Self::Mixed => "qif_mixed",
            Self::Attribute(_) => "qif_attribute",
        }
    }
}

/// Why a document is not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ReadError {
    /// It is no XML that can be read, or beyond a limit.
    Xml {
        /// Where.
        at: Position,
        /// How.
        fault: XmlFault,
    },
    /// Its root is no `QIFDocument` of QIF 3: another format, or another version's namespace.
    NotQif,
    /// It states a version other than 3.
    Version(String),
    /// More elements than [`MAX_ELEMENTS`](super::MAX_ELEMENTS).
    TooManyElements,
    /// An element without which nothing is to be trusted is wrong.
    Malformed {
        /// Where it starts.
        at: Position,
        /// What is wrong.
        what: Malformed,
    },
}

impl ReadError {
    /// The class of the error (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Xml {
                fault: XmlFault::DocumentType | XmlFault::Encoding(_),
                ..
            }
            | Self::Version(_) => ErrorKind::Unsupported,
            Self::Xml {
                fault: XmlFault::Limit(_),
                ..
            }
            | Self::TooManyElements => ErrorKind::Exhausted,
            Self::Xml { .. } | Self::NotQif | Self::Malformed { .. } => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Xml { fault, .. } => fault.name(),
            Self::NotQif => "qif_not_qif",
            Self::Version(_) => "qif_version",
            Self::TooManyElements => "qif_too_many_elements",
            Self::Malformed { what, .. } => what.name(),
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Xml { at, fault } => {
                write!(f, "line {}, column {}: {fault}", at.line, at.column)
            }
            Self::NotQif => f.write_str("the document is not QIF 3"),
            Self::Version(v) => write!(f, "QIF version `{}` is not read", v.escape_debug()),
            Self::TooManyElements => f.write_str("the document has too many elements"),
            Self::Malformed { at, what } => {
                write!(f, "line {}, column {}: ", at.line, at.column)?;
                match what {
                    Malformed::Missing(name) => write!(f, "{name} is missing"),
                    Malformed::Id => f.write_str("the id is not a number QIF allows"),
                    Malformed::RepeatedId => f.write_str("the id is used before"),
                    Malformed::Uuid => f.write_str("the QPId is not a UUID"),
                    Malformed::Unit => f.write_str("the unit has no name or a wrong factor"),
                    Malformed::Repeated(name) => write!(f, "a second {name}"),
                    Malformed::Mixed => f.write_str("text beside elements"),
                    Malformed::Attribute(name) => {
                        write!(f, "{name} on a reference that has none in QIF")
                    }
                }
            }
        }
    }
}

impl std::error::Error for ReadError {}

impl Located for ReadError {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::Xml { .. }
            | Self::NotQif
            | Self::Version(_)
            | Self::TooManyElements
            | Self::Malformed { .. } => Vec::new(),
        }
    }
}
