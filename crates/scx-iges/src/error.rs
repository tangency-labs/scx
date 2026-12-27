// Written for solidcorex. Apache-2.0.
//! Why a file is not read or a body not written: one typed cause naming the fields, line or
//! directory entry at fault.

use std::fmt;

use scx_num::error::{ErrorKind, chain};
use scx_step::StepError;
use scx_step::write::BodyCause;

/// What is wrong with a line or an entity's data.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Malformed {
    /// A line with no section letter (`S`, `G`, `D`, `P`, `T`) in column 73, or sections out
    /// of order.
    Section,
    /// The compressed (`C`) or binary (`B`) form, which this reader does not take.
    Compressed,
    /// A global section field that does not parse (its delimiters, units or resolution).
    Global,
    /// A directory entry field that is not a number, or a directory section of odd length.
    Directory,
    /// A parameter that is not a number where one is needed.
    Number,
    /// A parameter that is missing.
    Missing,
    /// A parameter block that is out of the parameter section, or a parameter line whose
    /// pointer is not its entry's.
    Parameters,
    /// A pointer to no directory entry.
    Pointer,
    /// A pointer to an entity of a type that does not fit there.
    WrongType,
    /// An entity that contains itself (a composite curve or group).
    Cycle,
    /// A count out of range (a negative count, an index past a list).
    Count,
    /// A direction of zero length, a radius that is not positive, or a transformation that
    /// does not keep shape.
    Degenerate,
    /// A B-spline's degree, knots or weights out of range (knots decreasing, a weight not
    /// positive, a degree past 32).
    Spline,
    /// A conic (104) that is not an ellipse in canonical position.
    Conic,
    /// A loop whose pieces do not meet within the file's resolution.
    OpenLoop,
}

impl Malformed {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Section => "iges_section",
            Self::Compressed => "iges_compressed",
            Self::Global => "iges_global",
            Self::Directory => "iges_directory",
            Self::Number => "iges_number",
            Self::Missing => "iges_missing",
            Self::Parameters => "iges_parameters",
            Self::Pointer => "iges_pointer",
            Self::WrongType => "iges_wrong_type",
            Self::Cycle => "iges_cycle",
            Self::Count => "iges_count",
            Self::Degenerate => "iges_degenerate",
            Self::Spline => "iges_spline",
            Self::Conic => "iges_conic",
            Self::OpenLoop => "iges_open_loop",
        }
    }

    const fn describe(self) -> &'static str {
        match self {
            Self::Section => "no section letter, or sections out of order",
            Self::Compressed => "the compressed or binary form is not read",
            Self::Global => "a global section field does not parse",
            Self::Directory => "a directory entry field does not parse",
            Self::Number => "a parameter is not a number",
            Self::Missing => "a parameter is missing",
            Self::Parameters => "the parameter block is out of the parameter section",
            Self::Pointer => "a pointer to no directory entry",
            Self::WrongType => "a pointer to an entity of the wrong type",
            Self::Cycle => "the entity contains itself",
            Self::Count => "a count out of range",
            Self::Degenerate => "a degenerate direction, radius or transformation",
            Self::Spline => "a B-spline's degree, knots or weights out of range",
            Self::Conic => "a conic that is not a canonical ellipse",
            Self::OpenLoop => "a loop whose pieces do not meet",
        }
    }
}

/// Why an IGES file is not read or a body is not written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum IgesError {
    /// Nothing to write: no body with a face.
    Nothing,
    /// A body that does not write (the STEP writer's causes: the forms are the same).
    Body {
        /// The body's index.
        body: usize,
        /// Why.
        cause: BodyCause,
    },
    /// The file is larger than the reader takes.
    TooLarge {
        /// Its size.
        bytes: usize,
        /// The limit.
        limit: usize,
    },
    /// A line of the file is malformed (lines count from 1).
    Line {
        /// The line.
        line: usize,
        /// What is wrong.
        what: Malformed,
    },
    /// The global section gives no usable scale for lengths or resolution.
    UnresolvedUnit {
        /// The units flag (field 14), kept as text even if it is not a number.
        flag: String,
        /// The decoded units name (field 15).
        name: String,
    },
    /// The caller's scale in millimetres per unit is not finite and positive.
    InvalidUnitScale,
    /// An entity's data is malformed.
    Entity {
        /// Its directory entry's sequence number (odd, from 1).
        de: usize,
        /// Its type.
        typ: i64,
        /// What is wrong.
        what: Malformed,
    },
    /// An entity of a type, or form, that the reader does not take where it is used.
    Unsupported {
        /// Its directory entry's sequence number.
        de: usize,
        /// Its type.
        typ: i64,
    },
    /// The file holds more than the reader's limits (entities, list lengths, nesting, curve
    /// work).
    Limit {
        /// Which limit.
        what: &'static str,
    },
    /// The file holds no solid, shell or surface.
    NoGeometry,
    /// The translated exchange is refused by the STEP reader.
    Step(Box<StepError>),
    /// The translated exchange could not be formed.
    Exchange(Box<scx_p21::P21Error>),
}

impl IgesError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Nothing
            | Self::Line { .. }
            | Self::UnresolvedUnit { .. }
            | Self::InvalidUnitScale
            | Self::Entity { .. }
            | Self::NoGeometry => ErrorKind::Refused,
            Self::Body { cause, .. } => cause.kind(),
            Self::Unsupported { .. } => ErrorKind::Unsupported,
            Self::TooLarge { .. } | Self::Limit { .. } => ErrorKind::Exhausted,
            Self::Step(e) => e.kind(),
            Self::Exchange(e) => e.kind(),
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Nothing => "iges_nothing",
            Self::Body { cause, .. } => cause.name(),
            Self::TooLarge { .. } => "iges_too_large",
            Self::Line { what, .. } | Self::Entity { what, .. } => what.name(),
            Self::UnresolvedUnit { .. } => "iges_unresolved_unit",
            Self::InvalidUnitScale => "iges_invalid_unit_scale",
            Self::Unsupported { .. } => "iges_unsupported",
            Self::Limit { .. } => "iges_limit",
            Self::NoGeometry => "iges_no_geometry",
            Self::Step(e) => e.name(),
            Self::Exchange(e) => e.name(),
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

impl fmt::Display for IgesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Nothing => f.write_str("no body with a face to write"),
            Self::Body { body, .. } => write!(f, "body {body} does not write"),
            Self::TooLarge { bytes, limit } => {
                write!(f, "the file is {bytes} bytes, over the {limit}-byte limit")
            }
            Self::Line { line, what } => write!(f, "line {line}: {}", what.describe()),
            Self::UnresolvedUnit { flag, name } => write!(
                f,
                "cannot resolve IGES length unit '{}' with flag '{}'",
                name.escape_default(),
                flag.escape_default()
            ),
            Self::InvalidUnitScale => {
                f.write_str("millimetres per unit must be finite and positive")
            }
            Self::Entity { de, typ, what } => {
                write!(f, "entity {typ} at D{de}: {}", what.describe())
            }
            Self::Unsupported { de, typ } => {
                write!(f, "entity {typ} at D{de} is not read here")
            }
            Self::Limit { what } => write!(f, "the file exceeds the reader's limit on {what}"),
            Self::NoGeometry => f.write_str("the file holds no solid, shell or surface"),
            Self::Step(_) => f.write_str("the translated exchange is refused"),
            Self::Exchange(_) => f.write_str("the translated exchange could not be formed"),
        }
    }
}

impl std::error::Error for IgesError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Body { cause, .. } => Some(cause),
            Self::Step(e) => Some(e.as_ref()),
            Self::Exchange(e) => Some(e.as_ref()),
            _ => None,
        }
    }
}

impl From<StepError> for IgesError {
    fn from(e: StepError) -> Self {
        Self::Step(Box::new(e))
    }
}

impl From<scx_p21::P21Error> for IgesError {
    fn from(e: scx_p21::P21Error) -> Self {
        Self::Exchange(Box::new(e))
    }
}

impl scx_brep::Located for IgesError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Body { cause, .. } => cause.loci(),
            Self::Nothing
            | Self::TooLarge { .. }
            | Self::Line { .. }
            | Self::UnresolvedUnit { .. }
            | Self::InvalidUnitScale
            | Self::Entity { .. }
            | Self::Unsupported { .. }
            | Self::Limit { .. }
            | Self::NoGeometry
            | Self::Step(..)
            | Self::Exchange(..) => Vec::new(),
        }
    }
}
