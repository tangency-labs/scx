// Written for solidcorex. Apache-2.0.
//! Why a document is not written: one typed cause each.

use std::fmt;

use scx_brep::{Entity, Located, Locus};
use scx_num::error::{ErrorKind, chain};
use scx_step::pmi::{Location, On, Record, Size};
use scx_step::write::BodyCause;

/// Why an identified entity has no element in a document.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoElement {
    /// A collapsed edge (a pole): QIF's edges have a curve.
    Collapsed,
    /// A vertex that only collapsed edges use.
    OnlyCollapsed,
    /// A region without material: a `Body` is a solid or its sheets.
    NoMaterial,
    /// A shell whose faces are written, but in the shells of others.
    OtherShell,
}

impl fmt::Display for NoElement {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Collapsed => "it is collapsed to a point",
            Self::OnlyCollapsed => "only collapsed edges use it",
            Self::NoMaterial => "it has no material",
            Self::OtherShell => "its faces are in other shells of the document",
        })
    }
}

/// An identifier the document does not have, because QIF has no element for its entity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LostIdentifier {
    /// The index of the body.
    pub body: usize,
    /// The entity it was given for.
    pub entity: Entity,
    /// Why the entity has no element.
    pub why: NoElement,
}

/// Why a requirement is not in the document: QIF has no element for it, or for a part of it
/// without which it would say something else; it is wrong in itself; or it rests on another that
/// is not in the document.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Omission {
    /// A size QIF has no characteristic for: those of a torus.
    Size(Size),
    /// A distance that is not measured straight, or to a side of a circular feature.
    Location(Location),
    /// An ISO 286 class on anything but a diameter.
    Fit,
    /// A material modifier on a kind of tolerance that has none in QIF.
    Material,
    /// A zone shape the kind of tolerance does not have in QIF, or one that is not known.
    Zone,
    /// Datums on a form tolerance.
    Datums,
    /// A line profile that is not on circles or arcs in one plane: QIF asks for the plane the
    /// profile is taken in, and the record does not say it.
    SectionPlane,
    /// Frames under a frame that are not QIF's composite segments: of another kind, on other
    /// items, more than one below a frame, or too many.
    Composite,
    /// A datum target that is not a placed shape, an area of faces, or one straight or
    /// circular edge; or a placed point or line on no face, whose normal QIF has from there.
    Target,
    /// It says more than the document has an element for: what is given would then be another
    /// requirement.
    Unsaid(Unsaid),
    /// A record of a kind this writer has no element for: a text note, a general tolerance, or a
    /// tolerance of the whole part or of the faces without one of their own.
    Kind,
    /// It names a datum that is not in the document.
    Datum,
    /// It names a datum that has fewer targets in the document than it was given.
    DatumTarget,
    /// It establishes a datum by targets, and none of them is in the document.
    NoTarget,
    /// A length that is not 0 and would be 0 in the document, in its unit.
    TooSmall {
        /// The length, mm.
        value: f64,
    },
    /// It is wrong in itself.
    Wrong(RequirementCause),
}

/// What a dimension or a tolerance says that has no element in the document.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unsaid {
    /// A modifier of a tolerance other than one of Ⓜ and Ⓛ.
    ToleranceModifier,
    /// A modifier of a datum reference other than one of Ⓜ and Ⓛ, or any of a common datum as a
    /// whole.
    DatumModifier,
    /// A zone that is not uniform.
    NonUniformZone,
    /// A zone with its own direction or orientation.
    ZoneDirection,
    /// The orientation of a runout zone.
    RunoutZone,
    /// A projected zone.
    ProjectedZone,
    /// A plane the zone lies by.
    AffectedPlane,
    /// The GPS filters of a tolerance frame.
    Filtration,
    /// A unit the value holds for.
    PerUnit,
    /// The shift of an unequally disposed zone.
    UnequalZone,
    /// An upper limit of the value.
    UpperLimit,
    /// Which items are one element.
    Elements,
    /// The one centre of several faces, but for a distance to that of one whole cylinder.
    CentreOfFaces,
    /// An item of the part itself: its construction geometry or a free curve.
    PartGeometry,
    /// A path a dimension is measured along.
    Path,
    /// That a dimension has no value.
    NoValue,
    /// That a dimension's value is a maximum, a minimum or an average.
    Bound,
    /// Limits of a dimension written as values.
    Range,
    /// A tolerance principle of a dimension's own.
    Principle,
    /// A modifier of a dimension.
    DimensionModifier,
    /// Which placements in an assembly a dimension is between.
    Placements,
}

impl Unsaid {
    const fn text(self) -> &'static str {
        match self {
            Self::ToleranceModifier => "a modifier of the tolerance",
            Self::DatumModifier => "a modifier of a datum reference",
            Self::NonUniformZone => "a zone that is not uniform",
            Self::ZoneDirection => "a directed or oriented zone",
            Self::RunoutZone => "a runout zone orientation",
            Self::ProjectedZone => "a projected zone",
            Self::AffectedPlane => "a plane the zone lies by",
            Self::Filtration => "the GPS filters of the tolerance",
            Self::PerUnit => "a tolerance per unit",
            Self::UnequalZone => "an unequally disposed zone",
            Self::UpperLimit => "an upper limit of the tolerance",
            Self::Elements => "elements of several items",
            Self::CentreOfFaces => "the one centre of several faces",
            Self::PartGeometry => "construction geometry or a free curve",
            Self::Path => "a path the dimension is measured along",
            Self::NoValue => "a dimension without a value",
            Self::Bound => "a value that is itself a limit",
            Self::Range => "limits written as values",
            Self::Principle => "a tolerance principle of its own",
            Self::DimensionModifier => "a modifier of the dimension",
            Self::Placements => "which placements in an assembly it is between",
        }
    }
}

impl fmt::Display for Omission {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Size(s) => write!(f, "QIF has no characteristic for a {}", s.name()),
            Self::Location(l) => write!(f, "QIF has no characteristic for a {}", l.name()),
            Self::Fit => f.write_str("QIF has a fit on a diameter alone"),
            Self::Material => f.write_str("the kind of tolerance has no material modifier in QIF"),
            Self::Zone => f.write_str("the kind of tolerance has no such zone in QIF"),
            Self::Datums => f.write_str("a form tolerance has no datum"),
            Self::SectionPlane => f.write_str("nothing says the plane the line profile is in"),
            Self::Composite => f.write_str("its frames are not QIF's composite segments"),
            Self::Target => f.write_str("QIF has no zone for such a datum target"),
            Self::Unsaid(what) => write!(f, "the document has no element for {}", what.text()),
            Self::Kind => f.write_str("the document has no element for such a record"),
            Self::Datum => f.write_str("its datum is left out"),
            Self::DatumTarget => f.write_str("a target of its datum is left out"),
            Self::NoTarget => f.write_str("every target of its datum is left out"),
            Self::TooSmall { value } => {
                write!(f, "its length {value:e} mm would be 0 in the document")
            }
            Self::Wrong(cause) => cause.fmt(f),
        }
    }
}

impl Located for Omission {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::Wrong(cause) => cause.loci(),
            _ => Vec::new(),
        }
    }
}

/// A requirement the document does not have.
#[derive(Clone, Debug, PartialEq)]
pub struct LostRequirement {
    /// The record of [`Requirements::pmi`](crate::Requirements::pmi).
    pub record: Record,
    /// The items it is on, each with its body.
    pub items: Vec<On>,
    /// Why it is not there.
    pub why: Omission,
}

/// What the caller gave that is not in the document. The shape is never in it.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct LeftOut {
    /// The identifiers, in the order they were given.
    pub identifiers: Vec<LostIdentifier>,
    /// The requirements: datums, dimensions, tolerances and targets, then notes, general
    /// tolerances and those of the whole part and of the faces without one, each in its list's
    /// order.
    pub requirements: Vec<LostRequirement>,
}

impl LeftOut {
    /// Whether nothing was left out.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.identifiers.is_empty() && self.requirements.is_empty()
    }
}

/// What is wrong with a requirement.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum RequirementCause {
    /// It names no item.
    NoItems,
    /// It names an item the document does not have: no entity of its body, or a collapsed edge.
    NotWritten {
        /// The item.
        on: On,
    },
    /// A size or distance that is not above 0, an angle that is not between 0 and a full turn, a
    /// tolerance value below 0, or a value that is not finite.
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
    /// A fit that is no ISO 286 class.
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
    /// A place in a frame without a datum, or with one twice.
    Compartment,
    /// A tolerance of orientation, location or runout without a datum.
    NeedsDatum,
    /// A basic dimension with a tolerance of its own.
    BasicToleranced,
    /// A datum stated by a dimension that is not one feature's size.
    DatumNotOnASize,
    /// Two targets of one datum with the same number.
    TargetTwice,
    /// The centre of a face that is no cylinder.
    NotACylinder {
        /// The item.
        on: On,
    },
    /// A name or designator with a character no XML document can hold.
    Text {
        /// The character.
        character: char,
    },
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
            Self::Compartment => "qif_compartment",
            Self::NeedsDatum => "qif_needs_datum",
            Self::BasicToleranced => "qif_basic_toleranced",
            Self::DatumNotOnASize => "qif_datum_not_on_a_size",
            Self::TargetTwice => "qif_target_twice",
            Self::NotACylinder { .. } => "qif_not_a_cylinder",
            Self::Text { .. } => "qif_text",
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
            Self::Compartment => f.write_str("a place in a frame has no datum, or one twice"),
            Self::NeedsDatum => f.write_str("the kind of tolerance needs a datum"),
            Self::BasicToleranced => f.write_str("a basic dimension has a tolerance"),
            Self::DatumNotOnASize => {
                f.write_str("a datum is stated by a dimension that is no size")
            }
            Self::TargetTwice => f.write_str("another target of the datum has the same number"),
            Self::NotACylinder { on } => {
                write!(
                    f,
                    "it names the centre of a face of body {} that is no cylinder",
                    on.body
                )
            }
            Self::Text { character } => write!(
                f,
                "a text of it has the character U+{:04X}, which no document can hold",
                u32::from(*character)
            ),
        }
    }
}

impl std::error::Error for RequirementCause {}

impl Located for RequirementCause {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::NotWritten { on } | Self::NotACylinder { on } => on.loci(),
            Self::NoItems
            | Self::Value { .. }
            | Self::Limits { .. }
            | Self::Fit
            | Self::Letters
            | Self::DatumTwice
            | Self::Direction
            | Self::UnknownDatum
            | Self::TooManyDatums
            | Self::Compartment
            | Self::NeedsDatum
            | Self::BasicToleranced
            | Self::DatumNotOnASize
            | Self::TargetTwice
            | Self::Text { .. } => Vec::new(),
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
    /// A mark on a record the part does not have.
    NoSuchRecord {
        /// The record.
        record: Record,
    },
    /// Two marks on one record.
    MarkedTwice {
        /// The record.
        record: Record,
    },
    /// More elements than a document has numbers for (`QIFIdType`, 32 bits).
    TooMany,
    /// Text with a character no XML document can hold.
    Text {
        /// The character.
        character: char,
    },
    /// Something would be left out, and the caller wants all or nothing
    /// ([`Written::refusing_left_out`](crate::Written::refusing_left_out)).
    LeftOut(LeftOut),
    /// The caller's stop was set.
    Cancelled,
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
            | Self::NoSuchRecord { .. }
            | Self::MarkedTwice { .. }
            | Self::Text { .. }
            | Self::LeftOut(_) => ErrorKind::Refused,
            Self::Cancelled => ErrorKind::Cancelled,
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
            Self::NoSuchRecord { .. } => "qif_no_such_record",
            Self::MarkedTwice { .. } => "qif_marked_twice",
            Self::TooMany => "qif_too_many",
            Self::Text { .. } => "qif_text",
            Self::LeftOut(_) => "qif_left_out",
            Self::Cancelled => "qif_cancelled",
            Self::Unfinished => "qif_unfinished",
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

/// A record as a message names it, by its index.
fn named(record: Record) -> String {
    let (kind, k) = match record {
        Record::Datum(k) => ("datum", k),
        Record::Dimension(k) => ("dimension", k),
        Record::Tolerance(k) => ("tolerance", k),
        Record::Target(k) => ("datum target", k),
        Record::Note(k) => ("note", k),
        Record::General(k) => ("general tolerance", k),
        Record::Surface(k) => ("surface requirement", k),
        Record::Overall(k) => ("tolerance of the whole part", k),
        Record::Unspecified(k) => ("tolerance of the other faces", k),
    };
    format!("{kind} {k}")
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
            Self::NoSuchRecord { record } => {
                write!(f, "the part has no {} to mark", named(*record))
            }
            Self::MarkedTwice { record } => write!(f, "{} is marked twice", named(*record)),
            Self::TooMany => f.write_str("the document has more elements than QIF can number"),
            Self::Text { character } => write!(
                f,
                "a text has the character U+{:04X}, which no document can hold",
                u32::from(*character)
            ),
            Self::LeftOut(LeftOut {
                identifiers,
                requirements,
            }) => {
                if let Some(l) = identifiers.first() {
                    write!(
                        f,
                        "{} identifiers have no element in QIF, first that of a {} of body {}: {}",
                        identifiers.len(),
                        l.entity.kind().name(),
                        l.body,
                        l.why
                    )?;
                }
                if let Some(l) = requirements.first() {
                    let and = if identifiers.is_empty() { "" } else { "; " };
                    write!(
                        f,
                        "{and}{} requirements are left out, first {}: {}",
                        requirements.len(),
                        named(l.record),
                        l.why
                    )?;
                }
                Ok(())
            }
            Self::Cancelled => f.write_str("QIF export cancelled"),
            Self::Unfinished => f.write_str("the document could not be put together"),
        }
    }
}

impl std::error::Error for QifError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Body { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

impl Located for QifError {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::Body { cause, .. } => cause.loci(),
            Self::NoSuchEntity { at, .. } | Self::TwoIdentifiers { at, .. } => at.loci(),
            Self::LeftOut(l) => {
                let ids = l.identifiers.iter().flat_map(|l| l.entity.loci());
                let items = l.requirements.iter().flat_map(|l| &l.items);
                ids.chain(items.flat_map(Located::loci)).collect()
            }
            Self::Nothing
            | Self::Uuid(_)
            | Self::Time(_)
            | Self::NoSuchRecord { .. }
            | Self::MarkedTwice { .. }
            | Self::TooMany
            | Self::Text { .. }
            | Self::Cancelled
            | Self::Unfinished => Vec::new(),
        }
    }
}
