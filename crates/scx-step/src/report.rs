// Written for solidcorex.
//! What a read says besides the bodies: the protocol, the units it was told to assume, the
//! bodies it skipped, and (from SP2) the accuracy raises it made to enclosed gaps.

use scx_p21::protocol::{Declared, Doubt};
use scx_p21::units::{UnitKind, Units};

use crate::units::MissingUnits;

/// The gap an accuracy was raised to enclose (research 74 §6.3).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum GapKind {
    /// An edge's curve to its face's surface.
    EdgeToFace,
    /// A vertex to the edge that ends there.
    VertexToEdge,
    /// A pcurve to its edge's curve.
    PcurveToEdge,
    /// Two copies of one edge or vertex where the body touches itself, made one (row
    /// PF2257, [`Note::CopiesJoined`](crate::Note::CopiesJoined)).
    CopyToCopy,
}

impl GapKind {
    /// A word for the gap.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::EdgeToFace => "edge-to-face",
            Self::VertexToEdge => "vertex-to-edge",
            Self::PcurveToEdge => "pcurve-to-edge",
            Self::CopyToCopy => "copy-to-copy",
        }
    }
}

/// One accuracy raised to an enclosed gap: imported data whose certified gap exceeds its stated
/// uncertainty is valid input, so the entity's accuracy becomes the gap (09 §6, 04 rows 41 and
/// 42; research 74 R3). A raise is made once, to a proved value, and is recorded here; it is
/// not healing, and `scx-step` makes no other change to the file's geometry. SP2 fills
/// [`ImportReport::raised`]; SP1 only defines it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Raise {
    /// The STEP entity (edge, vertex or face) whose accuracy was raised.
    pub entity: u64,
    /// The gap it encloses.
    pub gap: GapKind,
    /// Its accuracy before, in millimetres.
    pub before: f64,
    /// Its accuracy after, in millimetres: the certified gap.
    pub after: f64,
}

/// Units the caller assumed for one representation because its context names none.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AssumedUnits {
    /// The representation (entity id); `None` for the file's unlisted topology, read in the
    /// file's one context ([`ImportedBody::representation`](crate::ImportedBody)).
    pub representation: Option<u64>,
    /// The units its bodies were read in.
    pub units: Units,
    /// Which of the two the file did not name, so the caller's were used.
    pub which: MissingUnits,
}

/// Why a body is not in [`Imported::bodies`](crate::Imported::bodies).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum SkipReason {
    /// A kind of body this crate does not read (none of the kinds `scx-p21` lists today; its
    /// `BodyKind` may list more).
    BodyKind(String),
    /// The body's entities are not what its kind needs (a solid whose shell is open, a face with no
    /// surface, a missing entity): the first fault, naming its instance.
    Malformed(Box<scx_p21::P21Error>),
}

/// A body the read dropped, and why.
#[derive(Clone, Debug, PartialEq)]
pub struct Skipped {
    /// The body (entity id).
    pub entity: u64,
    /// Why.
    pub why: SkipReason,
}

/// Something the caller should know that is not a failure.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ImportWarning {
    /// The file's schema is not fully known (an unknown AP242 edition, an unknown or missing
    /// schema). It is read as far as it goes.
    Protocol(Doubt),
    /// The file lists no body that this crate reads or skips, and holds none outside every
    /// representation.
    NoBodies,
    /// A context lists several different uncertainties; the largest was taken.
    SeveralUncertainties {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology ([`ImportedBody::representation`](crate::ImportedBody)).
        representation: Option<u64>,
    },
    /// A context's length unit names an SI prefix STEP does not define; it is read as no
    /// prefix (the pin's `units::length_unit_note`, #34933, which says so in its warnings).
    UnknownPrefix {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology.
        representation: Option<u64>,
        /// The length unit (entity id).
        unit: u64,
        /// The prefix as written, without its dots; `None` where it is not an enumeration.
        prefix: Option<String>,
        /// The millimetres per file unit lengths are read as.
        mm: f64,
    },
    /// A context names a length or plane angle unit whose size cannot be read, so the caller's
    /// assumed unit stands in ([`ImportReport::assumed`]): the bodies may have the wrong size
    /// (the pin's `units::length_unit_note` says so of a length unit).
    UnreadableUnit {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology.
        representation: Option<u64>,
        /// The unit (entity id).
        unit: u64,
        /// What it measures: a length or a plane angle.
        kind: UnitKind,
        /// The millimetres or radians per file unit that are assumed.
        size: f64,
    },
    /// A context names a length or plane angle unit whose size cannot be read beside one of the
    /// kind that reads: the one that reads is used, and this one is left out.
    IgnoredUnit {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology.
        representation: Option<u64>,
        /// The unit left out (entity id).
        unit: u64,
        /// What it measures: a length or a plane angle.
        kind: UnitKind,
        /// The millimetres or radians per file unit of the one used.
        size: f64,
    },
    /// A context states an uncertainty in a unit whose size cannot be read, so the uncertainty is
    /// not used: gaps in the bodies are held to the context's others, or to the document's
    /// resolution.
    IgnoredUncertainty {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology.
        representation: Option<u64>,
        /// The `UNCERTAINTY_MEASURE_WITH_UNIT` (entity id).
        measure: u64,
    },
    /// A record of the product structure (or a styled item) names an entity the file does not
    /// have, or one of the wrong kind, and is left out; the rest is read. A product definition
    /// without its product is kept, unnamed
    /// ([`ProductStructure::left_out`](scx_p21::product::ProductStructure::left_out)). The
    /// error names the record, then the fault within it.
    RecordLeftOut(Box<scx_p21::P21Error>),
    /// No top-level product reaches these through the assembly's usages: their parent is not
    /// in the file, or they are components of one another. Their structure is left out; their
    /// bodies are read, placed by no product (the pin's `products_no_root_reaches`).
    ProductsNotReached {
        /// The product definitions (entity ids), in id order; at least one.
        definitions: Vec<u64>,
        /// The first one's part name.
        name: String,
        /// Whether some of them are components of one another.
        looping: bool,
    },
    /// Part of the assembly was not walked and is left out, the rest read (the pin's kernel
    /// walk, which warns and goes on): a use of a part that cycles back to itself
    /// (`EntityCause::Cycle`) or nests past `MAX_ASSEMBLY_DEPTH` (`Limit::TooDeep`), on the
    /// part or the representation; or a walk past `MAX_VISITS` (`Limit::TooManyInstances`),
    /// after which nothing more is walked.
    AssemblyLeftOut(Box<scx_p21::P21Error>),
    /// A mapped item places nothing and is left out; its source shape is still read.
    MappedItemLeftOut {
        /// The `MAPPED_ITEM` (entity id).
        item: u64,
        /// Why.
        why: MappedFault,
    },
    /// The tree placed [`MAX_PLACED`](crate::MAX_PLACED) bodies; the rest are left out.
    BodiesLeftOut {
        /// The limit met.
        limit: usize,
    },
}

/// Why a mapped item places nothing ([`ImportWarning::MappedItemLeftOut`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum MappedFault {
    /// Its map, the representation mapped, the map's origin or its target cannot be read.
    Unread(Box<scx_p21::P21Error>),
    /// A frame of it has no direction, or its placement composed with those above it is not
    /// finite (the pin's "non-finite composed placement").
    NotFinite,
}

/// A unit's kind in words, and what its size is given in.
const fn named(kind: UnitKind) -> (&'static str, &'static str) {
    match kind {
        UnitKind::Angle => ("plane angle", "rad"),
        _ => ("length", "mm"),
    }
}

impl core::fmt::Display for ImportWarning {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Protocol(doubt) => write!(f, "{doubt}"),
            Self::NoBodies => f.write_str("the file lists no body"),
            Self::SeveralUncertainties {
                representation: Some(r),
            } => write!(
                f,
                "representation #{r}: its context states several uncertainties; the largest was taken"
            ),
            Self::SeveralUncertainties {
                representation: None,
            } => f.write_str(
                "the file's geometry context states several uncertainties; the largest was taken",
            ),
            Self::UnknownPrefix {
                representation,
                unit,
                prefix,
                mm,
            } => {
                if let Some(r) = representation {
                    write!(f, "representation #{r}: ")?;
                }
                let shown = prefix
                    .as_ref()
                    .map_or_else(|| "that is not a name".to_owned(), |p| format!(".{p}."));
                write!(
                    f,
                    "length unit #{unit} has the SI prefix {shown}, which STEP does not define, so it is read as no prefix ({mm} mm per unit)"
                )
            }
            Self::UnreadableUnit {
                representation,
                unit,
                kind,
                size,
            } => {
                if let Some(r) = representation {
                    write!(f, "representation #{r}: ")?;
                }
                let (what, of) = named(*kind);
                write!(
                    f,
                    "{what} unit #{unit} states no size that can be read, so {size} {of} per unit is assumed"
                )
            }
            Self::IgnoredUnit {
                representation,
                unit,
                kind,
                size,
            } => {
                if let Some(r) = representation {
                    write!(f, "representation #{r}: ")?;
                }
                let (what, of) = named(*kind);
                write!(
                    f,
                    "{what} unit #{unit} states no size that can be read and is ignored; another one the file names is used ({size} {of} per unit)"
                )
            }
            Self::IgnoredUncertainty {
                representation,
                measure,
            } => {
                if let Some(r) = representation {
                    write!(f, "representation #{r}: ")?;
                }
                write!(
                    f,
                    "uncertainty #{measure} is in a unit whose size cannot be read, so it is not used"
                )
            }
            Self::RecordLeftOut(e) => write!(f, "left out: {}", e.one_line()),
            Self::ProductsNotReached {
                definitions,
                name,
                looping,
            } => write!(
                f,
                "{} product definition(s) are not reachable from any top-level product{} (first #{}, \"{name}\"): their assembly structure is left out and their solids come in without it",
                definitions.len(),
                if *looping {
                    ", and some of them are components of one another"
                } else {
                    ""
                },
                definitions.first().copied().unwrap_or_default(),
            ),
            Self::AssemblyLeftOut(e) => {
                write!(f, "assembly: some components were left out: {e}")
            }
            Self::MappedItemLeftOut {
                item,
                why: MappedFault::Unread(e),
            } => write!(f, "mapped item #{item}: left out: {e}"),
            Self::MappedItemLeftOut {
                item,
                why: MappedFault::NotFinite,
            } => write!(
                f,
                "mapped item #{item}: left out: its placement is not finite"
            ),
            Self::BodiesLeftOut { limit } => {
                write!(f, "more than {limit} bodies: the rest are left out")
            }
        }
    }
}

/// The report of a read.
#[derive(Clone, Debug, PartialEq)]
pub struct ImportReport {
    /// The protocol the file declares, and any doubt about it.
    pub declared: Declared,
    /// Warnings, in the order of representation ids.
    pub warnings: Vec<ImportWarning>,
    /// Units assumed where a context names none, by representation id.
    pub assumed: Vec<AssumedUnits>,
    /// Accuracy raises to enclosed gaps, in entity order. Empty until SP2 measures gaps; a
    /// round trip of our own writer's file must leave it empty (research 74 §10).
    pub raised: Vec<Raise>,
}
