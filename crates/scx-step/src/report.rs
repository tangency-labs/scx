// Written for solidcorex.
//! What a read says besides the bodies: the protocol, the units it was told to assume, the
//! bodies it skipped, and (from SP2) the accuracy raises it made to enclosed gaps.

use scx_p21::EndsEarly;
use scx_p21::protocol::{Declared, Doubt};
use scx_p21::units::{UndefinedPrefix, UnitKind, Units};

use crate::units::MissingUnits;

/// The most letters of an entity name the text of a warning shows: every name of AP242 is shorter
/// (the longest has 85), and a file may hold one of any length.
const MAX_NAME_SHOWN: usize = 100;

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
    /// The units its bodies and meshes were read in, or placed in where another representation
    /// lists them first, and its mapped items and the origins of the maps of it placed in.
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
    /// The body, or the set of curves (entity id).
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
    /// The file declares AP242 Edition 1 but uses a local spline surface.
    LocalSplineInFirstEdition {
        /// The first face with such a surface.
        face: u64,
        /// The locally refined surface that its surface is, or is made from.
        surface: u64,
    },
    /// The file declares AP242 Edition 1 but has a locally refined curve.
    LocalCurveInFirstEdition {
        /// The first in the file.
        curve: u64,
    },
    /// The file lists no body of a part that this crate reads or skips, and holds none outside
    /// every representation. It may have layers' ([`Imported::layers`](crate::Imported::layers))
    /// and construction geometry ([`Imported::construction`](crate::Imported::construction)).
    NoBodies,
    /// The file lists no body that this crate reads or skips, only tessellated geometry or point
    /// clouds ([`Import::meshes`](crate::Import::meshes)).
    OnlyMeshes {
        /// How many ([`Imported::meshes`](crate::Imported::meshes)).
        meshes: usize,
    },
    /// The file gives a part in shapes that it marks alternatives, with bodies of their own. Where
    /// the part has components it can have no other shape. They are placed in [`ProductTree::alternatives`](crate::ProductTree::alternatives),
    /// not among the bodies of the main shapes.
    AlternativeBodies {
        /// How many are placed there.
        placed: usize,
    },
    /// A context lists several different uncertainties; the largest was taken.
    SeveralUncertainties {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology ([`ImportedBody::representation`](crate::ImportedBody)).
        representation: Option<u64>,
    },
    /// A context's length or plane angle unit, or the unit it is a conversion of, has an SI prefix
    /// STEP does not define; the bodies are read as if it had none, so they may have the wrong size
    /// (the pin's `units::length_unit_note`, #34933, says so of a length unit's own prefix). No
    /// figure the file states in such a unit is read, but for an uncertainty in the very unit the
    /// bodies are read in, which is in the same size as they are.
    UnknownPrefix {
        /// The representation (entity id) whose context it is; `None` for the file's unlisted
        /// topology.
        representation: Option<u64>,
        /// The unit, the prefix and the size it is read as.
        undefined: UndefinedPrefix,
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
    /// The file has laminate tables, whose plies, cores and stock materials are products used as
    /// an assembly's are. They are layers of a part, not parts: they are not in
    /// [`Imported::products`](crate::Imported::products), and their bodies are in
    /// [`Imported::layers`](crate::Imported::layers), not in
    /// [`Imported::bodies`](crate::Imported::bodies). [`composite::read`](crate::composite::read)
    /// has the layers. Those of a table it only lists (under an old name, or a smeared material)
    /// are parts still, and not named here.
    PliesNotParts {
        /// The tables (entity ids), those that are a fault among them.
        tables: Vec<u64>,
        /// The `PRODUCT_DEFINITION`s left out of the assembly (entity ids).
        definitions: Vec<u64>,
        /// The bodies that only layers list (entity ids), in the order they are listed.
        bodies: Vec<u64>,
    },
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
    /// These usages are for another amount of their part than one piece ("four screws here", half
    /// a kilogram of glue), or for one that cannot be read. The file gives each one place, so the
    /// tree has the part there once: where the others are it does not say.
    /// [`Use::quantity`](crate::Use::quantity) has the amount.
    OtherAmounts {
        /// The usages (entity ids), in id order; at least one.
        usages: Vec<u64>,
    },
    /// These records name one placement of a part several levels down
    /// (`SPECIFIED_HIGHER_USAGE_OCCURRENCE`) and give it a place of its own. The part stands where
    /// the usages on the way to it put it; whether that is the same place is not compared. Where
    /// they put it nowhere, the record's own place is used and it is not named here.
    OwnPlacesNotUsed {
        /// The records (entity ids), in id order; at least one.
        usages: Vec<u64>,
    },
    /// Several `SPECIFIED_HIGHER_USAGE_OCCURRENCE`s name one placement of a part, where only one
    /// may (ISO 10303-44, `UR1`). Where a place of theirs is needed and they do not give the same,
    /// none is used.
    PlacementNamedTwice {
        /// All such records (entity ids), in id order; at least two.
        usages: Vec<u64>,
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
    /// The file has no end and only its whole records were read, as the caller asked
    /// ([`scx_p21::ParseOptions::cut_off`]): bodies, placements and units may be missing that
    /// nothing read names. Always the first warning.
    EndsEarly(EndsEarly),
    /// The references to external files, or their text, pass a limit of [`crate::external`];
    /// the rest are left out of [`Part::external_files`](crate::Part).
    ExternalFilesLeftOut {
        /// The most references followed.
        limit: usize,
    },
    /// The tree placed [`MAX_PLACED`](crate::MAX_PLACED) bodies; the rest are left out.
    BodiesLeftOut {
        /// The limit met.
        limit: usize,
    },
    /// A part's own representation names no length unit, and the other representations of the
    /// part name two different ones: the size of its numbers is not known, and the bodies it
    /// lists are not placed by it ([`Unplaced::Units`](crate::Unplaced::Units)).
    LengthUnitsDiffer {
        /// The representation without a length unit (entity id).
        representation: u64,
        /// The bodies it does not place (entity ids, ascending).
        bodies: Vec<u64>,
        /// Two representations (entity ids) that name different length units, with the
        /// millimetres of each.
        named: [(u64, f64); 2],
    },
    /// Construction geometry has solids or surface models, or copies of a part's: they were bodies
    /// of the file once, and are none now ([`Imported::construction`](crate::Imported::construction),
    /// [`ProductTree::placed_construction`](crate::ProductTree::placed_construction)).
    ConstructionBodies {
        /// How many; at least one.
        bodies: usize,
    },
    /// A `SHELL_BASED_SURFACE_MODEL` lists open shells beside several it calls closed, or closed
    /// ones that touch along edges they share, so each shell is a body of its own. The bodies may
    /// hold the same space twice: one may lie in another, or cross it. Once for each such model.
    ///
    /// Beside open shells nothing is looked at, neither whether one of the closed ones lies in
    /// another nor whether it is that one's hollow, whichever way their faces point. Among closed
    /// shells that touch, one that lies in another and is written the other way round is looked
    /// for: it is that one's hollow, and the two are kept as one body
    /// ([`build_bodies`](crate::build_bodies)). One that faces the same way is not told of.
    ///
    /// The shapes of composite layers that [`composite::read`](crate::composite::read) gives have
    /// no such warning of their own.
    ClosedShellsApart {
        /// The model (entity id).
        model: u64,
        /// How many closed shells it lists; at least two.
        shells: usize,
    },
    /// A shell of a model that [`ClosedShellsApart`](Self::ClosedShellsApart) names could not be
    /// made a body and is left out. The model's other shells are read without it, so what it says
    /// of them is lost: one of them may be its hollow, and is then a solid here. Why it was left out
    /// is in [`Import::unbuilt`](crate::Import::unbuilt) (or that of the layers or the
    /// construction), under the model.
    ShellLeftOut {
        /// The model (entity id).
        model: u64,
        /// The shell (entity id).
        shell: u64,
    },
    /// A hollow of a solid touches the wall it lies in: it is kept as the file has it, but it is open
    /// to the outside there and the wall has no thickness
    /// ([`Note::HollowOnWall`](crate::Note::HollowOnWall)). Once for each such hollow of a body whose
    /// faces were sewn; one that closed as the file wrote it isn't asked.
    HollowOnWall {
        /// The body (entity id).
        body: u64,
        /// The hollow's face that touches (entity id), where it is known.
        face: Option<u64>,
        /// The wall's face there (entity id), where it is known.
        wall: Option<u64>,
    },
    /// The parts have more construction geometry than
    /// [`MAX_CONSTRUCTION`](crate::MAX_CONSTRUCTION) items; the rest are left out.
    ConstructionLeftOut {
        /// The limit met.
        limit: usize,
    },
    /// The parts have more than [`MAX_CURVE_SETS`](crate::curves::MAX_CURVE_SETS) sets of curves
    /// beside their bodies; the rest are left out.
    CurveSetsLeftOut {
        /// The limit met.
        limit: usize,
    },
    /// The sets of curves hold more than [`MAX_CURVES`](crate::curves::MAX_CURVES) curves and
    /// points; the rest are left out.
    CurvesLeftOut {
        /// The limit met.
        limit: usize,
    },
    /// The file holds content no reader of this crate takes, given once for every kind of
    /// content ([`MAX_UNUSED`](crate::MAX_UNUSED) at most). Records that belong to another one
    /// given, or only serve what was read (points, units, links), are not counted.
    /// Nor is what has a reader of its own, which the import does not call: [`crate::attributes`],
    /// [`crate::material`], [`crate::pmi`] and [`crate::validation`].
    /// Drawn annotations and saved views are given too: [`callouts::read`](crate::callouts::read)
    /// and [`views::read`](crate::views::read) read them for a caller who asks.
    Unused {
        /// What it is, in words (`drawn annotations`, `curves`), or the entity name of a kind
        /// this crate has no word for, in full: the text of the warning shortens a very long one.
        what: String,
        /// How many there are; at least one.
        count: usize,
        /// The first one (entity id).
        first: u64,
    },
    /// The file holds more kinds of unused content than are given
    /// ([`Unused`](Self::Unused)): the totals of all of them.
    UnusedInAll {
        /// The kinds of content, those given included.
        groups: usize,
        /// Their records.
        records: usize,
    },
    /// The tree placed [`MAX_PLACED_MESHES`](crate::tessellated::MAX_PLACED_MESHES) meshes;
    /// the rest are left out. The bodies are placed all the same.
    MeshesLeftOut {
        /// The limit met.
        limit: usize,
    },
    /// The file lists tessellated faces or other items beside so many solids, shells, wires and
    /// sets that not all were looked through
    /// ([`MAX_LOOK_UPS`](crate::tessellated::MAX_LOOK_UPS)). Nothing is left out for it, but an
    /// item can be a mesh of its own beside the one that has it.
    FacesNotCompared {
        /// The limit met.
        limit: usize,
    },
    /// The file relates so many representations as the same shapes, in loops through one another,
    /// that not every search through them was finished. Nothing is left out for it. But a body or
    /// mapped item that a copied shape lists in several length units can be placed by another
    /// listing than the first, so at another size.
    ListingsNotCompared {
        /// The limit met: relationships looked at.
        limit: usize,
    },
    /// As [`ListingsNotCompared`](Self::ListingsNotCompared), for meshes. One that a copied shape
    /// lists in several length units is placed once for each, and once for those that are one but
    /// for rounding. Where three or more are so close that the first and the last are just two, how
    /// often it is placed goes by the order of the listings, which was not found: a placement of
    /// nearly the same size as one that is there can be missing, or be there beside it.
    MeshUnitsNotCompared {
        /// The limit met: relationships looked at.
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
            Self::LocalSplineInFirstEdition { face, surface } => write!(
                f,
                "face #{face} uses locally refined surface #{surface}, absent from AP242 Edition 1"
            ),
            Self::LocalCurveInFirstEdition { curve } => write!(
                f,
                "the file has the locally refined curve #{curve}, absent from AP242 Edition 1"
            ),
            Self::NoBodies => f.write_str("the file lists no body"),
            Self::OnlyMeshes { meshes } => {
                write!(
                    f,
                    "the file lists no body, only tessellated geometry or point clouds ({meshes})"
                )
            }
            Self::AlternativeBodies { placed } => write!(
                f,
                "bodies of alternative shapes of parts are kept apart from the main shapes \
                 ({placed} placed)"
            ),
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
                undefined: u,
            } => {
                if let Some(r) = representation {
                    write!(f, "representation #{r}: ")?;
                }
                let shown = (u.prefix.as_ref())
                    .map_or_else(|| "that is not a name".to_owned(), |p| format!(".{p}."));
                let (kind, unit) = named(u.kind);
                write!(f, "{kind} unit #{} ", u.unit)?;
                if u.si != u.unit {
                    write!(f, "is a conversion of #{}, which ", u.si)?;
                }
                write!(
                    f,
                    "has the SI prefix {shown}, which STEP does not define, so it is read as no prefix ({} {unit} per unit)",
                    u.size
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
            Self::PliesNotParts {
                tables,
                definitions,
                bodies,
            } => write!(
                f,
                "{} laminate table(s): {} plies, cores and materials and {} bodies of theirs are layers, not parts of the assembly",
                tables.len(),
                definitions.len(),
                bodies.len(),
            ),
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
            Self::OtherAmounts { usages } => write!(
                f,
                "{} usage(s) are for another amount of their part than one piece, or one that cannot be read (first #{}): the part is placed once for each",
                usages.len(),
                usages.first().copied().unwrap_or_default(),
            ),
            Self::OwnPlacesNotUsed { usages } => write!(
                f,
                "{} record(s) give one placement of a part several levels down a place of its own (first #{}): it is placed by its assemblies instead",
                usages.len(),
                usages.first().copied().unwrap_or_default(),
            ),
            Self::PlacementNamedTwice { usages } => write!(
                f,
                "{} records name a placement several levels down that another of them names too (first #{}): where they give it different places, none is used",
                usages.len(),
                usages.first().copied().unwrap_or_default(),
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
            Self::EndsEarly(early) => early.fmt(f),
            Self::ExternalFilesLeftOut { limit } => write!(
                f,
                "more than {limit} references to external files, or too much text in them: the rest are left out"
            ),
            Self::BodiesLeftOut { limit } => {
                write!(f, "more than {limit} bodies: the rest are left out")
            }
            Self::LengthUnitsDiffer {
                representation,
                bodies,
                named: [(first, one), (second, other)],
            } => {
                let count = bodies.len();
                write!(
                    f,
                    "representation #{representation} names no length unit, and those of the same part name two: #{first} has {one} mm, #{second} has {other} mm. {count} solid(s) or surface model(s) it lists are not placed"
                )?;
                if let Some(body) = bodies.first() {
                    write!(f, ", the first is #{body}")?;
                }
                Ok(())
            }
            Self::ConstructionBodies { bodies } => write!(
                f,
                "{bodies} solid(s) or surface model(s) are in construction geometry, and not among the parts' bodies there"
            ),
            Self::ClosedShellsApart { model, shells } => write!(
                f,
                "surface model #{model} has open shells too, or closed ones that share edges, so its {shells} closed shells are bodies of their own and may hold the same space twice: one that lies in another is not named"
            ),
            Self::ShellLeftOut { model, shell } => write!(
                f,
                "shell #{shell} of surface model #{model} could not be read as a body and is left out; the model's other shells are read without it, and one of them may be its hollow"
            ),
            Self::HollowOnWall { body, face, wall } => {
                write!(f, "a hollow of solid #{body} touches the wall it lies in")?;
                if let (Some(face), Some(wall)) = (face, wall) {
                    write!(f, " (face #{face} on face #{wall})")?;
                }
                write!(
                    f,
                    ": it is kept, but it is open to the outside there and the wall has no thickness"
                )
            }
            Self::ConstructionLeftOut { limit } => write!(
                f,
                "more than {limit} items of construction geometry: the rest are left out"
            ),
            Self::CurveSetsLeftOut { limit } => {
                write!(f, "more than {limit} sets of curves: the rest are left out")
            }
            Self::CurvesLeftOut { limit } => {
                write!(
                    f,
                    "more than {limit} curves and points: the rest are left out"
                )
            }
            Self::Unused { what, count, first } => {
                f.write_str("not used: ")?;
                match what.char_indices().nth(MAX_NAME_SHOWN) {
                    Some((cut, _)) => {
                        let (shown, all) = (what.get(..cut).unwrap_or(""), what.chars().count());
                        write!(f, "{shown}... (a name of {all} letters)")?;
                    }
                    None => f.write_str(what)?,
                }
                write!(f, ", {count} record(s), first #{first}")
            }
            Self::UnusedInAll { groups, records } => write!(
                f,
                "not used in all: {groups} kinds of content, {records} record(s)"
            ),
            Self::MeshesLeftOut { limit } => {
                write!(f, "more than {limit} meshes: the rest are left out")
            }
            Self::FacesNotCompared { limit } => write!(
                f,
                "more than {limit} look-ups for the solids tessellated faces belong to: some may \
                 be listed twice"
            ),
            Self::ListingsNotCompared { limit } => write!(
                f,
                "more than {limit} relationships between representations of the same shapes: a body \
                 that copies of a shape list in several units may be placed at the size of another"
            ),
            Self::MeshUnitsNotCompared { limit } => write!(
                f,
                "more than {limit} relationships between representations of the same shapes: a mesh \
                 that copies of a shape list in several units of nearly the same length may be \
                 placed once for two of them, or for each"
            ),
        }
    }
}

/// The report of a read.
#[derive(Clone, Debug, PartialEq)]
pub struct ImportReport {
    /// The protocol the file declares, and any doubt about it.
    pub declared: Declared,
    /// Warnings, in the order of representation ids; what the file holds unused comes last.
    pub warnings: Vec<ImportWarning>,
    /// Units assumed where a context names none, by representation id.
    pub assumed: Vec<AssumedUnits>,
    /// Accuracy raises to enclosed gaps, in entity order. Empty until SP2 measures gaps; a
    /// round trip of our own writer's file must leave it empty (research 74 §10).
    pub raised: Vec<Raise>,
}
