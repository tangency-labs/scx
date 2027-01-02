// Written for solidcorex. Apache-2.0.
//! Why a document cannot be written. Every cause has a kind and a stable name.

use core::fmt;

use scx_brep::{Entity, FaceId};
use scx_mass::MassError;
use scx_num::error::{ErrorKind, chain};
use scx_p21::P21Error;
use scx_p21::protocol::Ap242Edition;

use super::attributes::AttributePlace;

use super::ids::Target;

use super::cubic::CubicCause;
use super::drawn::{DrawnCause, Piece};
use super::mesh::MeshCause;
use super::nets::{NetPlace, NewItem, Unnamed};
use super::scan::ScanCause;
use crate::composite::UnreadKind;
use crate::pmi::{Contradiction, Item, On, Record, ToleranceKind, Unit};

/// A curve or surface kind that has no form in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unwritable {
    /// A curve kind the writer has no ISO 10303-42 form for.
    Curve,
    /// A surface kind the writer has no ISO 10303-42 form for: a procedural surface (a
    /// revolution or an extrusion) is written only when its exact net is asked for, which is
    /// not built yet.
    Surface,
}

/// What is wrong with one body.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum BodyCause {
    /// A face's surface or an edge's curve has no form in the file.
    Unwritable {
        /// The face or edge.
        at: Entity,
        /// What is missing.
        what: Unwritable,
    },
    /// A shell holds wire edges or lone vertices; STEP's solids and surface models have none.
    WireOrVertex {
        /// The shell.
        at: Entity,
    },
    /// A region has no shell that bounds it from outside, or has two; or the closed surface a
    /// face lies in has no side there known to be its outside.
    NoOuterShell {
        /// The region, or the face.
        at: Entity,
    },
    /// A face that no solid, sheet or closed surface holds, so the file would be without it:
    /// the region outside the body is stated solid.
    FaceLeftOut {
        /// The face.
        at: Entity,
    },
    /// A number that is not finite (a coordinate, a weight, a knot) has no form in a file.
    NotFinite,
    /// The shells of a solid region could not be told apart (the certified volume sign).
    Sign(MassError),
    /// A face colour names a face the body does not have (the pin's `ExportError::Face`).
    NotItsFace {
        /// The face named.
        at: Entity,
    },
    /// The body's material has a density that is not a finite number above 0 (the pin's
    /// `ExportError::Material`).
    Density,
}

/// Why a tolerance frame went out without its filtration specification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FilterLoss {
    /// A filter was removed, or its source records were not supplied.
    Missing,
    /// An unsupported type, an empty parameter list or an unread measure.
    Unread,
    /// A reader limit left the list incomplete.
    Truncated,
    /// No edition before the fourth has the words for a type of filter.
    Edition,
}

/// Why a part's semantic PMI does not write ([`crate::pmi`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PmiCause {
    /// An item the write did not write: a body the part does not have, an entity of the
    /// body no shell uses, or a place past the end of the part's construction geometry or curves.
    NotWritten {
        /// The item.
        item: On,
    },
    /// A centre of a face that is not a cylinder, so it has no axis.
    NotACylinder {
        /// The face.
        item: On,
    },
    /// A centre among other items: a feature has centres alone or none.
    CentreNotAlone,
    /// A feature with no item.
    NoItems,
    /// Datum letters that are empty or a datum's already.
    Letters {
        /// The letters.
        letters: String,
    },
    /// A datum reference to letters no datum of the part has.
    UnknownDatum {
        /// The letters.
        letters: String,
    },
    /// Faces that have no one centre: they are neither cylinders about one axis nor two parallel
    /// planes apart, each of one face or more. Or they are not two faces or more, each once.
    NoCentre {
        /// The centre.
        item: On,
    },
    /// A tolerance, or one of its datum references, that says two things that exclude each other.
    Contradiction(Contradiction),
    /// A tolerance modifier that AP242's rules do not have on such a feature or beside another of
    /// the tolerance's (`geometric_tolerance_with_modifiers`): the derived feature (Ⓐ) of several
    /// centres or of the whole part, two of `EACH_RADIAL_ELEMENT`, `EACH_ELEMENT` and
    /// `INDIVIDUALLY`, or one of the last two on fewer than two items. In a file of edition 4,
    /// also where another record takes it there, Ⓐ on anything but a centre and
    /// `EACH_RADIAL_ELEMENT` on one item too.
    ModifierRule {
        /// The modifier's word.
        word: String,
    },
    /// A modifier of the tolerance or of a datum reference by a word that no edition of AP242
    /// has. The tolerance is written without it ([`Omitted::Modifier`](crate::write::Omitted)), or
    /// the file refused.
    UnknownModifier {
        /// The modifier's word.
        word: String,
    },
    /// The frame would lose its filtration specification.
    Filter {
        /// The top frame or which of its lower frames.
        frame: crate::nets::PmiEntity,
        /// Why the specification cannot be written.
        reason: FilterLoss,
    },
    /// A filter on a tolerance whose modifiers do not say what is measured from or which height
    /// is (`gps_filter` WR1). It is written all the same
    /// ([`Omitted::Rule`](super::Omitted::Rule)).
    FilterRule {
        /// The top frame or which of its lower frames.
        frame: crate::nets::PmiEntity,
    },
    /// More definitions of a tolerance's zone (projections, runouts and that it is not uniform,
    /// together), or more planes it lies by, than the reader takes of one zone: 64 of each.
    TooManyZoneDefinitions {
        /// How many the tolerance has.
        count: usize,
    },
    /// More than three datum references.
    TooManyDatums,
    /// A kind with datum references given none.
    NeedsDatum,
    /// A form tolerance given datum references.
    TakesNoDatum,
    /// A length (a value or a zone) that is not positive and finite, mm.
    NotALength {
        /// The value.
        value: f64,
    },
    /// An angle not between 0 and a full turn, radians.
    NotAnAngle {
        /// The value.
        value: f64,
    },
    /// Deviations that are not finite or whose upper is below their lower.
    Deviations {
        /// The upper deviation.
        upper: f64,
        /// The lower deviation.
        lower: f64,
    },
    /// A basic (theoretical) dimension given a tolerance.
    TheoreticalToleranced,
    /// An ISO 286 class on an angle.
    FitOnAngle,
    /// Letters and grade that are not an ISO 286 class.
    NotAFit {
        /// The class as given.
        class: String,
    },
    /// A pattern of fewer than two features.
    PatternTooSmall,
    /// A datum on a dimension that is not a size of one feature.
    DatumNotOnASize,
    /// A compartment with no datum, a repeated datum or a modifier of its own on a single datum.
    Compartment,
    /// A datum target with no number, or a number the datum already has.
    TargetId {
        /// The datum's letters.
        datum: String,
        /// The number as given.
        id: String,
    },
    /// A movable direction of a datum target that is not finite or has no length.
    TargetMovable,
    /// An `area` or `curve` datum target: its geometry is supplemental, which is not written
    /// (RP 4.1 §6.6.2).
    TargetGeometry,
    /// A datum target whose area or length is past the largest number, so that its validation
    /// property (RP 4.1 §10.1.2) has no form. Not where no such properties are written.
    TargetExtent,
    /// The edition of AP242 asked for does not hold the record
    /// ([`EditionChoice::Named`](crate::write::EditionChoice::Named)).
    Edition {
        /// The first edition that does.
        first: Ap242Edition,
    },
    /// The edition of AP242 asked for does not take the validation properties of the record (RP
    /// 4.1 §10.1.2), though it holds the record.
    CheckEdition {
        /// The first edition that does.
        first: Ap242Edition,
    },
    /// A reference to a datum whose own record was left out: to no datum, or to another, it
    /// would be a different requirement.
    DatumLeftOut {
        /// The letters.
        letters: String,
    },
    /// A frame's reference to a datum one of whose datum targets was left out: the targets
    /// left establish another datum.
    DatumTargetLeftOut {
        /// The datum's letters.
        letters: String,
    },
    /// A datum, or a size that establishes one, all of whose datum targets were left out:
    /// without them the file would say that the whole feature is the datum.
    NoTargetLeft {
        /// The datum's letters.
        letters: String,
    },
    /// A dimension without a nominal value, which RP 4.1 §5.2.1 asks for.
    NoValue,
    /// Limits written as values that are not finite or not in order, or none of them.
    Range {
        /// The lower limit.
        lower: Option<f64>,
        /// The upper limit.
        upper: Option<f64>,
    },
    /// A path of an angle: only a length is measured along one.
    PathOfAnAngle,
    /// A dimension between components of an assembly ([`Placements`](crate::pmi::Placements)), which
    /// is read and not written.
    Placements,
    /// A number format of a deviation the dimension does not have, one in a unit of another
    /// kind, or the two deviations' in two units.
    Format,
    /// A dimension modifier without words, given twice, with words that name something else, or
    /// with more than 200 bytes of them, which the reader does not keep.
    DimensionModifier {
        /// Its words.
        words: String,
    },
    /// A number that the unit of its format does not hold: written in it, it would be zero or past
    /// the largest number, or two limits or deviations would no longer read back in their order.
    ValueInUnit {
        /// The number, in mm or radians; of two out of order, one with a unit.
        value: f64,
        /// The unit.
        unit: Unit,
    },
    /// More modifiers than the reader takes of one dimension: 64, its qualifier counted as one.
    /// The dimension is written without the last ones
    /// ([`Omitted::Modifier`](crate::write::Omitted)), or the file refused.
    TooManyModifiers {
        /// The first that is not written.
        word: String,
    },
    /// A text note with no text.
    NoteText,
    /// A text note on a record the part does not have, on another note or on a general tolerance,
    /// which is a property as a note is.
    NoteRecord,
    /// A text note on a record that was left out.
    RecordLeftOut,
    /// No public mapping for writing surface texture or hardness.
    SurfaceMapping,
    /// A general tolerance with no standard, class or value.
    GeneralEmpty,
    /// A value of a general tolerance whose sizes or deviations are not finite and in order, or
    /// that has no deviations where they are needed.
    GeneralCell,
    /// A tolerance of the whole part given items.
    OverallItems,
    /// A frame of a tolerance of the faces without one ([`Pmi::unspecified`](crate::pmi::Pmi))
    /// that has no items and is of another type than the frame above it. Other faces have a
    /// tolerance of that type: list the faces the frame is on, or give a tolerance of its own.
    GroupKind {
        /// The type of the frame above.
        above: ToleranceKind,
        /// The type of the frame without items.
        lower: ToleranceKind,
    },
    /// A value of a general tolerance for a number of decimal places. The practice has such a
    /// value (RP 4.1 §4.1), but AP242's schema asks for significant digits or a range of sizes
    /// (`default_tolerance_table_cell`, WR3), and for deviations (WR4).
    GeneralPlaces {
        /// Whether every such value has deviations, so that only the first rule is not kept.
        deviations: bool,
    },
}

impl PmiCause {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotWritten { .. } => "step_pmi_not_written",
            Self::NotACylinder { .. } => "step_pmi_not_a_cylinder",
            Self::CentreNotAlone => "step_pmi_centre_not_alone",
            Self::NoItems => "step_pmi_no_items",
            Self::Letters { .. } => "step_pmi_letters",
            Self::UnknownDatum { .. } => "step_pmi_unknown_datum",
            Self::NoCentre { .. } => "step_pmi_no_centre",
            Self::Contradiction(c) => c.name(),
            Self::ModifierRule { .. } => "step_pmi_modifier_rule",
            Self::UnknownModifier { .. } => "step_pmi_unknown_modifier",
            Self::Filter { .. } => "step_pmi_filter",
            Self::FilterRule { .. } => "step_pmi_filter_rule",
            Self::TooManyZoneDefinitions { .. } => "step_pmi_too_many_zone_definitions",
            Self::TooManyDatums => "step_pmi_too_many_datums",
            Self::NeedsDatum => "step_pmi_needs_datum",
            Self::TakesNoDatum => "step_pmi_takes_no_datum",
            Self::NotALength { .. } => "step_pmi_not_a_length",
            Self::NotAnAngle { .. } => "step_pmi_not_an_angle",
            Self::Deviations { .. } => "step_pmi_deviations",
            Self::TheoreticalToleranced => "step_pmi_theoretical_toleranced",
            Self::FitOnAngle => "step_pmi_fit_on_angle",
            Self::NotAFit { .. } => "step_pmi_not_a_fit",
            Self::PatternTooSmall => "step_pmi_pattern_too_small",
            Self::DatumNotOnASize => "step_pmi_datum_not_on_a_size",
            Self::Compartment => "step_pmi_compartment",
            Self::TargetId { .. } => "step_pmi_target_id",
            Self::TargetMovable => "step_pmi_target_movable",
            Self::TargetGeometry => "step_pmi_target_geometry",
            Self::TargetExtent => "step_pmi_target_extent",
            Self::Edition { .. } => "step_pmi_edition",
            Self::CheckEdition { .. } => "step_pmi_check_edition",
            Self::DatumLeftOut { .. } => "step_pmi_datum_left_out",
            Self::DatumTargetLeftOut { .. } => "step_pmi_datum_target_left_out",
            Self::NoTargetLeft { .. } => "step_pmi_no_target_left",
            Self::NoValue => "step_pmi_no_value",
            Self::Range { .. } => "step_pmi_range",
            Self::PathOfAnAngle => "step_pmi_path_of_an_angle",
            Self::Placements => "step_pmi_placements",
            Self::Format => "step_pmi_format",
            Self::DimensionModifier { .. } => "step_pmi_dimension_modifier",
            Self::ValueInUnit { .. } => "step_pmi_value_in_unit",
            Self::TooManyModifiers { .. } => "step_pmi_too_many_modifiers",
            Self::NoteText => "step_pmi_note_text",
            Self::NoteRecord => "step_pmi_note_record",
            Self::RecordLeftOut => "step_pmi_record_left_out",
            Self::SurfaceMapping => "step_pmi_surface_mapping",
            Self::GeneralEmpty => "step_pmi_general_empty",
            Self::GeneralCell => "step_pmi_general_cell",
            Self::OverallItems => "step_pmi_overall_items",
            Self::GroupKind { .. } => "step_pmi_group_kind",
            Self::GeneralPlaces { .. } => "step_pmi_general_places",
        }
    }
}

/// A PMI item in words: its kind and the body it is of, or its place in the part's list.
struct Words<'a>(&'a On);

impl fmt::Display for Words<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let kind = match self.0.item {
            Item::Face(_) => "a face",
            Item::Edge(_) => "an edge",
            Item::Vertex(_) => "a vertex",
            Item::Centre(_) => "the centre of a face",
            Item::CentreOf(_) => "the centre of several faces",
            Item::Construction(k) => return write!(f, "construction item {k}"),
            Item::Curves(k) => return write!(f, "curve set {k}"),
            Item::Curve { set, curve } => return write!(f, "curve {curve} of curve set {set}"),
        };
        write!(f, "{kind} of body {}", self.0.body)
    }
}

impl fmt::Display for PmiCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotWritten { item } => {
                write!(f, "{} was not written", Words(item))
            }
            Self::NotACylinder { item } => write!(
                f,
                "{} is not a cylinder, so it has no centre",
                Words(item)
            ),
            Self::CentreNotAlone => {
                f.write_str("a centre is in one feature with something that is none")
            }
            Self::NoItems => f.write_str("a feature names no face, edge or vertex"),
            Self::Letters { letters } => write!(f, "datum `{letters}` is empty or repeated"),
            Self::UnknownDatum { letters } => write!(f, "no datum `{letters}` is written"),
            Self::NoCentre { item } => write!(
                f,
                "{} is no axis and no middle plane of two faces or more",
                Words(item)
            ),
            Self::Contradiction(c) => c.fmt(f),
            Self::ModifierRule { word } => write!(
                f,
                "the modifier {word} does not go with its feature or the other modifiers"
            ),
            Self::UnknownModifier { word } => {
                write!(f, "no edition of AP242 has the modifier {word}")
            }
            Self::Filter { frame, reason } => {
                if let crate::nets::PmiEntity::Lower(n) = frame {
                    write!(f, "lower frame {n}: ")?;
                }
                f.write_str(match reason {
                    FilterLoss::Missing => "its filter was not supplied",
                    FilterLoss::Unread => "its filter has an unread type or measure",
                    FilterLoss::Truncated => "its filter list was truncated",
                    FilterLoss::Edition => "its filter needs edition 4 of AP242",
                })
            }
            Self::FilterRule { frame } => {
                if let crate::nets::PmiEntity::Lower(n) = frame {
                    write!(f, "lower frame {n}: ")?;
                }
                f.write_str(
                    "a filter beside modifiers needs one for its reference feature or its height",
                )
            }
            Self::TooManyZoneDefinitions { count } => write!(
                f,
                "{count} projections and runouts of one zone, or planes it lies by, are more than 64"
            ),
            Self::TooManyDatums => f.write_str("more than three datums"),
            Self::NeedsDatum => f.write_str("its kind needs a datum"),
            Self::TakesNoDatum => f.write_str("its kind takes no datum"),
            Self::NotALength { value } => write!(f, "{value} is not a positive length"),
            Self::NotAnAngle { value } => {
                write!(f, "{value} rad is not an angle between 0 and a full turn")
            }
            Self::Deviations { upper, lower } => {
                write!(
                    f,
                    "+{upper} / {lower} are not an upper and a lower deviation"
                )
            }
            Self::TheoreticalToleranced => f.write_str("a basic dimension has no tolerance"),
            Self::FitOnAngle => f.write_str("an ISO 286 class is for a length"),
            Self::NotAFit { class } => write!(f, "`{class}` is not an ISO 286 class"),
            Self::PatternTooSmall => f.write_str("a pattern needs two features or more"),
            Self::DatumNotOnASize => f.write_str("only a size's feature establishes a datum"),
            Self::Compartment => f.write_str("a compartment needs distinct datums and only a common datum takes separate modifiers"),
            Self::TargetId { datum, id } => write!(
                f,
                "datum target `{id}` of datum `{datum}` is empty or already written"
            ),
            Self::TargetMovable => {
                f.write_str("a movable direction needs finite ratios, not all 0")
            }
            Self::TargetGeometry => {
                f.write_str("an area or curve datum target names geometry that is not written")
            }
            Self::TargetExtent => {
                f.write_str("the area or length of a datum target is not a finite number")
            }
            Self::Edition { first } => {
                write!(f, "it needs edition {} of AP242", first.number())
            }
            Self::CheckEdition { first } => {
                write!(
                    f,
                    "its validation properties need edition {} of AP242",
                    first.number()
                )
            }
            Self::NoteText => f.write_str("a note has no text"),
            Self::NoteRecord => f.write_str("a note is on a record the part does not have"),
            Self::RecordLeftOut => f.write_str("the record the note is on was left out"),
            Self::SurfaceMapping => f.write_str("no mapping for writing surface requirements"),
            Self::GeneralEmpty => f.write_str("a general tolerance says nothing"),
            Self::GeneralCell => {
                f.write_str("a general tolerance's sizes or deviations are not a range")
            }
            Self::OverallItems => f.write_str("a tolerance of the whole part names items"),
            Self::GroupKind { .. } => f.write_str(
                "a frame below a general tolerance is of another type and does not list its faces",
            ),
            Self::GeneralPlaces { deviations } => {
                f.write_str(
                    "a general tolerance by decimal places has no significant digits or range of \
                     sizes",
                )?;
                if *deviations {
                    f.write_str(", which the schema asks for")
                } else {
                    f.write_str(" and no deviations, which the schema asks for")
                }
            }
            Self::DatumLeftOut { letters } => write!(f, "its datum `{letters}` was left out"),
            Self::DatumTargetLeftOut { letters } => {
                write!(f, "a datum target of its datum `{letters}` was left out")
            }
            Self::NoTargetLeft { letters } => {
                write!(
                    f,
                    "every datum target of the datum `{letters}` was left out"
                )
            }
            Self::NoValue => f.write_str("it has no nominal value"),
            Self::Range { lower, upper } => match (lower, upper) {
                (Some(l), Some(u)) => write!(f, "{l} and {u} are not a lower and an upper limit"),
                (Some(v), None) | (None, Some(v)) => write!(f, "{v} is not a limit"),
                (None, None) => f.write_str("a range has no limit"),
            },
            Self::PathOfAnAngle => f.write_str("an angle is not measured along a path"),
            Self::Placements => f.write_str("it is between components of an assembly"),
            Self::Format => f.write_str("a number format does not fit the number it is of"),
            Self::ValueInUnit { value, unit } => {
                let unit = unit.name();
                write!(f, "{value:e} is lost, or its order, when written in {unit}")
            }
            Self::TooManyModifiers { word } => {
                write!(f, "more than 64 modifiers and qualifiers, from {word} on")
            }
            Self::DimensionModifier { words } => {
                write!(
                    f,
                    "`{words}` is no dimension modifier, is too long, or is there twice"
                )
            }
        }
    }
}

impl std::error::Error for PmiCause {}

/// Why a user attribute is not written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AttributeCause {
    /// Its name is one that readers take for a PMI note, a validation property or a material.
    Reserved,
    /// Its value is not a finite number.
    NotFinite,
    /// Its unit is not one of its quantity (a length in grams, a force in `metre`).
    Unit,
    /// Its quantity is of a type the schema does not have.
    Quantity,
    /// It is on a face the body does not have.
    NotItsFace {
        /// The face.
        face: FaceId,
    },
}

impl AttributeCause {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Reserved => "step_write_attribute_reserved",
            Self::NotFinite => "step_write_attribute_not_finite",
            Self::Unit => "step_write_attribute_unit",
            Self::Quantity => "step_write_attribute_quantity",
            Self::NotItsFace { .. } => "step_write_attribute_not_its_face",
        }
    }
}

impl fmt::Display for AttributeCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Reserved => "its name is one of a PMI note, a validation property or a material",
            Self::NotFinite => "its value is not a finite number",
            Self::Unit => "its unit does not measure its quantity",
            Self::Quantity => "its quantity is of no type the file has",
            Self::NotItsFace { .. } => "it is on a face the body does not have",
        })
    }
}

impl std::error::Error for AttributeCause {}

/// Why the layers of composite parts do not write
/// ([`Composite`](super::composite::Composite)). Plies, rosettes and tables are named by their
/// index in its lists.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum CompositeCause {
    /// The instruction does not name exactly one shape of a ply that is written. Its ply may have
    /// been left out with its table, which is then listed too.
    InstructionPly {
        /// The instruction.
        instruction: usize,
    },
    /// The instruction for an area has no writable outline, or that for a line no writable curve.
    InstructionOutline {
        /// The instruction.
        instruction: usize,
    },
    /// The instruction for an area has no writable frame.
    InstructionFrame {
        /// The instruction.
        instruction: usize,
    },
    /// The instruction for a point has no writable point.
    InstructionPoint {
        /// The instruction.
        instruction: usize,
    },
    /// The edition of AP242 asked for does not hold layers as the practice has them
    /// ([`EditionChoice::Named`](super::EditionChoice::Named)).
    Edition {
        /// The first edition that does.
        first: Ap242Edition,
    },
    /// A ply names a material, rosette, piece or part that is none, or is a laminate of no
    /// part or of one with no table, or a part and no laminate.
    BadReference {
        /// The ply.
        ply: usize,
    },
    /// A table names a ply or rosette that is none, or a part that is none or is in no place in
    /// what is written.
    BadTable {
        /// The table.
        table: usize,
    },
    /// A table has a layer its kind does not take, a thickness that is not its own to state, or
    /// a ply of another part.
    Mismatch {
        /// The table.
        table: usize,
    },
    /// A thickness table's description does not tell its chain from another's: a second one has
    /// it, or it is blank beside another zone or a ply's pieces.
    Zone {
        /// The table; of two with one description the second.
        table: usize,
    },
    /// A laminate that is a layer of the table was left out: with less than it the table would
    /// be of another part.
    LaminateLeftOut {
        /// The laminate's table left out.
        table: usize,
    },
    /// A ply comes twice where its records would lead back to it: in one sequence or zone, as a
    /// piece of two plies, or as a piece and a layer.
    Repeated {
        /// The ply.
        ply: usize,
    },
    /// A ply, material or rosette that no table has: in the file a ply would be taken for a
    /// part.
    Unused,
    /// A material of the category `part` or `ply`, which a reader takes for no material's.
    Category {
        /// The material.
        material: usize,
    },
    /// A thickness, share, density or angle that is not finite or below 0 (an angle may be).
    NotANumber {
        /// The value.
        value: f64,
    },
    /// A basis whose placement makes no frame, whose curve has no form, or that has none.
    Basis {
        /// The rosette.
        rosette: usize,
    },
    /// A laminate used as a layer is of a part with several tables, and does not say which of
    /// them it is made from.
    Tables {
        /// The ply.
        ply: usize,
    },
    /// Two layers are one part, and have different angles or bases: the file has one place for
    /// both.
    Angles {
        /// The ply that has another than the layers before it.
        ply: usize,
    },
    /// A ply has something the file has no place for: a share that is no percentage ply's, or a
    /// laminate's material, shape, piece or a thickness that is not its table's.
    Misplaced {
        /// The ply.
        ply: usize,
    },
    /// A base surface that has no form in the file.
    Base {
        /// The table.
        table: usize,
    },
    /// A shape of a ply with no geometry, of a kind that is no ply's, of solids beside sheets
    /// or curves, or with a curve that does not join or has no form in the file.
    Shape {
        /// The ply.
        ply: usize,
    },
    /// A body of a ply's shape does not write.
    Body {
        /// The ply.
        ply: usize,
        /// Why.
        cause: BodyCause,
    },
}

impl CompositeCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Edition { .. } => ErrorKind::Unsupported,
            Self::Body { cause, .. } => cause.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::InstructionPly { .. } => UnreadKind::InstructionPly.name(),
            Self::InstructionOutline { .. } => UnreadKind::InstructionOutline.name(),
            Self::InstructionFrame { .. } => UnreadKind::InstructionFrame.name(),
            Self::InstructionPoint { .. } => UnreadKind::InstructionPoint.name(),
            Self::Edition { .. } => "step_composite_edition",
            Self::BadReference { .. } => "step_composite_bad_reference",
            Self::BadTable { .. } => "step_composite_bad_table",
            Self::Mismatch { .. } => "step_composite_mismatch",
            Self::Zone { .. } => "step_composite_zone",
            Self::Repeated { .. } => "step_composite_repeated",
            Self::LaminateLeftOut { .. } => "step_composite_laminate_left_out",
            Self::Unused => "step_composite_unused",
            Self::Category { .. } => "step_composite_category",
            Self::NotANumber { .. } => "step_composite_not_a_number",
            Self::Basis { .. } => "step_composite_basis",
            Self::Tables { .. } => "step_composite_tables",
            Self::Angles { .. } => "step_composite_angles",
            Self::Misplaced { .. } => "step_composite_misplaced",
            Self::Base { .. } => "step_composite_base",
            Self::Shape { .. } => "step_composite_shape",
            Self::Body { cause, .. } => cause.name(),
        }
    }
}

impl fmt::Display for CompositeCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Edition { first } => write!(f, "it needs edition {} of AP242", first.number()),
            Self::InstructionPly { instruction } => write!(
                f,
                "instruction {instruction} does not name one shape of one ply in the file"
            ),
            Self::InstructionOutline { instruction } => {
                write!(
                    f,
                    "instruction {instruction} has no writable outline or curve"
                )
            }
            Self::InstructionFrame { instruction } => {
                write!(f, "instruction {instruction} has no writable frame")
            }
            Self::InstructionPoint { instruction } => {
                write!(f, "instruction {instruction} has no writable point")
            }
            Self::LaminateLeftOut { table } => {
                write!(f, "table {table}, of a laminate in it, was left out")
            }
            Self::BadReference { ply } => write!(f, "ply {ply} names something that is not there"),
            Self::BadTable { table } => {
                write!(f, "table {table} names something that is not written")
            }
            Self::Mismatch { table } => write!(f, "table {table} does not take one of its layers"),
            Self::Zone { table } => write!(
                f,
                "table {table} has a description that does not tell its zone"
            ),
            Self::Repeated { ply } => write!(f, "ply {ply} comes twice in one chain"),
            Self::Unused => f.write_str("no table has it"),
            Self::Category { material } => {
                write!(f, "material {material} has the category of a part or ply")
            }
            Self::NotANumber { value } => write!(f, "{value} is not a number it can have"),
            Self::Basis { rosette } => write!(f, "rosette {rosette} has no direction to write"),
            Self::Tables { ply } => write!(f, "the part of laminate {ply} has several tables"),
            Self::Angles { ply } => {
                write!(
                    f,
                    "ply {ply} is a part that is a layer at another angle too"
                )
            }
            Self::Misplaced { ply } => write!(f, "ply {ply} has something its kind does not"),
            Self::Base { table } => write!(f, "the base surface of table {table} has no form"),
            Self::Shape { ply } => write!(f, "a shape of ply {ply} has no form in the file"),
            Self::Body { ply, .. } => write!(f, "a body of ply {ply} does not write"),
        }
    }
}

impl std::error::Error for CompositeCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Body { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

impl From<CompositeCause> for WriteError {
    fn from(cause: CompositeCause) -> Self {
        Self::Composite { cause }
    }
}

/// Which of the identifiers handed in ([`Ids`](super::Ids)), by its index in its list.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum IdPlace {
    /// An identifier.
    Identifier(usize),
    /// A relationship.
    Relationship(usize),
}

/// Why a persistent identifier does not write ([`Ids`](super::Ids)).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum IdCause {
    /// The edition of AP242 asked for has no such entities
    /// ([`EditionChoice::Named`](crate::write::EditionChoice::Named)).
    Edition {
        /// The first edition that has them.
        first: Ap242Edition,
    },
    /// Text that is not a UUID's 36 characters.
    NotAUuid {
        /// The text.
        text: String,
    },
    /// A UUID handed in for more than one identifier or relationship, all of which have this
    /// cause since which was meant is not known; or a relationship's own among the two it
    /// relates.
    Repeated {
        /// The UUID.
        uuid: String,
    },
    /// An identifier on nothing.
    NoItems,
    /// An identifier on a vertex, which the practice forbids (§4.3.3).
    Vertex {
        /// The part.
        part: usize,
        /// The vertex.
        on: On,
    },
    /// An identifier on the centre of a face, which is no item of the body.
    Centre {
        /// The part.
        part: usize,
        /// The centre.
        on: On,
    },
    /// An identifier on construction geometry or a free curve of the part, for which there is none.
    Geometry {
        /// The part.
        part: usize,
        /// The item.
        on: On,
    },
    /// Something that is not in the file: a part the root does not reach, a body, an entity or a
    /// record the part does not have, or an entity no loop of a face runs on. An identifier on
    /// several items goes with the first of them that is not there.
    NotWritten {
        /// What.
        target: Target,
    },
    /// A PMI record that was left out of the file itself
    /// ([`Written::omitted`](crate::write::Written::omitted)).
    RecordLeftOut {
        /// The part.
        part: usize,
        /// The record.
        record: Record,
    },
    /// A relationship of a chain that comes back to the UUID it starts from: every one of them.
    Circular,
}

impl IdCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The same of the part `to`.
    pub(super) fn of_part(self, to: usize) -> Self {
        match self {
            Self::Vertex { on, .. } => Self::Vertex { part: to, on },
            Self::Centre { on, .. } => Self::Centre { part: to, on },
            Self::Geometry { on, .. } => Self::Geometry { part: to, on },
            Self::NotWritten { target } => Self::NotWritten {
                target: target.of_part(to),
            },
            Self::RecordLeftOut { record, .. } => Self::RecordLeftOut { part: to, record },
            cause => cause,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Edition { .. } => "step_id_edition",
            Self::NotAUuid { .. } => "step_id_not_a_uuid",
            Self::Repeated { .. } => "step_id_repeated",
            Self::NoItems => "step_id_no_items",
            Self::Vertex { .. } => "step_id_vertex",
            Self::Centre { .. } => "step_id_centre",
            Self::Geometry { .. } => "step_id_geometry",
            Self::NotWritten { .. } => "step_id_not_written",
            Self::RecordLeftOut { .. } => "step_id_record_left_out",
            Self::Circular => "step_id_circular",
        }
    }
}

impl fmt::Display for IdCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Edition { first } => {
                write!(f, "it needs edition {} of AP242", first.number())
            }
            Self::NotAUuid { text } => write!(f, "`{text}` is not a UUID of 36 characters"),
            Self::Repeated { uuid } => write!(f, "the UUID {uuid} is given more than once"),
            Self::NoItems => f.write_str("it stands on nothing"),
            Self::Vertex { part, on } => {
                write!(f, "a vertex of body {} of part {part} takes none", on.body)
            }
            Self::Centre { part, on } => write!(
                f,
                "the centre of a face of body {} of part {part} is no item of the body",
                on.body
            ),
            Self::Geometry { part, on } => write!(f, "{} of part {part} takes none", Words(on)),
            Self::NotWritten { target } => match target {
                Target::Product { part } | Target::Version { part } => {
                    write!(f, "part {part} was not written")
                }
                Target::Occurrence { part, child } => {
                    write!(f, "child {child} of part {part} was not written")
                }
                Target::Body { part, body } => {
                    write!(f, "body {body} of part {part} was not written")
                }
                Target::Item { part, on } => {
                    write!(f, "{} of part {part} was not written", Words(on))
                }
                Target::Record { part, record } => {
                    let (what, k) = record_words(*record);
                    write!(f, "PMI {what} {k} of part {part} was not written")
                }
            },
            Self::RecordLeftOut { part, record } => {
                let (what, k) = record_words(*record);
                write!(f, "PMI {what} {k} of part {part} was left out")
            }
            Self::Circular => f.write_str("the relationships lead back to where they start"),
        }
    }
}

impl std::error::Error for IdCause {}

/// Why a net of unused records does not write ([`WriteOptions::nets`](super::WriteOptions::nets)).
/// The entity ids are those of the file it was read from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NetCause {
    /// There is no new item for an anchor of it, or for the part or the use of a part that lists a
    /// record of it.
    NoItem {
        /// The anchor.
        anchor: u64,
    },
    /// An anchor is several items now, as a face that was split. Its records do not say whether
    /// they hold for each, for one or for all together.
    Split {
        /// The anchor.
        anchor: u64,
        /// How many items it is.
        items: usize,
    },
    /// The new item for an anchor is not in the file: one that the parts do not have, one of a
    /// part the root does not reach, or a PMI record or a mesh that is itself left out.
    NotWritten {
        /// The anchor.
        anchor: u64,
        /// Its new item.
        item: NewItem,
    },
    /// The new item is no such thing as the anchor: an edge for a face, or a tolerance for a
    /// dimension.
    OtherKind {
        /// The anchor.
        anchor: u64,
        /// Its new item.
        item: NewItem,
    },
    /// It names a list that the import reads itself ([`Anchor::List`](crate::nets::Anchor::List)),
    /// and the file has its own.
    List {
        /// The list.
        anchor: u64,
    },
    /// It has or names a record that is not among those handed in and is no anchor: the file it is
    /// from did not have it either ([`Net::missing`](crate::nets::Net::missing)).
    Missing {
        /// The record.
        record: u64,
    },
    /// A record of it has a value with no part-21 form, as a real too large to be read, which is
    /// infinite ([`scx_p21::Refusal::Unwritable`]).
    NoForm {
        /// The record.
        record: u64,
    },
    /// The net depends on an old filtration specification of an edited tolerance.
    ReplacedFilter {
        /// The original specification.
        specification: u64,
    },
    /// The net has a filtration specification of a tolerance that asks for those of its own file
    /// and frame ([`Filtration::FromFile`](crate::pmi::Filtration::FromFile)), and this is none of
    /// them: it is of another file or frame, or it is handed in a second time.
    OtherFilter {
        /// The specification, by its entity id in the file of the net.
        specification: u64,
    },
    /// No edition of AP242 has the entity types of all its records: one is of another schema or of
    /// the sender's own ([`Net::edition`](crate::nets::Net::edition)).
    NoEdition,
    /// The edition of the file does not have them all: the one asked for
    /// ([`EditionChoice::Named`](crate::write::EditionChoice::Named)), or a later one than they
    /// are in, which something else in the file needs.
    Edition {
        /// The first edition that does.
        first: Ap242Edition,
        /// The last.
        last: Ap242Edition,
    },
}

impl NetCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoEdition | Self::Edition { .. } => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoItem { .. } => "step_net_no_item",
            Self::Split { .. } => "step_net_split",
            Self::NotWritten { .. } => "step_net_not_written",
            Self::OtherKind { .. } => "step_net_other_kind",
            Self::List { .. } => "step_net_list",
            Self::Missing { .. } => "step_net_missing",
            Self::NoForm { .. } => "step_net_no_form",
            Self::ReplacedFilter { .. } => "step_net_replaced_filter",
            Self::OtherFilter { .. } => "step_net_other_filter",
            Self::NoEdition => "step_net_no_edition",
            Self::Edition { .. } => "step_net_edition",
        }
    }
}

impl fmt::Display for NetCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoItem { anchor } => write!(f, "there is no new item for its anchor #{anchor}"),
            Self::Split { anchor, items } => {
                write!(f, "its anchor #{anchor} is {items} items now")
            }
            Self::NotWritten { anchor, .. } => {
                write!(
                    f,
                    "the new item for its anchor #{anchor} is not in the file"
                )
            }
            Self::OtherKind { anchor, .. } => {
                write!(
                    f,
                    "the new item for its anchor #{anchor} is of another kind"
                )
            }
            Self::List { anchor } => {
                write!(
                    f,
                    "it names the list #{anchor}, which the import reads itself"
                )
            }
            Self::Missing { record } => write!(f, "its record #{record} is missing"),
            Self::NoForm { record } => {
                write!(f, "its record #{record} has a value with no part-21 form")
            }
            Self::ReplacedFilter { specification } => {
                write!(
                    f,
                    "its filtration specification #{specification} was replaced"
                )
            }
            Self::OtherFilter { specification } => {
                write!(
                    f,
                    "its filtration specification #{specification} is not one that the tolerance \
                     asks for, or comes a second time"
                )
            }
            Self::NoEdition => f.write_str("no edition of AP242 has all its entity types"),
            Self::Edition {
                first,
                last: Ap242Edition::Fourth,
            } => write!(f, "it needs edition {} of AP242", first.number()),
            Self::Edition { first, last } => write!(
                f,
                "only editions {} to {} of AP242 have all its entity types",
                first.number(),
                last.number()
            ),
        }
    }
}

impl std::error::Error for NetCause {}

/// Why a document is not written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum WriteError {
    /// A look that cannot be written for just the requested occurrence.
    OccurrenceStyle {
        /// Its index in the options.
        at: usize,
        /// Child indices from the root, as handed in.
        path: Vec<usize>,
        /// Why the assignment could not be written.
        cause: super::StyleFault,
    },
    /// A set of free curves or one of its members cannot be written.
    Curve {
        /// The part.
        part: usize,
        /// The set in the part.
        set: usize,
        /// The member in the set, or `None` for the whole set.
        curve: Option<usize>,
        /// Why.
        cause: super::CurveCause,
    },
    /// An instance of a construction item could not be written.
    Construction {
        /// The part.
        part: usize,
        /// The item's index in the part.
        item: usize,
        /// The exchange structure's reason.
        error: Box<P21Error>,
    },
    /// The first construction item past [`crate::MAX_CONSTRUCTION`].
    ConstructionLimit {
        /// The part.
        part: usize,
        /// The index in the part, counting the items written for PMI after its own.
        item: usize,
    },
    /// No part, a root that is not one, or no geometry to write in the parts it reaches.
    Nothing,
    /// A child that is not one of the parts.
    BadReference {
        /// The part with the bad child.
        part: usize,
    },
    /// The material of one occurrence has a density that is not a finite number above 0.
    ChildDensity {
        /// The part the occurrence is in.
        part: usize,
        /// Its place among the part's children.
        child: usize,
    },
    /// A part that contains itself, or a tree deeper than [`MAX_LEVELS`](crate::write::MAX_LEVELS).
    Recursive,
    /// A body that does not write.
    Body {
        /// The part.
        part: usize,
        /// The body in it.
        body: usize,
        /// Why.
        cause: BodyCause,
    },
    /// The exchange structure refused an instance.
    Exchange(Box<P21Error>),
    /// The points file would have an invalid name or the model's own name.
    PointFileName,
    /// The name of a file of [`write_files`](crate::write::write_files) is missing, is another
    /// file's too, or is no plain path below the structure file's folder
    /// ([`Location::Marked`](crate::external::Location::Marked)).
    FileName {
        /// The part whose file it is; `None` for the structure file.
        part: Option<usize>,
    },
    /// A standalone cubic face that does not write.
    Cubic(CubicCause),
    /// A scan that does not write.
    Scan {
        /// Its index in [the scans](crate::write::WriteOptions::scans).
        scan: usize,
        /// Why.
        cause: ScanCause,
    },
    /// A scan of several clouds, one of which does not write.
    ScanCloud {
        /// The scan, as in [`Self::Scan`].
        scan: usize,
        /// The cloud, by its index in [its other clouds](crate::write::Scan::more_clouds).
        cloud: usize,
        /// Why.
        cause: ScanCause,
    },
    /// A mesh ([`WriteOptions::meshes`](crate::write::WriteOptions::meshes)) that does not
    /// write; nothing of the file is written.
    Mesh {
        /// The mesh, by its index there.
        mesh: usize,
        /// Why.
        cause: MeshCause,
    },
    /// A user attribute of a part, of one of its occurrences or of a face does not write, and the
    /// options leave nothing out ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)):
    /// there is no file.
    Attribute {
        /// The part, or the one the occurrence is in.
        part: usize,
        /// Where the part has it.
        at: AttributePlace,
        /// Its name.
        name: String,
        /// Why.
        cause: AttributeCause,
    },
    /// The caller's stop was set: there is no file, rather than one without the values that were
    /// not measured any more.
    Cancelled,
    /// A part's semantic PMI does not write, and the options leave nothing out
    /// ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)): there is no file.
    Pmi {
        /// The part.
        part: usize,
        /// The record.
        record: Record,
        /// Why.
        cause: PmiCause,
    },
    /// A part's dimensioning standard is one RP 4.1 §4 has no text for, and the options leave
    /// nothing out ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)): there is no
    /// file.
    Standard {
        /// The part.
        part: usize,
        /// The standard.
        standard: crate::pmi::Standard,
    },
    /// A persistent identifier does not write, and the options leave nothing out
    /// ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)): there is no file.
    Id {
        /// Which.
        at: IdPlace,
        /// Why.
        cause: IdCause,
    },
    /// A net of unused records does not write, and the options leave nothing out
    /// ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)): there is no file.
    Net {
        /// Which.
        at: NetPlace,
        /// Why.
        cause: NetCause,
    },
    /// A net would write, but something that named a record of it does not any more
    /// ([`Omitted::Unnamed`](crate::write::Omitted::Unnamed)), and the options leave nothing out:
    /// there is no file.
    Unnamed(Unnamed),
    /// The layers of the composite parts do not write, and the options leave nothing out
    /// ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)), or a body of a ply does not:
    /// there is no file.
    Composite {
        /// Why.
        cause: CompositeCause,
    },
    /// Drawn PMI of a part the root does not reach, or of one that has some already.
    DrawnPart {
        /// The part.
        part: usize,
    },
    /// A piece of a part's drawn PMI does not write; nothing of the file is written.
    Drawn {
        /// The part.
        part: usize,
        /// The piece.
        piece: Piece,
        /// Why.
        cause: DrawnCause,
    },
}

impl BodyCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unwritable { .. } | Self::WireOrVertex { .. } => ErrorKind::Unsupported,
            Self::NoOuterShell { .. }
            | Self::FaceLeftOut { .. }
            | Self::NotFinite
            | Self::NotItsFace { .. }
            | Self::Density => ErrorKind::Refused,
            Self::Sign(e) => e.kind(),
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unwritable { .. } => "step_write_unwritable",
            Self::WireOrVertex { .. } => "step_write_wire_or_vertex",
            Self::NoOuterShell { .. } => "step_write_no_outer_shell",
            Self::FaceLeftOut { .. } => "step_write_face_left_out",
            Self::NotFinite => "step_write_not_finite",
            Self::Sign(_) => "step_write_sign",
            Self::NotItsFace { .. } => "step_write_not_its_face",
            Self::Density => "step_write_density",
        }
    }
}

impl WriteError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Nothing
            | Self::ConstructionLimit { .. }
            | Self::OccurrenceStyle { .. }
            | Self::BadReference { .. }
            | Self::ChildDensity { .. }
            | Self::Recursive
            | Self::DrawnPart { .. }
            | Self::PointFileName
            | Self::FileName { .. }
            | Self::Unnamed(_)
            | Self::Attribute { .. }
            | Self::Standard { .. }
            | Self::Pmi { .. } => ErrorKind::Refused,
            Self::Drawn { cause, .. } => cause.kind(),
            Self::Curve { cause, .. } => cause.kind(),
            Self::Body { cause, .. } => cause.kind(),
            Self::Id { cause, .. } => cause.kind(),
            Self::Net { cause, .. } => cause.kind(),
            Self::Composite { cause } => cause.kind(),
            Self::Exchange(e) | Self::Construction { error: e, .. } => e.kind(),
            Self::Mesh { cause, .. } => cause.kind(),
            Self::Cubic(cause) => cause.kind(),
            Self::Scan { cause, .. } | Self::ScanCloud { cause, .. } => cause.kind(),
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }

    /// The stable name of the cause, unique in the crate.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Nothing => "step_write_nothing",
            Self::Construction { .. } => "step_write_construction",
            Self::ConstructionLimit { .. } => "step_write_construction_limit",
            Self::OccurrenceStyle { .. } => "step_write_occurrence_style",
            Self::BadReference { .. } => "step_write_bad_reference",
            Self::ChildDensity { .. } => "step_write_child_density",
            Self::DrawnPart { .. } => "step_write_drawn_part",
            Self::Recursive => "step_write_recursive",
            Self::PointFileName => "step_write_point_file_name",
            Self::FileName { .. } => "step_write_file_name",
            Self::Standard { .. } => "step_write_standard",
            Self::Curve { cause, .. } => cause.name(),
            Self::Body { cause, .. } => cause.name(),
            Self::Exchange(e) => e.name(),
            Self::Mesh { cause, .. } => cause.name(),
            Self::Cubic(cause) => cause.name(),
            Self::Scan { cause, .. } | Self::ScanCloud { cause, .. } => cause.name(),
            Self::Attribute { cause, .. } => cause.name(),
            Self::Cancelled => "step_write_cancelled",
            Self::Pmi { cause, .. } => cause.name(),
            Self::Id { cause, .. } => cause.name(),
            Self::Net { cause, .. } => cause.name(),
            Self::Unnamed(_) => "step_net_unnamed",
            Self::Composite { cause } => cause.name(),
            Self::Drawn { cause, .. } => cause.name(),
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

/// The entity's kind as words, with its article.
const fn word(at: Entity) -> &'static str {
    match at {
        Entity::Region(_) => "the region",
        Entity::Shell(_) => "the shell",
        Entity::Face(_) => "the face",
        Entity::Edge(_) => "the edge",
        Entity::Vertex(_) => "the vertex",
    }
}

impl fmt::Display for BodyCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unwritable { at, what } => {
                let kind = match what {
                    Unwritable::Curve => "curve",
                    Unwritable::Surface => "surface",
                };
                write!(
                    f,
                    "{} has a {kind} of a kind the file has no form for",
                    word(*at)
                )
            }
            Self::WireOrVertex { at } => {
                write!(f, "{} holds wire edges or lone vertices", word(*at))
            }
            Self::FaceLeftOut { at } => {
                write!(f, "{} belongs to no solid and no surface", word(*at))
            }
            Self::NoOuterShell { at } => {
                write!(
                    f,
                    "{} has no single shell bounding it from outside",
                    word(*at)
                )
            }
            Self::NotFinite => f.write_str("a number is not finite"),
            Self::Sign(_) => f.write_str("the volume sign of a shell is not decided"),
            Self::NotItsFace { .. } => {
                f.write_str("a face colour names a face the body does not have")
            }
            Self::Density => f.write_str("its material's density is not a number above 0"),
        }
    }
}

/// A PMI record's list and its index in it.
const fn record_words(record: Record) -> (&'static str, usize) {
    match record {
        Record::Datum(k) => ("datum", k),
        Record::Dimension(k) => ("dimension", k),
        Record::Tolerance(k) => ("tolerance", k),
        Record::Target(k) => ("datum target", k),
        Record::Note(k) => ("note", k),
        Record::General(k) => ("general tolerance", k),
        Record::Surface(k) => ("surface requirement", k),
        Record::Overall(k) => ("tolerance of the whole part", k),
        Record::Unspecified(k) => ("tolerance unless otherwise specified", k),
    }
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Nothing => f.write_str("nothing to write"),
            Self::Curve {
                part,
                set,
                curve,
                cause,
            } => {
                write!(f, "part {part}, curve set {set}")?;
                if let Some(i) = curve {
                    write!(f, ", curve {i}")?;
                }
                write!(f, ": {cause}")
            }
            Self::Construction { part, item, error } => {
                write!(f, "part {part}, construction item {item}: {error}")
            }
            Self::ConstructionLimit { part, item } => write!(
                f,
                "part {part}, construction item {item} exceeds the file limit of {}",
                crate::MAX_CONSTRUCTION
            ),
            Self::BadReference { part } => write!(f, "part {part} has a child that is not a part"),
            Self::ChildDensity { part, child } => write!(
                f,
                "the material of child {child} of part {part}: its density is not a number above 0"
            ),
            Self::DrawnPart { part } => {
                write!(f, "part {part} is not written, or has drawn PMI twice")
            }
            Self::Recursive => f.write_str("the part tree contains a part inside itself"),
            Self::Standard { part, standard } => write!(
                f,
                "STEP has no agreed text for the dimensioning standard `{}` of part {part}",
                standard.edition().unwrap_or_else(|| standard.product())
            ),
            Self::PointFileName => {
                f.write_str("the points file needs a plain name distinct from the model")
            }
            Self::FileName { part } => {
                match part {
                    Some(part) => write!(f, "the file name of part {part}")?,
                    None => f.write_str("the structure file's name")?,
                }
                f.write_str(" is missing, not the only one, or leads out of the folder")
            }
            Self::Body { part, body, cause } => {
                write!(f, "body {body} of part {part}: {cause}")
            }
            Self::Exchange(_) => f.write_str("the exchange structure refused an instance"),
            Self::Cubic(_) => f.write_str("the cubic face does not write"),
            Self::Scan { scan, .. } => write!(f, "scan {scan} does not write"),
            Self::ScanCloud { scan, cloud, .. } => {
                write!(f, "other cloud {cloud} of scan {scan} does not write")
            }
            Self::Mesh { mesh, .. } => write!(f, "mesh {mesh} does not write"),
            Self::Attribute { part, name, .. } => {
                write!(f, "attribute `{name}` of part {part} does not write")
            }
            Self::Cancelled => f.write_str("STEP export cancelled"),
            Self::Drawn { part, piece, .. } => {
                let (what, k) = match piece {
                    Piece::Plane(k) => ("annotation plane", k),
                    Piece::Callout(k) => ("callout", k),
                    Piece::View(k) => ("saved view", k),
                    Piece::Placeholder(k) => ("the placeholder of callout", k),
                    Piece::DefaultView(k) => ("the mark of the default view on view", k),
                };
                write!(f, "{what} {k} of part {part} does not write")
            }
            Self::Pmi { part, record, .. } => {
                let (what, k) = record_words(*record);
                write!(f, "PMI {what} {k} of part {part} does not write")
            }
            Self::Id { at, .. } => match at {
                IdPlace::Identifier(k) => write!(f, "identifier {k} does not write"),
                IdPlace::Relationship(k) => {
                    write!(f, "relationship {k} between identifiers does not write")
                }
            },
            Self::OccurrenceStyle { at, .. } => write!(f, "occurrence style {at} does not write"),
            Self::Net { at, .. } => write!(f, "{at} does not write"),
            Self::Unnamed(unnamed) => unnamed.fmt(f),
            Self::Composite { .. } => f.write_str("the layers of a composite part do not write"),
        }
    }
}

impl std::error::Error for BodyCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Sign(e) => Some(e),
            _ => None,
        }
    }
}

impl std::error::Error for WriteError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Exchange(e) | Self::Construction { error: e, .. } => Some(e.as_ref()),
            Self::Curve { cause, .. } => Some(cause),
            Self::Body { cause, .. } => Some(cause),
            Self::Attribute { cause, .. } => Some(cause),
            Self::Pmi { cause, .. } => Some(cause),
            Self::Mesh { cause, .. } => Some(cause),
            Self::Cubic(cause) => Some(cause),
            Self::Scan { cause, .. } | Self::ScanCloud { cause, .. } => Some(cause),
            Self::Id { cause, .. } => Some(cause),
            Self::Net { cause, .. } => Some(cause),
            Self::Composite { cause } => Some(cause),
            Self::Drawn { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

impl From<P21Error> for WriteError {
    fn from(e: P21Error) -> Self {
        match e {
            P21Error::Cancelled => Self::Cancelled,
            _ => Self::Exchange(Box::new(e)),
        }
    }
}

impl scx_brep::Located for BodyCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unwritable { at, .. }
            | Self::WireOrVertex { at }
            | Self::NoOuterShell { at }
            | Self::FaceLeftOut { at }
            | Self::NotItsFace { at } => at.loci(),
            Self::Sign(c0) => c0.loci(),
            Self::NotFinite | Self::Density => Vec::new(),
        }
    }
}

impl scx_brep::Located for AttributeCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotItsFace { face } => face.loci(),
            Self::Reserved | Self::NotFinite | Self::Unit | Self::Quantity => Vec::new(),
        }
    }
}

impl scx_brep::Located for PmiCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotWritten { item } | Self::NotACylinder { item } | Self::NoCentre { item } => {
                item.loci()
            }
            Self::CentreNotAlone
            | Self::Contradiction(_)
            | Self::ModifierRule { .. }
            | Self::UnknownModifier { .. }
            | Self::Filter { .. }
            | Self::FilterRule { .. }
            | Self::NoItems
            | Self::Letters { .. }
            | Self::UnknownDatum { .. }
            | Self::TooManyZoneDefinitions { .. }
            | Self::TooManyDatums
            | Self::NeedsDatum
            | Self::TakesNoDatum
            | Self::NotALength { .. }
            | Self::NotAnAngle { .. }
            | Self::Deviations { .. }
            | Self::TheoreticalToleranced
            | Self::FitOnAngle
            | Self::NotAFit { .. }
            | Self::PatternTooSmall
            | Self::DatumNotOnASize
            | Self::Compartment
            | Self::TargetId { .. }
            | Self::TargetMovable
            | Self::TargetGeometry
            | Self::NoValue
            | Self::Range { .. }
            | Self::PathOfAnAngle
            | Self::Placements
            | Self::Format
            | Self::DimensionModifier { .. }
            | Self::ValueInUnit { .. }
            | Self::TooManyModifiers { .. }
            | Self::TargetExtent
            | Self::Edition { .. }
            | Self::CheckEdition { .. }
            | Self::NoteText
            | Self::SurfaceMapping
            | Self::NoteRecord
            | Self::RecordLeftOut
            | Self::GeneralEmpty
            | Self::GeneralCell
            | Self::OverallItems
            | Self::GroupKind { .. }
            | Self::GeneralPlaces { .. }
            | Self::DatumLeftOut { .. }
            | Self::DatumTargetLeftOut { .. }
            | Self::NoTargetLeft { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for CompositeCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Body { cause, .. } => cause.loci(),
            Self::Edition { .. }
            | Self::BadReference { .. }
            | Self::InstructionPly { .. }
            | Self::InstructionOutline { .. }
            | Self::InstructionFrame { .. }
            | Self::InstructionPoint { .. }
            | Self::BadTable { .. }
            | Self::Mismatch { .. }
            | Self::Zone { .. }
            | Self::Repeated { .. }
            | Self::LaminateLeftOut { .. }
            | Self::Unused
            | Self::Category { .. }
            | Self::NotANumber { .. }
            | Self::Basis { .. }
            | Self::Tables { .. }
            | Self::Angles { .. }
            | Self::Misplaced { .. }
            | Self::Base { .. }
            | Self::Shape { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for IdCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Vertex { on, .. }
            | Self::Centre { on, .. }
            | Self::Geometry { on, .. }
            | Self::NotWritten {
                target: Target::Item { on, .. },
            } => on.loci(),
            Self::Edition { .. }
            | Self::NotAUuid { .. }
            | Self::Repeated { .. }
            | Self::NoItems
            | Self::NotWritten { .. }
            | Self::RecordLeftOut { .. }
            | Self::Circular => Vec::new(),
        }
    }
}

impl scx_brep::Located for NetCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotWritten { item, .. } | Self::OtherKind { item, .. } => {
                item.on().map_or_else(Vec::new, |(_, on)| on.loci())
            }
            Self::NoItem { .. }
            | Self::Split { .. }
            | Self::List { .. }
            | Self::Missing { .. }
            | Self::NoForm { .. }
            | Self::ReplacedFilter { .. }
            | Self::OtherFilter { .. }
            | Self::NoEdition
            | Self::Edition { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for WriteError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Body { cause, .. } => cause.loci(),
            Self::Attribute { cause, .. } => cause.loci(),
            Self::Pmi { cause, .. } => cause.loci(),
            Self::Mesh { cause, .. } => cause.loci(),
            Self::Composite { cause } => cause.loci(),
            Self::Drawn { cause, .. } => cause.loci(),
            Self::Nothing
            | Self::ConstructionLimit { .. }
            | Self::Cubic(_)
            | Self::Scan { .. }
            | Self::ScanCloud { .. }
            | Self::OccurrenceStyle { .. }
            | Self::BadReference { .. }
            | Self::ChildDensity { .. }
            | Self::DrawnPart { .. }
            | Self::Recursive
            | Self::PointFileName
            | Self::FileName { .. }
            | Self::Standard { .. }
            | Self::Curve { .. }
            | Self::Construction { .. }
            | Self::Exchange(..)
            | Self::Unnamed(_)
            | Self::Cancelled => Vec::new(),
            Self::Id { cause, .. } => cause.loci(),
            Self::Net { cause, .. } => cause.loci(),
        }
    }
}
