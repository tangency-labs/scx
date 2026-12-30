// Written for solidcorex. Apache-2.0.
//! The layers a composite part is made of: its laminate tables, their sequences in order, the
//! plies and cores of each with material, thickness and fibre direction, and their shapes (the
//! CAx-IF recommended practice "Composite Materials" 4.4, 3 December 2025, sections 3.1.1 to
//! 3.1.3; ISO 10303-242 edition 4, whose entities are also in edition 3). [`read`] takes them
//! from the parsed [`Exchange`](scx_p21::Exchange), [`validation`] compares the counts and sums
//! the file states, and [`crate::write::write_composite`] writes the same data. Nothing is draped
//! or calculated from them. For the instructions of edition 4 for a region of a ply, such as a
//! no-splice area, a guide curve or a strategy point, see [`Instruction`] and
//! [`crate::write::composite::Instruction`] (section 4).
//!
//! A table is a `PLY_LAMINATE_TABLE`, `COMPOSITE_ASSEMBLY_TABLE`, `THICKNESS_LAMINATE_TABLE` or
//! `PERCENTAGE_LAMINATE_TABLE`, a kind of product definition that the part is made from
//! (`MAKE_FROM_USAGE_OPTION`). Its layers hang on it as a chain of
//! `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s, the record an assembly is built of:
//! - **ply and composite assembly tables**: the table uses its first sequence, each sequence uses
//!   the next, and each uses the plies that lie side by side in it;
//! - **thickness tables**: the table uses its first ply or core, and each uses the next. Where
//!   zones share plies, the occurrences of one chain carry the table's description;
//! - **percentage tables**: the table uses every percentage ply, in no order.
//!
//! So [`read`](crate::read) would take the layers for parts. It leaves them out of the assembly
//! ([`Composites`] has them) and says so
//! ([`ImportWarning::PliesNotParts`](crate::ImportWarning::PliesNotParts)). Their bodies are a
//! list of their own ([`Imported::layers`](crate::Imported::layers)), and every body keeps the
//! number it had among all ([`Imported::numbered`](crate::Imported::numbered)).
//!
//! Lengths are millimetres, angles radians. Nothing is guessed: what a file does not say is
//! `None`, a chain that cannot be followed is a [`Fault`] of its table alone, and what is met and
//! not read is in [`Composites::unread`]. That is where the names before the second edition of
//! AP209 (`PLY_LAMINATE_DEFINITION` and so on), a smeared material, and an orientation from a
//! point array or a user's own rule are. The layers of a table under an old name or a smeared
//! material stay in the import as its parts. Where the file states two different things and one
//! is meant, neither is taken, and that is in the list too.

mod graph;
mod instruction;
mod orientation;
mod parts;
mod read;
pub(crate) mod shape;
pub(crate) mod tally;
mod unit;
pub mod validation;

use std::fmt;

use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;
use scx_p21::P21Error;

pub(crate) use graph::no_material;
pub(crate) use instruction::SPECIFICATION;
pub use instruction::{InstructionKind, Region};
pub use orientation::{Basis, Orientation, OrientationKind, Rosette};
pub(crate) use parts::{consumed, layer_representations, without_layers};
pub use read::{Document, DocumentLink, Instruction, InstructionLocation, Located, read};
pub(crate) use shape::Consumed;
pub use shape::{BaseSurface, Outline, Segment, Shape, ShapeKind};

/// The most links one read follows through the chains of its tables, over all of them, and
/// apart from those the most steps it takes to what plies share (their pieces, bases and
/// values), to the items of their shapes and the bodies one of these can be, to what is listed beside curve bases, and to the values
/// of geometry read again in a further context. A file whose tables or plies share long chains
/// can state far more than it has entities. A table past the first is [`Fault::TooMany`]; what the
/// others leave out is said by [`UnreadKind::TooMany`].
pub const MAX_LINKS: usize = 1_000_000;

/// The composite data of a file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Composites {
    /// The laminate tables that could be followed, in entity order.
    pub tables: Vec<LaminateTable>,
    /// Every ply, core and nested laminate the tables name, once each however often it is used:
    /// a [`Sequence`] names them by index.
    pub plies: Vec<Ply>,
    /// The file's instructions for a region of a ply, including those with broken references, in
    /// entity order. A kind that is not read is in `unread` with its name
    /// ([`UnreadKind::Instruction`]).
    pub instructions: Vec<Instruction>,
    /// The basis directions the ply angles are measured from, once each.
    pub rosettes: Vec<Rosette>,
    /// The stock materials the plies are made from, once each.
    pub materials: Vec<Material>,
    /// The tables that could not be followed, and why: none of these is in `tables`.
    pub faults: Vec<TableFault>,
    /// What was met and not read.
    pub unread: Vec<Unread>,
}

/// Which of the tables of the practice (its table 2) a laminate table is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum TableKind {
    /// `PLY_LAMINATE_TABLE`: sequences of plies.
    Ply,
    /// `COMPOSITE_ASSEMBLY_TABLE`: sequences of plies, cores, laminates and other assemblies.
    CompositeAssembly,
    /// `THICKNESS_LAMINATE_TABLE`: the layers of one zone.
    Thickness,
    /// `PERCENTAGE_LAMINATE_TABLE`: the share of each percentage ply in one zone.
    Percentage,
}

impl TableKind {
    /// The entity's name.
    #[must_use]
    pub const fn entity(self) -> &'static str {
        match self {
            Self::Ply => "PLY_LAMINATE_TABLE",
            Self::CompositeAssembly => "COMPOSITE_ASSEMBLY_TABLE",
            Self::Thickness => "THICKNESS_LAMINATE_TABLE",
            Self::Percentage => "PERCENTAGE_LAMINATE_TABLE",
        }
    }
}

/// A laminate table: the layers of a part, or of a zone of it.
#[derive(Clone, Debug, PartialEq)]
pub struct LaminateTable {
    /// The table (entity id).
    pub entity: u64,
    /// The part it describes: the `PRODUCT_DEFINITION` made from it, else the only other one of
    /// the table's `PRODUCT_DEFINITION_FORMATION`. `None` also where several are made from it
    /// ([`UnreadKind::Part`]).
    pub part: Option<u64>,
    /// Which table it is.
    pub kind: TableKind,
    /// The table's `id`.
    pub name: String,
    /// The table's `description`: of a thickness table, its zone.
    pub description: String,
    /// The layers, from the base surface outwards. A percentage table has one, whose entries
    /// have no order.
    pub sequences: Vec<Sequence>,
    /// The thickness of all layers (mm): the sum of the sequences', each as thick as its thickest
    /// entry; for a percentage table the total it states. `None` where one of them is not known, or
    /// the sum is not finite.
    pub thickness: Option<f64>,
    /// The surface the first layer lies on, and the side the material is on. `None` also where
    /// the file names several ([`UnreadKind::BaseSurface`]), which are then in `shapes`.
    pub base_surface: Option<BaseSurface>,
    /// The table's other shapes: the resulting surface, a zone's boundary, an edge of part.
    pub shapes: Vec<Shape>,
    /// Its basis directions (indices into [`Composites::rosettes`]), ascending.
    pub rosettes: Vec<usize>,
}

/// One layer of a table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sequence {
    /// The `PLY_LAMINATE_SEQUENCE_DEFINITION` or `COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION`
    /// (entity id); `None` in a thickness or percentage table, which has none.
    pub entity: Option<u64>,
    /// Its `id`; empty where it has no entity.
    pub name: String,
    /// The plies, cores and laminates in it (indices into [`Composites::plies`]), in occurrence
    /// order. They lie beside one another, so their order says nothing.
    pub entries: Vec<usize>,
}

/// What an entry of a sequence is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum PlyKind {
    /// A ply: a product of the category `ply`, or one that states no category of these.
    Ply,
    /// A processed core (`processed_core`).
    Core,
    /// A filament laminate (`filament_laminate`).
    FilamentLaminate,
    /// A ply laminate or composite assembly used as a layer; [`Ply::table`] is its own table.
    Laminate,
    /// A ply of a percentage table.
    Percentage,
}

/// A ply, a core or a laminate used as a layer.
#[derive(Clone, Debug, PartialEq)]
pub struct Ply {
    /// Its `PRODUCT_DEFINITION` (entity id).
    pub definition: u64,
    /// What it is.
    pub kind: PlyKind,
    /// The `PRODUCT`'s name, or its id where the name is blank; a percentage ply's is its
    /// definition's `id`, its product being the part's.
    pub name: String,
    /// What it is made from (an index into [`Composites::materials`]).
    pub material: Option<usize>,
    /// Its thickness as the file states it (mm); a core's height where only its bevelled sheet
    /// states one. A laminate that states none has its table's
    /// ([`LaminateTable::thickness`]).
    pub thickness: Option<f64>,
    /// The share of a percentage ply: the number the file writes in a ratio unit, as it is.
    pub percentage: Option<f64>,
    /// Its fibre angles, each with its kind and basis. [`Composites::orientation`] gives the one
    /// of a table where it is unambiguous. Empty also where a limit ended their reading
    /// ([`UnreadKind::TooMany`]).
    pub orientations: Vec<Orientation>,
    /// Its shapes, by the kind each is stated as.
    pub shapes: Vec<Shape>,
    /// The table a [`PlyKind::Laminate`] is made from, or the makeup of a percentage ply
    /// (entity id). `None` also where there are several ([`UnreadKind::Table`]).
    pub table: Option<u64>,
    /// The pieces the ply is put together from, in order, or a core's cores and added material
    /// (indices into [`Composites::plies`]), each once for every occurrence that uses it. Empty
    /// on a piece.
    pub pieces: Vec<usize>,
}

/// A stock material: the product a ply is made from.
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    /// Its `PRODUCT_DEFINITION` (entity id).
    pub definition: u64,
    /// The `PRODUCT`'s id.
    pub id: String,
    /// The `PRODUCT`'s name, or its id where that is blank. Where both are, or where this is a ply
    /// that is its own material (made from nothing, and nothing from it), the name it states as a
    /// property, if any.
    pub name: String,
    /// The file gives a name here of more than 4,096 bytes
    /// ([`Stated::name_too_long`](crate::material::Stated::name_too_long)): `name` is then the
    /// product's, which may not say what the material is.
    pub name_too_long: bool,
    /// Its category (`filament_assembly`, `stock_core`, ...) as the file writes it; empty: none.
    pub category: String,
    /// Its density in grams per cubic centimetre, where the file states one as
    /// [`crate::material`] reads it.
    pub density: Option<f64>,
}

/// Why a table's layers could not be followed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fault {
    /// The chain leads back to a sequence or ply already in it.
    Loops {
        /// The occurrence that leads back (entity id).
        occurrence: u64,
    },
    /// Two occurrences lead on from one place, so which layer is next is not said.
    Branches {
        /// The definition they lead on from (entity id).
        at: u64,
    },
    /// The table uses a ply directly where the practice has a sequence between them.
    NoSequence {
        /// The occurrence (entity id).
        occurrence: u64,
    },
    /// An occurrence leads to an entity that is no product definition of the file.
    Missing {
        /// The occurrence (entity id).
        occurrence: u64,
    },
    /// More than [`MAX_LINKS`] links in all: this table and those after it are left out.
    TooMany,
}

/// A table whose layers could not be followed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TableFault {
    /// The table (entity id).
    pub table: u64,
    /// Why.
    pub why: Fault,
}

impl TableFault {
    /// The class of the error (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self.why {
            Fault::TooMany => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self.why {
            Fault::Loops { .. } => "laminate_loops",
            Fault::Branches { .. } => "laminate_branches",
            Fault::NoSequence { .. } => "laminate_no_sequence",
            Fault::Missing { .. } => "laminate_missing",
            Fault::TooMany => "laminate_too_many",
        }
    }
}

impl fmt::Display for TableFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "laminate table #{}: ", self.table)?;
        match self.why {
            Fault::Loops { occurrence } => {
                write!(f, "#{occurrence} leads back to a layer already in it")
            }
            Fault::Branches { at } => write!(f, "more than one layer follows #{at}"),
            Fault::NoSequence { occurrence } => {
                write!(f, "#{occurrence} uses a ply without a sequence")
            }
            Fault::Missing { occurrence } => {
                write!(f, "#{occurrence} leads to no product definition")
            }
            Fault::TooMany => write!(f, "more than {MAX_LINKS} links in all tables"),
        }
    }
}

impl std::error::Error for TableFault {}

/// Something composite the file has and [`read`] does not read.
#[derive(Clone, Debug, PartialEq)]
pub struct Unread {
    /// The entity.
    pub entity: u64,
    /// What it is.
    pub what: UnreadKind,
}

/// What an [`Unread`] is.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum UnreadKind {
    /// An instruction for a region of a ply, or what specifies one, that is not read (its entity
    /// name): a kind with more to say than [`InstructionKind`] holds, one of two kinds at once, or
    /// a specification that no instruction names.
    Instruction(&'static str),
    /// An instruction's target does not identify a single ply in the laminate.
    InstructionPly,
    /// The location of an area does not give one readable outline, or that of a line one readable
    /// curve. [`Instruction::located`] says whether a location is given at all.
    InstructionOutline,
    /// The location of an area does not give one readable spatial frame.
    InstructionFrame,
    /// The location of a point instruction does not give one readable point.
    InstructionPoint,
    /// A relationship of an instruction leads to no definition, or to a document without its
    /// records.
    InstructionDocument,
    /// A table under its name before the second edition of AP209 (the practice's table 1).
    OldTable(&'static str),
    /// A `SMEARED_MATERIAL_DEFINITION`: a zone's layers as one material.
    Smeared,
    /// A basis given as a `POINT_ARRAY`.
    PointArray,
    /// A basis given by a user's own rule (`USER_DEFINED_11`).
    UserDefined,
    /// A basis of no kind the practice names, or whose placement or curve is not given.
    OtherBasis,
    /// A ply made from several materials: the one first in rank is [`Ply::material`].
    OtherMaterial,
    /// A ply that states several lengths and does not say which is its thickness, or a core
    /// whose bevelled sheets state several heights.
    Thickness,
    /// A length or ratio a ply or table states under a name that is not a thickness' or a
    /// share's, where it states neither under one: it is not taken for it.
    OtherMeasure,
    /// A measure whose unit does not say its size, or that has no number: it gives no value.
    Unit,
    /// A curve basis whose offset or sense is stated twice differently, or does not read: the
    /// basis is not read without it.
    CurveOffset,
    /// A limit ended here: more than [`MAX_LINKS`] steps to what plies or bases share, or one of
    /// the geometry reader's. What is left of this ply's values, pieces or shapes, or this basis
    /// or item, is not read. Or names of over 256 bytes would take more than 100 MB, shared as they
    /// are: what is read of the entity has none.
    TooMany,
    /// The angles one representation states differ: a ply's has no [`Orientation`] of it, a
    /// shape no [`Shape::angle`].
    Angle,
    /// The lengths a shape states differ: it has no [`Shape::length`].
    Length,
    /// The shares a percentage ply states differ: it has no [`Ply::percentage`].
    Percentage,
    /// The directions of a base surface differ: it has no [`BaseSurface::side`].
    Side,
    /// A table has several base surfaces: it has no [`LaminateTable::base_surface`].
    BaseSurface,
    /// A basis lists several directions: none is read.
    SeveralBases,
    /// Several definitions are made from a table: it has no [`LaminateTable::part`].
    Part,
    /// A laminate is made from several tables, or a percentage ply uses several: it has no
    /// [`Ply::table`].
    Table,
    /// The representation of a shape or basis stands in another by a transformation, which is
    /// not applied: its geometry is in its own coordinates, not the part's.
    Transformed,
    /// A representation of a layer that lists bodies and is in no table read: of a sequence, of
    /// a table that is a [`TableFault`] or not read, or one a layer's shape maps. The import
    /// leaves its bodies out too.
    Shape,
    /// A piece of a ply leads back to itself; it is not listed again there.
    PiecesLoop,
    /// An item of a shape of a kind that is not read (its entity name).
    Item(String),
    /// An entity that cannot be read.
    Malformed(Box<P21Error>),
}

impl UnreadKind {
    /// Why an entity was not read: a limit is not the entity's fault.
    fn of(e: P21Error) -> Self {
        if e.kind() == ErrorKind::Exhausted {
            Self::TooMany
        } else {
            Self::Malformed(Box::new(e))
        }
    }

    /// The stable name of the kind.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OldTable(_) => "composite_old_table",
            Self::Instruction(_) => "composite_instruction",
            Self::InstructionPly => "composite_instruction_ply",
            Self::InstructionOutline => "composite_instruction_outline",
            Self::InstructionFrame => "composite_instruction_frame",
            Self::InstructionPoint => "composite_instruction_point",
            Self::InstructionDocument => "composite_instruction_document",
            Self::Smeared => "composite_smeared",
            Self::PointArray => "composite_point_array",
            Self::UserDefined => "composite_user_defined",
            Self::OtherBasis => "composite_other_basis",
            Self::OtherMaterial => "composite_other_material",
            Self::Thickness => "composite_thickness",
            Self::OtherMeasure => "composite_other_measure",
            Self::Unit => "composite_unit",
            Self::CurveOffset => "composite_curve_offset",
            Self::TooMany => "composite_too_many",
            Self::Angle => "composite_angle",
            Self::Length => "composite_length",
            Self::Percentage => "composite_percentage",
            Self::Side => "composite_side",
            Self::BaseSurface => "composite_base_surface",
            Self::SeveralBases => "composite_several_bases",
            Self::Part => "composite_part",
            Self::Table => "composite_table",
            Self::Transformed => "composite_transformed",
            Self::Shape => "composite_shape",
            Self::PiecesLoop => "composite_pieces_loop",
            Self::Item(_) => "composite_item",
            Self::Malformed(_) => "composite_malformed",
        }
    }
}

impl Composites {
    /// Whether the file has nothing of a composite part, read or not.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.tables.is_empty()
            && self.instructions.is_empty()
            && self.faults.is_empty()
            && self.unread.is_empty()
    }

    /// The table that is entity `#entity`.
    #[must_use]
    pub fn table(&self, entity: u64) -> Option<&LaminateTable> {
        let at = self.tables.binary_search_by_key(&entity, |t| t.entity);
        self.tables.get(at.ok()?)
    }

    /// The entries of `table`, layer by layer.
    pub fn entries<'a>(&'a self, table: &'a LaminateTable) -> impl Iterator<Item = &'a Ply> {
        table
            .sequences
            .iter()
            .flat_map(|s| &s.entries)
            .filter_map(|&p| self.plies.get(p))
    }

    /// The angle and basis of `ply` in `table`: its only one, or of several the only one whose
    /// basis is the table's. `None` where the file states none, or does not say which, also where
    /// it states that one as two [kinds](OrientationKind). [`fibre`](Self::fibre) does not ask
    /// for the kind.
    #[must_use]
    pub fn orientation<'a>(&self, table: &LaminateTable, ply: &'a Ply) -> Option<&'a Orientation> {
        let one = measured(table, &ply.orientations)?;
        let mut kinds = ply
            .orientations
            .iter()
            .filter(|o| (o.entity, o.rosette) == (one.entity, one.rosette));
        kinds.next().filter(|_| kinds.next().is_none())
    }

    /// The direction the fibres of `ply` run in `table`, in the part's coordinates (a unit
    /// vector), where one direction holds for the whole ply: a basis given by a placement. For
    /// any other basis it depends on the point ([`Basis`]), and one that is
    /// [`transformed`](Rosette::transformed) is not in the part's coordinates: this is `None`.
    #[must_use]
    pub fn fibre(&self, table: &LaminateTable, ply: &Ply) -> Option<Vec3> {
        let o = measured(table, &ply.orientations)?;
        self.rosettes.get(o.rosette?)?.fibre(o.angle)
    }
}

/// As [`Composites::orientation`], whatever kinds it is stated as: the first of them. An angle
/// that has a basis in one relationship and none in another is the one with a basis.
///
/// It stops at the second angle on a basis of the table, and holds nothing of those it passes.
fn measured<'a>(
    table: &LaminateTable,
    of: impl IntoIterator<Item = &'a Orientation>,
) -> Option<&'a Orientation> {
    // The one on a basis of the table, and the only one there is, on any basis or none.
    let mut of_table: Option<&Orientation> = None;
    let mut only: Option<&Orientation> = None;
    let mut several = false;
    for o in of {
        let on_table = o
            .rosette
            .is_some_and(|r| table.rosettes.binary_search(&r).is_ok());
        if on_table {
            match of_table {
                None => of_table = Some(o),
                Some(p) if (p.entity, p.rosette) == (o.entity, o.rosette) => {}
                Some(_) => return None,
            }
        }
        match only {
            None => only = Some(o),
            Some(p) if p.entity != o.entity => several = true,
            Some(p) if p.rosette.is_none() => only = Some(o),
            Some(p) => several |= o.rosette.is_some() && o.rosette != p.rosette,
        }
    }
    of_table.or_else(|| only.filter(|_| !several))
}
