// Derived from solidcore `solidcore/crates/solidcore-record/src/step/product.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's
// `crates/kernel/src/step_in/mod.rs`, MIT OR Apache-2.0).
// Upstream record (verbatim from that file): The product structure of a STEP file (ISO
// 10303-41 product definitions, ISO 10303-43 representations, ISO 10303-44 assembly
// structure, ISO 10303-46 presentation) as plain data: the products and their definitions,
// the shape representations with their items and contexts, the relationships between
// representations (with or without a transformation), the assembly occurrences, and the
// colours the presentation styles give items. Read from a parsed [`Exchange`] by [`read`].
// Changes: every refusal is a typed `P21Error` naming the instance at fault (was a `String`
// with the path of entities that led to it): `EntityCause::Missing`, `WrongType`, `BadParam`
// (with the parameter's position in its record), and the new `Cycle`, or the limits
// `Limit::TooDeep` and the new `Limit::TooManyInstances`; so `entity`, `reference`, `colour_number`, `optional_direction`,
// `optional_scale`, `refs`, `colour`, `surface_style`, `styled_item`, `index_of`, `frame`,
// `read`, `impl ProductStructure::instances` and `impl ProductStructure::expand` take the
// instance and the position instead of a label; new for that: `refuse`, `bad`, `not_a`,
// `representation_of`, `impl ProductStructure::entity_of` and `Expansion` (the root whose
// expansion is too large). `height` and `check_nesting` became `impl Graph<'_>::height` and
// `impl Graph<'_>::check_nesting`, the graph carrying each node's entity id (new:
// `impl Graph<'_>::refuse`). `link_params` returns where its attributes are (`LinkParams`)
// instead of the parameters; `operator_labels` is new, so `frame` reads the operator by its
// record positions and `operator_attributes` slices by it; `representation_params` reads
// `Instance` (the pin's `Entity`); `add_styles` lost its `nested` flag to the new
// `add_style`; the relationship transformation of `read` became `transformation`; the
// let-chains in `read` and `add_styles` are nested `if let`s (edition 2021); `Exchange::in_id_order`
// is new: instances are read in id order across DATA sections, the first definition of an
// id winning, as `Exchange::get` finds it. The expansion node is `Node` (the pin's
// `Instance`, a name this crate gives the exchange's instances). Module doc without issue
// references. A refusal met through an occurrence, a mapped item, a representation map, a
// relationship, a transformation operator or a styled item is wrapped in
// `P21Error::Within` naming it (the pin prefixed the message: "occurrence #90: …");
// `read_frame` (new) is `frame`'s body, which wraps it. Lenient as the pin's kernel walk
// (row PF5012): `Graph` and its nesting checks are gone (a cycle or a too deep assembly is cut
// where `instances` expands it, which gives `Expanded` with what it left out), and a mapped
// item that cannot be read is `ItemKind::Unread` (new: `mapped_representation`).
// Every other record that cannot be read is left out and named too (row PF7478, the pin's
// kernel `index`, which skips it unsaid): `Faults` (new) and `ProductStructure::left_out`;
// `index_of` became `Faults::needed`, and a definition's formation and product are optional.
// The two items of an `ITEM_DEFINED_TRANSFORMATION` are looked for in every representation
// plainly linked to either side, as the pin does since #31491 (`plain_link_groups`), written anew
// in `product::sides`; a link that places a component joins no two, nor does any other between
// the same two (the pin joins them, and then reads crossed items as written). Where the sides
// leave the order open the two named representations are asked, and an order still open is
// `InvalidValue::ItemOrder` (the pin reads both as written); an item is read in the units of the
// representation that lists it (the pin: in the named one's).
// Construction geometry is told from the products' shapes (`construction.rs`, new):
// `link_params` reads its relationships too, `Link::construction` and
// `ProductStructure::construction` are new.
//! The product structure of a STEP file as plain data: the products and their definitions
//! (ISO 10303-41), the shape representations with their items and contexts (ISO 10303-43),
//! the relationships between representations with or without a transformation and the
//! assembly occurrences (ISO 10303-44), and the colours the presentation styles give items
//! (ISO 10303-46). Read from a parsed [`Exchange`] by [`read`].
//!
//! Nothing is composed: an occurrence's placement is the two placements of its
//! `ITEM_DEFINED_TRANSFORMATION` (or the operator of its relationship) as the file gives them,
//! and a mapped item keeps its map's origin and its own target. Forming a placement's matrix,
//! inverting it and multiplying placements down the tree are the kernel's. Lengths are in
//! millimetres (each times its representation context's length unit, the only arithmetic
//! here); directions keep the ratios the file writes; colours keep the numbers the file writes
//! (not clamped, not converted between linear and sRGB), and a pre-defined colour's RGB comes
//! from ISO 10303-46's fixed table of names.
//!
//! Cross references are indices into the vectors of [`ProductStructure`], each vector in
//! entity id order. Bodies and the items a style colours are referred to by their entity ids:
//! their topology is read elsewhere.
//!
//! Input is hostile: a record with a reference that does not exist or is not of the expected
//! kind is left out and named in [`ProductStructure::left_out`], one behaviour for every
//! record of the structure and its styles, and the rest is read; a mapped item whose map,
//! origin or target cannot be read is kept as [`ItemKind::Unread`] with its fault. An assembly that cycles or nests past
//! [`MAX_ASSEMBLY_DEPTH`] is cut where it is expanded ([`ProductStructure::instances`]), which
//! also stops past [`MAX_VISITS`] instances; what is cut is listed with its fault, the rest
//! is kept (as the pin's walk, which leaves out and goes on). Reading is linear in the file: a sub-assembly
//! shared at every level is read once, and only its expansion grows with its uses. Nothing is
//! pre-allocated from a count in the file, and every fault is a typed [`P21Error`] naming
//! the instance at fault, never a panic.

mod construction;

pub use construction::is_construction;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::P21Error;
use crate::error::{EntityCause, InvalidValue, Limit};
use crate::exchange::{Exchange, Instance, Param};
use crate::part42::geom::{P3, Placement};
use crate::part42::read::{MAX_COORD, Reader};
use crate::units::{self, Context, MissingUnits, Unit, Units, UnitsFault};

mod sides;
mod usage;
use sides::{Order, Sides};
pub use usage::{HigherUsage, UsageQuantity, occurrence_of};

type Result<T> = core::result::Result<T, P21Error>;

/// Deepest assembly nesting, and deepest chain of mapped items, read: the root is at depth 0,
/// so at most 33 levels.
pub const MAX_ASSEMBLY_DEPTH: usize = 32;
/// Most instances [`ProductStructure::instances`] expands (a sub-assembly used twice at every
/// level would otherwise grow exponentially).
pub const MAX_VISITS: usize = 100_000;

/// The product structure of a file. Every vector is in entity id order; cross references are
/// indices into them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProductStructure {
    /// Every `PRODUCT`.
    pub products: Vec<Product>,
    /// Every `PRODUCT_DEFINITION` (and `PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS`).
    pub definitions: Vec<Definition>,
    /// The representations the structure reaches: those a definition's shape uses, those a
    /// relationship or a representation map names, and every representation that lists a body or
    /// is one of construction geometry.
    pub representations: Vec<Representation>,
    /// Every `REPRESENTATION_MAP` a mapped item uses.
    pub maps: Vec<RepresentationMap>,
    /// Every relationship between two representations.
    pub links: Vec<Link>,
    /// Every assembly occurrence.
    pub occurrences: Vec<Occurrence>,
    /// The definitions no occurrence places ([`Occurrence::is_placement`]), in id order.
    pub roots: Vec<usize>,
    /// Every styled item.
    pub styles: Vec<StyledItem>,
    /// The links (indices into [`Self::links`], ascending) that place a component: those a
    /// `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` names, but for one that says it is of something
    /// other than an occurrence (a part's own shape). Such a link does not say its two
    /// representations are one shape, whether or not the occurrence it is for could be read.
    pub placing: Vec<usize>,
    /// The representations (indices into [`Self::representations`], ascending) that hold
    /// construction geometry and are no product's own shape: every
    /// `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` ([`is_construction`]), what a relationship of
    /// construction geometry names second ([`Link::construction`]), what their mapped items
    /// place, and what a relationship without a transformation says is the same as one of
    /// these. A mapped item or a relationship whose placement cannot be read counts too.
    pub construction: Vec<usize>,
    /// The mapped items ([`ItemKind::Unread`]) and the relationships
    /// ([`Self::left_out`]) that name two representations but not, in a way that can be read,
    /// where one is in the other, by the representation they start from. None places a
    /// component.
    pub unlocated: Vec<Unlocated>,
    /// What the file gets wrong, in the order of the records at fault: a record left out
    /// (a relationship, an occurrence, a shape or placement of one, a styled item), an item a
    /// representation lists that is not in the file, or a definition kept without its product.
    /// Each is the fault within that record ([`P21Error::Within`]). The rest is read, as the
    /// pin's kernel walk does (`step_in/mod.rs`, `index`, which passes over them unsaid).
    pub left_out: Vec<P21Error>,
}

/// `PRODUCT`.
#[derive(Clone, Debug, PartialEq)]
pub struct Product {
    /// The entity id.
    pub entity: u64,
    /// Its `id` attribute.
    pub id: String,
    /// Its `name`.
    pub name: String,
    /// Its `description` (empty when `$`).
    pub description: String,
}

/// `PRODUCT_DEFINITION` (or `PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS`): a version of a
/// product, with its shape.
#[derive(Clone, Debug, PartialEq)]
pub struct Definition {
    /// The entity id.
    pub entity: u64,
    /// Its `id` attribute.
    pub id: String,
    /// Its `description` (empty when `$`).
    pub description: String,
    /// The `PRODUCT_DEFINITION_FORMATION` it defines (entity id); `None` where the file has
    /// none, which [`ProductStructure::left_out`] says.
    pub formation: Option<u64>,
    /// That formation's `id`, the product's revision (empty when `$`).
    pub revision: String,
    /// That formation's `description` (empty when `$`).
    pub formation_description: String,
    /// The product of that formation (index into [`ProductStructure::products`]); `None` where
    /// the file has none, which [`ProductStructure::left_out`] says.
    pub product: Option<usize>,
    /// The representations a `SHAPE_DEFINITION_REPRESENTATION` gives its shape (indices into
    /// [`ProductStructure::representations`]), in the order of those entities.
    pub shapes: Vec<usize>,
}

/// A representation (`SHAPE_REPRESENTATION`, `ADVANCED_BREP_SHAPE_REPRESENTATION`, …).
#[derive(Clone, Debug, PartialEq)]
pub struct Representation {
    /// The entity id.
    pub entity: u64,
    /// The entity type (the first record's, for a complex instance).
    pub kind: String,
    /// Its `name`.
    pub name: String,
    /// Its items, in the file's order.
    pub items: Vec<Item>,
    /// Its representation context (entity id), if the file gives one.
    pub context: Option<u64>,
    /// That context's units and uncertainty, as the file names them: [`Unit::Missing`] when it
    /// names none, and nothing assumed. The representations of one context share it.
    pub units: Arc<Context>,
}

/// An item of a representation.
#[derive(Clone, Debug, PartialEq)]
pub struct Item {
    /// The entity id.
    pub entity: u64,
    /// Its `name` (empty when it has none).
    pub name: String,
    /// What it is.
    pub kind: ItemKind,
}

/// What a representation item is.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ItemKind {
    /// A body, read by the topology reader from its entity id.
    Body(BodyKind),
    /// `MAPPED_ITEM`: the map's representation, placed.
    Mapped {
        /// The map (index into [`ProductStructure::maps`]).
        map: usize,
        /// Its `mapping_target`, in this representation's units: where the map's origin goes.
        target: Frame,
    },
    /// `MAPPED_ITEM` whose map, mapped representation, origin or target cannot be read, with
    /// the fault (within the item). It is left out and the rest of the structure read: the
    /// pin's walk says "mapped item #n: …" and goes on (kernel `step_in/mod.rs`, `rep_bodies`).
    Unread(Box<P21Error>),
    /// Anything else (a placement, a curve set, …): its entity type.
    Other(String),
}

/// The kinds of body a representation lists.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyKind {
    /// `MANIFOLD_SOLID_BREP`.
    ManifoldSolidBrep,
    /// `BREP_WITH_VOIDS`.
    BrepWithVoids,
    /// `FACETED_BREP`.
    FacetedBrep,
    /// `SHELL_BASED_SURFACE_MODEL`.
    ShellBasedSurfaceModel,
    /// `FACE_BASED_SURFACE_MODEL`.
    FaceBasedSurfaceModel,
    /// `BLOCK`.
    Block,
    /// `RIGHT_CIRCULAR_CYLINDER`.
    RightCircularCylinder,
    /// `RIGHT_CIRCULAR_CONE`.
    RightCircularCone,
    /// `SPHERE`.
    Sphere,
    /// `TORUS`.
    Torus,
    /// `RIGHT_ANGULAR_WEDGE`.
    RightAngularWedge,
    /// `EXTRUDED_AREA_SOLID`.
    ExtrudedAreaSolid,
    /// `EXTRUDED_FACE_SOLID`.
    ExtrudedFaceSolid,
    /// `REVOLVED_AREA_SOLID`.
    RevolvedAreaSolid,
    /// `REVOLVED_FACE_SOLID`.
    RevolvedFaceSolid,
    /// `CSG_SOLID`: the solid of a tree.
    CsgSolid,
    /// `SOLID_REPLICA`: a copy of another solid.
    SolidReplica,
    /// `SWEPT_DISK_SOLID`: a disc or a ring moved along a curve.
    SweptDiskSolid,
}

impl BodyKind {
    /// Whether the file gives such a body by its construction alone: it has no shells, and
    /// [`Reader::solid`](crate::part42::read::Reader::solid) reads what it is made of.
    #[must_use]
    pub const fn is_constructed(self) -> bool {
        match self {
            Self::ManifoldSolidBrep
            | Self::BrepWithVoids
            | Self::FacetedBrep
            | Self::ShellBasedSurfaceModel
            | Self::FaceBasedSurfaceModel => false,
            Self::Block
            | Self::RightCircularCylinder
            | Self::RightCircularCone
            | Self::Sphere
            | Self::Torus
            | Self::RightAngularWedge
            | Self::ExtrudedAreaSolid
            | Self::ExtrudedFaceSolid
            | Self::RevolvedAreaSolid
            | Self::RevolvedFaceSolid
            | Self::CsgSolid
            | Self::SolidReplica
            | Self::SweptDiskSolid => true,
        }
    }
}

/// `REPRESENTATION_MAP`: a representation that mapped items place.
#[derive(Clone, Debug, PartialEq)]
pub struct RepresentationMap {
    /// The entity id.
    pub entity: u64,
    /// Its `mapping_origin`, in the mapped representation's units.
    pub origin: Frame,
    /// The mapped representation (index into [`ProductStructure::representations`]).
    pub representation: usize,
}

/// A placement as the file gives it.
///
/// ISO 10303-43 places a mapped item (and an `ITEM_DEFINED_TRANSFORMATION`) by the map that
/// takes the origin frame onto the target frame. Forming it is the kernel's.
#[derive(Clone, Debug, PartialEq)]
pub enum Frame {
    /// `AXIS2_PLACEMENT_3D`, or an `AXIS2_PLACEMENT_2D` (the placement in the XY plane it is).
    Placement(Placement),
    /// `CARTESIAN_TRANSFORMATION_OPERATOR_3D` or its `_NON_UNIFORM` subtype.
    Operator(Operator),
}

/// `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (and `_NON_UNIFORM`), as the file writes it.
///
/// ISO 10303-42 makes the operator's axes from the three directions (an absent one from the
/// others and the global axes) and scales them by `scale` (absent: 1), `scale2` and `scale3`
/// (absent: `scale`). That construction is the kernel's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Operator {
    /// `axis1` as written (not normalised).
    pub axis1: Option<P3>,
    /// `axis2` as written.
    pub axis2: Option<P3>,
    /// `axis3` as written.
    pub axis3: Option<P3>,
    /// `local_origin`, in millimetres.
    pub origin: P3,
    /// `scale` as written (never zero).
    pub scale: Option<f64>,
    /// `scale2` of a non-uniform operator.
    pub scale2: Option<f64>,
    /// `scale3` of a non-uniform operator.
    pub scale3: Option<f64>,
}

/// A relationship between two representations: `SHAPE_REPRESENTATION_RELATIONSHIP` (or
/// `REPRESENTATION_RELATIONSHIP`), with or without `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`,
/// or one of construction geometry.
#[derive(Clone, Debug, PartialEq)]
pub struct Link {
    /// The entity id.
    pub entity: u64,
    /// `rep_1` (index into [`ProductStructure::representations`]).
    pub rep_1: usize,
    /// `rep_2`.
    pub rep_2: usize,
    /// The transformation, when the relationship has one.
    pub transformation: Option<Transformation>,
    /// Whether it is a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP` (or the tessellated
    /// kind): `rep_2` is construction geometry of `rep_1`, not the same shape.
    pub construction: bool,
}

/// A mapped item or a relationship whose placement cannot be read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Unlocated {
    /// The mapped item or the relationship (entity id).
    pub entity: u64,
    /// The representation that lists the item, or `rep_1` (index into
    /// [`ProductStructure::representations`]).
    pub from: usize,
    /// The representation it maps, or `rep_2`.
    pub to: usize,
}

/// The `transformation_operator` of a relationship with transformation.
#[derive(Clone, Debug, PartialEq)]
pub enum Transformation {
    /// `ITEM_DEFINED_TRANSFORMATION`: `item_1` (of `rep_1`) is placed onto `item_2` (of `rep_2`),
    /// each read in the units of the representation that lists it.
    ///
    /// `item_1` is always the item of `rep_1` and `item_2` that of `rep_2`. A file that lists
    /// `transform_item_1` in `rep_2`'s items and `transform_item_2` in `rep_1`'s (a
    /// non-conformant writing some exporters use) has its two items swapped on reading. An item
    /// listed in a representation that a relationship without a transformation links to `rep_1`
    /// or `rep_2`, directly or through others, is listed on that side too. Its lengths are in that
    /// one's units, unless `rep_1` or `rep_2` itself lists it. Of several that list it those
    /// that name a length unit count; if none does, the unit of `rep_1` or `rep_2` holds, and if
    /// two name different ones, and the item has a length, the relationship is left out with
    /// [`InvalidValue::ItemUnits`](crate::error::InvalidValue::ItemUnits).
    ///
    /// The exceptions:
    /// - A relationship that places a component links no two representations so, nor does any
    ///   other between the same two.
    /// - Where links join `rep_1` and `rep_2` all the same, by way of a third, only what these
    ///   two list themselves is asked.
    /// - So it is where the two sides leave the order open (each lists both items, say). If
    ///   `rep_1` and `rep_2` then have both items crossed, they are, also where one of them lists
    ///   both; if only one of the items says so and the other is not listed where crossing
    ///   puts it, it may be an origin that both products use, and the relationship is left out
    ///   with [`InvalidValue::ItemOrder`](crate::error::InvalidValue::ItemOrder).
    /// - Items about which the lists say nothing at all are read as written.
    Items {
        /// The entity id.
        entity: u64,
        /// The item that lives in `rep_1`, in mm.
        item_1: Frame,
        /// The item that lives in `rep_2`, in mm.
        item_2: Frame,
    },
    /// A placement or an operator, in `rep_2`'s units.
    Frame(Frame),
}

/// The kinds of assembly occurrence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum OccurrenceKind {
    /// `NEXT_ASSEMBLY_USAGE_OCCURRENCE`.
    NextAssemblyUsage,
    /// `ASSEMBLY_COMPONENT_USAGE`, or a `QUANTIFIED_ASSEMBLY_COMPONENT_USAGE` that is no more than
    /// one ([`Occurrence::quantity`]).
    AssemblyComponentUsage,
    /// `SPECIFIED_HIGHER_USAGE_OCCURRENCE`: names one placement of a component more than one level
    /// down ([`Occurrence::higher`]) and is none of its own ([`Occurrence::is_placement`]).
    SpecifiedHigherUsage,
}

/// An assembly occurrence: one use of a definition (the child) in another (the parent).
#[derive(Clone, Debug, PartialEq)]
pub struct Occurrence {
    /// The entity id.
    pub entity: u64,
    /// The entity type.
    pub kind: OccurrenceKind,
    /// Its `id` attribute.
    pub id: String,
    /// Its `name`.
    pub name: String,
    /// Its `description` (empty when `$`).
    pub description: String,
    /// `relating_product_definition` (index into [`ProductStructure::definitions`]).
    pub parent: usize,
    /// `related_product_definition`.
    pub child: usize,
    /// Its `reference_designator`, when it has one.
    pub reference_designator: Option<String>,
    /// The two usages it combines, of an [`OccurrenceKind::SpecifiedHigherUsage`] and only of one.
    /// `None` of one whose usages are no path to its component, which is kept only where nothing
    /// else brings the component into the tree: it is then a usage like the others, and
    /// [`ProductStructure::left_out`] says what is wrong with it.
    pub higher: Option<HigherUsage>,
    /// How much of the child it is for, when it says so: it is one node of the tree all the same.
    pub quantity: Option<UsageQuantity>,
    /// The relationships a `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` gives it (indices into
    /// [`ProductStructure::links`]), in the order of those entities.
    pub placements: Vec<usize>,
}

/// One node of the expanded assembly tree ([`ProductStructure::instances`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Node {
    /// The definition placed (index into [`ProductStructure::definitions`]).
    pub definition: usize,
    /// The occurrence that places it (`None` for a root).
    pub occurrence: Option<usize>,
    /// The node of its parent (index into the expansion; `None` for a root).
    pub parent: Option<usize>,
}

/// `STYLED_ITEM` (or `OVER_RIDING_STYLED_ITEM`): the styles of one item.
#[derive(Clone, Debug, PartialEq)]
pub struct StyledItem {
    /// The entity id.
    pub entity: u64,
    /// Its `name`.
    pub name: String,
    /// The item it styles (entity id: a body, a face, a mapped item, …).
    pub item: u64,
    /// The styled item it overrides (entity id), for an `OVER_RIDING_STYLED_ITEM`.
    pub overrides: Option<u64>,
    /// Its surface styles (`SURFACE_STYLE_USAGE`), in the file's order.
    pub surface: Vec<SurfaceStyle>,
    /// The colours of its curve styles (`CURVE_STYLE`), in the file's order.
    pub curve: Vec<Colour>,
}

/// Which side of a surface a style is for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// `.POSITIVE.`
    Positive,
    /// `.NEGATIVE.`
    Negative,
    /// `.BOTH.` (or anything else).
    Both,
}

/// `SURFACE_STYLE_USAGE` and what its `SURFACE_SIDE_STYLE` says about colour.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceStyle {
    /// The side.
    pub side: Side,
    /// The first `FILL_AREA_STYLE_COLOUR` of its `SURFACE_STYLE_FILL_AREA`.
    pub fill: Option<Colour>,
    /// The colour of its first `SURFACE_STYLE_RENDERING` (or `_WITH_PROPERTIES`).
    pub rendering: Option<Colour>,
    /// The first `SURFACE_STYLE_TRANSPARENT` of that rendering, as written (0 opaque, 1
    /// invisible).
    pub transparency: Option<f64>,
}

/// A colour as the file gives it.
#[derive(Clone, Debug, PartialEq)]
pub enum Colour {
    /// `COLOUR_RGB`: the three numbers as written (ISO 10303-46: each in 0..1; not clamped here).
    Rgb {
        /// Its `name`.
        name: String,
        /// Red, green and blue.
        rgb: [f64; 3],
    },
    /// `DRAUGHTING_PRE_DEFINED_COLOUR`: its name, and the RGB ISO 10303-46 gives that name
    /// (`None` for a name it does not define).
    PreDefined {
        /// Its `name`.
        name: String,
        /// Red, green and blue of the name.
        rgb: Option<[f64; 3]>,
    },
}

/// The RGB of a pre-defined colour name (ISO 10303-46, `pre_defined_colour`).
#[must_use]
pub fn pre_defined_rgb(name: &str) -> Option<[f64; 3]> {
    Some(match name {
        "red" => [1.0, 0.0, 0.0],
        "green" => [0.0, 1.0, 0.0],
        "blue" => [0.0, 0.0, 1.0],
        "yellow" => [1.0, 1.0, 0.0],
        "magenta" => [1.0, 0.0, 1.0],
        "cyan" => [0.0, 1.0, 1.0],
        "black" => [0.0, 0.0, 0.0],
        "white" => [1.0, 1.0, 1.0],
        _ => return None,
    })
}

/// What a shape definition representation or a context dependent shape representation names.
const PROPERTY: &str = "PRODUCT_DEFINITION_SHAPE or PROPERTY_DEFINITION";

fn refuse<T>(id: u64, cause: EntityCause) -> Result<T> {
    Err(P21Error::entity(id, cause))
}

fn bad(id: u64, index: usize, expected: &'static str) -> P21Error {
    P21Error::entity(id, EntityCause::BadParam { index, expected })
}

fn entity(ex: &Exchange, id: u64) -> Result<&Instance> {
    ex.get(id)
        .ok_or_else(|| P21Error::entity(id, EntityCause::Missing))
}

/// The refusal of `#id` where `what` was needed: missing, or of another type.
fn not_a(ex: &Exchange, id: u64, what: &'static str) -> P21Error {
    match ex.get(id) {
        None => P21Error::entity(id, EntityCause::Missing),
        Some(e) => P21Error::entity(
            id,
            EntityCause::WrongType {
                expected: what,
                found: e.name().to_owned(),
            },
        ),
    }
}

/// Parameter `index` of `#id`'s record `p`, a reference.
fn reference(id: u64, p: &[Param], index: usize) -> Result<u64> {
    p.get(index)
        .and_then(Param::as_ref_id)
        .ok_or_else(|| bad(id, index, "an entity reference"))
}

/// A string attribute; `$`, or anything that is not a string, is empty.
fn text(p: Option<&Param>) -> String {
    p.and_then(Param::as_str).unwrap_or("").to_string()
}

fn colour_number(id: u64, p: &[Param], index: usize) -> Result<f64> {
    p.get(index)
        .and_then(Param::as_f64)
        .filter(|x| x.abs() < MAX_COORD)
        .ok_or_else(|| bad(id, index, "a number smaller than 1e9 in size"))
}

/// The name, items and context of a representation entity: a simple `…REPRESENTATION`,
/// `DRAUGHTING_MODEL` (a representation subtype a relationship may name) or
/// `TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS`, or a complex
/// instance's `REPRESENTATION` record, else its first record named `…REPRESENTATION` with three
/// parameters.
#[must_use]
pub fn representation_params(e: &Instance) -> Option<&[Param]> {
    if e.is_complex() {
        e.record("REPRESENTATION").or_else(|| {
            e.records()
                .iter()
                .find(|r| r.name.ends_with("REPRESENTATION") && r.params.len() >= 3)
                .map(|r| r.params.as_slice())
        })
    } else if e.name().ends_with("REPRESENTATION")
        || matches!(
            e.name(),
            "DRAUGHTING_MODEL" | "TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS"
        )
    {
        Some(e.params())
    } else {
        None
    }
}

/// [`representation_params`] of `#id`, whose items are a list, or its refusal.
fn representation_of(id: u64, e: &Instance) -> Result<&[Param]> {
    let p = representation_params(e).ok_or_else(|| {
        P21Error::entity(
            id,
            EntityCause::WrongType {
                expected: "a representation",
                found: e.name().to_owned(),
            },
        )
    })?;
    refs(id, p, 1).map(|_| p)
}

/// Parameter `index` of `#id`'s record `p`: a representation of the file.
fn representation_ref(ex: &Exchange, id: u64, p: &[Param], index: usize) -> Result<u64> {
    let rep = reference(id, p, index)?;
    representation_of(rep, entity(ex, rep)?)?;
    Ok(rep)
}

/// The kind of body an entity type names, if it is one a representation lists as a body. That of
/// an instance, which may be of several types, is [`body_of`]'s.
#[must_use]
pub fn body_kind(name: &str) -> Option<BodyKind> {
    match name {
        "MANIFOLD_SOLID_BREP" => Some(BodyKind::ManifoldSolidBrep),
        "BREP_WITH_VOIDS" => Some(BodyKind::BrepWithVoids),
        "FACETED_BREP" => Some(BodyKind::FacetedBrep),
        "SHELL_BASED_SURFACE_MODEL" => Some(BodyKind::ShellBasedSurfaceModel),
        "FACE_BASED_SURFACE_MODEL" => Some(BodyKind::FaceBasedSurfaceModel),
        "BLOCK" => Some(BodyKind::Block),
        "RIGHT_CIRCULAR_CYLINDER" => Some(BodyKind::RightCircularCylinder),
        "RIGHT_CIRCULAR_CONE" => Some(BodyKind::RightCircularCone),
        "SPHERE" => Some(BodyKind::Sphere),
        "TORUS" => Some(BodyKind::Torus),
        "RIGHT_ANGULAR_WEDGE" => Some(BodyKind::RightAngularWedge),
        "EXTRUDED_AREA_SOLID" => Some(BodyKind::ExtrudedAreaSolid),
        "EXTRUDED_FACE_SOLID" => Some(BodyKind::ExtrudedFaceSolid),
        "REVOLVED_AREA_SOLID" => Some(BodyKind::RevolvedAreaSolid),
        "REVOLVED_FACE_SOLID" => Some(BodyKind::RevolvedFaceSolid),
        "CSG_SOLID" => Some(BodyKind::CsgSolid),
        "SOLID_REPLICA" => Some(BodyKind::SolidReplica),
        "SWEPT_DISK_SOLID" => Some(BodyKind::SweptDiskSolid),
        _ => None,
    }
}

/// The types of a body given by its shells, a type before the one it is a kind of.
const BY_SHELLS: [&str; 5] = [
    "BREP_WITH_VOIDS",
    "FACETED_BREP",
    "MANIFOLD_SOLID_BREP",
    "SHELL_BASED_SURFACE_MODEL",
    "FACE_BASED_SURFACE_MODEL",
];

/// The kind of body the instance `e` is, if it is one a representation lists as a body.
///
/// A complex instance names all its types, in the order of the alphabet: one of a body given by its
/// shells is that body wherever the type stands, and one with voids is that also where it is
/// faceted. Any other is read by its first type.
#[must_use]
pub fn body_of(e: &Instance) -> Option<BodyKind> {
    let by_shells = || BY_SHELLS.into_iter().find(|name| e.has(name));
    e.is_complex()
        .then(by_shells)
        .flatten()
        .or_else(|| Some(e.name()))
        .and_then(body_kind)
}

/// The name of the representation item `e`: its first attribute, or where that is no text the one of
/// its `REPRESENTATION_ITEM`, as in an instance of several types.
fn item_name(e: &Instance) -> String {
    let first = e.params().first().filter(|p| p.as_str().is_some());
    text(first.or_else(|| e.record("REPRESENTATION_ITEM")?.first()))
}

/// The kind of assembly occurrence an entity type names, if it is one [`read`] takes. That of an
/// instance, which may be of several types, is [`occurrence_of`]'s.
#[must_use]
pub fn occurrence_kind(name: &str) -> Option<OccurrenceKind> {
    match name {
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => Some(OccurrenceKind::NextAssemblyUsage),
        "ASSEMBLY_COMPONENT_USAGE" | "QUANTIFIED_ASSEMBLY_COMPONENT_USAGE" => {
            Some(OccurrenceKind::AssemblyComponentUsage)
        }
        "SPECIFIED_HIGHER_USAGE_OCCURRENCE" => Some(OccurrenceKind::SpecifiedHigherUsage),
        _ => None,
    }
}

/// Whether an entity type is a product definition, as [`read`] takes them
/// ([`ProductStructure::definitions`]).
#[must_use]
pub fn is_definition(name: &str) -> bool {
    matches!(
        name,
        "PRODUCT_DEFINITION" | "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"
    )
}

/// Where a relationship's attributes are: the record holding `rep_1` (at 2) and `rep_2` (at
/// 3), and the record and position of its transformation operator, when it has one.
struct LinkParams<'a> {
    reps: &'a [Param],
    operator: Option<(&'a [Param], usize)>,
}

/// The [`LinkParams`] of a relationship between representations, or `None` when `e` is not
/// one.
fn link_params(e: &Instance) -> Option<LinkParams<'_>> {
    if e.is_complex() {
        let reps = e.record("REPRESENTATION_RELATIONSHIP")?;
        let operator = e
            .record("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
            .filter(|r| !r.is_empty())
            .map(|r| (r, 0));
        return Some(LinkParams { reps, operator });
    }
    let p = e.params();
    match e.name() {
        "SHAPE_REPRESENTATION_RELATIONSHIP" | "REPRESENTATION_RELATIONSHIP" => Some(LinkParams {
            reps: p,
            operator: None,
        }),
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" => Some(LinkParams {
            reps: p,
            operator: p.get(4).map(|_| (p, 4)),
        }),
        _ if construction::ties(e) => Some(LinkParams {
            reps: p,
            operator: None,
        }),
        _ => None,
    }
}

/// An optional direction of an operator: `$` or `*` is none.
fn optional_direction(
    reader: &Reader<'_>,
    id: u64,
    p: &[Param],
    index: usize,
) -> Result<Option<P3>> {
    match p.get(index) {
        None | Some(Param::Unset | Param::Derived) => Ok(None),
        Some(Param::Ref(d)) => Ok(Some(reader.direction(*d)?)),
        Some(_) => Err(bad(id, index, "a direction")),
    }
}

/// An optional scale of an operator: `$` or `*` is none; zero or a number not finite is
/// refused. Any other size is read: a scale is a ratio, not a length, and whether the maps it
/// takes part in stay finite is the placement's to say (PF3203).
fn optional_scale(id: u64, p: &[Param], index: usize) -> Result<Option<f64>> {
    match p.get(index) {
        None | Some(Param::Unset | Param::Derived) => Ok(None),
        Some(v) => v
            .as_f64()
            .filter(|x| *x != 0.0 && x.is_finite())
            .map(Some)
            .ok_or_else(|| bad(id, index, "a finite number other than zero")),
    }
}

/// How many labels a `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (or `_NON_UNIFORM`) writes before
/// `axis1`; see [`operator_attributes`].
fn operator_labels(e: &Instance) -> usize {
    let p = e.params();
    let with_description = if e.name().ends_with("NON_UNIFORM") {
        9
    } else {
        7
    };
    match p.get(1) {
        Some(Param::Ref(_)) => 1,
        Some(Param::Unset | Param::Derived) if p.len() + 1 == with_description => 1,
        // The pin's #24325: all three labels, one parameter more and the third no reference.
        _ if p.len() == with_description + 1 && !matches!(p.get(2), Some(Param::Ref(_))) => 3,
        _ => 2,
    }
}

/// The attributes of a `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (or `_NON_UNIFORM`) from `axis1`
/// on: `axis1, axis2, local_origin, scale, axis3` (then `scale2, scale3`).
///
/// Writers put one, two or three labels before them. The operator inherits a name from
/// `representation_item` and a name and an optional description from
/// `functionally_defined_transformation` (ISO 10303-43). Most files write a name and the
/// description (`'','',#1,...`); some write the name only (`'',#1,...`), and some all three
/// (`'','','',#1,...`, the pin's #24325). The second parameter says which: a reference is
/// `axis1`, anything else the description. When it is unset (`$` or `*`), the count says: the
/// form without the description has one parameter fewer. A form one parameter longer whose
/// third parameter is not a reference either has all three labels.
#[must_use]
pub fn operator_attributes(e: &Instance) -> &[Param] {
    e.params().get(operator_labels(e)..).unwrap_or_default()
}

/// The units to read the frames of a representation in `ctx`: its length unit, or the
/// length of `assume` when the context names none. A frame reads no plane angle, so the angle
/// factor is NaN: any use of it would show.
fn frame_units(ctx: &Context, assume: Option<Units>) -> std::result::Result<Units, EntityCause> {
    let len = match ctx.length {
        Unit::Named(len) => len,
        Unit::Missing => assume
            .map(|a| a.len)
            .ok_or(EntityCause::Units(UnitsFault::Missing(MissingUnits {
                length: true,
                angle: false,
            })))?,
        Unit::Conflicting => {
            return Err(EntityCause::Units(UnitsFault::Conflicting(MissingUnits {
                length: true,
                angle: false,
            })));
        }
    };
    Ok(Units { len, ang: f64::NAN })
}

/// The `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (or `_NON_UNIFORM`) `#id`, in `units`: what a
/// `CURVE_REPLICA` or a `SURFACE_REPLICA` moves its parent by (the pin's `Reader::transform`).
pub(crate) fn operator(ex: &Exchange, id: u64, units: Units) -> Result<Operator> {
    match frame(ex, id, Ok(units))? {
        Frame::Operator(o) => Ok(o),
        Frame::Placement(_) => refuse(
            id,
            EntityCause::WrongType {
                expected: "a cartesian transformation operator",
                found: entity(ex, id)?.name().to_owned(),
            },
        ),
    }
}

/// A placement or a transformation operator, in `units`.
fn frame(ex: &Exchange, id: u64, units: std::result::Result<Units, EntityCause>) -> Result<Frame> {
    read_frame(ex, id, units).map_err(|e| e.within(id))
}

fn read_frame(
    ex: &Exchange,
    id: u64,
    units: std::result::Result<Units, EntityCause>,
) -> Result<Frame> {
    let e = entity(ex, id)?;
    if !matches!(
        e.name(),
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D"
            | "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM"
            | "AXIS2_PLACEMENT_3D"
            | "AXIS2_PLACEMENT_2D"
    ) {
        return refuse(
            id,
            EntityCause::WrongType {
                expected: "a placement or a cartesian transformation operator",
                found: e.name().to_owned(),
            },
        );
    }
    let units = units.map_err(|c| P21Error::entity(id, c))?;
    let reader = Reader::new(ex, units);
    match e.name() {
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D"
        | "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM" => {
            // Positions are the record's: `axis1` is at `at`.
            let at = operator_labels(e);
            let p = e.params();
            let non_uniform = e.name().ends_with("NON_UNIFORM");
            let scale = |k| {
                if non_uniform {
                    optional_scale(id, p, at + k)
                } else {
                    Ok(None)
                }
            };
            Ok(Frame::Operator(Operator {
                axis1: optional_direction(&reader, id, p, at)?,
                axis2: optional_direction(&reader, id, p, at + 1)?,
                origin: reader.point(reference(id, p, at + 2)?)?,
                scale: optional_scale(id, p, at + 3)?,
                axis3: optional_direction(&reader, id, p, at + 4)?,
                scale2: scale(5)?,
                scale3: scale(6)?,
            }))
        }
        "AXIS2_PLACEMENT_3D" | "AXIS2_PLACEMENT_2D" => Ok(Frame::Placement(reader.frame(id)?)),
        _ => unreachable!("the instance was checked to be a frame above"),
    }
}

/// A colour entity: `COLOUR_RGB` or `DRAUGHTING_PRE_DEFINED_COLOUR`; any other kind is none.
fn colour(ex: &Exchange, id: u64) -> Result<Option<Colour>> {
    let e = entity(ex, id)?;
    let p = e.params();
    match e.name() {
        "COLOUR_RGB" => Ok(Some(Colour::Rgb {
            name: text(p.first()),
            rgb: [
                colour_number(id, p, 1)?,
                colour_number(id, p, 2)?,
                colour_number(id, p, 3)?,
            ],
        })),
        "DRAUGHTING_PRE_DEFINED_COLOUR" => {
            let name = text(p.first());
            let rgb = pre_defined_rgb(&name);
            Ok(Some(Colour::PreDefined { name, rgb }))
        }
        _ => Ok(None),
    }
}

/// The references of list parameter `index` of `#id`'s record `p`.
fn refs(id: u64, p: &[Param], index: usize) -> Result<impl Iterator<Item = u64> + '_> {
    let list = p
        .get(index)
        .and_then(Param::as_list)
        .ok_or_else(|| bad(id, index, "a list"))?;
    Ok(list.iter().filter_map(Param::as_ref_id))
}

/// A `SURFACE_STYLE_USAGE` `#id`'s side and its side style's colours.
fn surface_style(ex: &Exchange, id: u64, usage: &Instance) -> Result<SurfaceStyle> {
    let p = usage.params();
    let side = match p.first().and_then(Param::as_enum) {
        Some("POSITIVE") => Side::Positive,
        Some("NEGATIVE") => Side::Negative,
        _ => Side::Both,
    };
    let mut out = SurfaceStyle {
        side,
        fill: None,
        rendering: None,
        transparency: None,
    };
    let side_id = reference(id, p, 1)?;
    let side_style = entity(ex, side_id)?;
    if side_style.name() != "SURFACE_SIDE_STYLE" {
        return Ok(out);
    }
    for el in refs(side_id, side_style.params(), 1)? {
        let element = entity(ex, el)?;
        let ep = element.params();
        match element.name() {
            "SURFACE_STYLE_FILL_AREA" if out.fill.is_none() => {
                let fill_id = reference(el, ep, 0)?;
                let fill = entity(ex, fill_id)?;
                for c in refs(fill_id, fill.params(), 1)? {
                    let fc = entity(ex, c)?;
                    if fc.name() == "FILL_AREA_STYLE_COLOUR" {
                        out.fill = colour(ex, reference(c, fc.params(), 1)?)?;
                        if out.fill.is_some() {
                            break;
                        }
                    }
                }
            }
            "SURFACE_STYLE_RENDERING" | "SURFACE_STYLE_RENDERING_WITH_PROPERTIES"
                if out.rendering.is_none() =>
            {
                out.rendering = colour(ex, reference(el, ep, 1)?)?;
                if element.name() == "SURFACE_STYLE_RENDERING_WITH_PROPERTIES" {
                    for prop in refs(el, ep, 2)? {
                        let pe = entity(ex, prop)?;
                        if pe.name() == "SURFACE_STYLE_TRANSPARENT" {
                            out.transparency = Some(colour_number(prop, pe.params(), 0)?);
                            break;
                        }
                    }
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

/// The styles `#id` gives, added to `out`: a `PRESENTATION_STYLE_ASSIGNMENT` (or
/// `PRESENTATION_STYLE_BY_CONTEXT`) gives its styles, followed one level; a style the styled
/// item lists directly gives itself.
fn add_styles(ex: &Exchange, id: u64, out: &mut StyledItem) -> Result<()> {
    let e = entity(ex, id)?;
    match e.name() {
        "PRESENTATION_STYLE_ASSIGNMENT" | "PRESENTATION_STYLE_BY_CONTEXT" => {
            for s in refs(id, e.params(), 0)? {
                add_style(ex, s, entity(ex, s)?, out)?;
            }
            Ok(())
        }
        _ => add_style(ex, id, e, out),
    }
}

/// A surface style usage or curve style `#id`, added to `out`; anything else adds nothing.
fn add_style(ex: &Exchange, id: u64, e: &Instance, out: &mut StyledItem) -> Result<()> {
    match e.name() {
        "SURFACE_STYLE_USAGE" => out.surface.push(surface_style(ex, id, e)?),
        "CURVE_STYLE" => {
            if let Some(c) = e.params().get(3).and_then(Param::as_ref_id)
                && let Some(c) = colour(ex, c)?
            {
                out.curve.push(c);
            }
        }
        _ => {}
    }
    Ok(())
}

fn styled_item(ex: &Exchange, id: u64, e: &Instance) -> Result<Option<StyledItem>> {
    let (p, overrides) = match e.name() {
        "STYLED_ITEM" if !e.is_complex() => (e.params(), None),
        "OVER_RIDING_STYLED_ITEM" | "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" => {
            let p = e.params();
            (p, p.get(3).and_then(Param::as_ref_id))
        }
        _ => return Ok(None),
    };
    let item = reference(id, p, 2)?;
    entity(ex, item)?;
    if let Some(o) = overrides {
        entity(ex, o)?;
    }
    let mut out = StyledItem {
        entity: id,
        name: text(p.first()),
        item,
        overrides,
        surface: Vec::new(),
        curve: Vec::new(),
    };
    for s in refs(id, p, 1)? {
        add_styles(ex, s, &mut out)?;
    }
    Ok(Some(out))
}

/// The records that could not be read, each with its fault within it.
#[derive(Default)]
struct Faults(BTreeMap<u64, P21Error>);

impl Faults {
    /// The value read, or `None` and the fault kept for record `#id` (its first).
    fn keep<T>(&mut self, id: u64, read: Result<T>) -> Option<T> {
        read.map_err(|e| self.0.entry(id).or_insert_with(|| e.within(id)))
            .ok()
    }

    /// The value `map` holds for `#id`, or why there is none: its own fault where it was left
    /// out, else [`not_a`] `what`.
    fn needed<T: Copy>(
        &self,
        ex: &Exchange,
        map: &BTreeMap<u64, T>,
        id: u64,
        what: &'static str,
    ) -> Result<T> {
        map.get(&id).copied().ok_or_else(|| {
            self.0
                .get(&id)
                .cloned()
                .unwrap_or_else(|| not_a(ex, id, what))
        })
    }
}

/// The map (`REPRESENTATION_MAP`) mapped item `#item` uses and the representation it maps,
/// both checked to be what they are named.
fn mapped_representation(ex: &Exchange, item: u64, ie: &Instance) -> Result<(u64, u64)> {
    let map = reference(item, ie.params(), 1)?;
    let me = entity(ex, map)?;
    if me.name() != "REPRESENTATION_MAP" {
        return Err(not_a(ex, map, "REPRESENTATION_MAP"));
    }
    Ok((map, representation_ref(ex, map, me.params(), 1)?))
}

/// The context representation `#rep` names, if it names one.
fn context_id(ex: &Exchange, rep: u64) -> Option<u64> {
    representation_params(ex.get(rep)?)?
        .get(2)
        .and_then(Param::as_ref_id)
}

/// The transformation of relationship `#id` between `rep_1` and `rep_2` (indices into
/// `out.representations`), whose operator is parameter `index` of record `p`; `sides` says
/// which of the two lists an item.
fn transformation(
    ex: &Exchange,
    out: &ProductStructure,
    sides: &Sides,
    id: u64,
    (rep_1, rep_2): (usize, usize),
    operator: Option<(&[Param], usize)>,
    assume: Option<Units>,
) -> Result<Option<Transformation>> {
    let units_of = |r: usize| {
        out.representations.get(r).map_or_else(
            || frame_units(&Context::default(), assume),
            |r| frame_units(&r.units, assume),
        )
    };
    let Some((p, index)) = operator else {
        return Ok(None);
    };
    let op = reference(id, p, index)?;
    let oe = entity(ex, op)?;
    if oe.name() != "ITEM_DEFINED_TRANSFORMATION" {
        return Ok(Some(Transformation::Frame(frame(ex, op, units_of(rep_2))?)));
    }
    let p = oe.params();
    let written_1 = reference(op, p, 2)?;
    let written_2 = reference(op, p, 3)?;
    // Some exporters write the items the other way round from the representations
    // (`transform_item_1` listed in `rep_2`); where the items live decides.
    // Both items listed on the one side (the assembly's, say) say nothing about the order: one
    // item's evidence for swapping is met by the other's for the written order, so the items
    // are read as ISO writes them, `transform_item_1` in `rep_1`.
    let (item_1, item_2) = match sides.order((rep_1, rep_2), (written_1, written_2)) {
        Order::AsWritten => (written_1, written_2),
        Order::Crossed => (written_2, written_1),
        Order::Unclear => return refuse(op, EntityCause::Invalid(InvalidValue::ItemOrder)),
    };
    // An item's lengths are in the units of the representation that lists it.
    let item = |rep: usize, item: u64| {
        let within = |len: f64| {
            let ang = f64::NAN;
            frame(ex, item, Ok(Units { len, ang }))
        };
        let read = match sides.linked_unit(rep, item) {
            Unit::Missing => frame(ex, item, units_of(rep)),
            Unit::Named(len) => within(len),
            // Several units, and none is taken for the right one. An origin has no length that they
            // could change.
            Unit::Conflicting => within(1.0).and_then(|one| {
                if one == within(2.0)? {
                    Ok(one)
                } else {
                    refuse(item, EntityCause::Invalid(InvalidValue::ItemUnits))
                }
            }),
        };
        read.map_err(|e| e.within(op))
    };
    Ok(Some(Transformation::Items {
        entity: op,
        item_1: item(rep_1, item_1)?,
        item_2: item(rep_2, item_2)?,
    }))
}

/// Reads the product structure of `ex`.
///
/// A record that cannot be read is left out and named in [`ProductStructure::left_out`] (its
/// reference is missing or of the wrong kind, a parameter is of the wrong kind, a placement is
/// one the geometry reader refuses or is in a context without a single length unit), never the
/// whole structure. A mapped item's fault is kept on the item ([`ItemKind::Unread`]); an
/// assembly's cycle or depth is met by [`ProductStructure::instances`]. A definition whose
/// parent alone is missing is no root: nothing says where it belongs, so no root reaches it.
///
/// # Errors
///
/// None today: every fault met is a record's own.
pub fn read(ex: &Exchange) -> Result<ProductStructure> {
    read_assuming(ex, None)
}

/// [`read`], with the length unit `assume` supplies for a representation context that names
/// none (the file's own unit always wins). Without it, a placement or transformation operator
/// in such a context is refused with [`EntityCause::Units`]: its lengths have no size.
///
/// # Errors
/// As [`read`].
#[allow(clippy::too_many_lines)]
pub fn read_assuming(ex: &Exchange, assume: Option<Units>) -> Result<ProductStructure> {
    let all = ex.in_id_order();
    let mut out = ProductStructure::default();
    // Shape aspects of definitions: PRODUCT_DEFINITION_SHAPE / PROPERTY_DEFINITION → what it
    // defines.
    let mut pds: BTreeMap<u64, u64> = BTreeMap::new();
    let mut sdrs: Vec<(u64, u64)> = Vec::new(); // (SDR, PDS)
    let mut cdsrs: Vec<(u64, u64, u64)> = Vec::new(); // (CDSR, relationship, PDS)
    // The relationships that place a component ([`ProductStructure::placing`]).
    let mut placing: BTreeSet<u64> = BTreeSet::new();
    let mut occurrence_ids: Vec<u64> = Vec::new();
    let mut definition_ids: Vec<u64> = Vec::new();
    let mut link_ids: Vec<(u64, [u64; 2])> = Vec::new(); // (relationship, its representations)
    // Representations to read: those listing a body or construction geometry here, more as they
    // are reached.
    let mut pending: Vec<u64> = Vec::new();
    let mut products: BTreeMap<u64, usize> = BTreeMap::new();
    let mut faults = Faults::default();
    for (id, e) in all.iter() {
        let p = e.params();
        match e.name() {
            "PRODUCT" => {
                products.insert(id, out.products.len());
                out.products.push(Product {
                    entity: id,
                    id: text(p.first()),
                    name: text(p.get(1)),
                    description: text(p.get(2)),
                });
            }
            n if is_definition(n) => definition_ids.push(id),
            "PRODUCT_DEFINITION_SHAPE" | "PROPERTY_DEFINITION" => {
                let of = reference(id, p, 2).and_then(|of| entity(ex, of).map(|_| of));
                if let Some(of) = faults.keep(id, of) {
                    pds.insert(id, of);
                }
            }
            "SHAPE_DEFINITION_REPRESENTATION" => {
                if let Some(d) = faults.keep(id, reference(id, p, 0)) {
                    sdrs.push((id, d));
                }
            }
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => {
                let rel = reference(id, p, 0);
                let of = reference(id, p, 1);
                if let (Ok(rel), Err(_)) = (&rel, &of) {
                    // What it places is not said, but it is a placement.
                    placing.insert(*rel);
                }
                cdsrs.extend(faults.keep(id, rel.and_then(|rel| Ok((id, rel, of?)))));
            }
            _ if occurrence_of(e).is_some() => occurrence_ids.push(id),
            _ => {}
        }
        if let Some(l) = link_params(e) {
            let reps = representation_ref(ex, id, l.reps, 2)
                .and_then(|r1| Ok([r1, representation_ref(ex, id, l.reps, 3)?]));
            if let Some(reps) = faults.keep(id, reps) {
                link_ids.push((id, reps));
                pending.extend(reps);
            }
        }
        if let Some(items) = representation_params(e)
            .and_then(|rp| rp.get(1))
            .and_then(Param::as_list)
            && (is_construction(e)
                || items.iter().any(|i| {
                    i.as_ref_id()
                        .and_then(|i| ex.get(i))
                        .is_some_and(|i| body_of(i).is_some())
                }))
        {
            pending.push(id);
        }
    }
    // Definitions and their products.
    let mut definitions: BTreeMap<u64, usize> = BTreeMap::new();
    for id in definition_ids {
        let Some(e) = ex.get(id) else { continue };
        let p = e.params();
        // A definition whose product cannot be read is still a part: it is kept without one.
        let formation = faults.keep(
            id,
            reference(id, p, 2).and_then(|f| Ok((f, entity(ex, f)?.params()))),
        );
        let product = formation.and_then(|(f, params)| {
            let product =
                reference(f, params, 2).and_then(|of| faults.needed(ex, &products, of, "PRODUCT"));
            faults.keep(id, product)
        });
        definitions.insert(id, out.definitions.len());
        out.definitions.push(Definition {
            entity: id,
            id: text(p.first()),
            description: text(p.get(1)),
            formation: formation.map(|(f, _)| f),
            revision: text(formation.and_then(|(_, params)| params.first())),
            formation_description: text(formation.and_then(|(_, params)| params.get(1))),
            product,
            shapes: Vec::new(),
        });
    }
    // Shapes of definitions: SHAPE_DEFINITION_REPRESENTATION of a PRODUCT_DEFINITION_SHAPE of a
    // PRODUCT_DEFINITION (one of anything else, a shape aspect's, is not the product's shape).
    let mut shapes: Vec<(usize, u64)> = Vec::new();
    for &(id, d) in &sdrs {
        let shape = || {
            let of = faults.needed(ex, &pds, d, PROPERTY)?;
            let Some(&def) = definitions.get(&of) else {
                return Ok(None);
            };
            let rep = representation_ref(ex, id, entity(ex, id)?.params(), 1)?;
            Ok(Some((def, rep)))
        };
        let shape = shape();
        if let Some((def, rep)) = faults.keep(id, shape).flatten() {
            shapes.push((def, rep));
            pending.push(rep);
        }
    }
    // Every representation reached, and the maps its mapped items use.
    let mut reps: BTreeSet<u64> = BTreeSet::new();
    let mut maps: BTreeMap<u64, u64> = BTreeMap::new(); // map → the representation it maps
    let mut mapped: Vec<(u64, u64, u64)> = Vec::new(); // (representation, item, one it maps)
    while let Some(r) = pending.pop() {
        if !reps.insert(r) {
            continue;
        }
        // Every one pending was checked to be a representation where it was named, or lists a body.
        let Some(items) = ex
            .get(r)
            .and_then(representation_params)
            .and_then(|p| refs(r, p, 1).ok())
        else {
            continue;
        };
        for item in items {
            let Some(ie) = ex.get(item) else { continue };
            // A mapped item whose map cannot be read is left out below ([`ItemKind::Unread`]).
            if ie.name() == "MAPPED_ITEM"
                && let Ok((map, rep)) = mapped_representation(ex, item, ie)
            {
                maps.insert(map, rep);
                mapped.push((r, item, rep));
                pending.push(rep);
            }
        }
    }
    let rep_index: BTreeMap<u64, usize> = reps.iter().enumerate().map(|(i, &r)| (r, i)).collect();
    let mut contexts: BTreeMap<u64, Arc<Context>> = BTreeMap::new();
    let mut context_of = |ctx: Option<u64>| -> Arc<Context> {
        ctx.map_or_else(Arc::default, |c| {
            contexts
                .entry(c)
                .or_insert_with(|| Arc::new(units::context(ex, c)))
                .clone()
        })
    };
    // Maps (whose origins are in their representation's units), then representations. A map
    // whose origin cannot be read is not kept: its mapped items are left out with its fault.
    let mut map_index: BTreeMap<u64, usize> = BTreeMap::new();
    let mut unread_maps: BTreeMap<u64, P21Error> = BTreeMap::new();
    for (&m, &rep) in &maps {
        let (Some(e), Some(&representation)) = (ex.get(m), rep_index.get(&rep)) else {
            continue;
        };
        let ctx = context_of(context_id(ex, rep));
        let origin = reference(m, e.params(), 0)
            .and_then(|origin| frame(ex, origin, frame_units(&ctx, assume)));
        match origin {
            Ok(origin) => {
                map_index.insert(m, out.maps.len());
                out.maps.push(RepresentationMap {
                    entity: m,
                    origin,
                    representation,
                });
            }
            Err(e) => {
                unread_maps.insert(m, e.within(m));
            }
        }
    }
    // Items a representation lists that are not in the file.
    let mut no_items: Vec<P21Error> = Vec::new();
    for &r in &reps {
        let Some(e) = ex.get(r) else { continue };
        let rp = representation_params(e).unwrap_or_default();
        let context = context_id(ex, r);
        let ctx = context_of(context);
        let mut items = Vec::new();
        for item in refs(r, rp, 1).into_iter().flatten() {
            let Some(ie) = ex.get(item) else {
                no_items.push(P21Error::entity(item, EntityCause::Missing).within(r));
                continue;
            };
            let kind = if let Some(b) = body_of(ie) {
                ItemKind::Body(b)
            } else if ie.name() == "MAPPED_ITEM" {
                let mapped = || -> Result<ItemKind> {
                    let (map, _) = mapped_representation(ex, item, ie)?;
                    if let Some(e) = unread_maps.get(&map) {
                        return Err(e.clone());
                    }
                    Ok(ItemKind::Mapped {
                        map: faults.needed(ex, &map_index, map, "REPRESENTATION_MAP")?,
                        target: frame(
                            ex,
                            reference(item, ie.params(), 2)?,
                            frame_units(&ctx, assume),
                        )?,
                    })
                };
                mapped().unwrap_or_else(|e| ItemKind::Unread(Box::new(e.within(item))))
            } else {
                ItemKind::Other(ie.name().to_string())
            };
            items.push(Item {
                entity: item,
                name: item_name(ie),
                kind,
            });
        }
        out.representations.push(Representation {
            entity: r,
            kind: e.name().to_string(),
            name: text(rp.first()),
            items,
            context,
            units: ctx,
        });
    }
    for &(def, rep) in &shapes {
        if let (Some(d), Some(&r)) = (out.definitions.get_mut(def), rep_index.get(&rep)) {
            d.shapes.push(r);
        }
    }
    // What a relationship is for is kept apart from whether the occurrence was read: one left
    // out must not turn its placement into a link that joins two products' shapes.
    for &(_, rel, d) in &cdsrs {
        let occurs = pds
            .get(&d)
            .and_then(|&of| ex.get(of))
            .is_none_or(usage::is_usage);
        if occurs {
            placing.insert(rel);
        }
    }
    let ends = |[r1, r2]: &[u64; 2]| Some((*rep_index.get(r1)?, *rep_index.get(r2)?));
    // The two representations a placement relates are an assembly and its part: no other link
    // between the same two makes them one shape.
    let placed: BTreeSet<(usize, usize)> = link_ids
        .iter()
        .filter(|(id, _)| placing.contains(id))
        .filter_map(|(_, of)| ends(of))
        .flat_map(|(a, b)| [(a, b), (b, a)])
        .collect();
    // Nor is construction geometry one shape with what it is tied to: two parts may share it.
    let plain = link_ids.iter().filter_map(|(id, of)| {
        let e = ex.get(*id)?;
        let joins = link_params(e)?.operator.is_none() && !placing.contains(id);
        let joins = joins && (e.is_complex() || !construction::ties(e));
        ends(of).filter(|of| joins && !placed.contains(of))
    });
    let sides = Sides::new(&out.representations, plain);
    // Relationships between representations.
    let mut links: BTreeMap<u64, usize> = BTreeMap::new();
    let mut tied = Vec::new();
    let mut unlocated = Vec::new();
    for (id, [r1, r2]) in link_ids {
        let (Some(l), Some(&rep_1), Some(&rep_2)) = (
            ex.get(id).and_then(link_params),
            rep_index.get(&r1),
            rep_index.get(&r2),
        ) else {
            continue;
        };
        let construction = ex.get(id).is_some_and(construction::ties);
        if construction {
            tied.push((rep_1, rep_2));
        }
        let transformation =
            transformation(ex, &out, &sides, id, (rep_1, rep_2), l.operator, assume);
        let Some(transformation) = faults.keep(id, transformation) else {
            unlocated.push(Unlocated {
                entity: id,
                from: rep_1,
                to: rep_2,
            });
            continue;
        };
        links.insert(id, out.links.len());
        out.links.push(Link {
            entity: id,
            rep_1,
            rep_2,
            transformation,
            construction,
        });
    }
    // Assembly occurrences and their placements.
    let mut usages: BTreeMap<u64, usage::Ends> = BTreeMap::new();
    // Definitions an occurrence places, one left out for its parent among them.
    let mut used = vec![false; out.definitions.len()];
    for id in occurrence_ids {
        let Some(e) = ex.get(id) else { continue };
        let Some(kind) = occurrence_of(e) else {
            continue;
        };
        let p = usage::attributes(e);
        let definition = |index: usize| {
            faults.needed(
                ex,
                &definitions,
                reference(id, p, index)?,
                "PRODUCT_DEFINITION",
            )
        };
        let (parent, child) = (definition(3), definition(4));
        if kind != OccurrenceKind::SpecifiedHigherUsage
            && let Some(u) = child.as_ref().ok().and_then(|&c| used.get_mut(c))
        {
            *u = true;
        }
        let ends = parent.and_then(|parent| Ok((parent, child?)));
        if let Some((parent, child)) = faults.keep(id, ends) {
            usages.insert(
                id,
                usage::Ends {
                    kind,
                    parent,
                    child,
                },
            );
        }
    }
    let higher = usage::higher(ex, &usages, &mut faults);
    let sole = usage::sole(&usages, &higher, &mut used);
    usages.retain(|id, of| {
        let kept = || higher.contains_key(id) || sole.contains(id);
        of.kind != OccurrenceKind::SpecifiedHigherUsage || kept()
    });
    let occurrences: BTreeMap<u64, usize> = usages.keys().copied().zip(0..).collect();
    for (id, of) in usages {
        let Some(e) = ex.get(id) else { continue };
        let p = usage::attributes(e);
        let index = |of: &u64| occurrences.get(of).copied();
        out.occurrences.push(Occurrence {
            entity: id,
            kind: of.kind,
            id: text(p.first()),
            name: text(p.get(1)),
            description: text(p.get(2)),
            parent: of.parent,
            child: of.child,
            reference_designator: usage::reference_designator(e),
            higher: higher.get(&id).and_then(|[upper, next]| {
                let (upper, next) = (index(upper)?, index(next)?);
                Some(HigherUsage { upper, next })
            }),
            // One that cannot be read leaves the component where it is, and is named.
            quantity: faults
                .keep(id, usage::quantity(ex, id, e))
                .unwrap_or(Some(UsageQuantity::UNREAD)),
            placements: Vec::new(),
        });
    }
    for &(id, rel, d) in &cdsrs {
        let placed = || {
            let of = faults.needed(ex, &pds, d, PROPERTY)?;
            let link = faults.needed(ex, &links, rel, "a representation relationship")?;
            Ok((of, link))
        };
        let placed = placed();
        // One for anything but an occurrence (a file may give a part's own shape this way)
        // places nothing; its relationship is a link like any other.
        if let Some((of, link)) = faults.keep(id, placed)
            && let Some(o) = occurrences
                .get(&of)
                .and_then(|&o| out.occurrences.get_mut(o))
        {
            o.placements.push(link);
        }
    }
    // The roots are the definitions nothing uses: an assembly that cycles or nests too deep is bounded where
    // it is expanded ([`ProductStructure::instances`]), and a chain of mapped items where its
    // bodies are walked, each leaving out what it cannot reach, as the pin's walk does
    // (kernel `step_in/mod.rs`, `node` and `rep_bodies`): never the whole structure.
    out.placing = placing
        .iter()
        .filter_map(|rel| links.get(rel).copied())
        .collect();
    out.placing.sort_unstable();
    let kind: Vec<bool> = out
        .representations
        .iter()
        .map(|r| ex.get(r.entity).is_some_and(is_construction))
        .collect();
    unlocated.retain(|l| !placing.contains(&l.entity));
    let lost = unlocated.iter().map(|l| (l.from, l.to)).collect();
    let mut unread: BTreeSet<(usize, u64)> = BTreeSet::new();
    for (r, rep) in out.representations.iter().enumerate() {
        let of = rep.items.iter();
        let of = of.filter(|i| matches!(i.kind, ItemKind::Unread(_)));
        unread.extend(of.map(|i| (r, i.entity)));
    }
    let mut maps = vec![Vec::new(); kind.len()];
    for (from, item, to) in mapped {
        if let (Some(&from), Some(&to)) = (rep_index.get(&from), rep_index.get(&to))
            && let Some(maps) = maps.get_mut(from)
        {
            maps.push(to);
            if unread.contains(&(from, item)) {
                unlocated.push(Unlocated {
                    entity: item,
                    from,
                    to,
                });
            }
        }
    }
    unlocated.sort_unstable_by_key(|l| (l.from, l.entity, l.to));
    unlocated.dedup();
    out.unlocated = unlocated;
    let said = construction::Said {
        kind,
        maps,
        tied,
        lost,
    };
    out.construction = construction::representations(&out, &said);
    out.roots = used
        .iter()
        .enumerate()
        .filter(|(_, u)| !**u)
        .map(|(i, _)| i)
        .collect();
    // Styles.
    for (id, e) in all.iter() {
        out.styles
            .extend(faults.keep(id, styled_item(ex, id, e)).flatten());
    }
    out.left_out = no_items;
    out.left_out.extend(faults.0.into_values());
    out.left_out.sort_by_key(P21Error::id);
    Ok(out)
}

impl ProductStructure {
    /// The assembly tree expanded: every root, then depth first each occurrence of the
    /// definition just placed, in occurrence order. A definition used `n` times is `n` nodes; a
    /// usage with a [`quantity`](Occurrence::quantity) is one, as it has one place, and a higher
    /// usage none ([`Occurrence::is_placement`]).
    ///
    /// What cannot be expanded is left out, never the whole tree (the pin's walk, kernel
    /// `step_in/mod.rs` `node`): a use of a definition already on its own path (a cycle) or
    /// nested past [`MAX_ASSEMBLY_DEPTH`] is not expanded, and once [`MAX_VISITS`] nodes are
    /// made no more are. Each is in [`Expanded::left_out`]: [`EntityCause::Cycle`] or
    /// [`Limit::TooDeep`] on the definition, [`Limit::TooManyInstances`] once on the root.
    #[must_use]
    pub fn instances(&self) -> Expanded {
        let mut below: Vec<Vec<usize>> = vec![Vec::new(); self.definitions.len()];
        for (i, o) in self.occurrences.iter().enumerate() {
            if o.is_placement()
                && let Some(b) = below.get_mut(o.parent)
            {
                b.push(i);
            }
        }
        let mut out = Expanded::default();
        for &root in &self.roots {
            let at = Expansion {
                below: &below,
                root: self.entity_of(root),
            };
            if !self.expand(&at, root, None, None, &mut Vec::new(), &mut out) {
                break;
            }
        }
        out
    }

    /// The entity id of definition `d` (0, no instance, for an index past the definitions).
    fn entity_of(&self, d: usize) -> u64 {
        self.definitions.get(d).map_or(0, |d| d.entity)
    }

    /// Adds the node of `definition` and, below it, its occurrences' nodes; `path` holds the
    /// definitions above it. Recursion is bounded by the path's length. `false` once
    /// [`MAX_VISITS`] nodes are made (nothing more is expanded).
    fn expand(
        &self,
        at: &Expansion<'_>,
        definition: usize,
        occurrence: Option<usize>,
        parent: Option<usize>,
        path: &mut Vec<usize>,
        out: &mut Expanded,
    ) -> bool {
        let id = self.entity_of(definition);
        if path.contains(&definition) {
            out.left_out.push(P21Error::entity(id, EntityCause::Cycle));
            return true;
        }
        if path.len() > MAX_ASSEMBLY_DEPTH {
            out.left_out.push(
                Limit::TooDeep {
                    id,
                    limit: MAX_ASSEMBLY_DEPTH,
                }
                .into(),
            );
            return true;
        }
        if out.nodes.len() >= MAX_VISITS {
            out.left_out.push(
                Limit::TooManyInstances {
                    id: at.root,
                    limit: MAX_VISITS,
                }
                .into(),
            );
            return false;
        }
        let me = out.nodes.len();
        out.nodes.push(Node {
            definition,
            occurrence,
            parent,
        });
        path.push(definition);
        for &o in at.below.get(definition).map_or(&[][..], Vec::as_slice) {
            if let Some(occ) = self.occurrences.get(o)
                && !self.expand(at, occ.child, Some(o), Some(me), path, out)
            {
                path.pop();
                return false;
            }
        }
        path.pop();
        true
    }
}

/// The assembly tree expanded ([`ProductStructure::instances`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Expanded {
    /// The nodes, roots first, each followed depth first by what it places.
    pub nodes: Vec<Node>,
    /// What was not expanded, each naming the instance at fault, in the order met.
    pub left_out: Vec<P21Error>,
}

/// What one root's expansion carries down: each definition's occurrences (indices into
/// [`ProductStructure::occurrences`]) and the root's entity id.
struct Expansion<'a> {
    below: &'a [Vec<usize>],
    root: u64,
}
