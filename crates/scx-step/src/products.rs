// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §27). Ports the walk of
// the pin's `step_assembly.rs` (`placed_bodies`), with its guesses made typed.
//! The product structure as a tree of placed instances: the parts a file defines, every use of
//! a part in an assembly, and every body with the placement that puts it in the file's world
//! frame.
//!
//! [`scx_p21::product`] keeps placements exactly as the file writes them. This module forms
//! their maps and composes them down the tree; it computes no body geometry. Placements are
//! [`Affine`] maps from a part's own frame to the world, in millimetres (p21 has scaled every
//! length), column-vector convention: a child's world map is its parent's after its own,
//! `parent * local`.
//!
//! Nothing is guessed. Where the file does not say how a part sits (an occurrence with no
//! placement, a relationship that is not about the child, two different placements, a frame
//! with no direction), the instance's [`World`] is [`World::Unplaced`] with the cause, the
//! bodies below it are still listed (with the same cause), and the file is still read. A root
//! part is the world frame by definition.
//!
//! What cannot be walked is left out and said, never the whole tree (row PF5012, the pin's
//! kernel walk `node` and `rep_bodies`, `step_in/mod.rs`): an assembly use that cycles or nests
//! too deep, instances past [`MAX_VISITS`], a chain of mapped items past
//! [`MAX_ASSEMBLY_DEPTH`], a mapped item that cannot be read or whose placement is not finite,
//! bodies placed past [`MAX_PLACED`], and meshes placed past
//! [`MAX_PLACED_MESHES`](tessellated::MAX_PLACED_MESHES). Each is an [`ImportWarning`]; the
//! bodies and meshes the file lists are still read, placed or not.

use std::cell::OnceCell;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_num::expansion::{cross3, dot3, vec3};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::error::{EntityCause, Limit};
use scx_p21::part42::geom::Placement;
use scx_p21::product::{
    BodyKind, Definition, Frame, Item, ItemKind, MAX_ASSEMBLY_DEPTH, MAX_VISITS, Node, Occurrence,
    OccurrenceKind, Operator, ProductStructure, Transformation, UsageQuantity, occurrence_kind,
    occurrence_of,
};
use scx_p21::units::UnitsFault;
use scx_p21::{Exchange, Instance as Record, P21Error};

use crate::complete::{self, Bringing, Kinds, Later};
use crate::construction::{self, ConstructionItem};
use crate::curves::PlacedCurves;
use crate::error::StepError;
use crate::external::ExternalFile;
use crate::report::{ImportWarning, MappedFault};
use crate::shapes::{self, Alternatives, Given, PartShape, Shapes};
use crate::tessellated::{self, Holders, PlacedMesh};
use crate::turned::{Made, Through, Turn, Turned, Written};

pub(crate) mod related;

use related::{Copies, Duplicates, Listing, Searches};
pub(crate) use related::{Related, plain_links};

/// The most bodies the tree places: the pin's `MAX_BODIES` (10 000, `import_records`, which
/// its kernel walk stops at, "more than 10000 bodies: the rest are left out"). Past it the
/// rest are left out ([`ImportWarning::BodiesLeftOut`]). Those of alternatives are counted apart,
/// and so are those of each kind of body that was not read once ([`PlacedBody::number`]): none
/// takes the place of another.
pub const MAX_PLACED: usize = 10_000;

/// The most bodies, meshes and mapped items the walk looks at, over all the uses of all
/// representations: a hundred for each of [`MAX_VISITS`]. Those past a limit are looked at too.
const MAX_LOOKED_AT: usize = 100 * MAX_VISITS;

/// The most relationships looked at for the order of the shapes mapped items copy, where the way
/// from one representation of a shape to another can lead through other shapes. Past it as many
/// more are looked at for the listings of what a shape lists in several units; the rest of it is
/// walked in the order of the file ([`ImportWarning::ListingsNotCompared`],
/// [`ImportWarning::MeshUnitsNotCompared`]).
const MAX_SEARCHED: usize = 100 * MAX_VISITS;

/// A product (`PRODUCT_DEFINITION` with its `PRODUCT`): a part or an assembly, defined once.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    /// The `PRODUCT_DEFINITION` (entity id).
    pub definition: u64,
    /// Its `id` attribute.
    pub id: String,
    /// The `PRODUCT`'s name.
    pub name: String,
    /// The `PRODUCT_DEFINITION`'s description (empty: none). A file may describe a part on any
    /// of its three entities, so each is given as the file has it and the caller chooses.
    pub description: String,
    /// The `PRODUCT_DEFINITION_FORMATION`'s description (empty: none).
    pub formation_description: String,
    /// The `PRODUCT`'s description (empty: none).
    pub product_description: String,
    /// The `PRODUCT`'s id, its part number as the file gives it (empty: none).
    pub part_number: String,
    /// The `PRODUCT_DEFINITION_FORMATION`'s id, its revision as the file gives it (empty: none).
    pub revision: String,
    /// The files outside this one the file names for it, in entity order of the records that
    /// give them to it; those of a managed document stand where the document is given to the
    /// part, in the order in which it is given them ([`crate::external`]).
    pub external_files: Vec<ExternalFile>,
}

/// The assembly occurrence that places an [`Instance`] in its parent.
#[derive(Clone, Debug, PartialEq)]
pub struct Use {
    /// The occurrence (entity id).
    pub entity: u64,
    /// Its `id`.
    pub id: String,
    /// Its `name`.
    pub name: String,
    /// Its reference designator, when it has one.
    pub reference_designator: Option<String>,
    /// How much of the part it is for, when it says so (four screws, half a kilogram of glue). It
    /// is one [`Instance`] all the same, as the file gives it one place;
    /// [`ImportWarning::OtherAmounts`] names those that are not for one piece.
    pub quantity: Option<UsageQuantity>,
}

/// One use of a part: a node of the expanded assembly tree.
#[derive(Clone, Debug, PartialEq)]
pub struct Instance {
    /// The part used (index into [`ProductTree::parts`]).
    pub part: usize,
    /// The occurrence that places it; `None` for a root.
    pub by: Option<Use>,
    /// The instance it is used in (index into [`ProductTree::instances`]); `None` for a root.
    pub parent: Option<usize>,
    /// Where it is in the file's world frame.
    pub world: World,
    /// How far its place in its parent may be off by the digits the file writes and by rounding.
    pub written: Written,
}

/// Where something sits in the file's world frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum World {
    /// A map from its own frame to the world, in millimetres. Not necessarily rigid: the file's
    /// transformation operators may scale, and a body listed in a representation whose length
    /// unit differs from the one it was read in carries the ratio of the two.
    Placed(Affine),
    /// The file does not give a placement, or gives one that cannot be formed.
    Unplaced(Unplaced),
}

impl World {
    /// The placement, when there is one.
    #[must_use]
    pub const fn placed(&self) -> Option<&Affine> {
        match self {
            Self::Placed(a) => Some(a),
            Self::Unplaced(_) => None,
        }
    }
}

/// Why a placement is not known.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Unplaced {
    /// The occurrence has no `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, or none that can be read
    /// ([`ImportWarning::RecordLeftOut`] names that one).
    NoRelationship {
        /// The occurrence (entity id).
        occurrence: u64,
    },
    /// None of the occurrence's relationships carries a transformation.
    NoTransformation {
        /// The first relationship (entity id).
        link: u64,
    },
    /// A relationship's two representations are not exactly one of the child's and something
    /// else, so which side the child is on is not decided.
    NotAboutChild {
        /// The relationship (entity id).
        link: u64,
    },
    /// The occurrence's relationships place the child differently.
    Several {
        /// The occurrence (entity id).
        occurrence: u64,
    },
    /// A placement or operator whose directions or scales do not make a regular map (a zero or
    /// parallel axis, a zero scale), or one whose inverse is not proved to exist.
    Degenerate {
        /// The entity (a relationship, its transformation, a representation map or a mapped
        /// item).
        entity: u64,
    },
    /// The placement cannot be read: [`ImportWarning::MappedItemLeftOut`] or
    /// [`ImportWarning::RecordLeftOut`] says why.
    Unread {
        /// The mapped item or the relationship (entity id).
        entity: u64,
    },
    /// The length unit of the representation that lists the body is missing or contradictory,
    /// so the size of its numbers against the body's own is not known. A missing one is taken
    /// from the other representations of the same part where they name exactly one.
    Units {
        /// The representation (entity id).
        representation: u64,
        /// What its context lacks.
        fault: UnitsFault,
    },
}

/// A body listed by the product structure, and where it is.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedBody {
    /// The body (entity id): a `MANIFOLD_SOLID_BREP`, `SHELL_BASED_SURFACE_MODEL`, ...
    pub body: u64,
    /// What kind of body the representation lists it as.
    pub kind: BodyKind,
    /// The representation that lists it here (entity id).
    pub representation: u64,
    /// The instance whose shape it is part of (index into [`ProductTree::instances`]).
    pub instance: usize,
    /// Which representation of its part's shape it is from (index into
    /// [`ProductTree::shapes`]).
    pub shape: usize,
    /// The mapped items it is reached through, outermost first (entity ids): empty for a body
    /// the instance's own representation lists. Two placements of one body in one instance
    /// differ here.
    pub mapped_by: Vec<u64>,
    /// How far the digits of their placements leave open where it is.
    pub through: Through,
    /// Where it is.
    pub world: World,
    /// Its place in [`ProductTree::placed`] as that list once was: with the bodies of
    /// [`ProductTree::alternatives`], [`ProductTree::placed_construction`] and
    /// [`ProductTree::placed_layers`] among the others, by instance, then by representation of all
    /// its shapes. A place saved from that list is found by looking for this number in the four.
    ///
    /// A body that the main shape and an alternative list, or two alternatives, had one place:
    /// the first of them here has its number, the main shape's before the others, where the two
    /// list it in one length unit; else the one of the unit it was placed in. One that construction
    /// geometry places as well has it before that. A body that had no place, as those of a part
    /// that only construction geometry copies, has a number past them
    /// ([`ProductTree::old_places`]). Those of a `FACE_BASED_SURFACE_MODEL`, which was not read
    /// once, come after all others, and after them those that came to be read later: of a solid by
    /// construction (`BLOCK`, ...), of the solid of a tree (`CSG_SOLID`), of a copy of a solid
    /// (`SOLID_REPLICA`), of a swept disc (`SWEPT_DISK_SOLID`), and last of a body written as several
    /// types whose first is no body's (`GEOMETRIC_REPRESENTATION_ITEM`, ...). One whose first type is
    /// a body's always had a place among those of that kind, though it was not read. So no two of a
    /// file have the same.
    pub number: usize,
}

/// How long the list was that [`PlacedBody::number`] gives the places of
/// ([`ProductTree::old_places`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OldPlaces {
    /// It had this many places: the numbers below it are places of that list, those from it on
    /// are not.
    Counted(usize),
    /// The walk that counts them ended at its limit of items looked at, which the old one did not
    /// have. A body here with a number below [`MAX_PLACED`] has that place, and one that the count
    /// did not come to has a number from there on. Which other places there were is not known: a
    /// saved one that no body here has can be that of a body left out, and what a program counted
    /// on after the list is not to be found by its place.
    Unknown,
}

impl Default for OldPlaces {
    fn default() -> Self {
        Self::Counted(0)
    }
}

/// The product structure of a file: its parts, the assembly expanded into instances, every
/// body placed, and the parts' construction geometry.
///
/// The order is the file's, and deterministic: roots in definition order, each instance
/// followed by its occurrences' instances in occurrence order, bodies by instance, then by
/// representation id, then by item order, those of the kinds that were not read once
/// ([`PlacedBody::number`]) after the others.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProductTree {
    /// Every definition, in definition entity order.
    pub parts: Vec<Part>,
    /// The expanded tree: a part used `n` times is `n` instances.
    pub instances: Vec<Instance>,
    /// Every body of every instance's main shape, with its placement. A body used `n` times is
    /// `n` entries.
    pub placed: Vec<PlacedBody>,
    /// The bodies of the shapes the file marks alternatives ([`PartShape::alternative`]), placed
    /// likewise: the parts of [`ProductTree::placed`] once more, with the same body where an
    /// alternative and the main shape both list it.
    pub alternatives: Vec<PlacedBody>,
    /// The solids and surface models of construction geometry that a plain relationship says
    /// are of an instance's shape, by which they were bodies of it once: their placements, in
    /// the same order. The copy such a sketch maps of a product's own shape is one too, and
    /// what a sketch adds to an alternative ([`PlacedBody::shape`] tells). Each is in
    /// [`construction`](Self::construction) too.
    pub placed_construction: Vec<PlacedBody>,
    /// The construction geometry, once for each part it is tied to, in the order of the parts.
    pub construction: Vec<ConstructionItem>,
    /// The sets of curves the parts' shapes list, each with its placement, in the order of the
    /// parts, then of the representations; those of no part last.
    pub curves: Vec<PlacedCurves>,
    /// Every mesh of every instance, with its placement, in the order of
    /// [`ProductTree::placed`], the alternatives of an instance after its main shape, and in each
    /// shape those of construction geometry after its own. A shape
    /// the file gives both exactly and as a mesh is in both. An item is not placed where a
    /// solid, shell, wire or set of the same shape that has it is. Those of construction
    /// geometry are here as well, and say so ([`PlacedMesh::construction`]).
    pub meshes: Vec<PlacedMesh>,
    /// The shapes of an instance that a mapped item was left out of, in the order of
    /// [`ProductTree::meshes`]: what it copies is not there, and may be a mesh or a body. One that
    /// only construction geometry leads to is no part of the shape, and is not counted.
    pub lacking: Vec<LackingShape>,
    /// The instances whose main shape lists an item that is not in the file, in order. It may
    /// have been a body, or a placement or a point that nothing is missing of.
    pub dangling: Vec<DanglingItem>,
    /// The instances that a limit left bodies of the main shape out of, in order.
    pub bodies_cut: Vec<BodiesCut>,
    /// The instances of an assembly some of whose uses of parts have no instance, in order.
    pub lacking_uses: Vec<LackingUses>,
    /// The first instance at which a limit cut the meshes short, where one did. Of its meshes and
    /// of those of the instances after it some may be missing, or placed beside the solid or set
    /// that has them.
    pub meshes_cut: Option<usize>,
    /// The shapes these are from, in the order met, then those only
    /// [`ProductTree::placed_layers`] are from.
    pub shapes: Vec<PartShape>,
    /// The placements an instance once had and has no more, in the order of their numbers
    /// ([`PlacedBody::number`]): of the layers of composite parts that a plain relationship says
    /// are of its shape, and of what a mapped item copied of an alternative beside the shape it
    /// maps. They are no bodies of the part; a place saved then is found by them.
    pub placed_layers: Vec<PlacedBody>,
    /// How many places [`ProductTree::placed`] had when it held all of these
    /// ([`PlacedBody::number`]). A place none of the lists has is that of an instance the file no
    /// longer gives: a layer's, or that of a part whose main shape is only there to be copied by
    /// others.
    ///
    /// That list ended at [`MAX_PLACED`] too, for all shapes together and with a body that two
    /// representations of one shape list counted twice, so this can be less than the length of
    /// `placed` in a file with one list too.
    pub old_places: OldPlaces,
}

/// A shape of an instance that a mapped item was left out of ([`ProductTree::lacking`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct LackingShape {
    /// The instance (index into [`ProductTree::instances`]).
    pub instance: usize,
    /// The alternative it is, by its representation ([`PartShape::root`]); `None`: the main shape.
    pub alternative: Option<u64>,
    /// The first of the mapped items left out (entity id).
    pub item: u64,
    /// The first of them that copies a solid, or may as far as the file says; `None`: no solid of
    /// the shape was left out with them.
    pub solid: Option<u64>,
    /// The same of the surface models.
    pub sheet: Option<u64>,
}

/// An instance whose main shape lists an item that is not in the file
/// ([`ProductTree::dangling`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct DanglingItem {
    /// The instance (index into [`ProductTree::instances`]).
    pub instance: usize,
    /// The first such item (entity id).
    pub item: u64,
}

/// An instance that a limit left bodies out of ([`ProductTree::bodies_cut`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct BodiesCut {
    /// The instance (index into [`ProductTree::instances`]).
    pub instance: usize,
    /// Whether some may be solids.
    pub solids: bool,
    /// Whether some may be surface models.
    pub sheets: bool,
}

/// An instance of an assembly that has no instance of some of its uses of parts
/// ([`ProductTree::lacking_uses`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct LackingUses {
    /// The instance (index into [`ProductTree::instances`]).
    pub instance: usize,
    /// The first of the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s left out, which an assembly's number of
    /// children counts.
    pub counted: Option<LeftOutUse>,
    /// How many of these were left out. One that did not read is not among them.
    pub number: usize,
    /// The first of any kind whose part has a solid in its main shape, or places one that has.
    pub solids: Option<LeftOutUse>,
    /// The same of a surface model.
    pub sheets: Option<LeftOutUse>,
}

/// A use of a part that has no instance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct LeftOutUse {
    /// The occurrence (entity id).
    pub occurrence: u64,
    /// Why it was left out.
    pub why: UseFault,
}

/// Why a use of a part has no instance ([`ProductStructure::instances`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum UseFault {
    /// The part is used in itself.
    Cyclic,
    /// It is more than [`MAX_ASSEMBLY_DEPTH`] assemblies deep.
    TooDeep,
    /// [`MAX_VISITS`] instances were made before it.
    TooMany,
}

impl ProductTree {
    /// The placed bodies of the instance `instance`, in order.
    pub fn bodies_of(&self, instance: usize) -> impl Iterator<Item = &PlacedBody> {
        self.placed.iter().filter(move |p| p.instance == instance)
    }

    /// The placements of the body `body` (entity id), one per use, in order.
    pub fn placements_of(&self, body: u64) -> impl Iterator<Item = &PlacedBody> {
        self.placed.iter().filter(move |p| p.body == body)
    }

    /// The construction geometry of the part of instance `instance`, in order, each with where
    /// it is in the world.
    pub fn construction_of(
        &self,
        instance: usize,
    ) -> impl Iterator<Item = (&ConstructionItem, World)> {
        let of = self.instances.get(instance);
        self.construction.iter().filter_map(move |item| {
            let of = of.filter(|of| item.part == Some(of.part))?;
            Some((item, in_world(&of.world, &item.placement, item.entity)))
        })
    }

    /// The sets of curves of the part of instance `instance`, in order, each with where it is
    /// in the world.
    pub fn curves_of(&self, instance: usize) -> impl Iterator<Item = (&PlacedCurves, World)> {
        let of = self.instances.get(instance);
        self.curves.iter().filter_map(move |set| {
            let of = of.filter(|of| set.part == Some(of.part))?;
            Some((set, in_world(&of.world, &set.placement, set.entity)))
        })
    }
}

/// Where what `entity` is, placed by `local` in a part, is when the part is placed by `part`.
fn in_world(part: &World, local: &World, entity: u64) -> World {
    match (part, local) {
        (World::Placed(part), World::Placed(local)) => composed(part, local, entity),
        (unplaced @ World::Unplaced(_), _) | (_, unplaced) => *unplaced,
    }
}

type Result<T> = core::result::Result<T, StepError>;

/// The most steps the search for mapped template products takes ([`Walk::templates`]): the
/// pin's `MAX_CLOSURE_WORK` (`1 << 16`, kernel `step_in/mod.rs`), the bound on its extra
/// representation walks; past it every root is read.
const TEMPLATE_WORK: usize = 1 << 16;

/// Length factors (millimetres per file unit) of representations, or the fault of the context
/// that has none.
pub(crate) type LengthOf = BTreeMap<u64, core::result::Result<f64, UnitsFault>>;

/// The length factors of the representations that list a body, or of all where the file has
/// construction geometry, and of those that list a mesh or a mapped item. A context whose angle
/// unit alone is missing or wrong still has one: no body is read in it, but one that is read in
/// another is as large as the lengths of the two say.
#[derive(Debug, Default)]
pub(crate) struct Lengths {
    pub(crate) bodies: LengthOf,
    pub(crate) meshes: LengthOf,
    /// Of those that list a set of curves or a body not read once alone: a shape without
    /// a unit borrows none of these ([`borrowed`]), so what was read before they were stays.
    pub(crate) others: LengthOf,
    /// Which bodies those are, where their kind does not tell.
    pub(crate) later: Later,
}

impl Lengths {
    /// That of representation `rep` (entity id): one that both lists have has one length.
    fn of(&self, rep: u64) -> Option<&core::result::Result<f64, UnitsFault>> {
        self.bodies.get(&rep).or_else(|| self.meshes.get(&rep))
    }

    /// The same for what a representation lists of any kind that is placed.
    fn of_any(&self, rep: u64) -> Option<&core::result::Result<f64, UnitsFault>> {
        self.of(rep).or_else(|| self.others.get(&rep))
    }
}

/// Expand `ps`. `lengths` has the length factor of each representation that lists a body, and
/// of each that lists one of `meshes`: a body is read in the units of the representation
/// `read_in` gives it (entity ids), a mesh in those of the one `meshes` gives it, so an
/// instance placed through another representation with a different length unit is scaled by the
/// ratio. `holders` tells which of the meshes are items that a solid or set placed with them
/// has. `read_in` has the representation each body is read in. The shapes in `alternatives`
/// ([`shapes::kept_apart`]) are kept apart from the parts' main ones; with none, every shape is
/// a main one. `related` has the representations of `ps` that are one shape, and `ex` is the file
/// it is read from.
#[allow(clippy::too_many_arguments)]
pub(crate) fn tree(
    ex: &Exchange,
    ps: &ProductStructure,
    related: &Related,
    lengths: &Lengths,
    read_in: BTreeMap<u64, u64>,
    meshes: &BTreeMap<u64, u64>,
    holders: &mut Holders,
    alternatives: &Alternatives,
) -> Result<(ProductTree, Vec<ImportWarning>)> {
    let (look_at, once) = (MAX_LOOKED_AT, false);
    tree_within(
        ex,
        ps,
        related,
        lengths,
        read_in,
        meshes,
        holders,
        alternatives,
        look_at,
        once,
    )
}

/// The tree in which a file's bodies have their old places ([`number_as`]): `whole` with all its
/// shapes main ones, no meshes, and an item that a representation lists twice walked twice, as it
/// once was.
pub(crate) fn old_tree(
    ex: &Exchange,
    whole: &ProductStructure,
    lengths: &Lengths,
    read_in: BTreeMap<u64, u64>,
) -> Result<ProductTree> {
    let (tree, _) = tree_within(
        ex,
        whole,
        &Related::new(|e| ex.get(e), whole),
        lengths,
        read_in,
        &BTreeMap::new(),
        &mut Holders::default(),
        &Alternatives::new(),
        MAX_LOOKED_AT,
        true,
    )?;
    Ok(tree)
}

/// [`tree`], with `look_at` for [`MAX_LOOKED_AT`]; or [`old_tree`], where `once`.
#[allow(clippy::too_many_arguments)]
fn tree_within<'a>(
    ex: &Exchange,
    ps: &'a ProductStructure,
    related: &Related,
    lengths: &Lengths,
    mut read_in: BTreeMap<u64, u64>,
    meshes: &BTreeMap<u64, u64>,
    holders: &mut Holders,
    alternatives: &Alternatives,
    look_at: usize,
    once: bool,
) -> Result<(ProductTree, Vec<ImportWarning>)> {
    let expanded = ps.instances();
    let nodes = expanded.nodes;
    let mut reach = Reach {
        warnings: ps
            .left_out
            .iter()
            .map(|e| ImportWarning::RecordLeftOut(Box::new(e.clone())))
            .chain(not_reached(ps))
            .chain(
                expanded
                    .left_out
                    .into_iter()
                    .map(|e| ImportWarning::AssemblyLeftOut(Box::new(e))),
            )
            .collect(),
        visits: 0,
        looked_at: 0,
        look_at,
        uncounted: false,
        full: false,
        again: 0,
        ended: None,
        no_bodies: [false; 2],
        no_meshes: meshes.is_empty(),
        left_out: BTreeMap::new(),
        meshes: Vec::new(),
        seen: BTreeMap::new(),
        bodies: BTreeMap::new(),
        waiting: Vec::new(),
        waits: BTreeSet::new(),
        lacks: None,
        lacks_body: [None; 2],
        dangling: None,
        cut: complete::NONE,
        places: [true, true, false, false, false, false, false, false],
        meshes_cut: None,
        path: Vec::new(),
        turned: Turned::NONE,
        through: Vec::new(),
        mappings: 0,
        of: Default::default(),
        shapes: Shapes::default(),
        lengths: &lengths.meshes,
        holders,
        had: Had::default(),
        known: BTreeMap::new(),
        searches: Searches::new(MAX_SEARCHED),
        too_deep: BTreeSet::new(),
    };
    // Sets of curves and bodies not read once are read in a representation too, and are none of the
    // bodies this walk places.
    let listed = || ps.representations.iter().flat_map(|r| &r.items);
    let later = &lengths.later;
    let any_body = listed().any(|i| matches!(i.kind, ItemKind::Body(_)) && !later.is_new(i));
    let any_of = |turn: u8| !once && listed().any(|i| later.turn_of(i) == turn);
    reach.no_bodies = [false, alternatives.is_empty()].map(|none| none || !any_body);
    let constructs = |rep: usize| ps.construction.binary_search(&rep).is_ok();
    // Any other item is read in the first representation that lists it, the products' own before
    // the others; one whose length unit does not read after all that do. Without construction
    // geometry none is looked up.
    if !ps.construction.is_empty() {
        let mut first: Vec<_> = ps.representations.iter().enumerate().collect();
        first.sort_by_key(|(k, r)| {
            let reads = matches!(lengths.of(r.entity), Some(Ok(_)));
            (!reads, constructs(*k))
        });
        for (_, r) in first {
            for item in &r.items {
                read_in.entry(item.entity).or_insert(r.entity);
            }
        }
    }
    let walked = |item: &&Item| match item.kind {
        ItemKind::Body(_) => !later.is_new(item),
        ItemKind::Mapped { .. } | ItemKind::Unread(_) => true,
        _ => meshes.contains_key(&item.entity),
    };
    let mut items = |items: &'a [Item]| {
        let mut seen = BTreeSet::new();
        let walked = items.iter().filter(walked);
        let first = walked.filter(|item| {
            let first = once || seen.insert(item.entity);
            // The old list counted these again for its limits.
            reach.uncounted |= !first && !meshes.contains_key(&item.entity);
            first
        });
        first.collect()
    };
    let items = ps.representations.iter().map(|r| items(&r.items)).collect();
    let Borrowed { units, several } = borrowed(ps, related, lengths);
    let apart = shapes::apart(ps, related, alternatives);
    let bringing = if once {
        // Only the places of the bodies are asked for.
        Bringing::NONE
    } else {
        Bringing::new(ex, ps, related, &apart, later)
    };
    let mut walk = Walk {
        alternatives,
        ps,
        bringing: &bringing,
        borrowed: units,
        copies: Copies::new(related, &apart),
        related,
        lengths,
        read_in,
        meshes,
        items,
        #[cfg(test)]
        steps: core::sync::atomic::AtomicUsize::default(),
    };
    // A template product is the shape the others' mapped items copy, not a part of its own.
    // perf: a file of two or more roots and no assembly usage pays a walk of each root's
    // mapped items (bounded by TEMPLATE_WORK); +0.74M instructions (+7.9% of the test) on a
    // solid mapped three times in a part (PF3209).
    // Sketches were followed too once: a part only a sketch copies is one of the file now, and
    // its bodies are numbered after the others.
    let before = walk.templates(alternatives, true);
    let templates: BTreeSet<usize> = if before.is_empty() || ps.construction.is_empty() {
        before.clone()
    } else {
        before
            .intersection(&walk.templates(alternatives, false))
            .copied()
            .collect()
    };
    let is_new = |n: &Node| n.parent.is_none() && before.contains(&n.definition);
    // Relies on every node's `parent` being `None` for a root: a placed child is never a template.
    let nodes: Vec<_> = nodes
        .into_iter()
        .filter(|n| n.parent.is_some() || !templates.contains(&n.definition))
        .collect();
    let parts = ps
        .definitions
        .iter()
        .map(|d| part(ps, d))
        .collect::<Vec<_>>();
    let mut instances: Vec<Instance> = Vec::with_capacity(nodes.len());
    let mut lists = Placed::default();
    // The parts only a sketch copies: walked last, so that they take no other body's number, nor
    // its share of the limits.
    let mut new = Vec::new();
    let mut order = Vec::with_capacity(nodes.len());
    // What is the same at every use of a part, or of an occurrence, is made once: a file of a few
    // kB can use one 100 000 times. Past the walk's limits no shape is asked for, not even one
    // that is held: the walk would enter none of its representations. So those held are the ones
    // it entered, at most `MAX_VISITS`, and what the one part that it ends in has more.
    let mut given: BTreeMap<usize, Rc<[Given]>> = BTreeMap::new();
    let mut given = |part: usize, definition: &Definition, reach: &Reach<'_>| -> Rc<[Given]> {
        if reach.enters_no_more() {
            return Rc::default();
        }
        let made = || shapes::given(ps, definition, related, alternatives).into();
        Rc::clone(given.entry(part).or_insert_with(made))
    };
    // Which parts have a body in their main shape, looked for once a limit is met: of the parts
    // after that no representation is walked, and what they lack is told by this.
    let of_parts = OnceCell::new();
    let of_parts = || of_parts.get_or_init(|| bringing.main(ps, related, alternatives));
    let mut places: BTreeMap<usize, core::result::Result<(Affine, Written), Unplaced>> =
        BTreeMap::new();
    let mut own_places = OwnPlaces::of(ps);
    let mut amounts = BTreeSet::new();
    for node in &nodes {
        let definition = ps
            .definitions
            .get(node.definition)
            .ok_or_else(|| missing(0))?;
        let used = node
            .occurrence
            .map(|at| {
                let o = ps.occurrences.get(at);
                o.map(|o| (at, o)).ok_or_else(|| missing(definition.entity))
            })
            .transpose()?;
        let mut written = Written::default();
        let world = match (used, node.parent.map(|p| instances.get(p))) {
            (Some((at, o)), Some(Some(parent))) => match parent.world {
                World::Placed(parent) => {
                    let local = places.entry(at);
                    match local.or_insert_with(|| walk.occurrence(o, node.definition)) {
                        Ok((local, by)) => {
                            written = *by;
                            composed(&parent, local, o.entity)
                        }
                        Err(why) => World::Unplaced(*why),
                    }
                }
                unplaced @ World::Unplaced(_) => unplaced,
            },
            (Some((_, o)), _) => return Err(missing(o.entity)),
            _ => World::Placed(Affine::IDENTITY),
        };
        let (world, written) = own_places.place(&walk, &instances, node, (world, written));
        if let Some((_, o)) = used
            && o.quantity.is_some_and(|q| !q.is_one())
        {
            amounts.insert(o.entity);
        }
        let instance = instances.len();
        reach.again = 0;
        if is_new(node) {
            new.push((node.definition, definition, world, instance));
        } else {
            order.push(instance);
            if reach.enters_no_more() {
                lists.skipped(instance, node.definition, of_parts(), reach.places);
            }
            let of = given(node.definition, definition, &reach);
            walk.shapes(
                node.definition,
                &of,
                &world,
                instance,
                &mut lists,
                &mut reach,
            );
        }
        instances.push(Instance {
            part: node.definition,
            by: used.map(|(_, o)| Use {
                entity: o.entity,
                id: o.id.clone(),
                name: o.name.clone(),
                reference_designator: o.reference_designator.clone(),
                quantity: o.quantity,
            }),
            parent: node.parent,
            world,
            written,
        });
    }
    let old_places = if reach.uncounted {
        OldPlaces::Unknown
    } else {
        OldPlaces::Counted(reach.ended.unwrap_or(lists.main.len()))
    };
    if once {
        // They had no places.
        new.clear();
    }
    if let (Some(cut), Some(&(.., first))) = (&mut reach.meshes_cut, new.first()) {
        // What a limit cut short is cut for these too, which stand among the others.
        *cut = first.min(*cut);
    }
    for (part, definition, world, instance) in new {
        order.push(instance);
        if reach.enters_no_more() {
            lists.skipped(instance, part, of_parts(), reach.places);
        }
        let of = given(part, definition, &reach);
        reach.again = 0;
        walk.shapes(part, &of, &world, instance, &mut lists, &mut reach);
    }
    // The bodies that were not read once last, those of each turn by a walk with work and limits of
    // its own: they cost what was read before they were nothing.
    // perf: a file with such a body walks its assembly and mapped items once more for each turn.
    let mut new_bodies = Placed::default();
    let meshes_cut = reach.meshes_cut;
    for (turn, kinds) in complete::TURNS {
        if !any_of(turn) {
            continue;
        }
        let items = |items: &'a [Item]| {
            let mut seen = BTreeSet::new();
            let walked = items.iter().filter(|i| {
                later.turn_of(i) == turn
                    || matches!(i.kind, ItemKind::Mapped { .. } | ItemKind::Unread(_))
            });
            walked.filter(|item| seen.insert(item.entity)).collect()
        };
        walk.items = ps.representations.iter().map(|r| items(&r.items)).collect();
        reach.start_new(kinds, alternatives.is_empty());
        let mut placed = Placed::default();
        for &instance in &order {
            let Some(at) = instances.get(instance) else {
                continue;
            };
            if reach.enters_no_more() {
                placed.skipped(instance, at.part, of_parts(), reach.places);
                continue;
            }
            let definition = ps.definitions.get(at.part).ok_or_else(|| missing(0))?;
            let of = given(at.part, definition, &reach);
            walk.shapes(at.part, &of, &at.world, instance, &mut placed, &mut reach);
        }
        new_bodies.main.append(&mut placed.main);
        new_bodies.others.append(&mut placed.others);
        new_bodies.cut.append(&mut placed.cut);
        lists.lacks_more(placed);
    }
    // Whether meshes were left out was told by the first walk.
    reach.meshes_cut = meshes_cut;
    // The shapes of an instance stay in the order they are walked in.
    lists.lacking.sort_by_key(|l| l.instance);
    reach.meshes.sort_by_key(|m| m.instance);
    let Placed {
        mut main,
        mut others,
        lacking,
        mut dangling,
        mut cut,
    } = lists;
    dangling.sort_by_key(|d| d.instance);
    cut.append(&mut new_bodies.cut);
    cut.sort_by_key(|&(instance, _)| instance);
    // Those of an instance beside its other bodies.
    cut.dedup_by(|(next, more), (instance, kinds)| {
        let same = next == instance;
        if same {
            for (cut, more) in kinds.iter_mut().zip(*more) {
                *cut |= more;
            }
        }
        same
    });
    let bodies_cut = cut.into_iter().map(|(instance, kinds)| {
        let [solids, sheets] = complete::either(kinds);
        BodiesCut {
            instance,
            solids,
            sheets,
        }
    });
    let bodies_cut = bodies_cut.collect();
    let lacking_uses = if once {
        Vec::new()
    } else {
        complete::uses(ex, ps, &nodes, || of_parts())
    };
    let (mut placed, mut alternatives) = (Vec::new(), Vec::new());
    let mut placed_construction = Vec::new();
    // Those of each turn after all of the turns before, and in each the alternatives' last.
    let all = main.iter_mut().chain(&mut others);
    let all = all
        .chain(&mut new_bodies.main)
        .chain(&mut new_bodies.others);
    let mut all: Vec<_> = all.map(|(p, _)| p).collect();
    all.sort_by_key(|p| later.turn(p.body, p.kind));
    for (number, p) in all.into_iter().enumerate() {
        p.number = number;
    }
    main.append(&mut new_bodies.main);
    others.append(&mut new_bodies.others);
    for (mut list, own) in [(main, &mut placed), (others, &mut alternatives)] {
        list.sort_by_key(|(p, _)| (p.instance, later.turn(p.body, p.kind)));
        for (p, sketched) in list {
            if sketched {
                placed_construction.push(p);
            } else {
                own.push(p);
            }
        }
    }
    if !alternatives.is_empty() {
        reach.say(ImportWarning::AlternativeBodies {
            placed: alternatives.len(),
        });
    }
    if !amounts.is_empty() {
        reach.say(ImportWarning::OtherAmounts {
            usages: amounts.into_iter().collect(),
        });
    }
    for w in own_places.warnings(ps) {
        reach.say(w);
    }
    let (construction, curves, left_out) = if once {
        Default::default()
    } else {
        construction::items(&walk, ex)
    };
    // What the walk of bodies said already is not said again.
    let item = |w: &ImportWarning| match w {
        ImportWarning::MappedItemLeftOut { item, .. } => Some(*item),
        _ => None,
    };
    let said: BTreeSet<u64> = reach.warnings.iter().filter_map(item).collect();
    for new in left_out {
        match item(&new) {
            Some(item) if said.contains(&item) => {}
            Some(_) => reach.warnings.push(new),
            None => reach.say(new),
        }
    }
    let all = placed
        .iter()
        .chain(&alternatives)
        .chain(&placed_construction);
    reach.warnings.extend(several_units(&several, all));
    // Look-ups that did not suffice are not told apart by instance.
    let meshes_cut = if reach.holders.short() {
        Some(0)
    } else {
        reach.meshes_cut
    };
    Ok((
        ProductTree {
            parts,
            instances,
            old_places,
            placed,
            placed_layers: Vec::new(),
            alternatives,
            placed_construction,
            construction,
            curves,
            meshes: reach.meshes,
            lacking,
            dangling,
            bodies_cut,
            lacking_uses,
            meshes_cut,
            shapes: reach.shapes.met,
        },
        reach.warnings,
    ))
}

/// Says of each shape in `several` that places one of `placed` nowhere that the other
/// representations of its part name two length units, and which.
fn several_units<'a>(
    several: &BTreeMap<u64, [(u64, f64); 2]>,
    placed: impl Iterator<Item = &'a PlacedBody>,
) -> Vec<ImportWarning> {
    let mut bodies: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for p in placed.filter(|_| !several.is_empty()) {
        if let World::Unplaced(Unplaced::Units { representation, .. }) = p.world {
            bodies.entry(representation).or_default().insert(p.body);
        }
    }
    let said = bodies.into_iter().filter_map(|(representation, bodies)| {
        Some(ImportWarning::LengthUnitsDiffer {
            representation,
            bodies: bodies.into_iter().collect(),
            named: *several.get(&representation)?,
        })
    });
    said.collect()
}

/// The placements that higher usages ([`Occurrence::higher`]) name, and the places they give them:
/// the map from such an instance to the assembly the usage starts in. The usages on the way say
/// where it is; where they do not, this does.
#[derive(Default)]
struct OwnPlaces {
    /// Those that name one placement, by the index here of what the upper one names, or the upper
    /// one itself, and by the next one (indices into [`ProductStructure::occurrences`]).
    by: BTreeMap<(Upper, usize), usize>,
    named: Vec<NamedPlacement>,
    /// Whether any has a place.
    any: bool,
    /// By instance, the entries of `named` that are of it, each with the instance it starts in. No
    /// more than the levels above it.
    names: Vec<Vec<(usize, usize)>>,
    /// By instance, the usage that places it and the instance it is in.
    of_instance: Vec<Option<(usize, usize)>>,
}

/// What a higher usage has above its next one.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Upper {
    /// A usage that places its component.
    Usage(usize),
    /// What other higher usages name.
    Named(usize),
}

/// The place that higher usages give what they name.
#[derive(Clone, Copy, Default)]
#[allow(clippy::large_enum_variant)] // a plain `Copy` value, one a usage that is asked for
enum OwnPlace {
    #[default]
    NotAskedFor,
    /// None is known, or two differ.
    Unknown,
    At(Affine, Written),
}

/// One placement that higher usages name: one of them, by ISO 10303-44 (`UR1`).
#[derive(Default)]
struct NamedPlacement {
    /// All that name it.
    usages: Vec<usize>,
    /// The place they give it.
    place: OwnPlace,
    /// Whether that was asked for and the usages on the way had one.
    not_used: bool,
}

impl OwnPlaces {
    fn of(ps: &ProductStructure) -> Self {
        let mut out = Self::default();
        let mut entry: BTreeMap<usize, usize> = BTreeMap::new();
        for (i, o) in ps.occurrences.iter().enumerate() {
            // Up to one whose entry is known, or that stands on none; `read` leaves no circle.
            let mut todo = Vec::new();
            let mut at = Some((i, o));
            while let Some((i, o)) = at.filter(|(i, _)| !entry.contains_key(i))
                && let Some(h) = o.higher
                && todo.len() <= ps.occurrences.len()
            {
                todo.push((i, h));
                at = ps.occurrences.get(h.upper).map(|o| (h.upper, o));
            }
            while let Some((i, h)) = todo.pop() {
                let named = entry.get(&h.upper).copied();
                let upper = named.map_or(Upper::Usage(h.upper), Upper::Named);
                let new = out.named.len();
                let at = *out.by.entry((upper, h.next)).or_insert(new);
                if at == new {
                    out.named.push(NamedPlacement::default());
                }
                if let Some(named) = out.named.get_mut(at) {
                    named.usages.push(i);
                }
                entry.insert(i, at);
            }
            out.any |= o.higher.is_some() && !o.placements.is_empty();
        }
        out
    }

    /// Where the instance of `node`, the next after `instances`, is: `world` unless that is not
    /// known and a higher usage says it.
    fn place(
        &mut self,
        walk: &Walk<'_>,
        instances: &[Instance],
        node: &Node,
        (mut world, mut written): (World, Written),
    ) -> (World, Written) {
        if !self.any {
            return (world, written);
        }
        let mut names = Vec::new();
        if let (Some(next), Some(above)) = (node.occurrence, node.parent) {
            let direct = self.of_instance.get(above).copied().flatten();
            let direct = direct.map(|(usage, from)| (Upper::Usage(usage), from));
            let up = self.names.get(above).into_iter().flatten();
            let up = up.map(|&(named, from)| (Upper::Named(named), from));
            for (upper, from) in direct.into_iter().chain(up) {
                names.extend(self.by.get(&(upper, next)).map(|&n| (n, from)));
            }
        }
        for &(n, from) in &names {
            let Some(named) = self.named.get_mut(n) else {
                continue;
            };
            if world.placed().is_some() {
                named.not_used = true;
            } else if let Some(World::Placed(from)) = instances.get(from).map(|i| i.world)
                && let Some((local, by)) = named.place(walk, node.definition)
                && let Some(o) = named
                    .usages
                    .first()
                    .and_then(|&o| walk.ps.occurrences.get(o))
                && let placed @ World::Placed(_) = composed(&from, &local, o.entity)
            {
                (world, written) = (placed, by);
            }
        }
        self.names.push(names);
        self.of_instance.push(node.occurrence.zip(node.parent));
        (world, written)
    }

    /// What is to be said: the places not used, and the usages that name one placement together.
    fn warnings(&self, ps: &ProductStructure) -> Vec<ImportWarning> {
        let entities = |of: &dyn Fn(&NamedPlacement, &Occurrence) -> bool| {
            let mut out = Vec::new();
            for named in &self.named {
                let usages = named.usages.iter().filter_map(|&o| ps.occurrences.get(o));
                out.extend(usages.filter(|o| of(named, o)).map(|o| o.entity));
            }
            out.sort_unstable();
            out
        };
        let not_used = entities(&|named, o| named.not_used && !o.placements.is_empty());
        let alike = entities(&|named, _| named.usages.len() > 1);
        let not_used =
            (!not_used.is_empty()).then_some(ImportWarning::OwnPlacesNotUsed { usages: not_used });
        let alike =
            (!alike.is_empty()).then_some(ImportWarning::PlacementNamedTwice { usages: alike });
        not_used.into_iter().chain(alike).collect()
    }
}

impl NamedPlacement {
    /// The place its usages give the instance of definition `child`: none where one of theirs cannot be
    /// formed or two are not the same to the bit, as nothing says which is meant.
    fn place(&mut self, walk: &Walk<'_>, child: usize) -> Option<(Affine, Written)> {
        if let OwnPlace::NotAskedFor = self.place {
            let usages = self.usages.iter();
            let usages = usages.filter_map(|&o| walk.ps.occurrences.get(o));
            let mut places = usages
                .filter(|o| !o.placements.is_empty())
                .map(|o| walk.occurrence(o, child).ok());
            let first = places.next().flatten();
            // The same place may be written with other digits.
            let map = |p: Option<(Affine, Written)>| p.map(|(map, _)| map);
            let one = first.filter(|_| places.all(|p| map(p) == map(first)));
            self.place = one.map_or(OwnPlace::Unknown, |(map, by)| OwnPlace::At(map, by));
        }
        match self.place {
            OwnPlace::At(map, by) => Some((map, by)),
            OwnPlace::NotAskedFor | OwnPlace::Unknown => None,
        }
    }
}

/// The length factor of a representation that lists meshes or mapped items, as the bits of the
/// `f64`: the factors are all above zero, where the bits are in the order of the numbers. `None`
/// where it has none that reads.
type Unit = Option<u64>;

/// That of representation `rep` (entity id) in `lengths`.
fn unit(lengths: &LengthOf, rep: u64) -> Unit {
    let mm = lengths.get(&rep)?.as_ref().ok()?;
    Some(mm.to_bits())
}

/// Meshes of a shape that others of it have, each with the unit it is listed in: beside one of
/// another unit it is a mesh of another size.
type HeldIn = Option<Rc<BTreeSet<(Unit, u64)>>>;

/// The meshes of a shape that others of it have.
#[derive(Clone, Default)]
struct Had {
    /// Those that one listed by the shape's own representations has: only these are left out of
    /// what the part lists. A solid of a sketch is no part of the shape, so it does not stand for
    /// a face that is.
    own: HeldIn,
    /// Those that any has, a sketch's too: these are left out of what a sketch lists.
    any: HeldIn,
}

/// The bodies placed, of the main shapes and of the alternatives, each with whether only
/// construction geometry places it.
#[derive(Default)]
struct Placed {
    main: Vec<(PlacedBody, bool)>,
    others: Vec<(PlacedBody, bool)>,
    /// The shapes that lack something.
    lacking: Vec<LackingShape>,
    /// The main shapes that list an item the file does not have.
    dangling: Vec<DanglingItem>,
    /// Those that a limit left bodies out of.
    cut: Vec<(usize, Kinds<bool>)>,
}

impl Placed {
    /// Adds what the shapes lack by `later`, another walk of the same instances, that this one did
    /// not come to: one of the two may have met a limit before the other.
    fn lacks_more(&mut self, later: Self) {
        let mut known = BTreeMap::new();
        for (at, l) in self.lacking.iter().enumerate() {
            known.insert((l.instance, l.alternative), at);
        }
        for l in later.lacking {
            let at = known.get(&(l.instance, l.alternative));
            if let Some(before) = at.and_then(|at| self.lacking.get_mut(*at)) {
                before.solid = before.solid.or(l.solid);
                before.sheet = before.sheet.or(l.sheet);
            } else {
                self.lacking.push(l);
            }
        }
        let known: BTreeSet<usize> = self.dangling.iter().map(|d| d.instance).collect();
        let more = later.dangling.into_iter();
        self.dangling
            .extend(more.filter(|d| !known.contains(&d.instance)));
    }

    /// Notes that no representation of `part` is walked for `instance`, as a limit is met: it lacks
    /// the bodies `main` has for the part ([`Bringing::main`]), of the kinds that the walk
    /// `places`.
    fn skipped(&mut self, instance: usize, part: usize, main: &[Kinds<bool>], places: Kinds<bool>) {
        let mut cut = main.get(part).copied().unwrap_or_default();
        for (cut, places) in cut.iter_mut().zip(places) {
            *cut &= places;
        }
        if cut != complete::NONE {
            self.cut.push((instance, cut));
        }
    }
}

/// Representations whose items are in one place together.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Shape {
    /// That of a definition: its main one, or its alternative of a representation.
    Part(usize, Option<usize>),
    /// What a mapped item copies: this representation and those that are one shape with it.
    Mapped(usize),
}

/// The greatest ratio of two length factors that are the same unit: 1 part in 10^12 over one,
/// which on its own moves the farthest point a mesh can have in its file by 0.001 mm, and 4
/// roundings of an `f64` for the conversions that gave the two (a foot of 304.8 mm and one of 12
/// inches differ in the last bit).
const SAME_UNIT: f64 = 1.0 + (1e-12 + 4.0 * f64::EPSILON);

/// Whether two length factors are one unit. Only the two decide it, no other unit of the file,
/// and one that is the same unit as each of two others does not make those one. The ratio is
/// compared, not a product, which rounds up by more than this where the factors are so small that
/// they have fewer digits; the ratio is one or more, and rounds by 1 part in 2^53 at most.
///
/// A mesh left out for another ([`Reach::place_mesh`]) is so within this ratio of the one that is
/// placed, for each of their length factors. A face left out for its solid ([`Reach::had_among`])
/// is within it of a listing of the solid, and as that can be left out for another, within its
/// square of the one that is placed: none that is placed gives way to another, as those of a sketch
/// wait for the shape's own ([`Reach::waiting`]). Of the transforms they are mapped by it says
/// nothing.
fn same_unit(a: Unit, b: Unit) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => {
            let (least, greatest) = (f64::from_bits(a.min(b)), f64::from_bits(a.max(b)));
            greatest / least <= SAME_UNIT
        }
        _ => a == b,
    }
}

/// `ps` as it was once read, and its usages (entity ids) that were not: every higher usage was one
/// more child, one that is left out now among them, and an instance of several types was read by its
/// first, which seldom has the parts, so its part was a root. `None` where nothing was read
/// otherwise. It is only for the places of the bodies ([`old_tree`]): what it alone has gets no node.
///
/// perf: one more pass over the instances for a file with such a record.
pub(crate) fn once_read(
    ex: &Exchange,
    ps: &ProductStructure,
) -> Option<(ProductStructure, BTreeSet<u64>)> {
    let kind = |e: &Record| {
        let kind = occurrence_kind(e.name())?;
        (e.name() != "QUANTIFIED_ASSEMBLY_COMPONENT_USAGE").then_some(kind)
    };
    // Those of one type that are no higher ones are read, or not, as they were.
    let otherwise = |id: u64| {
        ex.get(id).is_some_and(|e| {
            occurrence_of(e).is_some_and(|now| {
                now == OccurrenceKind::SpecifiedHigherUsage || e.is_complex() || kind(e).is_none()
            })
        })
    };
    let read = ps.occurrences.iter().map(|o| o.entity);
    if !read
        .chain(ps.left_out.iter().filter_map(P21Error::id))
        .any(otherwise)
    {
        return None;
    }
    let definitions = ps.definitions.iter().enumerate();
    let definitions: BTreeMap<u64, usize> = definitions.map(|(i, d)| (d.entity, i)).collect();
    let now: BTreeMap<u64, &Occurrence> = ps.occurrences.iter().map(|o| (o.entity, o)).collect();
    let mut used = vec![false; ps.definitions.len()];
    let mut occurrences = Vec::new();
    let all = ex.in_id_order();
    for (id, e) in all.iter() {
        let Some(kind) = kind(e) else { continue };
        let part = |at: usize| definitions.get(&e.params().get(at)?.as_ref_id()?).copied();
        let (parent, child) = (part(3), part(4));
        if let Some(used) = child.and_then(|c| used.get_mut(c)) {
            *used = true;
        }
        let Some((parent, child)) = parent.zip(child) else {
            continue;
        };
        occurrences.push(match now.get(&id) {
            Some(&o) => Occurrence {
                higher: None,
                ..o.clone()
            },
            None => Occurrence {
                entity: id,
                kind,
                id: String::new(),
                name: String::new(),
                description: String::new(),
                parent,
                child,
                reference_designator: None,
                higher: None,
                quantity: None,
                placements: Vec::new(),
            },
        });
    }
    let mut not_read: BTreeSet<u64> = now.into_keys().collect();
    for o in &occurrences {
        not_read.remove(&o.entity);
    }
    let roots = used.iter().enumerate().filter(|(_, used)| !**used);
    let then = ProductStructure {
        roots: roots.map(|(i, _)| i).collect(),
        occurrences,
        ..ps.clone()
    };
    Some((then, not_read))
}

/// Numbers the bodies `tree` places by their places in `whole` ([`PlacedBody::number`]), and adds
/// those only `whole` places in one of its instances. `whole` is what [`old_tree`] gives of the
/// file with the layers of its composite parts for parts. `lengths` is what both were made with;
/// `alternatives` says which of the representations it is given for each definition are of an
/// alternative of that (entity ids); it is asked once, for the shapes that `tree` has not met.
/// `not_read` has the usages that `whole` has not ([`once_read`]): the part of the first of them was
/// the root it has.
pub(crate) fn number_as(
    tree: &mut ProductTree,
    whole: ProductTree,
    lengths: &Lengths,
    alternatives: impl FnOnce(&BTreeMap<u64, BTreeSet<u64>>) -> Alternatives,
    not_read: &BTreeSet<u64>,
) {
    let definition = |t: &ProductTree, part: usize| t.parts.get(part).map(|p| p.definition);
    // Each instance of `whole` by its part, the occurrence that places it and its parent.
    let mut of: BTreeMap<_, usize> = BTreeMap::new();
    for (at, i) in whole.instances.iter().enumerate() {
        let by = i.by.as_ref().map(|u| u.entity);
        of.insert((i.parent, by, definition(&whole, i.part)), at);
    }
    let mut then: Vec<Option<usize>> = Vec::with_capacity(tree.instances.len());
    let mut now: BTreeMap<usize, usize> = BTreeMap::new();
    for (at, i) in tree.instances.iter().enumerate() {
        let parent = i.parent.map(|p| then.get(p).copied().flatten());
        let by = i.by.as_ref().map(|u| u.entity);
        let same = match parent {
            Some(None) => None,
            Some(parent) => of.get(&(parent, by, definition(tree, i.part))),
            None => of.get(&(None, by, definition(tree, i.part))),
        }
        .copied()
        .or_else(|| {
            let root = of.get(&(None, None, definition(tree, i.part))).copied();
            root.filter(|r| by.is_some_and(|by| not_read.contains(&by)) && !now.contains_key(r))
        });
        if let Some(same) = same {
            now.insert(same, at);
        }
        then.push(same);
    }
    tree.old_places = whole.old_places;
    // What was placed before a limit has its old place all the same.
    let mut past = match whole.old_places {
        OldPlaces::Counted(places) => places,
        OldPlaces::Unknown => MAX_PLACED,
    };
    let mut before: BTreeMap<(usize, u64, Vec<u64>), PlacedBody> = BTreeMap::new();
    let of_sketches = whole.placed_construction;
    let all = whole.placed.into_iter().chain(of_sketches);
    for mut p in all.filter(|p| p.number < past) {
        if let Some(&instance) = now.get(&p.instance) {
            p.instance = instance;
            before.insert((instance, p.body, p.mapped_by.clone()), p);
        }
    }
    // By one instance and the same mapped items a body is in one place, and as large in each of
    // the representations of one unit.
    let unit = |rep: u64| -> Unit {
        let mm = lengths.of(rep)?.as_ref().ok()?;
        Some(mm.to_bits())
    };
    let bodies = tree.placed.iter_mut().chain(&mut tree.alternatives);
    let bodies = bodies.chain(&mut tree.placed_construction);
    // Those not read then had none, and stand after all others in their own order.
    let later = &lengths.later;
    let (mut new, others): (Vec<_>, Vec<_>) = bodies.partition(|p| later.turn(p.body, p.kind) > 0);
    new.sort_by_key(|p| p.number);
    for p in others.into_iter().chain(new) {
        p.number = match before.entry((p.instance, p.body, p.mapped_by.clone())) {
            Entry::Occupied(was)
                if same_unit(unit(was.get().representation), unit(p.representation)) =>
            {
                was.remove().number
            }
            _ => {
                past += 1;
                past - 1
            }
        };
    }
    let mut left: Vec<PlacedBody> = before.into_values().collect();
    left.sort_by_key(|p| p.number);
    // Their shapes are places in the list of `whole` still.
    let met = tree.shapes.iter().enumerate();
    let mut at: BTreeMap<(usize, u64), usize> = met
        .map(|(at, s)| ((s.part, s.representation), at))
        .collect();
    let mut asked: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for p in &left {
        let part = tree.instances.get(p.instance).map(|i| i.part);
        if let (Some(shape), Some(part)) = (whole.shapes.get(p.shape), part)
            && !at.contains_key(&(part, shape.representation))
            && let Some(d) = definition(tree, part)
        {
            asked.entry(d).or_default().insert(shape.representation);
        }
    }
    let alternatives = alternatives(&asked);
    for p in &mut left {
        let part = tree.instances.get(p.instance).map(|i| i.part);
        let (Some(shape), Some(part)) = (whole.shapes.get(p.shape), part) else {
            continue;
        };
        p.shape = *at.entry((part, shape.representation)).or_insert_with(|| {
            let of = definition(tree, part);
            tree.shapes.push(PartShape {
                part,
                alternative: of.is_some_and(|d| alternatives.contains(&(d, shape.representation))),
                ..shape.clone()
            });
            tree.shapes.len() - 1
        });
    }
    tree.placed_layers = left;
}

/// What the walk of bodies has spent and said ([`Walk::rep`]).
struct Reach<'a> {
    /// Representations walked, across the whole tree (the pin's `visits`). Once they are past
    /// [`MAX_VISITS`] no other is walked, and those being walked are looked at to their ends for
    /// what they list themselves, as the old list's were ([`PlacedBody::number`]).
    visits: usize,
    /// Their bodies, meshes and mapped items looked at.
    looked_at: usize,
    /// The most of these: [`MAX_LOOKED_AT`].
    look_at: usize,
    /// Whether that has been met before the old list ended, or an item a representation lists
    /// twice was left out: how long the old list was is not known then.
    uncounted: bool,
    /// Whether that has been met, or no body and no mesh can be placed any more:
    /// nothing more is walked.
    full: bool,
    /// The bodies of the instance being walked that were met once more by the same mapped items.
    again: usize,
    /// How many bodies there were where the old list ended: it counted those met once more for
    /// [`MAX_PLACED`], in the instance it was at, and stopped there. `None`: it did not end so.
    ended: Option<usize>,
    /// Whether no more bodies of the main shapes and of the alternatives can be placed: the
    /// file has none, or [`MAX_PLACED`] are.
    no_bodies: [bool; 2],
    /// The same of its meshes ([`tessellated::MAX_PLACED_MESHES`]).
    no_meshes: bool,
    /// What was left out, in the order met, each said once.
    warnings: Vec<ImportWarning>,
    /// The mapped items left out: by which representations, and the faults said of each.
    left_out: BTreeMap<u64, (BTreeSet<usize>, Vec<MappedFault>)>,
    /// The meshes placed.
    meshes: Vec<PlacedMesh>,
    /// The first mapped item left out of the shape being walked.
    lacks: Option<u64>,
    /// The first of them that may copy a solid, and a surface model.
    lacks_body: [Option<u64>; 2],
    /// The first item the shape being walked lists that is not in the file.
    dangling: Option<u64>,
    /// Whether a limit left a body out of the shape being walked.
    cut: Kinds<bool>,
    /// The bodies this walk places: those not read once have others ([`complete::TURNS`]).
    places: Kinds<bool>,
    /// The first instance some meshes of which a limit may have left out.
    meshes_cut: Option<usize>,
    /// The mapped items of each mesh placed in the shape of the instance being walked, and itself
    /// after them, with the units it is placed in by them: for each of the items that
    /// of the representation that lists it, as the file writes the target of a mapped item in it as
    /// it does a mesh. The instance, these items and these units are all that its placement is
    /// made of, as an item names one map, and that has its origin and one representation.
    seen: BTreeMap<Vec<u64>, Vec<Vec<Unit>>>,
    /// The place in its list of each body placed in the shape of the instance being walked, by the
    /// mapped items it is reached through and itself after them.
    bodies: BTreeMap<Vec<u64>, usize>,
    /// The meshes only a sketch places in the shape of the instance being walked, in the order met,
    /// each with its items and units as in `seen`. They are placed after all that the shape's own
    /// representations list, so that these stand for them and never take the place of one that
    /// others were left out for.
    waiting: Vec<(PlacedMesh, Vec<u64>, Vec<Unit>)>,
    /// The items and the units of those, to keep each once.
    waits: BTreeSet<(Vec<u64>, Vec<Unit>)>,
    /// The mapped items being walked, with their units.
    path: Vec<(u64, Unit)>,
    /// How far these may put a mesh from where the file does, in the frame of the instance.
    turned: Turned,
    /// Those items, for the digits of their placements.
    through: Vec<Mapping>,
    /// How many of all these placements were worked out so far.
    mappings: usize,
    /// The part being walked and the representation of its shape.
    of: (usize, Given),
    shapes: Shapes,
    /// The length factor of each representation that lists a mesh or a mapped item.
    lengths: &'a LengthOf,
    holders: &'a mut Holders,
    /// The items listed by the representations being walked that a solid or set of theirs has.
    had: Had,
    /// The same of the shapes walked.
    known: BTreeMap<Shape, Had>,
    /// The shapes mapped items copy, as they are walked.
    searches: Searches,
    /// Those met past [`MAX_ASSEMBLY_DEPTH`] ([`Copies::shape`]): each is said once.
    too_deep: BTreeSet<usize>,
}

/// A mapped item being walked. Its digits are looked at once something it copies is placed.
struct Mapping {
    target: Frame,
    origin: Frame,
    /// Where the representation that lists it is.
    world: World,
    /// What is reached through it and those above.
    through: Option<Through>,
}

impl Mapping {
    /// `above` and this, number `place`; `home` is where the instance is.
    fn within(&self, above: &Through, home: &World, place: usize) -> Option<Through> {
        let (home, world) = home.placed().zip(self.world.placed())?;
        let (to, from) = Made::frame(&self.target).zip(Made::frame(&self.origin))?;
        let map = *to.map() * from.map().inverse()?;
        let out = home.inverse()? * *world;
        let turn = Turn::of(Written::of(&to, Some(&from)), map);
        Some(above.and(&turn, place, out))
    }
}

impl Reach<'_> {
    /// What the mapped items being walked reach, in the frame of their instance.
    fn reached(&mut self) -> Through {
        // The outermost is listed by the instance's own representation, which is where that is.
        let home = self.through.first().map(|m| m.world);
        let mut above = Through::default();
        for m in &mut self.through {
            if m.through.is_none() {
                self.mappings += 1;
                let within = home.and_then(|home| m.within(&above, &home, self.mappings));
                // One with no place reaches nothing that has one.
                m.through = Some(within.unwrap_or_default());
            }
            above = m.through.clone().unwrap_or_default();
        }
        above
    }

    /// The place among the shapes of the one being walked.
    fn shape(&mut self, ps: &ProductStructure) -> usize {
        self.shapes.place(ps, self.of.0, self.of.1)
    }

    /// The items that a solid or set listed with them has in `reps`, the representations of
    /// `shape`, each with whether construction geometry leads to it ([`Had`]).
    fn had_among(
        &mut self,
        ps: &ProductStructure,
        shape: Shape,
        reps: impl Iterator<Item = (usize, bool)>,
    ) -> Had {
        // Only a mesh gives way to what has it.
        if self.holders.is_empty() || self.no_meshes {
            return Had::default();
        }
        if let Some(known) = self.known.get(&shape) {
            return known.clone();
        }
        let constructs = |rep: usize| ps.construction.binary_search(&rep).is_ok();
        let reps: Vec<(usize, bool)> = reps.collect();
        let own = reps.iter().filter(|(r, by)| !by && !constructs(*r));
        let own: Vec<usize> = own.map(|(r, _)| *r).collect();
        let all: Vec<usize> = reps.iter().map(|(r, _)| *r).collect();
        let any = self.held_in(ps, &all);
        let own = if own.len() == all.len() || any.is_none() {
            any.clone()
        } else {
            self.held_in(ps, &own)
        };
        let had = Had { own, any };
        self.known.insert(shape, had.clone());
        had
    }

    /// The items of `reps` that a solid or set listed in one of them has: one listed in the same
    /// unit as the item, by the units of the two alone.
    fn held_in(&mut self, ps: &ProductStructure, reps: &[usize]) -> HeldIn {
        let reps = || reps.iter().filter_map(|&r| ps.representations.get(r));
        if !self.holders.take(reps().map(|r| r.items.len()).sum()) {
            return None;
        }
        let mut listed: BTreeMap<Unit, BTreeSet<u64>> = BTreeMap::new();
        for r in reps() {
            let of = listed.entry(self.unit(r.entity)).or_default();
            of.extend(r.items.iter().map(|i| i.entity));
        }
        let mut had = BTreeSet::new();
        // In the order of the units, so those that are one with each stand around it.
        let listed: Vec<_> = listed.into_iter().collect();
        for (at, (unit, items)) in listed.iter().enumerate() {
            let one = |(other, _): &&(Unit, BTreeSet<u64>)| same_unit(*unit, *other);
            let (before, after) = listed.split_at(at);
            let after = after.iter().skip(1).take_while(one);
            let mut near = before.iter().rev().take_while(one).chain(after).peekable();
            let found = if near.peek().is_none() {
                self.holders.had(items)
            } else {
                let mut beside = items.clone();
                // Where the look-ups do not suffice for all, the faces of the rest are kept.
                for (_, others) in near {
                    if !self.holders.take(others.len()) {
                        break;
                    }
                    beside.extend(others);
                }
                self.holders.had(&beside)
            };
            let own = found.into_iter().filter(|i| items.contains(i));
            had.extend(own.map(|i| (*unit, i)));
        }
        (!had.is_empty()).then(|| Rc::new(had))
    }

    /// The length factor of representation `rep` (entity id).
    fn unit(&self, rep: u64) -> Unit {
        unit(self.lengths, rep)
    }

    /// Takes `mesh`, met by the mapped items being walked: places it, or keeps it until the shape's
    /// own are placed where only a sketch places it. No more wait in a shape than can be placed in
    /// all.
    fn meet_mesh(&mut self, mesh: PlacedMesh) {
        let last = (mesh.mesh, self.unit(mesh.representation));
        let (key, units): (Vec<u64>, Vec<Unit>) = self.path.iter().copied().chain([last]).unzip();
        if !mesh.construction {
            self.place_mesh(mesh, key, units);
        } else if !self.waits.contains(&(key.clone(), units.clone())) {
            let limit = tessellated::MAX_PLACED_MESHES;
            if self.waiting.len() < limit {
                self.waits.insert((key.clone(), units.clone()));
                self.waiting.push((mesh, key, units));
            } else {
                self.meshes_cut.get_or_insert(mesh.instance);
                self.say(ImportWarning::MeshesLeftOut { limit });
            }
        }
    }

    /// Places those that wait, up to where the walk ends.
    fn place_waiting(&mut self) {
        self.waits.clear();
        for (mesh, key, units) in core::mem::take(&mut self.waiting) {
            if self.ends(mesh.representation, mesh.instance) {
                return;
            }
            self.place_mesh(mesh, key, units);
        }
    }

    /// Whether no other representation is walked, as a limit is met. Those being walked are still
    /// looked at to their ends where only [`MAX_VISITS`] is ([`Self::ends`]).
    const fn enters_no_more(&self) -> bool {
        self.full || self.visits > MAX_VISITS
    }

    /// Whether the walk ends before the next item, one of representation `rep` (entity id) in
    /// `instance`: as it
    /// has ended, or as more than [`MAX_LOOKED_AT`] items are looked at, which is said.
    fn ends(&mut self, rep: u64, instance: usize) -> bool {
        if !self.full && self.looked_at > self.look_at {
            self.uncounted |= self.ended.is_none();
            self.meshes_cut.get_or_insert(instance);
            self.full = true;
            self.say(ImportWarning::AssemblyLeftOut(Box::new(P21Error::from(
                Limit::TooManyInstances {
                    id: rep,
                    limit: self.look_at,
                },
            ))));
        }
        self.full
    }

    /// Places `mesh`, once in an instance by the same items (`key`) in the same `units`: a shape
    /// written in several representations can list it in each. It is compared with those placed, so
    /// that each one left out is as large as one that is there.
    fn place_mesh(&mut self, mesh: PlacedMesh, key: Vec<u64>, units: Vec<Unit>) {
        let limit = tessellated::MAX_PLACED_MESHES;
        let placed = self.seen.get(&key).map_or(&[][..], Vec::as_slice);
        let is = |of: &Vec<Unit>| of.iter().zip(&units).all(|(a, b)| same_unit(*a, *b));
        let found = placed.iter().position(is);
        // A mesh placed in many units is looked at once for each, so the walk stays bounded.
        self.looked_at += found.unwrap_or(placed.len());
        if found.is_some() {
            return;
        }
        if self.meshes.len() < limit {
            self.seen.entry(key).or_default().push(units);
            self.meshes.push(mesh);
        } else {
            self.meshes_cut.get_or_insert(mesh.instance);
            self.say(ImportWarning::MeshesLeftOut { limit });
            self.no_meshes = true;
            self.full |= self.no_bodies == [true; 2];
        }
    }

    /// Turns to the bodies of `kinds`, which were not read once, with nothing spent; what was said is
    /// not said again.
    fn start_new(&mut self, kinds: Kinds<bool>, no_others: bool) {
        self.visits = 0;
        self.looked_at = 0;
        self.full = false;
        self.no_bodies = [false, no_others];
        self.no_meshes = true;
        self.places = kinds;
        // The order of a shape's listings was found for the bodies and meshes of the first walk.
        self.searches = Searches::new(MAX_SEARCHED);
    }

    /// Whether no more bodies of the shape being walked can be placed.
    const fn no_more_bodies(&self) -> bool {
        let [main, others] = self.no_bodies;
        if self.of.1.alternative { others } else { main }
    }

    /// Notes that the shape being walked lacks what `item`, a mapped item, copies, which may be a
    /// body of `kinds`; but where only a sketch leads to it (`sketched`).
    fn lacks(&mut self, sketched: bool, item: Option<u64>, kinds: Kinds<bool>) {
        if sketched {
            return;
        }
        self.lacks = self.lacks.or(item);
        for (first, lacks) in self.lacks_body.iter_mut().zip(complete::either(kinds)) {
            *first = first.or(item.filter(|_| lacks));
        }
    }

    /// Says that mapped item `item` of representation `rep` is left out: once, wherever it is
    /// met again, but where another representation's units give it another fault.
    fn leave_out(&mut self, rep: usize, item: u64, why: impl FnOnce() -> MappedFault) {
        let (reps, said) = self.left_out.entry(item).or_default();
        if !reps.insert(rep) {
            return;
        }
        let why = why();
        if !said.contains(&why) {
            said.push(why.clone());
            self.warnings
                .push(ImportWarning::MappedItemLeftOut { item, why });
        }
    }

    /// Notes that a limit leaves bodies of `kinds` out of the shape being walked, those of them that
    /// this walk places; but where only a sketch leads to them (`sketched`).
    fn cut(&mut self, sketched: bool, kinds: Kinds<bool>) {
        let kinds = kinds.into_iter().zip(self.places);
        for (cut, (more, places)) in self.cut.iter_mut().zip(kinds) {
            *cut |= more && places && !sketched;
        }
    }

    /// Whether a limit is known to leave bodies of all of `kinds` out of the shape being walked.
    fn has_cut(&self, kinds: Kinds<bool>) -> bool {
        self.cut.iter().zip(kinds).all(|(cut, of)| *cut || !of)
    }

    fn say(&mut self, w: ImportWarning) {
        if !self.warnings.contains(&w) {
            self.warnings.push(w);
        }
    }
}

/// A reference the structure holds that points at nothing (a structure built by hand; `read`
/// never makes one).
fn missing(entity: u64) -> StepError {
    P21Error::entity(entity, EntityCause::Missing).into()
}

/// The definitions no root reaches through the occurrences, said once (the pin's
/// `products_no_root_reaches`, kernel `step_in/mod.rs`): their parent is not in the file, or
/// they are components of one another. The walk places nothing of theirs; their bodies are
/// read all the same.
fn not_reached(ps: &ProductStructure) -> Option<ImportWarning> {
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); ps.definitions.len()];
    for o in &ps.occurrences {
        if let Some(c) = children.get_mut(o.parent) {
            c.push(o.child);
        }
    }
    let below = |d: usize| children.get(d).map_or(&[][..], Vec::as_slice);
    let mut reached = vec![false; ps.definitions.len()];
    let mut todo = ps.roots.clone();
    while let Some(d) = todo.pop() {
        if let Some(r) = reached.get_mut(d)
            && !core::mem::replace(r, true)
        {
            todo.extend(below(d));
        }
    }
    let left: Vec<usize> = (0..reached.len())
        .filter(|&d| reached.get(d) == Some(&false))
        .collect();
    let first = ps.definitions.get(*left.first()?)?;
    // Take away the definitions with no component left among them: what stays is in a loop or
    // above one. A component already reached is in neither.
    let mut open = vec![0_usize; reached.len()];
    let mut parents: Vec<Vec<usize>> = vec![Vec::new(); reached.len()];
    for &d in &left {
        for &c in below(d) {
            if reached.get(c) == Some(&false)
                && let (Some(n), Some(p)) = (open.get_mut(d), parents.get_mut(c))
            {
                *n += 1;
                p.push(d);
            }
        }
    }
    let mut ready: Vec<usize> = left
        .iter()
        .copied()
        .filter(|&d| open.get(d) == Some(&0))
        .collect();
    let mut taken = 0;
    while let Some(d) = ready.pop() {
        taken += 1;
        for &p in parents.get(d).map_or(&[][..], Vec::as_slice) {
            if let Some(n) = open.get_mut(p) {
                *n -= 1;
                if *n == 0 {
                    ready.push(p);
                }
            }
        }
    }
    Some(ImportWarning::ProductsNotReached {
        name: part(ps, first).name,
        looping: taken < left.len(),
        definitions: left
            .iter()
            .filter_map(|&d| ps.definitions.get(d))
            .map(|d| d.entity)
            .collect(),
    })
}

/// The part of definition `d`. Its name is the `PRODUCT`'s, except that a bare number (the `'0'`
/// Onshape gives every product) gives way to the name of the definition's first shape
/// representation that has a usable one (row PF4945, the pin's `given_product_name` and
/// `shape_name`, kernel `step_in/mod.rs`, #31491): Onshape writes each part's and
/// sub-assembly's own name there. Any other name, a placeholder such as `(unnamed)` included,
/// is the product's as the file gives it, and so is a number when no representation is named.
fn part(ps: &ProductStructure, d: &Definition) -> Part {
    let product = d.product.and_then(|p| ps.products.get(p));
    let name = product.map_or_else(String::new, |p| p.name.clone());
    let name = if bare_number(&name) {
        d.shapes
            .iter()
            .filter_map(|&r| ps.representations.get(r))
            .map(|r| r.name.trim())
            .find(|n| !placeholder_identifier(n))
            .map_or(name, str::to_string)
    } else {
        name
    };
    Part {
        definition: d.entity,
        id: d.id.clone(),
        name,
        description: d.description.clone(),
        formation_description: d.formation_description.clone(),
        product_description: product.map_or_else(String::new, |p| p.description.clone()),
        part_number: product.map_or_else(String::new, |p| p.id.clone()),
        revision: d.revision.clone(),
        external_files: Vec::new(),
    }
}

/// A number and nothing else: digits, with only `.`, `-`, `_` and spaces between them (`0`,
/// `12-34`; the pin's `bare_number`).
fn bare_number(n: &str) -> bool {
    let n = n.trim();
    n.chars().any(|c| c.is_ascii_digit())
        && n.chars()
            .all(|c| c.is_ascii_digit() || matches!(c, '.' | '-' | '_' | ' '))
}

/// A name that says nothing as an identifier: empty, an explicit placeholder an exporter gives
/// (`(…)`, `import`, `unnamed`, `body`/`solid`/`shell` with a number, a STEP translator or
/// processor, `none`). A bare number is an identifier here (the pin's `placeholder_identifier`
/// and `generic_name`, kernel `step_in/mod.rs`).
fn placeholder_identifier(n: &str) -> bool {
    let n = n.trim();
    let lower = n.to_ascii_lowercase();
    let numbered = ["body", "solid", "shell"].iter().any(|prefix| {
        n.get(..prefix.len())
            .is_some_and(|s| s.eq_ignore_ascii_case(prefix))
            && n.get(prefix.len()..).is_some_and(|s| {
                s.chars().all(|c| {
                    c.is_ascii_digit()
                        || c.is_ascii_whitespace()
                        || matches!(c, '_' | '-' | '(' | ')')
                })
            })
    });
    n.is_empty()
        || n.starts_with('(')
        || n.eq_ignore_ascii_case("import")
        || n.eq_ignore_ascii_case("unnamed")
        || numbered
        || lower.contains("step translator")
        || lower.contains("step processor")
        || n.eq_ignore_ascii_case("none")
}

/// What the other representations of a part say of a shape (entity id) whose context names no
/// length unit ([`borrowed`]).
#[derive(Default)]
struct Borrowed {
    /// The length factor, where they name exactly one.
    units: BTreeMap<u64, f64>,
    /// Two of them that name different ones, with their length factors.
    several: BTreeMap<u64, [(u64, f64); 2]>,
}

/// The first representation (entity id) of some that names a length unit, with its factor, and the
/// first that names another one.
#[derive(Default)]
struct Named {
    first: Option<(u64, f64)>,
    other: Option<(u64, f64)>,
}

impl Named {
    fn add(&mut self, rep: u64, length: Option<&core::result::Result<f64, UnitsFault>>) {
        let Some(&Ok(length)) = length else {
            return;
        };
        let first = *self.first.get_or_insert((rep, length));
        if self.other.is_none() && first.1 != length {
            self.other = Some((rep, length));
        }
    }
}

/// The length factor of each shape whose context names no length unit, where the other
/// representations of the same part, its construction geometry with them, name exactly one: a
/// body it lists is read in that one. Two different ones say nothing about it. Its construction
/// geometry is what is tied to it without a transformation, and what is so tied to that in turn,
/// as [`construction::items`] lists it, but no shape of another part beyond. Every relationship is
/// looked at a few times in all.
fn borrowed(ps: &ProductStructure, related: &Related, lengths: &Lengths) -> Borrowed {
    let constructs = |rep: usize| ps.construction.binary_search(&rep).is_ok();
    let entity = |rep: usize| ps.representations.get(rep).map_or(0, |r| r.entity);
    let length = |rep: usize| lengths.of(entity(rep));
    let bare =
        |rep: usize| !constructs(rep) && matches!(length(rep), Some(Err(UnitsFault::Missing(_))));
    let mut out = Borrowed::default();
    let all = 0..ps.representations.len();
    if !all.clone().any(bare) {
        return out;
    }
    // The sketches `related` leaves out, and those that each sketch is tied to.
    let mut sketches: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut chained: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, l) in ps.links.iter().enumerate() {
        if l.transformation.is_some() || ps.placing.binary_search(&i).is_ok() {
            continue;
        }
        for (from, sketch) in [(l.rep_1, l.rep_2), (l.rep_2, l.rep_1)] {
            if constructs(from) && constructs(sketch) {
                chained.entry(from).or_default().push(sketch);
            } else if l.construction && constructs(sketch) {
                sketches.entry(from).or_default().push(sketch);
            }
        }
    }
    // The units that the sketches of each chain name, once for all of its sketches: many parts
    // can share a chain.
    let mut chains: Vec<Named> = Vec::new();
    let mut chain_of: BTreeMap<usize, usize> = BTreeMap::new();
    for &start in chained.keys() {
        if chain_of.contains_key(&start) {
            continue;
        }
        let chain = chains.len();
        let mut named = Named::default();
        let mut todo = vec![start];
        while let Some(rep) = todo.pop() {
            if chain_of.contains_key(&rep) {
                continue;
            }
            chain_of.insert(rep, chain);
            named.add(entity(rep), length(rep));
            todo.extend(chained.get(&rep).into_iter().flatten());
        }
        chains.push(named);
    }
    let mut done = vec![false; all.len()];
    for start in all.filter(|&r| bare(r)) {
        if done.get(start).is_none_or(|d| *d) {
            continue;
        }
        // The shapes that are one with `start`, not through a sketch: parts can share one.
        let mut shapes = vec![start];
        let mut named = Named::default();
        let mut at = 0;
        while let Some(&rep) = shapes.get(at) {
            at += 1;
            if let Some(d) = done.get_mut(rep) {
                if *d {
                    continue;
                }
                *d = true;
            }
            let next = sketches.get(&rep).into_iter().flatten();
            for &near in related.links(rep).iter().chain(next).chain([&rep]) {
                named.add(entity(near), length(near));
                let chain = chain_of.get(&near).and_then(|&chain| chains.get(chain));
                for (rep, l) in chain.into_iter().flat_map(|c| [c.first, c.other]).flatten() {
                    named.add(rep, Some(&Ok(l)));
                }
                if !constructs(near) && done.get(near) == Some(&false) {
                    shapes.push(near);
                }
            }
        }
        let bare = shapes.iter().filter(|&&r| bare(r)).map(|&r| entity(r));
        match (named.first, named.other) {
            (Some(first), Some(other)) => out.several.extend(bare.map(|r| (r, [first, other]))),
            (Some((_, unit)), None) => out.units.extend(bare.map(|r| (r, unit))),
            _ => {}
        }
    }
    out
}

pub(crate) struct Walk<'a> {
    /// The shapes kept apart from the parts' main ones.
    pub alternatives: &'a Alternatives,
    pub ps: &'a ProductStructure,
    /// The representations that are one shape.
    pub related: &'a Related,
    /// The shapes mapped items can copy: an alternative of a part is another than its main one,
    /// related to it or not ([`shapes::apart`]).
    copies: Copies,
    /// Which representations have a body.
    bringing: &'a Bringing,
    lengths: &'a Lengths,
    /// The length factor of a shape whose own context names no length unit ([`borrowed`]).
    borrowed: BTreeMap<u64, f64>,
    /// The representation each body, and each item of construction geometry, is read in: the
    /// first, in id order, that lists it, of the products' own before the others.
    read_in: BTreeMap<u64, u64>,
    /// The representation each mesh of the file is read in.
    meshes: &'a BTreeMap<u64, u64>,
    /// The bodies, meshes and mapped items of each representation, each once.
    items: Vec<Vec<&'a Item>>,
    /// The representations looked at so far, for the tests that bound them.
    #[cfg(test)]
    steps: core::sync::atomic::AtomicUsize,
}

impl Walk<'_> {
    /// Counts a representation looked at.
    #[cfg(test)]
    pub fn step(&self) {
        self.steps
            .fetch_add(1, core::sync::atomic::Ordering::Relaxed);
    }

    /// The root definitions that are mapped templates (row PF3209, the pin's
    /// `mapped_template_products`, kernel `step_in/mod.rs`): a flat file (two roots or more and no
    /// assembly occurrence) can define a part's shape once and copy it with `MAPPED_ITEM`s, and
    /// write a `PRODUCT` for that shape too. Such a product is a template, not a part placed at
    /// the world's origin, where every representation of its main shape is reached by a regular
    /// mapping from those of the roots that are kept (whose shapes are not all mapped). A root
    /// mapped only by other templates (a cycle) is kept. Where the walk would pass
    /// [`TEMPLATE_WORK`] steps (or the body or visit limit) nothing is a template, and every
    /// root is read as before. `sketches` is whether a copy among construction geometry counts.
    fn templates(&self, alternatives: &Alternatives, sketches: bool) -> BTreeSet<usize> {
        let roots = &self.ps.roots;
        if roots.len() < 2 || roots.len() > TEMPLATE_WORK || !self.ps.occurrences.is_empty() {
            return BTreeSet::new();
        }
        let mut work = roots.len();
        let mut products: Vec<(usize, Vec<usize>)> = Vec::new();
        for &d in roots {
            let Some(def) = self.ps.definitions.get(d).filter(|d| !d.shapes.is_empty()) else {
                continue;
            };
            let all = shapes::given(self.ps, def, self.related, alternatives);
            let main = all
                .iter()
                .filter(|g| !g.alternative && (sketches || !g.sketched));
            let shapes: Vec<usize> = main.map(|g| g.rep).collect();
            work += shapes.len();
            if work > TEMPLATE_WORK {
                return BTreeSet::new();
            }
            products.push((d, shapes));
        }
        let Some(sources) = self.mapped_shapes(
            products.iter().flat_map(|p| p.1.iter().copied()),
            sketches,
            &mut work,
        ) else {
            return BTreeSet::new();
        };
        let (templates, kept): (Vec<_>, Vec<_>) = products
            .into_iter()
            .partition(|(_, shapes)| shapes.iter().all(|r| sources.contains(r)));
        if templates.is_empty() || kept.is_empty() {
            return BTreeSet::new();
        }
        let Some(placed) = self.mapped_shapes(
            kept.iter().flat_map(|p| p.1.iter().copied()),
            sketches,
            &mut work,
        ) else {
            return BTreeSet::new();
        };
        templates
            .into_iter()
            .filter(|(_, shapes)| shapes.iter().all(|r| placed.contains(r)))
            .map(|(d, _)| d)
            .collect()
    }

    /// The representations a regular mapping reaches from `starts`, following mapped items
    /// down to [`MAX_ASSEMBLY_DEPTH`] (the pin's `mapped_shapes`). Every visit is charged to
    /// `work`, as the tree's walk makes it; `None` where `work` passes [`TEMPLATE_WORK`] or the
    /// bodies listed pass [`MAX_VISITS`] (the walk would refuse). A mapping whose placement is
    /// not finite reaches nothing; one that is finite but singular reaches no shape itself, but
    /// its mapped items are still followed (a nested operator may undo its scale).
    /// Construction geometry is followed where `sketches` says so.
    fn mapped_shapes(
        &self,
        starts: impl Iterator<Item = usize>,
        sketches: bool,
        work: &mut usize,
    ) -> Option<BTreeSet<usize>> {
        let mut frontier: Vec<(usize, Affine)> = starts.map(|r| (r, Affine::IDENTITY)).collect();
        let mut mapped = BTreeSet::new();
        let mut bodies = 0usize;
        for depth in 0..=MAX_ASSEMBLY_DEPTH {
            let mut next = Vec::new();
            for (rep, world) in frontier {
                let Some(r) = self.ps.representations.get(rep) else {
                    continue;
                };
                if !sketches && self.constructs(rep) {
                    continue;
                }
                *work += r.items.len();
                if *work > TEMPLATE_WORK {
                    return None;
                }
                for item in &r.items {
                    match &item.kind {
                        ItemKind::Body(_) if !self.lengths.later.is_new(item) => {
                            bodies += 1;
                            if bodies > MAX_VISITS {
                                return None;
                            }
                        }
                        ItemKind::Mapped { map, target } if depth < MAX_ASSEMBLY_DEPTH => {
                            let Some(m) = self.ps.maps.get(*map) else {
                                continue;
                            };
                            let Some(local) = frame(target)
                                .zip(frame(&m.origin))
                                .and_then(|(target, origin)| Some(target * origin.inverse()?))
                            else {
                                continue;
                            };
                            let placement = world * local;
                            if !placement.is_finite() {
                                continue;
                            }
                            let regular = placement.inverse().is_some();
                            let own = |r: usize| self.related.is_own(m.representation, r);
                            let shapes = self.copies.copied(m.representation).iter().copied();
                            let shapes: Vec<_> = shapes.filter(|&r| sketches || own(r)).collect();
                            *work += shapes.len();
                            if *work > TEMPLATE_WORK {
                                return None;
                            }
                            for shape in shapes {
                                if regular {
                                    mapped.insert(shape);
                                }
                                next.push((shape, placement));
                            }
                        }
                        _ => {}
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            frontier = next;
        }
        Some(mapped)
    }

    /// The representation (entity id) the item `id`, a mesh of the file or any other, is read in.
    pub fn read_in(&self, id: u64) -> Option<u64> {
        self.meshes
            .get(&id)
            .or_else(|| self.read_in.get(&id))
            .copied()
    }

    /// Whether `rep` holds construction geometry.
    fn constructs(&self, rep: usize) -> bool {
        self.ps.construction.binary_search(&rep).is_ok()
    }

    /// `rep` and those that relationships join to it as the same shape, but for what only
    /// construction geometry joins to it: parts that share a sketch are not one shape.
    pub fn shape_of(&self, rep: usize) -> Vec<usize> {
        let mut seen = vec![rep];
        let mut found = BTreeSet::from([rep]);
        let mut at = 0;
        while let Some(&r) = seen.get(at) {
            at += 1;
            #[cfg(test)]
            self.step();
            seen.extend(self.joined(r).iter().filter(|&&next| found.insert(next)));
        }
        seen
    }

    /// What relationships join to `rep` directly, as [`Self::shape_of`] goes on from it.
    pub fn joined(&self, rep: usize) -> &[usize] {
        if self.constructs(rep) {
            return &[];
        }
        self.related.links(rep)
    }

    /// What `reps`, representations of one shape, list so that the order of the listings counts.
    /// The first of a body or mapped item places it, one of the shape's own before one that
    /// construction geometry leads to. A mesh is placed for each unit it is listed in, those of
    /// construction geometry after the others ([`Reach::waiting`]), and what a mapped item copies
    /// has the unit that item is listed in too ([`Reach::place_mesh`]): there the order counts
    /// where two of the units are one.
    fn duplicates(&self, reps: &[usize]) -> Duplicates {
        /// How a listing places what it lists; `None` for a body it does not place.
        #[derive(PartialEq)]
        enum Place<'a> {
            Body(Option<Affine>),
            Mapped(&'a Frame),
        }
        let listed = |&rep: &usize| {
            let entity = self.ps.representations.get(rep).map_or(0, |r| r.entity);
            let items = self.items.get(rep).into_iter().flatten();
            let unit = unit(&self.lengths.meshes, entity);
            items.map(move |item| {
                let place = match &item.kind {
                    ItemKind::Body(_) => {
                        let own = World::Placed(Affine::IDENTITY);
                        Some(Place::Body(match self.sized(item.entity, entity, &own) {
                            World::Placed(at) => Some(at),
                            World::Unplaced(_) => None,
                        }))
                    }
                    ItemKind::Mapped { target, .. } => Some(Place::Mapped(target)),
                    _ => None,
                };
                let of_mesh = match &item.kind {
                    ItemKind::Body(_) | ItemKind::Unread(_) => false,
                    ItemKind::Mapped { .. } => !self.meshes.is_empty(),
                    _ => true,
                };
                Listing {
                    item: item.entity,
                    rep,
                    place,
                    unit: of_mesh.then_some(unit),
                }
            })
        };
        let sketches = self.related.sketched(reps);
        Duplicates::new(reps.iter().flat_map(listed), same_unit, sketches)
    }

    /// The map that places definition `child`, that of `occurrence`, in its parent, and how far it
    /// may be off by the digits written.
    fn occurrence(
        &self,
        occurrence: &Occurrence,
        child: usize,
    ) -> core::result::Result<(Affine, Written), Unplaced> {
        if occurrence.placements.is_empty() {
            return Err(Unplaced::NoRelationship {
                occurrence: occurrence.entity,
            });
        }
        let links: Vec<_> = occurrence
            .placements
            .iter()
            .filter_map(|&l| self.ps.links.get(l))
            .filter(|l| l.transformation.is_some())
            .collect();
        if links.is_empty() {
            return Err(Unplaced::NoTransformation {
                link: occurrence
                    .placements
                    .first()
                    .and_then(|&l| self.ps.links.get(l))
                    .map_or(occurrence.entity, |l| l.entity),
            });
        }
        let mut maps = Vec::with_capacity(links.len());
        for link in &links {
            let related = self.related;
            let (mut first_is_child, mut second_is_child) = (
                related.is_of_part_itself(link.rep_1, child),
                related.is_of_part_itself(link.rep_2, child),
            );
            if !first_is_child && !second_is_child {
                // One that a sketch joins to the child's shape stands for it, as before.
                first_is_child = related.is_of_part(link.rep_1, child);
                second_is_child = related.is_of_part(link.rep_2, child);
            }
            if first_is_child == second_is_child {
                return Err(Unplaced::NotAboutChild { link: link.entity });
            }
            let degenerate = || Unplaced::Degenerate {
                entity: link.entity,
            };
            let map = match &link.transformation {
                Some(Transformation::Frame(f)) => {
                    let to = Made::frame(f).ok_or_else(degenerate)?;
                    (*to.map(), Written::of(&to, None))
                }
                Some(Transformation::Items {
                    item_1,
                    item_2,
                    entity,
                }) => {
                    let (from, to) = if first_is_child {
                        (item_1, item_2)
                    } else {
                        (item_2, item_1)
                    };
                    let bad = || Unplaced::Degenerate { entity: *entity };
                    let from = Made::frame(from).ok_or_else(bad)?;
                    let to = Made::frame(to).ok_or_else(bad)?;
                    let back = from.map().inverse().ok_or_else(bad)?;
                    let one = after(to.map(), &back).ok_or_else(bad)?;
                    (one, Written::of(&to, Some(&from)))
                }
                None => continue,
            };
            maps.push(map);
        }
        // The same place may be written with other digits.
        let first = maps.first().map(|(map, _)| map);
        let same = maps.iter().all(|(map, _)| Some(map) == first);
        let (Some(&one), true) = (maps.first(), same) else {
            return Err(Unplaced::Several {
                occurrence: occurrence.entity,
            });
        };
        Ok(one)
    }

    /// Places the bodies and meshes of `of`, the representations of the shape of `part`, which
    /// is `instance` and stands at `world` ([`Self::rep`]).
    fn shapes(
        &self,
        part: usize,
        of: &[Given],
        world: &World,
        instance: usize,
        lists: &mut Placed,
        reach: &mut Reach<'_>,
    ) {
        for same in of.chunk_by(|a, b| a.shape() == b.shape()) {
            // One shape written in several representations lists its body in each: one
            // placement. An alternative has its own, whatever the main shape has.
            reach.seen.clear();
            reach.bodies.clear();
            let reps = same.iter().map(|g| (g.rep, g.sketched));
            let shape = same.first().and_then(|g| g.shape());
            reach.had = reach.had_among(self.ps, Shape::Part(part, shape), reps);
            for &given in same {
                reach.of = (part, given);
                let out = if given.alternative {
                    &mut lists.others
                } else {
                    &mut lists.main
                };
                let (rep, sketched) = (given.rep, given.sketched);
                self.rep(rep, world, &mut Vec::new(), sketched, instance, out, reach);
            }
            reach.place_waiting();
            let [solid, sheet] = core::mem::take(&mut reach.lacks_body);
            if let Some(item) = reach.lacks.take() {
                let root = shape.and_then(|root| self.ps.representations.get(root));
                lists.lacking.push(LackingShape {
                    instance,
                    alternative: root.map(|r| r.entity),
                    item,
                    solid,
                    sheet,
                });
            }
            // What an alternative lacks is in no total.
            let item = reach.dangling.take().filter(|_| shape.is_none());
            let item = item.map(|item| DanglingItem { instance, item });
            lists.dangling.extend(item);
            let cut = core::mem::take(&mut reach.cut);
            if cut != complete::NONE && shape.is_none() {
                lists.cut.push((instance, cut));
            }
        }
    }

    /// Lists the bodies of representation `rep`, placed by `world`, and those of the
    /// representations its mapped items place. What cannot be walked is left out and said in
    /// `reach` (the pin's `rep_bodies`): a chain of mapped items past [`MAX_ASSEMBLY_DEPTH`],
    /// walks past [`MAX_VISITS`], items past [`MAX_LOOKED_AT`], bodies past [`MAX_PLACED`],
    /// meshes past [`tessellated::MAX_PLACED_MESHES`], a mapped item that cannot be read or
    /// whose placement is not finite. `sketched` is whether construction geometry leads to
    /// `rep`: a body that is listed otherwise too is placed by that, in the place of the first.
    #[allow(clippy::too_many_arguments)]
    fn rep(
        &self,
        rep: usize,
        world: &World,
        via: &mut Vec<u64>,
        sketched: bool,
        instance: usize,
        out: &mut Vec<(PlacedBody, bool)>,
        reach: &mut Reach<'_>,
    ) {
        let Some(r) = self.ps.representations.get(rep) else {
            return;
        };
        if reach.enters_no_more() {
            reach.cut(sketched, self.bringing.representation(rep));
            return;
        }
        let sketched = sketched || self.constructs(rep);
        if via.len() > MAX_ASSEMBLY_DEPTH {
            let kinds = self.bringing.representation(rep);
            reach.lacks(sketched, via.last().copied(), kinds);
            // Said of each once, as `too_deep` lets each shape come here once.
            let fault = P21Error::from(Limit::TooDeep {
                id: r.entity,
                limit: MAX_ASSEMBLY_DEPTH,
            });
            let fault = ImportWarning::AssemblyLeftOut(Box::new(fault));
            reach.warnings.push(fault);
            return;
        }
        reach.visits += 1;
        if reach.visits > MAX_VISITS {
            reach.cut(sketched, self.bringing.representation(rep));
            reach.meshes_cut.get_or_insert(instance);
            reach.say(ImportWarning::AssemblyLeftOut(Box::new(P21Error::from(
                Limit::TooManyInstances {
                    id: r.entity,
                    limit: MAX_VISITS,
                },
            ))));
            return;
        }
        if !sketched {
            reach.dangling = reach.dangling.or_else(|| self.bringing.absent(rep));
        }
        let unit = reach.unit(r.entity);
        let items = self.items.get(rep).map_or(&[][..], Vec::as_slice);
        for (at, item) in items.iter().enumerate() {
            reach.looked_at += 1;
            if reach.ends(r.entity, instance) {
                for item in items.iter().skip(at) {
                    reach.cut(sketched, self.bringing.item(self.ps, item));
                }
                return;
            }
            match &item.kind {
                ItemKind::Body(kind)
                    if reach.no_more_bodies() && self.ps.construction.is_empty() =>
                {
                    let kinds = self.lengths.later.kinds(item.entity, *kind);
                    if !reach.has_cut(kinds)
                        && !reach.bodies.contains_key(&placed_as(via, item.entity))
                    {
                        reach.cut(sketched, kinds);
                    }
                }
                ItemKind::Body(kind) => {
                    if reach.ended.is_none() && out.len() + reach.again >= MAX_PLACED {
                        reach.ended = Some(out.len());
                    }
                    let kinds = self.lengths.later.kinds(item.entity, *kind);
                    let key = placed_as(via, item.entity);
                    reach.again += usize::from(reach.bodies.contains_key(&key));
                    let first = reach.bodies.get(&key).copied();
                    let by_sketch = first.and_then(|at| out.get(at)).map(|(_, by)| *by);
                    // Placed already, and not by construction geometry alone, or by that here too.
                    if by_sketch.is_some_and(|by| !by || sketched) {
                        continue;
                    }
                    if by_sketch.is_none() {
                        if reach.no_more_bodies() {
                            reach.cut(sketched, kinds);
                            continue;
                        }
                        if out.len() >= MAX_PLACED {
                            reach.cut(sketched, kinds);
                            reach.say(ImportWarning::BodiesLeftOut { limit: MAX_PLACED });
                            // The main shapes, the alternatives and the meshes have a limit each.
                            let [main, others] = &mut reach.no_bodies;
                            *(if reach.of.1.alternative { others } else { main }) = true;
                            reach.full |= reach.no_meshes && reach.no_bodies == [true; 2];
                            continue;
                        }
                    }
                    let body = PlacedBody {
                        body: item.entity,
                        kind: *kind,
                        representation: r.entity,
                        instance,
                        shape: reach.shape(self.ps),
                        mapped_by: via.clone(),
                        through: reach.reached(),
                        world: self.sized(item.entity, r.entity, world),
                        number: 0,
                    };
                    if let Some(first) = first.and_then(|at| out.get_mut(at)) {
                        *first = (body, sketched);
                    } else {
                        reach.bodies.insert(key, out.len());
                        out.push((body, sketched));
                    }
                }
                ItemKind::Mapped { map, target } => {
                    let Some(m) = self.ps.maps.get(*map) else {
                        reach.lacks(sketched, Some(item.entity), complete::ALL);
                        continue;
                    };
                    let Some(placed) = mapped(world, target, &m.origin, item.entity) else {
                        let kinds = self.bringing.item(self.ps, item);
                        reach.lacks(sketched, Some(item.entity), kinds);
                        reach.leave_out(rep, item.entity, || MappedFault::NotFinite);
                        continue;
                    };
                    // A shape that nests too deep has nothing to say a second time.
                    let of = self.copies.shape(m.representation);
                    if via.len() == MAX_ASSEMBLY_DEPTH && !reach.too_deep.insert(of) {
                        let kinds = self.bringing.item(self.ps, item);
                        reach.lacks(sketched, Some(item.entity), kinds);
                        continue;
                    }
                    // Nothing it copies is walked: no search, and nothing to hold.
                    if reach.enters_no_more() {
                        reach.cut(sketched, self.bringing.item(self.ps, item));
                        continue;
                    }
                    let searches = &mut reach.searches;
                    let of = |reps: &[usize]| self.duplicates(reps);
                    let (shape, unsettled) =
                        searches.from(self.related, &self.copies, m.representation, of);
                    let limit = MAX_SEARCHED;
                    if unsettled.first {
                        reach.say(ImportWarning::ListingsNotCompared { limit });
                    }
                    if unsettled.order {
                        reach.say(ImportWarning::MeshUnitsNotCompared { limit });
                    }
                    via.push(item.entity);
                    reach.path.push((item.entity, unit));
                    let by_sketch = |r: usize| !self.related.is_own(m.representation, r);
                    let reps = shape.iter().map(|&r| (r, by_sketch(r)));
                    let had = reach.had_among(self.ps, Shape::Mapped(m.representation), reps);
                    let above = core::mem::replace(&mut reach.had, had);
                    // How far those may put a mesh from its place. Without a frame nothing below
                    // has one.
                    let turned = if reach.no_meshes {
                        None
                    } else {
                        let made = Made::frame(target).zip(Made::frame(&m.origin));
                        made.and_then(|(to, from)| reach.turned.then(&to, Some(&from)))
                    };
                    let turned = turned.unwrap_or(Turned::NONE);
                    let outer = core::mem::replace(&mut reach.turned, turned);
                    reach.through.push(Mapping {
                        target: target.clone(),
                        origin: m.origin.clone(),
                        world: *world,
                        through: None,
                    });
                    for &next in shape.iter() {
                        let sketched = sketched || by_sketch(next);
                        self.rep(next, &placed, via, sketched, instance, out, reach);
                    }
                    reach.had = above;
                    reach.turned = outer;
                    reach.through.pop();
                    reach.path.pop();
                    via.pop();
                }
                ItemKind::Unread(why) => {
                    let kinds = self.bringing.item(self.ps, item);
                    reach.lacks(sketched, Some(item.entity), kinds);
                    reach.leave_out(rep, item.entity, || MappedFault::Unread(why.clone()));
                }
                // A mesh: `items` has no other item that holds no body.
                _ => {
                    let had = &reach.had;
                    let had = if sketched { &had.any } else { &had.own };
                    if !reach.no_meshes
                        && !had
                            .as_ref()
                            .is_some_and(|had| had.contains(&(unit, item.entity)))
                    {
                        let shape = reach.shape(self.ps);
                        let through = reach.reached();
                        reach.meet_mesh(PlacedMesh {
                            mesh: item.entity,
                            representation: r.entity,
                            instance,
                            shape,
                            mapped_by: via.clone(),
                            world: self.sized(item.entity, r.entity, world),
                            construction: sketched,
                            turned: reach.turned,
                            through,
                        });
                    }
                }
            }
        }
    }

    /// `world` for a body, a mesh or an item of construction geometry listed by `rep`, scaled when
    /// it was read in a representation with another length unit. A shape without one has that of
    /// its part ([`borrowed`]).
    pub fn sized(&self, id: u64, rep: u64, world: &World) -> World {
        let World::Placed(w) = world else {
            return *world;
        };
        let Some(first) = self.read_in(id).filter(|&first| first != rep) else {
            return *world;
        };
        let here = match self.lengths.of_any(rep) {
            Some(Err(fault)) => Some(self.borrowed.get(&rep).copied().ok_or(*fault)),
            here => here.copied(),
        };
        match (here, self.lengths.of_any(first)) {
            (Some(Err(fault)), _) => World::Unplaced(Unplaced::Units {
                representation: rep,
                fault,
            }),
            (Some(Ok(here)), Some(&Ok(there))) if here != there => {
                match Affine::uniform_scaling(Point3::ORIGIN, here / there) {
                    Ok(s) => composed(w, &s, rep),
                    Err(_) => World::Unplaced(Unplaced::Degenerate { entity: rep }),
                }
            }
            _ => *world,
        }
    }
}

/// What [`Reach::bodies`] has of body `body` reached through the mapped items `via`.
fn placed_as(via: &[u64], body: u64) -> Vec<u64> {
    via.iter().copied().chain([body]).collect()
}

/// Where the mapped item `entity` puts what its map holds, `world` being where the item's own
/// representation is. The pin's `mapped_placement`: `None` for a mapping with no frame, or one
/// whose placement composed with those above it is not finite, which places nothing; the item
/// is left out, the walk goes on.
pub(crate) fn mapped(world: &World, target: &Frame, origin: &Frame, entity: u64) -> Option<World> {
    let World::Placed(w) = world else {
        return Some(*world);
    };
    let (target, back) = (frame(target)?, frame(origin)?.inverse()?);
    // The two of the item itself can flatten it as well as those above it.
    let Some(local) = after(&target, &back) else {
        let finite = (target * back).is_finite();
        return finite.then_some(World::Unplaced(Unplaced::Degenerate { entity }));
    };
    (*w * local)
        .is_finite()
        .then(|| composed(w, &local, entity))
}

/// `outer` after `inner`, placed by `entity` (an occurrence, a mapped item or a
/// representation): [`Unplaced::Degenerate`] naming it where the product leaves the finite
/// range, loses an axis or flattens the part ([`after`]), so that one placement is not placed and
/// the rest of the file still is (PF3203). Each map alone is regular; only their product is not.
pub(crate) fn composed(outer: &Affine, inner: &Affine, entity: u64) -> World {
    after(outer, inner).map_or(
        World::Unplaced(Unplaced::Degenerate { entity }),
        World::Placed,
    )
}

/// `outer` after `inner`, or `None` where the product of the two rounds away what one of them
/// keeps: an entry past the finite range, or a volume that is not the one the two give.
///
/// Three columns that round one by one do not come out in one plane exactly, so asking whether
/// they are independent is not enough: a part that is flattened mostly keeps a determinant that is
/// rounding alone. The volume a map gives is its determinant, and that of the exact product is the
/// product of the two determinants. A map whose own is off by half of that or more has a thickness
/// that is mostly rounding.
pub(crate) fn after(outer: &Affine, inner: &Affine) -> Option<Affine> {
    let map = *outer * *inner;
    if !map.is_finite() {
        return None;
    }
    // perf: nearly every pair ends here. No entry of a column is off by more than three roundings
    // of the sizes added up for it, so the determinant by no more than some 2^-48 of the product of
    // the three sums. They are kept far from where a product could underflow.
    let axes = |m: &Affine| [m.x_axis(), m.y_axis(), m.z_axis()];
    let outer_size = axes(outer).map(Vec3::length);
    let sums = axes(inner).map(|v| {
        let parts = v.to_array().into_iter().zip(outer_size);
        parts.map(|(x, size)| x.abs() * size).sum::<f64>()
    });
    let [x, y, z] = axes(&map);
    if sums.iter().all(|s| (1e-60..=1e60).contains(s))
        && x.dot(y.cross(z)).abs() > 1e-12 * sums.iter().product::<f64>()
    {
        return Some(map);
    }
    let volume = |m: &Affine| {
        let [x, y, z] = axes(m).map(vec3);
        dot3(&x, &cross3(&y, &z))
    };
    let true_volume = volume(outer).mul(&volume(inner));
    // The quotient is 0 where the exact product has no volume, and by itself where the map has none.
    let kept = volume(&map).quotient(&true_volume);
    (0.5 < kept && kept < 1.5).then_some(map)
}

/// The map from a file's frame to its parent: a placement's, or an operator's.
pub(crate) fn frame(f: &Frame) -> Option<Affine> {
    match f {
        Frame::Placement(p) => placement(p),
        Frame::Operator(o) => operator(o),
    }
}

fn vec(v: [f64; 3]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}

/// `AXIS2_PLACEMENT_3D`: Z from `axis` (+Z when absent), X the reference direction made square
/// to it (ISO 10303-42's default when absent). `None` for a direction with no length or a
/// reference along the axis.
pub(crate) fn placement(p: &Placement) -> Option<Affine> {
    let origin = Point3::new(p.origin[0], p.origin[1], p.origin[2]);
    let z = p
        .axis
        .map_or(Some(Vec3::Z), |a| Some(*vec(a).normalized()?))?;
    let hint = p
        .ref_direction
        .map_or_else(|| crate::geom::default_ref(z), vec);
    Some(scx_num::frame::Frame::new(origin, z, hint)?.to_affine())
}

/// `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (and `_NON_UNIFORM`): ISO 10303-42's `base_axis`
/// (Z from `axis3`; X from `axis1` made square to Z; Y from `axis2` made square to both, so a
/// mirrored operator stays one; `Z` x `X` where no `Y` is left), each scaled: `scale` (1 when absent), `scale2` and `scale3`
/// (`scale` when absent). `None` for a direction with no length, a scale of zero or not
/// finite.
pub(crate) fn operator(o: &Operator) -> Option<Affine> {
    operator_axes(o).map(|(map, ..)| map)
}

/// [`operator`]'s map, its axes before they are scaled, and whether its Y is `Z` x `X` for want of
/// one.
pub(crate) fn operator_axes(o: &Operator) -> Option<(Affine, [Vec3; 3], bool)> {
    let z = o
        .axis3
        .map_or(Some(Vec3::Z), |a| Some(*vec(a).normalized()?))?;
    let square = |v: Vec3, to: &[Vec3]| {
        let v = to.iter().fold(v, |v, &t| v - t * v.dot(t));
        v.normalized().map(|u| *u)
    };
    let x = square(
        o.axis1.map_or_else(|| crate::geom::default_ref(z), vec),
        &[z],
    )?;
    // Where nothing is left of `axis2` (or of +Y) the standard derives no Y; the pin's reader
    // (solidcore-step read.rs `operator_axes`) takes `Z` x `X`, so the item is placed.
    let own = square(o.axis2.map_or(Vec3::new(0.0, 1.0, 0.0), vec), &[z, x]);
    let y = own.unwrap_or_else(|| z.cross(x));
    let s = o.scale.unwrap_or(1.0);
    let (sx, sy, sz) = (s, o.scale2.unwrap_or(s), o.scale3.unwrap_or(s));
    if ![sx, sy, sz].iter().all(|v| v.is_finite() && *v != 0.0) {
        return None;
    }
    let origin = Point3::new(o.origin[0], o.origin[1], o.origin[2]);
    let map = Affine::from_axes(x * sx, y * sy, z * sz, origin);
    Some((map, [x, y, z], own.is_none()))
}

#[cfg(test)]
mod tests {
    use std::fmt::Write;

    use scx_num::fmath::powi;

    use super::*;

    #[test]
    fn two_placements_can_flatten_a_part_while_all_three_axes_keep_nonzero_length() {
        // Scale along the local axes, then turn 45 degrees about Z.
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let turned = |x: f64, y: f64, z: f64| {
            Affine::from_axes(
                Vec3::new(c, c, 0.0) * x,
                Vec3::new(-c, c, 0.0) * y,
                Vec3::Z * z,
                Point3::ORIGIN,
            )
        };
        let outer = turned(1e160, 1e-80, 1e-80);
        let inner = turned(1e-80, 1e-80, 1e80);
        for map in [outer, inner] {
            assert_eq!(composed(&Affine::IDENTITY, &map, 1), World::Placed(map));
        }
        // The contribution of the outer Y axis rounds away in both columns.
        let flat = outer * inner;
        assert_ne!(flat.x_axis(), Vec3::ZERO);
        assert_eq!(flat.x_axis(), -flat.y_axis());
        assert_eq!(
            composed(&outer, &inner, 2),
            World::Unplaced(Unplaced::Degenerate { entity: 2 })
        );

        let uneven = turned(1000.0, 0.001, 1.0);
        assert_eq!(
            composed(&uneven, &uneven, 3),
            World::Placed(uneven * uneven)
        );
    }

    /// A turn about Z by 30 degrees after a scale along each axis.
    fn turned(scale: [f64; 3]) -> Affine {
        let (s, c) = (0.5, 0.75_f64.sqrt());
        let [x, y, z] = scale;
        Affine::from_axes(
            Vec3::new(c, s, 0.0) * x,
            Vec3::new(-s, c, 0.0) * y,
            Vec3::Z * z,
            Point3::ORIGIN,
        )
    }

    /// At 30 degrees each column rounds on its own, so the flattened map has a determinant, all of
    /// it rounding: that the axes are independent does not make it a placement.
    #[test]
    fn a_part_flattened_up_to_rounding_is_not_placed() {
        for scales in [[1e160, 1e-80, 1e-80], [1e9, 1e-9, 1.0], [1e9, -1e-9, 1.0]] {
            let one = turned(scales);
            assert_eq!(composed(&Affine::IDENTITY, &one, 1), World::Placed(one));
            let flat = World::Unplaced(Unplaced::Degenerate { entity: 2 });
            assert_eq!(composed(&one, &one, 2), flat, "{scales:?}");
        }
        // The first makes what the second hands it `10^(2k)` times as long as it is thick, across
        // the axes: a double has 16 digits, and with just as many the last one decides.
        for k in (1..=12).filter(|&k| k != 8) {
            let one = turned([powi(10.0, k), powi(0.1, k), 1.0]);
            let placed = composed(&one, &one, 3) == World::Placed(one * one);
            assert_eq!(placed, 2 * k < 16, "{k}");
            // The second alone only makes it small along one of its own axes, which loses nothing.
            let thin = turned([1.0, powi(0.1, 3 * k), 1.0]);
            let turn = turned([1.0; 3]);
            assert_eq!(composed(&turn, &thin, 4), World::Placed(turn * thin), "{k}");
        }
    }

    #[test]
    fn uneven_mirrored_tiny_and_undone_placements_are_kept() {
        let kept = |outer: Affine, inner: Affine| {
            let map = outer * inner;
            assert_eq!(composed(&outer, &inner, 1), World::Placed(map));
            map
        };
        kept(turned([1e3, 1e-3, 1.0]), turned([1e3, 1e-3, 1.0]));
        kept(turned([1e3, -1e-3, 1.0]), turned([1e3, 1e-3, 1.0]));
        kept(turned([-1.0; 3]), turned([1.0; 3]));
        for size in [1e-150, 1e-100, 1e-20, 1e20, 1e100, 1e150] {
            kept(turned([size; 3]), turned([size; 3]));
            kept(turned([size; 3]), turned([1e3 * size, 1e-3 * size, -size]));
        }
        // Along the axes nothing rounds away, however uneven, and the next one undoes it.
        let aligned =
            |x: f64, y: f64| Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z, Point3::ORIGIN);
        let both = kept(aligned(1e160, 1e-80), aligned(1e80, 1e-80));
        kept(both, aligned(1e-240, 1e160));
        let uneven = turned([1e3, 1e-3, 1.0]);
        kept(uneven, uneven.inverse().unwrap());
    }

    /// Where the count of the old places ends at the limit of items looked at, it is not known,
    /// and the bodies the count did not come to have none of its numbers.
    #[test]
    fn a_count_that_a_limit_ends_is_unknown() {
        let text = "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'2;1');\
            FILE_NAME('','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\
            #1=PRODUCT('','p','',(#2));#2=PRODUCT_CONTEXT('',#3,'');#3=APPLICATION_CONTEXT('');\
            #4=PRODUCT_DEFINITION_FORMATION('','',#1);#5=PRODUCT_DEFINITION('','',#4,#6);\
            #6=PRODUCT_DEFINITION_CONTEXT('',#3,'');#7=PRODUCT_DEFINITION_SHAPE('','',#5);\
            #8=GEOMETRIC_REPRESENTATION_CONTEXT('','',3);\
            #10=MANIFOLD_SOLID_BREP('',$);#11=MANIFOLD_SOLID_BREP('',$);\
            #12=MANIFOLD_SOLID_BREP('',$);\
            #20=SHAPE_REPRESENTATION('',(#10,#11,#12),#8);\
            #21=SHAPE_DEFINITION_REPRESENTATION(#7,#20);ENDSEC;END-ISO-10303-21;";
        let ex = scx_p21::parse(text).unwrap().exchange;
        let ps = scx_p21::product::read_assuming(&ex, None).unwrap();
        let related = Related::new(|e| ex.get(e), &ps);
        let lengths = Lengths::default();
        let within = |look_at| {
            let (holders, none) = (&mut Holders::default(), &Alternatives::new());
            let read_in = BTreeMap::from([(10, 20), (11, 20), (12, 20)]);
            let meshes = &BTreeMap::new();
            tree_within(
                &ex, &ps, &related, &lengths, read_in, meshes, holders, none, look_at, false,
            )
            .unwrap()
            .0
        };
        let numbers =
            |t: &ProductTree| -> Vec<_> { t.placed.iter().map(|p| (p.body, p.number)).collect() };
        let all = within(3);
        assert_eq!(all.old_places, OldPlaces::Counted(3));
        assert_eq!(numbers(&all), [(10, 0), (11, 1), (12, 2)]);
        let cut = within(1);
        assert_eq!(cut.old_places, OldPlaces::Unknown);
        assert_eq!(numbers(&cut), [(10, 0)]);
        // The count cut short, for a tree that is not.
        let mut tree = all.clone();
        number_as(
            &mut tree,
            cut.clone(),
            &lengths,
            |_| Alternatives::new(),
            &BTreeSet::new(),
        );
        assert_eq!(tree.old_places, OldPlaces::Unknown);
        let past = [(10, 0), (11, MAX_PLACED), (12, MAX_PLACED + 1)];
        assert_eq!(numbers(&tree), past);
        // And the other way round: what the tree left out has its place beside it.
        let mut tree = cut;
        number_as(
            &mut tree,
            all,
            &lengths,
            |_| Alternatives::new(),
            &BTreeSet::new(),
        );
        assert_eq!(tree.old_places, OldPlaces::Counted(3));
        let left: Vec<_> = tree
            .placed_layers
            .iter()
            .map(|p| (p.body, p.number))
            .collect();
        assert_eq!(
            (numbers(&tree), left),
            (vec![(10, 0)], vec![(11, 1), (12, 2)])
        );
    }

    #[test]
    fn one_unit_is_a_ratio_whatever_the_size_of_the_factors() {
        let unit = |mm: f64| Some(mm.to_bits());
        let one = |a, b| {
            let one = same_unit(a, b);
            assert_eq!(one, same_unit(b, a), "{a:?} and {b:?}");
            one
        };
        for mm in [1.0, 25.4, 1e40, 1e-46, f64::MIN_POSITIVE, f64::MAX] {
            assert!(one(unit(mm), unit(mm)), "{mm:e}");
            assert!(one(unit(mm), unit(mm.next_down())), "{mm:e}");
        }
        assert!(one(unit(1.0), unit(1.000_000_000_001)));
        assert!(!one(unit(1.0), unit(1.000_000_000_001_01)));
        // Three neighbours where a number has so few digits that they are 1.8 parts in 10^12
        // apart: times the ratio allowed, each rounds to the next.
        let a = f64::from_bits(1 << 39);
        let (b, c) = (a.next_up(), a.next_up().next_up());
        assert!(a * SAME_UNIT >= b && b * SAME_UNIT >= c);
        assert!(!one(unit(a), unit(b)) && !one(unit(b), unit(c)) && !one(unit(a), unit(c)));
        let least = f64::from_bits(1);
        assert!(!one(unit(least), unit(least.next_up())));
        assert!(!one(unit(least), unit(f64::MAX)));
        // A unit that is not known is that of no other.
        assert!(one(None, None));
        assert!(!one(None, unit(1.0)));
    }

    /// A part whose shape is given as many representations, all said to be the same, has its
    /// group gone through once, not once for each of them.
    #[test]
    fn the_shapes_of_a_part_are_gone_through_together() {
        const MANY: usize = 1_000;
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;
#4=CARTESIAN_POINT('',(0.,0.,0.));
#6=PRODUCT_DEFINITION('','',$,$);
#7=PRODUCT_DEFINITION_SHAPE('','',#6);
#9=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#4),$);
",
        );
        for rep in 1000..1000 + MANY {
            writeln!(
                text,
                "#{rep}=SHAPE_REPRESENTATION('',(#4),$);
#{}=SHAPE_DEFINITION_REPRESENTATION(#7,#{rep});",
                rep + 5000
            )
            .unwrap();
            if rep > 1000 {
                writeln!(
                    text,
                    "#{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{},#{rep});",
                    rep + 9000,
                    rep - 1
                )
                .unwrap();
            }
        }
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let ps = scx_p21::product::read(&ex).unwrap();
        assert_eq!(ps.definitions[0].shapes.len(), MANY);
        let related = Related::new(|e| ex.get(e), &ps);
        let walk = walk(&ps, &related);
        let given = shapes::given(&ps, &ps.definitions[0], walk.related, walk.alternatives);
        assert_eq!(given.len(), MANY);
        assert_eq!(related.looked(), MANY);
        assert_eq!(construction::items(&walk, &ex).0.len(), 1);
        assert_eq!(related.looked(), 2 * MANY);
    }

    /// A walk of `ps`, `related` with what is one shape in it.
    fn walk<'a>(ps: &'a ProductStructure, related: &'a Related) -> Walk<'a> {
        static NONE: Lengths = Lengths {
            bodies: LengthOf::new(),
            meshes: LengthOf::new(),
            others: LengthOf::new(),
            later: Later::NONE,
        };
        static NO_MESHES: BTreeMap<u64, u64> = BTreeMap::new();
        static NO_ALTERNATIVES: Alternatives = Alternatives::new();
        static NOTHING: Bringing = Bringing::NONE;
        Walk {
            alternatives: &NO_ALTERNATIVES,
            ps,
            copies: Copies::new(related, &[]),
            bringing: &NOTHING,
            related,
            lengths: &NONE,
            borrowed: BTreeMap::new(),
            read_in: BTreeMap::new(),
            meshes: &NO_MESHES,
            items: Vec::new(),
            steps: core::sync::atomic::AtomicUsize::default(),
        }
    }

    /// What stands past the depth is marked in one go: a part's shape maps through 33
    /// representations to one that many others are the same as, and each of these is looked at
    /// a few times, not once for each of the others.
    #[test]
    fn what_is_cut_is_marked_once() {
        const DEEP: usize = 33;
        const MANY: usize = 1_000;
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;
#1=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#2))\
REPRESENTATION_CONTEXT('',''));
#2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#4=CARTESIAN_POINT('',(0.,0.,0.));
#5=AXIS2_PLACEMENT_3D('',#4,$,$);
#6=PRODUCT_DEFINITION('','',$,$);
#7=PRODUCT_DEFINITION_SHAPE('','',#6);
#8=SHAPE_DEFINITION_REPRESENTATION(#7,#1000);
#9=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#4),#1);
",
        );
        for k in 0..DEEP {
            let (rep, item, map) = (1000 + k, 3000 + k, 4000 + k);
            write!(
                text,
                "#{rep}=SHAPE_REPRESENTATION('',(#{item}),#1);\n#{item}=MAPPED_ITEM('',#{map},#5);
#{map}=REPRESENTATION_MAP(#5,#{});\n",
                rep + 1
            )
            .unwrap();
        }
        for rep in 1000 + DEEP..1000 + DEEP + MANY {
            writeln!(text, "#{rep}=SHAPE_REPRESENTATION('',(#4),#1);").unwrap();
            if rep > 1000 + DEEP {
                writeln!(
                    text,
                    "#{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{},#{rep});",
                    rep + 9000,
                    rep - 1
                )
                .unwrap();
            }
        }
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let ps = scx_p21::product::read(&ex).unwrap();
        assert_eq!((ps.links.len(), ps.construction.len()), (MANY - 1, 1));
        let related = Related::new(|e| ex.get(e), &ps);
        let walk = walk(&ps, &related);
        let (items, _, warnings) = construction::items(&walk, &ex);
        assert_eq!(items.len(), 1);
        // The representations past the depth, each said once.
        assert_eq!(warnings.len(), MANY);
        let steps = walk.steps.into_inner();
        assert!((MANY..10 * MANY).contains(&steps), "{steps} steps");
    }
}
