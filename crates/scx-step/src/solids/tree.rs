// Written for solidcorex. Apache-2.0.
//! The tree of a solid a file gives by its construction: what its operations are done on, down to
//! the solids that are given by themselves.
//!
//! [`read()`] makes a list of the tree's nodes, each after those it is made of, so that neither the
//! read nor the build goes down a tree by calling itself. A node that several have is in it once.
//! [`build()`] makes the body of each in that order, keeps it until the last that is made of it, and
//! gives the last. `scx-boolean` does the operations.
//!
//! A file writes a plate with a thousand holes as a thousand differences, each of the one before.
//! One by one, each goes through all that is made so far again. Operations of one kind that follow
//! one another so are one for [`boolean_all`] ([`Tree::joined`]).
//!
//! A half space has no end, so no body is made of it: a solid is cut at its surface ([`split`]) and
//! the one side of it kept.

use std::collections::btree_map::{BTreeMap, Entry};
use std::sync::Arc;

use scx_boolean::{
    BooleanDefect, BooleanError, BooleanOp, NoItems, Tool, boolean, boolean_all, split,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeShape, TransformError};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::error::{EntityCause, InvalidValue, Limit, Unsupported};
use scx_p21::part42::geom::{self, BoxDomain, Solid, SolidOperator};
use scx_p21::part42::read::Reader;
use scx_p21::product::{BodyKind, body_kind, body_of};
use scx_p21::{Exchange, P21Error, Param};
use scx_surface::Surface;

use super::{Plan, Primitive};
use crate::assemble::Assembled;
use crate::geom::{Recognize, surface};
use crate::import::{BuildError, Built, Note, TreeFault};
use crate::products;
use crate::units::Resolved;
use crate::{ClosedModels, ImportedBody, ShellPlan, SolidOrSheet, skeleton};

/// Most nodes read of one tree, each counted once however many are made of it.
pub const MAX_TREE_NODES: usize = 10_000;
/// Most operations and copies of a tree that are each done on what the one before gives, operations of
/// one kind that are done as one counted once.
pub const MAX_TREE_DEPTH: usize = 1_000;
/// Most work of the operations and copies of one tree together, in the units of [`Budget`], where the caller's
/// budget leaves as much. 5,000 holes drilled one after another take half of it.
/// The control points of copied solids are charged to the caller's budget alone, four units each.
pub const MAX_TREE_WORK: u64 = 200_000_000;
/// What a control point of a copied solid is charged, in the units of [`Budget`]: one for each of its
/// numbers and its weight.
const POINT: u64 = 4;
/// Most nodes of a file's trees that are read again for a further tree, after the first read of each;
/// with what the lists that solids are made of have, each time after the first that one is read, in the
/// same tree too ([`Count::list`]). So a file's trees hold no more than so many entries that it does not
/// have itself.
const MAX_AGAIN: usize = 1_000_000;

/// The nodes of a tree, each after those it is made of: the last is the solid.
pub(super) struct Tree {
    nodes: Vec<Node>,
}

/// A node that a body is made of.
struct Node {
    /// The entity.
    entity: u64,
    what: What,
}

/// What a node is made of: others by their place in [`Tree::nodes`].
enum What {
    /// A solid by its construction alone.
    Solid(Plan),
    /// One by its faces, in these shells.
    Shells(Vec<ShellPlan>),
    /// A half space; and the box that ends it, of a `BOXED_HALF_SPACE`.
    Half(Side, Option<Plan>),
    /// A copy of another, moved so.
    Copy(Affine, usize),
    /// What an operation makes of the first and each of the others in turn, these with the entity
    /// of the operation.
    Result(SolidOperator, usize, Vec<(u64, usize)>),
    /// An operation that is done with the one that is made of it.
    Joined,
}

/// One side of a surface.
#[derive(Clone)]
struct Side {
    /// The surface, and its entity.
    surface: Arc<geom::Surface>,
    entity: u64,
    /// Whether it is the side that the normal points away from.
    behind: bool,
}

impl What {
    /// The nodes it is made of.
    fn operands(&self) -> impl Iterator<Item = usize> + '_ {
        let (first, rest) = match self {
            Self::Result(_, first, rest) => (Some(*first), &rest[..]),
            Self::Copy(_, of) => (Some(*of), &[][..]),
            Self::Solid(_) | Self::Shells(_) | Self::Half(..) | Self::Joined => (None, &[][..]),
        };
        first.into_iter().chain(rest.iter().map(|(_, at)| *at))
    }
}

/// The nodes read of a file's trees so far: what a further tree has of them is read again for it.
#[derive(Clone, Default)]
pub(crate) struct Met {
    /// The nodes, each with the number of the tree that had it first.
    nodes: BTreeMap<u64, usize>,
    /// The lists that solids were made of, by the entity that has each, in the same way.
    lists: BTreeMap<u64, usize>,
    again: usize,
    /// The number of the last tree, and what `again` was before it.
    tree: usize,
    before: usize,
    /// Whether the last tree came to a node that 0.8.0 may have read otherwise ([`shells`]).
    several_types: bool,
}

impl Met {
    /// Goes on to the next tree of the file.
    const fn next(&mut self) {
        self.tree += 1;
        self.before = self.again;
        self.several_types = false;
    }

    /// Whether the last tree came to a node of several types that [`Count::of_first`] reads
    /// otherwise. Without one the two counts take the same steps.
    pub(super) const fn has_several_types(&self) -> bool {
        self.several_types
    }

    /// What it was before the last tree, however far that was read.
    pub(super) fn before_last(&self) -> Self {
        let before = |met: &BTreeMap<u64, usize>| {
            let of = met.iter().filter(|(_, tree)| **tree < self.tree);
            of.map(|(id, tree)| (*id, *tree)).collect()
        };
        Self {
            nodes: before(&self.nodes),
            lists: before(&self.lists),
            again: self.before,
            ..Self::default()
        }
    }
}

/// Puts `#id` in `met` for the tree of that number, and gives whether it is new there.
fn is_first(met: &mut BTreeMap<u64, usize>, id: u64, tree: usize) -> bool {
    match met.entry(id) {
        Entry::Vacant(free) => {
            free.insert(tree);
            true
        }
        Entry::Occupied(_) => false,
    }
}

/// How many entries of lists, or nodes gone through again, are one unit of a build's work.
pub(crate) const ENTRIES: usize = 64;

/// The build that a tree is read again for.
struct Again<'a> {
    /// What is left of its budget.
    work: &'a mut Budget,
    /// Whether it is to stop.
    stopped: &'a dyn Fn() -> bool,
    /// The entries charged for that are not read yet.
    ahead: usize,
    /// What ended the read, where the data did not.
    ended: Option<BuildError>,
}

/// What is read for the tree of one solid, counted with that of those before.
pub(super) struct Count<'a> {
    met: &'a mut Met,
    /// The solid.
    of: u64,
    /// None where a file is read, which has limits of its own and no budget.
    build: Option<Again<'a>>,
    /// Whether each node is read by its first type alone, as 0.8.0 did.
    by_first: bool,
}

impl<'a> Count<'a> {
    /// The count of the solid `#of` where its file is read.
    pub(super) const fn of_file(of: u64, met: &'a mut Met) -> Self {
        met.next();
        Self {
            met,
            of,
            build: None,
            by_first: false,
        }
    }

    /// The count of the solid `#of` where only what 0.8.0 read it as is asked: a node of several types
    /// by its first, whatever the others list. It has the limits of a file's read, and as that no
    /// budget and no stop.
    pub(super) const fn of_first(of: u64, met: &'a mut Met) -> Self {
        met.next();
        Self {
            met,
            of,
            build: None,
            by_first: true,
        }
    }

    /// Read a tree or a single sweep with the caller's budget and stop.
    pub(super) fn for_build(
        of: u64,
        met: &'a mut Met,
        stopped: &'a dyn Fn() -> bool,
        work: &'a mut Budget,
    ) -> Self {
        Self {
            met,
            of,
            build: Some(Again {
                work,
                stopped,
                ahead: 0,
                ended: None,
            }),
            by_first: false,
        }
    }

    /// Charges a build for `entries` before they are read, and asks whether it is to stop.
    ///
    /// # Errors
    ///
    /// Any, where the build ends here: [`Again::ended`] has why, and [`read_again`] gives that.
    pub(super) fn charge(&mut self, entries: usize) -> Result<(), P21Error> {
        let Some(build) = &mut self.build else {
            return Ok(());
        };
        let ended = if (build.stopped)() {
            BuildError::Cancelled
        } else {
            let units = entries.saturating_sub(build.ahead).div_ceil(ENTRIES);
            let paid = build.ahead.saturating_add(units.saturating_mul(ENTRIES));
            build.ahead = paid.saturating_sub(entries);
            match build.work.charge(u64::try_from(units).unwrap_or(u64::MAX)) {
                Ok(()) => return Ok(()),
                Err(why) => BuildError::Exhausted(why),
            }
        };
        build.ended = Some(ended);
        let (id, limit) = (self.of, entries);
        Err(Limit::TooManyInstances { id, limit }.into())
    }

    /// Asks a build whether it is to stop, before an entry that is counted is read.
    pub(super) fn go_on(&mut self) -> Result<(), P21Error> {
        self.charge(0)
    }

    /// Counts the node `#id`, before it is read. It is a unit of a build's work.
    fn node(&mut self, id: u64) -> Result<(), P21Error> {
        self.charge(ENTRIES)?;
        let first = is_first(&mut self.met.nodes, id, self.met.tree);
        self.add(usize::from(!first))
    }

    /// Counts the list of the entity `#id`, before its `length` entries are read: the bounds of a face,
    /// the edges of a loop, the segments of a composite curve or the faces of a shell. The first time it
    /// is no more than the file has. Two faces may list one loop, so it is not the area that is counted.
    /// A build is charged for it each time.
    pub(super) fn list(&mut self, id: u64, length: usize) -> Result<(), P21Error> {
        self.charge(length)?;
        let first = is_first(&mut self.met.lists, id, self.met.tree);
        self.add(if first { 0 } else { length })
    }

    /// Counts what is read `again`.
    fn add(&mut self, again: usize) -> Result<(), P21Error> {
        if again == 0 {
            return Ok(());
        }
        self.met.again = self.met.again.saturating_add(again);
        if self.met.again > MAX_AGAIN {
            let (id, limit) = (self.of, MAX_AGAIN);
            return Err(Limit::TooManyInstances { id, limit }.into());
        }
        Ok(())
    }
}

/// What is still to be done of a tree.
enum Step {
    /// To read the node.
    Read(u64),
    /// To place it after those it is made of, which are read.
    Place(u64, Made),
}

/// What a node is made of, by entity.
enum Made {
    /// What the root of its tree is.
    Root(u64),
    Copy(Affine, u64),
    Result(SolidOperator, [u64; 2]),
}

/// The tree of the solid `#id`.
///
/// # Errors
///
/// What the data has wrong, at the node that has it and within `#id`: the causes of
/// [`Reader::solid`] and [`super::planned`], and of the shells of a solid that has faces;
/// [`EntityCause::Cycle`] for a node made of itself; [`Limit::TooManyInstances`] past
/// [`MAX_TREE_NODES`], before more is read, and [`Limit::TooDeep`] past [`MAX_TREE_DEPTH`].
pub(super) fn read(
    ex: &Exchange,
    id: u64,
    context: &Resolved,
    count: &mut Count<'_>,
) -> Result<Tree, P21Error> {
    let tree = nodes(ex, id, context, count).and_then(|tree| tree.joined(count));
    tree.map_err(|e| e.within(id))
}

/// The tree of `body`, read again for its build on what is left of `work`, which ends once it is
/// `stopped`. The work of each node and of each list is charged before it is read, and `stopped` is
/// asked then, and again for every group of up to [`skeleton::REFS_AT_ONCE`] references that is
/// collected. A curve's own record is read whole.
///
/// # Errors
///
/// [`BuildError::Cancelled`], [`BuildError::Exhausted`], and [`BuildError::Malformed`] as [`read()`].
pub(super) fn read_again(
    ex: &Exchange,
    body: &ImportedBody,
    stopped: &dyn Fn() -> bool,
    work: &mut Budget,
) -> Result<Tree, BuildError> {
    let mut met = Met::default();
    let mut count = Count::for_build(body.entity, &mut met, stopped, work);
    let tree = read(ex, body.entity, &body.context, &mut count);
    match count.build.and_then(|build| build.ended) {
        Some(why) => Err(why),
        None => Ok(tree?),
    }
}

fn nodes(
    ex: &Exchange,
    id: u64,
    context: &Resolved,
    count: &mut Count<'_>,
) -> Result<Tree, P21Error> {
    let mut reader = Reader::new(ex, context.units);
    let mut tree = Tree { nodes: Vec::new() };
    // The place of each node, none while what it is made of is still read.
    let mut placed: BTreeMap<u64, Option<usize>> = BTreeMap::new();
    let mut steps = vec![Step::Read(id)];
    while let Some(step) = steps.pop() {
        count.go_on()?;
        let node = match step {
            Step::Read(node) => node,
            Step::Place(node, made) => {
                let of = |id: u64| placed.get(&id).copied().flatten();
                let cycle = || P21Error::entity(node, EntityCause::Cycle);
                let place = match made {
                    Made::Root(root) => of(root).ok_or_else(cycle)?,
                    Made::Copy(by, parent) => {
                        let parent = of(parent).ok_or_else(cycle)?;
                        tree.add(node, What::Copy(by, parent))
                    }
                    Made::Result(operator, [first, second]) => {
                        let first = of(first).ok_or_else(cycle)?;
                        let rest = vec![(node, of(second).ok_or_else(cycle)?)];
                        tree.add(node, What::Result(operator, first, rest))
                    }
                };
                placed.insert(node, Some(place));
                continue;
            }
        };
        match placed.get(&node) {
            Some(Some(_)) => continue,
            Some(None) => return Err(P21Error::entity(node, EntityCause::Cycle)),
            None if placed.len() >= MAX_TREE_NODES => {
                let limit = MAX_TREE_NODES;
                return Err(Limit::TooManyInstances { id, limit }.into());
            }
            None => placed.insert(node, None),
        };
        count.node(node)?;
        let made = if let Some(shells) = shells(ex, node, count)? {
            What::Shells(shells)
        } else {
            match reader.solid(node)? {
                Solid::Csg { root } => {
                    steps.push(Step::Place(node, Made::Root(root)));
                    steps.push(Step::Read(root));
                    continue;
                }
                Solid::Replica {
                    parent,
                    transformation,
                } => {
                    let by = products::operator(&transformation).ok_or_else(|| {
                        let why = InvalidValue::SolidPlacement;
                        P21Error::entity(node, EntityCause::Invalid(why))
                    })?;
                    steps.push(Step::Place(node, Made::Copy(by, parent)));
                    steps.push(Step::Read(parent));
                    continue;
                }
                Solid::HalfSpace {
                    base,
                    agreement,
                    enclosure,
                } => half(node, (base, agreement), enclosure, ex, &mut reader)?,
                Solid::Boolean {
                    operator,
                    first,
                    second,
                } => {
                    steps.push(Step::Place(node, Made::Result(operator, [first, second])));
                    steps.extend([Step::Read(second), Step::Read(first)]);
                    continue;
                }
                solid => What::Solid(super::planned(
                    ex,
                    node,
                    &solid,
                    &mut reader,
                    context,
                    count,
                )?),
            }
        };
        let place = tree.add(node, made);
        placed.insert(node, Some(place));
    }
    Ok(tree)
}

/// A node of a tree as the writer takes it.
pub(crate) struct Listed {
    /// The entity.
    pub entity: u64,
    /// What the file says there; none for a solid by its faces.
    pub solid: Option<Solid>,
    /// The places of those it is made of among the nodes before it, in the order the file has them.
    pub of: Vec<usize>,
}

/// The nodes of the tree whose root is `#root`, within the limits of [`read()`].
///
/// # Errors
///
/// As [`read()`].
pub(super) fn listed(
    ex: &Exchange,
    root: u64,
    context: &Resolved,
    count: &mut Count<'_>,
) -> Result<Vec<Listed>, P21Error> {
    let tree = nodes(ex, root, context, count)?;
    let reader = Reader::new(ex, context.units);
    let mut out = Vec::with_capacity(tree.nodes.len());
    for node in &tree.nodes {
        count.charge(ENTRIES)?;
        let solid = match node.what {
            What::Shells(_) => None,
            _ => Some(reader.solid(node.entity)?),
        };
        out.push(Listed {
            entity: node.entity,
            solid,
            of: node.what.operands().collect(),
        });
    }
    // How deep it is counts as in the build, operations of one kind once.
    tree.joined(count)?;
    Ok(out)
}

/// The shells of the solid `#id`, where it is one by its faces: each of them, and each list of the bounds
/// of a face, counted before one is read.
fn shells(
    ex: &Exchange,
    id: u64,
    count: &mut Count<'_>,
) -> Result<Option<Vec<ShellPlan>>, P21Error> {
    let e = ex.get(id);
    let name = e.map_or("", |e| e.name());
    let (first, all) = (body_kind(name), e.and_then(body_of));
    let by_faces = all.is_some_and(|k| !k.is_constructed());
    if e.is_some_and(scx_p21::Instance::is_complex) && (by_faces || first != all) {
        count.met.several_types = true;
    }
    let kind = if count.by_first { first } else { all };
    match kind {
        Some(
            kind @ (BodyKind::ManifoldSolidBrep | BodyKind::BrepWithVoids | BodyKind::FacetedBrep),
        ) => {
            let listed = |e| {
                if count.by_first {
                    Ok(skeleton::listed_by_first(ex, e))
                } else {
                    skeleton::listed(ex, id, e)
                }
            };
            let listed = e.map(listed).transpose()?;
            for (shell, faces) in listed.into_iter().flatten() {
                // And the shell itself.
                count.list(shell, faces.len() + 1)?;
                for id in faces.iter().filter_map(Param::as_ref_id) {
                    count.go_on()?;
                    if let Some((face, bounds)) = skeleton::bounds_listed(ex, id) {
                        count.list(face, bounds)?;
                    }
                }
            }
            let body = if count.by_first {
                skeleton::first_while
            } else {
                skeleton::body_while
            };
            let read = body(ex, id, kind, ClosedModels::Solids, &mut || count.go_on())?;
            Ok(Some(read.1))
        }
        Some(BodyKind::ShellBasedSurfaceModel | BodyKind::FaceBasedSurfaceModel) => {
            let why = EntityCause::WrongType {
                expected: "a solid or a BOOLEAN_RESULT",
                found: name.to_owned(),
            };
            Err(P21Error::entity(id, why))
        }
        _ => Ok(None),
    }
}

/// The half space `#node` on the side of the surface `#base` that its normal points away from
/// (`behind`), or on the other.
fn half(
    node: u64,
    (base, behind): (u64, bool),
    enclosure: Option<BoxDomain>,
    ex: &Exchange,
    reader: &mut Reader<'_>,
) -> Result<What, P21Error> {
    let surface = reader.surface(base).map_err(|e| e.within(node))?;
    // Those that part space in two. A cone parts it in three, and no other is without an end.
    let parts = matches!(
        &*surface,
        geom::Surface::Plane { .. }
            | geom::Surface::Cylinder { .. }
            | geom::Surface::Sphere { .. }
            | geom::Surface::Torus { .. }
    );
    if !parts {
        let name = ex.get(base).map_or("", |e| e.name()).to_owned();
        let why = Unsupported::Entity { id: base, name };
        return Err(P21Error::Unsupported(why).within(node));
    }
    let side = Side {
        surface,
        entity: base,
        behind,
    };
    let Some(of) = enclosure else {
        return Ok(What::Half(side, None));
    };
    let [x, y, z] = of.corner;
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).ok_or_else(|| {
        let why = InvalidValue::SolidPlacement;
        P21Error::entity(node, EntityCause::Invalid(why))
    })?;
    let bounds = Plan::Primitive(Primitive::Block(at, of.size));
    Ok(What::Half(side, Some(bounds)))
}

impl Tree {
    /// Adds a node made of those before it, and its place.
    fn add(&mut self, entity: u64, what: What) -> usize {
        self.nodes.push(Node { entity, what });
        self.nodes.len() - 1
    }

    /// The tree of a trial, whose areas pay for what they are read and joined by.
    pub(super) fn priced(mut self) -> Self {
        for node in &mut self.nodes {
            if let What::Solid(Plan::Extruded(area, _) | Plan::Revolved(area, ..)) = &mut node.what
            {
                area.priced = true;
            }
        }
        self
    }

    /// Whether a disc swept along a curve is one of the nodes.
    pub(super) fn has_disc(&self) -> bool {
        let disc = |n: &Node| matches!(n.what, What::Solid(Plan::Swept(_)));
        self.nodes.iter().any(disc)
    }

    /// How many nodes are made of each.
    fn uses(&self) -> Vec<usize> {
        let mut uses = vec![0; self.nodes.len()];
        for at in self.nodes.iter().flat_map(|n| n.what.operands()) {
            if let Some(uses) = uses.get_mut(at) {
                *uses += 1;
            }
        }
        uses
    }

    /// The tree with each operation whose first operand is one of the same kind, that nothing else
    /// is made of, joined with that: `(a - b) - c` is `a` less both.
    fn joined(mut self, count: &mut Count<'_>) -> Result<Self, P21Error> {
        // Each node is gone through for its uses, here and for the build, and to join it.
        count.charge(self.nodes.len().saturating_mul(3))?;
        let uses = self.uses();
        // How many operations stand one on the other up to each node.
        let mut heights = vec![0; self.nodes.len()];
        for at in 0..self.nodes.len() {
            count.go_on()?;
            let (done, open) = self.nodes.split_at_mut(at);
            let Some(Node { entity, what }) = open.first_mut() else {
                continue;
            };
            let entity = *entity;
            let height = |of: usize| heights.get(of).copied().unwrap_or(0);
            let mut under = what.operands().map(|of| height(of) + 1).max();
            if let What::Result(operator, first, rest) = what
                && uses.get(*first) == Some(&1)
                && let Some(before) = done.get_mut(*first)
                && matches!(&before.what, What::Result(of, ..) if of == operator)
                && let What::Result(_, start, mut others) =
                    core::mem::replace(&mut before.what, What::Joined)
            {
                let beside = rest.iter().map(|(_, of)| height(*of) + 1);
                under = beside.chain([height(*first)]).max();
                others.append(rest);
                (*first, *rest) = (start, others);
            }
            let under = under.unwrap_or(0);
            if under > MAX_TREE_DEPTH {
                let limit = MAX_TREE_DEPTH;
                return Err(Limit::TooDeep { id: entity, limit }.into());
            }
            if let Some(height) = heights.get_mut(at) {
                *height = under;
            }
        }
        Ok(self)
    }
}

/// How the body of a solid by its faces is built, on what is left of a budget.
pub(crate) type ByFaces =
    fn(&Exchange, &ImportedBody, &mut Cx<'_>, &mut Budget) -> Result<Built, BuildError>;

/// What the build of a tree may still do.
struct Left<'a> {
    /// All of it: what is left of the build's budget.
    all: &'a mut Budget,
    /// Its operations and copies.
    operations: Budget,
}

impl Left<'_> {
    /// Charges `work` to both, where both have it.
    fn charge(&mut self, work: u64) -> Result<(), Exhausted> {
        self.all.charge(work)?;
        self.operations.charge(work)
    }

    /// Charges a copy of `body` before it is made: a unit for each face and each edge to both, and
    /// [`POINT`] for each control point to the build's budget alone. So a larger budget lets every
    /// copy through that its faces and edges do.
    fn charge_copy(&mut self, body: &Brep) -> Result<(), Exhausted> {
        self.charge((body.faces().len() + body.edges().len()) as u64)?;
        self.all.charge(own_points(body).saturating_mul(POINT))
    }
}

/// What a node of a tree is once it is built.
enum Space {
    /// This much.
    Body(Brep),
    /// All behind the surface (`true`: what its normal points away from), or all before it.
    Half(Surface, bool),
    /// Nothing: the operation left none of its operands.
    Empty,
}

impl Space {
    const fn body(&self) -> Option<&Brep> {
        match self {
            Self::Body(body) => Some(body),
            Self::Half(..) | Self::Empty => None,
        }
    }
}

/// The body of `tree`, that of `body`, and what the builds of the solids in it changed in the
/// file's data.
///
/// # Errors
///
/// [`BuildError::Tree`] with the operation that is refused, the last where several are done as one
/// ([`TreeFault::Joined`]), the solid by faces that is not built or not sound, or an operation that
/// leaves nothing of the whole; the errors of [`super::made`]. Each names its node. [`BuildError::Cancelled`] once `cx.stop` is set.
pub(super) fn build(
    ex: &Exchange,
    body: &ImportedBody,
    tree: Tree,
    by_faces: ByFaces,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Assembled), BuildError> {
    let mut parts = Assembled::default();
    let mut left = Left {
        all: work,
        operations: Budget::new(MAX_TREE_WORK),
    };
    // How many nodes are still to be made of each, and those built that some are.
    let mut uses = tree.uses();
    let mut held: Vec<Option<Space>> = Vec::with_capacity(tree.nodes.len());
    let mut last = body.entity;
    for Node { entity, what } in tree.nodes {
        if cx.stop.is_set() {
            return Err(BuildError::Cancelled);
        }
        last = entity;
        let used: Vec<usize> = what.operands().collect();
        let space = match what {
            What::Joined => None,
            What::Solid(plan) => {
                let (made, notes) = super::made(ex, entity, plan, &body.context, cx, left.all)?;
                parts.notes.extend(notes);
                Some(Space::Body(made))
            }
            What::Half(side, bounds) => {
                let half = half_space(&side, cx, left.all)?;
                Some(match bounds {
                    None => half,
                    Some(plan) => {
                        let made = super::made(ex, entity, plan, &body.context, cx, left.all)?;
                        parts.notes.extend(made.1);
                        let bounds = Space::Body(made.0);
                        let rest = [(entity, &half)];
                        let op = SolidOperator::Intersection;
                        operate(op, &bounds, &rest, cx, &mut left)?
                    }
                })
            }
            What::Copy(by, of) => match held.get(of).and_then(Option::as_ref) {
                Some(Space::Body(body)) => {
                    left.charge_copy(body)
                        .map_err(|e| of_boolean(entity, e.into()))?;
                    let made = copy(body, &by, *cx.doc, cx.stop);
                    // Where the stop came while it was made, the copy isn't handed on.
                    if cx.stop.is_set() {
                        return Err(BuildError::Cancelled);
                    }
                    Some(Space::Body(
                        made.map_err(|why| BuildError::tree(entity, why))?,
                    ))
                }
                Some(Space::Empty) => Some(Space::Empty),
                // The read lets no half space be copied.
                Some(Space::Half(..)) | None => {
                    return Err(BuildError::tree(entity, TreeFault::Unbounded));
                }
            },
            What::Shells(shells) => {
                let solid = ImportedBody {
                    entity,
                    number: ImportedBody::UNNUMBERED,
                    name: String::new(),
                    kind: SolidOrSheet::Solid,
                    shells,
                    ..body.clone()
                };
                let made = faces(ex, &solid, by_faces, &mut parts, cx, left.all)?;
                Some(Space::Body(made))
            }
            What::Result(operator, first, rest) => {
                // Each stands before this one, and is kept until its last use.
                let of = |at: usize| held.get(at).and_then(Option::as_ref);
                let rest = rest.iter().map(|&(node, at)| Some((node, of(at)?)));
                let (Some(first), Some(rest)) = (of(first), rest.collect::<Option<Vec<_>>>())
                else {
                    let missing = BooleanError::Defect(BooleanDefect::Build);
                    return Err(of_boolean(entity, missing));
                };
                Some(operate(operator, first, &rest, cx, &mut left)?)
            }
        };
        for of in used {
            if let (Some(uses), Some(done)) = (uses.get_mut(of), held.get_mut(of)) {
                *uses = uses.saturating_sub(1);
                if *uses == 0 {
                    *done = None;
                }
            }
        }
        held.push(space);
    }
    match held.pop().flatten() {
        Some(Space::Body(made)) => Ok((made, parts)),
        Some(Space::Half(..)) => Err(BuildError::tree(last, TreeFault::Unbounded)),
        Some(Space::Empty) | None => Err(BuildError::tree(last, TreeFault::Empty)),
    }
}

/// The body of `solid`, one by its faces, which an operation can only be done on where it is sound.
/// Where the check does not know, it is done and [`Note::OperandUndecided`] says so.
fn faces(
    ex: &Exchange,
    solid: &ImportedBody,
    by_faces: ByFaces,
    parts: &mut Assembled,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Brep, BuildError> {
    let fault = |cause| BuildError::tree(solid.entity, cause);
    let built = by_faces(ex, solid, cx, work).map_err(|e| match e.kind() {
        ErrorKind::Cancelled => BuildError::Cancelled,
        _ => fault(TreeFault::Operand(Box::new(e))),
    })?;
    if !built.findings.list.is_empty() {
        return Err(fault(TreeFault::Unsound(built.findings.list.len())));
    }
    parts.recognized.extend(built.recognized);
    parts.raised.extend(built.raised);
    parts.notes.extend(built.notes);
    let checks = built.findings.undecided.len();
    if checks > 0 {
        let solid = solid.entity;
        parts.notes.push(Note::OperandUndecided { solid, checks });
    }
    Ok(built.body)
}

/// The half space on `side` of its surface.
fn half_space(side: &Side, cx: &Cx<'_>, budget: &mut Budget) -> Result<Space, BuildError> {
    let mut rec = Recognize {
        accuracy: Accuracy::ZERO,
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget,
        stop: cx.stop,
    };
    let made = surface(&side.surface, &mut rec).map_err(|why| why.at(side.entity))?;
    Ok(Space::Half(made.0, side.behind))
}

/// The control points of the surfaces and curves of `body`, those of its curves on faces too: a copy
/// has all of them for itself.
fn own_points(body: &Brep) -> u64 {
    let faces = body.faces().map(|f| {
        let own = match f.surface() {
            Surface::Nurbs(n) => n.points().points().len(),
            // The curve it is made of has fewer than its net.
            Surface::Procedural(p) => p.net().points().points().len(),
            _ => 0,
        };
        let uses = f.uses().map(|u| u.geom().stored_points());
        uses.fold(own as u64, u64::saturating_add)
    });
    let edges = body.edges().map(|e| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.points().len() as u64,
        _ => 0,
    });
    faces.chain(edges).fold(0, u64::saturating_add)
}

/// `body` moved by `by`, which may mirror and scale it. Once `stop` is set the move ends
/// ([`TransformError::Stopped`]), and one that is whole by then isn't finished. The finish itself
/// doesn't ask `stop`.
fn copy(body: &Brep, by: &Affine, doc: Document, stop: &Stop) -> Result<Brep, TreeFault> {
    let mut draft = body.edit();
    draft
        .transform_until(by, &doc, stop)
        .map_err(TreeFault::Copy)?;
    if stop.is_set() {
        return Err(TreeFault::Copy(TransformError::Stopped));
    }
    let made = draft.finish(&doc);
    made.map(|(body, _)| body)
        .map_err(|why| TreeFault::Unfinished(why.cause))
}

/// What `operator` makes of `first` and each of `rest` in turn, these with the entity of the
/// operation. An operation on nothing is none for `scx-boolean`, and one on a half space a cut.
///
/// # Errors
///
/// [`BuildError::Tree`] with the operation that is refused; [`TreeFault::Joined`] with the last of
/// several that are done as one.
fn operate(
    operator: SolidOperator,
    first: &Space,
    rest: &[(u64, &Space)],
    cx: &mut Cx<'_>,
    left: &mut Left<'_>,
) -> Result<Space, BuildError> {
    // The first operand is one of the first operation.
    let own = rest.first().map(|(node, _)| (*node, first));
    let all = || own.into_iter().chain(rest.iter().copied());
    let unbounded = |node| Err(BuildError::tree(node, TreeFault::Unbounded));
    let (op, mut others): (_, Vec<(u64, &Space)>) = match operator {
        SolidOperator::Union => {
            if let Some((node, _)) = all().find(|(_, of)| matches!(of, Space::Half(..))) {
                return unbounded(node);
            }
            (BooleanOp::Union, all().collect())
        }
        SolidOperator::Difference => match (first, own) {
            (Space::Half(..), Some((node, _))) => return unbounded(node),
            (Space::Empty, _) => return Ok(Space::Empty),
            _ => (BooleanOp::Subtract, all().collect()),
        },
        SolidOperator::Intersection => {
            if all().any(|(_, of)| matches!(of, Space::Empty)) {
                return Ok(Space::Empty);
            }
            (BooleanOp::Intersect, all().collect())
        }
    };
    // The first solid is what the others are done on: whichever it is, but in a difference, whose
    // first operand is one here.
    let Some(at) = others.iter().position(|(_, of)| of.body().is_some()) else {
        let half = others.iter().any(|(_, of)| matches!(of, Space::Half(..)));
        return match rest.last() {
            Some((node, _)) if half => unbounded(*node),
            _ => Ok(Space::Empty),
        };
    };
    let Space::Body(first) = others.remove(at).1 else {
        return Ok(Space::Empty);
    };
    let mut made: Option<Brep> = None;
    // The cuts go first: they leave less for the others.
    for (node, of) in &others {
        let Space::Half(surface, behind) = of else {
            continue;
        };
        // A difference keeps the other side.
        let behind = *behind == (op == BooleanOp::Intersect);
        let so_far = made.as_ref().unwrap_or(first);
        let cut = metered(cx, left, |cx| side_of(so_far, surface, behind, cx));
        match cut.map_err(|why| of_boolean(*node, why))? {
            Some(cut) => made = Some(cut),
            None => return Ok(Space::Empty),
        }
    }
    let bodies = others.iter().filter_map(|(n, of)| Some((*n, of.body()?)));
    let bodies: Vec<(u64, &Brep)> = bodies.collect();
    let so_far = made.as_ref().unwrap_or(first);
    let done = match &bodies[..] {
        [] => return Ok(Space::Body(made.unwrap_or_else(|| first.clone()))),
        [(node, by)] => metered(cx, left, |cx| boolean(so_far, by, op, cx).map(done))
            .map_err(|why| of_boolean(*node, why)),
        // Several of one kind are one operation, done once. Where that is refused, it does not say
        // by which of them.
        [.., (last, _)] => {
            let all: Vec<&Brep> = bodies.iter().map(|(_, b)| *b).collect();
            let done = metered(cx, left, |cx| boolean_all(so_far, &all, op, cx).map(done));
            done.map_err(|why| match why {
                BooleanError::Cancelled => BuildError::Cancelled,
                cause => {
                    let (operations, cause) = (all.len(), Box::new(cause));
                    BuildError::tree(*last, TreeFault::Joined { operations, cause })
                }
            })
        }
    };
    Ok(done?.map_or(Space::Empty, Space::Body))
}

/// What is left by an operation, where that is something, and its work.
type Done = (Option<Brep>, u64);

fn done(done: scx_brep::op::Done<NoItems>) -> Done {
    let some = done.body.faces().len() > 0;
    (some.then_some(done.body), done.report.work)
}

/// What of `body` is behind `surface`, on the side its normal points away from, or before it.
fn side_of(
    body: &Brep,
    surface: &Surface,
    behind: bool,
    cx: &mut Cx<'_>,
) -> Result<Done, BooleanError> {
    let doc = *cx.doc;
    let sides = split(body, &Tool::Surface(surface), cx)?;
    let work = sides.done.report.work;
    if let Err(e) = sides.all_on_a_side() {
        cx.scratch.note_unreported(work);
        return Err(e);
    }
    let kept = if behind { sides.back } else { sides.front };
    if kept.is_empty() {
        return Ok((None, work));
    }
    let part = sides.done.body.part(&kept, &doc);
    let part = part.map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok((Some(part.0), work))
}

/// What `operation` makes on what is `left`. All that it spent has to be left, whatever its own report
/// has of that. One that runs out names the limit that had the least left, not what was left of it.
fn metered(
    cx: &mut Cx<'_>,
    left: &mut Left<'_>,
    operation: impl FnOnce(&mut Cx<'_>) -> Result<Done, BooleanError>,
) -> Result<Option<Brep>, BooleanError> {
    let least = if left.all.remaining() <= left.operations.remaining() {
        *left.all
    } else {
        left.operations
    };
    let settings = cx.settings.with_budget(least.remaining());
    let before = cx.scratch.unreported();
    let done = operation(&mut Cx::new(
        cx.doc, &settings, cx.scratch, cx.stop, cx.trace,
    ));
    // What a refused operation spent is in no report.
    let unreported = cx.scratch.take_unreported(before);
    let spent = unreported.saturating_add(done.as_ref().map_or(0, |(_, work)| *work));
    // Both have it, whichever ran out.
    let within = [left.all.charge(spent), left.operations.charge(spent)];
    let (made, _) = done.map_err(|why| match why {
        BooleanError::Exhausted { .. } => BooleanError::Exhausted {
            limit: least.limit(),
        },
        why => why,
    })?;
    for fits in within {
        fits?;
    }
    Ok(made)
}

fn of_boolean(node: u64, cause: BooleanError) -> BuildError {
    match cause {
        BooleanError::Cancelled => BuildError::Cancelled,
        cause => BuildError::tree(node, TreeFault::Boolean(Box::new(cause))),
    }
}

#[cfg(test)]
mod tests {
    use core::sync::atomic::{AtomicUsize, Ordering};
    use std::fmt::Write as _;

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_check::Undecided;
    use scx_num::budget::Stop;

    use super::super::primitive;
    use super::*;
    use crate::write::{Body, WriteOptions, write_bodies};

    /// What the check of a solid by its faces leaves undecided is said of what is made of that. The
    /// solid is sound here, and the build that is handed in leaves one check open.
    #[test]
    fn an_operand_left_undecided_is_said() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let at = Primitive::Block(Frame::WORLD, [1.0, 2.0, 3.0]);
        let block = primitive(at, &mut cx).unwrap();
        let listed = [Body::new("block", &block)];
        let file = write_bodies("part", &listed, &WriteOptions::default(), &mut cx).unwrap();
        let ex = scx_p21::parse(&file.into_parts().0.text).unwrap().exchange;
        let read = crate::read(&ex, &crate::ReadOptions::default()).unwrap();
        let solid = &read.bodies[0];
        let sound: ByFaces = |ex, body, cx, _| crate::build(ex, body, cx);
        let open: ByFaces = |ex, body, cx, _| {
            let mut built = crate::build(ex, body, cx)?;
            let edge = built.body.edges().next().unwrap().id();
            let left = Undecided::NotFinite { edge, face: None };
            built.findings.undecided.push(left);
            Ok(built)
        };
        let mut notes = |by_faces| {
            let mut parts = Assembled::default();
            let work = &mut Budget::unlimited();
            faces(&ex, solid, by_faces, &mut parts, &mut cx, work).unwrap();
            parts.notes
        };
        assert_eq!(notes(sound), []);
        let (solid, checks) = (solid.entity, 1);
        assert_eq!(notes(open), [Note::OperandUndecided { solid, checks }]);
    }

    /// The operations of a tree end at their own limit too, whatever the build's budget is, and
    /// what they do counts for both.
    #[test]
    fn operations_have_a_limit_of_their_own() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut ball = |x: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Space::Body(primitive(Primitive::Sphere(at, 3.0), &mut cx).unwrap())
        };
        let (one, other) = (ball(0.0), ball(2.0));
        let mut done = |limit: u64| {
            let mut all = Budget::unlimited();
            let mut left = Left {
                all: &mut all,
                operations: Budget::new(limit),
            };
            let rest = [(7, &other)];
            let made = operate(SolidOperator::Difference, &one, &rest, &mut cx, &mut left);
            let used = left.operations.used();
            assert_eq!(all.used(), used);
            (made.map(|space| space.body().is_some()), used)
        };
        let (made, used) = done(MAX_TREE_WORK);
        assert_eq!(made, Ok(true));
        assert!(used > 0);
        assert_eq!(done(used).0, Ok(true));
        for limit in [0, used - 1] {
            let why = done(limit).0.unwrap_err();
            assert_eq!(why.kind(), ErrorKind::Exhausted, "{why}");
            assert!(matches!(why, BuildError::Tree { entity: 7, .. }), "{why:?}");
        }
    }

    /// An operation that is done counts with what it spent and does not report, for both limits, and
    /// is refused where the two are more than one of them has.
    #[test]
    fn what_an_operation_does_not_report_has_to_fit_too() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut done = |all: u64, operations: u64| {
            let (mut all, operations) = (Budget::new(all), Budget::new(operations));
            let mut left = Left {
                all: &mut all,
                operations,
            };
            let made = metered(&mut cx, &mut left, |cx| {
                cx.scratch.note_unreported(3);
                Ok((None, 4))
            });
            assert_eq!([left.all.used(), left.operations.used()], [7, 7]);
            made.map(|_| ())
        };
        assert_eq!(done(7, 7), Ok(()));
        let short = Err(BooleanError::Exhausted { limit: 6 });
        assert_eq!(done(6, 7), short);
        assert_eq!(done(7, 6), short);
    }

    /// An operation that runs out names the limit that ran out, the build's or the tree's own, not what
    /// the operations before it left of that.
    #[test]
    fn an_operation_that_runs_out_names_the_whole_limit() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut ball = |x: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Space::Body(primitive(Primitive::Sphere(at, 3.0), &mut cx).unwrap())
        };
        let (one, other) = (ball(0.0), ball(2.0));
        // each limit, and what was spent of it before
        let mut done_after = |[all, operations]: [(u64, u64); 2]| {
            let [mut all, operations] = [all, operations].map(|(limit, before)| {
                let mut budget = Budget::new(limit);
                budget.record(before);
                budget
            });
            let mut left = Left {
                all: &mut all,
                operations,
            };
            let rest = [(7, &other)];
            let made = operate(SolidOperator::Difference, &one, &rest, &mut cx, &mut left);
            (made.map(|_| ()), left.all.used())
        };
        let before = 5;
        let mut done = |all, operations| done_after([(all, before), (operations, before)]);
        let (made, used) = done(u64::MAX, u64::MAX);
        assert_eq!(made, Ok(()));
        assert_eq!(done(used, used).0, Ok(()));
        for short in [before, used / 2, used - 1] {
            for (all, operations) in [(short, used), (used, short), (short, short)] {
                let cause = Box::new(BooleanError::Exhausted { limit: short });
                let want = BuildError::tree(7, TreeFault::Boolean(cause));
                assert_eq!(done(all, operations).0, Err(want), "{all}, {operations}");
            }
        }
        // the larger limit has less left where more of it was spent
        let (cost, more) = (used - before, 1000);
        let (larger, whole) = ((cost - 1 + more, more), (cost, 0));
        for limits in [[larger, whole], [whole, larger]] {
            let cause = Box::new(BooleanError::Exhausted { limit: larger.0 });
            let want = BuildError::tree(7, TreeFault::Boolean(cause));
            assert_eq!(done_after(limits).0, Err(want), "{limits:?}");
        }
    }

    /// A block 10 by 10 whose top is a net of `n` by `n` points of `z = 10 + x y / 20`, in a file whose
    /// solid `#1` is the union of the block and a copy of it beside it.
    fn roofed_and_copy(n: usize) -> String {
        let mut text = String::from(
            "#1=BOOLEAN_RESULT('',.UNION.,#2,#3);\n#3=SOLID_REPLICA('',#2,#4);
#4=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#5,1.,$);\n#5=CARTESIAN_POINT('',(20.,0.,0.));\n",
        );
        let mut next = 10;
        let mut add = |record: String| {
            next += 1;
            writeln!(text, "#{next}={record};").unwrap();
            next
        };
        let refs = |ids: &[usize]| {
            let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
            ids.join(",")
        };
        let z = |x: f64, y: f64| 10.0 + x * y / 20.0;
        let point = |p: [f64; 3]| format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", p[0], p[1], p[2]);
        let direction = |d: [f64; 3]| format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]);
        let step = |i: usize| 10.0 * i as f64 / (n - 1) as f64;
        // Degree 1 both ways: the points lie on the surface, which is straight along x and along y.
        let rows: Vec<String> = (0..n)
            .map(|i| {
                let row: Vec<usize> = (0..n)
                    .map(|j| add(point([step(i), step(j), z(step(i), step(j))])))
                    .collect();
                format!("({})", refs(&row))
            })
            .collect();
        let multiplicities: Vec<&str> = (0..n)
            .map(|i| if i == 0 || i == n - 1 { "2" } else { "1" })
            .collect();
        let knots: Vec<String> = (0..n).map(|i| format!("{:?}", step(i))).collect();
        let (m, k) = (multiplicities.join(","), knots.join(","));
        let roof = add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({m}),({m}),({k}),({k}),.UNSPECIFIED.)",
            rows.join(",")
        ));
        let corners: Vec<[f64; 3]> = (0..8)
            .map(|c| {
                let (x, y) = (10.0 * f64::from(c & 1), 10.0 * f64::from(c >> 1 & 1));
                [x, y, if c < 4 { 0.0 } else { z(x, y) }]
            })
            .collect();
        let vertices: Vec<usize> = corners
            .iter()
            .map(|p| {
                let p = add(point(*p));
                add(format!("VERTEX_POINT('',#{p})"))
            })
            .collect();
        let mut edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut faces = Vec::new();
        // Each face by its corners in order about its outward normal, with that and a direction in it.
        for (ring, plane) in [
            ([4, 5, 7, 6], None),
            ([0, 2, 3, 1], Some(([0.0, 0.0, -1.0], [1.0, 0.0, 0.0]))),
            ([0, 1, 5, 4], Some(([0.0, -1.0, 0.0], [1.0, 0.0, 0.0]))),
            ([2, 6, 7, 3], Some(([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]))),
            ([0, 4, 6, 2], Some(([-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))),
            ([1, 3, 7, 5], Some(([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))),
        ] {
            let mut bound = Vec::new();
            for (i, &from) in ring.iter().enumerate() {
                let to = ring[(i + 1) % 4];
                let (a, b) = (from.min(to), from.max(to));
                let edge = *edges.entry((a, b)).or_insert_with(|| {
                    let (p, q) = (corners[a], corners[b]);
                    let along = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
                    let (p, d) = (add(point(p)), add(direction(along)));
                    let v = add(format!("VECTOR('',#{d},1.)"));
                    let line = add(format!("LINE('',#{p},#{v})"));
                    let (a, b) = (vertices[a], vertices[b]);
                    add(format!("EDGE_CURVE('',#{a},#{b},#{line},.T.)"))
                });
                let sense = if from < to { ".T." } else { ".F." };
                bound.push(add(format!("ORIENTED_EDGE('',*,*,#{edge},{sense})")));
            }
            let surface = plane.map_or(roof, |(normal, along)| {
                let (o, n, x) = (
                    add(point(corners[ring[0]])),
                    add(direction(normal)),
                    add(direction(along)),
                );
                let at = add(format!("AXIS2_PLACEMENT_3D('',#{o},#{n},#{x})"));
                add(format!("PLANE('',#{at})"))
            });
            let ring = add(format!("EDGE_LOOP('',({}))", refs(&bound)));
            let bound = add(format!("FACE_OUTER_BOUND('',#{ring},.T.)"));
            faces.push(add(format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)")));
        }
        let shell = add(format!("CLOSED_SHELL('',({}))", refs(&faces)));
        text + &format!("#2=MANIFOLD_SOLID_BREP('',#{shell});\n")
    }

    /// A copy is charged for the control points it has, not for its faces and edges alone, and is
    /// refused as out of budget where they do not fit.
    #[test]
    fn a_copy_is_charged_for_its_points() {
        const N: usize = 40;
        let (text, of) = block();
        let (head, tail) = text.rsplit_once("ENDSEC;").unwrap();
        // The numbers of the block's own file are not used again.
        let renumbered = roofed_and_copy(N).replace('#', "#9000");
        let ex = scx_p21::parse(&format!("{head}{renumbered}ENDSEC;{tail}"));
        let ex = ex.unwrap().exchange;
        let body = ImportedBody {
            entity: 90_001,
            ..of
        };
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let by_faces: ByFaces = |ex, body, cx, _| crate::build(ex, body, cx);
        let mut made = |limit: u64| {
            let tree = read_again(&ex, &body, &|| false, &mut Budget::unlimited()).unwrap();
            let mut work = Budget::new(limit);
            let made = build(&ex, &body, tree, by_faces, &mut cx, &mut work);
            (made.map(|(body, _)| body), work.used())
        };
        let (both, used) = made(u64::MAX);
        let both = both.unwrap();
        assert_eq!(both.faces().len(), 12);
        let points = POINT * (N * N) as u64;
        assert!(used >= points);
        assert_eq!(made(used).0.unwrap().faces().len(), 12);
        assert_eq!(made(used - 1).0.unwrap_err().kind(), ErrorKind::Exhausted);
        let why = made(points / 2).0.unwrap_err();
        assert_eq!(why.kind(), ErrorKind::Exhausted, "{why}");
        assert!(
            matches!(why, BuildError::Tree { entity: 90_003, .. }),
            "{why:?}"
        );
    }

    /// The control points of a copy count for the build's budget and not for the limit of a tree's
    /// own, which no budget lifts. What the faces and edges are charged counts for both.
    #[test]
    fn the_points_of_a_copy_are_paid_by_the_budget_alone() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (text, of) = block();
        let (head, tail) = text.rsplit_once("ENDSEC;").unwrap();
        let roofed = roofed_and_copy(12).replace('#', "#9000");
        let ex = scx_p21::parse(&format!("{head}{roofed}ENDSEC;{tail}"));
        let ex = ex.unwrap().exchange;
        let entity = 90_001;
        let body = ImportedBody { entity, ..of };
        let tree = read_again(&ex, &body, &|| false, &mut Budget::unlimited()).unwrap();
        let by_faces: ByFaces = |ex, body, cx, _| crate::build(ex, body, cx);
        let made = build(
            &ex,
            &body,
            tree,
            by_faces,
            &mut cx,
            &mut Budget::unlimited(),
        );
        let body = made.unwrap().0;
        let counted = (body.faces().len() + body.edges().len()) as u64;
        let points = own_points(&body);
        assert!(points >= 2 * 12 * 12);
        let charged = |all: u64, operations: u64| {
            let mut all = Budget::new(all);
            let mut left = Left {
                all: &mut all,
                operations: Budget::new(operations),
            };
            let done = left.charge_copy(&body).is_ok();
            (done, left.operations.used())
        };
        let whole = counted + POINT * points;
        assert_eq!(charged(whole, counted), (true, counted));
        assert!(!charged(whole - 1, counted).0);
        assert!(!charged(whole, counted - 1).0);
    }

    /// A copy is not made once the build is stopped.
    #[test]
    fn a_stopped_copy_is_not_made() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (text, of) = block();
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let body = crate::build(&ex, &of, &mut cx).unwrap().body;
        let by = Affine::translation(Vec3::new(20.0, 0.0, 0.0));
        assert_eq!(copy(&body, &by, doc, &stop).unwrap().faces().len(), 6);
        stop.set();
        let why = copy(&body, &by, doc, &stop).unwrap_err();
        assert!(
            matches!(why, TreeFault::Copy(TransformError::Stopped)),
            "{why:?}"
        );
    }

    /// A file of one block, and the block read of it.
    fn block() -> (String, ImportedBody) {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = primitive(Primitive::Block(Frame::WORLD, [1.0; 3]), &mut cx).unwrap();
        let listed = [Body::new("block", &block)];
        let file = write_bodies("part", &listed, &WriteOptions::default(), &mut cx).unwrap();
        let text = file.into_parts().0.text;
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let mut read = crate::read(&ex, &crate::ReadOptions::default()).unwrap();
        (text, read.bodies.remove(0))
    }

    /// The build's read of the solid `#entity`, given by `records` beside those of [`block`]: it is
    /// stopped when it asks for the time `at`, on a budget of `limit`. What it gives, how often it asked
    /// and what it spent.
    fn read_until(
        records: &str,
        entity: u64,
    ) -> impl Fn(usize, u64) -> (Result<(), BuildError>, usize, u64) + use<> {
        let (text, of) = block();
        let (head, tail) = text.rsplit_once("ENDSEC;").unwrap();
        let ex = scx_p21::parse(&format!("{head}{records}ENDSEC;{tail}"));
        let ex = ex.unwrap().exchange;
        let body = ImportedBody { entity, ..of };
        move |at, limit| {
            let asked = AtomicUsize::new(0);
            let stopped = || asked.fetch_add(1, Ordering::Relaxed) >= at;
            let mut work = Budget::new(limit);
            let tree = read_again(&ex, &body, &stopped, &mut work);
            (tree.map(|_| ()), asked.into_inner(), work.used())
        }
    }

    /// One long list is read a part at a time, and a stop is seen between them: the bounds of one face,
    /// the edges of one loop and the segments of one curve. What is wrong here is the last entry, so a
    /// read that comes to it says that and not that it was stopped.
    #[test]
    fn a_long_list_ends_where_the_build_does() {
        const PARTS: usize = 100;
        let list = vec!["#900020"; PARTS * skeleton::REFS_AT_ONCE].join(",");
        let area = "#900012=PLANE('',#900013);\n#900015=DIRECTION('',(0.,0.,1.));\n";
        for (what, id, records) in [
            (
                "bounds",
                900_003,
                format!(
                    "#900001=MANIFOLD_SOLID_BREP('',#900002);\n#900002=CLOSED_SHELL('',(#900003));
#900003=ADVANCED_FACE('',({list},$),#900012,.T.);\n"
                ),
            ),
            (
                "edges",
                900_004,
                format!(
                    "#900001=EXTRUDED_FACE_SOLID('',#900002,#900015,1.);
#900002=FACE_SURFACE('',(#900003),#900012,.T.);\n#900003=FACE_OUTER_BOUND('',#900004,.T.);
#900004=EDGE_LOOP('',({list},$));\n"
                ),
            ),
            (
                "segments",
                900_003,
                format!(
                    "#900001=EXTRUDED_AREA_SOLID('',#900002,#900015,1.);
#900002=CURVE_BOUNDED_SURFACE('',#900012,(#900003),.F.);
#900003=COMPOSITE_CURVE('',({list},$),.F.);\n"
                ),
            ),
            (
                "directrix",
                900_002,
                format!(
                    "#900001=SWEPT_DISK_SOLID('',#900002,1.,$,0.,1.);
#900002=COMPOSITE_CURVE('',({list},$),.F.);\n"
                ),
            ),
        ] {
            let read = read_until(&(records + area), 900_001);
            let (whole, asked, _) = read(usize::MAX, u64::MAX);
            let BuildError::Malformed(mut why) = whole.unwrap_err() else {
                panic!("{what}");
            };
            while let P21Error::Within { source, .. } = *why {
                why = source;
            }
            let last = EntityCause::BadParam {
                index: 1,
                expected: "a list of entity references",
            };
            assert_eq!(*why, P21Error::entity(id, last), "{what}");
            // Once for each part, the last with the entry that is wrong, and a few times before.
            assert!((PARTS + 1..PARTS + 30).contains(&asked), "{what}: {asked}");
            for at in [asked - PARTS, asked - PARTS / 2, asked - 1] {
                let (made, times, _) = read(at, u64::MAX);
                assert_eq!(
                    (made, times),
                    (Err(BuildError::Cancelled), at + 1),
                    "{what}"
                );
            }
        }
    }

    /// How often one face asks goes with how many bounds it lists.
    #[test]
    fn a_face_asks_as_often_as_its_list_is_long() {
        let asked = |bounds: usize| {
            let list = vec!["#900005"; bounds].join(",");
            let records = format!(
                "#900001=MANIFOLD_SOLID_BREP('',#900002);\n#900002=CLOSED_SHELL('',(#900003));
#900003=ADVANCED_FACE('',({list}),#900004,.T.);\n#900004=PLANE('',#900006);\n"
            );
            let (made, asked, _) = read_until(&records, 900_001)(usize::MAX, u64::MAX);
            assert_eq!(made, Ok(()), "{bounds}");
            asked
        };
        let one = asked(1);
        for bounds in [3_000_usize, 65_536] {
            let parts = bounds.div_ceil(skeleton::REFS_AT_ONCE);
            assert_eq!(asked(bounds), one + parts - 1, "{bounds}");
        }
    }

    /// The build's own read of a tree ends where it is stopped, before anything more is read, and
    /// where its budget does, each said as what it is: down a long chain of operations, and along the
    /// faces of one shell.
    #[test]
    fn a_read_for_a_build_ends_where_the_build_does() {
        const LONG: usize = 3_000;
        let (_, of) = block();
        let (solid, face) = (of.entity, of.shells[0].faces[0].entity);

        let mut chain = String::new();
        for id in 900_001..=900_000 + LONG {
            let before = if id == 900_001 { solid } else { id as u64 - 1 };
            writeln!(
                chain,
                "#{id}=BOOLEAN_RESULT('',.UNION.,#{before},#{solid});"
            )
            .unwrap();
        }
        let faces = vec![format!("#{face}"); LONG].join(",");
        let wide = format!(
            "#900001=CLOSED_SHELL('',({faces}));\n#900002=MANIFOLD_SOLID_BREP('',#900001);\n"
        );
        // How often each asks at least: before each node; and before each face, for its bounds and to
        // read it.
        for (records, entity, least) in [
            (chain, 900_000 + LONG as u64, LONG),
            (wide, 900_002, 2 * LONG),
        ] {
            let read = read_until(&records, entity);
            let (whole, asked, used) = read(usize::MAX, u64::MAX);
            assert_eq!(whole, Ok(()));
            assert!(asked > least, "{asked}");
            assert_eq!(read(usize::MAX, used).0, Ok(()));
            for at in [0, 1, asked / 2, asked - 1] {
                let (made, times, spent) = read(at, u64::MAX);
                assert_eq!((made, times), (Err(BuildError::Cancelled), at + 1));
                assert!(spent <= used && (at > 0 || spent == 0), "{spent}");
            }
            for limit in [0, 1, used / 2, used - 1] {
                let (made, times, _) = read(usize::MAX, limit);
                assert_eq!(made, Err(BuildError::Exhausted(Exhausted { limit })));
                assert!(times < asked, "{times}");
            }
        }
    }
}
