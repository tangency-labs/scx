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

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{
    BooleanDefect, BooleanError, BooleanOp, NoItems, Tool, boolean, boolean_all, split,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::error::{EntityCause, InvalidValue, Limit, Unsupported};
use scx_p21::part42::geom::{self, BoxDomain, Solid, SolidOperator};
use scx_p21::part42::read::Reader;
use scx_p21::product::{BodyKind, body_kind};
use scx_p21::{Exchange, P21Error};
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
pub const MAX_TREE_WORK: u64 = 200_000_000;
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
#[derive(Default)]
pub(crate) struct Met {
    nodes: BTreeSet<u64>,
    /// The lists that solids were made of, by the entity that has each.
    lists: BTreeSet<u64>,
    again: usize,
}

/// What is read for the tree of one solid, counted with that of those before.
pub(super) struct Count<'a> {
    met: &'a mut Met,
    /// The solid.
    of: u64,
}

impl Count<'_> {
    /// Counts the node `#id`, before it is read.
    fn node(&mut self, id: u64) -> Result<(), P21Error> {
        let first = self.met.nodes.insert(id);
        self.add(usize::from(!first))
    }

    /// Counts the list of the entity `#id`, before its `length` entries are read: the bounds of a face,
    /// the edges of a loop, the segments of a composite curve or the faces of a shell. The first time it
    /// is no more than the file has. Two faces may list one loop, so it is not the area that is counted.
    pub(super) fn list(&mut self, id: u64, length: usize) -> Result<(), P21Error> {
        let first = self.met.lists.insert(id);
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
    met: &mut Met,
) -> Result<Tree, P21Error> {
    let tree = nodes(ex, id, context, met).and_then(Tree::joined);
    tree.map_err(|e| e.within(id))
}

fn nodes(ex: &Exchange, id: u64, context: &Resolved, met: &mut Met) -> Result<Tree, P21Error> {
    let mut reader = Reader::new(ex, context.units);
    let mut count = Count { met, of: id };
    let mut tree = Tree { nodes: Vec::new() };
    // The place of each node, none while what it is made of is still read.
    let mut placed: BTreeMap<u64, Option<usize>> = BTreeMap::new();
    let mut steps = vec![Step::Read(id)];
    while let Some(step) = steps.pop() {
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
        let made = if let Some(shells) = shells(ex, node, &mut count)? {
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
                solid => {
                    let count = &mut count;
                    What::Solid(super::planned(
                        ex,
                        node,
                        &solid,
                        &mut reader,
                        context,
                        count,
                    )?)
                }
            }
        };
        let place = tree.add(node, made);
        placed.insert(node, Some(place));
    }
    Ok(tree)
}

/// The shells of the solid `#id`, where it is one by its faces, each counted before one is read.
fn shells(
    ex: &Exchange,
    id: u64,
    count: &mut Count<'_>,
) -> Result<Option<Vec<ShellPlan>>, P21Error> {
    let e = ex.get(id);
    let name = e.map_or("", |e| e.name());
    match body_kind(name) {
        Some(
            kind @ (BodyKind::ManifoldSolidBrep | BodyKind::BrepWithVoids | BodyKind::FacetedBrep),
        ) => {
            for (shell, faces) in e.into_iter().flat_map(|e| skeleton::listed(ex, e)) {
                // And the shell itself.
                count.list(shell, faces + 1)?;
            }
            Ok(Some(skeleton::body(ex, id, kind, ClosedModels::Solids)?.1))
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
    fn joined(mut self) -> Result<Self, P21Error> {
        let uses = self.uses();
        // How many operations stand one on the other up to each node.
        let mut heights = vec![0; self.nodes.len()];
        for at in 0..self.nodes.len() {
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
/// [`BuildError::Tree`] with the operation that refuses, the solid by faces that is not built or
/// not sound, or an operation that leaves nothing of the whole; the errors of [`super::made`]. Each
/// names its node. [`BuildError::Cancelled`] once `cx.stop` is set.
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
                    let work = body.faces().len() + body.edges().len();
                    let work = u64::try_from(work).unwrap_or(u64::MAX);
                    left.charge(work)
                        .map_err(|e| of_boolean(entity, e.into()))?;
                    let made = copy(body, &by, *cx.doc);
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
        budget,
        stop: cx.stop,
    };
    let made = surface(&side.surface, &mut rec).map_err(|why| why.at(side.entity))?;
    Ok(Space::Half(made.0, side.behind))
}

/// `body` moved by `by`, which may mirror and scale it.
fn copy(body: &Brep, by: &Affine, doc: Document) -> Result<Brep, TreeFault> {
    let mut draft = body.edit();
    draft.transform(by, &doc).map_err(TreeFault::Copy)?;
    let made = draft.finish(&doc);
    made.map(|(body, _)| body)
        .map_err(|why| TreeFault::Unfinished(why.cause))
}

/// What `operator` makes of `first` and each of `rest` in turn, these with the entity of the
/// operation. An operation on nothing is none for `scx-boolean`, and one on a half space a cut.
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
    // Several of one kind are one operation. Where that is refused, it does not say by which of
    // them, and may be for what none has alone: each half of them is then done by itself.
    let mut parts = vec![&bodies[..]];
    while let Some(part) = parts.pop() {
        let so_far = made.as_ref().unwrap_or(first);
        let next = if let [(_, by)] = part {
            metered(cx, left, |cx| boolean(so_far, by, op, cx).map(done))
        } else if part.is_empty() {
            break;
        } else {
            let all: Vec<&Brep> = part.iter().map(|(_, b)| *b).collect();
            metered(cx, left, |cx| boolean_all(so_far, &all, op, cx).map(done))
        };
        match (next, part) {
            (Ok(Some(next)), _) => made = Some(next),
            (Ok(None), _) => return Ok(Space::Empty),
            (Err(BooleanError::Cancelled), _) => return Err(BuildError::Cancelled),
            (Err(why), [(node, _)]) => return Err(of_boolean(*node, why)),
            (Err(_), _) => {
                let (before, after) = part.split_at(part.len() / 2);
                parts.extend([after, before]);
            }
        }
    }
    Ok(Space::Body(made.unwrap_or_else(|| first.clone())))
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
    let kept = if behind { sides.back } else { sides.front };
    let work = sides.done.report.work;
    if kept.is_empty() {
        return Ok((None, work));
    }
    let part = sides.done.body.part(&kept, &doc);
    let part = part.map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok((Some(part.0), work))
}

/// What `operation` makes on what is `left`.
fn metered(
    cx: &mut Cx<'_>,
    left: &mut Left<'_>,
    operation: impl FnOnce(&mut Cx<'_>) -> Result<Done, BooleanError>,
) -> Result<Option<Brep>, BooleanError> {
    let most = left.all.remaining().min(left.operations.remaining());
    let settings = cx.settings.with_budget(most);
    let before = cx.scratch.unreported();
    let done = operation(&mut Cx::new(
        cx.doc, &settings, cx.scratch, cx.stop, cx.trace,
    ));
    // What a refused operation spent is in no report.
    let unreported = cx.scratch.take_unreported(before);
    for of in [&mut *left.all, &mut left.operations] {
        of.record(unreported);
        of.record(done.as_ref().map_or(0, |(_, work)| *work));
    }
    Ok(done?.0)
}

fn of_boolean(node: u64, cause: BooleanError) -> BuildError {
    match cause {
        BooleanError::Cancelled => BuildError::Cancelled,
        cause => BuildError::tree(node, TreeFault::Boolean(Box::new(cause))),
    }
}

#[cfg(test)]
mod tests {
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
        let why = done(0).0.unwrap_err();
        assert_eq!(why.kind(), ErrorKind::Exhausted, "{why}");
        assert!(matches!(why, BuildError::Tree { entity: 7, .. }), "{why:?}");
    }
}
