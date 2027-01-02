// Written for solidcorex. Apache-2.0.
//! The tree of a `CSG_SOLID` that has operations, or the copy of a solid (issue 705): each node of
//! the source by a record of its own, in the order in which [`solids::listed`] has them, which is
//! that of the build. So nothing here goes down a tree by calling itself, and the limits on its
//! nodes and its depth are those of the read.
//!
//! A `CSG_SHAPE_REPRESENTATION` takes a copy only of a `CSG_SOLID` or of a swept face. An operation
//! is no solid by the schema and neither is a primitive, so one that is copied is the tree of a
//! `CSG_SOLID` between them.

use std::sync::Arc;

use scx_num::budget::Budget;
use scx_p21::part42::geom::{BoxDomain, SolidOperator};
use scx_p21::part42::read::Reader;

use super::{Body, Cx, Exchange, Header, Instance, Param, Solid, WriteError, Writer};
use super::{p42, primitive, r, s, sweep};
use crate::{Resolved, SourceSolid, solids};

/// The operations or the copy that a body is made by, and the file that has what they are done on.
/// Keep one shared exchange for all the bodies read from the same file.
#[derive(Clone, Debug, PartialEq)]
pub struct Tree {
    /// The original construction from [`crate::Built::source_solid`]: a [`Solid::Boolean`] or a
    /// [`Solid::Replica`].
    pub source: SourceSolid,
    /// Where its operands are defined. As it was read: where sections were added or changed since
    /// and nothing was looked up yet, the tree is not tried ([`TreeCause::Unverified`]), as that
    /// would first go through the whole file.
    pub exchange: Arc<Exchange>,
    /// The representation's units and uncertainty ([`crate::ImportedBody::context`]).
    pub context: Resolved,
}

/// Why the writer did not replace a body's faces with a tree or a copy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum TreeCause {
    /// There is no such part or body.
    NotABody,
    /// The source is neither an operation nor a copy.
    NotTree,
    /// A primitive or a sweep was requested for the same body in the options as well.
    AnotherRequested,
    /// Other records can refer to the body's boundary.
    BoundaryNeeded,
    /// This entity of the source file is none that is written in a tree: a solid by its faces, or
    /// a disc swept along a curve.
    Operand(u64),
    /// The body is a copy of this entity of the source file, a copy itself. A
    /// `CSG_SHAPE_REPRESENTATION` does not take that. In a tree it is written.
    CopyOfCopy(u64),
    /// The tree or the proposed records could not be verified, or did not fit the budget or the
    /// limits [`MAX_TREE_NODES`](crate::MAX_TREE_NODES), [`MAX_TREE_DEPTH`](crate::MAX_TREE_DEPTH)
    /// and [`MAX_TREE_WORK`](crate::MAX_TREE_WORK).
    Unverified,
    /// Rebuilding the records gave a different body, for example after an edit.
    Mismatch,
}

/// A node that is written.
#[derive(Clone, Copy)]
struct Done {
    id: u64,
    /// Whether it is a solid by the schema (`solid_model`), as the parent of a copy has to be.
    solid: bool,
}

/// Whether there is a record for `solid` in a tree.
const fn has_record(solid: &Solid) -> bool {
    matches!(
        solid,
        Solid::Block { .. }
            | Solid::Wedge { .. }
            | Solid::Cylinder { .. }
            | Solid::Cone { .. }
            | Solid::Sphere { .. }
            | Solid::Torus { .. }
            | Solid::Extruded { .. }
            | Solid::Revolved { .. }
            | Solid::HalfSpace { .. }
            | Solid::Boolean { .. }
            | Solid::Replica { .. }
    )
}

fn flag(is: bool) -> Param {
    Param::Enum(if is { "T" } else { "F" }.into())
}

/// The `BOX_DOMAIN` of a half space. The schema lets nothing else use it.
fn box_domain(w: &mut Writer, of: &BoxDomain) -> Option<u64> {
    let [x, y, z] = of.size.map(|x| Param::Real(w.length(x)));
    let corner = p42::point(w, of.corner).ok()?;
    let domain = Instance::simple("BOX_DOMAIN", vec![r(corner), x, y, z]);
    w.add_distinct(domain).ok()
}

/// The `CSG_SOLID` named `name` whose tree is `#root`.
fn csg(w: &mut Writer, name: &str, root: u64) -> Option<u64> {
    let of = Instance::simple("CSG_SOLID", vec![s(name), r(root)]);
    w.add_distinct(of).ok()
}

/// The records of `tree` in `w`, on what is left of `work`: the solid named `name`. Two nodes that
/// are alike stay two, as what is done at once on the rebuild goes by how many use a node.
fn records(
    w: &mut Writer,
    name: &str,
    tree: &Tree,
    uncertainty: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<u64, TreeCause> {
    use TreeCause::{CopyOfCopy, NotTree, Operand, Unverified};

    if !matches!(
        tree.source.solid,
        Solid::Boolean { .. } | Solid::Replica { .. }
    ) {
        return Err(NotTree);
    }
    let (ex, context) = (&*tree.exchange, &tree.context);
    let nodes = solids::listed(ex, tree.source, context, cx, work).ok_or(Unverified)?;
    let none = |n: &&solids::Listed| n.solid.as_ref().is_none_or(|of| !has_record(of));
    if let Some(node) = nodes.iter().find(none) {
        return Err(Operand(node.entity));
    }
    let last = nodes.len().checked_sub(1).ok_or(Unverified)?;
    let mut reader = Reader::new(ex, context.units);
    let mut done: Vec<Done> = Vec::with_capacity(nodes.len());
    for (at, node) in nodes.iter().enumerate() {
        if cx.stop.is_set() {
            return Err(Unverified);
        }
        let of = |k: usize| node.of.get(k).and_then(|&at| Some((at, *done.get(at)?)));
        // Only the solid itself has the name.
        let own = if at == last { name } else { "" };
        let solid = node.solid.ok_or(Unverified)?;
        let item = match solid {
            Solid::Extruded { .. } | Solid::Revolved { .. } => {
                let entity = node.entity;
                let source = SourceSolid { entity, solid };
                let from = (ex, context);
                let id = sweep::record(w, own, source, from, uncertainty, cx, work);
                let id = id.map_err(|_| Unverified)?;
                done.push(Done { id, solid: true });
                continue;
            }
            Solid::HalfSpace {
                base,
                agreement,
                enclosure,
            } => {
                let base = reader.surface(base).map_err(|_| Unverified)?;
                let base = p42::surface(w, &base).map_err(|_| Unverified)?;
                let mut args = vec![s(""), r(base), flag(agreement)];
                let kind = if let Some(domain) = enclosure {
                    args.push(r(box_domain(w, &domain).ok_or(Unverified)?));
                    "BOXED_HALF_SPACE"
                } else {
                    "HALF_SPACE_SOLID"
                };
                Instance::simple(kind, args)
            }
            Solid::Boolean { operator, .. } => {
                let operator = match operator {
                    SolidOperator::Union => "UNION",
                    SolidOperator::Intersection => "INTERSECTION",
                    SolidOperator::Difference => "DIFFERENCE",
                };
                let [(_, a), (_, b)] = [of(0).ok_or(Unverified)?, of(1).ok_or(Unverified)?];
                let args = vec![s(""), Param::Enum(operator.into()), r(a.id), r(b.id)];
                Instance::simple("BOOLEAN_RESULT", args)
            }
            Solid::Replica { transformation, .. } => {
                let (at_parent, mut parent) = of(0).ok_or(Unverified)?;
                let parent_node = nodes.get(at_parent).ok_or(Unverified)?;
                if at == last && matches!(parent_node.solid, Some(Solid::Replica { .. })) {
                    return Err(CopyOfCopy(parent_node.entity));
                }
                if !parent.solid {
                    // A `CSG_SOLID` of its own for each copy: what it is of stays one node.
                    parent.id = csg(w, "", parent.id).ok_or(Unverified)?;
                }
                let by = p42::operator(w, &transformation).map_err(|_| Unverified)?;
                Instance::simple("SOLID_REPLICA", vec![s(own), r(parent.id), r(by)])
            }
            _ => {
                let of = primitive::record(w, &solid).map_err(|_| Unverified)?;
                of.ok_or(Operand(node.entity))?
            }
        };
        let id = w.add_distinct(item).map_err(|_| Unverified)?;
        let solid = matches!(solid, Solid::Replica { .. });
        done.push(Done { id, solid });
    }
    let root = done.last().ok_or(Unverified)?;
    if root.solid {
        return Ok(root.id);
    }
    csg(w, name, root.id).ok_or(Unverified)
}

/// The tree in place of the faces of `body`, where it is that body to the bit. As with a sweep it is
/// tried in a section of its own, and only the records that were built go out: a trial that fails
/// changes nothing of the file.
pub(super) fn checked(
    w: &mut Writer,
    body: &Body<'_>,
    tree: &Tree,
    uncertainty: f64,
    needs_boundary: bool,
    cx: &mut Cx<'_>,
) -> Result<Result<u64, TreeCause>, WriteError> {
    if needs_boundary {
        return Ok(Err(TreeCause::BoundaryNeeded));
    }
    super::scan::go_on(&|| cx.stop.is_set())?;
    let (mut own, mut work) = (Writer::new(), cx.budget());
    let tried = records(&mut own, body.name, tree, uncertainty, cx, &mut work).and_then(|id| {
        let ex = Exchange::new(Header::default(), own.finish(None));
        let made = solids::rebuild_tree(&ex, id, uncertainty, cx, &mut work);
        Ok((ex, id, made.ok_or(TreeCause::Unverified)?))
    });
    if cx.stop.is_set() {
        return Err(WriteError::Cancelled);
    }
    let (ex, id, made) = match tried {
        Ok(done) => done,
        Err(cause) => return Ok(Err(cause)),
    };
    if !made.same_content(body.body) {
        return Ok(Err(TreeCause::Mismatch));
    }
    let again = |own: &mut Writer, cx: &mut Cx<'_>, work: &mut _| {
        records(own, body.name, tree, uncertainty, cx, work).ok()
    };
    match sweep::in_unit_of(w, (ex, id), cx, again)? {
        Some((ex, id)) => sweep::commit(w, &ex, id, cx).map(Ok),
        None => Ok(Err(TreeCause::Unverified)),
    }
}
