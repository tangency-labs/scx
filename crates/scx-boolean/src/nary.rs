// Written for solidcorex. Apache-2.0.
//! [`boolean_all`]: one Boolean over many operands, as a balanced fold in operand order, with
//! box-disjoint tools composed into one cut (BO28): tools whose boxes meet are grouped and
//! each group united on its own (the pin's `union_all` overlap components).

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, CrossProof, Draft, EdgeId, Fin, Operand, RegionId, ShellId, VertexId,
};
use scx_num::extent3d::Extent3d;

use crate::boolean::{BooleanOp, NoItems, boolean};
use crate::error::{BooleanError, BooleanRefusal};

/// A body of the fold: an operand as given, or an intermediate made on the way.
enum Held<'a> {
    Operand(&'a Brep),
    Made(Brep),
}

impl Held<'_> {
    fn body(&self) -> &Brep {
        match self {
            Held::Operand(b) => b,
            Held::Made(b) => b,
        }
    }
}

/// What one fold made: the body, the last step's changes (none for a lone operand) and the
/// reports of every step so far, composed ([`Report::then`]): each step's warnings and raises
/// kept, its work added (row PF3563).
struct Folded<'a, T> {
    trace: T,
    body: Held<'a>,
    changes: Option<Changes>,
    report: Report<NoItems>,
}

/// The Boolean `op` over `first` and `rest`, in the order given.
///
/// - [`Union`](BooleanOp::Union) and [`Intersect`](BooleanOp::Intersect) fold all the
///   operands as a balanced tree: the operands split in halves (the left half the larger
///   when odd), each half folded, left then right, and the two results combined by
///   [`boolean`].
/// - [`Subtract`](BooleanOp::Subtract) is `first` less everything in `rest`: `rest` is
///   unioned as a balanced tree, then subtracted from `first` in one step.
/// - No `rest` makes no Boolean: the body is `first` unchanged, with no changes and no work.
///
/// Every step runs in a fixed order (left half, right half, then their combination), so the
/// same operands give the same body and the same work. The budget is the whole fold's: each
/// step is given what the earlier steps left, and the report's work is their sum. The body is
/// built in `first.edit()` when `rest` is empty and otherwise in the final step's left
/// operand.
///
/// **Report**: every step's, composed ([`Report::then`]): each warning and raise a step
/// reports is kept (a crevice a step closes warns `FeatureRemoved` as the single Boolean does,
/// row PF3563), and the work is their sum. A step before the last names the entities of its
/// own body or draft, as a chain of single Booleans would. A point at which the result touches
/// itself alone (`Pinched`) is asked of the finished body against every operand given, not step by
/// step, so it does not depend on their order (row PF8581).
///
/// **Changes** describe the final step only, against the body of its left operand (the fold
/// of the leading operands); the lineage of the earlier steps is not composed. For lineage
/// over every operand, select from a [`merge`](crate::merge()) of them: its changes are
/// against `first`, the others named as operands `1..`, at 1.4 to 2.3 times the work
/// on the cases measured (75 §13.64).
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution than
///   `cx.doc`'s, named by its place in the call (`first` is operand 0, `rest[i]` operand
///   `i + 1`), before any step runs.
/// - Any error of [`boolean`] for a step. Such an error names the step's own operands, which
///   past the first level are intermediate bodies; [`BooleanError::Exhausted`] carries the
///   whole fold's limit.
pub fn boolean_all(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    all::<()>(first, rest, op, false, cx).map(|(done, _, ())| done)
}

/// Like [`boolean_all`], also returning edges with no original edge ancestor
/// in *any* operand of this call. Ids belong to the finished body, before
/// compaction. An edge cut out of an earlier intersection is still new;
/// an old edge split, shortened, copied, merged or taken onto it vetoes it.
/// This is a conservative selection, not permission to remove a seam,
/// a material boundary or a crease. No cleanup is performed. As in
/// [`boolean_all`], `Done::changes` describes just the final binary step.
///
/// # Errors
/// As [`boolean_all`].
pub fn boolean_all_with_new_edges(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, BTreeSet<EdgeId>), BooleanError> {
    let (done, _, Fresh(ids)) = all::<Fresh>(first, rest, op, false, cx)?;
    Ok((done, ids))
}

// The ordinary and crossing-proof paths use the zero-sized implementation.
// Carry only new edge ids, not copies of intermediate histories.
pub(crate) trait Lineage: Default {
    fn step(left: &Self, right: &Self, done: &Done<NoItems>) -> Self;
    fn copy(&mut self, source: &Self, map: &BTreeMap<EdgeId, EdgeId>);
}
impl Lineage for () {
    fn step((): &Self, (): &Self, _: &Done<NoItems>) -> Self {}
    fn copy(&mut self, (): &Self, _: &BTreeMap<EdgeId, EdgeId>) {}
}

#[derive(Default)]
struct Fresh(BTreeSet<EdgeId>);
impl Lineage for Fresh {
    fn copy(&mut self, source: &Self, map: &BTreeMap<EdgeId, EdgeId>) {
        self.0
            .extend(source.0.iter().filter_map(|e| map.get(e).copied()));
    }
    fn step(left: &Self, right: &Self, done: &Done<NoItems>) -> Self {
        use scx_brep::{Entity, Origin};
        let child = |op: Operand, id: EdgeId| match op.raw() {
            0 => left.0.contains(&id),
            1 => right.0.contains(&id),
            _ => false,
        };
        let fresh = |o: &Origin| match *o {
            Origin::Edge(e) => left.0.contains(&e),
            Origin::Operand(op, Entity::Edge(e)) => child(op, e),
            Origin::Free | Origin::Face(_) | Origin::Operand(_, Entity::Face(_)) => true,
            _ => false,
        };
        let c = &done.changes.edges;
        // Kept ids belong to the left child only. A created id is
        // evaluated by its recorded origins even when the number matches.
        let mut ids = left
            .0
            .iter()
            .copied()
            .filter(|&id| done.body.edge(id).is_some())
            .collect::<BTreeSet<_>>();
        for (id, origins) in &c.created {
            if !origins.as_slice().is_empty() && origins.iter().all(fresh) {
                ids.insert(*id);
            } else {
                ids.remove(id);
            }
        }
        for m in &c.merged {
            if !m.absorbed.iter().all(|id| left.0.contains(id)) || !m.taken.iter().all(fresh) {
                ids.remove(&m.survivor);
            }
        }
        for a in &c.coincident {
            if !child(a.operand, a.entity) {
                ids.remove(&a.onto);
            }
        }
        for s in &c.split {
            if !left.0.contains(&s.from) {
                for id in &s.pieces {
                    ids.remove(id);
                }
            }
        }
        Self(ids)
    }
}

/// [`boolean_all`] with the result's crossing proof (research 101,
/// [`boolean_proved`](crate::boolean_proved)): where the tools split into groups by their
/// boxes and are taken from or added to `first` in one step, that step's proof, `first`'s
/// own pairs held and the tools' held where every tool is apart from the others (each an
/// operand the caller passed, their boxes apart). Otherwise (a balanced fold, no tools) an
/// empty proof: the steps' bodies are built on the way, so no pair of them is held.
///
/// # Errors
///
/// As [`boolean_all`].
pub fn boolean_all_proved(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, CrossProof), BooleanError> {
    let (done, proof, ()) = all::<()>(first, rest, op, true, cx)?;
    let proof = proof.unwrap_or_else(|| CrossProof::new(&done.body, []));
    Ok((done, proof))
}

/// [`boolean_all`], with the crossing proof of [`boolean_all_proved`] where `prove` and the
/// one-step route is taken.
fn all<T: Lineage>(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    prove: bool,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, Option<CrossProof>, T), BooleanError> {
    let res = cx.doc.resolution();
    for (i, body) in core::iter::once(first)
        .chain(rest.iter().copied())
        .enumerate()
    {
        if body.resolution() != res {
            return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
                operand: Operand::from_raw(u32::try_from(i).unwrap_or(u32::MAX)),
            }));
        }
    }
    let limit = cx.settings.budget;
    let wired = core::iter::once(first)
        .chain(rest.iter().copied())
        .any(crate::wires::has_wires);
    let (done, proof, trace) = if !wired
        && matches!(op, BooleanOp::Subtract | BooleanOp::Union)
        && rest.len() >= 2
        && let Some(split) = Split::of(rest)
    {
        composed::<T>(first, &split, op, limit, prove, cx)?
    } else {
        let (done, trace) = folded::<T>(first, rest, op, limit, cx)?;
        (done, None, trace)
    };
    // A step knows its own two operands only: a touch is old where any body the caller gave had it,
    // and new where only the tools together make it (row PF8581).
    let given: Vec<&Brep> = core::iter::once(first)
        .chain(rest.iter().copied())
        .collect();
    Ok((done.say_pinched(&given), proof, trace))
}

/// The balanced fold of `first` and `rest` (BO11): `rest` unioned then subtracted for a
/// subtraction, every operand folded otherwise.
pub(crate) fn folded<T: Lineage>(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, T), BooleanError> {
    let folded = if op == BooleanOp::Subtract && !rest.is_empty() {
        let tools = fold(rest, BooleanOp::Union, limit, cx)?;
        join(fold(&[first], op, limit, cx)?, tools, op, limit, cx)?
    } else {
        let all: Vec<&Brep> = core::iter::once(first)
            .chain(rest.iter().copied())
            .collect();
        fold(&all, op, limit, cx)?
    };
    let Folded {
        body,
        changes,
        report,
        trace,
    } = folded;
    let (body, changes) = match (body, changes) {
        (Held::Made(b), Some(c)) => (b, c),
        (held, _) => held
            .body()
            .edit()
            .finish(cx.doc)
            .map_err(|_| build_defect())?,
    };
    Ok((Done::new(body, changes, report), trace))
}

const fn build_defect() -> BooleanError {
    BooleanError::Defect(crate::error::BooleanDefect::Build)
}

/// The tools grouped by their boxes: two tools are in one group when their boxes meet, or
/// through a chain of tools whose boxes meet (the pin's overlap components).
pub(crate) struct Split<'a> {
    /// The tools whose box meets no other's, in the order of their boxes ([`corner`]).
    pub(crate) apart: Vec<&'a Brep>,
    /// The groups of two or more tools, each with its boxes and in their order, the
    /// groups in the order of their first boxes.
    pub(crate) groups: Vec<Vec<(Extent3d, &'a Brep)>>,
}

/// A total order of boxes: the low corner, then the high, each by `total_cmp`. Two boxes
/// that do not meet differ in their low corners (a shared corner is a shared point).
pub(crate) fn corner(a: &Extent3d, b: &Extent3d) -> core::cmp::Ordering {
    let key = |e: &Extent3d| {
        [
            e.min().x,
            e.min().y,
            e.min().z,
            e.max().x,
            e.max().y,
            e.max().z,
        ]
    };
    let (ka, kb) = (key(a), key(b));
    ka.iter()
        .zip(&kb)
        .map(|(p, q)| p.total_cmp(q))
        .find(|o| o.is_ne())
        .unwrap_or(core::cmp::Ordering::Equal)
}

impl<'a> Split<'a> {
    /// `tools` grouped by their boxes, or `None` when no tool is apart. A tool with no box
    /// (empty, or reaching infinity) meets every other: `None`. With none apart the fold
    /// is kept: groups alone composed and joined to `first` in one step cost more than the
    /// fold (research 80, PM1-3c-e as built).
    ///
    /// The boxes are swept along `x` in the order of their low `x`: each box is tested
    /// against the later boxes whose low `x` is within its own `x` span, so the tests are
    /// the pairs overlapping in `x`, after an `n log n` sort.
    pub(crate) fn of(tools: &[&'a Brep]) -> Option<Self> {
        let mut boxed = Vec::with_capacity(tools.len());
        for &t in tools {
            boxed.push((t.bounding_box()?, t));
        }
        boxed.sort_by(|(a, _), (b, _)| corner(a, b));
        let mut parent: Vec<usize> = (0..boxed.len()).collect();
        let mut meets = vec![false; boxed.len()];
        for (i, (bi, _)) in boxed.iter().enumerate() {
            for (j, (bj, _)) in boxed.iter().enumerate().skip(i + 1) {
                if bj.min().x > bi.max().x {
                    break;
                }
                if !bi.are_disjoint(bj, 0.0) {
                    for k in [i, j] {
                        if let Some(m) = meets.get_mut(k) {
                            *m = true;
                        }
                    }
                    union_find::join(&mut parent, i, j);
                }
            }
        }
        if meets.iter().all(|&m| m) {
            return None;
        }
        let mut apart = Vec::new();
        let mut groups: BTreeMap<usize, Vec<(Extent3d, &'a Brep)>> = BTreeMap::new();
        for (i, (item, m)) in boxed.into_iter().zip(meets).enumerate() {
            if m {
                groups
                    .entry(union_find::root(&mut parent, i))
                    .or_default()
                    .push(item);
            } else {
                apart.push(item.1);
            }
        }
        Some(Self {
            apart,
            groups: groups.into_values().collect(),
        })
    }
}

/// `first` op the tools of `split`: each group of tools folded by union, composed
/// with the tools apart into one body, and that body taken from or added to `first` in one
/// step.
pub(crate) fn composed<T: Lineage>(
    first: &Brep,
    split: &Split<'_>,
    op: BooleanOp,
    limit: u64,
    prove: bool,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, Option<CrossProof>, T), BooleanError> {
    let mut report = Report::empty(0);
    let mut unions = Vec::with_capacity(split.groups.len());
    for group in &split.groups {
        let tools: Vec<&Brep> = group.iter().map(|&(_, t)| t).collect();
        let done = fold::<T>(
            &tools,
            BooleanOp::Union,
            limit.saturating_sub(report.work),
            cx,
        )
        .inspect_err(|_| cx.scratch.note_unreported(report.work))
        .map_err(|e| relimit(e, limit))?;
        report.extend(done.report);
        unions.push((done.body, done.trace));
    }
    let mut parts = split.apart.clone();
    parts.extend(unions.iter().map(|(h, _)| h.body()));
    let mut trace = T::default();
    let built;
    let tools = if let [one] = parts.as_slice() {
        *one
    } else {
        report = report.plus_work(copied(&parts));
        if report.work > limit {
            cx.scratch.note_unreported(report.work);
            return Err(BooleanError::Exhausted { limit });
        }
        built = compose(&parts, cx, |i, map| {
            if let Some((_, source)) = i.checked_sub(split.apart.len()).and_then(|u| unions.get(u))
            {
                trace.copy(source, map);
            }
        })
        .inspect_err(|_| cx.scratch.note_unreported(report.work))?;
        &built
    };
    let settings = cx.settings.with_budget(limit.saturating_sub(report.work));
    let done = {
        let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
        if prove {
            let inherit = [true, split.groups.is_empty()];
            crate::boolean::proved_with(first, tools, op, inherit, &mut step)
                .map(|(done, proof)| (done, Some(proof)))
        } else {
            boolean(first, tools, op, &mut step).map(|done| (done, None))
        }
    };
    let (done, proof) = done
        .inspect_err(|_| cx.scratch.note_unreported(report.work))
        .map_err(|e| relimit(e, limit))?;
    let fresh = T::step(&T::default(), &trace, &done);
    Ok((
        Done::new(done.body, done.changes, report.then(done.report)),
        proof,
        fresh,
    ))
}

/// An exhausted step's error carrying the whole fold's `limit`.
fn relimit(e: BooleanError, limit: u64) -> BooleanError {
    match e {
        BooleanError::Exhausted { .. } => BooleanError::Exhausted { limit },
        other => other,
    }
}

/// The work of composing `parts`: one unit per face copied into the composed body.
fn copied(parts: &[&Brep]) -> u64 {
    parts
        .iter()
        .skip(1)
        .map(|p| u64::try_from(p.faces().len()).unwrap_or(u64::MAX))
        .sum()
}

/// The bodies of `parts` as one body, with no Boolean: `parts[0]`'s edit, and every region
/// but the outside, shell, vertex, edge and face of each later part copied in, in id order,
/// with its records and its edges' radial orders. The parts' boxes must not meet (the
/// caller's [`Split`]), so no part's faces touch another's and none lies in another's
/// cavity: a nested part's box lies in the other's.
fn compose(
    parts: &[&Brep],
    cx: &Cx<'_>,
    mut copied: impl FnMut(usize, &BTreeMap<EdgeId, EdgeId>),
) -> Result<Brep, BooleanError> {
    let Some((&base, more)) = parts.split_first() else {
        return Err(build_defect());
    };
    let mut draft = base.edit();
    for (i, &part) in more.iter().enumerate() {
        cx.stop.check()?;
        copied(i + 1, &append(&mut draft, part)?);
    }
    let (body, _) = draft.finish(cx.doc).map_err(|_| build_defect())?;
    Ok(body)
}

/// Copies every entity of `part` into `draft`, the outside region onto the draft's.
fn append(draft: &mut Draft, part: &Brep) -> Result<BTreeMap<EdgeId, EdgeId>, BooleanError> {
    let full = |_| build_defect();
    let mut regions: BTreeMap<RegionId, RegionId> = BTreeMap::new();
    for r in part.regions() {
        let id = if r.is_outside() {
            RegionId::OUTSIDE
        } else {
            draft.add_region(r.is_solid()).map_err(full)?
        };
        regions.insert(r.id(), id);
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for v in part.vertices() {
        vertices.insert(v.id(), draft.add_vertex(v.record().clone()).map_err(full)?);
    }
    let vertex = |v: VertexId| vertices.get(&v).copied().ok_or_else(build_defect);
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for e in part.edges() {
        let mut geom = e.geometry().clone();
        geom.ends = [vertex(geom.ends[0])?, vertex(geom.ends[1])?];
        edges.insert(e.id(), draft.add_edge(geom).map_err(full)?);
    }
    let edge = |e: EdgeId| edges.get(&e).copied().ok_or_else(build_defect);
    let mut shells: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for s in part.shells() {
        let mut rec = s.record().clone();
        rec.region = regions.get(&rec.region).copied().ok_or_else(build_defect)?;
        for w in &mut rec.wires {
            *w = edge(*w)?;
        }
        for v in &mut rec.lone_vertices {
            *v = vertex(*v)?;
        }
        shells.insert(s.id(), draft.add_shell(rec).map_err(full)?);
    }
    let shell = |s: ShellId| shells.get(&s).copied().ok_or_else(build_defect);
    let mut faces = BTreeMap::new();
    for f in part.faces() {
        let mut rec = f.record().clone();
        rec.sides = [shell(rec.sides[0])?, shell(rec.sides[1])?];
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.edge = edge(u.edge)?;
        }
        faces.insert(f.id(), draft.add_face(rec).map_err(full)?);
    }
    // `add_face` appends fins loop by loop; the radial order is the part's.
    for e in part.edges() {
        let fins = e
            .fins()
            .map(|fin| {
                faces
                    .get(&fin.face)
                    .map(|&face| Fin::new(face, fin.sense))
                    .ok_or_else(build_defect)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let adj = draft
            .adjacency_mut(edge(e.id())?)
            .ok_or_else(build_defect)?;
        adj.fins = fins;
    }
    Ok(edges)
}

/// `operands` folded by `op` as a balanced tree.
fn fold<'a, T: Lineage>(
    operands: &[&'a Brep],
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<Folded<'a, T>, BooleanError> {
    if let [one] = operands {
        return Ok(Folded {
            trace: T::default(),
            body: Held::Operand(one),
            changes: None,
            report: Report::empty(0),
        });
    }
    let (l, r) = operands.split_at(operands.len().div_ceil(2));
    let left = fold(l, op, limit, cx)?;
    // Failed children account for their own work. Carry the completed sibling
    // too, since no report will leave this fold on that path.
    let right = fold(r, op, limit.saturating_sub(left.report.work), cx)
        .inspect_err(|_| cx.scratch.note_unreported(left.report.work))
        .map_err(|e| relimit(e, limit))?;
    join(left, right, op, limit, cx)
}

/// One step: `left` op `right`, given what the work so far leaves of the budget. The step's
/// report follows the two folds' ([`Report::then`]).
fn join<'a, T: Lineage>(
    left: Folded<'a, T>,
    right: Folded<'a, T>,
    op: BooleanOp,
    limit: u64,
    cx: &mut Cx<'_>,
) -> Result<Folded<'a, T>, BooleanError> {
    let before = left.report.work.saturating_add(right.report.work);
    let settings = cx.settings.with_budget(limit.saturating_sub(before));
    let done = {
        let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
        boolean(left.body.body(), right.body.body(), op, &mut step)
    };
    let done = done
        .inspect_err(|_| cx.scratch.note_unreported(before))
        .map_err(|e| relimit(e, limit))?;
    let trace = T::step(&left.trace, &right.trace, &done);
    let report = left.report.then(right.report).then(done.report);
    Ok(Folded {
        trace,
        report,
        changes: Some(done.changes),
        body: Held::Made(done.body),
    })
}
