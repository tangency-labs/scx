// Written for solidcorex. Apache-2.0.
//! Body cells (research 63 §6.9): what crosses records, cached beside a finished body's
//! tables and filled on first read.
//!
//! - The adjacency a record does not store: each vertex's star, each shell's face sides,
//!   each region's shells, as compressed rows by slot, each row in id order. The views walk
//!   a row where they would scan a table.
//! - Every face's, edge's and vertex's box (grown by its accuracy and the resolution), a box
//!   tree over the faces' boxes, and the body's box.
//!
//! A [`Brep`](crate::Brep) holds its body cells behind an `Arc`, made fresh by `finish` and
//! `compact` and shared by its clones, which share its tables; a draft has none, so no
//! write has to reset one. A body finished from a draft of another whose boxes were built
//! takes those boxes as a [`Seed`]: its first box read keeps the old box of every face the
//! edit left alone and computes the rest (research 63 §6.14). The tree over them is one
//! function of the faces' boxes, so a seeded build and a fresh one are the same.

use core::convert::Infallible;
use core::fmt;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, OnceLock, PoisonError, RwLock};

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;

use crate::id::{EdgeId, FaceId, ShellId};
use crate::meeting::Meetings;
use crate::proof::ContractProof;
use crate::record::{FaceRecord, FaceSide};
use crate::table::Id;
use crate::tables::Tables;
use crate::view::{Face, Finished, Stage};

/// The trees of the large rims that were asked for box candidates.
type Rims = RwLock<BTreeMap<FaceId, Arc<RimTree>>>;

/// The body cells of one finished body.
#[derive(Default)]
pub(crate) struct BodyCells {
    adjacency: OnceLock<Adjacency>,
    boxes: OnceLock<Arc<Boxes>>,
    /// The body's content hash (`content`, research 84 RB5).
    content: OnceLock<u64>,
    /// What the first box read may take from the body this one was edited from; taken by
    /// that read.
    seed: Mutex<Option<Seed>>,
    /// What a body contract proved of this body
    /// ([`Brep::contract_proof`](crate::Brep::contract_proof)).
    proof: OnceLock<ContractProof>,
    /// The curves its edges' faces meet in ([`Brep::edge_meeting`](crate::Brep::edge_meeting)).
    meetings: Meetings,
    /// Where the uses of a face of many are, by the face's slot: filled for a face whose edges ask
    /// for them. Here and not with the face's record, which a caller may copy, write and put into
    /// another body: a finished body's loops stay as they are.
    uses: OnceLock<Box<[OnceLock<UsesByEdge>]>>,
    /// Each rim belongs to this finished body: both edges and resolution can change in a draft.
    rims: Rims,
}

/// Where each edge's use in each sense stands first in one face's loops, sorted by edge.
#[derive(Debug)]
pub(crate) struct UsesByEdge(Box<[(EdgeId, bool, [usize; 2])]>);

impl UsesByEdge {
    fn of(rec: &FaceRecord) -> Self {
        let mut all: Vec<_> = rec
            .loops
            .iter()
            .enumerate()
            .flat_map(|(l, lp)| {
                let uses = lp.uses.iter().enumerate();
                uses.map(move |(k, u)| (u.edge, u.sense == Sense::Forward, [l, k]))
            })
            .collect();
        all.sort_unstable();
        Self(all.into())
    }

    /// The loop and the place in it of the first use of `edge` in `sense`.
    pub(crate) fn first(&self, edge: EdgeId, sense: Sense) -> Option<[usize; 2]> {
        let key = (edge, sense == Sense::Forward);
        let at = self.0.partition_point(|&(e, s, _)| (e, s) < key);
        self.0
            .get(at)
            .filter(|&&(e, s, _)| (e, s) == key)
            .map(|&(.., at)| at)
    }
}

/// A base body's boxes, and the faces (sorted) whose box may differ in the new body: every
/// face the edit wrote or made, and every face using an edge whose geometry or end vertex
/// it wrote. A face's box reads its record, its uses' edges' accuracy and their ends'
/// accuracy, and the resolution, which is the base's.
#[derive(Debug)]
pub(crate) struct Seed {
    pub(crate) boxes: Arc<Boxes>,
    pub(crate) dirty: Vec<FaceId>,
}

impl fmt::Debug for BodyCells {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BodyCells")
            .field("adjacency", &self.adjacency.get().is_some())
            .field("boxes", &self.boxes.get().is_some())
            .field("content", &self.content.get().is_some())
            .field("seed", &self.seed.lock().is_ok_and(|s| s.is_some()))
            .field("proof", &self.proof.get().is_some())
            .field("meetings", &self.meetings.lock().map_or(0, |m| m.len()))
            .field("uses", &self.uses.get().is_some())
            .field("rims", &self.rims.read().map_or(0, |r| r.len()))
            .finish()
    }
}

impl BodyCells {
    /// Empty cells whose boxes start from `seed`.
    pub(crate) fn seeded(seed: Option<Seed>) -> Self {
        Self {
            seed: Mutex::new(seed),
            ..Self::default()
        }
    }

    /// The adjacency rows, if they have been built.
    pub(crate) fn built_adjacency(&self) -> Option<&Adjacency> {
        self.adjacency.get()
    }

    /// The boxes, if they have been built.
    pub(crate) fn built_boxes(&self) -> Option<Arc<Boxes>> {
        self.boxes.get().cloned()
    }

    /// The adjacency rows of `t`, built on first read.
    pub(crate) fn adjacency(&self, t: &Tables) -> &Adjacency {
        self.adjacency.get_or_init(|| Adjacency::build(t))
    }

    /// The boxes of `t` under `resolution`, built on first read.
    pub(crate) fn boxes(&self, t: &Tables, resolution: Resolution) -> &Boxes {
        self.boxes.get_or_init(|| {
            let seed = self.seed.lock().ok().and_then(|mut s| s.take());
            Arc::new(Boxes::build(t, resolution, seed.as_ref()))
        })
    }

    /// The content hash's cell.
    pub(crate) const fn content(&self) -> &OnceLock<u64> {
        &self.content
    }

    /// The proof's cell.
    pub(crate) const fn proof(&self) -> &OnceLock<ContractProof> {
        &self.proof
    }

    /// The edges' meetings.
    pub(crate) const fn meetings(&self) -> &Meetings {
        &self.meetings
    }

    /// Where the uses of the face `id` of `t` are, built on first read.
    pub(crate) fn uses_of(&self, t: &Tables, id: FaceId) -> Option<&UsesByEdge> {
        let rec = t.faces.get(id)?;
        self.uses
            .get_or_init(|| (0..t.faces.slots()).map(|_| OnceLock::new()).collect())
            .get(id.slot())
            .map(|cell| cell.get_or_init(|| UsesByEdge::of(rec)))
    }

    /// Whether [`uses_of`](Self::uses_of) has been asked.
    pub(crate) fn has_uses(&self) -> bool {
        self.uses.get().is_some()
    }

    /// Whether nothing is filled.
    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.adjacency.get().is_none()
            && self.boxes.get().is_none()
            && self.content.get().is_none()
            && self.uses.get().is_none()
            && self.rims.read().is_ok_and(|r| r.is_empty())
    }
}

/// Rows of items by slot: row `i` is `items[start[i]..start[i + 1]]`.
#[derive(Debug)]
pub(crate) struct Rows<T> {
    start: Vec<u32>,
    items: Vec<T>,
}

impl<T: Copy> Rows<T> {
    /// Rows for `slots` slots from `(slot, item)` pairs, each row keeping the pairs' order.
    fn build(slots: usize, pairs: impl Iterator<Item = (usize, T)> + Clone) -> Self {
        let mut start = vec![0_u32; slots + 1];
        for (s, _) in pairs.clone() {
            if let Some(c) = start.get_mut(s + 1) {
                *c += 1;
            }
        }
        let mut sum = 0;
        for c in &mut start {
            sum += *c;
            *c = sum;
        }
        let mut fill: Vec<u32> = start.clone();
        let mut items: Vec<Option<T>> = vec![None; sum as usize];
        for (s, item) in pairs {
            if let Some(at) = fill.get_mut(s)
                && let Some(slot) = items.get_mut(*at as usize)
            {
                *slot = Some(item);
                *at += 1;
            }
        }
        Self {
            start,
            items: items.into_iter().flatten().collect(),
        }
    }

    /// Row `slot`; empty past the last.
    pub(crate) fn row(&self, slot: usize) -> &[T] {
        let (Some(&a), Some(&b)) = (self.start.get(slot), self.start.get(slot + 1)) else {
            return &[];
        };
        self.items.get(a as usize..b as usize).unwrap_or(&[])
    }

    #[cfg(test)]
    fn bytes(&self) -> usize {
        self.start.capacity() * size_of::<u32>() + self.items.capacity() * size_of::<T>()
    }
}

/// The adjacency a finished body's records do not store.
#[derive(Debug)]
pub(crate) struct Adjacency {
    /// By vertex: the edges that start or end there, each once.
    pub(crate) stars: Rows<EdgeId>,
    /// By shell: its face sides, front before back.
    pub(crate) shell_faces: Rows<(FaceId, FaceSide)>,
    /// By region: its shells.
    pub(crate) region_shells: Rows<ShellId>,
}

impl Adjacency {
    fn build(t: &Tables) -> Self {
        let stars = t.edges.iter().flat_map(|(e, g)| {
            let [a, b] = g.ends;
            let second = (a != b).then_some((b.slot(), e));
            core::iter::once((a.slot(), e)).chain(second)
        });
        let faces = t.faces.iter().flat_map(|(f, rec)| {
            let sides = rec.sides;
            FaceSide::BOTH
                .into_iter()
                .zip(sides)
                .map(move |(side, s)| (s.slot(), (f, side)))
        });
        let shells = t.shells.iter().map(|(s, rec)| (rec.region.slot(), s));
        Self {
            stars: Rows::build(t.vertices.slots(), stars),
            shell_faces: Rows::build(t.shells.slots(), faces),
            region_shells: Rows::build(t.regions.slots(), shells),
        }
    }

    #[cfg(test)]
    pub(crate) fn bytes(&self) -> usize {
        self.stars.bytes() + self.shell_faces.bytes() + self.region_shells.bytes()
    }
}

/// Visits to a rim's entries that one unit of work covers.
const VISITS_PER_UNIT: usize = 256;
/// The visits that reading a loop, its end, or a use with its edge's box counts as: 32 of them to the unit,
/// as many as a curve's spans whose boxes are read. An entry sorted at a level of the tree is one.
const ROW: usize = 8;

/// Charges `units`, no more than one past what is left: a rim kept from before then ends a short
/// budget at the unit where a first read ends it.
fn charge(budget: &mut Budget, units: u64) -> Result<(), Exhausted> {
    if units == 0 {
        return Ok(());
    }
    budget.charge(units.min(budget.remaining().saturating_add(1)))
}

/// The box tree over the edges of a large rim, with the work it took.
#[derive(Debug)]
struct RimTree {
    tree: Tree<EdgeId>,
    units: u64,
}

impl RimTree {
    /// The tree over the edges of `loops`. The stop is asked, and the work paid, before each row is
    /// read and before each node's rows are sorted.
    fn of<E, L>(loops: impl Iterator<Item = L>, budget: &mut Budget, stop: &Stop) -> Result<Self, E>
    where
        E: From<Exhausted> + From<Stopped>,
        L: IntoIterator<Item = (EdgeId, Option<Extent3d>)>,
    {
        let (mut visits, mut units) = (0_usize, 0_u64);
        let mut before = |more: usize| -> Result<(), E> {
            stop.check()?;
            visits = visits.saturating_add(more);
            let due = visits.div_ceil(VISITS_PER_UNIT) as u64;
            charge(budget, due - units)?;
            units = due;
            Ok(())
        };
        let (mut boxed, mut unboxed) = (Vec::new(), Vec::new());
        for l in loops {
            before(ROW)?;
            let mut rows = l.into_iter();
            loop {
                before(ROW)?;
                match rows.next() {
                    Some((e, Some(b))) => boxed.push((e, b)),
                    Some((e, None)) => unboxed.push(e),
                    None => break,
                }
            }
        }
        let tree = Tree::build(boxed, unboxed, &mut before)?;
        Ok(Self { tree, units })
    }
}

impl Face<'_, Finished> {
    /// Append candidates for a test on the bounding boxes of this face's edges. A box
    /// rejected by `keep` must imply rejection of every box it contains. Edges without a
    /// box always remain. Candidates may repeat, in no particular order, and include
    /// false positives: test the individual edges as usual after the broad phase.
    ///
    /// The box is [the edge's own](crate::Edge::bounding_box). A query for vertices by
    /// their own accuracy cannot use this filter: a vertex's record can reach farther.
    ///
    /// A rim of 32 or more edges or loops keeps a tree of the boxes with the body. Each call
    /// charges for building it, whether it was there or not, and that covers the walk of the
    /// tree too; a smaller rim charges nothing. The stop is asked before each row and node.
    ///
    /// # Errors
    ///
    /// Of [`Stopped`] when `stop` is set, of [`Exhausted`] when `budget` runs out. No part of
    /// a tree is ever kept; one that was finished before the walk was interrupted is. `out` may hold
    /// some of the candidates.
    pub fn rim_candidates<E: From<Exhausted> + From<Stopped>>(
        self,
        out: &mut Vec<EdgeId>,
        keep: impl Fn(&Extent3d) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), E> {
        stop.check()?;
        // perf: Walk a small rim. Decide in bounded time even for many one-edge loops.
        let loops = &self.record().loops;
        let large = loops.len() >= 32 || loops.iter().map(|l| l.uses.len()).sum::<usize>() >= 32;
        if !large {
            for l in loops {
                out.extend(l.uses.iter().map(|u| u.edge));
            }
            return Ok(());
        }
        let rims = &Finished::look(self.at.body).cells.rims;
        let kept = rims
            .read()
            .unwrap_or_else(PoisonError::into_inner)
            .get(&self.id())
            .cloned();
        let rim = if let Some(rim) = kept {
            charge(budget, rim.units)?;
            rim
        } else {
            let rows = self.loops().map(|l| {
                l.uses().map(|u| {
                    let e = u.edge();
                    (e.id(), e.bounding_box())
                })
            });
            let made = Arc::new(RimTree::of::<E, _>(rows, budget, stop)?);
            // Another reader can only have kept the same tree.
            let mut rims = rims.write().unwrap_or_else(PoisonError::into_inner);
            Arc::clone(rims.entry(self.id()).or_insert(made))
        };
        out.extend_from_slice(&rim.tree.unboxed);
        rim.tree.gather(0, out, &keep, stop)?;
        Ok(())
    }
}

impl Tree<EdgeId> {
    fn gather(
        &self,
        node: usize,
        out: &mut Vec<EdgeId>,
        keep: &impl Fn(&Extent3d) -> bool,
        stop: &Stop,
    ) -> Result<(), Stopped> {
        stop.check()?;
        let Some(n) = self.nodes.get(node) else {
            return Ok(());
        };
        if !keep(&n.bx) {
            return Ok(());
        }
        if n.right == 0 {
            let leaf = self
                .faces
                .get(n.first as usize..n.end as usize)
                .unwrap_or(&[]);
            out.extend(leaf.iter().map(|&(id, _)| id));
            return Ok(());
        }
        self.gather(node + 1, out, keep, stop)?;
        self.gather(n.right as usize, out, keep, stop)
    }
}

/// Items per leaf of a box tree.
const LEAF: usize = 4;

/// The boxes of a finished body.
#[derive(Debug)]
pub(crate) struct Boxes {
    /// The faces' boxes and the tree over them, shared with the body this one was edited
    /// from when no face's box changed.
    tree: Arc<Tree>,
    /// The body's box: `None` when it is empty or a face or edge has no box.
    body: Option<Extent3d>,
}

/// A tree of face boxes, also used over the edges of a large rim.
#[derive(Debug)]
struct Tree<I = FaceId> {
    /// The bounded faces' grown boxes, in tree order.
    faces: Vec<(I, Extent3d)>,
    /// The faces with no box (unbounded, or not enclosed), in id order.
    unboxed: Vec<I>,
    nodes: Vec<Node>,
}

/// A tree node over `faces[first..end]`; its left child follows it, its right child is at
/// `right` (0 for a leaf).
#[derive(Debug, Clone, Copy)]
struct Node {
    bx: Extent3d,
    first: u32,
    end: u32,
    right: u32,
}

impl Boxes {
    /// The boxes of `t`, each face's taken from `seed` where the edit left it alone. When
    /// that leaves every face with the box it had, and no face came or went, the tree is
    /// the base's, as it is one function of the faces' boxes.
    fn build(t: &Tables, resolution: Resolution, seed: Option<&Seed>) -> Self {
        // The base's box of each face by slot: `Some(None)` for a face it had no box for.
        let mut was: Vec<Option<Option<Extent3d>>> = Vec::new();
        let mut dirty: Vec<bool> = Vec::new();
        if let Some(seed) = seed {
            was = vec![None; t.faces.slots()];
            for &(id, b) in &seed.boxes.tree.faces {
                if let Some(w) = was.get_mut(id.slot()) {
                    *w = Some(Some(b));
                }
            }
            for &id in &seed.boxes.tree.unboxed {
                if let Some(w) = was.get_mut(id.slot()) {
                    *w = Some(None);
                }
            }
            dirty = vec![false; t.faces.slots()];
            for &id in &seed.dirty {
                if let Some(d) = dirty.get_mut(id.slot()) {
                    *d = true;
                }
            }
        }
        let mut faces = Vec::new();
        let mut unboxed = Vec::new();
        let mut same = seed.is_some();
        for (id, rec) in t.faces.iter() {
            let old = was.get(id.slot()).copied().flatten();
            let bx = match old {
                Some(b) if !dirty.get(id.slot()).copied().unwrap_or(true) => b,
                _ => crate::query::face_box(t, rec, resolution),
            };
            same &= old == Some(bx);
            match bx {
                Some(b) => faces.push((id, b)),
                None => unboxed.push(id),
            }
        }
        let edges = t
            .edges
            .iter()
            .map(|(_, g)| crate::query::edge_box(t, g, resolution));
        let vertices = t
            .vertices
            .iter()
            .map(|(_, v)| crate::query::vertex_box(v, resolution));
        let body = if unboxed.is_empty() {
            faces
                .iter()
                .map(|&(_, b)| Some(b))
                .chain(edges)
                .chain(vertices)
                .try_fold(None, |acc: Option<Extent3d>, b| {
                    let b = b?;
                    Some(Some(acc.map_or(b, |a| a.union(b))))
                })
                .flatten()
        } else {
            None
        };
        let tree = match seed {
            // Every live face had its box in the base, so if the counts match, no face went.
            Some(seed)
                if same
                    && faces.len() == seed.boxes.tree.faces.len()
                    && unboxed.len() == seed.boxes.tree.unboxed.len() =>
            {
                Arc::clone(&seed.boxes.tree)
            }
            _ => {
                let Ok(tree) = Tree::build(faces, unboxed, &mut |_| Ok::<(), Infallible>(()));
                Arc::new(tree)
            }
        };
        Self { tree, body }
    }

    /// The body's box.
    pub(crate) const fn body(&self) -> Option<Extent3d> {
        self.body
    }

    /// A read-only view of the face box tree.
    pub(crate) fn face_tree(&self) -> FaceTree<'_> {
        FaceTree { tree: &self.tree }
    }

    /// The faces whose box meets `b`, and those with no box, in id order.
    pub(crate) fn faces_meeting(&self, b: Extent3d) -> Vec<FaceId> {
        let mut out = Vec::new();
        let Ok(()) = self.walk_meeting(b, &mut |_| Ok::<_, Infallible>(()), &mut |f| out.push(f));
        out.sort_unstable();
        out
    }

    /// [`Self::faces_meeting`], each face given to `found` in the tree's order, those with no box
    /// first. `pay` is told how many boxes or faces are looked at next, before they are.
    pub(crate) fn walk_meeting<E>(
        &self,
        b: Extent3d,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
        found: &mut impl FnMut(FaceId),
    ) -> Result<(), E> {
        for &f in &self.tree.unboxed {
            pay(1)?;
            found(f);
        }
        if self.tree.nodes.is_empty() {
            return Ok(());
        }
        self.descend(0, b, pay, found)
    }

    fn descend<E>(
        &self,
        node: usize,
        b: Extent3d,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
        found: &mut impl FnMut(FaceId),
    ) -> Result<(), E> {
        let Some(n) = self.tree.nodes.get(node) else {
            return Ok(());
        };
        pay(1)?;
        if !meets(n.bx, b) {
            return Ok(());
        }
        if n.right == 0 {
            let leaf = self
                .tree
                .faces
                .get(n.first as usize..n.end as usize)
                .unwrap_or(&[]);
            for &(f, fb) in leaf {
                pay(1)?;
                if meets(fb, b) {
                    found(f);
                }
            }
            Ok(())
        } else {
            self.descend(node + 1, b, pay, found)?;
            self.descend(n.right as usize, b, pay, found)
        }
    }

    #[cfg(test)]
    pub(crate) fn bytes(&self) -> usize {
        let t = &self.tree;
        t.faces.capacity() * size_of::<(FaceId, Extent3d)>()
            + t.unboxed.capacity() * size_of::<FaceId>()
            + t.nodes.capacity() * size_of::<Node>()
    }
}

/// A finished body's face box tree, read-only ([`Brep::face_tree`](crate::Brep::face_tree)):
/// the bounded faces' boxes (each [`Face::bounding_box`](crate::Face::bounding_box)) under a
/// binary tree of boxes, at most four faces to a leaf, and the faces with no box beside it.
/// Two descents over two bodies' trees find the pairs of faces near each other without
/// meeting every pair.
#[derive(Debug, Clone, Copy)]
pub struct FaceTree<'a> {
    tree: &'a Tree,
}

impl<'a> FaceTree<'a> {
    /// The root, `None` when no face has a box.
    #[must_use]
    pub fn root(&self) -> Option<FaceNode<'a>> {
        FaceNode::at(self.tree, 0)
    }

    /// The faces with no box (unbounded, or not enclosed), in id order.
    #[must_use]
    pub fn unboxed(&self) -> &'a [FaceId] {
        &self.tree.unboxed
    }
}

/// A node of a [`FaceTree`]: a box holding every face box under it.
#[derive(Debug, Clone, Copy)]
pub struct FaceNode<'a> {
    tree: &'a Tree,
    node: &'a Node,
    at: usize,
}

impl<'a> FaceNode<'a> {
    fn at(tree: &'a Tree, at: usize) -> Option<Self> {
        tree.nodes.get(at).map(|node| Self { tree, node, at })
    }

    /// The box holding every face box under this node.
    #[must_use]
    pub const fn bounding_box(&self) -> Extent3d {
        self.node.bx
    }

    /// The two children, `None` for a leaf.
    #[must_use]
    pub fn children(&self) -> Option<[FaceNode<'a>; 2]> {
        if self.node.right == 0 {
            return None;
        }
        Some([
            Self::at(self.tree, self.at + 1)?,
            Self::at(self.tree, self.node.right as usize)?,
        ])
    }

    /// The faces under this node with their boxes, in tree order.
    #[must_use]
    pub fn faces(&self) -> &'a [(FaceId, Extent3d)] {
        self.tree
            .faces
            .get(self.node.first as usize..self.node.end as usize)
            .unwrap_or(&[])
    }
}

impl<I: Copy + Ord> Tree<I> {
    /// The tree over `faces` (in id order), with `unboxed` beside it. `before` is told how many
    /// items each node holds before they are read; its refusal ends the build.
    fn build<E>(
        mut faces: Vec<(I, Extent3d)>,
        mut unboxed: Vec<I>,
        before: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut nodes = Vec::new();
        let n = faces.len();
        if n > 0 {
            split(&mut faces, 0, n, &mut nodes, before)?;
        }
        faces.shrink_to_fit();
        unboxed.shrink_to_fit();
        nodes.shrink_to_fit();
        Ok(Self {
            faces,
            unboxed,
            nodes,
        })
    }
}

/// Builds the tree over `faces[first..end]`, ordering them by their boxes' middles along
/// the longest side of their middles' spread (ties by id, so the tree is one function of
/// the boxes); returns the node's index.
fn split<I: Copy + Ord, E>(
    faces: &mut [(I, Extent3d)],
    first: usize,
    end: usize,
    nodes: &mut Vec<Node>,
    before: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<u32, E> {
    before(end - first)?;
    let idx = nodes.len() as u32;
    let part = faces.get_mut(first..end).unwrap_or(&mut []);
    let Some(bx) = part.iter().map(|&(_, b)| b).reduce(Extent3d::union) else {
        return Ok(idx);
    };
    nodes.push(Node {
        bx,
        first: first as u32,
        end: end as u32,
        right: 0,
    });
    if end - first > LEAF {
        let mids = part.iter().map(|(_, b)| b.mid());
        let (lo, hi) = mids.fold(
            ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
            |(lo, hi), m| {
                let p = [m.x, m.y, m.z];
                (
                    [lo[0].min(p[0]), lo[1].min(p[1]), lo[2].min(p[2])],
                    [hi[0].max(p[0]), hi[1].max(p[1]), hi[2].max(p[2])],
                )
            },
        );
        let spread = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
        let axis = if spread[0] >= spread[1] && spread[0] >= spread[2] {
            0
        } else if spread[1] >= spread[2] {
            1
        } else {
            2
        };
        let key = |b: &Extent3d| {
            let m = b.mid();
            match axis {
                0 => m.x,
                1 => m.y,
                _ => m.z,
            }
        };
        let order = |a: &(I, Extent3d), b: &(I, Extent3d)| {
            key(&a.1).total_cmp(&key(&b.1)).then(a.0.cmp(&b.0))
        };
        // The halves are fixed by the order, which is total; only a leaf keeps the order
        // within it, so only a half that becomes a leaf is sorted.
        let half = (end - first) / 2;
        if half > 0 {
            part.select_nth_unstable_by(half, order);
        }
        let (lo_half, hi_half) = part.split_at_mut(half);
        for h in [lo_half, hi_half] {
            if h.len() <= LEAF {
                h.sort_unstable_by(order);
            }
        }
        let mid = first + half;
        split(faces, first, mid, nodes, before)?;
        let right = split(faces, mid, end, nodes, before)?;
        if let Some(n) = nodes.get_mut(idx as usize) {
            n.right = right;
        }
    }
    Ok(idx)
}

/// Whether two closed boxes share a point.
fn meets(a: Extent3d, b: Extent3d) -> bool {
    let (a0, a1, b0, b1) = (a.min(), a.max(), b.min(), b.max());
    a0.x <= b1.x && b0.x <= a1.x && a0.y <= b1.y && b0.y <= a1.y && a0.z <= b1.z && b0.z <= a1.z
}

#[cfg(test)]
mod tests {
    use scx_base::hash::Rng;
    use scx_num::vector3d::Point3;

    use core::convert::Infallible;
    use core::sync::atomic::{AtomicU32, Ordering::Relaxed};

    use super::{LEAF, Node, ROW, RimTree, VISITS_PER_UNIT, split};
    use crate::id::{EdgeId, FaceId};
    use crate::table::Id;
    use scx_curve::CurveError;
    use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
    use scx_num::extent3d::Extent3d;

    /// The tree as built before (research 63 §6.9): every node sorted whole.
    fn split_sorting(
        faces: &mut [(FaceId, Extent3d)],
        first: usize,
        end: usize,
        nodes: &mut Vec<Node>,
    ) -> u32 {
        let idx = nodes.len() as u32;
        let part = faces.get_mut(first..end).unwrap_or(&mut []);
        let Some(bx) = part.iter().map(|&(_, b)| b).reduce(Extent3d::union) else {
            return idx;
        };
        nodes.push(Node {
            bx,
            first: first as u32,
            end: end as u32,
            right: 0,
        });
        if end - first > LEAF {
            let mids: Vec<Point3> = part.iter().map(|(_, b)| b.mid()).collect();
            let lo = mids.iter().fold([f64::INFINITY; 3], |a, m| {
                [a[0].min(m.x), a[1].min(m.y), a[2].min(m.z)]
            });
            let hi = mids.iter().fold([f64::NEG_INFINITY; 3], |a, m| {
                [a[0].max(m.x), a[1].max(m.y), a[2].max(m.z)]
            });
            let spread = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
            let axis = if spread[0] >= spread[1] && spread[0] >= spread[2] {
                0
            } else if spread[1] >= spread[2] {
                1
            } else {
                2
            };
            let key = |b: &Extent3d| [b.mid().x, b.mid().y, b.mid().z][axis];
            part.sort_unstable_by(|a, b| key(&a.1).total_cmp(&key(&b.1)).then(a.0.cmp(&b.0)));
            let mid = first + (end - first) / 2;
            split_sorting(faces, first, mid, nodes);
            let right = split_sorting(faces, mid, end, nodes);
            if let Some(n) = nodes.get_mut(idx as usize) {
                n.right = right;
            }
        }
        idx
    }

    /// Selecting each node's halves builds the same tree, in the same order, as sorting
    /// each node whole: on random boxes, with repeated middles, of every size up to 300.
    #[test]
    fn selecting_halves_builds_the_sorted_tree() {
        let mut rng = Rng::new(0x6314);
        for n in 1..300 {
            let mut faces: Vec<(FaceId, Extent3d)> = (0..n)
                .map(|i| {
                    // Coarse coordinates, so middles tie and the id decides.
                    let mut c = || (rng.next_u64() % 7) as f64;
                    let p = Point3::new(c(), c(), c());
                    let q = Point3::new(p.x + c(), p.y + c(), p.z + c());
                    (FaceId::from_slot(i), Extent3d::spanning(p, q).unwrap())
                })
                .collect();
            // Shuffle, so the input order is not the id order.
            for i in (1..faces.len()).rev() {
                faces.swap(i, (rng.next_u64() % (i as u64 + 1)) as usize);
            }
            let mut a = faces.clone();
            let mut b = faces;
            let (mut na, mut nb) = (Vec::new(), Vec::new());
            let free = &mut |_| Ok::<(), Infallible>(());
            let Ok(_) = split(&mut a, 0, n as usize, &mut na, free);
            split_sorting(&mut b, 0, n as usize, &mut nb);
            assert_eq!(format!("{a:?}{na:?}"), format!("{b:?}{nb:?}"), "{n} faces");
        }
    }

    #[test]
    fn rim_boxes_keep_every_contact_including_leaf_boundaries() {
        // Two edges meet at every interior integer x. Use repeated ids as
        // well, since a seam can be used twice on one face.
        let boxes: Vec<_> = (0u32..100)
            .map(|x| {
                let lo = Point3::new(f64::from(x), -1.0, 0.0);
                let hi = Point3::new(f64::from(x + 1), 1.0, 0.0);
                (
                    EdgeId::from_slot(x / 2),
                    Extent3d::spanning(lo, hi).unwrap(),
                )
            })
            .collect();
        let free = &mut |_| Ok::<(), Infallible>(());
        let Ok(tree) = super::Tree::build(boxes.clone(), Vec::new(), free);
        let stop = Stop::new();
        for x in -1..=101 {
            for y in [-1.0, 0.0, 1.0, 1.0 + f64::EPSILON] {
                let at = Point3::new(f64::from(x), y, 0.0);
                let mut candidates = Vec::new();
                let keep = |b: &Extent3d| b.contains_point(at, 0.0);
                tree.gather(0, &mut candidates, &keep, &stop).unwrap();
                assert!(candidates.len() <= 2 * LEAF);
                let required = boxes.iter().filter(|(_, b)| b.contains_point(at, 0.0));
                for (id, _) in required {
                    let i = candidates.iter().position(|v| v == id).unwrap();
                    candidates.swap_remove(i);
                }
            }
        }
    }

    /// Loops of four edges each, the last without a box. `hook` is told each row's number as it is read;
    /// also how many were read.
    fn rim(
        loops: u32,
        hook: impl Fn(u32),
        budget: &mut Budget,
        stop: &Stop,
    ) -> (Result<RimTree, CurveError>, u32) {
        let read = AtomicU32::new(0);
        let rows = (0..loops).map(|l| {
            let (read, hook) = (&read, &hook);
            (0..4).map(move |k| {
                hook(read.fetch_add(1, Relaxed) + 1);
                let lo = Point3::new(f64::from(l * 7 % loops), f64::from(k), 0.0);
                let bx = Extent3d::spanning(lo, Point3::new(lo.x + 0.5, lo.y + 0.5, 1.0));
                (EdgeId::from_slot(4 * l + k), bx.filter(|_| k < 3))
            })
        });
        let made = RimTree::of(rows, budget, stop);
        (made, read.into_inner())
    }

    #[test]
    fn a_rims_tree_pays_for_its_size_and_ends_where_the_grant_does() {
        let stop = Stop::new();
        for loops in [32, 128, 512, 2048] {
            let mut budget = Budget::unlimited();
            let made = rim(loops, |_| (), &mut budget, &stop).0.unwrap();
            assert_eq!(made.units, budget.used());
            // Each row, each loop's start and end, and each boxed edge once for every level it is in.
            let depth = |n: &Node| (n.end - n.first) as usize;
            let sorted: usize = made.tree.nodes.iter().map(depth).sum();
            let visits = 6 * loops as usize * ROW + sorted;
            assert_eq!(made.units, visits.div_ceil(VISITS_PER_UNIT) as u64);
            // The walk of the tree is within what was paid.
            assert!(made.tree.nodes.len() + 4 * loops as usize <= 6 * loops as usize * ROW);
            for grant in [0, 1, made.units / 2, made.units - 1] {
                let mut short = Budget::new(grant);
                let (got, read) = rim(loops, |_| (), &mut short, &stop);
                assert_eq!(
                    got.unwrap_err(),
                    CurveError::from(Exhausted { limit: grant })
                );
                assert_eq!(short.used(), grant + 1);
                assert!(u64::from(read) <= grant * (VISITS_PER_UNIT / ROW) as u64);
            }
            assert!(
                rim(loops, |_| (), &mut Budget::new(made.units), &stop)
                    .0
                    .is_ok()
            );
        }
    }

    #[test]
    fn a_stop_ends_a_rims_tree_at_the_next_row_or_node() {
        for at in [0_u32, 1, 100, 511, 512] {
            let stop = Stop::new();
            if at == 0 {
                stop.set();
            }
            let mut budget = Budget::unlimited();
            let set = |row| {
                if row == at {
                    stop.set();
                }
            };
            let (got, read) = rim(128, set, &mut budget, &stop);
            assert_eq!(got.unwrap_err(), CurveError::from(Stopped));
            assert_eq!(read, at);
            assert_eq!(budget.used() == 0, at == 0);
        }
        // In the sort: refused at each of its first nodes, nothing is given.
        let boxes: Vec<_> = (0..64)
            .map(|i| {
                let p = Point3::new(f64::from(i), 0.0, 0.0);
                (EdgeId::from_slot(i), Extent3d::from_point(p).unwrap())
            })
            .collect();
        for at in 1..20 {
            let mut nodes = 0;
            let mut before = |_| {
                nodes += 1;
                if nodes == at { Err(Stopped) } else { Ok(()) }
            };
            let got = super::Tree::build(boxes.clone(), Vec::new(), &mut before);
            assert_eq!(got.unwrap_err(), Stopped);
            assert_eq!(nodes, at);
        }
    }

    #[test]
    fn a_stop_in_the_walk_of_a_rims_tree_is_seen_at_the_next_node() {
        let stop = Stop::new();
        let made = rim(128, |_| (), &mut Budget::unlimited(), &stop).0.unwrap();
        let asked = AtomicU32::new(0);
        let keep = |_: &Extent3d| {
            if asked.fetch_add(1, Relaxed) == 4 {
                stop.set();
            }
            true
        };
        assert_eq!(
            made.tree.gather(0, &mut Vec::new(), &keep, &stop),
            Err(Stopped)
        );
        assert_eq!(asked.into_inner(), 5);
    }
}
