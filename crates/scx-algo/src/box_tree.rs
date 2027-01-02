// Written for solidcorex (docs/01-architecture.md §2 layer table, §10.1 item 8). Apache-2.0.
//! A box tree: a static bounding-box hierarchy over a slice of boxes, for the candidate
//! searches of the layers above (which faces may meet a box, which pairs of faces may
//! meet). [`BoxTree::refit`] moves one item's box and keeps the shape, for a search over
//! boxes that change as it runs (mesh reduction's guard).
//!
//! The contract is exact: [`BoxTree::overlapping`] reports item `i` exactly when
//! `boxes[i].are_disjoint(q, tol)` is false, and [`BoxTree::pairs`] reports `(i, j)` exactly
//! when `a[i].are_disjoint(b[j], tol)` is false. The tree only skips work. A node's box is
//! the union of its items' boxes, so a node disjoint from the query has no item that is
//! not disjoint. Boxes with a NaN bound are not placed in the tree, because a union cannot
//! hold them; they are tested one by one on every query. Inside-out (empty) boxes are
//! placed, and add nothing to a union.
//!
//! The answer is a sorted `Vec` of item indices, or for [`BoxTree::overlapping_in`] a
//! sorted slice held in a caller's [`Overlaps`], reused across queries. [`BoxTree::visit`]
//! hands the same items to a caller one by one, in the tree's order, and stops when told to.
//! An answer does not depend on the tree's shape, and the shape depends only on the boxes
//! and their order. The build splits each node at the median of its items' centres, on the
//! axis where the centres spread most, with ties broken by item index. The median is found
//! by selection, not a full sort: the key is a strict total order, so the halves hold the
//! same items either way. A half that becomes a leaf is sorted. The build makes an inner
//! node's box as the union of its children's, but where it has a zero bound that its items
//! hold with both signs (the one case where the union's bits depend on the order): there the
//! items' boxes are folded in their sorted order. For [`Extent1d`], [`Extent2d`] and
//! [`Extent3d`] the tests find the tree that a full sort per node builds, bit for bit.
//!
//! The boxes are kept in the order of the leaves, so a query reads a leaf's boxes from one
//! run of memory.

use core::ops::ControlFlow;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Axis2;
use scx_num::vector3d::Axis;

/// An axis-aligned box the tree can hold: [`Extent1d`], [`Extent2d`] or [`Extent3d`]. It has
/// at most three axes, which is checked when a tree's build is compiled.
pub trait Bounds: Copy {
    /// An axis of the box.
    type Axis: Copy + 'static;
    /// Every axis, in order.
    const AXES: &'static [Self::Axis];
    /// The lower bound on `axis`.
    fn lo(&self, axis: Self::Axis) -> f64;
    /// The upper bound on `axis`.
    fn hi(&self, axis: Self::Axis) -> f64;
    /// The smallest box holding both.
    #[must_use]
    fn union(&self, other: &Self) -> Self;
    /// Separated by more than `tol` on some axis, as [`Extent2d::are_disjoint`] and
    /// [`Extent3d::are_disjoint`] read it. [`Extent1d::are_disjoint`] itself takes `tol` with
    /// the other sign.
    fn are_disjoint(&self, other: &Self, tol: f64) -> bool;
}

impl Bounds for Extent1d {
    type Axis = ();
    const AXES: &'static [()] = &[()];
    #[inline]
    fn lo(&self, (): ()) -> f64 {
        self.min()
    }
    #[inline]
    fn hi(&self, (): ()) -> f64 {
        self.max()
    }
    #[inline]
    fn union(&self, other: &Self) -> Self {
        Extent1d::union(*self, *other)
    }
    #[inline]
    fn are_disjoint(&self, other: &Self, tol: f64) -> bool {
        // its own test is for a gap of more than `-tol`
        Extent1d::are_disjoint(self, other, -tol)
    }
}

impl Bounds for Extent2d {
    type Axis = Axis2;
    const AXES: &'static [Axis2] = &Axis2::ALL;
    #[inline]
    fn lo(&self, axis: Axis2) -> f64 {
        match axis {
            Axis2::X => self.x_min(),
            Axis2::Y => self.y_min(),
        }
    }
    #[inline]
    fn hi(&self, axis: Axis2) -> f64 {
        match axis {
            Axis2::X => self.x_max(),
            Axis2::Y => self.y_max(),
        }
    }
    #[inline]
    fn union(&self, other: &Self) -> Self {
        Extent2d::union(*self, *other)
    }
    #[inline]
    fn are_disjoint(&self, other: &Self, tol: f64) -> bool {
        Extent2d::are_disjoint(self, other, tol)
    }
}

impl Bounds for Extent3d {
    type Axis = Axis;
    const AXES: &'static [Axis] = &Axis::ALL;
    #[inline]
    fn lo(&self, axis: Axis) -> f64 {
        self.min_at(axis)
    }
    #[inline]
    fn hi(&self, axis: Axis) -> f64 {
        self.max_at(axis)
    }
    #[inline]
    fn union(&self, other: &Self) -> Self {
        Extent3d::union(*self, *other)
    }
    #[inline]
    fn are_disjoint(&self, other: &Self, tol: f64) -> bool {
        Extent3d::are_disjoint(self, other, tol)
    }
}

/// The most items in a leaf.
const LEAF: usize = 4;

/// The most axes a box may have (checked when a tree's build is compiled).
const DIMS: usize = 3;

#[derive(Debug, Clone, Copy)]
struct Node<B> {
    /// The union of the items' boxes.
    bounds: B,
    /// The items: `order[start..end]`, their boxes `boxes[start..end]`.
    start: usize,
    end: usize,
    /// The first of the two children, which are neighbours; zero (the root, no node's
    /// child) for a leaf.
    left: usize,
}

impl<B> Node<B> {
    /// The two children, or `None` for a leaf.
    #[inline]
    fn children(&self) -> Option<(usize, usize)> {
        (self.left != 0).then_some((self.left, self.left + 1))
    }
}

/// A static box tree over a slice of boxes. See the module documentation for the contract.
#[derive(Debug, Clone)]
pub struct BoxTree<B> {
    nodes: Vec<Node<B>>,
    /// The items by place: the placed items grouped by node, then the items with a NaN
    /// bound, ascending, which are tested one by one.
    order: Vec<usize>,
    /// The box of each place: `boxes[p]` is item `order[p]`'s.
    boxes: Vec<B>,
    /// The count of placed items.
    placed: usize,
    /// Each node's parent and each item's place and leaf, for [`BoxTree::refit`]; found on
    /// the first refit, so a tree that is never refitted does not hold them.
    links: Option<Links>,
}

/// No node: the root's parent, an unplaced item's leaf.
const NONE: usize = usize::MAX;

/// Where each node and item sits in a tree.
#[derive(Debug, Clone)]
struct Links {
    /// Each node's parent, [`NONE`] for the root.
    parent: Vec<usize>,
    /// Each item's place and leaf, [`NONE`] for an unplaced item's leaf.
    item: Vec<(usize, usize)>,
}

/// The union-find of [`BoxTree::groups`] and the nodes known to lie in one group.
struct Groups {
    /// Each item's parent; a root is its own, and the smaller of two roots is kept.
    parent: Vec<usize>,
    /// Each node: every item known to be in one group.
    one: Vec<bool>,
    /// The joins of two groups so far (at most one fewer than the items).
    joins: usize,
    /// Each node: the count of joins when it was last found not in one group, so it is not
    /// read again until a join.
    seen: Vec<usize>,
}

impl Groups {
    fn root(&mut self, x: usize) -> usize {
        scx_base::union_find::root(&mut self.parent, x)
    }

    fn join(&mut self, i: usize, j: usize) {
        let (ri, rj) = (self.root(i), self.root(j));
        if ri != rj {
            scx_base::union_find::join(&mut self.parent, ri, rj);
            self.joins += 1;
        }
    }
}

impl Links {
    fn of<B>(nodes: &[Node<B>], order: &[usize]) -> Self {
        let mut parent = vec![NONE; nodes.len()];
        let mut item = vec![(NONE, NONE); order.len()];
        for (p, &i) in order.iter().enumerate() {
            if let Some(at) = item.get_mut(i) {
                at.0 = p;
            }
        }
        for (k, n) in nodes.iter().enumerate() {
            if let Some((a, b)) = n.children() {
                for c in [a, b] {
                    if let Some(p) = parent.get_mut(c) {
                        *p = k;
                    }
                }
            } else {
                for &i in order.get(n.start..n.end).unwrap_or(&[]) {
                    if let Some(at) = item.get_mut(i) {
                        at.1 = k;
                    }
                }
            }
        }
        Self { parent, item }
    }
}

fn has_nan<B: Bounds>(b: &B) -> bool {
    B::AXES
        .iter()
        .any(|&a| b.lo(a).is_nan() || b.hi(a).is_nan())
}

/// Some bound of `b` is `-0.0`.
fn has_negative_zero<B: Bounds>(b: &B) -> bool {
    let negative_zero = |x: f64| x.to_bits() == (-0.0_f64).to_bits();
    B::AXES
        .iter()
        .any(|&a| negative_zero(b.lo(a)) || negative_zero(b.hi(a)))
}

/// The union of `boxes`, folded in their order, or `None` when there are none.
fn union_of<'a, B: Bounds + 'a>(mut boxes: impl Iterator<Item = &'a B>) -> Option<B> {
    let first = *boxes.next()?;
    Some(boxes.fold(first, |u, b| u.union(b)))
}

fn centre<B: Bounds>(b: &B, axis: B::Axis) -> f64 {
    0.5 * (b.lo(axis) + b.hi(axis))
}

/// An item to place: its box's centre, which the build splits by.
#[derive(Clone, Copy)]
struct Item {
    /// The centre on each axis of [`Bounds::AXES`], zero past them.
    centre: [f64; DIMS],
    index: usize,
}

impl Item {
    fn new<B: Bounds>(index: usize, b: &B) -> Self {
        const { assert!(B::AXES.len() <= DIMS) };
        let mut c = [0.0; DIMS];
        for (slot, &a) in c.iter_mut().zip(B::AXES) {
            *slot = centre(b, a);
        }
        Self { centre: c, index }
    }

    /// The split key on `axis`: the centre in the order of [`f64::total_cmp`], then the item
    /// index. The keys of distinct items differ, so their order is a strict total order.
    #[inline]
    fn key(&self, axis: usize) -> u128 {
        let bits = self.centre.get(axis).copied().unwrap_or(0.0).to_bits();
        // a negative value's bits are all flipped, another's only the sign
        let flip = ((bits as i64 >> 63) as u64) | (1 << 63);
        (u128::from(bits ^ flip) << 64) | self.index as u128
    }
}

/// The axis, of the first `dims`, on which the centres spread most (max minus min), the
/// first of the widest.
fn widest(items: &[Item], dims: usize) -> usize {
    let mut ends = [(f64::INFINITY, f64::NEG_INFINITY); DIMS];
    for item in items {
        for ((lo, hi), &c) in ends.iter_mut().zip(&item.centre) {
            // The ends `f64::min` and `max` give (a NaN value fails both tests, as they skip
            // it), but for the sign of a zero end, which cannot change a comparison of spreads.
            *lo = if c < *lo { c } else { *lo };
            *hi = if c > *hi { c } else { *hi };
        }
    }
    let mut axis = 0;
    let mut spread = f64::NEG_INFINITY;
    for (a, (lo, hi)) in ends.iter().enumerate().take(dims) {
        if hi - lo > spread {
            spread = hi - lo;
            axis = a;
        }
    }
    axis
}

/// Moves the items whose key on `axis` is below `pivot` in front of the others.
fn partition(items: &mut [Item], axis: usize, pivot: u128) {
    let mut low = 0;
    for p in 0..items.len() {
        let below = items.get(p).is_some_and(|t| t.key(axis) < pivot);
        // swapped either way, so the loop does not branch on the key
        items.swap(low, p);
        low += usize::from(below);
    }
}

/// A build in progress.
struct Build<'a, B> {
    /// The box of each item.
    boxes: &'a [B],
    /// Some box holds a `-0.0`, so a union's bits may depend on the order of its fold.
    negative_zero: bool,
    /// The placed items, a node's in its places but in no order there.
    items: Vec<Item>,
    /// The item of each place, set leaf by leaf.
    order: Vec<usize>,
    nodes: Vec<Node<B>>,
    /// A node's keys, reused.
    keys: Vec<u128>,
}

impl<B: Bounds> Build<'_, B> {
    /// Builds the subtree of node `k`, whose items stand in their places, and returns its
    /// box. `axis` is the one its parent split on, `None` for the root. (`None` is returned
    /// only for a range that holds no item, which no split makes. The depth is the
    /// logarithm of the count of items, as each split halves them.)
    fn subtree(&mut self, k: usize, axis: Option<usize>) -> Option<B> {
        let &Node { start, end, .. } = self.nodes.get(k)?;
        let bounds = if end - start <= LEAF {
            let items = self.order.get(start..end)?;
            union_of(items.iter().filter_map(|&i| self.boxes.get(i)))?
        } else {
            let (mid, split) = self.split(start, end)?;
            let left = self.nodes.len();
            for (start, end) in [(start, mid), (mid, end)] {
                self.nodes.push(Node {
                    // set by the child's own call
                    bounds: *self.boxes.first()?,
                    start,
                    end,
                    left: 0,
                });
            }
            self.nodes.get_mut(k)?.left = left;
            let low = self.subtree(left, Some(split))?;
            let high = self.subtree(left + 1, Some(split))?;
            let u = low.union(&high);
            if self.negative_zero && self.zero_tie(start, end, &u) {
                self.union_in_order(start, end, axis)?
            } else {
                u
            }
        };
        self.nodes.get_mut(k)?.bounds = bounds;
        Some(bounds)
    }

    /// Some bound of `u`, the union of the boxes of `start..end`, is a zero that an item
    /// holds with the other sign: the one case in which the union's bits depend on the order
    /// of the fold.
    fn zero_tie(&self, start: usize, end: usize, u: &B) -> bool {
        let differs = |x: f64, y: f64| x == 0.0 && y == 0.0 && x.to_bits() != y.to_bits();
        B::AXES.iter().any(|&a| {
            (u.lo(a) == 0.0 || u.hi(a) == 0.0)
                && self
                    .items
                    .get(start..end)
                    .unwrap_or(&[])
                    .iter()
                    .filter_map(|t| self.boxes.get(t.index))
                    .any(|b| differs(u.lo(a), b.lo(a)) || differs(u.hi(a), b.hi(a)))
        })
    }

    /// The union of the boxes of `start..end`, folded in the order of the items' keys on
    /// `axis`, or of their indices without one.
    fn union_in_order(&mut self, start: usize, end: usize, axis: Option<usize>) -> Option<B> {
        let items = self.items.get(start..end)?;
        self.keys.clear();
        self.keys.extend(
            items
                .iter()
                .map(|t| axis.map_or(t.index as u128, |a| t.key(a))),
        );
        self.keys.sort_unstable();
        // the low half of a key is the item's index
        let items = self.keys.iter().map(|&key| key as usize);
        union_of(items.filter_map(|i| self.boxes.get(i)))
    }

    /// Splits the more than [`LEAF`] items of `start..end` at the median of their keys on
    /// the axis where the centres spread most: moves the items of the lower half in front,
    /// and writes the items of a half that is a leaf to `order`, by their keys. Returns the
    /// first place of the upper half, and the axis. (Where both halves are leaves the items
    /// need not move, as no split reads them again.)
    fn split(&mut self, start: usize, end: usize) -> Option<(usize, usize)> {
        let items = self.items.get_mut(start..end)?;
        let half = items.len() / 2;
        let axis = widest(items, B::AXES.len());
        self.keys.clear();
        self.keys.extend(items.iter().map(|t| t.key(axis)));
        if items.len() > 2 * LEAF {
            let (_, &mut pivot, _) = self.keys.select_nth_unstable(half);
            partition(items, axis, pivot);
        } else {
            // both halves are leaves, so no split reads the items again
            self.keys.sort_unstable();
        }
        // The key is a strict total order, so selection puts the same keys in each half as a
        // full sort.
        let (low, high) = self.keys.split_at_mut(half);
        for (at, part) in [(start, low), (start + half, high)] {
            if part.len() <= LEAF {
                part.sort_unstable();
                for (slot, &key) in self.order.get_mut(at..)?.iter_mut().zip(&*part) {
                    // the low half of a key is the item's index
                    *slot = key as usize;
                }
            }
        }
        Some((start + half, axis))
    }
}

/// The working space of repeated [`BoxTree::overlapping_in`] queries: the walk's stack and
/// the answer, kept between queries. It holds no state a query reads: each query clears
/// it first, so any space gives the same answer.
#[derive(Debug, Clone, Default)]
pub struct Overlaps {
    stack: Vec<usize>,
    found: Vec<usize>,
}

impl Overlaps {
    /// An empty space; its buffers grow on the first queries.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            stack: Vec::new(),
            found: Vec::new(),
        }
    }
}

impl<B: Bounds> BoxTree<B> {
    /// The tree over `boxes`; item `i` is `boxes[i]`.
    #[must_use]
    pub fn new(boxes: &[B]) -> Self {
        let mut items = Vec::with_capacity(boxes.len());
        let mut order = Vec::with_capacity(boxes.len());
        let mut unplaced = Vec::new();
        let mut negative_zero = false;
        for (i, b) in boxes.iter().enumerate() {
            negative_zero |= has_negative_zero(b);
            if has_nan(b) {
                unplaced.push(i);
            } else {
                items.push(Item::new(i, b));
                order.push(i);
            }
        }
        let placed = items.len();
        let mut build = Build {
            boxes,
            negative_zero,
            // A node splits only above `LEAF` items, so every leaf but a lone item's holds
            // at least two: at most `n` nodes for `n` items.
            nodes: Vec::with_capacity(placed),
            keys: Vec::new(),
            items,
            order,
        };
        if let Some(&bounds) = boxes.first()
            && placed > 0
        {
            build.nodes.push(Node {
                bounds,
                start: 0,
                end: placed,
                left: 0,
            });
            build.subtree(0, None);
        }
        let Build {
            nodes, mut order, ..
        } = build;
        order.append(&mut unplaced);
        // Into one allocation of the known size, which a filtered `collect` does not know.
        let mut by_place = Vec::with_capacity(boxes.len());
        by_place.extend(order.iter().filter_map(|&i| boxes.get(i)));
        Self {
            nodes,
            boxes: by_place,
            order,
            placed,
            links: None,
        }
    }

    /// The number of items.
    #[must_use]
    pub fn len(&self) -> usize {
        self.boxes.len()
    }

    /// No items.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.boxes.is_empty()
    }

    /// The union of the boxes in the tree, if there are any. An item whose box had a NaN bound
    /// when the tree was built is not in the tree: its box is not in the union, also after a
    /// [`refit`](Self::refit).
    #[must_use]
    pub fn bounds(&self) -> Option<B> {
        self.nodes.first().map(|n| n.bounds)
    }

    /// Replaces item `item`'s box by `b`, keeping the tree's shape: its leaf's box and every
    /// ancestor's are taken again, so the contract holds for the new boxes (an answer is
    /// exact; only the work to find it depends on how far boxes moved from where the tree
    /// was built). It stops at the first ancestor whose box does not change, as no box above
    /// it can: at most O(depth) a refit, after one O(n) pass on the first.
    ///
    /// An item whose box had a NaN bound when the tree was built stays out of the tree: each
    /// query tests its new box on its own, and [`bounds`](Self::bounds) does not hold it.
    ///
    /// Returns `false`, changing nothing, when `item` is not an item or `b` has a NaN bound
    /// (which no extent holds; a union cannot hold it).
    #[must_use]
    pub fn refit(&mut self, item: usize, b: B) -> bool {
        if has_nan(&b) {
            return false;
        }
        if item >= self.boxes.len() {
            return false;
        }
        let links = self
            .links
            .get_or_insert_with(|| Links::of(&self.nodes, &self.order));
        let (place, mut k) = links.item.get(item).copied().unwrap_or((NONE, NONE));
        if let Some(slot) = self.boxes.get_mut(place) {
            *slot = b;
        }
        while let Some(n) = self.nodes.get(k) {
            let bounds = match n.children() {
                Some((a, c)) => match (self.nodes.get(a), self.nodes.get(c)) {
                    (Some(x), Some(y)) => Some(x.bounds.union(&y.bounds)),
                    _ => None,
                },
                None => union_of(self.boxes.get(n.start..n.end).unwrap_or(&[]).iter()),
            };
            if let (Some(bounds), Some(n)) = (bounds, self.nodes.get_mut(k)) {
                if B::AXES
                    .iter()
                    .all(|&a| n.bounds.lo(a) == bounds.lo(a) && n.bounds.hi(a) == bounds.hi(a))
                {
                    break;
                }
                n.bounds = bounds;
            }
            k = links.parent.get(k).copied().unwrap_or(NONE);
        }
        true
    }

    /// The items at the places `start..end`, each with its box.
    fn at(&self, start: usize, end: usize) -> impl Iterator<Item = (usize, &B)> + Clone {
        let items = self.order.get(start..end).unwrap_or(&[]);
        let boxes = self.boxes.get(start..end).unwrap_or(&[]);
        items.iter().copied().zip(boxes)
    }

    /// The items of node `n`, each with its box.
    fn items(&self, n: &Node<B>) -> impl Iterator<Item = (usize, &B)> + Clone {
        self.at(n.start, n.end)
    }

    /// The items with a NaN bound, each with its box.
    fn unplaced(&self) -> impl Iterator<Item = (usize, &B)> + Clone {
        self.at(self.placed, self.order.len())
    }

    /// The items whose box is not disjoint from `q` within `tol`, ascending.
    #[must_use]
    pub fn overlapping(&self, q: &B, tol: f64) -> Vec<usize> {
        let mut space = Overlaps::new();
        self.walk(q, tol, &mut space);
        space.found
    }

    /// [`overlapping`](Self::overlapping), its answer held in `space`, whose buffers are
    /// kept from one query to the next: a loop of queries allocates only when an answer or
    /// the walk outgrows every earlier one. The answer is the same as `overlapping`'s.
    pub fn overlapping_in<'s>(&self, q: &B, tol: f64, space: &'s mut Overlaps) -> &'s [usize] {
        self.walk(q, tol, space);
        &space.found
    }

    /// The query: `space.found` cleared and filled with the answer, ascending.
    fn walk(&self, q: &B, tol: f64, space: &mut Overlaps) {
        let Overlaps { stack, found } = space;
        found.clear();
        // the visit never breaks, so the walk reads every overlap
        match self.descend(q, tol, stack, |i, _| {
            found.push(i);
            ControlFlow::Continue(())
        }) {
            ControlFlow::Continue(()) | ControlFlow::Break(()) => {}
        }
        found.sort_unstable();
    }

    /// Calls `visit` with each item whose box is not disjoint from `q` within `tol`, and
    /// that box, until it breaks; returns its break. The items are
    /// [`overlapping`](Self::overlapping)'s, in an order that depends only on the boxes the
    /// tree was built over: for a question whose answer does not depend on the order, asked
    /// without collecting and sorting the items.
    pub fn visit<T>(
        &self,
        q: &B,
        tol: f64,
        space: &mut Overlaps,
        visit: impl FnMut(usize, &B) -> ControlFlow<T>,
    ) -> ControlFlow<T> {
        self.descend(q, tol, &mut space.stack, visit)
    }

    /// Visit candidates with a changing cut-off. Before entering each node or
    /// item, `keep` sees its bounds and the current state. Rejecting a node
    /// rejects all its items, so only reject when the box excludes every one.
    /// The second child is tested *after* visiting the first. `right_first`
    /// is only a traversal hint and need not be conservative.
    ///
    /// Either callback can break the walk. Unplaced items (NaN bounds) are
    /// always offered to `visit` at the end, without a call to `keep`.
    pub fn visit_pruned<S, T>(
        &self,
        state: &mut S,
        right_first: impl Fn(&B, &B) -> bool,
        mut keep: impl FnMut(&mut S, &B) -> ControlFlow<T, bool>,
        mut visit: impl FnMut(&mut S, usize) -> ControlFlow<T>,
    ) -> ControlFlow<T> {
        let mut stack = vec![0];
        while let Some(k) = stack.pop() {
            let Some(n) = self.nodes.get(k) else {
                continue;
            };
            if !keep(state, &n.bounds)? {
                continue;
            }
            if let Some((a, b)) = n.children() {
                let reverse = self
                    .nodes
                    .get(a)
                    .zip(self.nodes.get(b))
                    .is_some_and(|(l, r)| right_first(&l.bounds, &r.bounds));
                stack.extend(if reverse { [a, b] } else { [b, a] });
            } else {
                for (i, bounds) in self.items(n) {
                    if keep(state, bounds)? {
                        visit(state, i)?;
                    }
                }
            }
        }
        self.unplaced().try_for_each(|(i, _)| visit(state, i))
    }

    /// The one descent behind every query of a box.
    fn descend<T>(
        &self,
        q: &B,
        tol: f64,
        stack: &mut Vec<usize>,
        mut visit: impl FnMut(usize, &B) -> ControlFlow<T>,
    ) -> ControlFlow<T> {
        let mut offer = |(i, b): (usize, &B)| {
            if b.are_disjoint(q, tol) {
                ControlFlow::Continue(())
            } else {
                visit(i, b)
            }
        };
        let met = |k: usize| self.nodes.get(k).filter(|n| !n.bounds.are_disjoint(q, tol));
        stack.clear();
        let mut at = met(0);
        // `at` is a node whose box meets the query, the stack the second children still to
        // test: a first child is gone into without passing through it.
        while let Some(n) = at {
            at = if let Some((a, b)) = n.children() {
                let first = met(a);
                if first.is_some() {
                    stack.push(b);
                    first
                } else {
                    met(b)
                }
            } else {
                self.items(n).try_for_each(&mut offer)?;
                None
            };
            while at.is_none()
                && let Some(k) = stack.pop()
            {
                at = met(k);
            }
        }
        self.unplaced().try_for_each(offer)
    }

    /// The pairs `(i, j)` of an item of `self` and an item of `other` whose boxes are not
    /// disjoint within `tol` (`self`'s box tested against `other`'s), ascending.
    #[must_use]
    pub fn pairs(&self, other: &Self, tol: f64) -> Vec<(usize, usize)> {
        match self.pairs_until(other, tol, || Ok::<(), core::convert::Infallible>(())) {
            Ok(pairs) => pairs,
            Err(never) => match never {},
        }
    }

    /// [`pairs`](Self::pairs), given up where `go_on` fails: it is asked before each step of the
    /// join, which tests no more pairs than two leaves hold (or one box with all of the other
    /// tree's, where a bound of it is no number), and once for each pair found before it is kept, so a caller that counts
    /// its calls bounds the pairs held.
    ///
    /// # Errors
    ///
    /// What `go_on` fails with.
    pub fn pairs_until<E>(
        &self,
        other: &Self,
        tol: f64,
        mut go_on: impl FnMut() -> Result<(), E>,
    ) -> Result<Vec<(usize, usize)>, E> {
        let mut out = Vec::new();
        let mut stack: Vec<(usize, usize)> = if self.nodes.is_empty() || other.nodes.is_empty() {
            Vec::new()
        } else {
            vec![(0, 0)]
        };
        while let Some((ka, kb)) = stack.pop() {
            go_on()?;
            let (Some(na), Some(nb)) = (self.nodes.get(ka), other.nodes.get(kb)) else {
                continue;
            };
            if na.bounds.are_disjoint(&nb.bounds, tol) {
                continue;
            }
            let descend_self = match (na.children(), nb.children()) {
                (None, None) => {
                    for (i, a) in self.items(na) {
                        for (j, b) in other.items(nb) {
                            if !a.are_disjoint(b, tol) {
                                go_on()?;
                                out.push((i, j));
                            }
                        }
                    }
                    continue;
                }
                (Some(_), None) => true,
                (None, Some(_)) => false,
                // Descend the side with more items.
                (Some(_), Some(_)) => na.end - na.start >= nb.end - nb.start,
            };
            if descend_self {
                if let Some((a0, a1)) = na.children() {
                    stack.push((a1, kb));
                    stack.push((a0, kb));
                }
            } else if let Some((b0, b1)) = nb.children() {
                stack.push((ka, b1));
                stack.push((ka, b0));
            }
        }
        // Pairs with an unplaced item on either side, one by one.
        for (i, a) in self.unplaced() {
            go_on()?;
            for (j, b) in other.at(0, other.len()) {
                if !a.are_disjoint(b, tol) {
                    go_on()?;
                    out.push((i, j));
                }
            }
        }
        for (j, b) in other.unplaced() {
            go_on()?;
            for (i, a) in self.at(0, self.placed) {
                if !a.are_disjoint(b, tol) {
                    go_on()?;
                    out.push((i, j));
                }
            }
        }
        out.sort_unstable();
        Ok(out)
    }

    /// The pairs `i < j` of items whose boxes are not disjoint within `tol` (`boxes[i]`
    /// tested against `boxes[j]`), ascending.
    ///
    /// A self-join: each unordered pair is reached once. A node against itself goes to its
    /// children against themselves and to its two children against each other, whose items
    /// are distinct.
    #[must_use]
    pub fn self_pairs(&self, tol: f64) -> Vec<(usize, usize)> {
        match self.self_pairs_until(tol, || Ok::<(), core::convert::Infallible>(())) {
            Ok(pairs) => pairs,
            Err(never) => match never {},
        }
    }

    /// [`self_pairs`](Self::self_pairs), given up where `go_on` fails: it is asked before each
    /// step of the join, which finds no more pairs than two leaves hold, and once for each pair
    /// found, so a caller that counts its calls bounds the pairs held.
    ///
    /// # Errors
    ///
    /// What `go_on` fails with.
    pub fn self_pairs_until<E>(
        &self,
        tol: f64,
        go_on: impl FnMut() -> Result<(), E>,
    ) -> Result<Vec<(usize, usize)>, E> {
        self.listed(None, tol, go_on)
    }

    /// [`self_pairs_until`](Self::self_pairs_until)'s pairs of two items in different groups,
    /// `group[i]` being item `i`'s (an item past its end is in a group of its own).
    ///
    /// Two nodes whose items are all in one group are not descended, so a group whose boxes
    /// all meet (the chords of one curve seen edge on) costs no more steps than one whose
    /// boxes lie apart.
    ///
    /// # Errors
    ///
    /// What `go_on` fails with.
    pub fn self_pairs_across_until<E>(
        &self,
        group: &[usize],
        tol: f64,
        go_on: impl FnMut() -> Result<(), E>,
    ) -> Result<Vec<(usize, usize)>, E> {
        self.listed(Some(group), tol, go_on)
    }

    /// [`self_pairs_across_until`](Self::self_pairs_across_until)'s pairs, each given to `step`
    /// as it is found and none kept, until `step` breaks; returns its break. `step` is called
    /// with `None` before each step of the join. Between boxes the tree has placed, a step tests
    /// no more pairs than two leaves hold.
    ///
    /// Two parts are not bounded so. The items' groups are gone through once, in time linear in
    /// their number, before the first call of `step`. And an item whose box could not be placed
    /// (one with a bound that is not a number) is a step of its own, which tests it against
    /// every placed item and every unplaced one after it; a pair that is apart or in one group gives
    /// no call.
    ///
    /// The pairs come in an order that depends only on the boxes the tree was built over: for a
    /// question whose answer does not depend on the order, where the boxes may lie so close that
    /// a list of their pairs would not fit in memory.
    pub fn visit_self_pairs_across<T>(
        &self,
        group: &[usize],
        tol: f64,
        step: impl FnMut(Option<(usize, usize)>) -> ControlFlow<T>,
    ) -> ControlFlow<T> {
        self.self_join(Some(group), tol, step)
    }

    /// The self-join's pairs in a list, ascending.
    fn listed<E>(
        &self,
        group: Option<&[usize]>,
        tol: f64,
        mut go_on: impl FnMut() -> Result<(), E>,
    ) -> Result<Vec<(usize, usize)>, E> {
        let mut out = Vec::new();
        let ended = self.self_join(group, tol, |pair| match go_on() {
            Ok(()) => {
                out.extend(pair);
                ControlFlow::Continue(())
            }
            Err(why) => ControlFlow::Break(why),
        });
        if let ControlFlow::Break(why) = ended {
            return Err(why);
        }
        out.sort_unstable();
        Ok(out)
    }

    /// The group every item of each node is in, or `None` where they are in several.
    fn node_groups(&self, group: &[usize]) -> Vec<Option<usize>> {
        let mut one = vec![None; self.nodes.len()];
        // a node's children come after it, so their groups are known first
        for (k, n) in self.nodes.iter().enumerate().rev() {
            let g = if let Some((a, b)) = n.children() {
                let of = |c: usize| one.get(c).copied().flatten();
                of(a).filter(|&g| of(b) == Some(g))
            } else {
                let mut items = self.items(n).map(|(i, _)| group.get(i).copied());
                items
                    .next()
                    .flatten()
                    .filter(|&g| items.all(|x| x == Some(g)))
            };
            if let Some(slot) = one.get_mut(k) {
                *slot = g;
            }
        }
        one
    }

    /// The one self-join behind [`self_pairs_until`](Self::self_pairs_until),
    /// [`self_pairs_across_until`](Self::self_pairs_across_until) and
    /// [`visit_self_pairs_across`](Self::visit_self_pairs_across), of which the last two give the
    /// groups: `step` with `None` before each step, and with each pair found.
    fn self_join<T>(
        &self,
        group: Option<&[usize]>,
        tol: f64,
        mut step: impl FnMut(Option<(usize, usize)>) -> ControlFlow<T>,
    ) -> ControlFlow<T> {
        let nodes_in = group.map(|g| self.node_groups(g));
        let together = |ka: usize, kb: usize| {
            nodes_in.as_ref().is_some_and(|one| {
                let of = |k: usize| one.get(k).copied().flatten();
                of(ka).is_some_and(|g| of(kb) == Some(g))
            })
        };
        // `(k, k)` is node `k` against itself; `(ka, kb)` with `ka != kb`, two disjoint sets.
        let mut stack: Vec<(usize, usize)> = if self.nodes.is_empty() {
            Vec::new()
        } else {
            vec![(0, 0)]
        };
        while let Some((ka, kb)) = stack.pop() {
            step(None)?;
            if together(ka, kb) {
                continue;
            }
            let (Some(na), Some(nb)) = (self.nodes.get(ka), self.nodes.get(kb)) else {
                continue;
            };
            if ka == kb {
                // Both items of a pair lie in the node's box, so a box disjoint from itself
                // holds no pair.
                if na.bounds.are_disjoint(&na.bounds, tol) {
                    continue;
                }
                if let Some((a, b)) = na.children() {
                    stack.push((a, b));
                    stack.push((b, b));
                    stack.push((a, a));
                } else {
                    let mut items = self.items(na);
                    while let Some(x) = items.next() {
                        for y in items.clone() {
                            offer_self_pair(x, y, group, tol, &mut step)?;
                        }
                    }
                }
                continue;
            }
            // A pair is tested lower index first, and that item may be on either side, so
            // the nodes are skipped only when disjoint in both orders.
            if na.bounds.are_disjoint(&nb.bounds, tol) && nb.bounds.are_disjoint(&na.bounds, tol) {
                continue;
            }
            let descend_a = match (na.children(), nb.children()) {
                (None, None) => {
                    for x in self.items(na) {
                        for y in self.items(nb) {
                            offer_self_pair(x, y, group, tol, &mut step)?;
                        }
                    }
                    continue;
                }
                (Some(_), None) => true,
                (None, Some(_)) => false,
                // Descend the side with more items.
                (Some(_), Some(_)) => na.end - na.start >= nb.end - nb.start,
            };
            if descend_a {
                if let Some((a0, a1)) = na.children() {
                    stack.push((a1, kb));
                    stack.push((a0, kb));
                }
            } else if let Some((b0, b1)) = nb.children() {
                stack.push((ka, b1));
                stack.push((ka, b0));
            }
        }
        // Pairs with an unplaced item, one by one.
        let mut unplaced = self.unplaced();
        while let Some(x) = unplaced.next() {
            step(None)?;
            for y in self.at(0, self.placed).chain(unplaced.clone()) {
                offer_self_pair(x, y, group, tol, &mut step)?;
            }
        }
        ControlFlow::Continue(())
    }

    /// The groups of items joined by chains of the pairs [`BoxTree::self_pairs`] reports
    /// (two items whose boxes are not disjoint within `tol` are in one group, and so on through
    /// every chain of such pairs), each ascending, the groups in the order of their first
    /// members: the connected parts of the self-join, the same groups as a union over every
    /// pair of [`BoxTree::self_pairs`].
    ///
    /// The pairs are not listed. The self-join runs as in [`BoxTree::self_pairs`], each pair
    /// found joining its two groups at once, and a pair of nodes whose items are all in one
    /// group already is not descended, since no pair under it can join anything. So the memory
    /// is linear in the items, and a cluster of `n` boxes that all meet (`n (n - 1) / 2`
    /// pairs) is joined in about `n log n` node visits: row PF2340, where 107,264 node
    /// squares of a trace near a vanishing end listed pairs past 6 GB.
    #[must_use]
    pub fn groups(&self, tol: f64) -> Vec<Vec<usize>> {
        let mut g = Groups {
            parent: (0..self.boxes.len()).collect(),
            one: vec![false; self.nodes.len()],
            joins: 0,
            seen: vec![usize::MAX; self.nodes.len()],
        };
        let mut stack: Vec<(usize, usize)> = if self.nodes.is_empty() {
            Vec::new()
        } else {
            vec![(0, 0)]
        };
        while let Some((ka, kb)) = stack.pop() {
            let (Some(na), Some(nb)) = (self.nodes.get(ka), self.nodes.get(kb)) else {
                continue;
            };
            if na.bounds.are_disjoint(&nb.bounds, tol) && nb.bounds.are_disjoint(&na.bounds, tol) {
                continue;
            }
            // Every item of both nodes in one group: nothing under the pair can join more.
            if self.joined(ka, &mut g)
                && self.joined(kb, &mut g)
                && g.root(self.first(na)) == g.root(self.first(nb))
            {
                continue;
            }
            if ka == kb {
                if let Some((a, b)) = na.children() {
                    stack.push((a, b));
                    stack.push((b, b));
                    stack.push((a, a));
                } else {
                    let mut items = self.items(na);
                    while let Some(x) = items.next() {
                        for y in items.clone() {
                            join_if_met(&mut g, x, y, tol);
                        }
                    }
                }
                continue;
            }
            let descend_a = match (na.children(), nb.children()) {
                (None, None) => {
                    for x in self.items(na) {
                        for y in self.items(nb) {
                            join_if_met(&mut g, x, y, tol);
                        }
                    }
                    continue;
                }
                (Some(_), None) => true,
                (None, Some(_)) => false,
                (Some(_), Some(_)) => na.end - na.start >= nb.end - nb.start,
            };
            if descend_a {
                if let Some((a0, a1)) = na.children() {
                    stack.push((a1, kb));
                    stack.push((a0, kb));
                }
            } else if let Some((b0, b1)) = nb.children() {
                stack.push((ka, b1));
                stack.push((ka, b0));
            }
        }
        // Pairs with an unplaced item, one by one.
        let mut unplaced = self.unplaced();
        while let Some(x) = unplaced.next() {
            for y in self.at(0, self.placed).chain(unplaced.clone()) {
                join_if_met(&mut g, x, y, tol);
            }
        }
        // A union keeps the smaller root, so each group's root is its first member.
        let mut out: Vec<Vec<usize>> = Vec::new();
        let mut at = vec![usize::MAX; self.boxes.len()];
        for k in 0..self.boxes.len() {
            let r = g.root(k);
            match at.get(r).copied() {
                Some(slot) if slot != usize::MAX => {
                    if let Some(group) = out.get_mut(slot) {
                        group.push(k);
                    }
                }
                _ => {
                    if let Some(slot) = at.get_mut(r) {
                        *slot = out.len();
                    }
                    out.push(vec![k]);
                }
            }
        }
        out
    }

    /// A node's first item (a placed node holds at least one).
    fn first(&self, n: &Node<B>) -> usize {
        self.order.get(n.start).copied().unwrap_or(NONE)
    }

    /// Whether every item of node `k` is in one group, read from the leaves up and kept
    /// once true (groups only ever join): a child known joined is not read again, and a
    /// node found not joined is not read again until two groups join.
    fn joined(&self, k: usize, g: &mut Groups) -> bool {
        if g.one.get(k).copied().unwrap_or(true) || g.seen.get(k) == Some(&g.joins) {
            return g.one.get(k).copied().unwrap_or(true);
        }
        let Some(n) = self.nodes.get(k) else {
            return true;
        };
        let one = if let Some((a, b)) = n.children() {
            self.joined(a, g)
                && self.joined(b, g)
                && self
                    .nodes
                    .get(a)
                    .zip(self.nodes.get(b))
                    .is_some_and(|(na, nb)| g.root(self.first(na)) == g.root(self.first(nb)))
        } else {
            let r = g.root(self.first(n));
            self.items(n).all(|(i, _)| g.root(i) == r)
        };
        if one {
            if let Some(slot) = g.one.get_mut(k) {
                *slot = true;
            }
        } else if let Some(slot) = g.seen.get_mut(k) {
            *slot = g.joins;
        }
        one
    }
}

/// Whether the boxes of two distinct items are not disjoint, the lower item's tested
/// against the higher's ([`BoxTree::self_pairs`]'s test); the pair `(lower, higher)` if so.
fn met<B: Bounds>(x: (usize, &B), y: (usize, &B), tol: f64) -> Option<(usize, usize)> {
    let ((i, a), (j, b)) = if x.0 < y.0 { (x, y) } else { (y, x) };
    (!a.are_disjoint(b, tol)).then_some((i, j))
}

/// Joins the groups of two distinct items if their boxes are not disjoint ([`met`]).
fn join_if_met<B: Bounds>(g: &mut Groups, x: (usize, &B), y: (usize, &B), tol: f64) {
    if let Some((i, j)) = met(x, y, tol) {
        g.join(i, j);
    }
}

/// Gives `step` the pair of two distinct items if their boxes are not disjoint ([`met`]) and
/// `group` does not hold both in one.
fn offer_self_pair<B: Bounds, T>(
    x: (usize, &B),
    y: (usize, &B),
    group: Option<&[usize]>,
    tol: f64,
    step: &mut impl FnMut(Option<(usize, usize)>) -> ControlFlow<T>,
) -> ControlFlow<T> {
    if let Some(g) = group
        && let (Some(a), Some(b)) = (g.get(x.0), g.get(y.0))
        && a == b
    {
        return ControlFlow::Continue(());
    }
    if let Some(pair) = met(x, y, tol) {
        step(Some(pair))?;
    }
    ControlFlow::Continue(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};

    #[test]
    fn pruning_rechecks_the_second_child_and_propagates_breaks() {
        let boxes: Vec<_> = (0..16)
            .map(|i| Extent3d::from_point(Point3::new(f64::from(i), 0., 0.)).unwrap())
            .collect();
        let tree = BoxTree::new(&boxes);
        let mut seen = Vec::new();
        let walked: ControlFlow<()> = tree.visit_pruned(
            &mut seen,
            |a, b| a.max().x < b.max().x,
            |seen, _| ControlFlow::Continue(seen.is_empty()),
            |seen, i| {
                seen.push(i);
                ControlFlow::Continue(())
            },
        );
        assert!(walked.is_continue());
        assert_eq!(seen.len(), 1);
        assert!(seen[0] >= 12);
        let stopped = tree.visit_pruned(
            &mut (),
            |_, _| false,
            |(), _| ControlFlow::Break(7),
            |(), _| ControlFlow::Break(0),
        );
        assert_eq!(stopped, ControlFlow::Break(7));
    }

    fn random_boxes(rng: &mut Rng, n: usize) -> Vec<Extent3d> {
        (0..n)
            .map(|_| {
                let c = Point3::new(
                    10.0 * rng.next_signed_unit(),
                    10.0 * rng.next_signed_unit(),
                    rng.next_signed_unit(),
                );
                let h = Vec3::new(rng.next_f64(), rng.next_f64(), 0.1 * rng.next_f64());
                Extent3d::spanning(c - h, c + h).unwrap()
            })
            .collect()
    }

    fn brute(boxes: &[Extent3d], q: &Extent3d, tol: f64) -> Vec<usize> {
        (0..boxes.len())
            .filter(|&i| !boxes[i].are_disjoint(q, tol))
            .collect()
    }

    fn brute_pairs(a: &[Extent3d], b: &[Extent3d], tol: f64) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                if !x.are_disjoint(y, tol) {
                    out.push((i, j));
                }
            }
        }
        out
    }

    /// The pairs as before the self-join: `pairs(self, self)`, keeping `i < j`.
    fn self_pairs_by_pairs<B: Bounds>(t: &BoxTree<B>, tol: f64) -> Vec<(usize, usize)> {
        let mut out = t.pairs(t, tol);
        out.retain(|&(i, j)| i < j);
        out
    }

    /// Every bound's bits.
    fn bits<B: Bounds>(b: &B) -> Vec<(u64, u64)> {
        B::AXES
            .iter()
            .map(|&a| (b.lo(a).to_bits(), b.hi(a).to_bits()))
            .collect()
    }

    /// The reference build: every node sorted by keys computed from the boxes, the spread
    /// taken by `f64::min` and `max`, every node's box folded over its items in that order.
    fn sorted_build<B: Bounds>(boxes: &[B]) -> BoxTree<B> {
        let (mut order, unplaced): (Vec<usize>, Vec<usize>) =
            (0..boxes.len()).partition(|&i| !has_nan(&boxes[i]));
        let placed = order.len();
        let node = |order: &[usize], start: usize, end: usize| Node {
            bounds: union_of(order[start..end].iter().map(|&i| &boxes[i])).unwrap(),
            start,
            end,
            left: 0,
        };
        let mut nodes = Vec::new();
        let mut stack = Vec::new();
        if placed > 0 {
            nodes.push(node(&order, 0, placed));
            stack.push(0);
        }
        while let Some(k) = stack.pop() {
            let Node { start, end, .. } = nodes[k];
            if end - start <= LEAF {
                continue;
            }
            let items = &mut order[start..end];
            let mut axis = B::AXES[0];
            let mut spread = f64::NEG_INFINITY;
            for &a in B::AXES {
                let (lo, hi) = items
                    .iter()
                    .map(|&i| centre(&boxes[i], a))
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                        (lo.min(c), hi.max(c))
                    });
                if hi - lo > spread {
                    spread = hi - lo;
                    axis = a;
                }
            }
            let key = |i: usize| centre(&boxes[i], axis);
            items.sort_unstable_by(|p, q| key(*p).total_cmp(&key(*q)).then(p.cmp(q)));
            let mid = start + (end - start) / 2;
            let left = nodes.len();
            nodes.push(node(&order, start, mid));
            nodes.push(node(&order, mid, end));
            nodes[k].left = left;
            stack.push(left + 1);
            stack.push(left);
        }
        order.extend(unplaced);
        BoxTree {
            nodes,
            boxes: order.iter().map(|&i| boxes[i]).collect(),
            order,
            placed,
            links: None,
        }
    }

    /// The tree built by selection is the one a full sort per node builds, field by field
    /// and bit for bit: the same nodes in the same order (ranges, children, boxes), the
    /// same item order (so the same leaves), the same unplaced items.
    fn assert_same_tree<B: Bounds>(boxes: &[B], what: &str) {
        let (a, b) = (BoxTree::new(boxes), sorted_build(boxes));
        assert_eq!(a.order, b.order, "{what}");
        assert_eq!(a.placed, b.placed, "{what}");
        assert_eq!(
            a.boxes.iter().map(bits).collect::<Vec<_>>(),
            b.boxes.iter().map(bits).collect::<Vec<_>>(),
            "{what}"
        );
        assert_eq!(a.nodes.len(), b.nodes.len(), "{what}");
        for (k, (x, y)) in a.nodes.iter().zip(&b.nodes).enumerate() {
            assert_eq!(
                (x.start, x.end, x.left),
                (y.start, y.end, y.left),
                "{what} node {k}"
            );
            assert_eq!(bits(&x.bounds), bits(&y.bounds), "{what} node {k}");
        }
    }

    /// The self-join gives the same pairs, in the same order, as `pairs(self, self)`.
    fn assert_same_self_pairs<B: Bounds>(boxes: &[B], what: &str) {
        let t = BoxTree::new(boxes);
        for tol in [0.0, 0.1, 0.5, -0.1, -0.0, 1e-300, f64::NAN] {
            assert_eq!(
                t.self_pairs(tol),
                self_pairs_by_pairs(&t, tol),
                "{what} tol {tol}"
            );
        }
    }

    /// Seeded box sets of every kind the build must order the same way: random; centres
    /// on a coarse grid (tied keys, different boxes); each box repeated (tied keys and
    /// equal boxes); all one box; bounds at `-0.0` and `+0.0` mixed (a union that could
    /// depend on the fold order); and decimal grid values that touch, where the two orders
    /// of a disjointness test can round differently.
    fn box_sets(seed: u64) -> Vec<(String, Vec<Extent3d>)> {
        let mut rng = Rng::new(seed);
        let mut out = Vec::new();
        for n in [0, 1, 4, 5, 8, 9, 10, 17, 64, 100, 257, 1000, 3000] {
            out.push((format!("random {n}"), random_boxes(&mut rng, n)));
            let grid: Vec<Extent3d> = (0..n)
                .map(|_| {
                    let mut g = || (4.0 * rng.next_f64()).floor();
                    let c = Point3::new(g(), g(), g());
                    let h = Vec3::new(rng.next_f64(), rng.next_f64(), rng.next_f64());
                    Extent3d::spanning(c - h, c + h).unwrap()
                })
                .collect();
            out.push((format!("tied {n}"), grid));
            let base = random_boxes(&mut rng, n / 3 + 1);
            let dup: Vec<Extent3d> = (0..n).map(|i| base[(i * 7) % base.len()]).collect();
            out.push((format!("repeated {n}"), dup));
            out.push((
                format!("one box {n}"),
                base.iter().take(1).cycle().take(n).copied().collect(),
            ));
            let zeros: Vec<Extent3d> = (0..n)
                .map(|i| {
                    let z = if (rng.next_u64() & 1) == 0 { 0.0 } else { -0.0 };
                    let y = rng.next_signed_unit();
                    let (lo, hi) = if i % 2 == 0 {
                        (z, rng.next_f64())
                    } else {
                        (-rng.next_f64(), -z)
                    };
                    Extent3d::from_bounds(lo, y, z, hi, y + 1.0, -z).unwrap()
                })
                .collect();
            out.push((format!("signed zeros {n}"), zeros));
            let decimal: Vec<Extent3d> = (0..n)
                .map(|_| {
                    let mut d = || f64::from(u32::try_from(rng.next_u64() % 30).unwrap()) * 0.1;
                    let (x, y, z) = (d(), d(), d());
                    Extent3d::from_bounds(x, y, z, x + 0.3, y + 0.1, z + 0.7).unwrap()
                })
                .collect();
            out.push((format!("decimal {n}"), decimal));
        }
        out
    }

    #[test]
    fn selection_builds_the_full_sort_tree() {
        for seed in [1, 2, 3, Rng::DEFAULT_SEED] {
            for (what, boxes) in box_sets(seed) {
                assert_same_tree(&boxes, &what);
                let flat: Vec<Extent1d> = boxes
                    .iter()
                    .map(|b| Extent1d::spanning(b.min().x, b.max().x).unwrap())
                    .collect();
                assert_same_tree(&flat, &what);
                let rects: Vec<Extent2d> = boxes
                    .iter()
                    .map(|b| {
                        Extent2d::spanning(
                            Point2::new(b.min().x, b.min().y),
                            Point2::new(b.max().x, b.max().y),
                        )
                        .unwrap()
                    })
                    .collect();
                assert_same_tree(&rects, &what);
            }
        }
    }

    #[test]
    fn self_join_matches_pairs_with_itself() {
        for seed in [4, 5] {
            for (what, boxes) in box_sets(seed) {
                if boxes.len() > 300 {
                    continue;
                }
                assert_same_self_pairs(&boxes, &what);
                let flat: Vec<Extent1d> = boxes
                    .iter()
                    .map(|b| Extent1d::spanning(b.min().x, b.max().x).unwrap())
                    .collect();
                assert_same_self_pairs(&flat, &what);
            }
        }
    }

    /// The self-join asks before each pair it holds, and gives up where told to: 3,000 equal
    /// boxes have 4,498,500 pairs.
    #[test]
    fn a_self_join_is_given_up_when_told() {
        let one = Extent1d::new(0.0, 1.0).unwrap();
        for limit in [0, 1, 100] {
            let mut asked = 0;
            let go_on = || {
                asked += 1;
                if asked > limit { Err(asked) } else { Ok(()) }
            };
            let got = BoxTree::new(&vec![one; 3000]).self_pairs_until(0.0, go_on);
            assert_eq!(got, Err(limit + 1));
        }
        let mut asked = 0;
        let go_on = || {
            asked += 1;
            Ok::<(), ()>(())
        };
        let pairs = BoxTree::new(&[one; 40]).self_pairs_until(0.0, go_on);
        assert_eq!(pairs.unwrap().len(), 780);
        assert!(asked >= 780, "{asked}");
    }

    /// The join of two trees gives up the same way: 3,000 equal boxes against as many have
    /// 9,000,000 pairs, and 100 answers hold no more than 100 of them.
    #[test]
    fn a_join_of_two_trees_is_given_up_when_told() {
        let one = Extent1d::new(0.0, 1.0).unwrap();
        let many = BoxTree::new(&vec![one; 3000]);
        for limit in [0, 1, 100] {
            let mut asked = 0;
            let go_on = || {
                asked += 1;
                if asked > limit { Err(asked) } else { Ok(()) }
            };
            assert_eq!(many.pairs_until(&many, 0.0, go_on), Err(limit + 1));
        }
        let few = BoxTree::new(&[one; 40]);
        let mut asked = 0;
        let go_on = || {
            asked += 1;
            Ok::<(), ()>(())
        };
        let pairs = few.pairs_until(&few, 0.0, go_on).unwrap();
        assert_eq!(pairs, few.pairs(&few, 0.0));
        assert_eq!(pairs.len(), 1600);
        assert!(asked > 1600, "{asked}");
    }

    /// The pairs across groups are the self-join's pairs of two items in different groups,
    /// whatever the groups, and a group whose boxes all meet costs one step.
    #[test]
    fn pairs_across_groups_leave_out_each_groups_own() {
        let mut rng = Rng::new(7);
        let mut at = |n: f64| n * rng.next_f64();
        let boxes: Vec<_> = (0..400)
            .map(|_| {
                let p = Point3::new(at(20.0), at(20.0), at(3.0));
                Extent3d::hull([p, p + Vec3::new(at(2.0), at(2.0), at(2.0))]).unwrap()
            })
            .collect();
        let tree = BoxTree::new(&boxes);
        let never = || Ok::<(), core::convert::Infallible>(());
        for groups in [1, 2, 7, 400] {
            for blocks in [false, true] {
                let of: Vec<usize> = (0..400)
                    .map(|i| if blocks { i * groups / 400 } else { i % groups })
                    .collect();
                let want: Vec<_> = tree
                    .self_pairs(0.1)
                    .into_iter()
                    .filter(|&(i, j)| of.get(i) != of.get(j))
                    .collect();
                let got = tree.self_pairs_across_until(&of, 0.1, never).unwrap();
                assert_eq!(got, want, "{groups} {blocks}");
                let mut visited = Vec::new();
                let whole = tree.visit_self_pairs_across(&of, 0.1, |pair| {
                    visited.extend(pair);
                    ControlFlow::<()>::Continue(())
                });
                visited.sort_unstable();
                assert_eq!((whole, visited), (ControlFlow::Continue(()), want));
            }
        }
        let same = vec![Extent3d::from_point(Point3::ORIGIN).unwrap(); 500];
        let mut steps = 0;
        let none = BoxTree::new(&same).self_pairs_across_until(&[3; 500], 0.0, || {
            steps += 1;
            Ok::<(), core::convert::Infallible>(())
        });
        assert_eq!((none.unwrap(), steps), (Vec::new(), 1));
    }

    /// Boxes that all meet have 499,500 pairs. The visit ends at the first one it is told to end
    /// at, after no more steps than lead down to one leaf.
    #[test]
    fn a_visit_of_pairs_ends_before_the_others_are_looked_for() {
        let same = vec![Extent3d::from_point(Point3::ORIGIN).unwrap(); 1000];
        let own: Vec<usize> = (0..1000).collect();
        let mut steps = 0;
        let ended = BoxTree::new(&same).visit_self_pairs_across(&own, 0.0, |pair| {
            steps += 1;
            pair.map_or(ControlFlow::Continue(()), ControlFlow::Break)
        });
        assert!(matches!(ended, ControlFlow::Break((i, j)) if i < j));
        assert!(steps < 20, "{steps}");
    }

    /// The groups by a union over every pair `self_pairs` lists.
    fn groups_by_pairs<B: Bounds>(t: &BoxTree<B>, n: usize, tol: f64) -> Vec<Vec<usize>> {
        let mut g = Groups {
            parent: (0..n).collect(),
            one: Vec::new(),
            joins: 0,
            seen: Vec::new(),
        };
        for (i, j) in t.self_pairs(tol) {
            g.join(i, j);
        }
        let mut by_root = std::collections::BTreeMap::<usize, Vec<usize>>::new();
        for k in 0..n {
            by_root.entry(g.root(k)).or_default().push(k);
        }
        by_root.into_values().collect()
    }

    #[test]
    fn groups_match_a_union_over_the_pairs() {
        for seed in [6, 7] {
            for (what, boxes) in box_sets(seed) {
                if boxes.len() > 300 {
                    continue;
                }
                for tol in [0.0, 0.05, 0.5] {
                    let t = BoxTree::new(&boxes);
                    assert_eq!(
                        t.groups(tol),
                        groups_by_pairs(&t, boxes.len(), tol),
                        "{what} tol {tol}"
                    );
                }
                let mut nan = boxes.clone();
                if let Some(b) = nan.get_mut(0) {
                    *b = Extent3d::from_bounds(f64::NAN, 0.0, 0.0, 1.0, 1.0, 1.0).unwrap_or(*b);
                }
                let t = BoxTree::new(&nan);
                assert_eq!(
                    t.groups(0.0),
                    groups_by_pairs(&t, nan.len(), 0.0),
                    "{what} nan"
                );
            }
        }
    }

    /// A cluster whose boxes all meet: the pairs are quadratic, the groups are not.
    #[test]
    fn groups_of_a_dense_cluster_without_listing_its_pairs() {
        let n = 20_000;
        let boxes: Vec<Extent3d> = (0..n)
            .map(|i| {
                let x = f64::from(u32::try_from(i).unwrap()) * 1e-6;
                Extent3d::from_bounds(x, 0.0, 0.0, x + 1.0, 1.0, 1.0).unwrap()
            })
            .collect();
        assert_eq!(
            BoxTree::new(&boxes).groups(0.0),
            vec![(0..n).collect::<Vec<_>>()]
        );
        let apart: Vec<Extent3d> = (0..n)
            .map(|i| {
                let x = f64::from(u32::try_from(i).unwrap()) * 3.0;
                Extent3d::from_bounds(x, 0.0, 0.0, x + 1.0, 1.0, 1.0).unwrap()
            })
            .collect();
        assert_eq!(BoxTree::new(&apart).groups(0.0).len(), n);
    }

    /// Many small groups over a large set (100,000 boxes, about 3,900 groups; 40 ms against
    /// 42 ms for the union over the listed pairs, measured 12-08).
    #[test]
    fn groups_of_many_chains() {
        let mut rng = Rng::new(9);
        let n = 100_000;
        let boxes: Vec<Extent3d> = (0..n)
            .map(|_| {
                let c = Point3::new(
                    rng.next_f64() * 100.0,
                    rng.next_f64() * 100.0,
                    rng.next_f64(),
                );
                let h = Vec3::new(0.2, 0.2, 0.2);
                Extent3d::spanning(c - h, c + h).unwrap()
            })
            .collect();
        let t = BoxTree::new(&boxes);
        let groups = t.groups(0.0);
        assert!(groups.len() > 1000 && groups.len() < n);
        assert_eq!(groups, groups_by_pairs(&t, n, 0.0));
    }

    #[test]
    fn queries_match_brute_force() {
        let mut rng = Rng::new(Rng::DEFAULT_SEED);
        // One space for every query of every tree: what one query leaves in it cannot
        // change the next one's answer.
        let mut space = Overlaps::new();
        for n in [0, 1, 3, 4, 5, 17, 200] {
            let mut boxes = random_boxes(&mut rng, n);
            if n > 3 {
                // A point, and boxes at the far ends of the finite range (a box cannot hold
                // NaN or an infinite end).
                boxes[1] = Extent3d::from_point(Point3::new(0.0, 0.0, 0.0)).unwrap();
                boxes[2] = Extent3d::from_bounds(f64::MAX, 0.0, 0.0, f64::MAX, 1.0, 1.0).unwrap();
                boxes[3] = Extent3d::from_bounds(f64::MIN, -1.0, -1.0, f64::MAX, 1.0, 1.0).unwrap();
            }
            let tree = BoxTree::new(&boxes);
            assert_eq!(tree.len(), n);
            let queries = random_boxes(&mut rng, 50);
            for tol in [0.0, 0.5, -0.1, f64::NAN] {
                for q in &queries {
                    let want = brute(&boxes, q, tol);
                    assert_eq!(tree.overlapping(q, tol), want, "n {n} tol {tol}");
                    assert_eq!(
                        tree.overlapping_in(q, tol, &mut space),
                        want.as_slice(),
                        "n {n} tol {tol}"
                    );
                }
                let other = random_boxes(&mut rng, n / 2 + 1);
                let ot = BoxTree::new(&other);
                assert_eq!(tree.pairs(&ot, tol), brute_pairs(&boxes, &other, tol));
                assert_eq!(ot.pairs(&tree, tol), brute_pairs(&other, &boxes, tol));
                let selfp: Vec<_> = brute_pairs(&boxes, &boxes, tol)
                    .into_iter()
                    .filter(|&(i, j)| i < j)
                    .collect();
                assert_eq!(tree.self_pairs(tol), selfp);
            }
        }
    }

    #[test]
    fn refitted_queries_match_brute_force() {
        let mut rng = Rng::new(Rng::DEFAULT_SEED);
        let mut space = Overlaps::new();
        for n in [1, 4, 5, 17, 200] {
            let mut boxes = random_boxes(&mut rng, n);
            let mut tree = BoxTree::new(&boxes);
            let queries = random_boxes(&mut rng, 30);
            for round in 0..4 {
                // Move a third of the boxes anywhere: some grow, some shrink, some jump.
                let moved = random_boxes(&mut rng, n);
                for (i, b) in moved.into_iter().enumerate() {
                    if (i + round) % 3 == 0 {
                        boxes[i] = b;
                        assert!(tree.refit(i, b));
                    }
                }
                for q in &queries {
                    let want = brute(&boxes, q, 0.0);
                    assert_eq!(tree.overlapping_in(q, 0.0, &mut space), want.as_slice());
                    let mut seen = Vec::new();
                    let end: ControlFlow<()> = tree.visit(q, 0.0, &mut space, |i, b| {
                        assert_eq!(*b, boxes[i]);
                        seen.push(i);
                        ControlFlow::Continue(())
                    });
                    assert_eq!(end, ControlFlow::Continue(()));
                    // A break ends the visit at the item it was given for.
                    let mut calls = 0;
                    let first = tree.visit(q, 0.0, &mut space, |i, _| {
                        calls += 1;
                        ControlFlow::Break(i)
                    });
                    assert_eq!(first.break_value(), seen.first().copied());
                    assert_eq!(calls, seen.len().min(1));
                    seen.sort_unstable();
                    assert_eq!(seen, want);
                }
                // Every node's box is the union of its items', so none is left too large or
                // too small by a refit that stopped early.
                for node in &tree.nodes {
                    let union = union_of(tree.items(node).map(|(_, b)| b)).unwrap();
                    assert_eq!(node.bounds, union, "n {n} round {round}");
                }
                let selfp: Vec<_> = brute_pairs(&boxes, &boxes, 0.0)
                    .into_iter()
                    .filter(|&(i, j)| i < j)
                    .collect();
                assert_eq!(tree.self_pairs(0.0), selfp, "n {n} round {round}");
            }
            assert!(!tree.refit(n, boxes[0]));
        }
    }

    #[test]
    fn other_dimensions() {
        let ivls: Vec<Extent1d> = (0..20)
            .map(|i| Extent1d::spanning(f64::from(i), f64::from(i) + 1.5).unwrap())
            .collect();
        let t = BoxTree::new(&ivls);
        assert_eq!(
            t.overlapping(&Extent1d::spanning(4.2, 4.3).unwrap(), 0.0),
            vec![3, 4]
        );
        let rects: Vec<Extent2d> = (0..20)
            .map(|i| {
                let x = f64::from(i);
                Extent2d::spanning(Point2::new(x, -x), Point2::new(x + 1.0, -x + 1.0)).unwrap()
            })
            .collect();
        let t = BoxTree::new(&rects);
        assert_eq!(
            t.overlapping(
                &Extent2d::spanning(Point2::new(5.5, -4.5), Point2::new(5.6, -4.4)).unwrap(),
                0.0
            ),
            vec![5]
        );
        assert_eq!(t.self_pairs(0.0).len(), 19);
    }

    #[test]
    fn the_answer_does_not_depend_on_the_input_order() {
        let mut rng = Rng::new(7);
        let boxes = random_boxes(&mut rng, 300);
        let mut rev = boxes.clone();
        rev.reverse();
        let n = boxes.len();
        let (a, b) = (BoxTree::new(&boxes), BoxTree::new(&rev));
        let mut from_rev: Vec<(usize, usize)> = b
            .self_pairs(0.0)
            .into_iter()
            .map(|(i, j)| (n - 1 - j, n - 1 - i))
            .collect();
        from_rev.sort_unstable();
        assert_eq!(a.self_pairs(0.0), from_rev);
        assert_eq!(a.bounds().map(|e| e.min()), b.bounds().map(|e| e.min()));
    }
}
