// Written for solidcorex. Apache-2.0.
//! The build's edges and vertices with an index by id: a face's boundary is read edge by edge
//! and vertex by vertex, so a search of the lists for each would make reading the faces
//! quadratic in the body's edges. Every change goes through these types, so the index cannot
//! fall behind the list.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, VertexId};
use scx_num::vector3d::Point3;

use super::EdgeIn;

/// The edges read, in the order they were made, and each one's place by id. Ids are unique:
/// each is the draft's for a new edge.
#[derive(Default)]
pub(super) struct Edges {
    list: Vec<EdgeIn>,
    slot: BTreeMap<EdgeId, usize>,
}

impl core::ops::Deref for Edges {
    type Target = [EdgeIn];

    fn deref(&self) -> &[EdgeIn] {
        &self.list
    }
}

impl<'a> IntoIterator for &'a Edges {
    type Item = &'a EdgeIn;
    type IntoIter = core::slice::Iter<'a, EdgeIn>;

    fn into_iter(self) -> Self::IntoIter {
        self.list.iter()
    }
}

impl Edges {
    pub(super) fn push(&mut self, e: EdgeIn) {
        let had = self.slot.insert(e.id, self.list.len());
        debug_assert!(had.is_none(), "edge {} pushed twice", e.id);
        self.list.push(e);
    }

    /// The edge `id`.
    pub(super) fn by_id(&self, id: EdgeId) -> Option<&EdgeIn> {
        self.slot.get(&id).and_then(|&k| self.list.get(k))
    }

    /// The place of edge `id`.
    pub(super) fn slot_of(&self, id: EdgeId) -> Option<usize> {
        self.slot.get(&id).copied()
    }

    /// The edge `id`, to change anything but its id.
    pub(super) fn by_id_mut(&mut self, id: EdgeId) -> Option<&mut EdgeIn> {
        self.slot.get(&id).and_then(|&k| self.list.get_mut(k))
    }

    /// Puts `e` in place `k`, in place of the edge there.
    pub(super) fn set(&mut self, k: usize, e: EdgeIn) {
        if let Some(slot) = self.list.get_mut(k) {
            self.slot.remove(&slot.id);
            let had = self.slot.insert(e.id, k);
            debug_assert!(had.is_none(), "edge {} is in another place", e.id);
            *slot = e;
        }
    }

    /// Takes out the edge in place `k`; the later ones move down one.
    pub(super) fn remove(&mut self, k: usize) {
        if k >= self.list.len() {
            return;
        }
        let gone = self.list.remove(k);
        self.slot.remove(&gone.id);
        for i in self.slot.values_mut().filter(|i| **i > k) {
            *i -= 1;
        }
    }

    /// Keeps only the edges `keep` takes, in order; the index is read again from the list.
    pub(super) fn retain(&mut self, keep: impl FnMut(&EdgeIn) -> bool) {
        self.list.retain(keep);
        self.slot.clear();
        for (k, e) in self.list.iter().enumerate() {
            self.slot.insert(e.id, k);
        }
    }

    /// Every edge's two ends, to change.
    pub(super) fn ends_mut(&mut self) -> impl Iterator<Item = &mut [VertexId; 2]> {
        self.list.iter_mut().map(|e| &mut e.ends)
    }
}

/// The vertices read (the key they were read under, the vertex and its point), in the order
/// they were made, and each one's point by id. Ids are unique, as [`Edges`]'s are.
#[derive(Default)]
pub(super) struct Vertices {
    list: Vec<(u64, VertexId, Point3)>,
    point: BTreeMap<VertexId, Point3>,
}

impl core::ops::Deref for Vertices {
    type Target = [(u64, VertexId, Point3)];

    fn deref(&self) -> &[(u64, VertexId, Point3)] {
        &self.list
    }
}

impl Vertices {
    pub(super) fn push(&mut self, v: (u64, VertexId, Point3)) {
        let had = self.point.insert(v.1, v.2);
        debug_assert!(had.is_none(), "vertex {} pushed twice", v.1);
        self.list.push(v);
    }

    /// Where vertex `v` is.
    pub(super) fn point_of(&self, v: VertexId) -> Option<Point3> {
        self.point.get(&v).copied()
    }

    /// Puts each vertex that `to` names at its place there, in one pass over the vertices.
    pub(super) fn move_to(&mut self, to: &BTreeMap<VertexId, Point3>) {
        for x in &mut self.list {
            if let Some(&p) = to.get(&x.1) {
                x.2 = p;
                self.point.insert(x.1, p);
            }
        }
    }

    /// Keeps only the vertices `keep` takes, in order; the index is read again from the list.
    pub(super) fn retain(&mut self, keep: impl FnMut(&(u64, VertexId, Point3)) -> bool) {
        self.list.retain(keep);
        self.point.clear();
        for &(_, v, p) in &self.list {
            self.point.insert(v, p);
        }
    }

    /// Takes out vertex `v`.
    pub(super) fn remove(&mut self, v: VertexId) {
        self.list.retain(|x| x.1 != v);
        self.point.remove(&v);
    }
}
