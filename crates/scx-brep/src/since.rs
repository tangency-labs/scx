// Written for solidcorex. Apache-2.0.
//! What differs between a finished body and a body it was edited from, record by record
//! ([`Brep::changed_since`], research 74 CF7).
//!
//! A scoped check (scx-check's `contract_since`) proves only what an edit could have broken,
//! so it needs every record whose content differs, whatever op wrote it. The draft's own
//! marks (`touched`) are gone after `finish`, cover one draft rather than a feature's
//! several, and a [`Draft::new`](crate::Draft::new) op has none; [`Changes`](crate::Changes)
//! is lineage for callers and leaves shells and regions out. So the records are compared
//! directly, as [`Brep::same_content`] compares them, id by id:
//!
//! - a face differs when it is new, or its surface, uses' geometry, sides or uses' edge ids
//!   differ; a face shared with the base (the same `Arc`) is the same at once;
//! - an edge differs when it is new, or its shape, accuracy, ends or fins differ;
//! - a vertex differs when it is new, or its point or accuracy differ;
//! - the shells and regions tables are compared whole, live record by live record (a slot
//!   an edit filled and freed again is not a difference).
//!
//! The cost is one pass over the records with a pointer test per shared face, and a word
//! compare per edge and vertex (their tables are copied whole on a write).

use std::collections::BTreeMap;

use crate::brep::Brep;
use crate::content::{same_edge, same_face, same_ids, same_surface, same_use, same_vertex};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeUse, FaceRecord};
use crate::table::{Id, Table};

/// The records of a body that are new or differ from a base's ([`Brep::changed_since`]),
/// each list in id order.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Since {
    /// The faces new or differing: surface, uses' geometry, sides or uses' edge ids.
    pub faces: Vec<FaceId>,
    /// The edges new or differing: shape, accuracy, ends or fins.
    pub edges: Vec<EdgeId>,
    /// The vertices new or differing: point or accuracy.
    pub vertices: Vec<VertexId>,
    /// Whether the shells' table is the same (the same ids, regions, wires and lone
    /// vertices).
    pub shells_same: bool,
    /// Whether the regions' table is the same (the same ids and solidity).
    pub regions_same: bool,
}

impl Since {
    /// Whether nothing differs.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.faces.is_empty()
            && self.edges.is_empty()
            && self.vertices.is_empty()
            && self.shells_same
            && self.regions_same
    }
}

/// The live ids of `now` that `base` lacks or holds a different record for.
fn differ<I: Id, T>(
    now: &Table<I, T>,
    base: &Table<I, T>,
    same: impl Fn(&T, &T) -> bool,
) -> Vec<I> {
    if now.ptr_eq(base) {
        return Vec::new();
    }
    now.iter()
        .filter(|&(id, r)| base.get(id).is_none_or(|b| !same(r, b)))
        .map(|(id, _)| id)
        .collect()
}

/// Whether two tables hold the same live ids with records `same` calls equal. Freed slots
/// are not compared: an edit that adds a record and removes it again (the Boolean adds a
/// shell and a region for each of its second operand's, then drops those the result does
/// not use) leaves a freed slot that no reader sees.
fn same_whole<I: Id, T>(a: &Table<I, T>, b: &Table<I, T>, same: impl Fn(&T, &T) -> bool) -> bool {
    a.ptr_eq(b)
        || (a.live() == b.live()
            && a.iter()
                .zip(b.iter())
                .all(|((i, x), (j, y))| i.slot() == j.slot() && same(x, y)))
}

impl Brep {
    /// The records of this body that are new or differ from `base`'s (module doc), or `None`
    /// when the two bodies have different resolutions (every box and allowance differs).
    /// Records `base` has and this body lacks are not listed: nothing checks a record that
    /// is gone.
    #[must_use]
    pub fn changed_since(&self, base: &Self) -> Option<Since> {
        if self.resolution().zone().mm().to_bits() != base.resolution().zone().mm().to_bits() {
            return None;
        }
        let (s, t) = (self.tables(), base.tables());
        let faces = differ(&s.faces, &t.faces, |x, y| {
            std::sync::Arc::ptr_eq(x, y) || (same_face(x, y) && same_ids(x, y))
        });
        let mut edges = differ(&s.edges, &t.edges, |x, y| {
            x.ends == y.ends && same_edge(x, y)
        });
        edges.extend(differ(&s.adjacency, &t.adjacency, |x, y| x.fins == y.fins));
        edges.sort_unstable();
        edges.dedup();
        let vertices = differ(&s.vertices, &t.vertices, same_vertex);
        Some(Since {
            faces,
            edges,
            vertices,
            shells_same: same_whole(&s.shells, &t.shells, |x, y| {
                x.region == y.region && x.wires == y.wires && x.lone_vertices == y.lone_vertices
            }),
            regions_same: same_whole(&s.regions, &t.regions, |x, y| x.solid == y.solid),
        })
    }
}

impl Brep {
    /// The edges of this body whose own geometry, read from the edge, differs from `base`'s,
    /// given `since` (this body's [`Brep::changed_since`] of `base`), in id order: an edge
    /// that differs ([`Since::edges`]: its shape, accuracy, ends or fins), an edge at a vertex
    /// that differs (its point or accuracy), and an edge with a use in a face that differs
    /// where the face's surface differs from `base`'s face of the same id, or the edge's uses
    /// in it (sense, pcurve or point, interval, recorded bound, in loop order) do. Every
    /// other edge has, bit for bit, the curve, accuracy, end points and accuracies, faces'
    /// surfaces and uses it had in `base`: a question asked of the edge alone (an edge
    /// against its ends and its faces) has `base`'s answer. A face that gained or lost a
    /// loop or another edge's use leaves its other edges out.
    #[must_use]
    pub fn edges_since(&self, base: &Self, since: &Since) -> Vec<EdgeId> {
        let mut edges = since.edges.clone();
        for &v in &since.vertices {
            if let Some(v) = self.vertex(v) {
                edges.extend(v.edges().map(crate::view::Edge::id));
            }
        }
        let (s, t) = (self.tables(), base.tables());
        for &f in &since.faces {
            let Some(now) = s.faces.get(f) else {
                continue;
            };
            match t.faces.get(f) {
                Some(was) if same_surface(&now.surface, &was.surface) => {
                    edges.extend(uses_differ(now, was));
                }
                _ => edges.extend(now.loops.iter().flat_map(|l| l.uses.iter().map(|u| u.edge))),
            }
        }
        edges.sort_unstable();
        edges.dedup();
        edges
    }
}

/// The edges whose uses in `now`, in loop order, differ from their uses in `was`, a face on
/// the same surface.
fn uses_differ(now: &FaceRecord, was: &FaceRecord) -> Vec<EdgeId> {
    fn by_edge(r: &FaceRecord) -> BTreeMap<EdgeId, Vec<&EdgeUse>> {
        let mut m: BTreeMap<EdgeId, Vec<&EdgeUse>> = BTreeMap::new();
        for u in r.loops.iter().flat_map(|l| &l.uses) {
            m.entry(u.edge).or_default().push(u);
        }
        m
    }
    let (n, w) = (by_edge(now), by_edge(was));
    n.into_iter()
        .filter(|(e, us)| {
            w.get(e).is_none_or(|vs| {
                vs.len() != us.len() || us.iter().zip(vs).any(|(a, b)| !same_use(a, b))
            })
        })
        .map(|(e, _)| e)
        .collect()
}
