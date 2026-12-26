// Written for solidcorex. Apache-2.0. Ported from solidcore at d917cbe37f,
// `mesh_reconstruction/mod.rs` (`remove_fins`).
// Changes: the pairs taken out are kept and named by their index in the soup, where the pin
// forgets them; the triangles are grouped by a counting sort, not a map.
//! Fins: two triangles on the same three vertices that run them opposite ways.
//!
//! Their signed areas and volumes cancel, so the pair bounds nothing: it is what is left of a
//! face two solids share, corner for corner, and it puts four triangles on each side it has in
//! common with them. A weld takes such pairs out ([`TriMesh::fins`](crate::TriMesh::fins)) and
//! then checks what is left as it checks any mesh. A triangle given twice the same way is not a
//! fin and stays, for that check to refuse.

use crate::mesh::{TriangleId, VertexId, sorted_by_vertex};

/// A triangle by its vertices in ascending order, then its index.
pub(crate) type Keyed = (u32, u32, u32, u32);

/// Which triangles of a soup go, and the fins among them.
#[derive(Default)]
pub(crate) struct Gone {
    /// For each triangle, whether it goes.
    pub(crate) gone: Vec<bool>,
    /// The fins, each its earlier triangle first.
    pub(crate) fins: Vec<[TriangleId; 2]>,
}

/// `triangles` sorted by their sets of vertices, then by index: a run of one set is every
/// triangle on those three vertices, the earliest first.
pub(crate) fn by_vertices(triangles: &[[VertexId; 3]]) -> Vec<Keyed> {
    let vertices = triangles
        .iter()
        .flatten()
        .map(|v| v.index() + 1)
        .max()
        .unwrap_or(0);
    let keyed = (0_u32..)
        .zip(triangles)
        .map(|(t, tri)| {
            let mut key = tri.map(|v| v.0);
            key.sort_unstable();
            let [a, b, c] = key;
            (a, b, c, t)
        })
        .collect();
    sorted_by_vertex(keyed, vertices, |k| k.0)
}

/// Whether two of [`by_vertices`]'s lie on the same three vertices.
pub(crate) fn same_vertices(x: &Keyed, y: &Keyed) -> bool {
    (x.0, x.1, x.2) == (y.0, y.1, y.2)
}

impl Gone {
    /// None of `n` triangles.
    pub(crate) fn none(n: usize) -> Self {
        Self {
            gone: vec![false; n],
            fins: Vec::new(),
        }
    }

    /// Takes out every pair of `set` (a run of one set of vertices) that runs opposite ways,
    /// the earliest each way first: what stays all runs one way.
    pub(crate) fn cancel(&mut self, triangles: &[[VertexId; 3]], set: &[Keyed]) {
        if set.len() < 2 {
            return;
        }
        // The vertices run in ascending cyclic order exactly when two of the three steps rise.
        let rises = |t: u32| {
            triangles.get(t as usize).is_some_and(|&[a, b, c]| {
                usize::from(a < b) + usize::from(b < c) + usize::from(c < a) == 2
            })
        };
        let one_way = set.iter().map(|k| k.3).filter(|&t| rises(t));
        let other_way = set.iter().map(|k| k.3).filter(|&t| !rises(t));
        for (a, b) in one_way.zip(other_way) {
            self.take(a);
            self.take(b);
            self.fins.push([TriangleId(a.min(b)), TriangleId(a.max(b))]);
        }
    }

    /// Takes triangle `t` out.
    pub(crate) fn take(&mut self, t: u32) {
        if let Some(slot) = self.gone.get_mut(t as usize) {
            *slot = true;
        }
    }

    /// Whether triangle `t` stays.
    pub(crate) fn stays(&self, t: usize) -> bool {
        !self.gone.get(t).copied().unwrap_or(true)
    }
}

/// The fins of `triangles`.
pub(crate) fn fins(triangles: &[[VertexId; 3]]) -> Gone {
    // perf: one counting sort of the triangles in every weld, fins or none.
    let mut gone = Gone::none(triangles.len());
    for set in by_vertices(triangles).chunk_by(same_vertices) {
        gone.cancel(triangles, set);
    }
    gone.fins.sort_unstable();
    gone
}
