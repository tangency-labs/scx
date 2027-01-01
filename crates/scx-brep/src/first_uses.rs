// Written for solidcorex. Apache-2.0.
//! The first use of an edge on a face and the first at a corner, found without a walk of the face
//! for each question.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::math::Point2;

use crate::id::{EdgeId, FaceId, VertexId};
use crate::view::Face;

/// The answers of [`Face::uv_on_edge`] and [`Face::uv_at_corner`] for the faces of one body, each
/// face walked once ([`FirstUses::read`]). The two of them walk the face's loops for each question:
/// asked at every edge or corner of a face of many edges, that is the square of their number.
#[derive(Debug, Default, Clone)]
pub struct FirstUses {
    faces: BTreeSet<FaceId>,
    /// The loop and the place in it of the face's first use of the edge.
    edges: BTreeMap<(FaceId, EdgeId), [usize; 2]>,
    /// That of the face's first use that leaves the vertex.
    corners: BTreeMap<(FaceId, VertexId), [usize; 2]>,
}

impl FirstUses {
    /// Reads `face`, unless it was read before. `pay` is asked once for each use looked at.
    ///
    /// # Errors
    ///
    /// Those of `pay`. The face then counts as not read, and nothing found on the way is told.
    pub fn read<E>(
        &mut self,
        face: Face<'_>,
        mut pay: impl FnMut() -> Result<(), E>,
    ) -> Result<(), E> {
        let f = face.id();
        if self.faces.contains(&f) {
            return Ok(());
        }
        let mut found = Vec::new();
        for u in face.uses() {
            pay()?;
            let at = [u.lp().index(), u.position()];
            found.push((u.edge().id(), u.start().id(), at));
        }
        for (e, v, at) in found {
            self.edges.entry((f, e)).or_insert(at);
            self.corners.entry((f, v)).or_insert(at);
        }
        self.faces.insert(f);
        Ok(())
    }

    /// [`Face::uv_on_edge`] of a face read before; `None` for one that was not.
    #[must_use]
    pub fn uv_on_edge(&self, face: Face<'_>, e: EdgeId, t: f64) -> Option<Point2> {
        let at = self.edges.get(&(face.id(), e))?;
        face.use_at(*at).map(|u| face.held(u.uv_at(t)))
    }

    /// [`Face::uv_at_corner`] of a face read before; `None` for one that was not.
    #[must_use]
    pub fn uv_at_corner(&self, face: Face<'_>, v: VertexId) -> Option<Point2> {
        let at = self.corners.get(&(face.id(), v))?;
        face.use_at(*at).map(|u| face.held(u.start_uv()))
    }
}
