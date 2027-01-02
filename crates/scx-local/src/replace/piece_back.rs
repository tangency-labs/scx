// Written for solidcorex. Apache-2.0.
//! A piece of an edge that turned round without the rest of it (row PF13947, #4667).
//!
//! An edge may be split at a vertex where nothing else ends. Such a vertex has no faces to hold it:
//! it goes along with the edge. Where a move takes the edge's own end past it, the piece between
//! the two comes out with its ends in the other order. Written the other way round
//! ([`Work::inverts`]) it runs back over the piece beside it, a spike in both faces' outlines.
//! No check of the crossings sees that: the two pieces share the vertex, and touch from there on.
//! The edge has lost the vertex, not its run, which a replacement does not write.

use std::collections::BTreeMap;

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;

use super::{GapCause, Work, absent, gap, shared_corner};
use crate::LocalError;

impl Work<'_, '_> {
    /// Refuses an edge written the other way round where the edge it runs on in, past a vertex
    /// that only these two end at, keeps its way (module docs). A whole edge that turns, all its
    /// pieces with it, stays.
    ///
    /// # Errors
    ///
    /// [`GapCause::EdgeVanishes`] naming the piece; the stop and the spent budget.
    pub(super) fn turned_with_the_rest(
        &mut self,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<(), LocalError> {
        let body = self.body;
        for &e in &self.inverted_edges {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for v in edge.ends() {
                shared_corner::pay(self.budget, self.stop)?;
                let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
                let mut star = vertex.edges().map(scx_brep::Edge::id);
                let (Some(a), Some(b), None) = (star.next(), star.next(), star.next()) else {
                    continue;
                };
                let beside = if a == e { b } else { a };
                if edges.contains_key(&beside) && !self.inverted_edges.contains(&beside) {
                    let faces = edge.fins().map(|fin| fin.face).collect();
                    return Err(gap(faces, GapCause::EdgeVanishes { edge: e }).into());
                }
            }
        }
        Ok(())
    }
}
