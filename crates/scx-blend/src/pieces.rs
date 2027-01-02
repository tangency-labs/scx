// Written for solidcorex. Apache-2.0.
//! The edges one link of a chain runs over, in the order it runs over them (row `PF7118`).
//!
//! A support's own seam can end inside a blended edge and part it in two. The parts are one
//! edge of the shape, so the link, its run and its face are over both. Every reader therefore
//! says which question it asks: whether an edge is one the link runs over
//! ([`EdgePieces::covers`]), whether two links are over the same edges ([`EdgePieces::same`]) or
//! share one ([`EdgePieces::meets`]), what to call the link in a refusal ([`EdgePieces::lead`]), or the edge
//! that ends at a vertex ([`EdgePieces::at_vertex`]). A reader that knows one edge alone asks
//! for it by [`EdgePieces::single`] and is told of a pair.
//!
//! [`crate::Chain::over_the_edge`] says which chains hold a pair.

use core::convert::Infallible;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};

/// The edges a link runs over, first to last: never none, and none twice.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct EdgePieces {
    lead: EdgeId,
    rest: Vec<EdgeId>,
}

impl From<EdgeId> for EdgePieces {
    fn from(lead: EdgeId) -> Self {
        Self {
            lead,
            rest: Vec::new(),
        }
    }
}

impl EdgePieces {
    /// Two edges a seam parted, in the order given ([`crate::link_edge::JoinedEdge`]).
    pub(crate) fn pair([lead, next]: [EdgeId; 2]) -> Self {
        Self {
            lead,
            rest: vec![next],
        }
    }

    /// `edges`, one or more, in their order.
    #[cfg(test)]
    #[allow(clippy::indexing_slicing)]
    pub(crate) fn over(edges: &[EdgeId]) -> Self {
        Self {
            lead: edges[0],
            rest: edges[1..].to_vec(),
        }
    }

    /// The first edge: what refusals and records call the link. Not the edge to read a curve,
    /// an end or a use from ([`EdgePieces::single`], [`EdgePieces::at_vertex`]).
    #[must_use]
    pub const fn lead(&self) -> EdgeId {
        self.lead
    }

    /// Whether `edge` is one of them.
    #[must_use]
    pub fn covers(&self, edge: EdgeId) -> bool {
        self.iter().any(|e| e == edge)
    }

    /// Whether they are the edges of `other`, in the same order or the opposite one: a link, its
    /// run and its face name one stretch of the chain, whichever way each lists it.
    #[must_use]
    pub fn same(&self, other: &Self) -> bool {
        self == other || self.iter().eq(other.reversed())
    }

    /// Whether one of them is one of `other`'s: the two run over some of the same edge. The
    /// answer is the same from either side.
    #[must_use]
    pub fn meets(&self, other: &Self) -> bool {
        self.iter().any(|e| other.covers(e))
    }

    /// The edges, last to first.
    fn reversed(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.rest
            .iter()
            .rev()
            .copied()
            .chain(core::iter::once(self.lead))
    }

    /// How many edges they are, one at least.
    pub(crate) const fn count(&self) -> usize {
        1 + self.rest.len()
    }

    /// The edges, first to last.
    pub fn iter(&self) -> impl Iterator<Item = EdgeId> + '_ {
        core::iter::once(self.lead).chain(self.rest.iter().copied())
    }

    /// The two vertices the stretch ends at. Of one edge, its start and its end; of several, the
    /// first edge's vertex the second does not share, then the last one's that the edge before it
    /// does not. A vertex between two of them is no end. `None` where `body` lacks one of the edges
    /// or two that follow each other do not share exactly one vertex (a ring of two shares both).
    pub(crate) fn ends(&self, body: &Brep) -> Option<[VertexId; 2]> {
        match self.ends_looked(body, || Ok::<(), Infallible>(())) {
            Ok(ends) => ends,
            Err(never) => match never {},
        }
    }

    /// [`Self::ends`], `look` asked before each edge is read: it pays, or ends the walk.
    ///
    /// # Errors
    ///
    /// `look`'s.
    pub(crate) fn ends_looked<E>(
        &self,
        body: &Brep,
        mut look: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<[VertexId; 2]>, E> {
        look()?;
        let Some(mut at) = body.edge(self.lead).map(scx_brep::Edge::ends) else {
            return Ok(None);
        };
        let mut before = at;
        for (k, &e) in self.rest.iter().enumerate() {
            look()?;
            let Some([a, b]) = body.edge(e).map(scx_brep::Edge::ends) else {
                return Ok(None);
            };
            let far = match (before.contains(&a), before.contains(&b)) {
                (true, false) => b,
                (false, true) => a,
                _ => return Ok(None),
            };
            let joint = if far == b { a } else { b };
            let [s, t] = before;
            if s == t {
                return Ok(None);
            }
            if k == 0 {
                at = [if s == joint { t } else { s }, far];
            } else if at[1] == joint {
                at[1] = far;
            } else {
                // it leaves from the vertex the edge before it came in by
                return Ok(None);
            }
            before = [a, b];
        }
        Ok(Some(at))
    }

    /// The first edge, or the last: of one edge, that one.
    pub(crate) fn at_end(&self, last: bool) -> EdgeId {
        match self.rest.last() {
            Some(&e) if last => e,
            _ => self.lead,
        }
    }

    /// The one edge, where there is one.
    pub(crate) fn single(&self) -> Option<EdgeId> {
        self.rest.is_empty().then_some(self.lead)
    }

    /// The edge of them that ends at `v`, one of the two vertices the stretch ends at: the one
    /// whose curve, side edges and corner a reader at that end means. The first where `v` is no
    /// such end; of one edge, that one.
    pub(crate) fn at_vertex(&self, body: &Brep, v: VertexId) -> EdgeId {
        let last = !self.rest.is_empty() && self.ends(body).is_some_and(|[_, far]| far == v);
        self.at_end(last)
    }

    /// The faces beside them, each edge's in its fins' order: one face once per edge it borders.
    pub(crate) fn faces<'a>(&'a self, body: &'a Brep) -> impl Iterator<Item = FaceId> + 'a {
        self.iter()
            .filter_map(|e| body.edge(e))
            .flat_map(|e| e.fins().map(|f| f.face))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    #[test]
    fn a_link_covers_each_of_its_edges_and_is_named_by_the_first() {
        let [a, b, c, other] = [3, 1, 2, 7].map(EdgeId::from_raw);
        let one = EdgePieces::from(a);
        assert_eq!((one.lead(), one.single()), (a, Some(a)));
        assert!(one.covers(a) && !one.covers(b));

        let many = EdgePieces {
            lead: a,
            rest: vec![b, c],
        };
        assert_eq!(many.lead(), a);
        assert_eq!(many.iter().collect::<Vec<_>>(), [a, b, c]);
        assert!([a, b, c].iter().all(|e| many.covers(*e)) && !many.covers(other));
    }

    /// Along a block's edges, each way: the outer ends, never a vertex between two pieces. A
    /// ring, a branch and two edges apart have no two ends.
    #[test]
    fn the_ends_of_a_stretch_are_its_outer_ones() {
        let doc = scx_brep::Document::default();
        let one = scx_num::units::Length::from_mm(1.0);
        let body = scx_testkit::bodies::made::block(&scx_num::frame::Frame::WORLD, [one; 3], &doc)
            .unwrap()
            .body;
        let ends = |e: EdgeId| body.edge(e).unwrap().ends();
        let others = |v: VertexId, but: EdgeId| -> Vec<EdgeId> {
            let at = body.vertex(v).unwrap();
            at.edges()
                .map(scx_brep::Edge::id)
                .filter(|&e| e != but)
                .collect()
        };
        let over = |all: &[EdgeId]| EdgePieces {
            lead: all[0],
            rest: all[1..].to_vec(),
        };
        let far = |e: EdgeId, v: VertexId| ends(e).into_iter().find(|&w| w != v).unwrap();
        let b = body.edges().next().unwrap().id();
        let [v, w] = ends(b);
        assert_eq!(over(&[b]).ends(&body), Some([v, w]));
        let (a, c) = (others(v, b)[0], others(w, b)[0]);
        assert_eq!(over(&[a, b]).ends(&body), Some([far(a, v), w]));
        assert_eq!(over(&[b, a]).ends(&body), Some([w, far(a, v)]));
        assert_eq!(over(&[a, b, c]).ends(&body), Some([far(a, v), far(c, w)]));
        assert_eq!(over(&[c, b, a]).ends(&body), Some([far(c, w), far(a, v)]));
        // a branch: the third leaves from the vertex the first two share
        assert_eq!(over(&[a, b, others(v, b)[1]]).ends(&body), None);
        // apart, and one edge twice: both its ends are shared, as a ring's of two
        assert_eq!(over(&[a, c]).ends(&body), None);
        assert_eq!(over(&[b, b]).ends(&body), None);
    }

    #[test]
    fn two_links_are_compared_by_all_their_edges() {
        let over = |lead: u32, rest: &[u32]| EdgePieces {
            lead: EdgeId::from_raw(lead),
            rest: rest.iter().copied().map(EdgeId::from_raw).collect(),
        };
        let ab = over(1, &[2]);
        // the same stretch, listed from its other end; not the same with one edge fewer, or
        // with the same ends and another middle
        assert!(ab.same(&ab) && ab.same(&over(2, &[1])) && over(2, &[1]).same(&ab));
        assert!(!ab.same(&over(1, &[])) && !over(1, &[]).same(&ab));
        assert!(!over(1, &[2, 3]).same(&over(1, &[4, 3])));
        // sharing an edge that leads neither, or only one, reads the same from both sides
        for (x, y, shared) in [
            (over(1, &[2]), over(2, &[3]), true),
            (over(1, &[2]), over(3, &[2]), true),
            (over(1, &[]), over(1, &[]), true),
            (over(1, &[2]), over(3, &[4]), false),
        ] {
            assert_eq!((x.meets(&y), y.meets(&x)), (shared, shared), "{x:?} {y:?}");
        }
    }
}
