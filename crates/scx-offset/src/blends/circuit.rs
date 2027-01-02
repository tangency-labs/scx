// Written for solidcorex. Apache-2.0.
//! Whether the pieces of one edge are a ring the blend's own chain runs round (issue 2830).

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};

use super::corner_turns::Stars;
use crate::error::OffsetError;

/// The most edges at a vertex a chain steps over: the two pieces and a seam.
const MOST_EDGES: usize = 3;

/// Whether a blend asked on the first of `edges` runs on over all the others and back to it, by the step the
/// blend's own chain takes over a seam's vertex ([`scx_blend::seam_continuation`]). Not where its chain ends at
/// one of their vertices, as on a leaning hole's mouth that a bar's seam crosses (issue 2828): there every
/// piece has to be asked.
///
/// **Cost.** A unit for each edge, each step, and each edge and use looked at where a step is taken, at most
/// [`MOST_EDGES`] and one more at a vertex. The edges at the body's vertices are paid whole before the first
/// ([`Stars`]).
///
/// # Errors
///
/// A stop or a spent budget, before what it was for is read: neither is an answer about the ring.
pub(super) fn runs_round(
    moved: &Brep,
    edges: &[EdgeId],
    stars: &mut Stars,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let mut pay = |n: usize| -> Result<(), OffsetError> {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(n as u64).map_err(|_| OffsetError::Exhausted)
    };
    let mut left = BTreeSet::new();
    for &e in edges {
        pay(1)?;
        left.insert(e);
    }
    let Some(first) = edges.first().and_then(|&e| moved.edge(e)) else {
        return Ok(false);
    };
    left.remove(&first.id());
    stars.read(moved, &mut pay)?;
    let (mut at, mut e) = (first.end().id(), first.id());
    loop {
        pay(1)?;
        if !narrow(moved, at, &mut pay)? {
            return Ok(false);
        }
        let Ok(Some(next)) = scx_blend::seam_continuation(moved, e, at) else {
            return Ok(false);
        };
        if next == first.id() {
            return Ok(left.is_empty());
        }
        // each is taken out once, so the walk ends
        let Some(on) = moved.edge(next).filter(|_| left.remove(&next)) else {
            return Ok(false);
        };
        let [a, b] = on.ends();
        (at, e) = (if a == at { b } else { a }, next);
    }
}

/// Whether no more than [`MOST_EDGES`] edges meet at `v`, each with two uses or fewer. A chain steps over no
/// other vertex, and the step reads them all before it counts them.
fn narrow(
    moved: &Brep,
    v: VertexId,
    pay: &mut impl FnMut(usize) -> Result<(), OffsetError>,
) -> Result<bool, OffsetError> {
    let Some(v) = moved.vertex(v) else {
        return Ok(false);
    };
    for (i, e) in v.edges().enumerate() {
        // the edge and its two uses
        pay(3)?;
        if i == MOST_EDGES || e.fins().len() > 2 {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::Surface;

    /// A cylinder of radius 6, 8 high, its foot's edge in `n` pieces, and those in the order its wall has them.
    fn ring(n: u32) -> (Brep, Vec<EdgeId>) {
        let doc = Document::default();
        let [r, h] = [6.0, 8.0].map(Length::from_mm);
        let mut plain = PlainCx::new();
        let body = scx_make::cylinder(&Frame::WORLD, r, h, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let foot = body
            .edges()
            .find(|e| e.start().id() == e.end().id() && e.start().point().z.abs() < 1e-9)
            .unwrap();
        let EdgeShape::Curve { interval, .. } = foot.shape() else {
            panic!("no curve")
        };
        let (from, over) = (interval.min(), interval.length());
        let cuts: Vec<f64> = (1..n)
            .map(|i| from + over * f64::from(i) / f64::from(n))
            .collect();
        let mut draft = body.edit();
        draft.split_edge_at(foot.id(), &cuts).unwrap();
        let (body, _) = draft.finish(&doc).unwrap();
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let edges: Vec<EdgeId> = wall
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().z.abs() < 1e-9)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), n as usize);
        (body, edges)
    }

    fn walk(
        body: &Brep,
        edges: &[EdgeId],
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, OffsetError>, u64) {
        let mut budget = Budget::new(limit);
        let got = runs_round(body, edges, &mut Stars::default(), (&mut budget, stop));
        (got, budget.used())
    }

    /// The walk closes on rings of 4 to 256 pieces, in any order, at a cost that grows as their number does.
    /// With one unit less than it takes, or the stop set, it ends in that error and never in an answer.
    #[test]
    fn a_ring_is_walked_once_and_paid_for() {
        let go = Stop::new();
        let stopped = Stop::new();
        stopped.set();
        let mut costs = Vec::new();
        for n in [4, 16, 64, 256] {
            let (body, mut edges) = ring(n);
            let (got, used) = walk(&body, &edges, u64::MAX, &go);
            assert!(got.unwrap(), "{n}");
            costs.push((u64::from(n), used));
            edges.reverse();
            assert!(walk(&body, &edges, u64::MAX, &go).0.unwrap(), "{n}");
            assert!(walk(&body, &edges, used, &go).0.unwrap(), "{n}");
            for limit in [0, 1, u64::from(n), used / 2, used - 1] {
                let got = walk(&body, &edges, limit, &go).0;
                assert!(matches!(got, Err(OffsetError::Exhausted)), "{n} {limit}");
            }
            let (got, used) = walk(&body, &edges, u64::MAX, &stopped);
            assert!(matches!(got, Err(OffsetError::Stopped)), "{n}");
            assert_eq!(used, 0);
        }
        // a straight line through the first two holds for the others
        let [(n0, c0), (n1, c1), ..] = costs[..] else {
            panic!("{costs:?}")
        };
        let each = (c1 - c0) / (n1 - n0);
        for &(n, c) in &costs {
            assert_eq!(c, c0 + each * (n - n0), "{costs:?}");
        }
    }

    /// Not a ring: one piece missing, or an edge with them that is no piece of it.
    #[test]
    fn pieces_that_are_not_the_whole_ring_are_told() {
        let go = Stop::new();
        let (body, edges) = ring(16);
        assert!(!walk(&body, &edges[1..], u64::MAX, &go).0.unwrap());
        let other = body.edges().find(|e| !edges.contains(&e.id())).unwrap();
        let mut more = edges.clone();
        more.push(other.id());
        assert!(!walk(&body, &more, u64::MAX, &go).0.unwrap());
        assert!(!walk(&body, &[], u64::MAX, &go).0.unwrap());
    }
}
