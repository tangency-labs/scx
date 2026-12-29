// Written for solidcorex. Apache-2.0.
//! The edges that a pass of a blend cut short, as the passes after it read them (row `PF11647`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;

use crate::insert::{InsertError, spend};
use crate::{BlendAsk, Blended};

/// The edges that earlier passes of the same blend cut short (row `PF11647`), each by its end that is
/// where it was, with how far it ran from there before the first of them: the chord to its other end
/// as that was, in mm. Whether a round run on along such an edge runs out of the part
/// ([`crate::plan::run_on_leaves`]) is asked of the edge as it was: over the stub that is left,
/// however short, the bend is lost in the tolerance and the answer would hang on which round goes first.
///
/// One table for a pass, shared by its plan, its rims and every run.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct CutEdges(Option<Arc<Reaches>>);

/// The chord of an edge from one of its ends.
type Reaches = BTreeMap<(EdgeId, VertexId), f64>;

/// The pieces of the edges a body was split at, each by the edge it is of and an end it has.
pub(crate) type PieceAt = BTreeMap<(EdgeId, VertexId), EdgeId>;

static NONE: CutEdges = CutEdges(None);

impl Default for &CutEdges {
    fn default() -> Self {
        CutEdges::none()
    }
}

impl CutEdges {
    /// No edge, of a blend's first pass.
    pub(crate) fn none() -> &'static Self {
        &NONE
    }

    fn of(reaches: Reaches) -> Self {
        Self((!reaches.is_empty()).then(|| Arc::new(reaches)))
    }

    pub(crate) const fn is_empty(&self) -> bool {
        self.0.is_none()
    }

    /// How far `edge` ran from its end `from` before the first pass, where one cut it short.
    pub(crate) fn reach(&self, edge: EdgeId, from: VertexId) -> Option<f64> {
        self.0.as_ref()?.get(&(edge, from)).copied()
    }

    /// The same on a body whose edges were split into `pieces`: each edge is, from where it starts, the
    /// piece that starts there.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn on_pieces(
        &self,
        pieces: &PieceAt,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let Some(reaches) = self.0.as_ref().filter(|_| !pieces.is_empty()) else {
            return Ok(self.clone());
        };
        let mut out = Reaches::new();
        for (&(edge, from), &reach) in reaches.iter() {
            spend(budget, stop)?;
            let piece = pieces.get(&(edge, from)).copied().unwrap_or(edge);
            out.insert((piece, from), reach);
        }
        Ok(Self::of(out))
    }
}

/// The pieces `back` of the edges of a body split into `body`, each with the edge it is of, by their
/// ends: of two pieces of one edge that share an end the first.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn pieces_at(
    body: &Brep,
    back: &BTreeMap<EdgeId, EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PieceAt, InsertError> {
    let mut out = PieceAt::new();
    for (&piece, &of) in back {
        spend(budget, stop)?;
        for end in body.edge(piece).into_iter().flat_map(scx_brep::Edge::ends) {
            out.entry((of, end)).or_insert(piece);
        }
    }
    Ok(out)
}

/// `pass`, the pass that blends `asks` on `at`, what the edits `before` made of `body`, told which of
/// the edges at the ends of its own they cut short ([`CutEdges`]), beside those the passes `earlier`
/// tells of. The walk for them is on the pass's own allowance, noted once whatever the pass answers, and in its report.
///
/// # Errors
///
/// A spent budget or a stop, and what `pass` answers.
pub(crate) fn told(
    body: &Brep,
    before: &Changes,
    at: &Brep,
    asks: &[BlendAsk],
    earlier: &CutEdges,
    cx: &mut Cx<'_>,
    pass: impl FnOnce(&CutEdges, &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    reading(
        cx,
        |budget, stop| within(body, before, at, asks, earlier, budget, stop),
        |cut, cx| pass(&cut, cx),
    )
}

/// `pass` on what `read` reads for it, both on one allowance: what `read` takes is noted once, whether
/// or not `pass` builds, and is in the report of what it builds.
///
/// # Errors
///
/// Those of the two.
pub(crate) fn reading<T>(
    cx: &mut Cx<'_>,
    read: impl FnOnce(&mut Budget, &Stop) -> Result<T, InsertError>,
    pass: impl FnOnce(T, &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let (found, spent) = {
        let mut budget = cx.budget();
        let found = read(&mut budget, cx.stop);
        (found, budget.used())
    };
    cx.scratch.note_charged(spent);
    let found = found?;
    let mut left = Budget::new(cx.settings.budget.saturating_sub(spent));
    let mut made = cx.metered(&mut left, |cx| pass(found, cx))?;
    made.done.report.work += spent;
    Ok(made)
}

/// The edges at the ends of the edges `asks` names on `at`, those among them, that the edits `before`
/// made of `body` left shorter than they were there: each from its end that is where it was, with the
/// chord it had from there on `body`, or on the body before the passes `earlier` tells of.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF11647: of a later pass only, a walk over the edges at its asked edges' ends, and one over the
// pieces of the edges the passes split where one of those is new
fn within(
    body: &Brep,
    before: &Changes,
    at: &Brep,
    asks: &[BlendAsk],
    earlier: &CutEdges,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CutEdges, InsertError> {
    let mut out = Reaches::new();
    let mut seen = BTreeSet::new();
    let mut split = None;
    for &asked in asks.iter().flat_map(|a| &a.edges) {
        spend(budget, stop)?;
        for from in at.edge(asked).into_iter().flat_map(scx_brep::Edge::ends) {
            if !seen.insert(from) {
                continue;
            }
            let Some(vertex) = at.vertex(from) else {
                continue;
            };
            for now in vertex.edges() {
                spend(budget, stop)?;
                let ends = [now.start(), now.end()];
                if ends[0].id() == ends[1].id() {
                    continue;
                }
                let was = if body.edge(now.id()).is_some() {
                    Some(now.id())
                } else {
                    made_of(before, now.id(), &mut split, budget, stop)?
                };
                let Some(was) = was.and_then(|e| body.edge(e)) else {
                    continue;
                };
                let old = [was.start(), was.end()];
                if old[0].id() == old[1].id() {
                    continue;
                }
                // which of its ends `from` is, where that is where it was: of a stub no longer than its
                // own accuracy both ends lie there, and it is the nearer one
                let tol = crate::chain::accuracy(at, now);
                let far = if ends[0].id() == from {
                    ends[1]
                } else {
                    ends[0]
                };
                let gap = |p: Point3, q: Point3| (p - q).length();
                let held = [(old[0], old[1]), (old[1], old[0])]
                    .into_iter()
                    .find(|(near, _)| {
                        let off = gap(near.point(), vertex.point());
                        off <= tol && off <= gap(near.point(), far.point())
                    });
                let Some((near, end)) = held else {
                    continue;
                };
                let known = earlier.reach(was.id(), near.id()).unwrap_or(0.0);
                let reach = gap(near.point(), end.point()).max(known);
                if reach > gap(vertex.point(), far.point()) {
                    out.insert((now.id(), from), reach);
                }
            }
        }
    }
    Ok(CutEdges::of(out))
}

/// The edge that `now`, an edge the edits `before` made, is what is left of: the edge it was split off,
/// or the one edge it was made again from ([`crate::insert::pieces_of`]'s way back). `None` for an edge
/// they made. `split` has every piece with the edge it is of, read once for all the edges asked.
///
/// # Errors
///
/// A spent budget or a stop.
fn made_of(
    before: &Changes,
    now: EdgeId,
    split: &mut Option<BTreeMap<EdgeId, EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    let split = if let Some(split) = split {
        split
    } else {
        let mut of = BTreeMap::new();
        for s in &before.edges.split {
            spend(budget, stop)?;
            for &piece in &s.pieces {
                spend(budget, stop)?;
                of.entry(piece).or_insert(s.from);
            }
        }
        split.insert(of)
    };
    if let Some(&from) = split.get(&now) {
        return Ok(Some(from));
    }
    Ok(
        match before.edges.origins(now).map(scx_brep::Origins::as_slice) {
            Some(&[Origin::Edge(e)]) => Some(e),
            _ => None,
        },
    )
}

#[cfg(test)]
mod tests;
