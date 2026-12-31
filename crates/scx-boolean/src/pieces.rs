// Written for solidcorex. Apache-2.0.
//! A piece of a loose edge, measured again (row `PF12554`, issue #3221; 09 §6).
//!
//! An imported edge may leave its faces over a short stretch, and its record says so of the whole edge:
//! past the ratio limit, it is a finding of the check. A Boolean that cuts the stretch away leaves pieces
//! that lie on their faces, with the whole edge's record. The record of each piece past the limit is
//! written as what the piece measurably needs ([`edge_need`], the heal's and the blend's one measure),
//! where that is proved under the limit, and then each end's vertex past the limit as what its edges
//! leave it ([`vertex_need`]). Nothing else moves, and no record goes up. A piece that still needs the
//! limit or more, or whose measure does not settle, keeps its record as it came.
//!
//! The pin grows the records of a result to its gaps and never takes one down, so its piece keeps the
//! old figure.
//!
//! Work: one pass over the edges the Boolean cut or made and their origins, a unit for each whole
//! [`PER_UNIT`] of them. Past that only for a piece past the limit: a gap search for each of its faces, and at
//! most two drafts of the body and their finishes, each paid for before by the slots and uses of the body
//! ([`size`]), and the histories put together by what they hold ([`Changes::then_by`]).

use scx_brep::need::{Unsettled, edge_need, reach, vertex_need};
use scx_brep::{Brep, Changes, Document, EdgeId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;

use crate::clearance::record;
use crate::error::BooleanError;

/// The width each gap is bracketed to: this share of the limit, as the heal's.
const WIDTH: f64 = 1e-2;

/// `body`, made by `changes`, with each piece of an operand's edge recorded past the ratio limit
/// measured again (module docs).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
pub(crate) fn measured_again(
    (body, changes): (Brep, Changes),
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Brep, Changes), BooleanError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let limit = zone * MAX_ACCURACY_RATIO;
    let past = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| reach(e.accuracy(), res) >= limit)
    };
    let mut wide: Vec<EdgeId> = Vec::new();
    for block in changes.edges.replaced.chunks(BLOCK) {
        look(block.len(), budget, stop)?;
        wide.extend(block.iter().map(|&(e, _)| e).filter(|&e| past(e)));
    }
    for block in changes.edges.created.chunks(BLOCK) {
        look(block.len(), budget, stop)?;
        for (e, from) in block {
            if !past(*e) {
                continue;
            }
            for some in from.as_slice().chunks(BLOCK) {
                pay(some.len(), budget, stop)?;
                if some.iter().any(|o| matches!(o, Origin::Edge(_))) {
                    wide.push(*e);
                    break;
                }
            }
        }
    }
    if wide.is_empty() {
        return Ok((body, changes));
    }
    let whole = size(&body, budget, stop)?;
    pay(whole, budget, stop)?;
    let mut draft = body.edit();
    let mut ends: Vec<VertexId> = Vec::new();
    for id in wide {
        let Some(e) = body.edge(id) else {
            continue;
        };
        pay(e.fins().len(), budget, stop)?;
        let need = match edge_need(e, res, WIDTH * limit, budget, stop) {
            Ok(need) => need,
            Err(Unsettled::Exhausted(x)) => return Err(x.into()),
            Err(Unsettled::Stopped) => return Err(BooleanError::Cancelled),
        };
        if let Some(need) = need.filter(|&n| n < limit)
            && let Some(edge) = draft.edge_mut(id)
        {
            scx_brep::op::rewrite(&mut edge.accuracy, record(need, zone));
            ends.extend(e.ends());
        }
    }
    if ends.is_empty() {
        return Ok((body, changes));
    }
    pay(whole, budget, stop)?;
    // a body that does not finish with them keeps its records
    let Ok((now, step)) = draft.finish(&doc) else {
        return Ok((body, changes));
    };
    let changes = changes.then_by(step, &now, |o| o, |n| pay(n, budget, stop))?;
    pay(ends.len(), budget, stop)?;
    ends.sort_unstable();
    ends.dedup();
    ends.retain(|&v| reach(now.vertex(v).and_then(scx_brep::Vertex::accuracy), res) >= limit);
    if ends.is_empty() {
        return Ok((now, changes));
    }
    now.read_stars_by(|n| pay(n, budget, stop))?;
    let whole = size(&now, budget, stop)?;
    pay(whole, budget, stop)?;
    let mut draft = now.edit();
    let mut some = false;
    for v in ends {
        let Some(vertex) = now.vertex(v) else {
            continue;
        };
        // what the need reads of each edge there, the stop asked at each
        for e in vertex.edges() {
            pay(1 + e.fins().len(), budget, stop)?;
        }
        let was = reach(vertex.accuracy(), res);
        if let Some(need) = vertex_need(&now, v).filter(|&n| n < was)
            && let Some(vertex) = draft.vertex_mut(v)
        {
            scx_brep::op::rewrite(&mut vertex.accuracy, record(need, zone));
            some = true;
        }
    }
    if !some {
        return Ok((now, changes));
    }
    pay(whole, budget, stop)?;
    let Ok((made, step)) = draft.finish(&doc) else {
        return Ok((now, changes));
    };
    let changes = changes.then_by(step, &made, |o| o, |n| pay(n, budget, stop))?;
    Ok((made, changes))
}

/// The entries passed over for one unit of the budget.
const PER_UNIT: usize = 16;

/// The most entries passed over between two looks at the stop.
const BLOCK: usize = 1024;

/// `n` entries paid for before they are read, and the stop asked.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check().map_err(|_| BooleanError::Cancelled)?;
    budget.charge(n.div_ceil(PER_UNIT) as u64)?;
    Ok(())
}

/// [`pay`] for the pass every Boolean makes: a unit for each whole [`PER_UNIT`] entries, so that one which
/// changes a few edges costs what it did.
fn look(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check().map_err(|_| BooleanError::Cancelled)?;
    budget.charge((n / PER_UNIT) as u64)?;
    Ok(())
}

/// What a draft of `body` or its finish passes over: the slots of its tables, holes too, its loops and their
/// uses. The loops are paid for as they are counted.
fn size(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<usize, BooleanError> {
    let slots = body.region_slots()
        + body.shell_slots()
        + body.face_slots()
        + body.edge_slots()
        + body.vertex_slots();
    pay(slots, budget, stop)?;
    let (mut uses, mut seen) = (0, 0);
    for l in body.faces().flat_map(scx_brep::Face::loops) {
        uses += 1 + l.uses().len();
        seen += 1;
        if seen == BLOCK {
            pay(seen, budget, stop)?;
            seen = 0;
        }
    }
    pay(seen, budget, stop)?;
    Ok(slots + uses)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_brep::{Edge, Entity, Operand, Origins, Touch};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_testkit::bodies::made::block;

    use super::*;

    /// A block with one side recorded far wider than it is, cut by a step that also made an edge from
    /// `many` edges of its operands.
    fn cut(many: u32) -> (Brep, Changes, EdgeId) {
        let doc = Document::default();
        let size = [40.0, 30.0, 20.0].map(Length::from_mm);
        let body = block(&Frame::WORLD, size, &doc).unwrap().body;
        let ids: Vec<EdgeId> = body.edges().map(Edge::id).collect();
        let mut d = body.edit();
        let acc = Accuracy::new(Length::from_mm(0.015)).unwrap();
        let basis = Basis::Stated;
        d.edge_mut(ids[0]).unwrap().accuracy = Some(Arc::new(Recorded { acc, basis }));
        let body = d.finish(&doc).unwrap().0;
        let from = (0..many)
            .map(|k| Origin::Operand(Operand::from_raw(k), Entity::Edge(ids[0])))
            .collect();
        let mut changes = Changes::default();
        changes.edges.replaced = vec![(ids[0], Touch::Boundary)];
        changes.edges.created = vec![(ids[1], Origins::new(from))];
        (body, changes, ids[0])
    }

    /// The old figure goes, the history is the one [`Changes::then`] gives, and what a long list of origins
    /// costs to put together is paid: one unit short, the call ends as exhausted, and stopped as cancelled.
    #[test]
    fn the_origins_a_new_history_carries_over_are_paid_for() {
        let doc = Document::default();
        let mut works = Vec::new();
        for many in [1, 4096] {
            let on = |units: u64, stop: &Stop| {
                let (body, changes, _) = cut(many);
                let mut budget = Budget::new(units);
                let made = measured_again((body, changes), doc, &mut budget, stop);
                (made, budget.used())
            };
            let (made, work) = on(u64::MAX, &Stop::new());
            let (now, changes) = made.unwrap();
            let (_, before, id) = cut(many);
            assert!(now.edge(id).unwrap().accuracy().is_none());
            assert_eq!(changes.edges.created, before.edges.created);
            let short = on(work - 1, &Stop::new()).0;
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
            let stop = Stop::new();
            stop.set();
            let stopped = on(u64::MAX, &stop);
            assert!(matches!(stopped.0, Err(BooleanError::Cancelled)));
            assert_eq!(stopped.1, 0);
            works.push(work);
        }
        // each origin is read and copied at least once
        assert!(
            works[1] - works[0] >= 2 * 4095 / PER_UNIT as u64,
            "{works:?}"
        );
    }
}
