// Written for solidcorex. Apache-2.0.
//! Slits taken out of their faces (the pin's `heal::face_loops`, solidcore #34376).
//!
//! An edge one face alone uses, once each way at one place of its surface, bounds nothing
//! (scx-check's `Finding::Slit`): [`Draft::take_out_slits`] takes it out, the points the face
//! covers unchanged, and an end left on no edge goes with it. The pin takes out a loop made of
//! such edges only; the slit that runs out from a loop that encloses something, which the pin
//! leaves failing its check, goes too.
//!
//! The pin also moves a face's outer loop to the head of its list. No body here needs that: a
//! face whose outer loop is not its first does not finish
//! ([`LoopOrientation`](scx_brep::finish::FinishCause)), a slit at the head of the list included.
//!
//! **Items:** each face with a slit, in id order.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, Changes, EdgeId, FaceId, VertexId};

use crate::error::{LoopCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

/// `body` with its slits taken out (see the [module](self)). A body with none comes back as it
/// is.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
/// - the first face's [`RepairCause::Loops`] under [`OnItemFailure::Stop`], every one under
///   [`OnItemFailure::Collect`] ([`RepairError::Items`]); under [`OnItemFailure::Skip`] none;
/// - [`RepairError::Exhausted`] when the budget runs out (one unit per face with a slit),
///   [`RepairError::Cancelled`] when `cx.stop` is set;
/// - [`RepairError::Defect`] when the draft does not finish: a bug.
pub fn heal_loops(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<LoopCause>, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    let mut budget = cx.budget();
    let mut failed: Vec<Skipped<LoopCause>> = Vec::new();
    let mut d = body.edit();
    let mut changed = false;
    for (item, (face, slits)) in slits(body).into_iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let work = budget.used();
        budget
            .charge(1)
            .map_err(|_| RepairError::Exhausted { item, work })?;
        let ends: BTreeSet<VertexId> = slits
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        if d.take_out_slits(slits.iter().copied(), res.zone())
            .is_empty()
        {
            let cause = LoopCause::SlitKept { face, edges: slits };
            if on_failure == OnItemFailure::Stop {
                return Err(RepairError::Cause(RepairCause::Loops(cause)));
            }
            failed.push(Skipped {
                item,
                round: 1,
                cause,
            });
        } else {
            changed = true;
            for v in ends {
                if d.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
                    d.remove_vertex(v);
                }
            }
        }
    }
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Loops(s.cause),
                })
                .collect(),
        ));
    }
    let report = Report::new(Vec::new(), failed, Vec::new(), budget.used());
    if !changed {
        return Ok(Done::new(body.clone(), Changes::default(), report));
    }
    let (out, changes) = d
        .finish(cx.doc)
        .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?;
    Ok(Done::new(out, changes, report))
}

/// The edges that are slits of the one face using them, by face.
fn slits(body: &Brep) -> BTreeMap<FaceId, Vec<EdgeId>> {
    let mut out: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in body.edges().filter(|e| e.is_bare_slit()) {
        if let Some(fin) = e.fins().next() {
            out.entry(fin.face).or_default().push(e.id());
        }
    }
    out
}
