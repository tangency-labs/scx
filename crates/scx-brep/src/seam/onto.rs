// Written for solidcorex. Apache-2.0.
//! A face's seam laid on the seam of a surface the caller names, across the holes it finds there
//! (row `PF12950`).
//!
//! An operation that turned a wall's seam out of its way and gave the wall another surface cannot use
//! [`super::turn_back`]: the records the turn kept are of the wall before it moved. The seam is turned
//! from where it stands to the named surface's own, the closed rims about the axis started there, and
//! where a hole of the face lies over it now it is cut at the hole ([`super::cut_across_holes_paid`]).

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::Surface;

use super::{
    FaceRead, Layout, Rims, Rotation, SeamCut, SeamError, carried, cut_across_holes_paid, layout,
    moves, paid_uses, pay_cut, read_draft, seam_frame, write_all_fitting,
};
use crate::content::in_blocks;
use crate::document::Document;
use crate::draft::Draft;
use crate::id::{EdgeId, FaceId, VertexId};

/// Turns wrapping face `face`'s seam about its axis onto the seam of `onto`, its own surface with the
/// seam at another angle, and cuts it across the holes of the face it runs through there. The face's
/// surface is `onto` after it. Whether it was cut is returned, with
/// what the cut's reading owes. A face that wraps by no seam
/// edge, or already stands on `onto`, is left as it is.
///
/// Every step is paid for before it is done, the stop asked with it: the face's uses, the draft's
/// edges by their slots, the draft's copy, the uses of every face written again, and the cut
/// ([`cut_across_holes_paid`]).
///
/// # Errors
///
/// [`SeamError`], the draft unchanged: as [`super::turn_seam_fitting`] for a seam from one closed rim
/// about the axis to another, `SeamShape` for any other seam, as [`cut_across_holes_paid`] where the
/// crossings there are not decided, and [`SeamError::Unread`] where the budget does not reach or the
/// caller asked to stop.
pub fn turn_seam_onto(
    draft: &mut Draft,
    face: FaceId,
    onto: &Surface,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SeamCut, SeamError> {
    let uncut = SeamCut {
        cut: false,
        owed: Vec::new(),
    };
    let mut pay = |n: u64| pay_cut(face, n, budget, stop);
    pay(1)?;
    if draft.face(face).is_some_and(|f| f.surface() == onto) {
        return Ok(uncut);
    }
    let uses = paid_uses(draft, face, &mut pay)?;
    in_blocks(uses, &mut |n| pay(n as u64))?;
    let read = read_draft(draft, face, doc.resolution().zone().mm())?;
    let frame = seam_frame(&read.surface, face)?;
    let to = seam_frame(onto, face)?.x().as_vec();
    let (x, y) = (to.dot(frame.x().as_vec()), to.dot(frame.y().as_vec()));
    let by = (fmath::atan2(y, x) / TAU).rem_euclid(1.0);
    // The layout asks each edge of the face for each edge used twice and its two ends.
    let twice = read.edges.iter().filter(|e| e.uses >= 2).count();
    in_blocks(read.edges.len() * (3 * twice + 1), &mut |n| pay(n as u64))?;
    let mut lay = layout(&read, &frame);
    if lay.seams.is_empty() {
        return Ok(uncut);
    }
    // The holes the seam comes to run through are the cut's to decide, below.
    lay.rest.clear();
    let rot = Rotation::new(frame, by);
    let near = beside(draft, face, &read, &lay, &mut pay)?;
    let few = lay.seams.len() + lay.rims.len() + lay.moved.len();
    in_blocks((near.len() + few) * few, &mut |n| pay(n as u64))?;
    carried(&read, &frame, &lay, face, Rims::Closed, near.into_iter())?;
    let (edges, vertices, neighbours) = moves(draft, &read, &frame, &lay, &rot, by, face)?;
    let shapes: Vec<_> = edges.into_iter().map(|(id, _, to)| (id, to)).collect();
    let points: Vec<_> = vertices.into_iter().map(|(id, _, to)| (id, to)).collect();
    in_blocks(draft.slots(), &mut |n| pay(n as u64))?;
    let mut next = draft.clone();
    // each face written again is copied, to be put back, and its pcurves are written
    for &f in core::iter::once(&face).chain(&neighbours) {
        let uses = paid_uses(draft, f, &mut pay)?;
        in_blocks(2 * uses, &mut |n| pay(n as u64))?;
    }
    write_all_fitting(
        &mut next,
        *doc,
        (face, onto.clone()),
        &neighbours,
        &shapes,
        &points,
        Proofs::Prove,
        Some((&mut *budget, stop)),
    )?;
    let done = cut_across_holes_paid(&mut next, face, doc, budget, stop)?;
    *draft = next;
    Ok(done)
}

/// The draft's edges that a turn of `lay`'s seam concerns, as [`carried`] takes them: the seam's own and
/// those that end on a vertex it moves. `pay` is told of the draft's edge slots, a deleted one too, a
/// block at a time before they are looked at.
fn beside(
    draft: &Draft,
    face: FaceId,
    read: &FaceRead,
    lay: &Layout,
    pay: &mut dyn FnMut(u64) -> Result<(), SeamError>,
) -> Result<Vec<(EdgeId, [VertexId; 2], bool)>, SeamError> {
    let seams: BTreeSet<EdgeId> = (lay.seams.iter())
        .filter_map(|&i| read.edges.get(i).map(|e| e.id))
        .collect();
    let moved: BTreeSet<VertexId> = lay.moved.iter().copied().collect();
    let slots = u32::try_from(draft.edge_slots()).unwrap_or(u32::MAX);
    let mut out = Vec::new();
    let mut from = 0;
    while from < slots {
        let to = from.saturating_add(BLOCK).min(slots);
        pay(u64::from(to - from))?;
        for e in (from..to).filter_map(|i| draft.edge(EdgeId::from_raw(i))) {
            if seams.contains(&e.id()) || e.ends().iter().any(|v| moved.contains(v)) {
                out.push((e.id(), e.ends(), e.fins().any(|f| f.face != face)));
            }
        }
        from = to;
    }
    Ok(out)
}

/// The edge slots looked at on one payment.
const BLOCK: u32 = 1024;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::super::across::{Side, stopping_after, walled};
    use super::super::unwritten;
    use super::*;
    use crate::pcurve::{FitCause, PcurveWriteError};
    use crate::record::{EdgeGeom, EdgeShape};
    use scx_num::budget::Exhausted;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Cylinder;

    const TURN: f64 = 0.35;

    /// A unit cylinder's wall with a window from 0.25 to 0.45 about its axis, its seam at 0, and `empty`
    /// slots of deleted edges.
    fn wall(empty: usize) -> (Draft, FaceId) {
        let side = || Side {
            by: Vec::new(),
            sampled: None,
            curve: None,
            chords: None,
        };
        let corners = [[0.25, 1.0], [0.45, 1.0], [0.45, 7.0], [0.25, 7.0]];
        let (mut d, face) = walled(&corners, &[side(), side(), side(), side()], None, false);
        let v = d.vertices().next().unwrap().id();
        for _ in 0..empty {
            let geom = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
            let e = d.add_edge(geom).unwrap();
            d.remove_edge(e);
        }
        (d, face)
    }

    fn asked() -> Surface {
        let (s, c) = fmath::sin_cos(TURN);
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        Cylinder::new(at, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into()
    }

    /// The turn on `grant`, stopped after `looks`: its answer and the work charged. A refusal leaves the
    /// draft as it was.
    fn turned(
        (d, face): &(Draft, FaceId),
        grant: u64,
        looks: Option<usize>,
    ) -> (Result<SeamCut, SeamError>, u64) {
        let (mut next, mut budget) = (d.clone(), Budget::new(grant));
        let doc = Document::default();
        let got = stopping_after(looks, |stop| {
            turn_seam_onto(&mut next, *face, &asked(), &doc, &mut budget, stop)
        });
        let (was, now) = (d.face(*face).unwrap(), next.face(*face).unwrap());
        if got.is_ok() {
            assert_eq!(now.surface(), &asked());
            assert_eq!(now.loops().len(), 1, "cut at the window");
        } else {
            assert_eq!(now.record(), was.record());
            assert_eq!(next.edge_slots(), d.edge_slots());
        }
        (got, budget.used())
    }

    #[test]
    fn a_turn_onto_a_seam_is_paid_for_by_the_slots_before_they_are_looked_at() {
        let mut whole = Vec::new();
        for empty in [0, 4096, 262_144] {
            let wall = wall(empty);
            let ended = |stopped| SeamError::Unread {
                face: wall.1,
                stopped,
            };
            assert_eq!(turned(&wall, u64::MAX, Some(0)), (Err(ended(true)), 0));
            assert_eq!(turned(&wall, 0, None), (Err(ended(false)), 1));
            let (made, all) = turned(&wall, u64::MAX, None);
            made.unwrap();
            // the slots are paid for a block at a time: a short grant ends within one of them
            for grant in [all / 8, all / 2] {
                let (short, used) = turned(&wall, grant, None);
                assert_eq!(short, Err(ended(false)), "{empty}: {grant}");
                assert!(used <= grant + u64::from(BLOCK), "{empty}: {used}");
            }
            assert!(turned(&wall, all, None).0.is_ok(), "{empty}: {all}");
            let (short, _) = turned(&wall, all - 1, None);
            assert_eq!(short, Err(ended(false)), "{empty}: {all}");
            whole.push(all);
        }
        let (some, many) = (whole[1] - whole[0], whole[2] - whole[0]);
        assert!(some >= 2 * 4096, "looked at and copied: {some}");
        assert_eq!(some * 64, many, "by the slots alone");
    }

    #[test]
    fn a_stop_on_the_way_of_a_turn_onto_a_seam_is_the_answer() {
        let wall = wall(8192);
        let mut looks = 0;
        while let (Err(e), _) = turned(&wall, u64::MAX, Some(looks)) {
            let stopped = true;
            assert_eq!(
                e,
                SeamError::Unread {
                    face: wall.1,
                    stopped
                },
                "{looks}"
            );
            looks += 1;
        }
        // the edges' slots and the copy's in blocks, and the cut's own
        assert!(looks > 2 * 8 + 5, "{looks}");
    }

    #[test]
    fn a_stop_or_a_spent_budget_in_a_fit_is_no_refusal_of_the_pcurves() {
        let (face, edge) = (FaceId::from_raw(3), EdgeId::from_raw(4));
        let fit = |cause| PcurveWriteError::Fit { edge, cause };
        let (mut spent, left) = (Budget::new(5), Budget::new(5));
        spent.record(6);
        let ran_out = || fit(FitCause::Exhausted(Exhausted { limit: 5 }));
        let unread = |stopped| SeamError::Unread { face, stopped };
        assert_eq!(unwritten(face, fit(FitCause::Stopped), &left), unread(true));
        assert_eq!(unwritten(face, ran_out(), &spent), unread(false));
        // a limit of the fit's own, with some of the budget left
        assert!(matches!(
            unwritten(face, ran_out(), &left),
            SeamError::Pcurves { .. }
        ));
    }
}
