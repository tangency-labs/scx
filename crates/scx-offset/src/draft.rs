// Written for solidcorex. Apache-2.0.
//! A draft whose blends follow (the pin's #23040, issue #22803): [`draft_faces`] is
//! [`scx_local::draft_faces`] with the blends on the drafted faces carried as an offset carries
//! them ([`crate::blends`]): taken off, the faces drafted, each made again on its supports'
//! new edge at its recorded size and section.
//!
//! **Why not extend them.** A blend rolled on a face's old surface lies off the drafted one: a
//! round of a cylinder's rim beside the cone the side drafts to, leaning in, has the cone pass
//! inside its torus, so no extension of the round meets the cone. The body is the one drafted
//! first and blended after. With no blend beside a drafted face, the draft is
//! [`scx_local::draft_faces`] alone, to the bit.
//!
//! **Which blends.** The faces [`crate::blends`] reads as blends (a stored blend definition, or
//! an analytic round proved by `LO6`) beside a drafted face, every one made again (a drafted
//! face moves onto a new surface, not by a distance, so no blend is offset in place). A
//! drafted face is never carried as a blend. Rounds that meet in a mitre (a block's four top
//! edges) come off and are made again together.
//!
//! **What stands on the top** beside a round (a boss, over the round or clear of it) comes off
//! first and goes back last ([`crate::standing`]), the pin's #25136 and #25360.
//!
//! **A feature the draft passes whole** (a notch through the rim of a side that leans in past
//! it, [`crate::passed`], the pin's #18252 `move_onto_past`) comes off first, for good: its
//! faces deleted ([`scx_local::delete_faces`], its neighbours run on across it) and the draft
//! made on what is left, which looks for the next such feature. Where it does not come off, or
//! the draft without it fails, the draft runs as before: the pin's own retry, owed
//! [`Owed::PinRetry`] on the result (RD69).
//!
//! **A pocket the draft closes off** (the top of a shelled box's walls, with the sides leaning
//! in as far as or past its inner walls, [`crate::pockets`], the pin's #32349): where the
//! draft refuses and a plain pocket opens on a face beside a drafted face, the draft is made
//! again with the pocket filled first and cut again after, the pin's own retry
//! (`move_draft_onto`), owed [`Owed::PinRetry`] on the result.
//!
//! **One budget.** The draft spends one balance, the caller's limit: the picks, the passed
//! features' scans, the blends' reading, a feature's removal and the redraft without it, the
//! ordinary draft, and a pocket retry after a first try all meter it in turn, each given what
//! the stages before it left. The spend is checked after each stage, on success too: past the
//! limit the draft is [`OffsetError::Exhausted`], also where a stage under it wrapped its
//! exhaustion in a defect. A retry may drop the first try's notes, never its spend; a stop, a
//! spent budget or the draft's own defect (a query's under the scans too) is never retried
//! past nor hidden behind the first refusal; a local operation's defect goes on to the next
//! route, as the pin's retries take every error but a cancel.

use std::collections::BTreeSet;

use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, Done, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_local::{
    AtPlate, DraftAngle, DraftPicks, DraftRefusal, Drafted, LocalDefect, LocalError, LocalRefusal,
    NetsRead,
};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::UnitVec3;
use scx_surface::Plane;

use crate::bend_holes::{Look, paid};
use crate::blends::turned_with_blends;
use crate::blends::{turned_blends, turned_rounds};
use crate::error::{OffsetDefect, OffsetError};
use crate::passed::{CutIn, passed_features};
use crate::pockets::{Pocket, closed_pockets, draft_without_pockets};
use crate::standing::{over_round, reached, refused, without};

/// `body` with `faces` drafted by `angle`, measured from the pull or from where each face stands
/// ([`DraftAngle`]), about their trace on `neutral` so that they pull free along `pull`
/// ([`scx_local::draft_faces`]), the blends on them following (module docs). A
/// face asked with no draft of its own is left out and named by a warning as
/// [`scx_local::draft_faces`] names it ([`scx_local::draft_picks`], row `PF3130`), the blends
/// following only the faces drafted.
///
/// A closed sheet that records the space it encloses is drafted as that space's solid, and stays a
/// sheet ([`scx_local::with_sheet_filled`]).
///
/// The work in the report is the draft's, plus the blends' removal and making again.
///
/// # Errors
///
/// [`OffsetError::Local`] for every error of [`scx_local::draft_faces`] and of taking the
/// blends off; [`OffsetError::Unsupported`] ([`crate::OffsetUnsupported::Blend`]) for a blend
/// that cannot follow (unread supports, a size not constant, a boss over it that does not
/// come off and go back); [`OffsetError::Reblend`]
/// when a blend is not made again; the gate's refusals.
pub fn draft_faces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: DraftAngle,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    draft_faces_with(body, faces, neutral, (pull, angle), AtPlate::Stop, cx)
}

/// [`draft_faces`] by `angle` along `pull`, the flat top of a block that is drafted below the face of
/// the plate it stands on going on from there as `at` says ([`AtPlate`]).
///
/// # Errors
///
/// As [`draft_faces`], and [`scx_local::MoveUnsupported::StopAtPlate`] where stopping at the plate is
/// not made.
pub fn draft_faces_with(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    (pull, angle): (UnitVec3, DraftAngle),
    at: AtPlate,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    scx_local::with_sheet_filled(body, cx, OffsetError::Local, |body, cx| {
        settled(body, faces, neutral, (pull, angle, at), cx)
    })
}

/// [`draft_faces_with`] of a body that says where its material is.
fn settled(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    (pull, angle, at): (UnitVec3, DraftAngle, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    // One balance for the whole draft: every stage under it is metered, and the spend is
    // checked after each, on success too ([`within`]).
    let mut budget = cx.budget();
    // The faces drafted, and a warning for each asked with no draft of its own, read once up
    // front, so the blends follow the faces the draft moves (row `PF3130`).
    // perf: each asked face is read once more here than on main: a plane's, cylinder's or
    // cone's closed form, a NURBS face's wall stated and its fold checked; no wall net is
    // fitted here (`draft_picks`).
    let picks = cx.metered(&mut budget, |cx| {
        scx_local::draft_picks(body, faces, neutral, pull, angle, cx).map_err(OffsetError::Local)
    });
    let picks = within(&budget, picks)?;
    let made = cx.metered(&mut budget, |cx| {
        pocketed(body, &picks, neutral, (pull, angle, at), cx)
    });
    within(&budget, made).map(|mut done| {
        done.settle(cx.scratch, mark);
        if !picks.warnings.is_empty() {
            done.report.warnings.extend(picks.warnings);
            done.report.warnings.sort();
            done.report.warnings.dedup();
        }
        done
    })
}

/// [`draft_faces`] before its retries' notes are recorded.
fn drafted(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    (pull, angle, at): (UnitVec3, DraftAngle, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    let draft = |b: &Brep, cx: &mut Cx<'_>| {
        scx_local::draft_faces_with(b, faces, neutral, (pull, angle), at, cx)
            .map_err(OffsetError::Local)
    };
    // Refuse bad input before any blend comes off.
    if faces.is_empty() || faces.iter().any(|&f| body.face(f).is_none()) {
        return draft(body, cx);
    }
    // One balance through the passed features' scans, their removal and redraft, and the
    // ordinary draft after them.
    let mut budget = cx.budget();
    if let Some(done) = past(body, faces, neutral, (pull, angle, at), &mut budget, cx)? {
        return Ok(done);
    }
    let follow = |b: &Brep, cx: &mut Cx<'_>| match turned_with_blends(b, faces, cx, draft)? {
        Some(done) => Ok(done),
        None => draft(b, cx),
    };
    let asked: BTreeSet<FaceId> = faces.iter().copied().collect();
    let (before, stop) = (budget.used(), cx.stop);
    let over = paid(cx, &mut budget, |b| {
        over_round(&mut Look::of_nets(body, stop), &asked, b)
    })?;
    let read = budget.used() - before;
    let made = cx.metered(&mut budget, |cx| {
        if let Some((round, on)) = over {
            let refuse = || refused(round);
            return without(body, &on.ok_or_else(refuse)?, Length::ZERO, cx, follow)?
                .ok_or_else(refuse);
        }
        if let Some(done) = reached_off(body, faces, (neutral, pull, angle), cx, &follow)? {
            return Ok(done);
        }
        follow(body, cx)
    });
    within(&budget, made).map(|mut done| {
        done.report = done.report.plus_work(read);
        done
    })
}

/// [`drafted`], made again where it refuses with the plain pockets that open on a face beside
/// a drafted face filled first and cut again after ([`crate::pockets`], the pin's #32349):
/// drafted faces leaning in as far as or past such a pocket's walls close off the face it
/// opens on, which the draft's replacement cannot take away. Where no such pocket opens, the
/// draft as it always was, and one refused at a hole made again with the nets read
/// ([`between_nets`]); where that route fails too, the first refusal stands. The second
/// try is the pin's own retry (`move_draft_onto`), owing [`Owed::PinRetry`] on the result
/// (RD row to be assigned, `PF4578`).
fn pocketed(
    body: &Brep,
    picks: &DraftPicks,
    neutral: &Plane,
    (pull, angle, at): (UnitVec3, DraftAngle, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    // A reset moves only the picks named as straightened, and a zero from where the faces stand
    // none. Leave the other supports and their blends and pockets alone.
    let faces = picks.kept.as_slice();
    let tilted;
    let faces = if angle.radians() == 0.0 {
        let reset: BTreeSet<Entity> = picks
            .warnings
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::DraftStraightened { .. }))
            .map(|w| w.entity)
            .collect();
        tilted = faces
            .iter()
            .copied()
            .filter(|&id| reset.contains(&Entity::Face(id)))
            .collect::<Vec<_>>();
        if tilted.is_empty() {
            return scx_local::draft_faces_with(body, faces, neutral, (pull, angle), at, cx)
                .map_err(OffsetError::Local);
        }
        tilted.as_slice()
    } else {
        faces
    };
    let looked = !faces.is_empty() && faces.iter().all(|&f| body.face(f).is_some());
    let pockets: Vec<Pocket> = if looked {
        closed_pockets(body, faces)
            .into_iter()
            .map(|(p, _)| p)
            .collect()
    } else {
        Vec::new()
    };
    let mark = cx.scratch.owed_mark();
    // The retry spends what the first try left: it may drop the first try's notes, never its
    // spend.
    let mut budget = cx.budget();
    let made = cx.metered(&mut budget, |cx| {
        drafted(body, faces, neutral, (pull, angle, at), cx)
    });
    let first = match within(&budget, made) {
        Err(e) if !ends(&e) && (!pockets.is_empty() || through(&e)) => e,
        made => return made,
    };
    // The first try's notes go with it.
    drop(cx.scratch.take_owed(mark));
    let draft = |b: &Brep, cx: &mut Cx<'_>| drafted(b, faces, neutral, (pull, angle, at), cx);
    let again = cx.metered(&mut budget, |cx| {
        if pockets.is_empty() {
            between_nets(body, picks, neutral, (pull, angle, at), cx)
        } else {
            draft_without_pockets(body, faces, &pockets, cx, draft)
        }
    });
    match within(&budget, again) {
        Ok(Some(done)) => {
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(done)
        }
        Err(e) if ends(&e) => Err(e),
        // Not filled, or the draft or cut without it failed: the first refusal stands.
        Ok(None) | Err(_) => {
            drop(cx.scratch.take_owed(mark));
            Err(first)
        }
    }
}

/// Whether `e` names a hole that a drafted face breaks through.
const fn through(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Local(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::BreaksThrough { .. }
        )))
    )
}

/// [`pocketed`] of `body` with its nets read as the surfaces they are, where the draft of the nets breaks
/// through a hole in the face beside it: a pocket's walls are known only as planes and cylinders
/// ([`crate::pockets`]). The nets that are to stay nets go back on the body made ([`NetsRead`]). `None` where no
/// net is read, and where one does not go back.
///
/// # Errors
///
/// Those of the reading and of the draft.
// perf: the reading of every net of the body and a second draft, only for a draft that is refused at a hole.
fn between_nets(
    body: &Brep,
    picks: &DraftPicks,
    neutral: &Plane,
    by: (UnitVec3, DraftAngle, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Drafted>>, OffsetError> {
    let mut budget = cx.budget();
    let nets = NetsRead::of(body, &mut budget, cx);
    let read = budget.used();
    cx.scratch.note_charged(read);
    let Some(nets) = nets.map_err(OffsetError::Local)? else {
        return Ok(None);
    };
    let made = cx.metered(&mut budget, |cx| {
        pocketed(&nets.body, picks, neutral, by, cx)
    })?;
    crate::direct::pull::put_back(&nets, made, (&mut budget, read), cx).map_err(OffsetError::Local)
}

/// Whether `e` ends the draft whatever route is tried next: a stop or a spent budget at any
/// depth (its kind, or a local defect's wrapped error's: a surface's exhaustion inside a
/// face deletion), or a defect of the draft's own (a query's under the passed features'
/// scan, [`OffsetDefect::Query`], an offset frame's, a blend's): a retry never runs past
/// one, nor hides it behind the first refusal, nor reads it as nothing found.
///
/// A local operation's own defect ([`LocalError`] of kind [`ErrorKind::Defect`]) under a
/// retry point is what the pin's retry is for (`move_draft_onto`, `move_onto`,
/// `move_onto_past`: every error but a cancel or an unported one goes on to the next route):
/// taking a countersunk notch off (`draft_passed`) fails `Boundary` in the face deletion, and
/// the draft as before refuses it `MissesWall`, as the pin does (PF6247 keeps that defect
/// open).
fn ends(e: &OffsetError) -> bool {
    let wrapped_kind = match e {
        OffsetError::Local(LocalError::Defect(d)) => wrapped(d),
        _ => None,
    };
    matches!(
        wrapped_kind,
        Some(ErrorKind::Cancelled | ErrorKind::Exhausted)
    ) || match e.kind() {
        ErrorKind::Cancelled | ErrorKind::Exhausted => true,
        ErrorKind::Defect => !matches!(e, OffsetError::Local(_)),
        _ => false,
    }
}

/// The kind of the error a local defect wraps, where it wraps one with a kind.
fn wrapped(d: &LocalDefect) -> Option<ErrorKind> {
    Some(match d {
        LocalDefect::Make(e) => e.kind(),
        LocalDefect::Curve(e) => e.kind(),
        LocalDefect::Surface(e) | LocalDefect::Extension { cause: e, .. } => e.kind(),
        LocalDefect::Tangency(e) | LocalDefect::Corner(e) => e.kind(),
        LocalDefect::NetEdit(e) => e.kind(),
        LocalDefect::Field(e) => e.kind(),
        _ => return None,
    })
}

/// `e` with a spent budget or a stop that a stage under the draft wrapped (a surface's
/// [`Exhausted`](scx_num::budget::Exhausted) in a local defect, a query's in the scan's
/// defect) as the draft's own: [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn normalized(e: OffsetError) -> OffsetError {
    let kind = match &e {
        OffsetError::Local(LocalError::Defect(d)) => wrapped(d),
        OffsetError::Local(l) => Some(l.kind()),
        OffsetError::Defect(OffsetDefect::Query(q)) => Some(q.kind()),
        _ => None,
    };
    match kind {
        Some(ErrorKind::Exhausted) => OffsetError::Exhausted,
        Some(ErrorKind::Cancelled) => OffsetError::Stopped,
        _ => e,
    }
}

/// `made`, a stage's answer metered on `budget`, as the draft's: [`OffsetError::Exhausted`]
/// where the stage spent past the limit, on success too (a stage meters its own work and
/// cannot refuse the charge that ran out: the draft stops at it), else `made` with its error
/// [`normalized`].
fn within<T>(budget: &Budget, made: Result<T, OffsetError>) -> Result<T, OffsetError> {
    match made.map_err(normalized) {
        Err(OffsetError::Stopped) => Err(OffsetError::Stopped),
        _ if budget.used() > budget.limit() => Err(OffsetError::Exhausted),
        made => made,
    }
}

/// A query error of [`passed_features`] as the draft's: a stop, a spent budget, or a defect
/// (the scan propagates nothing else).
fn scan_error(e: BodyqError) -> OffsetError {
    match e {
        BodyqError::Cancelled => OffsetError::Stopped,
        BodyqError::Exhausted { .. } => OffsetError::Exhausted,
        e => OffsetError::Defect(OffsetDefect::Query(e)),
    }
}

/// [`drafted`] with what stands on a plane beside a following round, where the round made
/// again beside its face's new surface reaches it ([`crate::standing::reached`], the pin's
/// #25310 `reached_features`), taken off first and put back after; `None` where nothing is
/// reached, or where a drafted cylinder closes below the plane (the draft's own refusal,
/// [`Standing::closed_below`](crate::standing::Standing::closed_below)). Where it does not
/// come off, or the draft without it fails, `None` too, owing [`Owed::PinRetry`] (the pin's
/// own retry, `move_onto`: "the move goes as without them"): the caller drafts as before.
fn reached_off(
    body: &Brep,
    faces: &[FaceId],
    (neutral, pull, angle): (&Plane, UnitVec3, DraftAngle),
    cx: &mut Cx<'_>,
    follow: &impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<Drafted>, OffsetError>,
) -> Result<Option<Done<Drafted>>, OffsetError> {
    // Input the draft refuses is refused by the draft itself.
    let Ok(onto) = scx_local::draft_surfaces(body, faces, neutral, pull, angle) else {
        return Ok(None);
    };
    // The pin reads nothing reached where the blends cannot be read.
    // A stop, a spent budget or the draft's own defect is never read as no blends.
    let blends = match turned_rounds(body, faces, cx).map_err(normalized) {
        Ok(b) => b,
        Err(e) if ends(&e) => return Err(e),
        Err(_) => return Ok(None),
    };
    let asked: BTreeSet<FaceId> = faces.iter().copied().collect();
    let Some(on) = reached(body, &asked, &blends, &onto) else {
        return Ok(None);
    };
    // Read of cylinders alone, which hold the pull: the angle is their lean either way.
    if on.closed_below(body, &asked, (neutral, pull.as_vec(), angle.radians())) {
        return Ok(None);
    }
    let mark = cx.scratch.owed_mark();
    match without(body, &on, Length::ZERO, cx, follow).map_err(normalized) {
        Ok(Some(done)) => Ok(Some(done)),
        Err(e) if ends(&e) => Err(e),
        // Not taken off, or the draft without it failed: the draft as before, the pin's own
        // retry (RD71).
        Ok(None) | Err(_) => {
            drop(cx.scratch.take_owed(mark));
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(None)
        }
    }
}

/// [`drafted`] with the first feature the draft passes whole ([`passed_features`]) taken off
/// first and left off (the pin's `move_onto_past`); `None` where no feature is passed, and
/// where one is but does not come off or the draft without it fails, owing
/// [`Owed::PinRetry`] (RD69): the caller drafts as before. A feature taken off on the pin's
/// sector read rather than a proof ([`CutIn::Read`]) owes [`Owed::SectorSampled`] on the
/// result where a read found it convex, and [`Owed::PinRetry`] where a read failed as the
/// pin's fails (the pin takes that as passed). Everything here spends `budget`, the
/// caller's balance: the scans, the blends' reading, the removal and the redraft, each
/// checked after it ([`within`]). A stop, a spent budget or the draft's own defect, in a scan
/// or after, ends the draft ([`ends`]): never a feature taken off on it, never the fallback.
fn past(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    (pull, angle, at): (UnitVec3, DraftAngle, AtPlate),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Drafted>>, OffsetError> {
    // Input the draft refuses is refused by the draft itself.
    let Ok(surfaces) = scx_local::draft_surfaces(body, faces, neutral, pull, angle) else {
        return Ok(None);
    };
    // The scans' proofs are noted on the operation's charge here, the rest by `metered`.
    let scan = |excluded: &[FaceId], budget: &mut Budget, cx: &mut Cx<'_>| {
        let before = budget.used();
        let found = passed_features(body, &surfaces, excluded, budget, cx.stop);
        cx.scratch
            .note_charged(budget.used().saturating_sub(before));
        found.map_err(scan_error)
    };
    // With no face passed the blends need not be read: leaving faces out finds no more.
    let first = scan(&[], budget, cx)?;
    if first.is_empty() {
        return Ok(None);
    }
    // The blends that follow are made again, never passed (the pin's #26102); where they are
    // not read, the pass is skipped and the draft reports why.
    let read = cx.metered(budget, |cx| turned_blends(body, faces, cx));
    // A stop, a spent budget or the draft's own defect is never read as an empty discovery.
    let excluded = match within(budget, read) {
        Ok(b) => b,
        Err(e) if ends(&e) => return Err(e),
        Err(_) => return Ok(None),
    };
    let passed = if excluded.is_empty() {
        first
    } else {
        scan(&excluded, budget, cx)?
    };
    let Some((feature, read)) = passed.first() else {
        return Ok(None);
    };
    let mark = cx.scratch.owed_mark();
    // Metered apart, so the redraft is given what the removal left.
    let removed = cx.metered(budget, |cx| {
        scx_local::delete_as_step(body, feature, cx).map_err(OffsetError::Local)
    });
    let tried = match within(budget, removed) {
        // It came off when it left fewer faces and every drafted face.
        Ok((removed, left))
            if removed.body.faces().len() < body.faces().len()
                && faces.iter().all(|&f| removed.body.face(f).is_some()) =>
        {
            let made = cx.metered(budget, |cx| {
                let made = drafted(&removed.body, faces, neutral, (pull, angle, at), cx)?;
                // what it leaves past a flat's outline the draft may take off (row PF13934)
                left.hold(&made.body, &made.changes, cx)
                    .map_err(OffsetError::Local)?;
                Ok(made)
            });
            within(budget, made).map(|made| Some(removed.kind().then(made)))
        }
        Ok(_) => Ok(None),
        Err(e) => Err(e),
    };
    match tried {
        Ok(Some(done)) => {
            if let CutIn::Read {
                sampled,
                failed,
                unseen,
            } = *read
            {
                // Taken off on the pin's sector read, not a proof.
                if sampled {
                    cx.scratch.owe(Owed::SectorSampled, None);
                }
                // A smooth face of it was enclosed on neither side of the old wall.
                if unseen {
                    cx.scratch.owe(Owed::CutInSampled, None);
                }
                // A read that failed as the pin's fails, taken as passed (RD row to be
                // assigned).
                if failed {
                    cx.scratch.owe(Owed::PinRetry, None);
                }
            }
            Ok(Some(done))
        }
        Err(e) if ends(&e) => Err(e),
        // Not taken off, or the draft without it failed: the draft as before, the pin's own
        // retry (RD69).
        Ok(None) | Err(_) => {
            drop(cx.scratch.take_owed(mark));
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(None)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_bodyq::BodyqDefect;
    use scx_brep::Face;
    use scx_num::budget::Exhausted;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::SurfaceError;

    /// t2 1221zzOK: a spent budget wrapped in a local defect is the draft's
    /// [`OffsetError::Exhausted`], and a query's defect under the passed features' scan ends
    /// the draft at every retry point, never retried past nor hidden behind the first
    /// refusal; a local operation's own defect goes on to the next route, as the pin's.
    #[test]
    fn a_nested_exhaustion_and_a_query_defect_end_the_draft() {
        let wrapped = || {
            OffsetError::Local(LocalError::Defect(LocalDefect::Surface(
                SurfaceError::Exhausted(Exhausted { limit: 0 }),
            )))
        };
        // at any depth, before or after it is normalised
        assert!(ends(&wrapped()));
        assert!(matches!(normalized(wrapped()), OffsetError::Exhausted));
        assert!(matches!(
            normalized(scan_error(BodyqError::Exhausted { limit: 4 })),
            OffsetError::Exhausted
        ));
        assert!(matches!(
            normalized(scan_error(BodyqError::Cancelled)),
            OffsetError::Stopped
        ));
        let defect = BodyqError::Defect(BodyqDefect::NoFaceBox {
            face: FaceId::from_raw(0),
        });
        let query = normalized(scan_error(defect));
        assert!(
            matches!(query, OffsetError::Defect(OffsetDefect::Query(q)) if q == defect),
            "{query:?}"
        );
        assert!(ends(&query));
        let local = OffsetError::Local(LocalError::Defect(LocalDefect::Boundary));
        assert!(!ends(&normalized(local)));
        // past the limit after a stage that succeeded
        let mut budget = Budget::new(4);
        budget.record(5);
        assert!(matches!(
            within(&budget, Ok::<(), OffsetError>(())),
            Err(OffsetError::Exhausted)
        ));
        assert!(matches!(
            within(&budget, Err::<(), _>(OffsetError::Stopped)),
            Err(OffsetError::Stopped)
        ));
    }

    /// The side of a block of nets, drafted past a pocket: the report says the work of the draft, of
    /// reading the nets before it and of putting them back after it.
    #[test]
    fn a_draft_between_nets_tells_the_work_of_the_nets() {
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let mut block = |at: Point3, size: [f64; 3]| {
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let made = scx_make::block(&at, size.map(Length::from_mm), &mut own.cx(&doc));
            made.unwrap().body
        };
        let whole = block(Point3::new(-10., -10., 0.), [20.; 3]);
        let pocket = block(Point3::new(-8., -8., 8.), [16., 16., 20.]);
        let cut = scx_boolean::BooleanOp::Subtract;
        let made = scx_boolean::boolean(&whole, &pocket, cut, &mut own.cx(&doc));
        let nets = scx_bodyq::nurbs_twin(&made.unwrap().body, &[])
            .unwrap()
            .body;
        let side = |f: &Face<'_>| f.uses().all(|u| (u.start().point().x - 10.).abs() < 1e-9);
        let side = [nets.faces().find(side).unwrap().id()];
        let foot = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
        let (up, lean) = (UnitVec3::Z, DraftAngle::FromPull(0.15));
        let picks = scx_local::draft_picks(&nets, &side, &foot, up, lean, &mut own.cx(&doc));
        let picks = picks.unwrap();
        let by = (up, lean, AtPlate::Stop);
        let cx = &mut own.cx(&doc);
        let mut spent = Budget::unlimited();
        let read = NetsRead::of(&nets, &mut spent, cx).unwrap().unwrap();
        let alone = pocketed(&read.body, &picks, &foot, by, cx).unwrap();
        let drafted = &alone.report;
        let work = drafted.work;
        assert!(spent.used() > 0 && work > 0);
        read.back(alone, &mut spent, cx).unwrap().unwrap();
        let made = between_nets(&nets, &picks, &foot, by, cx);
        let said = made.unwrap().unwrap().report;
        assert_eq!(said.work, work + spent.used());
        // The work told is grant enough, and one that runs out is exhausted as such.
        let on = |grant: u64| {
            let mut own = scx_brep::op::PlainCx::with_budget(grant);
            between_nets(&nets, &picks, &foot, by, &mut own.cx(&doc))
        };
        let enough = on(said.work).unwrap().unwrap().report;
        assert_eq!(enough.work, said.work);
        for grant in [1, spent.used() / 2, work] {
            let short = on(grant).unwrap_err();
            assert_eq!(short.kind(), ErrorKind::Exhausted, "{grant}: {short:?}");
        }
    }
}
