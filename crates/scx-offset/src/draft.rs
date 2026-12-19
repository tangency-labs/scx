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

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{Drafted, LocalError};
use scx_num::cert::Owed;
use scx_num::units::Length;
use scx_num::vector3d::UnitVec3;
use scx_surface::{Plane, Surface};

use crate::blends::turned_with_blends;
use crate::blends::{turned_blends, turned_rounds};
use crate::error::OffsetError;
use crate::passed::passed_features;
use crate::pockets::{Pocket, closed_pockets, draft_without_pockets};
use crate::standing::{over_round, reached, refused, without};

/// `body` with `faces` drafted by `angle` about their trace on `neutral` so that they pull free
/// along `pull` ([`scx_local::draft_faces`]), the blends on them following (module docs). A
/// face asked with no draft of its own is left out and named by a warning as
/// [`scx_local::draft_faces`] names it ([`scx_local::draft_picks`], row `PF3130`), the blends
/// following only the faces drafted.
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
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    // The faces drafted, and a warning for each asked with no draft of its own, read once up
    // front, so the blends follow the faces the draft moves (row `PF3130`).
    // perf: each asked face is read once more here than on main: a plane's, cylinder's or
    // cone's closed form, a NURBS face's wall stated and its fold checked; no wall net is
    // fitted here (`draft_picks`).
    let picks = scx_local::draft_picks(body, faces, neutral, pull, angle, cx)
        .map_err(OffsetError::Local)?;
    pocketed(body, &picks.kept, neutral, pull, angle, cx).map(|mut done| {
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
    pull: UnitVec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    let draft = |b: &Brep, cx: &mut Cx<'_>| {
        scx_local::draft_faces(b, faces, neutral, pull, angle, cx).map_err(OffsetError::Local)
    };
    // Refuse bad input before any blend comes off.
    if faces.is_empty() || faces.iter().any(|&f| body.face(f).is_none()) {
        return draft(body, cx);
    }
    if let Some(done) = past(body, faces, neutral, pull, angle, cx)? {
        return Ok(done);
    }
    let follow = |b: &Brep, cx: &mut Cx<'_>| match turned_with_blends(b, faces, cx, draft)? {
        Some(done) => Ok(done),
        None => draft(b, cx),
    };
    let asked: BTreeSet<FaceId> = faces.iter().copied().collect();
    if let Some((round, on)) = over_round(body, &asked, cx)? {
        let refuse = || refused(round);
        return without(body, &on.ok_or_else(refuse)?, Length::ZERO, cx, follow)?
            .ok_or_else(refuse);
    }
    if let Some(done) = reached_off(body, faces, (neutral, pull, angle), cx, &follow)? {
        return Ok(done);
    }
    follow(body, cx)
}

/// [`drafted`], made again where it refuses with the plain pockets that open on a face beside
/// a drafted face filled first and cut again after ([`crate::pockets`], the pin's #32349):
/// drafted faces leaning in as far as or past such a pocket's walls close off the face it
/// opens on, which the draft's replacement cannot take away. Where no such pocket opens, the
/// draft as it always was; where that route fails too, the first refusal stands. The second
/// try is the pin's own retry (`move_draft_onto`), owing [`Owed::PinRetry`] on the result
/// (RD row to be assigned, `PF4578`).
fn pocketed(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    // A reset moves only the tilted planes among the validated picks.
    // Leave the other supports and their blends and pockets alone.
    let tilted;
    let faces = if angle == 0.0 {
        tilted = faces
            .iter()
            .copied()
            .filter(|&id| {
                matches!(body.face(id).map(scx_brep::Face::surface), Some(Surface::Plane(p))
                    if p.frame().z().as_vec().dot(pull.as_vec()).abs() > scx_local::PLANE_ACROSS_PULL)
            })
            .collect::<Vec<_>>();
        if tilted.is_empty() {
            return scx_local::draft_faces(body, faces, neutral, pull, angle, cx)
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
    let first = match drafted(body, faces, neutral, pull, angle, cx) {
        Err(e) if !pockets.is_empty() && !is_stop(&e) => e,
        made => return made,
    };
    // The first try's notes go with it.
    drop(cx.scratch.take_owed(mark));
    let draft = |b: &Brep, cx: &mut Cx<'_>| drafted(b, faces, neutral, pull, angle, cx);
    match draft_without_pockets(body, faces, &pockets, cx, draft) {
        Ok(Some(done)) => {
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(done)
        }
        Err(e) if is_stop(&e) => Err(OffsetError::Stopped),
        // Not filled, or the draft or cut without it failed: the first refusal stands.
        Ok(None) | Err(_) => {
            drop(cx.scratch.take_owed(mark));
            Err(first)
        }
    }
}

/// Whether `e` is the stop flag's, from the draft or a stage under it.
fn is_stop(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Stopped | OffsetError::Local(LocalError::Stopped)
    )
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
    (neutral, pull, angle): (&Plane, UnitVec3, f64),
    cx: &mut Cx<'_>,
    follow: &impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<Drafted>, OffsetError>,
) -> Result<Option<Done<Drafted>>, OffsetError> {
    // Input the draft refuses is refused by the draft itself.
    let Ok(onto) = scx_local::draft_surfaces(body, faces, neutral, pull, angle) else {
        return Ok(None);
    };
    // The pin reads nothing reached where the blends cannot be read.
    let blends = match turned_rounds(body, faces, cx) {
        Ok(b) => b,
        Err(OffsetError::Stopped) => return Err(OffsetError::Stopped),
        Err(_) => return Ok(None),
    };
    let asked: BTreeSet<FaceId> = faces.iter().copied().collect();
    let Some(on) = reached(body, &asked, &blends, &onto) else {
        return Ok(None);
    };
    if on.closed_below(body, &asked, (neutral, pull.as_vec(), angle)) {
        return Ok(None);
    }
    let mark = cx.scratch.owed_mark();
    match without(body, &on, Length::ZERO, cx, follow) {
        Ok(Some(done)) => Ok(Some(done)),
        Err(OffsetError::Stopped) => Err(OffsetError::Stopped),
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
/// [`Owed::PinRetry`] (RD69): the caller drafts as before.
fn past(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Drafted>>, OffsetError> {
    // Input the draft refuses is refused by the draft itself.
    let Ok(surfaces) = scx_local::draft_surfaces(body, faces, neutral, pull, angle) else {
        return Ok(None);
    };
    // With no face passed the blends need not be read: leaving faces out finds no more.
    if passed_features(body, &surfaces, &[]).is_empty() {
        return Ok(None);
    }
    // The blends that follow are made again, never passed (the pin's #26102); where they are
    // not read, the pass is skipped and the draft reports why.
    let excluded = match turned_blends(body, faces, cx) {
        Ok(b) => b,
        Err(OffsetError::Stopped) => return Err(OffsetError::Stopped),
        Err(_) => return Ok(None),
    };
    let passed = passed_features(body, &surfaces, &excluded);
    let Some(feature) = passed.first() else {
        return Ok(None);
    };
    let mark = cx.scratch.owed_mark();
    let tried = scx_local::delete_faces(body, feature, cx)
        .map_err(OffsetError::Local)
        .and_then(|removed| {
            // It came off when it left fewer faces and every drafted face.
            if removed.body.faces().len() >= body.faces().len()
                || faces.iter().any(|&f| removed.body.face(f).is_none())
            {
                return Ok(None);
            }
            let made = drafted(&removed.body, faces, neutral, pull, angle, cx)?;
            Ok(Some(removed.kind().then(made)))
        });
    match tried {
        Ok(Some(done)) => Ok(Some(done)),
        Err(OffsetError::Stopped | OffsetError::Local(LocalError::Stopped)) => {
            Err(OffsetError::Stopped)
        }
        // Not taken off, or the draft without it failed: the draft as before, the pin's own
        // retry (RD69).
        Ok(None) | Err(_) => {
            drop(cx.scratch.take_owed(mark));
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(None)
        }
    }
}
