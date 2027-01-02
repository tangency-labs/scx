// Written for solidcorex. Apache-2.0.
//! Direct edits of a solid. The move is evaluated on the original body at
//! each drag position. A refused contact does not become the next input.
//!
//! The local edit owns ordinary retrimming. Recognised blends follow their
//! supports even when a strict local move would leave a sharp intersection.
//! A planar end that runs past the opposite end can change the number of
//! walls. A translated feature can open on the outside or leave altogether.
//! The result includes every separated solid (see [`Brep::lumps`]), even
//! a small corner left beyond a cut. A zero-thickness contact may be
//! refused. Advance the motion on the original body across that sample.
//!
//! The extra routes are deliberately bounded. A tilted end needs a
//! straight extrusion with a planar base and planar or cylindrical walls.
//! Every side must meet both ends. An extra shelf or a boss rules this
//! out. A translating pocket or boss must have complete inner rims on
//! invariant planes, except for a round post with a full cap and
//! an exposed underside in the plane of the stock face.
//! A bore on a curved support needs two closed rims
//! on one sphere (two faces in all), cylinder or cone (at most four
//! faces, all others planar). A cylindrical notch can close again on
//! an extrusion with just two end planes and two planar neighbours of
//! the notch between them.
//!
//! The rule for a planar end moved past a parallel shoulder holds for
//! these direct moves of a solid, in both directions. The end keeps its
//! own footprint, swept the whole way: growing the solid it adds that
//! sweep (row PF7508), pulled back into the stock it cuts it (row PF7643,
//! ruling D129). The shoulder it passes, which nobody picked, stays. They
//! are one face only where the two are level. Pulled back it cuts its own
//! lump alone, and plane walls that lean run on, so the section changes.
//! A pull that would part its lump and meets only the far side of it is
//! refused here, `Separates`, as the local move refuses it. The face
//! offset returns the pieces, and so do both where the end passes a
//! shoulder on the way.
//!
//! A single bore may cross straight or circular risers and open corners
//! in stock with a common interior section (up to two supports at
//! each height). A partially exposed
//! floor keeps its depth when the wall moves across the step.
//! A planar patch whose stationary sides meet in one ridge or
//! apex is healed when the parallel motion reaches that event.
//! On a round bar with square ends, a shallow side flat can lose
//! or recover a chord at either end, or disappear at the last one.
//! Other flats must stay clear of its sweep.
//! Two flats that meet in an edge part where a move takes that edge out of
//! the wall, and the wall stands between them again (`end::corner`). By
//! convention that holds for a wall known to go more than half way round;
//! with a shorter one the corner stays square, as on a plate with a bulged
//! end.
//! A cap that passes a whole conical band (a chamfer or a countersink)
//! goes on along the cylinder behind it, short of its far rim (`rim`).
//! The end of a blend round a cylinder, standing at the corner of a wall
//! and moved along the blend, stops on the cylinder (`blend_end`).
//! On a cylindrical bar with one or two conical bevels, a lateral
//! translation can take part of a bevel off the cap and back again.
//! Other inputs go to the local operator.
//!
//! Changes are relative to the original body, including re-created faces.
//! Use `done.changes.faces.kept(old)` to follow an old face through an
//! edit. The list can be empty or contain several pieces. Brand new
//! intersections need not correspond to any original edge.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Brep, EdgeId, Entity, FaceId, Origin, Origins,
    op::{Closure, Cx, Done},
};
use scx_local::{
    EndsPassed, Goes, LocalRefusal, Motion, MoveOptions, MoveRefusal, Moved, MovedChamfers,
    PastEnd, ReplaceRefusal,
};
use scx_num::{
    expansion::{Expansion, difference3, dot3, vec3},
    math::Affine,
    units::{Length, Resolution},
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

use crate::OffsetError;
use crate::blends::Relied;
use crate::breakthrough::Read;
use crate::error::something_left;

pub(crate) mod along;
pub(crate) mod blend_end;
mod eccentric;
mod end;
pub(crate) mod feature;
mod lip;
mod overrun;
pub(crate) mod pull;
mod return_bevel;
mod rim;
mod s_step;
mod separated;
pub(crate) mod shoulder;
mod slide;
mod step_bevel;
mod vanish;
mod window;

/// Move a selection as one operation, preserving the sizes of recognised
/// adjacent rounds. Use the same input for each sample of a drag.
/// A plane moved rigidly with a round on it is the edit that puts both on the moved surfaces, as
/// [`replace_faces`] takes it.
/// The exception is a round that runs smoothly into the next one with no wall between (an S). Moved with
/// its flat it does not go rigidly: it keeps its radius and rolls on the next round, or slides down the wall that
/// opens. That holds where the move, taken on the round, is the flat's move along its normal and a slide along
/// the round's own axis. A round of an S asked to go across its axis too is put there or refused, and never
/// moved by less than was asked.
/// A closed sheet that records the space it encloses moves as that space's solid, and stays a sheet
/// ([`scx_local::with_sheet_filled`]).
/// Each round or pole of a mixed corner picked with a support must follow the rigid
/// motion itself. A nonzero normal offset of the singular corner
/// has no certified replacement. Select the supports to reblend it.
///
/// # Errors
///
/// Invalid picks and unsupported changes are refused. A blend that cannot
/// be rebuilt at its size, an undecidable intersection, cancellation and
/// exhaustion are reported to the caller.
///
/// A face used up on the way, and an end asked for that is not reached, is said once for each
/// event (`FaceUsedUp`, `EndedShort`, row `PF7500`). A flat face that goes past the end of one beside it stops there, and
/// `StoppedAtEnd` names what stays ([`PastEnd::Stop`]). **To make a saved feature again that was made before there was a
/// choice, call [`move_faces_with`] with [`PastEnd::AsBefore`]:** this function may give it another shape. A face that a flat one went past and left
/// where it was is said too (`LeftStanding`, row `PF8520`), and so is one whose end it ran on past
/// (`EndRunsOn`, row `PF10599`), and a part of a face that went at once (`PartOfFaceGone`, row
/// `PF13033`). The reading for `EndRunsOn` has a grant of its own, 20,000 units, which is
/// outside the work reported; where it ends early `EndRunsOnUnread` says so. A point at which the body
/// now touches itself alone is said last (`Pinched`, row `PF11185`).
pub fn move_faces(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    move_faces_with(body, faces, by, MoveOptions::default(), cx)
}

/// [`move_faces`], a flat face that goes past the end of one beside it reaching there as far as the
/// [`PastEnd`] of `options` says; its choice at a plate has no say here. A feature saves the choice with it; one saved before there was a choice is [`PastEnd::AsBefore`].
///
/// # Errors
///
/// As [`move_faces`], and [`MoveRefusal::PastFold`] where the cut through past an end
/// ([`PastEnd::CutThrough`]) is not made.
pub fn move_faces_with(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    options: impl Into<MoveOptions>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let options = options.into();
    scx_local::with_sheet_filled(body, cx, OffsetError::Local, |body, cx| {
        moved(body, faces, by, options, cx)
    })
}

/// [`move_faces_with`] of a body that says where its material is.
fn moved(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    options: MoveOptions,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let mut budget = cx.budget();
    let along = Along::read(body, faces, by, options, &mut budget, cx);
    let looked = budget.used();
    if looked == 0 {
        return moved_along(body, faces, by, options, along?, cx);
    }
    // The move has what the look left.
    let made = along.and_then(|along| {
        cx.metered(&mut budget, |cx| {
            moved_along(body, faces, by, options, along, cx)
        })
    });
    with_look(made, looked, cx)
}

/// `made` with the work `looked` of the look at the strips, which was done before it.
pub(crate) fn with_look<K>(
    made: Result<Done<K>, OffsetError>,
    looked: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, OffsetError> {
    cx.scratch.note_charged(looked);
    match made {
        Ok(mut done) => {
            done.report.extend(scx_brep::op::Report::empty(looked));
            Ok(done)
        }
        Err(e) => {
            cx.scratch.note_unreported(looked);
            Err(e)
        }
    }
}

/// [`moved`] with the strips that go along.
fn moved_along(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    options: MoveOptions,
    mut along: Along,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    // Where each face goes one distance, the strips too, the move is the offset by these.
    if let Some(kept) = along.offsets.take()
        && let Some(asks) = kept.outs.clone()
    {
        let way = (crate::Join::Extend, options);
        return crate::join::offset_beside(body, &asks, kept, way, cx).map(Done::kind);
    }
    let request = along.request(by);
    let all = along.faces.as_slice();
    let ask = |i| ask(body, all, request, i);
    let mut ends = EndsPassed::read(body, (all.len(), ask), options.past_end, cx)
        .map_err(OffsetError::of_read)?;
    let done = offset_noted(
        edit_within(body, all, request, &mut ends, cx).map_err(|e| e.no_room_for(&along.strips))?,
        body,
        faces,
        by,
    );
    let done = crate::shells_meet::apart(body, done, cx)?;
    let done = crate::blends::no_foot_left(body, done, cx)?;
    let done = done.say_used_up(body, faces, || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)
    })?;
    let mut done = with_unclear(done, along.unclear.clone());
    size_kept(&mut done, (&along.strips, &along.stored), cx)?;
    if all.len() > faces.len() {
        let report = &done.report;
        let work = report.work;
        let read = ends.none_where_all_stays(body, &done, all, cx);
        if read.is_err() {
            cx.scratch.note_unreported(work);
        }
        read.map_err(OffsetError::of_read)?;
    }
    said(done, body, (all, request), ends, cx)
}

/// `done` with what is said of the strips that kept their planes.
pub(crate) fn with_unclear<K>(mut done: Done<K>, unclear: Vec<scx_brep::op::Warning>) -> Done<K> {
    if !unclear.is_empty() {
        done.report.warnings.extend(unclear);
        done.report.warnings.sort();
    }
    done
}

/// The faces of a move with the chamfers that go along ([`scx_local::kept_strips`]).
struct Along {
    /// The faces picked, and the strips after them.
    faces: Vec<FaceId>,
    /// The one translation of them all, where there is one in place of the motion asked for.
    way: Option<Vec3>,
    /// Else the surface of each of them.
    onto: Vec<(FaceId, Surface)>,
    unclear: Vec<scx_brep::op::Warning>,
    strips: Vec<scx_local::KeptStrip>,
    /// The strips of chains stored as blends, which the move of the faces carries on.
    stored: Vec<scx_local::StoredStrip>,
    /// All of it, where the faces and the strips each go one distance.
    offsets: Option<scx_local::KeptStrips>,
}

/// Refuses a move in which one of `strips` didn't keep its size ([`scx_local::kept_their_size`]), or one of the `stored`
/// ([`scx_local::stored_kept_their_size`]); the look is the move's work.
pub(crate) fn size_kept<K>(
    done: &mut Done<K>,
    (strips, stored): (&[scx_local::KeptStrip], &[scx_local::StoredStrip]),
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    if strips.is_empty() && stored.is_empty() {
        return Ok(());
    }
    let mut budget = cx.budget();
    let report = &mut done.report;
    budget.record(report.work);
    let before = budget.used();
    let made = (&done.body, &done.changes);
    let kept = scx_local::kept_their_size(made, strips, &mut budget, cx.stop)
        .and_then(|()| scx_local::stored_kept_their_size(made, stored, &mut budget, cx.stop));
    let spent = budget.used() - before;
    cx.scratch.note_charged(spent);
    report.extend(scx_brep::op::Report::empty(spent));
    if kept.is_err() {
        cx.scratch.note_unreported(report.work);
    }
    kept.map_err(OffsetError::of_step)?;
    scx_local::owe_reading(done, strips, cx);
    Ok(())
}

impl Along {
    fn read(
        body: &Brep,
        faces: &[FaceId],
        by: Motion,
        options: MoveOptions,
        budget: &mut scx_num::budget::Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let mut along = Self {
            faces: faces.to_vec(),
            way: None,
            onto: Vec::new(),
            unclear: Vec::new(),
            strips: Vec::new(),
            stored: Vec::new(),
            offsets: None,
        };
        if options.chamfers != MovedChamfers::KeepSize || !by.goes_anywhere() {
            return Ok(along);
        }
        let asks: Vec<_> = faces.iter().map(|&f| (f, by)).collect();
        let kept = scx_local::kept_strips(body, &asks, budget, cx).map_err(OffsetError::of_step)?;
        if !kept.strips.is_empty()
            && kept.outs.is_some()
            && kept.strips.iter().all(|s| s.out.is_some())
        {
            along.faces.extend(kept.strips.iter().map(|s| s.face));
            along.offsets = Some(kept);
            return Ok(along);
        }
        along.unclear = kept.unclear;
        along.stored = kept.stored;
        if kept.strips.is_empty() {
            return Ok(along);
        }
        along.way = kept.way;
        along.faces.extend(kept.strips.iter().map(|s| s.face));
        if kept.way.is_none() {
            for &f in faces {
                let to = scx_local::moved_surface(body, f, by, budget, cx)
                    .map_err(OffsetError::of_step)?;
                along.onto.push((f, to));
            }
            let strips = kept.strips.iter().map(|s| (s.face, s.to.clone()));
            along.onto.extend(strips);
        }
        along.strips = kept.strips;
        Ok(along)
    }

    fn request(&self, by: Motion) -> Request<'_> {
        if self.onto.is_empty() {
            Request::Motion(self.way.map_or(by, Motion::Translate))
        } else {
            Request::Supports(&self.onto)
        }
    }
}

/// Delete the selected faces and heal the opening. A complete corner
/// round with both its end patches is removed between the two rims.
/// A bevel across the end arc of a round takes both of its
/// triangular ends with it when they close on the tangent walls, and a
/// chord chamfer there each end that closes. Each one not picked is
/// said ([`scx_brep::op::WarningKind::FaceUsedUp`], or
/// [`EndWentWithBlend`](scx_brep::op::WarningKind::EndWentWithBlend)
/// where it is the chamfer's own flat end). An end not shown
/// to be closed over whole (a hole or an edge more of its own, a part
/// that reaches past the round) is not taken, and where the heal fails
/// there the refusal names it.
///
/// # Errors
///
/// Invalid picks, failed closure or a rim which cannot be restored
/// on both supports are refused. Cancellation and work limits apply.
pub fn delete_faces(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    validate(body, faces, cx)?;
    evaluate(cx, |cx| crate::blends::heal_picked(body, faces, cx))
}

/// Replace supports together. A hinge edit supplies the new plane through
/// the fixed hinge and the moved edge. Its old finite boundary is not a
/// limit on the extension of the adjacent faces. A cylinder supplied
/// with its plane in a closed chain of rounds sets the new radius.
/// This also holds at an open mitre if both plane contacts are preserved.
/// The rebuilt round must lie on that cylinder. Otherwise an open
/// round goes where its cylinder is put, as any other face: it is cut
/// at a wall it no longer touches, or a step closes the gap between
/// them. An isolated convex round is spent when its whole contact
/// with the carried plane passes the other wall between its flat ends,
/// or stands inside it by less than the resolution.
/// If a mixed corner is selected with a support, its full
/// replacement surface must agree with the corner rebuilt on the
/// selected supports.
///
/// A flat face that goes past the end of one beside it stops there ([`PastEnd::Stop`]). To make a saved
/// feature again that was made before there was a choice, call [`replace_faces_with`] with
/// [`PastEnd::AsBefore`].
///
/// A face that passes a second stop is refused on the operation's budget (row PF11267). The reading for
/// `EndRunsOn` has a grant of its own, 20,000 units, which is outside the work reported; where it ends
/// early `EndRunsOnUnread` says so.
///
/// # Errors
///
/// As for [`move_faces`]. Repeated picks are rejected.
pub fn replace_faces(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    replace_faces_with(body, with, PastEnd::Stop, cx)
}

/// [`replace_faces`], a flat face that goes past the end of one beside it reaching there as far as the
/// [`PastEnd`] of `options` says ([`move_faces_with`]).
///
/// # Errors
///
/// As [`move_faces_with`]. Repeated picks are rejected.
pub fn replace_faces_with(
    body: &Brep,
    with: &[(FaceId, Surface)],
    options: impl Into<MoveOptions>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let ids: Vec<_> = with.iter().map(|(id, _)| *id).collect();
    let request = Request::Supports(with);
    let ask = |i| ask(body, &ids, request, i);
    let mut ends = EndsPassed::read(body, (ids.len(), ask), options.into().past_end, cx)
        .map_err(OffsetError::of_read)?;
    let done =
        crate::shells_meet::apart(body, edit_within(body, &ids, request, &mut ends, cx)?, cx)?;
    let done = crate::blends::no_foot_left(body, done, cx)?;
    let done = done.say_used_up(body, &ids, || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)
    })?;
    said(done, body, (&ids, request), ends, cx)
}

/// The faces `first` of `faces` edited by `request`, and then the others on what that makes
/// ([`scx_local::Unbevelled::first`]).
fn after(
    body: &Brep,
    faces: &[FaceId],
    first: &BTreeSet<FaceId>,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    if first.is_empty() {
        return bare(body, faces, request, cx);
    }
    let mut budget = cx.budget();
    let mut to = BTreeMap::new();
    if let Request::Supports(with) = request {
        for (f, with) in with {
            tick(cx, &mut budget)?;
            to.insert(*f, with);
        }
    }
    // Each face as it is now, and as it was picked: its support is looked up once.
    let step = |body: &Brep,
                on: &[(FaceId, FaceId)],
                budget: &mut scx_num::budget::Budget,
                cx: &mut Cx<'_>| {
        let ids: Vec<FaceId> = on.iter().map(|f| f.0).collect();
        let mut with: Vec<(FaceId, Surface)> = Vec::new();
        for (now, was) in on {
            tick(cx, budget)?;
            if let Some(&to) = to.get(was) {
                with.push((*now, to.clone()));
            }
        }
        let request = match request {
            Request::Motion(by) => Request::Motion(by),
            Request::Supports(_) => Request::Supports(&with),
        };
        stage(
            cx,
            budget,
            |cx| bare(body, &ids, request, cx),
            |d| Some(&d.report),
        )
    };
    let (mut one, mut rest) = (Vec::new(), Vec::new());
    for &f in faces {
        tick(cx, &mut budget)?;
        if first.contains(&f) {
            one.push((f, f));
        } else {
            rest.push(f);
        }
    }
    let done = step(body, &one, &mut budget, cx)?;
    let rest =
        scx_local::went(&done.changes, rest, &mut budget, cx).map_err(OffsetError::of_step)?;
    if rest.is_empty() {
        return Ok(done);
    }
    let next = step(&done.body, &rest, &mut budget, cx)?;
    Ok(done.then(next))
}

/// The flat faces of `asks` each moved out by its distance as [`replace_faces`] has it, nothing said yet of
/// what was used up or left standing, for an offset that follows the direct move's rule. `None` if one
/// is not flat.
pub(crate) fn flats_out(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let to = |&(f, d): &(FaceId, Length)| {
        let face = body.face(f)?;
        let (_, out) = crate::thin::outward_plane(face)?;
        let by = Affine::translation(out * d.mm());
        Some((f, face.surface().transformed(&by).ok()?.0))
    };
    let Some(with) = asks.iter().map(to).collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    let ids: Vec<_> = asks.iter().map(|a| a.0).collect();
    edit(body, &ids, Request::Supports(&with), &mut Vec::new(), cx).map(Some)
}

/// The edit of `faces` by `request`, stopped at `ends` where it goes past any.
fn edit_within(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    ends: &mut EndsPassed,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let make = |cx: &mut Cx<'_>| edit(body, faces, request, &mut Vec::new(), cx);
    ends.settle(body, make, OffsetError::may_stop, cx)
        .map_err(OffsetError::of_step)?
}

/// The face at `i` of `faces`, and where `request` takes it.
fn ask(body: &Brep, faces: &[FaceId], request: Request<'_>, i: usize) -> Option<(FaceId, Goes)> {
    match request {
        Request::Motion(by) => {
            let f = *faces.get(i)?;
            let goes = |f| Goes::of(f, by);
            Some((f, body.face(f).map_or(Goes::Somewhere, goes)))
        }
        Request::Supports(with) => with.get(i).map(|(f, to)| (*f, Goes::Onto(to.clone()))),
    }
}

/// Where `request` takes each of `faces`.
fn asked(body: &Brep, faces: &[FaceId], request: Request<'_>) -> Vec<(FaceId, Goes)> {
    let n = match request {
        Request::Motion(_) => faces.len(),
        Request::Supports(with) => with.len(),
    };
    (0..n)
        .filter_map(|i| ask(body, faces, request, i))
        .collect()
}

/// `done`, the edit of `faces` by `request`, with the faces they went past and left standing
/// said ([`scx_local::say_left_standing`]), those whose end they ran on past
/// ([`scx_local::say_runs_on`]), and each point at which the body touches itself alone and `body`
/// did not, as an offset and a Boolean say it ([`Done::say_pinched`], row PF11185).
fn said(
    done: Done<Moved>,
    body: &Brep,
    (faces, request): (&[FaceId], Request<'_>),
    ends: EndsPassed,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let asks = asked(body, faces, request);
    // What stays has one word, and that a face was left standing goes first.
    let done = scx_local::say_left_standing(done, body, &asks, cx);
    let done = ends.said(done);
    let done = scx_local::say_part_gone(done, body, &asks, cx).map_err(OffsetError::of_read)?;
    let done = scx_local::say_runs_on(done, body, &asks, cx).map_err(OffsetError::of_read)?;
    Ok(done.say_pinched(&[body]))
}

#[derive(Clone, Copy)]
enum Request<'a> {
    Motion(Motion),
    Supports(&'a [(FaceId, Surface)]),
}

/// Some constructors charge scratch, others return their spend in
/// the report. Account for the part of the report not already charged
/// before handing the remaining allowance to the next stage.
pub(crate) fn stage<T, K>(
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
    op: impl FnOnce(&mut Cx<'_>) -> Result<T, OffsetError>,
    report: impl FnOnce(&T) -> Option<&scx_brep::op::Report<K>>,
) -> Result<T, OffsetError> {
    use scx_local::{LocalDefect, LocalError};

    let before = budget.used();
    // A projection inside a local edit can hit the reduced allowance
    // before the edit returns a report. Keep the stop distinct from a
    // geometric defect, just as when charging the report below.
    let out = cx.metered(budget, op).map_err(|e| match e {
        OffsetError::Local(LocalError::Defect(
            LocalDefect::Surface(scx_surface::SurfaceError::Exhausted(_))
            | LocalDefect::Curve(scx_curve::CurveError::Exhausted(_)),
        )) => OffsetError::Exhausted,
        other => other,
    })?;
    // Borrow the full report. The caller retains the step for Done::then,
    // including its warnings, skipped items and accuracy raises.
    let work = report(&out).map_or(0, |r| r.work);
    let extra = work.saturating_sub(budget.used() - before);
    cx.scratch.note_charged(extra);
    budget.charge(extra).map_err(|_| OffsetError::Exhausted)?;
    Ok(out)
}

/// What `by` puts `faces` on, where it is rigid and they are flats with cylinders among them:
/// the edit [`replace_chain`] may take. `None` for any other pick, and where a surface has no
/// image, which the move itself refuses by name.
fn with_round(body: &Brep, faces: &[FaceId], by: Motion) -> Option<Vec<(FaceId, Surface)>> {
    let is = |of: fn(&Surface) -> bool| {
        let surface = |&f: &FaceId| body.face(f).map(scx_brep::Face::surface);
        faces.iter().filter_map(surface).any(of)
    };
    if !is(|s| matches!(s, Surface::Plane(_))) || !is(|s| matches!(s, Surface::Cylinder(_))) {
        return None;
    }
    let map = by.rigid()?;
    let to = |&f: &FaceId| Some((f, body.face(f)?.surface().transformed(&map).ok()?.0));
    faces.iter().map(to).collect()
}

/// The edit, with what the walls built were held to left in `noted` ([`Relied::hold_noted`]).
fn edit(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    validate(body, faces, cx)?;
    evaluate(cx, |cx| {
        // A cut on a single torus is not a fillet. Its sides part along the normal.
        if let (&[face], Request::Motion(Motion::Offset(distance))) = (faces, request)
            && let Some(done) = crate::ring_step::one(body, face, distance, cx)?
        {
            return Ok(followed(done.kind()));
        }
        let mut budget = cx.budget();
        let aside = cx.metered(&mut budget, |cx| {
            crate::blends::Aside::off(body, faces, &[], cx)
        })?;
        if let Some(aside) = aside {
            return cx.metered(&mut budget, |cx| {
                let mut inner = Vec::new();
                let out = aside.back(body, scx_local::Offsetting::Faces, cx, |b, cx| {
                    edit(b, faces, request, &mut inner, cx).map(Some)
                })?;
                aside.hold(inner, noted, out, cx)
            });
        }
        let corner = crate::blends::named_corner(body, faces);
        if let Some((named, rest)) = &corner {
            match request {
                Request::Motion(by) => {
                    let targets = corner_targets(body, named, rest, by, cx, &mut budget)?;
                    let turn = cx
                        .metered(&mut budget, |cx| {
                            let mut stays =
                                |f: FaceId, cx: &mut Cx<'_>| stands(body, f, request, cx);
                            crate::blends::prepare_turn(body, rest, &[], &mut stays, cx)
                        })?
                        .ok_or_else(|| {
                            named
                                .first()
                                .copied()
                                .map_or_else(|| topology(faces), invalid_corner)
                        })?;
                    let relied = cx.metered(&mut budget, |cx| {
                        all_follow(body, rest, Some(&turn), request, cx)
                    })?;
                    let out = cx.metered(&mut budget, |cx| {
                        let out = turn.once(body, cx, |b, cx| bare(b, rest, request, cx))?;
                        Relied::hold_noted(relied, noted, out, cx)
                    })?;
                    return check_targets(out, &targets, cx, &mut budget);
                }
                Request::Supports(with) => {
                    for (id, target) in with.iter().filter(|(id, _)| named.contains(id)) {
                        crate::blends::require_reach(body, *id, rest, target, cx, &mut budget)?;
                    }
                }
            }
        }
        let corner = corner.as_ref().map_or(&[][..], |(ids, _)| ids.as_slice());
        let mut across = None;
        if let Request::Motion(by) = request {
            match cx.metered(&mut budget, |cx| s_step::s_step(body, faces, by, cx))? {
                s_step::Answer::Made(done) => return Ok(*done),
                s_step::Answer::Other => {}
                s_step::Answer::Across(round) => across = Some(round),
            }
        }
        cx.metered(&mut budget, |cx| {
            general(body, (faces, corner), request, noted, cx)
        })
        .map_err(|e| match across {
            Some(round) => s_step::torn(round, e),
            None => e,
        })
    })
}

/// [`edit`] of `faces`, the rounds named with a corner in `corner`, that no corner and no S answers for.
fn general(
    body: &Brep,
    (faces, corner): (&[FaceId], &[FaceId]),
    request: Request<'_>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let mut budget = cx.budget();
    // A rigid motion of a plane and a round on it is the same edit as the two surfaces it
    // puts them on, and takes the same route (row PF9433).
    let carried = match request {
        Request::Motion(by) => with_round(body, faces, by),
        Request::Supports(_) => None,
    };
    let (with, by) = match request {
        Request::Supports(with) => (Some(with), None),
        Request::Motion(by) => (carried.as_deref(), Some(by)),
    };
    if let Some(with) = with {
        match cx.metered(&mut budget, |cx| {
            replace_chain(body, (with, by), corner, noted, cx)
        })? {
            Chain::Built(out) => return Ok(*out),
            Chain::Faces(hair) => {
                return cx.metered(&mut budget, |cx| each(body, (faces, with), hair, noted, cx));
            }
            Chain::Not => {}
        }
    }
    cx.metered(&mut budget, |cx| as_faces(body, faces, request, noted, cx))
}

/// `faces` changed as `request` says, no run of rounds among them: the rounds beside them follow.
fn as_faces(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let mut budget = cx.budget();
    if let Some(done) = cx.metered(&mut budget, |cx| {
        slide::slide(body, faces, request, &[], cx)
    })? {
        return Ok(done);
    }
    let step = |b: &Brep, cx: &mut Cx<'_>| bare(b, faces, request, cx);

    let turn = cx.metered(&mut budget, |cx| {
        let mut stays = |f: FaceId, cx: &mut Cx<'_>| stands(body, f, request, cx);
        let turn = crate::blends::prepare_turn(body, faces, &[], &mut stays, cx)?;
        let relied = all_follow(body, faces, turn.as_ref(), request, cx)?;
        Ok((turn, relied))
    })?;
    let (turn, relied) = turn;
    let recut = cx.metered(&mut budget, |cx| {
        recut(body, faces, turn.as_ref(), request, cx)
    })?;
    cx.metered(&mut budget, |cx| {
        let out = match (recut, turn) {
            (Some(recut), _) => recut.build(body, faces, cx, step)?,
            (None, Some(turn)) => turn.once(body, cx, step)?,
            (None, None) => step(body, cx)?,
        };
        Relied::hold_noted(relied, noted, out, cx)
    })
}

/// `faces` put on their new surfaces `with`, each by itself ([`Chain::Faces`]). A `hair`, a round of
/// which a strip about as wide as the resolution is left, may not cross what stands beside it, nor
/// itself.
fn each(
    body: &Brep,
    (faces, with): (&[FaceId], &[(FaceId, Surface)]),
    hair: Option<overrun::Hair>,
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let mut budget = cx.budget();
    let put = hair.as_ref().and_then(|h| Some((h.round, h.put.clone()?)));
    let moved = put.map(|(round, to)| {
        let mut with = with.to_vec();
        for w in with.iter_mut().filter(|w| w.0 == round) {
            w.1 = to.clone();
        }
        with
    });
    let request = Request::Supports(moved.as_deref().unwrap_or(with));
    let made = cx.metered(&mut budget, |cx| as_faces(body, faces, request, noted, cx))?;
    if let Some(hair) = hair {
        hair_clear(hair.round, faces, &made, &mut budget, cx)?;
    }
    Ok(made)
}

/// Asks whether the `round`, of which the edit of `faces` leaves a strip about as wide as the resolution, crosses
/// another face of `made` ([`hairs_stand`]) or an edge of its own or of a face beside it: a wedge that wide at its one
/// end alone may lie on its own other edge.
///
/// # Errors
///
/// As [`hairs_stand`]: a reading that ran out of its grant is no answer.
// perf: only with a hair left; the round's edges against those of the faces beside it, once.
fn hair_clear(
    round: FaceId,
    faces: &[FaceId],
    made: &Done<Moved>,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    hairs_stand(&[round], &asks, made, budget, cx)?;
    for strip in made.changes.faces.kept(round) {
        let Some(strip) = made.body.face(strip) else {
            continue;
        };
        let used = budget.used();
        let found = scx_check::loops_cross_beside(&made.body, strip, budget, cx.stop);
        cx.scratch.note_charged(budget.used() - used);
        let (list, _) = found.map_err(|e| match e {
            scx_check::CheckError::Cancelled => OffsetError::Stopped,
            _ => OffsetError::Exhausted,
        })?;
        if !list.is_empty() {
            return Err(crate::between::closes(Some(round), &asks));
        }
    }
    Ok(())
}

/// What [`replace_chain`] made of an edit.
enum Chain {
    /// The run came off and went back on.
    Built(Box<Done<Moved>>),
    /// A run, one of whose named rounds cannot come off with it: every named face is put on its
    /// new surface by itself, a rigid motion too (row PF9819). Of the round given, if any, a strip
    /// about as wide as the resolution is left, and what is built is held to it ([`hairs_stand`]).
    Faces(Option<overrun::Hair>),
    /// No run.
    Not,
}

/// Refuse an edit of `faces` that would leave a round of one of them where it is, the round not
/// among those of `turn` ([`crate::blends::left_behind`], row PF9819).
fn all_follow(
    body: &Brep,
    faces: &[FaceId],
    turn: Option<&crate::blends::Turn>,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Relied>, OffsetError> {
    let left = crate::blends::left_behind(body, faces, turn, cx)?;
    none_left(body, faces, &left, request, cx)
}

/// The same for what is already read. A face that stays in its own plane leaves its rounds where
/// they belong, and a named round cut clear of its mitre is moved as any other face. What that rests
/// on is for the caller to hold the built body to ([`Relied::hold`]).
fn none_left(
    body: &Brep,
    faces: &[FaceId],
    left: &crate::blends::LeftBehind,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Relied>, OffsetError> {
    let mut budget = cx.budget();
    let mut relied = left.relied.clone();
    let unread = |round| Err(crate::blends::unsupported(round, crate::BlendWhy::Unread));
    for &(round, side) in &left.pairs {
        if !cx.metered(&mut budget, |cx| stands(body, side, request, cx))? {
            return unread(round);
        }
    }
    if left.on_edges.is_empty() && left.mitred.is_empty() {
        return Ok(relied);
    }
    let asked = crate::blends::charged(cx, &mut budget, |budget, stop| {
        picked(faces, request, budget, stop)
    })?;
    for (round, past) in &left.on_edges {
        for (&side, edges) in past {
            let holds = crate::blends::charged(cx, &mut budget, |budget, stop| {
                crate::between::read(budget, 1, stop)?;
                if !asked.contains_key(&side) {
                    return Ok(true);
                }
                let to = target(body, side, &asked, request);
                holds_edges(body, edges, to.as_ref(), budget, stop)
            })?;
            if !holds {
                return unread(*round);
            }
        }
    }
    for m in &left.mitred {
        let mut all = true;
        for &side in &m.rolls {
            all = all && cx.metered(&mut budget, |cx| stands(body, side, request, cx))?;
        }
        let to = |f| target(body, f, &asked, request);
        if all {
            continue;
        }
        match cx.metered(&mut budget, |cx| m.clears(body, &to, cx))? {
            Some(on) => relied.extend(on),
            None => return unread(m.round),
        }
    }
    Ok(relied)
}

/// The faces an edit names, each with the surface it is given, if any: a unit each.
fn picked<'a>(
    faces: &[FaceId],
    request: Request<'a>,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<BTreeMap<FaceId, Option<&'a Surface>>, OffsetError> {
    let mut out = BTreeMap::new();
    for &f in faces {
        crate::between::read(budget, 1, stop)?;
        out.insert(f, None);
    }
    if let Request::Supports(with) = request {
        for (f, to) in with {
            crate::between::read(budget, 1, stop)?;
            out.entry(*f).or_insert(None).get_or_insert(to);
        }
    }
    Ok(out)
}

/// What `request` puts the face `id` on, its own surface where it is none of those `asked`
/// ([`picked`]); `None` where that is not told here.
fn target(
    body: &Brep,
    id: FaceId,
    asked: &BTreeMap<FaceId, Option<&Surface>>,
    request: Request<'_>,
) -> Option<Surface> {
    let own = body.face(id)?.surface();
    match request {
        Request::Supports(_) => Some(asked.get(&id).copied().flatten().unwrap_or(own).clone()),
        Request::Motion(_) if !asked.contains_key(&id) => Some(own.clone()),
        Request::Motion(Motion::Offset(d)) => match own {
            Surface::Plane(s) => s.offset(d).ok().map(|v| Surface::Plane(v.0)),
            Surface::Cylinder(s) => s.offset(d).ok().map(|v| Surface::Cylinder(v.0)),
            _ => None,
        },
        Request::Motion(by) => own.transformed(&by.rigid()?).ok().map(|v| v.0),
    }
}

/// Whether `edges` lie on the plane `to`, all along ([`crate::blends::lie_on`]): a face that turns
/// about its own edge leaves what rests on the edge where it is. No other surface is read.
fn holds_edges(
    body: &Brep,
    edges: &[EdgeId],
    to: Option<&Surface>,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetError> {
    let Some(Surface::Plane(p)) = to else {
        return Ok(false);
    };
    let at = (p.frame().origin(), p.frame().z());
    crate::blends::lie_on(body, edges.iter().copied(), at, budget, stop)
}

/// [`stays`], charged to `cx`.
fn stands(
    body: &Brep,
    id: FaceId,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let mut budget = cx.budget();
    crate::blends::charged(cx, &mut budget, |budget, stop| {
        stays(body, id, request, budget, stop)
    })
}

/// Whether `request` leaves the plane face `id` on its plane. A move straight on is judged by the
/// translation alone ([`Motion::steps_off`], the rule the move goes by). Else every point of the face
/// is to be within the resolution's zone of where the plane goes. How far the plane moves is linear
/// over the face, its gradient the change of the normal, so it is most at the boundary, all of which
/// is read: a disc tilted about a diameter stays at the ends of that diameter alone.
fn stays(
    body: &Brep,
    id: FaceId,
    request: Request<'_>,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetError> {
    let Some(face) = body.face(id) else {
        return Ok(false);
    };
    let target = match request {
        Request::Supports(with) => with.iter().find(|(f, _)| *f == id).map(|(_, s)| s.clone()),
        Request::Motion(by) => by
            .rigid()
            .and_then(|m| face.surface().transformed(&m).ok().map(|v| v.0)),
    };
    let (Surface::Plane(from), Some(Surface::Plane(to))) = (face.surface(), target) else {
        return Ok(false);
    };
    if let Request::Motion(by) = request
        && let Some(steps) = by.steps_off(face.surface(), body.resolution())
    {
        return Ok(!steps);
    }
    let Some(at) = face.uses().next().map(|u| u.start().point()) else {
        return Ok(false);
    };
    let zone = body.resolution().zone().mm();
    let n = from.frame().z().as_vec();
    let m = to.frame().z().as_vec();
    // the same plane may be given facing the other way
    let m = if n.dot(m) < 0. { m * -1. } else { m };
    let here = height_over(at, to.frame().origin(), m) - height_over(at, from.frame().origin(), n);
    let turn = m - n;
    if turn == Vec3::ZERO {
        return Ok(here.abs() <= zone);
    }
    let Some(axis) = turn.normalized() else {
        return Ok(false);
    };
    let edges = face.uses().map(scx_brep::Use::edge);
    let read = crate::blends::reach_of(edges, (at, axis), zone, budget, stop)?;
    Ok(read.is_some_and(|ends| {
        ends.iter()
            .all(|r| (here + turn.length() * r).abs() <= zone)
    }))
}

/// What the loop of a replaced plane says of a round beside it.
#[derive(Default)]
struct Rail {
    /// The whole loop is rails.
    closed: bool,
    /// The rail beside it in the loop is another round's.
    adjacent: bool,
}

/// The rounds with a rail on a replaced plane. A loop of rails stays
/// closed, and consecutive rails still meet at a mitre, after a change of
/// radius has split an equal-radius chain. Separated rails are not grouped
/// just because they occur on the same planar loop. Recognition below
/// distinguishes a round from an ordinary wall.
fn rail_candidates(body: &Brep, with: &[(FaceId, Surface)]) -> BTreeMap<FaceId, Rail> {
    let mut rounds = BTreeMap::<FaceId, Rail>::new();
    if !with.iter().any(|(_, s)| matches!(s, Surface::Cylinder(_))) {
        return rounds;
    }
    for (id, new) in with {
        let Some(face) = body.face(*id) else { continue };
        if !matches!(
            (face.surface(), new),
            (Surface::Plane(_), Surface::Plane(_))
        ) {
            continue;
        }
        for ring in face.loops() {
            let peers: Vec<_> = ring
                .uses()
                .map(|u| {
                    let edge = u.edge();
                    let other = edge.fins().find(|f| f.face != *id)?.face;
                    crate::blends::rules(body.face(other)?.surface(), edge.shape()).then_some(other)
                })
                .collect();
            let closed = peers.iter().all(Option::is_some);
            for (a, b) in peers.iter().zip(peers.iter().cycle().skip(1)) {
                if let Some(a) = *a {
                    rounds.entry(a).or_default();
                    if let Some(b) = *b
                        && a != b
                    {
                        for id in [a, b] {
                            let rail = rounds.entry(id).or_default();
                            rail.adjacent = true;
                            rail.closed |= closed;
                        }
                    }
                }
            }
        }
    }
    rounds
}

/// The rounds with a rail on the face `plane`.
fn ruled(body: &Brep, plane: FaceId) -> BTreeSet<FaceId> {
    let mut rounds = BTreeSet::new();
    let Some(face) = body.face(plane) else {
        return rounds;
    };
    for u in face.uses() {
        let edge = u.edge();
        if let Some(other) = edge.fins().find(|f| f.face != plane)
            && let Some(round) = body.face(other.face)
            && crate::blends::rules(round.surface(), edge.shape())
        {
            rounds.insert(other.face);
        }
    }
    rounds
}

// After a side edit, unequal radii can separate the selected round
// from the chain on the stationary plane. Collect on that plane too,
// without moving it. Only use a single uninterrupted run, so unrelated
// curved features are never pulled into the edit through a common lid.
fn shared_run(body: &Brep, plane: FaceId, round: FaceId) -> bool {
    let Some(face) = body.face(plane) else {
        return false;
    };
    let mut loops = face.loops();
    let Some(ring) = loops.next() else {
        return false;
    };
    if loops.next().is_some() || !matches!(face.surface(), Surface::Plane(_)) {
        return false;
    }
    let (mut selected, mut neighbour) = (false, false);
    let mut starts = 0;
    let mut previous = false;
    let mut first = false;
    for (i, u) in ring.uses().enumerate() {
        let edge = u.edge();
        let Some(peer) = edge
            .fins()
            .find(|f| f.face != plane)
            .and_then(|f| body.face(f.face))
        else {
            return false;
        };
        let rail = match peer.surface() {
            Surface::Plane(_) => false,
            Surface::Cylinder(_) if crate::blends::rules(peer.surface(), edge.shape()) => {
                selected |= peer.id() == round;
                neighbour |= peer.id() != round;
                true
            }
            _ => return false,
        };
        if i == 0 {
            first = rail;
        } else if rail && !previous {
            starts += 1;
        }
        previous = rail;
    }
    selected && neighbour && starts + usize::from(first && !previous) <= 1
}

/// `(p - o) n`, exact.
fn product(p: f64, o: f64, n: f64) -> Expansion {
    Expansion::difference(p, o).mul(&Expansion::of(n))
}

/// `(p - o) . n`, its differences and products exact and the sum rounded once: an origin far
/// off along the plane, whose own rounding is wider than the zone, takes nothing from it.
fn height_over(p: Point3, o: Point3, n: Vec3) -> f64 {
    let sum = product(p.x, o.x, n.x)
        .add(&product(p.y, o.y, n.y))
        .add(&product(p.z, o.z, n.z));
    sum.quotient(&Expansion::of(1.))
}

/// `(p - o) x d`, exact but for one rounding of each component, as [`height_over`]. For a unit
/// `d` its length is how far `p` stands from the line through `o` along `d`, however far off
/// `o` lies on it.
fn across(p: Point3, o: Point3, d: Vec3) -> Vec3 {
    let less = |a: Expansion, b: Expansion| a.sub(&b).quotient(&Expansion::of(1.));
    Vec3::new(
        less(product(p.y, o.y, d.z), product(p.z, o.z, d.y)),
        less(product(p.z, o.z, d.x), product(p.x, o.x, d.z)),
        less(product(p.x, o.x, d.y), product(p.y, o.y, d.x)),
    )
}

/// How far `p` stands from the axis of `cylinder`, by [`across`].
fn off_axis(p: Point3, cylinder: &scx_surface::Cylinder) -> f64 {
    let f = cylinder.frame();
    across(p, f.origin(), f.z().as_vec()).length()
}

/// Two points beside `cylinder`'s axis that the boundary of `face` lies between along it, read
/// to the zone and then widened by it. They are counted from the foot of a point of the face,
/// not from the axis' own origin, which may lie far off; how far each is from the axis is for
/// the caller to add ([`off_axis`]). `None` where an edge cannot be read.
fn axis_ends(
    face: scx_brep::Face<'_>,
    cylinder: &scx_surface::Cylinder,
    zone: f64,
) -> Option<[Point3; 2]> {
    let d = cylinder.frame().z();
    let p = face.uses().next()?.edge().start().point();
    let o = p - d
        .as_vec()
        .cross(across(p, cylinder.frame().origin(), d.as_vec()));
    let mut heights = scx_curve::AxialRange::new(o, d, zone)?;
    for edge in face.uses().map(scx_brep::Use::edge) {
        match edge.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => heights.add(curve, *interval)?,
            scx_brep::EdgeShape::Collapsed => heights.add_point(edge.start().point())?,
        }
    }
    let read = heights.extent().filter(|e| e.within_tolerance)?;
    let [lo, hi] = read.range;
    Some([lo - zone, hi + zone].map(|h| o + d.as_vec() * h))
}

/// Whether the round `face` lies on the cylinder `target` within the zone, all along. At one
/// height a point of the face stands off `target` by at most the distance between the axes
/// there, the difference of the radii, and what the angle between the axes takes from the
/// radius seen along `target`. The three share one zone, and the first is greatest at an end.
/// It is read as the distances of one point from both axes, added.
fn lies_on(face: scx_brep::Face<'_>, target: &scx_surface::Cylinder, res: Resolution) -> bool {
    let Surface::Cylinder(made) = face.surface() else {
        return false;
    };
    let zone = res.zone().mm();
    let Some(ends) = axis_ends(face, made, zone) else {
        return false;
    };
    let d = target.frame().z().as_vec();
    let sin = made.frame().z().as_vec().cross(d).length();
    let radius = made.radius().mm();
    // 1 - cos is at most sin^2 for axes less than a right angle apart.
    let rest = (radius - target.radius().mm()).abs() + radius * sin * sin;
    // Each end by itself: a distance that is no number is not within the zone.
    ends.iter()
        .all(|&p| off_axis(p, made) + off_axis(p, target) + rest <= zone)
}

// A cylinder that is explicitly placed off a support is a different
// edit. Leave that open-chain trim to ordinary face replacement. The
// round is rebuilt touching both supports at the radius asked for, so
// its axis is known here: at both ends of the round as it stands, the
// axis asked for must be within the zone of it, as `lies_on` asks of the
// face built.
fn keeps_rails(
    body: &Brep,
    round: FaceId,
    cylinder: &scx_surface::Cylinder,
    supports: &BTreeSet<FaceId>,
    targets: &[(FaceId, Surface)],
) -> bool {
    let zone = body.resolution().zone().mm();
    let plane = |id: &FaceId| {
        let surface = targets
            .iter()
            .find(|(i, _)| i == id)
            .map(|(_, s)| s)
            .or_else(|| body.face(*id).map(scx_brep::Face::surface));
        match surface {
            Some(Surface::Plane(p)) => Some((p.frame().origin(), p.frame().z().as_vec())),
            _ => None,
        }
    };
    let planes: Vec<_> = supports.iter().filter_map(plane).collect();
    let (&[(o, m), (p, n)], 2) = (planes.as_slice(), supports.len()) else {
        return false;
    };
    let along = cylinder.frame().z().as_vec();
    if [m, n]
        .iter()
        .any(|n| along.dot(*n).abs() > scx_local::TANGENT_ANGLE)
    {
        return false;
    }
    let Some(ends) = body.face(round).and_then(|f| axis_ends(f, cylinder, zone)) else {
        return false;
    };
    let radius = cylinder.radius().mm();
    let sin = m.cross(n).length();
    ends.iter().all(|&at| {
        // How much farther than the radius the axis stands from each plane, and the step across
        // it that takes both off.
        let (a, b) = (height_over(at, o, m), height_over(at, p, n));
        let (e, f) = (a - radius.copysign(a), b - radius.copysign(b));
        (n * e - m * f).length() / sin + off_axis(at, cylinder) <= zone
    })
}

fn invalid_corner(patch: FaceId) -> OffsetError {
    crate::blends::unsupported(patch, crate::BlendWhy::Supports)
}

// A corner rebuilt from its supports must still match the whole
// selected patch. One vertex or one contact curve is not sufficient.
fn check_corner(
    mut out: Done<Moved>,
    patch: FaceId,
    target: &Surface,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    let kept = out.changes.faces.kept(patch);
    let &[new] = kept.as_slice() else {
        return Err(invalid_corner(patch));
    };
    let f = out.body.face(new).ok_or_else(|| invalid_corner(patch))?;
    let before = budget.used();
    let agrees = if matches!(target, Surface::Procedural(_)) {
        crate::blends::same_roll(target, f.surface(), out.body.resolution().zone().mm())
    } else if let Surface::Cylinder(c) = target {
        lies_on(f, c, out.body.resolution())
    } else {
        crate::blends::same_patch(
            target,
            f.surface(),
            out.body.resolution().zone().mm(),
            cx,
            budget,
        )?
    };
    if !agrees {
        return Err(invalid_corner(patch));
    }
    out.report = out.report.plus_work(budget.used() - before);
    Ok(out)
}

fn check_targets(
    mut out: Done<Moved>,
    targets: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    for (id, s) in targets {
        out = check_corner(out, *id, s, cx, budget)?;
    }
    Ok(out)
}

fn corner_targets(
    body: &Brep,
    named: &[FaceId],
    rest: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Vec<(FaceId, Surface)>, OffsetError> {
    named
        .iter()
        .map(|&id| {
            let target = corner_target(body, id, by)?;
            crate::blends::require_reach(body, id, rest, &target, cx, budget)?;
            Ok((id, target))
        })
        .collect()
}

fn corner_target(body: &Brep, patch: FaceId, by: Motion) -> Result<Surface, OffsetError> {
    let original = body
        .face(patch)
        .ok_or_else(|| invalid_corner(patch))?
        .surface();
    let target = match by {
        Motion::Offset(d) if d.mm() == 0. => original.clone(),
        // There is no certified normal offset at a collapsed pole,
        // and its two rounds must retain their common radius.
        Motion::Offset(_) => {
            return Err(crate::blends::unsupported(patch, crate::BlendWhy::NotExact));
        }
        _ => {
            original
                .transformed(&by.rigid().ok_or_else(|| invalid_corner(patch))?)
                .map_err(|_| invalid_corner(patch))?
                .0
        }
    };
    Ok(target)
}

/// Named rounds and poles constrain the rebuilt corner. A named
/// cylinder at a mitre cannot stay behind when its
/// neighbours come off. Rebuild the chain on the new supports, then
/// check the whole cylinder: a radius alone does not fix its axis.
fn replace_chain(
    body: &Brep,
    (with, by): (&[(FaceId, Surface)], Option<Motion>),
    corner: &[FaceId],
    noted: &mut Vec<Relied>,
    cx: &mut Cx<'_>,
) -> Result<Chain, OffsetError> {
    let mut fixed = BTreeSet::new();
    let rails = rail_candidates(body, with);
    if rails.is_empty() && corner.is_empty() {
        return Ok(Chain::Not);
    }
    let mut budget = cx.budget();
    let mut constrained = BTreeSet::new();
    let (mut unread, mut chained) = (Vec::new(), BTreeMap::new());
    for (id, new) in with {
        let (Some(rail), Surface::Cylinder(c)) = (rails.get(id), new) else {
            continue;
        };
        if corner.contains(id)
            || !matches!(
                body.face(*id).map(scx_brep::Face::surface),
                Some(Surface::Cylinder(_))
            )
        {
            continue;
        }
        let scx_local::blend::Recognised::Found(chain) =
            cx.metered(&mut budget, |cx| crate::blends::identified(body, *id, cx))?
        else {
            unread.push(*id);
            continue;
        };
        let Some((_, supports)) = chain
            .faces()
            .iter()
            .zip(chain.supports())
            .find(|(f, _)| *f == id)
        else {
            continue;
        };
        if !rail.closed && chain.faces().len() == 1 && with.len() == 2 {
            tick(cx, &mut budget)?;
            match overrun::read(body, *id, supports, c, (with, by)) {
                Some(overrun::Reach::Trim(hair)) => return Ok(Chain::Faces(hair)),
                Some(overrun::Reach::Unplaced) => {
                    let asks: Vec<_> = with.iter().map(|w| (w.0, Length::ZERO)).collect();
                    return Err(crate::between::closes(Some(*id), &asks));
                }
                Some(overrun::Reach::Spent(wall, fixed)) => {
                    let done = cx.metered(&mut budget, |cx| {
                        overrun::sharpen(body, *id, wall, fixed, noted, cx)
                    })?;
                    return Ok(Chain::Built(Box::new(done)));
                }
                None => {}
            }
        }
        if !rail.closed && !keeps_rails(body, *id, c, supports, with) {
            continue;
        }
        // A mitre the replaced planes do not show lies on a support that stays put: another
        // round of the chain rests on it too, or the run on it does.
        let kept = || {
            supports
                .iter()
                .filter(|p| !with.iter().any(|(target, _)| target == *p))
        };
        let linked = || {
            let mut chained = chain.faces().iter().zip(chain.supports());
            chained.any(|(f, on)| f != id && kept().any(|p| on.contains(p)))
        };
        let mut plane = None;
        if !(rail.closed || rail.adjacent || linked()) {
            plane = kept().find(|&&p| shared_run(body, p, *id)).copied();
            if plane.is_none() {
                continue;
            }
        }
        // The rounds of an open run come off together. With another face where they heal (a
        // pin through a round of the run) that is not certain to be built, and
        // the cylinder is replaced as any other face. Read here, before either is tried.
        if !rail.closed {
            let mut run: BTreeSet<_> = chain.faces().iter().copied().collect();
            run.extend(rails.keys());
            run.extend(plane.iter().flat_map(|&p| ruled(body, p)));
            // An open run lies on one plane. Where other rounds stand on both supports of this
            // one (a rim round between rounded upright edges) and come off with it, they do so
            // a layer at a time, the run off the upright rounds it stops at. Mitred with them
            // they would all come off at once, which is not built, and the cylinder is replaced
            // as any other face (row PF9433).
            let shared = |p: &&FaceId| ruled(body, **p).iter().any(|f| f != id);
            let one_plane = || supports.iter().any(|&p| run.is_subset(&ruled(body, p)));
            if supports.iter().filter(shared).count() > 1
                && !one_plane()
                && !crate::blends::a_round_stops(body, &run, cx)?
            {
                continue;
            }
            if scx_local::stands_in_reach(body, &run.into_iter().collect::<Vec<_>>()) {
                continue;
            }
        }
        let on = chain.supports().iter().cloned();
        chained.extend(chain.faces().iter().copied().zip(on));
        fixed.extend(plane);
        constrained.insert(*id);
    }
    // A named round that a face beside it cuts along its rails is read as no round, and does not
    // come off with those it is mitred with. Where the cut reaches the mitre they would be put back
    // past it. None of them comes off then, and each is replaced as any other face (row PF9819).
    let mut run = Vec::new();
    let given = if chained.is_empty() && unread.is_empty() {
        BTreeMap::new()
    } else {
        crate::blends::charged(cx, &mut budget, |budget, stop| {
            picked(&[], Request::Supports(with), budget, stop)
        })?
    };
    for (&face, on) in &chained {
        let mut on = on.iter().copied();
        let (Some(a), Some(b), None) = (on.next(), on.next(), on.next()) else {
            continue;
        };
        let to = target(body, face, &given, Request::Supports(with));
        let radius = match to {
            Some(Surface::Cylinder(c)) => Some(c.radius()),
            _ => None,
        };
        run.push(crate::blends::Neighbour {
            face,
            supports: [a, b],
            radius,
        });
    }
    let planes = with
        .iter()
        .filter(|(_, new)| matches!(new, Surface::Plane(_)))
        .map(|(id, _)| *id);
    let planes: Vec<_> = planes.collect();
    let mut relied = Vec::new();
    for id in unread {
        let mitred = body.face(id).is_some_and(|f| {
            f.uses()
                .any(|u| u.edge().fins().any(|n| chained.contains_key(&n.face)))
        });
        let mut rolls = false;
        for &side in planes.iter().filter(|_| mitred) {
            rolls = rolls
                || cx.metered(&mut budget, |cx| {
                    crate::blends::rolls_on(body, id, side, &mut relied, cx)
                })?;
        }
        if !rolls {
            continue;
        }
        let faces: Vec<_> = std::iter::once(id).chain(planes.iter().copied()).collect();
        let read = cx.metered(&mut budget, |cx| {
            crate::blends::cut_at_mitre(body, &faces, &run, &mut relied, cx)
        })?;
        let to = |f| target(body, f, &given, Request::Supports(with));
        let clear = match &read[..] {
            [m] => cx.metered(&mut budget, |cx| m.clears(body, &to, cx))?,
            _ => None,
        };
        if let Some(on) = clear {
            relied.extend(on);
            continue;
        }
        if corner.is_empty() {
            return Ok(Chain::Faces(None));
        }
        return Err(crate::blends::unsupported(id, crate::BlendWhy::Unread));
    }
    constrained.extend(corner);
    let Some(&first) = constrained.first() else {
        return Ok(Chain::Not);
    };
    let remaining: Vec<_> = with
        .iter()
        .filter(|(id, _)| !constrained.contains(id))
        .cloned()
        .collect();
    let ids: Vec<_> = remaining.iter().map(|(id, _)| *id).collect();
    let mut collect = ids.clone();
    collect.extend(fixed);
    let invalid = |face| crate::blends::unsupported(face, crate::BlendWhy::Supports);
    let targets = || with.iter().filter(|(id, _)| constrained.contains(id));
    let turn = cx
        .metered(&mut budget, |cx| {
            let request = Request::Supports(&remaining);
            // one collected for its round alone is not asked to move
            let mut stays =
                |f: FaceId, cx: &mut Cx<'_>| Ok(!ids.contains(&f) || stands(body, f, request, cx)?);
            let mut turn = crate::blends::prepare_turn(body, &collect, &[], &mut stays, cx)?;
            // the radii they go back on at, by which a mitre is told
            for (id, s) in targets() {
                if !corner.contains(id)
                    && let Surface::Cylinder(c) = s
                    && let Some(turn) = &mut turn
                {
                    turn.set_radius(*id, c.radius())?;
                }
            }
            relied.extend(all_follow(body, &ids, turn.as_ref(), request, cx)?);
            Ok(turn)
        })?
        .ok_or_else(|| invalid(first))?;
    let mut out = cx.metered(&mut budget, |cx| {
        let out = turn.once(body, cx, |b, cx| {
            bare(b, &ids, Request::Supports(&remaining), cx)
        })?;
        Relied::hold_noted(relied, noted, out, cx)
    })?;
    for (id, s) in targets() {
        if corner.contains(id) {
            out = check_corner(out, *id, s, cx, &mut budget)?;
            continue;
        }
        let Surface::Cylinder(c) = s else {
            return Err(invalid(*id));
        };
        let on = |&f: &FaceId| {
            let face = out.body.face(f);
            face.is_some_and(|face| lies_on(face, c, body.resolution()))
        };
        let kept = out.changes.faces.kept(*id);
        if kept.is_empty() || !kept.iter().all(on) {
            return Err(invalid(*id));
        }
    }
    Ok(Chain::Built(Box::new(out)))
}

/// The budget covers exactly this call, including the final crossing
/// check. A prepared sample carries the heal's provenance and warnings
/// without charging its work again. Every edit of this module comes back
/// through here, so one that leaves nothing is refused here, read off the
/// body it made whatever route made it (row PF8394).
fn evaluate<K>(
    cx: &mut Cx<'_>,
    op: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let before = cx.scratch.charged();
    let mut made = something_left(op(cx)?)?;
    let report = &mut made.report;
    report.work = cx.scratch.charged().saturating_sub(before);
    // A last step may go past what the steps before it left: no edit succeeds past its limit.
    cx.budget()
        .charge(report.work)
        .map_err(|_| OffsetError::Exhausted)?;
    made.settle(cx.scratch, mark);
    Ok(made)
}

fn validate(body: &Brep, faces: &[FaceId], cx: &Cx<'_>) -> Result<(), OffsetError> {
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if faces.is_empty() {
        return Err(OffsetError::NoFaces);
    }
    let mut seen = BTreeSet::new();
    for &id in faces {
        if body.face(id).is_none() {
            return Err(OffsetError::Local(LocalRefusal::NoFace(id).into()));
        }
        if !seen.insert(id) {
            return Err(OffsetError::Local(
                ReplaceRefusal::Repeated { face: id }.into(),
            ));
        }
    }
    Ok(())
}

/// A reusable analysis for the lifetime of one drag. No mutable global
/// cache or previous preview is involved. Keep the document and algorithm
/// settings fixed and evaluate each motion relative to the original.
#[derive(Debug)]
pub struct Prepared<'a> {
    body: &'a Brep,
    searches: end::corner::Searches,
    band: slide::PreparedBand,
    /// The blends that stopped square beside the pick, off the body: the rest is read on what is
    /// left (row PF9234).
    aside: Option<crate::blends::Aside>,
    faces: Vec<FaceId>,
    chamfers: Vec<FaceId>,
    /// A refusal is kept only where it [`waits`], for a pick a motion may still build as a run
    /// of rounds ([`with_round`]), with a cut round left where it is ([`is_cut`]) or with one a
    /// recess cuts carried along ([`slide::may_carry`]), and given where it does not.
    turn: Result<Option<crate::blends::Turn>, OffsetError>,
    /// The rounds that `turn` does not carry: a motion that takes a picked face of theirs out of its
    /// plane, or a mitre over a cut, is refused.
    left: crate::blends::LeftBehind,
    corner: Vec<FaceId>,
}

/// Whether [`prepare`] may leave `e` to the motion: a refusal of the geometry, or a case the
/// ordinary route does not take. A stop, a spent allowance and a defect are answers of their own.
const fn waits(e: &OffsetError) -> bool {
    use scx_num::error::ErrorKind;
    matches!(
        e,
        OffsetError::Local(_) | OffsetError::Reblend(_) | OffsetError::Unsupported(_)
    ) && matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
}

/// Whether `e` says that a cut round could not be taken off: it need not be where its faces stay.
const fn is_cut(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(crate::OffsetUnsupported::Blend {
            why: crate::BlendWhy::Cut { .. },
            ..
        })
    )
}

/// Read the selected faces and heal their recognised blends once. Flats picked with a cylinder
/// may be a flat and its round out of a run, which each motion takes off again by its own route;
/// where that route does not take the pick, the heal made here is used.
///
/// # Errors
///
/// Fails on an invalid selection, a stop, a spent allowance or a defect, and on a blend that
/// cannot be taken off. For a flat picked with a cylinder or beside a round cut by a
/// spherical recess, [`Prepared::apply`] can give that refusal once the motion is known.
pub fn prepare<'a>(
    body: &'a Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Prepared<'a>, OffsetError> {
    prepare_with_chamfers(body, faces, &[], cx)
}

/// As [`prepare`], also preserving the equal setbacks of named planar
/// chamfers. An untagged flat bevel is otherwise an ordinary plane:
/// geometry alone cannot decide which inclined faces are design bevels.
/// The kernel infers both supports and measures the setback. A chamfer that stops square on a
/// cylindrical round ends in a three-sided face, which follows with it; one of those in `faces`
/// is refused.
///
/// # Errors
///
/// As for [`prepare`]. An ambiguous, non-planar or unequal bevel is refused.
pub fn prepare_with_chamfers<'a>(
    body: &'a Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Prepared<'a>, OffsetError> {
    use scx_num::error::ErrorKind;
    validate(body, faces, cx)?;
    let before = cx.scratch.overruns();
    let mut budget = cx.budget();
    let aside = cx.metered(&mut budget, |cx| {
        crate::blends::Aside::off(body, faces, chamfers, cx)
    })?;
    let whole = body;
    let body = aside.as_ref().map_or(body, crate::blends::Aside::body);
    let (corner, faces) = if chamfers.is_empty()
        && let Some((named, rest)) = crate::blends::named_corner(body, faces)
    {
        (named, rest)
    } else {
        (Vec::new(), faces.to_vec())
    };
    let turn = cx.metered(&mut budget, |cx| {
        // a motion that leaves a cut round's faces in place is given its own ([`Prepared::apply`])
        crate::blends::prepare_turn(body, &faces, chamfers, &mut |_, _| Ok(false), cx)
    });
    let left = match &turn {
        Ok(turn) => cx.metered(&mut budget, |cx| {
            crate::blends::left_behind(body, &faces, turn.as_ref(), cx)
        }),
        Err(_) => Ok(crate::blends::LeftBehind::default()),
    };
    // A rail whose proof ran out of work reads as undecided, so its round as none, or as one a
    // hair off tangent: neither is an answer about the body.
    if cx.scratch.overruns() > before {
        let spent =
            |e: &OffsetError| matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled);
        return Err(turn.err().filter(spent).unwrap_or(OffsetError::Exhausted));
    }
    let left = left?;
    if let Some(&patch) = corner.first()
        && matches!(turn, Ok(None))
    {
        return Err(invalid_corner(patch));
    }
    if let Err(e) = &turn {
        let still = Motion::Translate(Vec3::ZERO);
        // Read on what the refused heal left.
        let waits = waits(e)
            && corner.is_empty()
            && chamfers.is_empty()
            && (is_cut(e)
                || with_round(body, &faces, still).is_some()
                || cx.metered(&mut budget, |cx| slide::may_carry(body, &faces, e, cx))?);
        // A stop and a spent allowance come before the refusal, given now or kept.
        if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) {
            cx.stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(0).map_err(|_| OffsetError::Exhausted)?;
        }
        if !waits {
            return Err(e.clone());
        }
    }
    Ok(Prepared {
        body: whole,
        searches: end::corner::Searches::default(),
        band: slide::PreparedBand::new(),
        aside,
        corner,
        faces,
        chamfers: chamfers.to_vec(),
        turn,
        left,
    })
}

impl Prepared<'_> {
    /// Move the original selection, reusing the analysis and healed body where the pick is not
    /// taken as a flat and its round out of a run.
    ///
    /// # Errors
    ///
    /// As for [`move_faces`], a refusal [`prepare`] left to the motion among them. A failure
    /// leaves this preparation usable.
    pub fn apply(&self, by: Motion, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        self.apply_with(by, MoveOptions::default(), cx)
    }

    /// [`Prepared::apply`], a flat face that goes past the end of one beside it reaching there as far as the
    /// [`PastEnd`] of `options` says ([`move_faces_with`]). With chamfers named, or a mixed corner, that isn't read: the move
    /// is made as [`PastEnd::AsBefore`] makes it, and the report names the faces as unread.
    ///
    /// # Errors
    ///
    /// As [`move_faces_with`].
    pub fn apply_with(
        &self,
        by: Motion,
        options: impl Into<MoveOptions>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Moved>, OffsetError> {
        let options = options.into();
        let past = options.past_end;
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        if self.body.resolution() != cx.doc.resolution() {
            return Err(OffsetError::OtherDocument);
        }
        // The chamfers named, or a mixed corner, have their own way of keeping their size.
        let mut unclear = Vec::new();
        let mut looked = 0;
        if self.chamfers.is_empty() && self.corner.is_empty() {
            let mut budget = cx.budget();
            let along = Along::read(self.body, &self.faces, by, options, &mut budget, cx);
            looked = budget.used();
            if along.is_err() {
                cx.scratch.note_unreported(looked);
            }
            let along = along?;
            if along.faces.len() > self.faces.len() {
                // perf: what was prepared is of the faces alone. The strips beside them are found twice.
                cx.scratch.note_unreported(looked);
                return move_faces_with(self.body, &self.faces, by, options, cx);
            }
            unclear = along.unclear;
        }
        let ask = |i| ask(self.body, &self.faces, Request::Motion(by), i);
        let mut ends = EndsPassed::read(self.body, (self.faces.len(), ask), past, cx)
            .map_err(OffsetError::of_read)?;
        // The blends and corners made again go with the faces, and are set aside for the move.
        if !self.chamfers.is_empty() || !self.corner.is_empty() {
            ends = ends.or_not_read();
        }
        let make = |cx: &mut Cx<'_>| {
            evaluate(cx, |cx| {
                let mut noted = Vec::new();
                let Some(aside) = &self.aside else {
                    return self.moved(self.body, by, &mut noted, cx);
                };
                let out = aside.back(self.body, scx_local::Offsetting::Faces, cx, |b, cx| {
                    self.moved(b, by, &mut noted, cx).map(Some)
                })?;
                aside.hold(noted, &mut Vec::new(), out, cx)
            })
        };
        ends.settle(self.body, make, OffsetError::may_stop, cx)
            .map_err(OffsetError::of_step)?
            .inspect_err(|_| cx.scratch.note_unreported(looked))
            .and_then(|done| crate::shells_meet::apart(self.body, done, cx))
            .and_then(|done| crate::blends::no_foot_left(self.body, done, cx))
            .and_then(|done| {
                let picked: Vec<_> = self.faces.iter().chain(&self.corner).copied().collect();
                let mut done = offset_noted(done, self.body, &self.faces, by);
                done.report.extend(scx_brep::op::Report::empty(looked));
                let done = with_unclear(done, unclear);
                let done = done.say_used_up(self.body, &picked, || {
                    cx.stop.check().map_err(|_| OffsetError::Stopped)
                })?;
                let request = Request::Motion(by);
                said(done, self.body, (&picked, request), ends, cx)
            })
    }

    /// The move of `body`, the prepared one without the blends that came off first, what its walls
    /// were held to left in `noted`.
    fn moved(
        &self,
        body: &Brep,
        by: Motion,
        noted: &mut Vec<Relied>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Moved>, OffsetError> {
        let step = |b: &Brep, cx: &mut Cx<'_>| {
            // A recut or a blend taken off can expose different neighbours.
            let searches = std::ptr::eq(b, self.body).then_some(&self.searches);
            bare_with(b, &self.faces, Request::Motion(by), searches, cx)
        };
        let mut budget = cx.budget();
        if let Some(&patch) = self.corner.first() {
            let turn = self.turn.as_ref().map_err(Clone::clone)?;
            let turn = turn.as_ref().ok_or_else(|| invalid_corner(patch))?;
            let relied = none_left(body, &self.faces, &self.left, Request::Motion(by), cx)?;
            let targets = corner_targets(body, &self.corner, &self.faces, by, cx, &mut budget)?;
            let out = cx.metered(&mut budget, |cx| {
                let out = turn.apply(body, cx, step)?;
                Relied::hold_noted(relied, noted, out, cx)
            })?;
            return check_targets(out, &targets, cx, &mut budget);
        }
        // As [`move_faces`] does. perf: the run is taken off again for each motion.
        if self.chamfers.is_empty()
            && let Some(with) = with_round(body, &self.faces, by)
        {
            match cx.metered(&mut budget, |cx| {
                replace_chain(body, (&with, Some(by)), &[], noted, cx)
            })? {
                Chain::Built(done) => return Ok(*done),
                Chain::Faces(hair) => {
                    let to = (&self.faces[..], &with[..]);
                    return cx.metered(&mut budget, |cx| each(body, to, hair, noted, cx));
                }
                Chain::Not => {}
            }
        }
        if let Some(done) = cx.metered(&mut budget, |cx| {
            let saved = std::ptr::eq(body, self.body).then_some(&self.band);
            slide::slide_with(
                body,
                &self.faces,
                Request::Motion(by),
                &self.chamfers,
                saved,
                cx,
            )
        })? {
            return Ok(done);
        }
        // A cut round stays on faces that stay in their planes, and no other motion's does.
        // perf: the blends are taken off again for such a motion.
        let cut = match &self.turn {
            Ok(turn) => turn.as_ref().is_some_and(|t| t.takes_a_cut_one(body)),
            Err(e) => is_cut(e),
        };
        if cut && self.chamfers.is_empty() {
            for &f in &self.faces {
                let request = Request::Motion(by);
                if cx.metered(&mut budget, |cx| stands(body, f, request, cx))? {
                    return cx.metered(&mut budget, |cx| {
                        as_faces(body, &self.faces, request, noted, cx)
                    });
                }
            }
        }
        let relied = none_left(body, &self.faces, &self.left, Request::Motion(by), cx)?;
        let turn = self.turn.as_ref().map_err(Clone::clone)?.as_ref();
        let recut = if self.chamfers.is_empty() {
            cx.metered(&mut budget, |cx| {
                recut(body, &self.faces, turn, Request::Motion(by), cx)
            })?
        } else {
            None
        };
        let out = match (recut, turn) {
            (Some(recut), _) => {
                cx.metered(&mut budget, |cx| recut.build(body, &self.faces, cx, step))?
            }
            (None, Some(turn)) => turn.apply(body, cx, step)?,
            (None, None) => step(body, cx)?,
        };
        Relied::hold_noted(relied, noted, out, cx)
    }
}

/// `done`, `faces` of `body` moved by `by`: an offset one owes what the surfaces' offsets rest on, whatever
/// each was replaced by ([`Done::rest_on_poles_of`]).
fn offset_noted(mut done: Done<Moved>, body: &Brep, faces: &[FaceId], by: Motion) -> Done<Moved> {
    if matches!(by, Motion::Offset(_)) {
        done.rest_on_poles_of(body, faces.iter().copied());
    }
    done
}

/// A single replacement vector must reproduce the cylinder origins.
/// Use the same representative in either selection order.
fn translated_walls(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Vec3> {
    let pair = |(id, s): &(FaceId, Surface)| {
        let Surface::Cylinder(old) = body.face(*id)?.surface() else {
            return None;
        };
        let Surface::Cylinder(new) = s else {
            return None;
        };
        (old.radius() == new.radius()
            && old.sense() == new.sense()
            && old.frame().z() == new.frame().z())
        .then_some((old.frame().origin(), new.frame().origin()))
    };
    if let [one] = with {
        let (a, b) = pair(one)?;
        return Some(b - a);
    }
    // A translated coordinate farther from zero can lose more of
    // the displacement to rounding. Take each component from the
    // finest destination, then require exact agreement throughout.
    let pairs = with
        .iter()
        .map(|item| pair(item).map(|(x, y)| (item.0, x, y)))
        .collect::<Option<Vec<_>>>()?;
    let component = |coord: fn(Point3) -> f64| {
        let &(_, a, b) = pairs.iter().min_by(|p, q| {
            coord(p.2)
                .abs()
                .total_cmp(&coord(q.2).abs())
                .then(p.0.cmp(&q.0))
        })?;
        let delta = coord(b) - coord(a);
        // A sum at a coarser spacing can land on a tie. Try the
        // immediate neighbours of this difference, always demanding
        // the exact given destination at every origin.
        [delta, delta.next_down(), delta.next_up()]
            .into_iter()
            .find(|&v| pairs.iter().all(|&(_, x, y)| coord(x) + v == coord(y)))
    };
    Some(Vec3::new(
        component(|p| p.x)?,
        component(|p| p.y)?,
        component(|p| p.z)?,
    ))
}

fn bare(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    bare_with(body, faces, request, None, cx)
}

fn bare_with(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    searches: Option<&end::corner::Searches>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    // The searches below read a replacement by its place in the pick.
    debug_assert!(
        match request {
            Request::Supports(with) => with.iter().map(|(id, _)| id).eq(faces),
            Request::Motion(_) => true,
        },
        "the picks stand in the order of their replacements"
    );
    let mut budget = cx.budget();
    // An end that passes the roof of a notch in a bevel beside it moves with the bevel's corner
    // filled, and the bevel is cut again (row `PF11454`), as the face offset has it.
    let planes: BTreeMap<_, _> = faces
        .iter()
        .filter_map(|&f| Some((f, crate::thin::outward_plane(body.face(f)?)?)))
        .collect();
    if let Some(asks) = leveled_by(body, faces, request, &planes, |_, _, _| true) {
        let by: Vec<(FaceId, f64)> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
        // Whether a support is parallel all over is read on the body's box, for a notched bevel alone.
        let sure = |budget: &mut scx_num::budget::Budget, cx: &mut Cx<'_>| {
            if matches!(request, Request::Supports(_)) {
                scx_local::paid::body_box(body, &mut |n| scx_local::pay(n, budget, cx))?;
            }
            Ok(leveled(body, faces, request, &planes).is_some())
        };
        let without = cx.metered(&mut budget, |cx| {
            scx_local::without_notched_bevels(body, &by, false, sure, cx)
                .map_err(OffsetError::of_step)
        })?;
        if let scx_local::Notched::Filled(without) = without {
            let moved = cx.metered(&mut budget, |cx| {
                after(without.body(), faces, without.first(), request, cx)
            })?;
            return cx.metered(&mut budget, |cx| {
                let mut done = without
                    .bevelled(body, moved, cx)
                    .map_err(OffsetError::of_step)?;
                crate::join::gate_moved(&mut done.body, cx)?;
                Ok(done)
            });
        }
    }
    // A declined search also spends part of this call's allowance.
    let closes = vanish::all(body, faces, request, cx, &mut budget)?;
    // Between nets a face is seen to close on the planes they are.
    let prior = budget.used();
    if closes.is_none()
        && let Some(mut made) =
            cx.metered(&mut budget, |cx| pull::closed(body, faces, request, cx))?
    {
        made.report = made.report.plus_work(prior);
        return Ok(made);
    }
    // Only some of the selected faces may have reached their ridges.
    // Delete those first, then offset the survivors by the full request.
    // Both steps must succeed, with one history and one shared budget.
    if closes.is_none()
        && let Some((gone, keep)) = vanish::separate(body, faces, request, cx, &mut budget)?
        && let Some(events) = vanish::all(body, &gone, request, cx, &mut budget)?
    {
        let prior = budget.used();
        let mut healed = cx.metered(&mut budget, |cx| {
            construct(body, &gone, request, Some(&events), cx)
        })?;
        healed.report = healed.report.plus_work(prior);
        validate(&healed.body, &keep, cx)?;
        let moved = cx.metered(&mut budget, |cx| {
            construct(&healed.body, &keep, request, None, cx)
        })?;
        return Ok(healed.then(moved));
    }
    // Decide from the input before building a replacement. A receding
    // cap can consume either a conical land or a straight bevel.
    let healed = if closes.is_some() {
        None
    } else if let Some(done) = rim::heal(body, faces, (request, false), cx, &mut budget)? {
        Some(done)
    } else {
        rim::flats(body, faces, request, cx, &mut budget)?
    };
    if let Some(mut healed) = healed {
        healed.report = scx_brep::op::Report {
            work: budget.used(),
            ..healed.report
        };
        let moved = cx.metered(&mut budget, |cx| {
            construct(&healed.body, faces, request, None, cx)
        })?;
        return Ok(healed.then(moved));
    }
    let scan = budget.used();
    let mut made = cx.metered(&mut budget, |cx| {
        construct_with(body, faces, request, closes.as_deref(), searches, cx)
    })?;
    made.report = made.report.plus_work(scan);
    Ok(made)
}

fn construct(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    closes: Option<&[Closure]>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    construct_with(body, faces, request, closes, None, cx)
}

fn construct_with(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    closes: Option<&[Closure]>,
    searches: Option<&end::corner::Searches>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    // Two flats of a bar that part, before a flat used up between two others
    // is healed over.
    let mut remaining = cx.budget();
    let made = cx.metered(&mut remaining, |cx| {
        end::corner::leaves(body, faces, request, searches, cx)
    })?;
    if let Some(made) = made {
        return Ok(own(made));
    }
    // Where a side of the bar is a net that is no plane, the edge it shares with the next one is
    // read as it comes out.
    let shared = end::corner::shared::of(body, faces, searches, cx, &mut remaining)?;
    let mut hairs = Vec::new();
    let mut made = without_corners(body, faces, request, closes, &mut hairs, cx, &mut remaining)?;
    let before = remaining.used();
    end::corner::shared::stays(&shared, body, (faces, request), &made, cx, &mut remaining)?;
    if !hairs.is_empty()
        && let Some(asks) = levels(body, faces, request, &mut remaining, cx)?
    {
        hairs_stand(&hairs, &asks, &made, &mut remaining, cx)?;
    }
    made.report = made.report.plus_work(remaining.used() - before);
    Ok(made)
}

/// Asks whether the `hairs`, faces that the move of `asks` leaves a hair wider than nothing
/// ([`crate::between::Closings`]), cross another face of `made`. A wedge exactly the resolution high lies on
/// the face beside it as coincidence is read, and a body with that finding is not given. Nor is one with a
/// corner of a hair off its planes ([`crate::between::hairs_held`]).
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the hair; [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
// perf: only where a face is left between nothing and the resolution of the move: the history of the move and
// the faces' boxes once, each hair against the boxes, and one check of the pairs whose boxes meet.
pub(crate) fn hairs_stand(
    hairs: &[FaceId],
    asks: &[(FaceId, Length)],
    made: &Done<Moved>,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let spent = budget.used();
    let of = crate::between::hairs_held(hairs, asks, made, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - spent);
    let of = of?;
    if of.is_empty() {
        return Ok(());
    }
    let mut noted = |budget: &mut scx_num::budget::Budget, n: usize| {
        cx.scratch.note_charged(n as u64);
        crate::between::read(budget, n, cx.stop)
    };
    let all = made.body.faces().len();
    // The boxes of all faces are made with the first one asked.
    noted(budget, all + made.body.edges().len())?;
    let mut pairs = BTreeSet::new();
    for f in of.keys().filter_map(|&f| made.body.face(f)) {
        noted(budget, all)?;
        let beside: Vec<FaceId> = match f.bounding_box() {
            Some(b) => made.body.faces_meeting(b).map(scx_brep::Face::id).collect(),
            None => made.body.faces().map(scx_brep::Face::id).collect(),
        };
        let others = beside.into_iter().filter(|&g| g != f.id());
        pairs.extend(others.map(|g| (g.min(f.id()), g.max(f.id()))));
    }
    let found = cx.metered(budget, |cx| {
        scx_check::faces_cross_of(&made.body, &pairs, cx)
    });
    let found = found.map_err(|e| match e {
        scx_check::CheckError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })?;
    let crossing = found.list.iter().find_map(|x| match x {
        scx_check::Finding::FacesCross { a, b, .. } => of.get(a).or_else(|| of.get(b)).copied(),
        _ => None,
    });
    if let Some(hair) = crossing {
        return Err(crate::between::closes(Some(hair), asks));
    }
    // A pair the budget did not reach is not a pair that stands.
    if found.undecided.iter().any(scx_check::Undecided::ran_short) {
        return Err(OffsetError::Exhausted);
    }
    Ok(())
}

/// Whether the move of `asks` is made in the steps of `crate::between`, or closes a slit, whose walls
/// the face offset joins. What the reading costs is
/// charged to the scratch too, whose count the edit reports ([`evaluate`]). `hairs` takes the faces it leaves
/// a hair wide.
fn walked(
    body: &Brep,
    asks: &[(FaceId, Length)],
    hairs: &mut Vec<FaceId>,
    remaining: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let (used, charged) = (remaining.used(), cx.scratch.charged());
    let walked = crate::between::first(body, asks, remaining, cx.stop).and_then(|mut next| {
        hairs.append(&mut next.hairs);
        Ok(next.slit_alone() || next.walked(body, asks, remaining, cx)?)
    });
    let noted = cx.scratch.charged().saturating_sub(charged);
    let read = remaining.used().saturating_sub(used);
    cx.scratch.note_charged(read.saturating_sub(noted));
    walked
}

/// The wall `asks` moved in past several folds of a roof or a floor beside it, one after the other
/// (`crate::planar::folds`); `None` where it passes none or one. What the reading and the stages cost is charged as
/// [`walked`]'s reading is.
///
/// # Errors
///
/// [`MoveRefusal::Separates`] where the lump comes apart: the wall passes no shoulder there.
fn past_folds(
    body: &Brep,
    asks: &[(FaceId, Length)],
    remaining: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let used = remaining.used();
    let first = crate::planar::folds::first(body, asks, remaining, cx.stop);
    cx.scratch.note_charged(remaining.used() - used);
    let Some(at) = first? else {
        return Ok(None);
    };
    let prior = remaining.used();
    let made: Done<Moved> = stage(
        cx,
        remaining,
        |cx| {
            let (mut budget, charged) = (cx.budget(), cx.scratch.charged());
            let made = crate::planar::folds::parted(body, asks, at, &mut budget, cx);
            let noted = cx.scratch.charged().saturating_sub(charged);
            cx.scratch.note_charged(budget.used().saturating_sub(noted));
            made
        },
        |d| Some(&d.report),
    )?
    .kind();
    let before = remaining.used();
    let parted = cx.metered(remaining, |cx| pull::parted(body, asks, &made, cx))?;
    if !parted.is_empty() {
        return Err(OffsetError::Local(
            LocalRefusal::Move(MoveRefusal::Separates { faces: parted }).into(),
        ));
    }
    let mut made = followed(made);
    made.report = made.report.plus_work(prior + remaining.used() - before);
    Ok(Some(made))
}

/// [`construct`], where no two flats of a bar are known to part.
fn without_corners(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    closes: Option<&[Closure]>,
    hairs: &mut Vec<FaceId>,
    cx: &mut Cx<'_>,
    remaining: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    // perf: the moved nets' points, read once for every question below.
    let asks = levels(body, faces, request, remaining, cx)?;
    if let Some(closed) = closes {
        // End panels between the bevels go with them, though only the bevels were picked.
        let mut gone = faces.to_vec();
        let used = closed.iter().flat_map(|c| &c.faces).map(|u| u.face);
        let picked: BTreeSet<_> = faces.iter().copied().collect();
        gone.extend(used.filter(|f| !picked.contains(f)));
        // With another part of the body in its tip, the tip is joined to the body as the face
        // offset joins it (`crate::tip`).
        if let Some(asks) = &asks
            && let Some(mut made) =
                cx.metered(remaining, |cx| crate::tip::joined(body, asks, cx))?
        {
            cx.metered(remaining, |cx| crate::join::gate_moved(&mut made.body, cx))?;
            made.report = scx_brep::op::Report {
                work: remaining.used(),
                ..made.report
            };
            return Ok(made.kind());
        }
        let mut made = stage(
            cx,
            remaining,
            |cx| {
                scx_local::delete_picks_alone(body, &gone, cx).map_err(|error| match error {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    other => OffsetError::Local(other),
                })
            },
            |d| Some(&d.report),
        )?;
        cx.metered(remaining, |cx| crate::join::gate_moved(&mut made.body, cx))?;
        // The local report counts intersections. The shared meter also
        // covers planning, fitting and the final crossing check.
        made.report = scx_brep::op::Report {
            work: remaining.used(),
            closed: closed.to_vec(),
            ..made.report
        };
        return Ok(made.kind());
    }
    // A search that declines is absent from the following route's
    // report but has already reduced the allowance for that route.
    let include = |mut done: Done<Moved>, prior| {
        done.report = done.report.plus_work(prior);
        done
    };
    if let Request::Supports(with) = request
        && with.iter().any(|(_, s)| matches!(s, Surface::Cylinder(_)))
    {
        // perf: every edit that gives a wall another cylinder reads the bar's faces here.
        let prior = remaining.used();
        if let Some(made) = cx.metered(remaining, |cx| end::resize(body, with, cx))? {
            return Ok(include(own(made), prior));
        }
    }
    let prior = remaining.used();
    if let Some(made) = cx.metered(remaining, |cx| eccentric::trim(body, faces, request, cx))? {
        return Ok(include(made, prior));
    }
    // Choose from the input surfaces. Never retry a refused construction.
    let shift = match request {
        Request::Supports(with) => translated_walls(body, with),
        Request::Motion(Motion::Translate(v)) => Some(v),
        Request::Motion(_) => None,
    };
    // An end of a body of planes that passes the floor of a hole in it, or
    // the top of a boss on it, takes that along, as the face offset does.
    // perf: the offset finds those faces again.
    // And so does a move that closes a flat face between others moved with it (row `PF10121`).
    if let Some(asks) = &asks
        && (walked(body, asks, hairs, remaining, cx)?
            || crate::planar::past_ends(body, asks, remaining, cx.stop)?.is_some())
    {
        let prior = remaining.used();
        let made: Done<Moved> = stage(
            cx,
            remaining,
            |cx| crate::join::offset_faces_looked(body, asks, cx),
            |d| Some(&d.report),
        )?
        .kind();
        return Ok(include(followed(made), prior));
    }
    // A wall that goes in past several folds of a roof or a floor beside it passes them one by one (row `PF11566`).
    if let Some(asks) = &asks
        && let Some(made) = past_folds(body, asks, remaining, cx)?
    {
        return Ok(made);
    }
    // A whole body whose faces are pieces of one round surface keeps the edges between them, and one net its
    // seam: no two of the new surfaces meet in one, and the face offset carries them.
    if let Some(asks) = &asks
        && pull::in_pieces(body, asks, &mut scx_local::Meter::new(remaining, cx.stop))
            .map_err(OffsetError::of_move)?
    {
        let prior = remaining.used();
        let made: Done<Moved> = stage(
            cx,
            remaining,
            |cx| crate::join::offset_faces_by(body, asks, crate::Join::Extend, cx),
            |d| Some(&d.report),
        )?
        .kind();
        return Ok(include(followed(made), prior));
    }
    // The end of a notch or a rib that closes on its way goes through its own space, as the face
    // offset has it (row `PF10599`).
    if let Some(asks) = &asks
        && let Some(mut made) =
            cx.metered(remaining, |cx| crate::tip::end::closed(body, asks, cx))?
    {
        cx.metered(remaining, |cx| crate::join::gate_moved(&mut made.body, cx))?;
        let mut made: Done<Moved> = made.kind();
        let parted = cx.metered(remaining, |cx| pull::parted(body, asks, &made, cx))?;
        if !parted.is_empty() {
            return Err(OffsetError::Local(
                LocalRefusal::Move(MoveRefusal::Separates { faces: parted }).into(),
            ));
        }
        made.report = scx_brep::op::Report {
            work: remaining.used(),
            ..made.report
        };
        return Ok(made);
    }
    if faces.len() == 1
        && matches!(
            request,
            Request::Motion(Motion::Translate(_) | Motion::Offset(_))
        )
        && let Some(asks) = &asks
    {
        let prior = remaining.used();
        if shoulder::too_thin_to_sweep(body, asks, cx, remaining)? {
            let prior = remaining.used();
            let made: Done<Moved> = stage(
                cx,
                remaining,
                |cx| crate::join::offset_faces_by(body, asks, crate::Join::Extend, cx),
                |d| Some(&d.report),
            )?
            .kind();
            return Ok(include(followed(made), prior));
        }
        if let Some(made) = cx.metered(remaining, |cx| {
            shoulder::across_shelf(body, asks, false, cx)
        })? {
            if asks.iter().any(|(_, d)| d.mm() < 0.) {
                let parted = cx.metered(remaining, |cx| pull::parted(body, asks, &made, cx))?;
                if !parted.is_empty() {
                    return Err(OffsetError::Local(
                        LocalRefusal::Move(MoveRefusal::Separates { faces: parted }).into(),
                    ));
                }
            }
            return Ok(include(made, prior));
        }
    }
    // A planar end pulled back past a face it becomes flush with. No
    // bevel ends here: its walls are square to it. One that passes the floor of a hole in it, or the
    // top of a boss on it, takes that along first.
    if let Some(asks) = &asks
        && let Some(made) = cx.metered(remaining, |cx| {
            match along::along(body, asks, pull::Look::Caller, cx)? {
                None => pull::past_flush(body, asks, cx),
                made => Ok(made),
            }
        })?
    {
        let parted = cx.metered(remaining, |cx| pull::parted(body, asks, &made, cx))?;
        if !parted.is_empty() {
            return Err(OffsetError::Local(
                LocalRefusal::Move(MoveRefusal::Separates { faces: parted }).into(),
            ));
        }
        return Ok(own(made));
    }
    // One that runs on past the end of a face beside it (Brett's D188) is the winding route's.
    if let Some(asks) = &asks
        && cx.metered(remaining, |cx| pull::runs_past(body, asks, cx))?
    {
        let prior = remaining.used();
        let made: Done<Moved> = stage(
            cx,
            remaining,
            |cx| crate::join::wound(body, asks, cx),
            |d| Some(&d.report),
        )?
        .kind();
        return Ok(include(followed(made), prior));
    }
    // One whose walls lean runs them on into the stock, as the face
    // offset does. A square end that reaches a sloping shelf also needs
    // the offset join where it stops too near a tip for the sweep below:
    // the part of its wall beside the shelf can stand. Past the shelf by
    // no more than the resolution that part is a film, which the sweep
    // leaves out.
    if let Some(asks) = &asks
        && (pull::leans(body, asks)
            || shoulder::at_shelf(body, asks, cx, remaining)?
                .is_some_and(|s| s.clear && (s.near_tip || asks.len() == 2)))
    {
        let prior = remaining.used();
        let made: Done<Moved> = stage(
            cx,
            remaining,
            |cx| crate::join::offset_faces_looked(body, asks, cx),
            |d| Some(&d.report),
        )?
        .kind();
        return Ok(include(followed(made), prior));
    }
    if let [id] = faces
        && let Some(s) = body.face(*id).map(scx_brep::Face::surface)
    {
        let target = match request {
            Request::Supports([(_, new)]) => Some(new.clone()),
            Request::Motion(by) if matches!(s, Surface::Plane(_)) => {
                by.rigid().and_then(|m| s.transformed(&m).ok().map(|v| v.0))
            }
            _ => None,
        };
        let prior = remaining.used();
        if let Some(made) = cx.metered(remaining, |cx| {
            step_bevel::travel(body, *id, request, target.as_ref(), cx)
        })? {
            return Ok(include(own(made), prior));
        }
        let prior = remaining.used();
        if matches!(s, Surface::Plane(_))
            && let Some(made) = cx.metered(remaining, |cx| {
                shoulder::move_end(body, *id, request, target.as_ref(), cx)
            })?
        {
            return Ok(include(own(made), prior));
        }
        let prior = remaining.used();
        if matches!(s, Surface::Plane(_))
            && let Some(made) = cx.metered(remaining, |cx| {
                end::recess(body, *id, request, target.as_ref(), cx)
            })?
        {
            return Ok(include(own(made), prior));
        }
        let prior = remaining.used();
        if let Some(new @ Surface::Plane(_)) = target.as_ref()
            && let Some(made) = cx.metered(remaining, |cx| end::trim(body, *id, new, None, cx))?
        {
            return Ok(include(own(made), prior));
        }
    }
    if faces.len() <= 3
        && faces.iter().any(|id| {
            body.face(*id)
                .is_some_and(|f| matches!(f.surface(), Surface::Cone(_)))
        })
    {
        let prior = remaining.used();
        if let Some(made) =
            cx.metered(remaining, |cx| end::taper::trim(body, faces, request, cx))?
        {
            return Ok(include(own(made), prior));
        }
    }
    // A side and an end moving together, before disjoint strokes.
    if let [a, b] = faces {
        let prior = remaining.used();
        if let Some(made) = cx.metered(remaining, |cx| end::paired(body, [*a, *b], request, cx))? {
            return Ok(include(own(made), prior));
        }
    }
    if faces.len() == 2 {
        // perf: read for inward planes and opposite ends. On a plain block
        // 0.6% of the edit, where a recess stays clear 0.2%.
        let prior = remaining.used();
        if let Some(made) = cx.metered(remaining, |cx| separated::pair(body, faces, request, cx))? {
            return Ok(include(made, prior));
        }
    }
    if let Request::Supports([a, b]) = request
        && matches!((&a.1, &b.1), (Surface::Plane(_), Surface::Plane(_)))
    {
        let (first, second) = if a.0 < b.0 { (a, b) } else { (b, a) };
        let prior = remaining.used();
        if let Some(made) = cx.metered(remaining, |cx| {
            end::trim(body, first.0, &first.1, Some(second), cx)
        })? {
            return Ok(include(own(made), prior));
        }
    }
    if let ([a, z], Request::Motion(Motion::Translate(v))) = (faces, request) {
        let prior = remaining.used();
        if let Some(made) = cx.metered(remaining, |cx| lip::carry(body, [*a, *z], v, cx))? {
            return Ok(include(made, prior));
        }
    }
    let prior = remaining.used();
    if let Some(v) = shift
        && v.is_finite()
        && v.length() > 0.
        && let Some(made) = cx.metered(remaining, |cx| feature::translate(body, faces, v, cx))?
    {
        return Ok(include(own(made), prior));
    }
    let prior = remaining.used();
    let mut made = window::local(body, faces, request, false, cx, remaining)?;
    made.report = scx_brep::op::Report {
        work: remaining.used() - prior,
        ..made.report
    };
    // The local edit keeps the topology it is given, so a moved face can pass through a face
    // it shares no edge with (row PF6377: a chamfer moved past the rim of a spherical recess
    // cuts the recess behind it). A level move into the material is read for that first, as
    // the pin reads its stitched body, and opened by winding number where it does
    // (`crate::breakthrough`). What the edit changed is then gated (the pin's
    // `refuse_unsound`), and the gate's refusal is final. A convex solid of plane faces has
    // nothing to read: its corners say so.
    if crate::polygons::convex(&made.body) {
        return Ok(include(made, prior));
    }
    let edited = remaining.used();
    let pairs = scx_check::pairs_since(&made.body, body);
    let mut clear = BTreeSet::new();
    if let Some(asks) = &asks {
        match cx.metered(remaining, |cx| {
            crate::breakthrough::read(body, asks, &made, &pairs, cx)
        })? {
            Read::Clear(pairs) => clear = pairs,
            Read::Through(through) => {
                // The searches that declined, the local edit and the reading are spent beside
                // the route's own report.
                let prior = remaining.used();
                let opened = stage(
                    cx,
                    remaining,
                    |cx| crate::breakthrough::opened(body, asks, &through, cx),
                    |d| Some(&d.report),
                )?;
                return Ok(include(followed(opened.kind()), prior));
            }
        }
    }
    cx.metered(remaining, |cx| {
        crate::join::gate_since(body, &mut made.body, &pairs, &clear, cx)
    })?;
    let gate = remaining.used() - edited;
    Ok(include(made, prior + gate))
}

/// Replacement faces already name their original supports. The tool
/// is private, including at the new rims.
fn own(mut made: Done<Moved>) -> Done<Moved> {
    // Recompose after replacing tool origins. A bore can yield two
    // disjoint walls, and the split order follows their final boundaries.
    made.changes = scx_brep::Changes::default().then(
        crate::shell::one_operand(made.changes),
        &made.body,
        |o| o,
    );
    made
}

pub(crate) fn tick(
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<(), OffsetError> {
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    cx.scratch.note_charged(1);
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

// A tool's cap describes the material, but its chart is incidental.
// For an explicit support, put the surviving pieces back in that
// chart. Reversing the natural normal also exchanges the shells and
// reverses every loop, so the material stays on the same side.
fn support_chart(
    made: Done<Moved>,
    id: FaceId,
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    let Request::Supports([(_, target)]) = request else {
        return Ok(made);
    };
    support_charts(made, &BTreeMap::from([(id, target.clone())]), cx, budget)
}

/// [`support_chart`] for the faces of `targets`, each result piece written
/// once. Faces that share a piece are given one plane by the caller.
fn support_charts(
    made: Done<Moved>,
    targets: &BTreeMap<FaceId, Surface>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    let mut pieces = BTreeMap::new();
    for (&id, target) in targets {
        if let Surface::Plane(plane) = target {
            let kept = made.changes.faces.kept(id);
            pieces.extend(kept.into_iter().map(|piece| (piece, (target, plane))));
        }
    }
    if pieces.is_empty() {
        return Ok(made);
    }
    let ids: Vec<_> = targets.keys().copied().collect();
    let invalid = || topology(&ids);
    let mut draft = made.body.edit();
    for (piece, (target, plane)) in pieces {
        // The draft only sees the document. Charge each chart rewrite
        // here so the next edit inherits the remaining allowance.
        tick(cx, budget)?;
        let Surface::Plane(old) = made.body.face(piece).ok_or_else(invalid)?.surface() else {
            return Err(invalid());
        };
        let flip = old.frame().z().as_vec().dot(plane.frame().z().as_vec()) < 0.;
        draft
            .edit_face(piece, |f| {
                f.surface = target.clone();
                f.made_over = None;
                if flip {
                    f.sides.swap(0, 1);
                    for ring in &mut f.loops {
                        ring.uses.reverse();
                        for u in &mut ring.uses {
                            u.sense = u.sense.reversed();
                        }
                    }
                }
            })
            .ok_or_else(invalid)?;
        // Beside a rim a section can keep an edge that lies on the plane
        // within the resolution only. Its pcurve is a proved fit.
        let before = budget.used();
        let fit = draft
            .write_pcurves_fitting(piece, cx.doc, scx_brep::op::Proofs::Prove, budget, cx.stop)
            .map_err(|e| match e {
                scx_brep::PcurveWriteError::Fit { cause, .. } => match cause {
                    scx_brep::FitCause::Stopped => OffsetError::Stopped,
                    scx_brep::FitCause::Exhausted(_) => OffsetError::Exhausted,
                    _ => invalid(),
                },
                _ => invalid(),
            });
        cx.scratch.note_charged(budget.used() - before);
        if !fit?.iter().all(|u| u.proved && u.raise.is_none()) {
            return Err(invalid());
        }
    }
    tick(cx, budget)?;
    let (body, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
    Ok(made.then(Done::new(body, changes, scx_brep::op::Report::empty(0))))
}

// Even a small angle can move a distant plane origin by many
// zones. Compare the candidate translation over the stock before
// using it to decide which topology event the request reaches.
fn parallel_target(b: &Brep, source: &Surface, target: &Surface, shift: Vec3) -> bool {
    let Ok((moved, _)) = source.transformed(&Affine::translation(shift)) else {
        return false;
    };
    b.bounding_box().is_some_and(|bx| {
        scx_surface::same_surface(&moved, target, &bx, b.resolution())
            && scx_surface::same_surface(target, &moved, &bx, b.resolution())
    })
}

/// The winding route names a moved face an offset of the old one, as a shell's faces are. A
/// direct edit moves the face itself: `changes.faces.kept(old)` follows it.
fn followed(mut made: Done<Moved>) -> Done<Moved> {
    let own = |os: &mut Origins| {
        if os.iter().any(|o| matches!(o, Origin::Offset(_))) {
            let list = os.iter().map(|&o| match o {
                Origin::Offset(Entity::Face(f)) => Origin::Face(f),
                Origin::Offset(Entity::Edge(e)) => Origin::Edge(e),
                Origin::Offset(Entity::Vertex(v)) => Origin::Vertex(v),
                o => o,
            });
            *os = Origins::new(list.collect());
        }
    };
    let changes = &mut made.changes;
    for (_, os) in &mut changes.faces.created {
        own(os);
    }
    for (_, os) in &mut changes.edges.created {
        own(os);
    }
    for (_, os) in &mut changes.vertices.created {
        own(os);
    }
    made
}

/// The bevel `request` has cut anew ([`crate::blends::Recut::plan`]). A turn is no offset of any
/// plane, so nothing is read for one.
fn recut(
    body: &Brep,
    faces: &[FaceId],
    turn: Option<&crate::blends::Turn>,
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<crate::blends::Recut>, OffsetError> {
    if matches!(
        request,
        Request::Motion(Motion::Rotate { .. } | Motion::TurnThenShift { .. })
    ) {
        return Ok(None);
    }
    crate::blends::Recut::plan(
        body,
        faces,
        turn,
        |budget, cx| levels(body, faces, request, budget, cx),
        cx,
    )
}

/// The request as offsets along the faces' outward normals, or `None` where it is not one: an
/// offset itself, or flat faces, on planes or on nets, translated or given parallel supports. What the
/// nets cost to read is on `budget`, and noted; a plane costs nothing.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; the budget's exhaustion.
fn levels(
    b: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<(FaceId, Length)>>, OffsetError> {
    let mut planes = BTreeMap::new();
    if !matches!(request, Request::Motion(Motion::Offset(_))) {
        let before = budget.used();
        let mut meter = scx_local::Meter::new(budget, cx.stop);
        let read = faces.iter().filter_map(|&f| b.face(f)).try_for_each(|f| {
            let plane = match f.surface() {
                Surface::Nurbs(_) => meter.flat(f)?.map(|(p, n, _)| (p, n)),
                _ => crate::thin::outward_plane(f),
            };
            planes.extend(plane.map(|plane| (f.id(), plane)));
            Ok(())
        });
        cx.scratch.note_charged(budget.used() - before);
        read.map_err(OffsetError::of_move)?;
    }
    Ok(leveled(b, faces, request, &planes))
}

/// [`levels`] of faces that lie in `planes`.
fn leveled(
    b: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    planes: &BTreeMap<FaceId, (Point3, Vec3)>,
) -> Option<Vec<(FaceId, Length)>> {
    leveled_by(b, faces, request, planes, |own, to, by| {
        parallel_target(b, own, to, by)
    })
}

/// [`leveled`], a support taken as parallel to the face where `parallel` has it so: told the face's
/// surface, the support, and the way from the one to the other read at one corner of the face.
fn leveled_by(
    b: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    planes: &BTreeMap<FaceId, (Point3, Vec3)>,
    parallel: impl Fn(&Surface, &Surface, Vec3) -> bool,
) -> Option<Vec<(FaceId, Length)>> {
    match request {
        Request::Motion(Motion::Offset(d)) => Some(faces.iter().map(|&f| (f, d)).collect()),
        Request::Motion(Motion::Translate(v)) => faces
            .iter()
            .map(|&f| Some((f, Length::from_mm(planes.get(&f)?.1.dot(v)))))
            .collect(),
        Request::Motion(_) => None,
        Request::Supports(with) => with
            .iter()
            .map(|(f, new)| {
                let &(_, n) = planes.get(f)?;
                let Surface::Plane(to) = new else {
                    return None;
                };
                // Read at the face. The new plane's origin may lie far off, where a turn
                // too small to matter here has moved it by many zones.
                let face = b.face(*f)?;
                let at = face.uses().next()?.start().point();
                let m = to.frame().z().as_vec();
                // The terms can be as far apart as the origin is far, so they are summed exactly.
                let m = vec3(m);
                let d =
                    dot3(&difference3(to.frame().origin(), at), &m).quotient(&dot3(&m, &vec3(n)));
                parallel(face.surface(), new, n * d).then_some((*f, Length::from_mm(d)))
            })
            .collect(),
    }
}

fn topology(faces: &[FaceId]) -> OffsetError {
    OffsetError::Unsupported(crate::OffsetUnsupported::TopologyChanges {
        faces: faces.to_vec(),
        cause: None,
    })
}

#[cfg(test)]
#[path = "../tests/direct/post.rs"]
mod post;

#[test]
#[allow(clippy::unwrap_used)]
fn writing_one_chart_and_finishing_the_draft_cost_two_steps() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::budget::Budget;

    let doc = Document::default();
    let (cut, id) = post::bevelled(&mut PlainCx::new().cx(&doc));
    for limit in 0..=2 {
        let moved = scx_local::move_faces(
            &cut,
            &[id],
            Motion::Offset(Length::from_mm(0.1)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let target = [(id, moved.body.face(id).unwrap().surface().clone())];
        let mut budget = Budget::new(limit);
        let mut work = PlainCx::new();
        let result = support_chart(
            moved,
            id,
            Request::Supports(&target),
            &mut work.cx(&doc),
            &mut budget,
        );
        assert_eq!(budget.used(), work.charged());
        if limit == 2 {
            result.unwrap();
            assert_eq!(budget.used(), 2);
        } else {
            assert!(matches!(result, Err(OffsetError::Exhausted)));
        }
    }
}

/// Behind a frame that is a refusal by its name, a stop, a spent allowance and a defect are still
/// what they are: a preparation gives them, and leaves only a refusal to the motion.
#[test]
fn a_preparation_leaves_only_a_refusal_to_the_motion() {
    use scx_blend::InsertError;
    use scx_local::{LocalDefect, LocalError};
    use scx_num::error::ErrorKind;

    let face = FaceId::from_raw(0);
    let edge = EdgeId::from_raw(0);
    for (cause, kind) in [
        (LocalError::Stopped, ErrorKind::Cancelled),
        (LocalError::SeamProofExhausted(edge), ErrorKind::Exhausted),
        (LocalError::Defect(LocalDefect::Boundary), ErrorKind::Defect),
        (LocalRefusal::NoFaces.into(), ErrorKind::Refused),
    ] {
        let nested = InsertError::RimRemoval {
            face,
            cause: cause.clone(),
        };
        for e in [OffsetError::Local(cause), OffsetError::Reblend(nested)] {
            assert_eq!(e.kind(), kind, "{e:?}");
            assert_eq!(waits(&e), kind == ErrorKind::Refused, "{e:?}");
        }
    }
    assert!(!waits(&OffsetError::Stopped) && !waits(&OffsetError::Exhausted));
}

/// The faces read up to the first sphere, and nothing more where there is none. Then one
/// stationary tree and a moving plane. Count the three pick
/// scans, the new trim, all visited nodes and every inspected leaf
/// entry, including boxes rejected before the surface query.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn window_work(before: &Brep, face: scx_brep::Face<'_>) -> u64 {
    let bx = face.bounding_box().unwrap();
    let index = before.face_tree();
    let ball = before
        .faces()
        .position(|f| matches!(f.surface(), Surface::Sphere(_)));
    let Some(ball) = ball else {
        return before.faces().count() as u64;
    };
    let mut visits =
        ball + 1 + 3 + face.loops().len() + face.uses().count() + index.unboxed().len();
    let mut pending: Vec<_> = index.root().into_iter().collect();
    while let Some(node) = pending.pop() {
        visits += 1;
        if !node.bounding_box().are_disjoint(&bx, 0.) {
            match node.children() {
                Some(pair) => pending.extend(pair),
                None => visits += node.faces().len(),
            }
        }
    }
    visits as u64
}

/// Include the two declined shelf probes in the independent
/// accounting of the searches before a local chamfer edit.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn declined_shelves(body: &Brep, id: FaceId, request: Request<'_>, cx: &mut Cx<'_>) {
    let mut budget = scx_num::budget::Budget::unlimited();
    let asks = levels(body, &[id], request, &mut budget, cx)
        .unwrap()
        .unwrap();
    assert!(
        shoulder::across_shelf(body, &asks, false, cx)
            .unwrap()
            .is_none()
    );
    let mut budget = scx_num::budget::Budget::unlimited();
    assert!(
        shoulder::at_shelf(body, &asks, cx, &mut budget)
            .unwrap()
            .is_none()
    );
}

/// Inspect the report before evaluate replaces it with the scratch delta.
#[test]
#[allow(clippy::unwrap_used, clippy::panic)]
fn a_declined_strip_is_charged_before_the_local_edit() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::units::Length;

    let doc = Document::default();
    let (cut, id) = post::bevelled(&mut PlainCx::new().cx(&doc));
    let small = Motion::Offset(Length::from_mm(0.2571546823684345 / 2.));
    let request = Request::Motion(small);
    let mut scan = PlainCx::new();
    assert!(
        step_bevel::travel(&cut, id, request, None, &mut scan.cx(&doc))
            .unwrap()
            .is_none()
    );
    let strip = scan.charged();
    assert!(strip > 0);
    // The recess route scans the same face next and declines it too.
    assert!(
        end::recess(&cut, id, request, None, &mut scan.cx(&doc))
            .unwrap()
            .is_none()
    );
    let recess = scan.charged();
    assert!(recess > strip);
    // First of all is the look for a notch in a bevel beside it (PF11454): it goes out of the stock.
    let notched = scx_local::without_notched_bevels(
        &cut,
        &[(id, 0.2571546823684345 / 2.)],
        false,
        |_, _| Ok(true),
        &mut scan.cx(&doc),
    );
    assert!(matches!(notched.unwrap(), scx_local::Notched::No));
    // Before both, the search for a vanishing patch declines it.
    let mut unmetered = scx_num::budget::Budget::unlimited();
    assert!(
        vanish::all(&cut, &[id], request, &mut scan.cx(&doc), &mut unmetered)
            .unwrap()
            .is_none()
    );
    assert!(
        rim::flats(&cut, &[id], request, &mut scan.cx(&doc), &mut unmetered)
            .unwrap()
            .is_none()
    );
    let vanishing = scan.charged();
    assert!(vanishing > recess);
    // So does the search for flats that part, ahead of every route.
    assert!(
        end::corner::leaves(&cut, &[id], request, None, &mut scan.cx(&doc))
            .unwrap()
            .is_none()
    );
    // And the one for edges of a bar that may leave its wall: this body has none.
    let shared =
        end::corner::shared::of(&cut, &[id], None, &mut scan.cx(&doc), &mut unmetered).unwrap();
    assert!(shared.is_empty());
    // And the one for a wider part of a post under it: a side of this face is not square to it.
    let end = shoulder::move_end(&cut, id, request, None, &mut scan.cx(&doc)).unwrap();
    assert!(end.is_none());
    let asks = levels(&cut, &[id], request, &mut unmetered, &mut scan.cx(&doc))
        .unwrap()
        .unwrap();
    // And the one for a parallel face it comes flush with.
    let flush = pull::past_flush(&cut, &asks, &mut scan.cx(&doc)).unwrap();
    assert!(flush.is_none());
    // And the one for a face beside it whose end it runs on past: it goes out of the stock.
    assert!(!pull::runs_past(&cut, &asks, &mut scan.cx(&doc)).unwrap());
    // And for its closing on the way, which its neighbours do not make it do.
    let closed = crate::tip::end::closed(&cut, &asks, &mut scan.cx(&doc));
    assert!(closed.unwrap().is_none());
    declined_shelves(&cut, id, request, &mut scan.cx(&doc));
    // And for a net near it that it closes at.
    let closed = pull::closed(&cut, &[id], request, &mut scan.cx(&doc));
    assert!(closed.unwrap().is_none());
    // And the search for what closes on the way.
    let mut walk = scx_num::budget::Budget::unlimited();
    let go = scx_num::budget::Stop::new();
    let nothing = crate::between::first(&cut, &asks, &mut walk, &go);
    assert!(nothing.unwrap().shut.is_empty());
    // And for the folds of a roof beside it: a face of the post that is not flat ends that look, paid for so far.
    let folds = crate::planar::folds::first(&cut, &asks, &mut walk, &go);
    assert!(folds.unwrap().is_none());
    let prior = scan.charged() + walk.used();
    assert!(prior > vanishing);
    let mut edit = PlainCx::new();
    let start = edit.charged();
    let made = bare(&cut, &[id], request, &mut edit.cx(&doc)).unwrap();
    let total = edit.charged() - start;
    let report = &made.report;
    assert_eq!(report.work, total);
    assert!(total > prior);
    // Projections can need headroom beyond the reported work. Verify
    // the local edit fits, even one unit below the combined spend.
    let only = total - 1;
    let mut alone = PlainCx::with_budget(only);
    let mut local = scx_local::move_faces_unread(&cut, &[id], small, &mut alone.cx(&doc)).unwrap();
    // The edit pays for the larger of its own report and what it charged ([`stage`]): the gaps between
    // its loops are charged alone, the sides of what it closes are in the report alone.
    let own = &local.report;
    let read = alone.charged().saturating_sub(own.work);
    // The gate on what the edit touched is charged after it (row PF6377).
    let mut gate = PlainCx::new();
    let pairs = scx_check::pairs_since(&local.body, &cut);
    let through = crate::breakthrough::read(
        &cut,
        &levels(&cut, &[id], request, &mut unmetered, &mut scan.cx(&doc))
            .unwrap()
            .unwrap(),
        &local,
        &pairs,
        &mut gate.cx(&doc),
    )
    .unwrap();
    let Read::Clear(clear) = through else {
        panic!("the small move breaks through nothing");
    };
    crate::join::gate_since(&cut, &mut local.body, &pairs, &clear, &mut gate.cx(&doc)).unwrap();
    let discovery = window_work(&cut, local.body.face(id).unwrap());
    assert_eq!(
        report,
        &local
            .report
            .plus_work(read + prior + gate.charged() + discovery)
    );
    // One unit short of the local edit there is no body. Nor is there one short only of the
    // gate's search, which owes no pair the caller's budget left open: the budget sweeps in
    // `tests/recess_breakthrough.rs`.
    let mut tight = PlainCx::with_budget(total - gate.charged() - 1);
    assert!(matches!(
        bare(&cut, &[id], request, &mut tight.cx(&doc)),
        Err(OffsetError::Exhausted)
    ));
}

/// Row PF6377: a chamfer of a plain block moved in pays for the local edit and window
/// discovery, with no additional pair gate.
#[test]
#[allow(clippy::unwrap_used)]
fn a_plain_chamfer_moved_in_pays_for_no_gate() {
    use scx_blend::{BlendAsk, Chamfer, Size};
    use scx_brep::{Document, op::PlainCx};
    use scx_num::frame::Frame;
    use scx_surface::blend::Section;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let size = [20.0, 20.0, 10.0].map(Length::from_mm);
    let block = scx_make::block(&Frame::WORLD, size, cx).unwrap().body;
    let edge = block.edges().next().unwrap().id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    };
    let cut = scx_blend::blend(&block, &[ask], cx).unwrap().done.body;
    let slant = |f: &scx_brep::Face<'_>| {
        crate::thin::outward_plane(*f)
            .is_some_and(|(_, n)| n.x.abs().max(n.y.abs()).max(n.z.abs()) < 0.9)
    };
    let id = cut.faces().find(slant).unwrap().id();
    let by = Motion::Offset(Length::from_mm(-0.3));
    let mut alone = PlainCx::new();
    let local = scx_local::move_faces_unread(&cut, &[id], by, &mut alone.cx(&doc)).unwrap();
    assert!(crate::polygons::convex(&local.body));
    // The searches that decline it first read the face: for a patch that vanishes, then each
    // route's own.
    let request = Request::Motion(by);
    let mut scan = PlainCx::new();
    let mut unmetered = scx_num::budget::Budget::unlimited();
    assert!(
        vanish::all(&cut, &[id], request, &mut scan.cx(&doc), &mut unmetered)
            .unwrap()
            .is_none()
    );
    assert!(
        rim::flats(&cut, &[id], request, &mut scan.cx(&doc), &mut unmetered)
            .unwrap()
            .is_none()
    );
    declined_shelves(&cut, id, request, &mut scan.cx(&doc));
    let strip = step_bevel::travel(&cut, id, request, None, &mut scan.cx(&doc)).unwrap();
    let end = shoulder::move_end(&cut, id, request, None, &mut scan.cx(&doc)).unwrap();
    let recess = end::recess(&cut, id, request, None, &mut scan.cx(&doc)).unwrap();
    assert!(strip.is_none() && end.is_none() && recess.is_none());
    // And for a face beside it whose end it runs on past.
    let asks = levels(&cut, &[id], request, &mut unmetered, &mut scan.cx(&doc))
        .unwrap()
        .unwrap();
    // And for a parallel face it comes flush with: its first wall leans, which ends that one.
    assert!(
        pull::past_flush(&cut, &asks, &mut scan.cx(&doc))
            .unwrap()
            .is_none()
    );
    assert!(!pull::runs_past(&cut, &asks, &mut scan.cx(&doc)).unwrap());
    // And for a notch in the two walls beside it, which lean back from it (PF11454).
    let notched = scx_local::without_notched_bevels(
        &cut,
        &[(id, -0.3)],
        false,
        |_, _| Ok(true),
        &mut scan.cx(&doc),
    );
    assert!(matches!(notched.unwrap(), scx_local::Notched::No));
    // And for its closing on the way, which its neighbours do not make it do.
    let closed = crate::tip::end::closed(&cut, &asks, &mut scan.cx(&doc));
    assert!(closed.unwrap().is_none());
    // And for a net near it that it closes at.
    let closed = pull::closed(&cut, &[id], request, &mut scan.cx(&doc));
    assert!(closed.unwrap().is_none());
    let mut walk = scx_num::budget::Budget::unlimited();
    let go = scx_num::budget::Stop::new();
    let nothing = crate::between::first(&cut, &asks, &mut walk, &go);
    assert!(nothing.unwrap().shut.is_empty());
    // And for the folds of a roof beside it, of which it passes none.
    let folds = crate::planar::folds::first(&cut, &asks, &mut walk, &go);
    assert!(folds.unwrap().is_none());
    let mut edit = PlainCx::new();
    let made = bare(&cut, &[id], request, &mut edit.cx(&doc)).unwrap();
    let discovery = window_work(&cut, local.body.face(id).unwrap());
    assert_eq!(
        made.report,
        local
            .report
            .plus_work(scan.charged() + walk.used() + discovery)
    );
}

/// A disc whose loop is one whole circle, or two half ones, tilted about the diameter through its
/// vertices: they all stay, and the rim between them does not. Slid or turned in its own plane it
/// stays, as it does facing the other way, and lifted or tilted by less than the zone.
#[cfg(test)]
#[test]
fn a_disc_stays_only_with_all_of_its_rim() {
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::{frame::Frame, units::Length, vector2d::Point2};
    use scx_planar::{Region, Segment, Sense};
    let doc = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let p = |x: f64| Point2::new(x, 0.0);
    let whole = vec![Segment::circle(p(0.0), 10.0, Sense::Forward)];
    let halves = [[10.0, -10.0], [-10.0, 10.0]];
    let halves = halves.map(|[a, b]| Segment::arc(p(0.0), p(a), p(b), Sense::Forward));
    for outline in [whole, halves.to_vec()] {
        let edges = outline.len();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(20.0));
        let post = scx_make::extrude(&region, &Frame::WORLD, span, cx).unwrap();
        let high = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 19.0);
        let lid = post.body.faces().find(high).unwrap();
        assert_eq!(lid.uses().count(), edges);
        assert!(lid.uses().all(|u| u.start().point().y.abs() < 1e-9));
        let stands = |z: f64, n: Vec3| {
            let at = Frame::new(Point3::new(3.0, 0.0, z), n, Vec3::X).unwrap();
            let with = [(lid.id(), Surface::Plane(scx_surface::Plane::new(at)))];
            let request = Request::Supports(&with);
            let budget = &mut Budget::unlimited();
            stays(&post.body, lid.id(), request, budget, &Stop::new()).unwrap()
        };
        assert!(stands(20.0, Vec3::Z) && stands(20.0, Vec3::Z * -1.0));
        assert!(!stands(20.0, Vec3::new(0.0, 0.01, 1.0)));
        assert!(!stands(20.0, Vec3::new(0.0, -2e-6, 1.0)));
        assert!(stands(20.0, Vec3::new(0.0, 1e-8, 1.0)));
        assert!(stands(20.0 + 1e-6, Vec3::Z) && !stands(20.0 + 2e-5, Vec3::Z));
    }
}

/// A long list of replacements is read for a unit each, a face named twice goes on the first surface
/// it is given, and an end comes anywhere in the list, before a last one that counts.
#[cfg(test)]
#[test]
fn replacements_are_read_for_a_unit_each_and_the_first_stands() {
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::{frame::Frame, units::Length};
    let doc = Document::default();
    let size = [10.0; 3].map(Length::from_mm);
    let mut plain = scx_brep::op::PlainCx::new();
    let body = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let on = |z: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Surface::Plane(scx_surface::Plane::new(at))
    };
    let mut with = vec![(ids[0], on(1.0)); 300];
    with[299].1 = on(2.0);
    with.push((ids[1], on(3.0)));
    let read = |grant: u64| {
        let mut budget = Budget::new(grant);
        let told = picked(&[], Request::Supports(&with), &mut budget, &Stop::new());
        (told, budget.used())
    };
    let (told, whole) = read(301);
    let told = told.unwrap();
    assert_eq!((whole, told.len()), (301, 2));
    assert_eq!(told[&ids[0]], Some(&with[0].1));
    assert_eq!(told[&ids[1]], Some(&with[300].1));
    for grant in [0, 1, 150, 299, 300] {
        assert_eq!(read(grant), (Err(OffsetError::Exhausted), grant + 1));
    }
}

/// Row `PF11200`: a round that rests on the edges of many named faces. Each face is asked of its own
/// pieces alone, the last as the first, and all of it is paid for once.
#[cfg(test)]
#[test]
fn every_face_past_a_resting_edge_is_asked() {
    use scx_brep::Document;
    use scx_num::{frame::Frame, units::Length, vector2d::Point2};
    use scx_planar::{Region, Segment};
    const SIDES: u32 = 48;
    let doc = Document::default();
    let at = |i: u32| {
        let turn = core::f64::consts::TAU * f64::from(i % SIDES) / f64::from(SIDES);
        let (y, x) = scx_num::fmath::sin_cos(turn);
        Point2::new(20.0 * x, 20.0 * y)
    };
    let sides = (0..SIDES).map(|i| Segment::line(at(i), at(i + 1)));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(10.0));
    let mut plain = scx_brep::op::PlainCx::new();
    let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let top = |e: &scx_brep::Edge<'_>| e.middle().is_some_and(|p| p.z > 9.9);
    // each side turned about its own top edge
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    let mut past: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for f in body.faces() {
        let edges: Vec<_> = f.uses().map(scx_brep::Use::edge).filter(top).collect();
        let ([e], Some((_, n))) = (&edges[..], f.outward_flat()) else {
            continue;
        };
        let n = n + Vec3::new(0.0, 0.0, 0.1);
        let on = Frame::new(e.middle().unwrap(), n, Vec3::Z.cross(n)).unwrap();
        with.push((f.id(), Surface::Plane(scx_surface::Plane::new(on))));
        past.insert(f.id(), vec![e.id()]);
    }
    assert_eq!((with.len(), past.len()), (SIDES as usize, SIDES as usize));
    let round = body.faces().find(|f| !past.contains_key(&f.id())).unwrap();
    let round = round.id();
    let left = crate::blends::LeftBehind {
        on_edges: vec![(round, past)],
        ..Default::default()
    };
    let asked = |with: &[(FaceId, Surface)], grant: u64| {
        let faces: Vec<_> = with.iter().map(|w| w.0).collect();
        let mut plain = scx_brep::op::PlainCx::with_budget(grant);
        let request = Request::Supports(with);
        let told = none_left(&body, &faces, &left, request, &mut plain.cx(&doc));
        (told.map(|held| held.len()), plain.charged())
    };
    let (told, whole) = asked(&with, u64::MAX);
    assert_eq!(told, Ok(0));
    // a pick and its surface, a face past the edge, and the edge there
    assert_eq!(whole, 4 * u64::from(SIDES));
    for grant in [0, 1, whole / 2, whole - 1] {
        assert_eq!(
            asked(&with, grant),
            (Err(OffsetError::Exhausted), grant + 1)
        );
    }
    assert!(asked(&with, whole).0.is_ok());
    // the last of them goes on with its edge left behind
    let mut late = with.clone();
    let last = *left.on_edges[0].1.keys().next_back().unwrap();
    let to = late.iter_mut().find(|w| w.0 == last).unwrap();
    let off = Affine::translation(Vec3::new(0.0, 0.0, 0.01));
    to.1 = to.1.transformed(&off).unwrap().0;
    let refused = crate::blends::unsupported(round, crate::BlendWhy::Unread);
    assert_eq!(asked(&late, u64::MAX), (Err(refused.clone()), whole));
    // one that is not asked for stays, and is not held to anything
    late.retain(|w| w.0 != last);
    assert!(asked(&late, u64::MAX).0.is_ok());
}
